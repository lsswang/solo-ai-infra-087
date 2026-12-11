"""第三重检验：六万位点 × 八轮增删屏蔽 × 四万条 200 碱基读段重压。

每次"单回"完整跑：建词典 -> 八轮 update -> 批量扫描 -> 复核台 SQLite 落库，
跨 ctypes 边界的编组时间全程计入。连测五次，汇总中位值与 99 分位延迟、
峰值常驻内存（/proc 自采样 RSS），并拆报 build/update/scan/落库耗时。
参照脚本（纯 Python）同输入同流程，作为加速比分母。
"""
from __future__ import annotations

import gc
import json
import os
import resource
import shutil
import sys
import time
from dataclasses import dataclass

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)

from console.panel import PanelStore
from console.review_console import ReviewConsole
from kernel.native import NativeConfig, NativeKernel
from ref.reference_kernel import ReferenceKernel, RefSite
from benchmarks.datagen import materialize

DATA_DIR = os.path.join(ROOT, "data", "stress")
RUN_DIR = os.path.join(ROOT, "data", "bench_runs")
REPS = 5
TIME_BUDGET_MS = 250.0
SPEEDUP_FLOOR = 15.0
MEM_BUDGET_MB = 180.0


def percentile(xs: list[float], q: float) -> float:
    xs = sorted(xs)
    if not xs:
        return 0.0
    idx = min(len(xs) - 1, int(round(q * (len(xs) - 1))))
    return xs[idx]


def peak_rss_mb() -> float:
    # ru_maxrss：Linux 单位 KB；进程级峰值，五次运行取最大值即可
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


@dataclass
class Stage:
    build_ms: float
    update_ms: float
    scan_ms: float
    commit_ms: float
    total_ms: float
    rss_mb: float
    resident_index_bytes: int
    result: dict


def _load_inputs():
    if not os.path.exists(os.path.join(DATA_DIR, "panel.json")):
        materialize(DATA_DIR)
    with open(os.path.join(DATA_DIR, "panel.json")) as f:
        story = json.load(f)
    with open(os.path.join(DATA_DIR, "reads.json")) as f:
        reads = json.load(f)
    return story, reads


def _ref_rows(initial):
    return [RefSite(s["site_id"], s["seq"], s["risk"]) for s in initial]


def run_reference(story, reads) -> Stage:
    gc.collect()
    t0 = time.perf_counter()
    ref = ReferenceKernel()
    ref.build(_ref_rows(story["initial"]))
    t1 = time.perf_counter()
    for op in story["rounds"]:
        for a in op["adds"]:
            ref.add(RefSite(a["site_id"], a["seq"], a["risk"]))
        for u in op["upserts"]:
            ref.upsert(RefSite(u["site_id"], u["seq"], u["risk"]))
        for d in op["deletes"]:
            ref.delete(d["site_id"])
    t2 = time.perf_counter()
    res = ref.scan(reads)
    t3 = time.perf_counter()
    # 参照侧也落一次库，保证对比公平（同一份 SQLite 写入成本）
    db = os.path.join(RUN_DIR, "ref_clinic.db")
    if os.path.exists(db):
        os.remove(db)
    conn = _open_db(db)
    _insert_report(conn, "REF-BATCH", story, res)
    t4 = time.perf_counter()
    return Stage((t1 - t0) * 1e3, (t2 - t1) * 1e3, (t3 - t2) * 1e3,
                 (t4 - t3) * 1e3, (t4 - t0) * 1e3, peak_rss_mb(), 0,
                 {"total_hits": res.total_hits, "max_risk": res.max_risk,
                  "min_site_id": res.min_site_id, "first_pos": res.first_pos,
                  "first_read": res.first_read})


def _open_db(path):
    import sqlite3
    conn = sqlite3.connect(path)
    conn.execute("""CREATE TABLE IF NOT EXISTS reports(
        report_no INTEGER PRIMARY KEY AUTOINCREMENT, sample_code TEXT,
        panel_version INTEGER, total_hits INTEGER, max_risk INTEGER,
        min_site_id INTEGER, first_pos INTEGER, first_read INTEGER,
        status TEXT, created_at TEXT DEFAULT (datetime('now')))""")
    return conn


def _insert_report(conn, code, story, res):
    conn.execute("INSERT INTO reports(sample_code,panel_version,total_hits,max_risk,"
                 "min_site_id,first_pos,first_read,status) VALUES(?,?,?,?,?,?,?,?)",
                 (code, len(story["rounds"]), res.total_hits, res.max_risk,
                  res.min_site_id, res.first_pos, res.first_read,
                  "POSITIVE_PENDING" if res.total_hits else "NEGATIVE_ISSUED"))
    conn.commit()


def run_native(story, reads, cfg: NativeConfig, tag: str) -> Stage:
    gc.collect()
    t0 = time.perf_counter()
    native = NativeKernel(cfg)
    init = story["initial"]
    native.build_flat_raw([s["site_id"] for s in init],
                          [s["seq"] for s in init],
                          [s["risk"] for s in init])
    # site_id -> seq：预收录全部轮次的增补/改判位点（新增位点可能在后续轮即被屏蔽）
    seq_of = {s["site_id"]: s["seq"] for s in init}
    for op in story["rounds"]:
        for a in op["adds"]:
            seq_of[a["site_id"]] = a["seq"]
        for u in op["upserts"]:
            seq_of[u["site_id"]] = u["seq"]
    t1 = time.perf_counter()
    for op in story["rounds"]:
        adds, ups = op["adds"], op["upserts"]
        dels = [(d["site_id"], seq_of[d["site_id"]]) for d in op["deletes"]]
        # 原始字段平面快路径：编码全部在 C++ 侧，Python 仅零拷贝字节编组
        native.update_flat_raw(
            [a["site_id"] for a in adds], [a["seq"] for a in adds], [a["risk"] for a in adds],
            [u["site_id"] for u in ups], [u["seq"] for u in ups], [u["risk"] for u in ups],
            dels)
        for d in op["deletes"]:
            seq_of.pop(d["site_id"], None)
    t2 = time.perf_counter()
    res = native.scan_flat_zero_copy(reads)  # 零拷贝平面编组与跨界调用计入此段
    t3 = time.perf_counter()
    db = os.path.join(RUN_DIR, f"{tag}_clinic.db")
    if os.path.exists(db):
        os.remove(db)
    conn = _open_db(db)
    _insert_report(conn, tag, story, res)
    t4 = time.perf_counter()
    rss = peak_rss_mb()
    idx_bytes = native.resident_bytes
    native.close()
    conn.close()
    return Stage((t1 - t0) * 1e3, (t2 - t1) * 1e3, (t3 - t2) * 1e3,
                 (t4 - t3) * 1e3, (t4 - t0) * 1e3, rss, idx_bytes,
                 {"total_hits": res.total_hits, "max_risk": res.max_risk,
                  "min_site_id": res.min_site_id, "first_pos": res.first_pos,
                  "first_read": res.first_read})


def summarize(name: str, runs: list[Stage], ref_total_med: float | None = None):
    totals = [r.total_ms for r in runs]
    print(f"\n=== {name} ===")
    print(f"  单回总耗时  p50={percentile(totals, .5):8.2f} ms  "
          f"p99={percentile(totals, .99):8.2f} ms  min={min(totals):8.2f}  "
          f"max={max(totals):8.2f}")
    print(f"  阶段均值    build={sum(r.build_ms for r in runs) / REPS:8.2f}  "
          f"update={sum(r.update_ms for r in runs) / REPS:8.2f}  "
          f"scan={sum(r.scan_ms for r in runs) / REPS:8.2f}  "
          f"commit={sum(r.commit_ms for r in runs) / REPS:8.2f} (ms)")
    print(f"  峰值 RSS    {max(r.rss_mb for r in runs):8.1f} MB   "
          f"索引常驻 {max(r.resident_index_bytes for r in runs) / 1e6:6.2f} MB")
    if ref_total_med:
        print(f"  相对参照脚本加速比（按 p50 总耗时）: "
              f"{ref_total_med / percentile(totals, .5):6.1f}x")
    return runs[0].result


def main() -> int:
    os.makedirs(RUN_DIR, exist_ok=True)
    story, reads = _load_inputs()
    print(f"输入: 初始位点 {len(story['initial'])}，复核轮次 {len(story['rounds'])}，"
          f"读段 {len(reads)} 条（每条 {len(reads[0])} 碱基）")

    print("\n参照脚本（纯 Python）单回计时，作为加速比分母……")
    ref_runs = [run_reference(story, reads) for _ in range(REPS)]
    ref_res = summarize("REFERENCE 纯脚本", ref_runs)
    ref_med = percentile([r.total_ms for r in ref_runs], .5)

    configs = [
        (NativeConfig(view=0, use_prefilter=1), "dense_pf"),
        (NativeConfig(view=0, use_prefilter=0), "dense_plain"),
        (NativeConfig(view=1, use_prefilter=1), "stride_pf"),
    ]
    failures = []
    native_results = {}
    for cfg, tag in configs:
        runs = [run_native(story, reads, cfg, f"{tag}_{i}") for i in range(REPS)]
        res = summarize(f"NATIVE {tag}", runs, ref_med)
        native_results[tag] = res
        # 门禁：与参考解结果一致、单回 ≤250ms、加速 ≥15x、RSS ≤180MB
        if res != ref_res:
            failures.append(f"{tag}: 结果与参考解不一致 {res} != {ref_res}")
        if max(r.total_ms for r in runs) > TIME_BUDGET_MS:
            failures.append(f"{tag}: 单回最大耗时 {max(r.total_ms for r in runs):.1f}ms "
                            f"超过 {TIME_BUDGET_MS}ms 预算")
        if ref_med / percentile([r.total_ms for r in runs], .5) < SPEEDUP_FLOOR:
            failures.append(f"{tag}: 加速比不足 {SPEEDUP_FLOOR}x")
        if max(r.rss_mb for r in runs) > MEM_BUDGET_MB:
            failures.append(f"{tag}: 峰值 RSS {max(r.rss_mb for r in runs):.1f}MB "
                            f"超过 {MEM_BUDGET_MB}MB 预算")

    # 视图间互证
    if len(set(tuple(sorted(r.items())) for r in native_results.values())) != 1:
        failures.append(f"两套视图结果不一致: {native_results}")

    print("\n---------------- 结论 ----------------")
    if failures:
        print("未达标项：")
        for f in failures:
            print("  -", f)
        return 1
    print(f"全部门禁通过：结果与参考解一致；单回 ≤{TIME_BUDGET_MS}ms；"
          f"加速 ≥{SPEEDUP_FLOOR}x；峰值 RSS ≤{MEM_BUDGET_MB}MB。")
    print("聚合指标：", ref_res)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
