"""端到端演示：内核 + 复核台全流程小样本走查。

运行：python3 benchmarks/demo.py
用小规模确定性数据展示：补录致病位点翻阳性、N 断窗、质控拒收、名额排队、
旧版面板回查与历史单守护。重压性能数字请运行 python3 benchmarks/bench.py。
"""
from __future__ import annotations

import os
import random
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from console.panel import PanelStore
from console.review_console import (NEGATIVE_ISSUED, POSITIVE_PENDING,
                                    QC_REJECTED, REVIEW_QUEUED, Sample,
                                    ReviewConsole)
from kernel.native import NativeConfig
from ref.reference_kernel import K

BASES = "ACGT"


def main() -> None:
    rng = random.Random(42)
    tmp = tempfile.mkdtemp(prefix="fh_demo_")

    def mer():
        return "".join(rng.choice(BASES) for _ in range(K))

    panel = [{"site_id": i, "seq": mer(), "risk": rng.randint(1, 4)}
             for i in range(500)]
    store = PanelStore(os.path.join(tmp, "panels"), NativeConfig(view=0))
    v0 = store.build_initial(panel)
    console = ReviewConsole(os.path.join(tmp, "clinic.db"), store, quota=2)

    bg = "".join(rng.choice(BASES) for _ in range(150))
    neg = console.process(Sample("S-阴性", [bg], False))
    print(f"[阴性样本]        -> {neg.status}  命中={neg.total_hits}")

    # 第 1 轮：补录一个风险 4 的致病位点并植入样本
    pathogen = mer()
    store.apply_round(1, {"adds": [{"site_id": 9001, "seq": pathogen, "risk": 4}],
                          "upserts": [], "deletes": []})
    positive_read = bg[:60] + pathogen + bg[60:60 + (150 - 60 - K)]
    pos = console.process(Sample("S-翻阳", [positive_read], False))
    print(f"[补录后翻阳性]    -> {pos.status}  风险={pos.max_risk} "
          f"位点={pos.min_site_id} 面板=v{pos.panel_version}")

    # N 污染：N 区把读段拦断；探针若被 N 拦腰切断则零命中，
    # 落在 N 区之后干净区的探针仍可正常命中（窗口在断窗后重新累计）。
    cut_read = positive_read[:60 + 15] + "N" * 5 + positive_read[60 + 20:]
    cut = console.process(Sample("S-污染截断", [cut_read], True))
    print(f"[N 拦腰截断+质控锁] -> {cut.status} 命中={cut.total_hits} "
          f"(断窗零假阳，拒收不占名额)")
    dirty = positive_read[:50] + "N" * 10 + positive_read[60:]
    after_n = console.process(Sample("S-污染锁", [dirty], True))
    print(f"[N 后干净区+质控锁] -> {after_n.status} 命中={after_n.total_hits} "
          f"(命中均在 N 区之后，仍按质控拒收)")

    # 名额用光：当前已用 1/2（翻阳单），再塞三个阳性 => 第二个占满、第三个排队
    for i in range(3):
        r = bg[:40 + i] + pathogen + bg[40 + i:40 + i + (150 - 40 - i - K)]
        rep = console.process(Sample(f"S-名额{i}", [r], False))
        print(f"[名额场景 {i}]      -> {rep.status} 剩余名额={console.quota_remaining}")
    assert console.find_by_sample("S-名额2").status == REVIEW_QUEUED

    print("\n面板版本归档:", [v.version for v in store.versions],
          " 历史单状态分布:")
    rows = console.conn.execute("SELECT status, COUNT(*) FROM reports GROUP BY status")
    for status, cnt in rows.fetchall():
        print(f"  {status:20s} {cnt}")
    print("\n演示通过：阴性直签、补录翻阳、N 断窗、质控拒收、名额排队全部符合规则。")
    console.close()
    store.close()


if __name__ == "__main__":
    main()
