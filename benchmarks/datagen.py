"""确定性测试数据生成。

重压场景固定为：60,000 个初始 31 碱基位点、8 个复核轮次（每轮增补 +
风险改判 upsert + 屏蔽 delete）、40,000 条 200 碱基短读段。全部由固定
种子的 MT19937 派生，保证参考解与原生内核、五次压测吃到完全相同的输入。
"""
from __future__ import annotations

import json
import os
import random

from ref.reference_kernel import K

BASES = "ACGT"
RISKS = (1, 2, 3, 4)


def _rand_mer(rng: random.Random) -> str:
    return "".join(rng.choice(BASES) for _ in range(K))


def _unique_mer(rng: random.Random, used: set[str]) -> str:
    s = _rand_mer(rng)
    while s in used:
        s = _rand_mer(rng)
    used.add(s)
    return s


def build_panel_story(seed: int = 20261211,
                      n_initial: int = 60_000,
                      rounds: int = 8,
                      n_add: int = 1_500,
                      n_up: int = 300,
                      n_del: int = 800) -> dict:
    """生成初始面板 + 八轮变动脚本。返回 JSON 可序列化结构。"""
    rng = random.Random(seed)
    used: set[str] = set()
    sites: list[dict] = []
    id_to_site: dict[int, dict] = {}
    next_id = 0
    for _ in range(n_initial):
        row = {"site_id": next_id,
               "seq": _unique_mer(rng, used),
               "risk": rng.choices(RISKS, weights=(40, 30, 20, 10))[0]}
        sites.append(row)
        id_to_site[next_id] = row
        next_id += 1

    round_ops: list[dict] = []
    live_ids = [s["site_id"] for s in sites]
    for r in range(rounds):
        adds, upserts, deletes = [], [], []
        for _ in range(n_add):
            row = {"site_id": next_id,
                   "seq": _unique_mer(rng, used),
                   "risk": rng.choice(RISKS)}
            adds.append(row)
            id_to_site[next_id] = row
            live_ids.append(next_id)
            next_id += 1
        targets = rng.sample(live_ids, n_up)
        for sid in targets:
            src = id_to_site[sid]
            new_risk = rng.choice([x for x in RISKS if x != src["risk"]])
            upserts.append({"site_id": sid, "seq": src["seq"], "risk": new_risk})
            src["risk"] = new_risk
        del_targets = rng.sample(live_ids, n_del)
        deletes = [{"site_id": sid} for sid in del_targets]
        del_set = set(del_targets)
        live_ids = [x for x in live_ids if x not in del_set]
        for sid in del_targets:
            used.discard(id_to_site.pop(sid)["seq"])  # 屏蔽后序列可被未来增补复用
        round_ops.append({"round": r + 1, "adds": adds,
                          "upserts": upserts, "deletes": deletes})
    return {"k": K, "initial": sites, "rounds": round_ops,
            "final_live": sorted(live_ids)}


def build_reads(panel_story: dict, n_reads: int = 40_000, length: int = 200,
                seed: int = 7777) -> list[str]:
    """读段构成（固定配额，命中/未命中/污染/边界全覆盖）：
      32,000 随机未命中背景；3,000 植入 1 个活动位点；3,000 植入 2 个
      重叠/相邻位点；1,000 含 N 污染（位点被 N 区截断）；500 全 N；500 短读段。
    """
    rng = random.Random(seed)
    # 取第 8 轮结束后的活动位点作为植入素材
    live = {s["site_id"]: s for s in panel_story["initial"]}
    for op in panel_story["rounds"]:
        for a in op["adds"]:
            live[a["site_id"]] = a
        for u in op["upserts"]:
            live[u["site_id"]] = u
        for d in op["deletes"]:
            live.pop(d["site_id"], None)
    live_list = list(live.values())

    def random_read() -> str:
        return "".join(rng.choice(BASES) for _ in range(length))

    def plant_one() -> str:
        r = random_read()
        site = rng.choice(live_list)
        pos = rng.randint(0, length - K)
        return r[:pos] + site["seq"] + r[pos + K:]

    def plant_two_overlap() -> str:
        """两个位点窗落在同一读段；其中一批刻意制造重叠命中计数压力。"""
        r = random_read()
        s1, s2 = rng.sample(live_list, 2)
        pos1 = rng.randint(0, length - 2 * K + 5)
        shift = rng.choice([1, 5, K - 1, K, K + 7])  # 含 1 碱基错位 => 大量重叠窗
        pos2 = min(pos1 + shift, length - K)
        r = r[:pos1] + s1["seq"] + r[pos1 + K:]
        r = r[:pos2] + s2["seq"] + r[pos2 + K:]
        return r

    def contaminated() -> str:
        """N 污染区把读段切成两半；位点只允许落在干净半区，N 必须真正断窗。"""
        r = random_read()
        nlen = rng.randint(1, 20)
        npos = rng.randint(20, length - 20 - nlen)
        r = r[:npos] + ("N" * nlen) + r[npos + nlen:]
        if npos >= K:  # 在前半干净区植入，验证 N 之后窗口从零重新累计
            site = rng.choice(live_list)
            p = rng.randint(0, npos - K)
            r = r[:p] + site["seq"] + r[p + K:]
        return r

    reads: list[str] = []
    reads += [random_read() for _ in range(32_000)]
    reads += [plant_one() for _ in range(3_000)]
    reads += [plant_two_overlap() for _ in range(3_000)]
    reads += [contaminated() for _ in range(1_000)]
    reads += ["N" * length for _ in range(500)]
    reads += ["".join(rng.choice(BASES) for _ in range(rng.randint(1, K - 1)))
              for _ in range(500)]
    rng.shuffle(reads)
    assert len(reads) == n_reads
    return reads


def materialize(out_dir: str) -> tuple[str, str]:
    os.makedirs(out_dir, exist_ok=True)
    panel_path = os.path.join(out_dir, "panel.json")
    reads_path = os.path.join(out_dir, "reads.json")
    story = build_panel_story()
    with open(panel_path, "w") as f:
        json.dump(story, f)
    with open(reads_path, "w") as f:
        json.dump(build_reads(story), f)
    return panel_path, reads_path


if __name__ == "__main__":
    p, r = materialize(os.path.join(os.path.dirname(os.path.dirname(
        os.path.abspath(__file__))), "data", "stress"))
    print("written:", p, r)
