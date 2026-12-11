"""第二重检验：临床检出复核台规则判准与历史原单守护。"""
from __future__ import annotations

import os
import random
import sqlite3

import pytest

from console.panel import PanelStore
from console.review_console import (NEGATIVE_ISSUED, POSITIVE_ISSUED,
                                    POSITIVE_PENDING, QC_REJECTED, REVIEW_QUEUED,
                                    ReviewConsole)
from kernel.native import NativeConfig
from ref.reference_kernel import K, ReferenceKernel, RefSite

BASES = "ACGT"


def mer(rng):
    return "".join(rng.choice(BASES) for _ in range(K))


@pytest.fixture
def workspace(tmp_path):
    rng = random.Random(2026)
    used = set()
    seqs = []
    sites = []
    for i in range(200):
        s = mer(rng)
        while s in used:
            s = mer(rng)
        used.add(s)
        seqs.append(s)
        sites.append({"site_id": i, "seq": s, "risk": rng.randint(1, 4)})
    store = PanelStore(str(tmp_path / "panels"), NativeConfig(view=0))
    store.build_initial(sites)
    console = ReviewConsole(str(tmp_path / "clinic.db"), store, quota=2,
                            read_archive_dir=str(tmp_path / "reads_archive"))
    yield {"store": store, "console": console, "sites": sites,
           "rng": rng, "tmp": tmp_path}
    console.close()
    store.close()


def test_positive_detection_flips_to_pending(workspace):
    """上游面板补录致病位点后，同一样本结论旋即翻为阳性待复核。"""
    c, store, rng = workspace["console"], workspace["store"], workspace["rng"]
    site = workspace["sites"][0]

    # v1 之前先用一条不含任何面板序列的读段走阴性
    bg = "".join(rng.choice(BASES) for _ in range(120))
    neg = c.process(_sample("S-NEG", [bg], False))
    assert neg.status == NEGATIVE_ISSUED and neg.total_hits == 0

    # 临床复核第 1 轮：补录一个全新致病位点（风险 4），其探针植入样本
    new_seq = mer(rng)
    while new_seq in {s["seq"] for s in workspace["sites"]}:
        new_seq = mer(rng)
    new_id = 10_000
    store.apply_round(1, {"adds": [{"site_id": new_id, "seq": new_seq, "risk": 4}],
                          "upserts": [], "deletes": []})
    read = bg[:50] + new_seq + bg[50:50 + (120 - 50 - K)]
    pos = c.process(_sample("S-POS", [read], False))
    assert pos.status == POSITIVE_PENDING
    assert pos.total_hits == 1 and pos.max_risk == 4 and pos.min_site_id == new_id
    assert pos.panel_version == 1
    issued = c.approve_pending(pos.report_no)
    assert issued.status == POSITIVE_ISSUED


def test_qc_lock_alone_routes_to_rejection(workspace):
    """检出指标不动，单挂质控失败锁 => 质控拒收，且不消耗医师名额。"""
    c, store, rng = workspace["console"], workspace["store"], workspace["rng"]
    site = workspace["sites"][1]
    read = "".join(rng.choice(BASES) for _ in range(60)) + site["seq"]

    clean = c.process(_sample("S-QC-OK", [read], False))
    assert clean.status == POSITIVE_PENDING  # 名额 1/2
    locked = c.process(_sample("S-QC-LOCK", [read], True))
    assert locked.status == QC_REJECTED
    assert locked.total_hits == clean.total_hits  # 指标不动，仅锁不同
    assert c.quota_remaining == 1                 # 拒收不占名额


def test_quota_exhaustion_routes_to_queue(workspace):
    """名额用光后阳性样本进待审排队；相邻阴性样本不受影响照常签发。"""
    c, rng = workspace["console"], workspace["rng"]
    site = workspace["sites"][2]
    read = "".join(rng.choice(BASES) for _ in range(30)) + site["seq"]
    c.process(_sample("P1", [read], False))  # 名额 1/2
    c.process(_sample("P2", [read], False))  # 名额 2/2
    assert c.quota_remaining == 0
    queued = c.process(_sample("P3", [read], False))
    assert queued.status == REVIEW_QUEUED

    bg = "".join(rng.choice(BASES) for _ in range(100))
    neighbor = c.process(_sample("N1", [bg], False))  # 相邻阴性样本
    assert neighbor.status == NEGATIVE_ISSUED


def test_adjacent_clean_negative_sample_issues_normally(workspace):
    c, rng = workspace["console"], workspace["rng"]
    site = workspace["sites"][3]
    positive_read = "".join(rng.choice(BASES) for _ in range(40)) + site["seq"]
    c.process(_sample("BLOCKED", [positive_read], True))  # 拒收单
    bg = "".join(rng.choice(BASES) for _ in range(150))
    rep = c.process(_sample("NEIGHBOR", [bg], False))
    assert rep.status == NEGATIVE_ISSUED and rep.total_hits == 0
    assert c.quota_remaining == 2  # 拒收与阴性均不占名额


def test_old_panel_version_recheck(workspace):
    """旧版面板快照回查：被屏蔽位点在新版本无命中，按 v0 快照回查仍有命中。"""
    store, rng = workspace["store"], workspace["rng"]
    victim = workspace["sites"][5]
    read = "".join(rng.choice(BASES) for _ in range(20)) + victim["seq"]

    store.apply_round(2, {"adds": [], "upserts": [],
                          "deletes": [{"site_id": victim["site_id"]}]})
    # 当前（v1）面板扫描：屏蔽后零命中
    cur = store.native.scan([read])
    assert cur.total_hits == 0
    # v0 快照回查：历史位点仍在，命中应恢复
    snap = PanelStore.load_snapshot(store.archive_dir, 0)
    ref = ReferenceKernel()
    ref.build([RefSite(s.site_id, s.seq, s.risk) for s in snap.values()])
    old = ref.scan([read])
    assert old.total_hits == 1 and old.min_site_id == victim["site_id"]
    # 归档文件只读
    assert not os.access(os.path.join(store.archive_dir, "panel_v0.json"), os.W_OK)


def test_historical_reports_are_immutable(workspace):
    c, rng = workspace["console"], workspace["rng"]
    bg = "".join(rng.choice(BASES) for _ in range(80))
    rep = c.process(_sample("KEEP", [bg], False))
    raw = sqlite3.connect(os.path.join(workspace["tmp"], "clinic.db"))
    with pytest.raises(sqlite3.IntegrityError, match="不可涂改"):
        raw.execute("UPDATE reports SET status='X' WHERE report_no=?",
                    (rep.report_no,))
    with pytest.raises(sqlite3.IntegrityError, match="不可删除"):
        raw.execute("DELETE FROM reports WHERE report_no=?", (rep.report_no,))
    raw.close()
    # 原单内容分毫不改
    assert c.get_report(rep.report_no).status == NEGATIVE_ISSUED
    # 同一样本禁止重开
    with pytest.raises(ValueError):
        c.process(_sample("KEEP", [bg], False))


def test_panel_archive_cannot_be_overwritten(workspace):
    store = workspace["store"]
    with pytest.raises(PermissionError):
        store._archive(store.versions[0])


def test_report_carries_kernel_fields(workspace):
    c, rng = workspace["console"], workspace["rng"]
    site = workspace["sites"][7]
    read = "N" * 7 + site["seq"] + "".join(rng.choice(BASES) for _ in range(40))
    rep = c.process(_sample("FIELDS", [read], False))
    assert rep.first_pos == 7 and rep.first_read == 0
    assert rep.max_risk == site["risk"] and rep.min_site_id == site["site_id"]


def _sample(code, reads, locked):
    from console.review_console import Sample
    return Sample(sample_code=code, reads=reads, qc_locked=locked)
