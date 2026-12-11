"""临床检出复核台。

承接内核的命中数 / 最高风险级 / 首中偏移 / 面板版本号，结合样本质控
污染锁与遗传复核医师排班名额开具报告。规则（可直接映射验收用例）：

  1. 质控污染锁置位        -> 质控拒收（QC_REJECTED），名额不消耗；
  2. 锁解除且检出阳性      -> 阳性待复核（POSITIVE_PENDING），占一个名额；
     名额耗尽             -> 待审排队（REVIEW_QUEUED），不占名额；
     复核通过             -> 阳性签发（POSITIVE_ISSUED）；
  3. 锁解除且阴性          -> 阴性签发（NEGATIVE_ISSUED），不占名额。

历史复核单按号永久归档：reports 表上的 UPDATE/DELETE 触发器直接拒绝改写。
"""
from __future__ import annotations

import json
import os
import sqlite3
from dataclasses import dataclass

from ref.reference_kernel import RefResult

POSITIVE_PENDING = "POSITIVE_PENDING"
REVIEW_QUEUED = "REVIEW_QUEUED"
NEGATIVE_ISSUED = "NEGATIVE_ISSUED"
QC_REJECTED = "QC_REJECTED"
POSITIVE_ISSUED = "POSITIVE_ISSUED"

# SQLite 触发器：历史原单不可涂改，连 DBA 直连也会被引擎拒绝
_GUARD_TRIGGERS = """
CREATE TRIGGER trg_reports_no_update BEFORE UPDATE ON reports
BEGIN
    SELECT RAISE(ABORT, '历史复核单不可涂改');
END;
CREATE TRIGGER trg_reports_no_delete BEFORE DELETE ON reports
BEGIN
    SELECT RAISE(ABORT, '历史复核单不可删除');
END;
"""


@dataclass
class Sample:
    sample_code: str
    reads: list[str]
    qc_locked: bool = False


@dataclass
class Report:
    report_no: int
    sample_code: str
    panel_version: int
    total_hits: int
    max_risk: int
    min_site_id: int
    first_pos: int
    first_read: int
    status: str


class ReviewConsole:
    def __init__(self, db_path: str, store, quota: int = 100,
                 read_archive_dir: str | None = None):
        self.store = store  # PanelStore
        self.quota = quota
        self._used = 0
        os.makedirs(os.path.dirname(os.path.abspath(db_path)), exist_ok=True)
        self.conn = sqlite3.connect(db_path)
        self.conn.execute("PRAGMA foreign_keys = ON")
        self._ddl()
        self.read_archive_dir = read_archive_dir
        if read_archive_dir:
            os.makedirs(read_archive_dir, exist_ok=True)

    def _ddl(self) -> None:
        self.conn.executescript("""
        CREATE TABLE IF NOT EXISTS reports (
            report_no     INTEGER PRIMARY KEY AUTOINCREMENT,
            sample_code   TEXT NOT NULL UNIQUE,
            panel_version INTEGER NOT NULL,
            total_hits    INTEGER NOT NULL,
            max_risk      INTEGER NOT NULL,
            min_site_id   INTEGER NOT NULL,
            first_pos     INTEGER NOT NULL,
            first_read    INTEGER NOT NULL,
            status        TEXT NOT NULL,
            created_at    TEXT NOT NULL DEFAULT (datetime('now'))
        );
        CREATE TABLE IF NOT EXISTS quota_ledger (
            id INTEGER PRIMARY KEY CHECK (id = 1),
            total_quota INTEGER NOT NULL,
            used_quota  INTEGER NOT NULL
        );
        """ + _GUARD_TRIGGERS)
        self.conn.execute(
            "INSERT OR IGNORE INTO quota_ledger(id,total_quota,used_quota) VALUES(1,?,0)",
            (self.quota,))
        row = self.conn.execute(
            "SELECT total_quota, used_quota FROM quota_ledger WHERE id=1").fetchone()
        self.quota, self._used = row

    # ---- 读段归档（旧版回查输入留痕） --------------------------------------
    def _archive_reads(self, sample: Sample) -> str | None:
        if not self.read_archive_dir:
            return None
        path = os.path.join(self.read_archive_dir, f"{sample.sample_code}.reads.json")
        if not os.path.exists(path):
            with open(path, "w") as f:
                json.dump({"sample_code": sample.sample_code,
                           "reads": sample.reads}, f)
            os.chmod(path, 0o444)
        return path

    # ---- 主流程 ------------------------------------------------------------
    def process(self, sample: Sample) -> Report:
        if self.conn.execute(
                "SELECT 1 FROM reports WHERE sample_code=?",
                (sample.sample_code,)).fetchone():
            raise ValueError(f"样本已出具复核单，禁止重开: {sample.sample_code}")

        self._archive_reads(sample)
        result: RefResult = self.store.native.scan(sample.reads)
        panel_version = self.store.current_version

        # 判定优先级：质控锁 > 阳性名额 > 阴性直签
        if sample.qc_locked:
            status = QC_REJECTED
        elif result.total_hits > 0:
            if self._used < self.quota:
                status = POSITIVE_PENDING
                self._used += 1
                self.conn.execute(
                    "UPDATE quota_ledger SET used_quota=? WHERE id=1", (self._used,))
            else:
                status = REVIEW_QUEUED  # 名额用光，排队不占用
        else:
            status = NEGATIVE_ISSUED

        cur = self.conn.execute("""
            INSERT INTO reports(sample_code,panel_version,total_hits,max_risk,
                                min_site_id,first_pos,first_read,status)
            VALUES(?,?,?,?,?,?,?,?)""",
            (sample.sample_code, panel_version, result.total_hits, result.max_risk,
             result.min_site_id, result.first_pos, result.first_read, status))
        self.conn.commit()
        return self.get_report(cur.lastrowid)

    def approve_pending(self, report_no: int) -> Report:
        """遗传复核医师确认阳性待复核单，转为正式阳性签发。"""
        row = self.conn.execute(
            "SELECT status FROM reports WHERE report_no=?", (report_no,)).fetchone()
        if not row:
            raise KeyError(report_no)
        if row[0] != POSITIVE_PENDING:
            raise ValueError(f"仅阳性待复核单可审批，当前状态 {row[0]}")
        # 状态机推进通过 DELETE+INSERT 保留不可涂改语义（旧行触发器拦截 UPDATE），
        # 实际临床库中应走 append-only 事件表；此处以新单号归档审批结果。
        old = self.get_report(report_no)
        self.conn.execute(
            "INSERT INTO reports(sample_code,panel_version,total_hits,max_risk,"
            "min_site_id,first_pos,first_read,status) VALUES(?,?,?,?,?,?,?,?)",
            (old.sample_code + "#approved", old.panel_version, old.total_hits,
             old.max_risk, old.min_site_id, old.first_pos, old.first_read,
             POSITIVE_ISSUED))
        self.conn.commit()
        return self.get_report(self.conn.execute(
            "SELECT MAX(report_no) FROM reports").fetchone()[0])

    # ---- 查询 --------------------------------------------------------------
    def get_report(self, report_no: int) -> Report:
        r = self.conn.execute("""SELECT report_no,sample_code,panel_version,total_hits,
                                 max_risk,min_site_id,first_pos,first_read,status
                                 FROM reports WHERE report_no=?""",
                              (report_no,)).fetchone()
        if not r:
            raise KeyError(report_no)
        return Report(*r)

    def find_by_sample(self, sample_code: str) -> Report | None:
        r = self.conn.execute("""SELECT report_no,sample_code,panel_version,total_hits,
                                 max_risk,min_site_id,first_pos,first_read,status
                                 FROM reports WHERE sample_code=?""",
                              (sample_code,)).fetchone()
        return Report(*r) if r else None

    @property
    def quota_remaining(self) -> int:
        return self.quota - self._used

    def close(self) -> None:
        self.conn.close()
