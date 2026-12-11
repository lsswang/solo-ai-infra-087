"""纯脚本参考解（reference kernel）。

刻意保持朴素：不引入任何原生加速，用 Python dict 承载面板，逐碱基滚动
2-bit 编码，遇 N 立即断窗。它与 C++ 内核共享同一套"单射整数键 + 整键复核"
语义，因此在正确性上可以作为严格对照基准；同时充当性能测试里的参照脚本。
"""
from __future__ import annotations

from dataclasses import dataclass

K = 31
MASK62 = (1 << 62) - 1
_CODE = {"A": 0, "C": 1, "G": 2, "T": 3}


@dataclass
class RefSite:
    site_id: int
    seq: str
    risk: int


@dataclass
class RefResult:
    total_hits: int = 0
    max_risk: int = 0
    min_site_id: int = -1
    first_pos: int = -1
    first_read: int = -1


class ReferenceKernel:
    """与原生内核同构的 Python 参考实现。"""

    def __init__(self) -> None:
        # key -> (site_id, risk, seq)，seq 留档便于人工核对
        self._panel: dict[int, tuple[int, int, str]] = {}
        self._by_id: dict[int, int] = {}  # site_id -> key，屏蔽时反查

    def build(self, sites: list[RefSite]) -> None:
        self._panel.clear()
        self._by_id.clear()
        for s in sites:
            key = self._encode(s.seq)
            assert key not in self._panel, f"参考面板键重复: {s.site_id}"
            self._panel[key] = (s.site_id, s.risk, s.seq)
            self._by_id[s.site_id] = key

    def add(self, site: RefSite) -> None:
        assert site.site_id not in self._by_id, f"位点号已存在: {site.site_id}"
        key = self._encode(site.seq)
        assert key not in self._panel, f"序列已被其他位点占用: {site.site_id}"
        self._panel[key] = (site.site_id, site.risk, site.seq)
        self._by_id[site.site_id] = key

    def upsert(self, site: RefSite) -> None:
        old = self._by_id.pop(site.site_id, None)
        if old is not None:
            self._panel.pop(old, None)
        key = self._encode(site.seq)
        self._panel[key] = (site.site_id, site.risk, site.seq)
        self._by_id[site.site_id] = key

    def delete(self, site_id: int) -> None:
        key = self._by_id.pop(site_id, None)
        if key is not None:
            self._panel.pop(key, None)

    @staticmethod
    def _encode(seq: str) -> int:
        assert len(seq) == K, f"核心序列必须恰为 {K} 碱基"
        k = 0
        for ch in seq:
            c = _CODE.get(ch.upper())
            assert c is not None, f"核心序列含非法碱基: {ch!r}"
            k = ((k << 2) | c) & MASK62
        return k

    @staticmethod
    def scan_reads(reads: list[str], panel: dict[int, tuple[int, int, str]]) -> RefResult:
        """无状态扫描，便于复核台对历史面板快照直接回查。"""
        r = RefResult()
        for rd, read in enumerate(reads):
            k, run = 0, 0
            for pos, ch in enumerate(read):
                c = _CODE.get(ch.upper())
                if c is None:          # N 或任何模糊碱基：清空重置，绝不硬编
                    k, run = 0, 0
                    continue
                k = ((k << 2) | c) & MASK62
                run += 1
                if run >= K:
                    hit = panel.get(k)  # dict 整键命中，天然无哈希假阳
                    if hit is not None:
                        sid, risk, _seq = hit
                        r.total_hits += 1
                        if r.total_hits == 1:
                            r.max_risk, r.min_site_id = risk, sid
                            r.first_pos, r.first_read = pos - K + 1, rd
                        elif risk > r.max_risk or (risk == r.max_risk and sid < r.min_site_id):
                            r.max_risk, r.min_site_id = risk, sid
        return r

    def scan(self, reads: list[str]) -> RefResult:
        return self.scan_reads(reads, self._panel)

    def snapshot(self) -> dict[int, tuple[int, int, str]]:
        return dict(self._panel)

    @property
    def active(self) -> int:
        return len(self._panel)
