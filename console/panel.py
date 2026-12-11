"""临床面板版本管理。

每个复核轮次产生一个新版本；旧版本以不可变快照落盘（JSON），支持
"旧版面板回查"。当前版本同时驱动原生内核与 Python 参考面板，二者在
测试中互相印证。
"""
from __future__ import annotations

import json
import os
from dataclasses import dataclass, asdict

from kernel.native import NativeConfig, NativeKernel
from ref.reference_kernel import K, RefSite


@dataclass(frozen=True)
class PanelVersion:
    version: int
    kind: str          # initial / round
    round_no: int      # 0 表示初始建库
    added: int
    updated: int
    deleted: int
    active: int


class PanelStore:
    """面板生命周期：v0 初始建库，v1..v8 对应八轮临床复核变动。"""

    def __init__(self, archive_dir: str, native_cfg: NativeConfig | None = None):
        self.archive_dir = archive_dir
        os.makedirs(archive_dir, exist_ok=True)
        self.native = NativeKernel(native_cfg or NativeConfig())
        self._ref_sites: dict[int, RefSite] = {}
        self.versions: list[PanelVersion] = []

    # ---- 生命周期 ----------------------------------------------------------
    def build_initial(self, sites: list[dict]) -> PanelVersion:
        rows = [RefSite(s["site_id"], s["seq"], s["risk"]) for s in sites]
        self.native.build_flat(rows)
        self._ref_sites = {s.site_id: s for s in rows}
        v = PanelVersion(0, "initial", 0, len(rows), 0, 0, len(rows))
        self.versions.append(v)
        self._archive(v)
        return v

    def apply_round(self, round_no: int, op: dict) -> PanelVersion:
        adds = [RefSite(x["site_id"], x["seq"], x["risk"]) for x in op.get("adds", [])]
        ups = [RefSite(x["site_id"], x["seq"], x["risk"]) for x in op.get("upserts", [])]
        # 屏蔽序列在变动生效前从当前面板密排打包，随批一次跨界送入
        dels = [(x["site_id"], self._ref_sites[x["site_id"]].seq)
                for x in op.get("deletes", [])]
        self.native.update_flat(adds, ups, dels)

        for s in adds:
            self._ref_sites[s.site_id] = s
        for s in ups:
            self._ref_sites[s.site_id] = s
        for sid in dels:
            self._ref_sites.pop(sid, None)

        v = PanelVersion(len(self.versions), "round", round_no,
                         len(adds), len(ups), len(dels), len(self._ref_sites))
        self.versions.append(v)
        self._archive(v)
        return v

    # ---- 快照与回查 --------------------------------------------------------
    def _archive(self, v: PanelVersion) -> None:
        path = os.path.join(self.archive_dir, f"panel_v{v.version}.json")
        if os.path.exists(path):  # 版本号一经落档永久不可涂改
            raise PermissionError(f"面板版本已归档，禁止覆写: {path}")
        payload = {
            "version": asdict(v),
            "k": K,
            "sites": [{"site_id": s.site_id, "seq": s.seq, "risk": s.risk}
                      for s in sorted(self._ref_sites.values(),
                                      key=lambda x: x.site_id)],
        }
        with open(path, "w") as f:
            json.dump(payload, f)
        os.chmod(path, 0o444)  # 只读位，从文件系统层面固化历史面板

    @staticmethod
    def load_snapshot(archive_dir: str, version: int) -> dict[int, RefSite]:
        path = os.path.join(archive_dir, f"panel_v{version}.json")
        with open(path) as f:
            payload = json.load(f)
        return {s["site_id"]: RefSite(s["site_id"], s["seq"], s["risk"])
                for s in payload["sites"]}

    def close(self) -> None:
        self.native.close()

    @property
    def current_version(self) -> int:
        return self.versions[-1].version if self.versions else -1
