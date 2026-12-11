"""原生内核的 ctypes 跨界桥接层。

把 Python 的位点/读段数据编码为 C ABI 所需的连续缓冲，调用 libfhkernel.so；
跨边界传参与数据编组的耗时会被 benchmark 完整计入，不做体外循环。
"""
from __future__ import annotations

import array
import ctypes
import os
from dataclasses import dataclass

from ref.reference_kernel import K, MASK62, RefSite, RefResult

_CODE = {"A": 0, "C": 1, "G": 2, "T": 3}


class _CResult(ctypes.Structure):
    _fields_ = [
        ("total_hits", ctypes.c_uint64),
        ("max_risk", ctypes.c_int32),
        ("min_site_id", ctypes.c_int32),
        ("first_pos", ctypes.c_int32),
        ("first_read", ctypes.c_int32),
    ]


def encode_seq(seq: str) -> int:
    """与 C++ fh_encode 完全一致的 62-bit 2-bit 编码。"""
    if len(seq) != K:
        raise ValueError(f"核心序列必须恰为 {K} 碱基，收到 {len(seq)}")
    k = 0
    for ch in seq:
        c = _CODE.get(ch.upper())
        if c is None:
            raise ValueError(f"核心序列含非法碱基: {ch!r}")
        k = ((k << 2) | c) & MASK62
    return k


@dataclass
class NativeConfig:
    view: int = 0            # 0=DENSE 密排块, 1=STRIDE 逆序跳步
    use_prefilter: int = 1   # 仅 DENSE 视图生效


class NativeKernel:
    _lib = None

    @classmethod
    def _load(cls):
        if cls._lib is None:
            path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                                "libfhkernel.so")
            lib = ctypes.CDLL(path)
            lib.fh_create.restype = ctypes.c_void_p
            lib.fh_create.argtypes = [ctypes.c_int, ctypes.c_int]
            lib.fh_destroy.argtypes = [ctypes.c_void_p]
            lib.fh_encode.restype = ctypes.c_uint64
            lib.fh_encode.argtypes = [ctypes.c_char_p, ctypes.c_size_t,
                                      ctypes.POINTER(ctypes.c_int)]
            lib.fh_build.restype = ctypes.c_int
            lib.fh_build.argtypes = [ctypes.c_void_p, ctypes.POINTER(ctypes.c_int32),
                                     ctypes.POINTER(ctypes.c_uint64),
                                     ctypes.POINTER(ctypes.c_int32), ctypes.c_size_t]
            lib.fh_build_strings.restype = ctypes.c_int
            lib.fh_build_strings.argtypes = [
                ctypes.c_void_p, ctypes.POINTER(ctypes.c_int32),
                ctypes.POINTER(ctypes.c_char_p), ctypes.POINTER(ctypes.c_int32),
                ctypes.c_size_t]
            lib.fh_update_strings.restype = ctypes.c_int
            lib.fh_update_strings.argtypes = [
                ctypes.c_void_p,
                ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_char_p),
                ctypes.POINTER(ctypes.c_int32), ctypes.c_size_t,
                ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_char_p),
                ctypes.POINTER(ctypes.c_int32), ctypes.c_size_t,
                ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_char_p),
                ctypes.c_size_t]
            lib.fh_build_flat.restype = ctypes.c_int
            lib.fh_build_flat.argtypes = [
                ctypes.c_void_p, ctypes.POINTER(ctypes.c_int32),
                ctypes.c_char_p, ctypes.POINTER(ctypes.c_int32), ctypes.c_size_t]
            lib.fh_build_bulk.restype = ctypes.c_int
            lib.fh_build_bulk.argtypes = [
                ctypes.c_void_p, ctypes.c_char_p, ctypes.c_char_p,
                ctypes.c_char_p, ctypes.c_size_t]
            lib.fh_update_flat.restype = ctypes.c_int
            lib.fh_update_flat.argtypes = [
                ctypes.c_void_p,
                ctypes.c_char_p, ctypes.c_char_p,
                ctypes.c_char_p, ctypes.c_size_t,
                ctypes.c_char_p, ctypes.c_char_p,
                ctypes.c_char_p, ctypes.c_size_t,
                ctypes.c_char_p, ctypes.c_char_p, ctypes.c_size_t]
            lib.fh_scan_flat.restype = _CResult
            lib.fh_scan_flat.argtypes = [ctypes.c_void_p, ctypes.c_char_p,
                                         ctypes.c_size_t, ctypes.c_size_t]
            lib.fh_update.restype = ctypes.c_int
            lib.fh_update.argtypes = [
                ctypes.c_void_p,
                ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_uint64),
                ctypes.POINTER(ctypes.c_int32), ctypes.c_size_t,
                ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_uint64),
                ctypes.POINTER(ctypes.c_int32), ctypes.c_size_t,
                ctypes.POINTER(ctypes.c_int32), ctypes.POINTER(ctypes.c_uint64),
                ctypes.c_size_t,
            ]
            lib.fh_scan.restype = _CResult
            lib.fh_scan.argtypes = [ctypes.c_void_p,
                                    ctypes.POINTER(ctypes.c_char_p), ctypes.c_size_t]
            lib.fh_resident_bytes.restype = ctypes.c_uint64
            lib.fh_resident_bytes.argtypes = [ctypes.c_void_p]
            lib.fh_active_count.restype = ctypes.c_int
            lib.fh_active_count.argtypes = [ctypes.c_void_p]
            lib.fh_tomb_count.restype = ctypes.c_int
            lib.fh_tomb_count.argtypes = [ctypes.c_void_p]
            lib.fh_lookup_meta.restype = ctypes.c_uint32
            lib.fh_lookup_meta.argtypes = [ctypes.c_void_p, ctypes.c_uint64]
            cls._lib = lib
        return cls._lib

    def __init__(self, config: NativeConfig | None = None):
        self.cfg = config or NativeConfig()
        lib = self._load()
        self._h = lib.fh_create(self.cfg.view, self.cfg.use_prefilter)
        if not self._h:
            raise MemoryError("fh_create 返回空句柄")
        # 仅保留 site_id -> 原始序列字符串；62-bit 键的编码全部下沉 C++，
        # Python 热路径不做任何逐字符 2-bit 计算
        self._seq_by_id: dict[int, str] = {}

    def close(self) -> None:
        if self._h:
            self._load().fh_destroy(self._h)
            self._h = 0

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        self.close()

    @staticmethod
    def _check(rc: int) -> None:
        if rc != 0:
            raise RuntimeError(f"原生内核调用失败，错误码 {rc}")

    def build(self, sites: list[RefSite]) -> None:
        n = len(sites)
        ids = (ctypes.c_int32 * n)(*(s.site_id for s in sites))
        risks = (ctypes.c_int32 * n)(*(s.risk for s in sites))
        seq_buf = [s.seq.encode("ascii") for s in sites]
        seq_ptrs = (ctypes.c_char_p * n)(*seq_buf)
        # 字符串快路径：2-bit 编码在 C++ 侧完成，绕开解释器逐字符开销
        self._check(self._load().fh_build_strings(
            self._h, ids, seq_ptrs, risks, n))
        self._seq_by_id = {s.site_id: s.seq for s in sites}

    def update(self,
               adds: list[RefSite] | None = None,
               upserts: list[RefSite] | None = None,
               deletes: list[int] | None = None,
               delete_keys: list[int] | None = None) -> None:
        """整轮变动一次跨界。仅给位点号的测试直连路径走整数 ABI，
        屏蔽键由 C 侧 fh_encode 在内核边界即时编码（Python 不做 2-bit 计算）。"""
        lib = self._load()
        adds = adds or []
        upserts = upserts or []
        deletes = deletes or []
        if deletes:
            if delete_keys is None:
                delete_keys = [encode_seq(self._seq_by_id[sid]) for sid in deletes]
            self._update_integers(adds, upserts, deletes, delete_keys)
            return

        def pack(rows):
            n = len(rows)
            return (n,
                    (ctypes.c_int32 * n)(*(r.site_id for r in rows)),
                    (ctypes.c_char_p * n)(*(r.seq.encode("ascii") for r in rows)),
                    (ctypes.c_int32 * n)(*(r.risk for r in rows)))

        na, a_id, a_seq, a_risk = pack(adds)
        nu, u_id, u_seq, u_risk = pack(upserts)
        empty_id = (ctypes.c_int32 * 0)()
        empty_seq = (ctypes.c_char_p * 0)()
        self._check(lib.fh_update_strings(
            self._h, a_id, a_seq, a_risk, na, u_id, u_seq, u_risk, nu,
            empty_id, empty_seq, 0))
        for s in adds + upserts:
            self._seq_by_id[s.site_id] = s.seq

    def update_with_sequences(self,
                              adds: list[RefSite] | None = None,
                              upserts: list[RefSite] | None = None,
                              deletes: list[tuple[int, str]] | None = None) -> None:
        """生产路径：屏蔽项以 (site_id, seq) 随批密排打包，全程字符串零 Python 编码。"""
        lib = self._load()
        adds = adds or []
        upserts = upserts or []
        deletes = deletes or []

        def pack(rows):
            n = len(rows)
            return (n,
                    (ctypes.c_int32 * n)(*(r.site_id for r in rows)),
                    (ctypes.c_char_p * n)(*(r.seq.encode("ascii") for r in rows)),
                    (ctypes.c_int32 * n)(*(r.risk for r in rows)))

        na, a_id, a_seq, a_risk = pack(adds)
        nu, u_id, u_seq, u_risk = pack(upserts)
        nd = len(deletes)
        d_id = (ctypes.c_int32 * nd)(*(sid for sid, _ in deletes))
        d_buf = [seq.encode("ascii") for _, seq in deletes]
        d_seq = (ctypes.c_char_p * nd)(*d_buf)
        self._check(lib.fh_update_strings(
            self._h, a_id, a_seq, a_risk, na, u_id, u_seq, u_risk, nu,
            d_id, d_seq, nd))
        for s in adds + upserts:
            self._seq_by_id[s.site_id] = s.seq
        for sid, _ in deletes:
            self._seq_by_id.pop(sid, None)

    def _update_integers(self, adds, upserts, deletes, delete_keys) -> None:
        lib = self._load()

        def arr3(rows):
            n = len(rows)
            return (n,
                    (ctypes.c_int32 * n)(*(r.site_id for r in rows)),
                    (ctypes.c_uint64 * n)(*(encode_seq(r.seq) for r in rows)),
                    (ctypes.c_int32 * n)(*(r.risk for r in rows)))

        na, a_id, a_key, a_risk = arr3(adds)
        nu, u_id, u_key, u_risk = arr3(upserts)
        nd = len(deletes)
        d_id = (ctypes.c_int32 * nd)(*deletes)
        d_key = (ctypes.c_uint64 * nd)(*delete_keys)
        self._check(lib.fh_update(
            self._h, a_id, a_key, a_risk, na, u_id, u_key, u_risk, nu,
            d_id, d_key, nd))
        for s in adds + upserts:
            self._seq_by_id[s.site_id] = s.seq
        for sid in deletes:
            self._seq_by_id.pop(sid, None)

    def scan(self, reads: list[str]) -> RefResult:
        lib = self._load()
        n = len(reads)
        # 每条读段单独编码为 NUL 结尾字节串；指针数组本身即跨界入参
        buf = [r.encode("ascii") for r in reads]
        ptrs = (ctypes.c_char_p * n)(*buf)
        c = lib.fh_scan(self._h, ptrs, n)
        return RefResult(total_hits=c.total_hits, max_risk=c.max_risk,
                         min_site_id=c.min_site_id, first_pos=c.first_pos,
                         first_read=c.first_read)

    # ---- 平面缓冲快路径（benchmark / 大批量生产路径） ----------------------
    def build_flat(self, sites: list[RefSite]) -> None:
        """整库批量：id/risk 走 array 零拷贝字节，序列一次 join 密排。"""
        self.build_flat_raw([s.site_id for s in sites],
                            [s.seq for s in sites],
                            [s.risk for s in sites])
        self._seq_by_id = {s.site_id: s.seq for s in sites}

    def build_flat_raw(self, site_ids: list[int], seqs: list[str],
                       risks: list[int]) -> None:
        """原始字段快路径：直接消费 JSON 解出的平行列表，省掉 RefSite 装箱。"""
        n = len(site_ids)
        ids = array.array("i", site_ids)
        rsk = array.array("i", risks)
        flat = b"".join(s.encode("ascii") for s in seqs)
        self._check(self._load().fh_build_bulk(
            self._h, ids.tobytes(), flat, rsk.tobytes(), n))
        self._seq_by_id = dict(zip(site_ids, seqs))

    def update_flat(self, adds: list[RefSite], upserts: list[RefSite],
                    deletes: list[tuple[int, str]]) -> None:
        self.update_flat_raw(
            [a.site_id for a in adds], [a.seq for a in adds], [a.risk for a in adds],
            [u.site_id for u in upserts], [u.seq for u in upserts], [u.risk for u in upserts],
            deletes)
        for s in adds + upserts:
            self._seq_by_id[s.site_id] = s.seq
        for sid, _ in deletes:
            self._seq_by_id.pop(sid, None)

    def update_flat_raw(self,
                        add_ids: list[int], add_seqs: list[str], add_risks: list[int],
                        up_ids: list[int], up_seqs: list[str], up_risks: list[int],
                        deletes: list[tuple[int, str]]) -> None:
        """整轮变动原始字段快路径：三块零拷贝字节 + 平面序列缓冲，单次跨界。"""
        lib = self._load()

        def pack(ids, seqs, risks):
            n = len(ids)
            id_b = array.array("i", ids).tobytes()
            risk_b = array.array("i", risks).tobytes()
            buf = b"".join(s.encode("ascii") for s in seqs)
            return n, id_b, risk_b, buf

        na, a_id, a_risk, a_buf = pack(add_ids, add_seqs, add_risks)
        nu, u_id, u_risk, u_buf = pack(up_ids, up_seqs, up_risks)
        nd = len(deletes)
        d_id = array.array("i", (sid for sid, _ in deletes)).tobytes()
        d_buf = b"".join(seq.encode("ascii") for _, seq in deletes)
        self._check(lib.fh_update_flat(
            self._h, a_id, a_buf, a_risk, na, u_id, u_buf, u_risk, nu,
            d_id, d_buf, nd))
        for sid, seq in zip(add_ids, add_seqs):
            self._seq_by_id[sid] = seq
        for sid, seq in zip(up_ids, up_seqs):
            self._seq_by_id[sid] = seq
        for sid, _ in deletes:
            self._seq_by_id.pop(sid, None)

    def scan_flat(self, reads: list[str]) -> RefResult:
        """读段密排进定长平面缓冲。

        零拷贝编组：一次性分配 bytearray，用 memoryview 切片原地写入，
        空位天然以 NUL 填充（短读段占位），内核遇 NUL 即结束该读段。
        """
        if not reads:
            return RefResult()
        stride = max(K, max(len(r) for r in reads))
        n = len(reads)
        flat = bytearray(n * stride)  # 零值即 NUL 占位
        for i, r in enumerate(reads):
            mv = memoryview(flat)[i * stride: i * stride + len(r)]
            mv[:] = r.encode("ascii")
        c = self._load().fh_scan_flat(self._h, bytes(flat), n, stride)
        return RefResult(total_hits=c.total_hits, max_risk=c.max_risk,
                         min_site_id=c.min_site_id, first_pos=c.first_pos,
                         first_read=c.first_read)

    def scan_flat_zero_copy(self, reads: list[str]) -> RefResult:
        """零拷贝编组：单次分配 bytearray，逐读段切片写入（C 级 memmove，
        无 memoryview 对象开销），空位以 NUL 占位，缓冲地址直接跨界。"""
        if not reads:
            return RefResult()
        stride = max(K, max(len(r) for r in reads))
        n = len(reads)
        flat = bytearray(n * stride)  # 零值即 NUL 占位
        for i, r in enumerate(reads):
            flat[i * stride: i * stride + len(r)] = r.encode("ascii")
        c = self._load().fh_scan_flat(
            self._h, (ctypes.c_char * len(flat)).from_buffer(flat), n, stride)
        return RefResult(total_hits=c.total_hits, max_risk=c.max_risk,
                         min_site_id=c.min_site_id, first_pos=c.first_pos,
                         first_read=c.first_read)

    @property
    def resident_bytes(self) -> int:
        return self._load().fh_resident_bytes(self._h)

    @property
    def active(self) -> int:
        return self._load().fh_active_count(self._h)

    @property
    def tombs(self) -> int:
        return self._load().fh_tomb_count(self._h)
