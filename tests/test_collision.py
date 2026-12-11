"""零碰撞专项回归：证明 62-bit 整键编码 + 整键复核根除哈希假阳。

背景：原方案用 32 位多项式滚动哈希，六万面板下生日界必然出现碰撞假阳。
本内核的 31×2=62 bit 编码是序列到整数的单射，哈希表槽位冲突一律整键
复核。这里既验证单射性本身，也构造"槽位冲突"压力下不产生任何假阳。
"""
from __future__ import annotations

import random

import pytest

from kernel.native import NativeConfig, NativeKernel, encode_seq
from ref.reference_kernel import K, RefSite, ReferenceKernel

BASES = "ACGT"


@pytest.fixture(params=[
    NativeConfig(0, 1), NativeConfig(0, 0),
    NativeConfig(1, 0), NativeConfig(1, 1),
])
def kernel(request):
    k = NativeKernel(request.param)
    yield k
    k.close()


def test_encoding_is_injective_over_random_mers():
    """62-bit 编码单射：海量互不相同的 31-mer 不得编码出重复键。"""
    rng = random.Random(31337)
    seen: dict[int, str] = {}
    for _ in range(200_000):
        s = "".join(rng.choice(BASES) for _ in range(K))
        k = encode_seq(s)
        assert 0 <= k < (1 << 62)
        prev = seen.get(k)
        assert prev is None or prev == s, f"编码碰撞: {prev} vs {s} -> {k}"
        seen[k] = s


def test_no_false_positive_under_table_collision_pressure(kernel):
    """刻意把表压到高负载制造大量槽位冲突，未收录探针必须零假阳。"""
    rng = random.Random(2024)
    used: set[str] = set()
    sites = []
    for i in range(2_000):
        s = "".join(rng.choice(BASES) for _ in range(K))
        while s in used:
            s = "".join(rng.choice(BASES) for _ in range(K))
        used.add(s)
        sites.append(RefSite(i, s, rng.randint(1, 4)))
    kernel.build(sites)
    ref = ReferenceKernel()
    ref.build(sites)

    # 两万条全新随机 31-mer 作为探针：均不在面板，命中数必须恒为 0
    probes = []
    for _ in range(20_000):
        s = "".join(rng.choice(BASES) for _ in range(K))
        while s in used:
            s = "".join(rng.choice(BASES) for _ in range(K))
        probes.append(s)
    got = kernel.scan(probes)
    want = ref.scan(probes)
    assert got.total_hits == 0 and want.total_hits == 0
    assert got.max_risk == 0 and got.min_site_id == -1


def _mer_from_key(key: int) -> str:
    """62-bit 键反推 31-mer：编码的逆运算，保证确定性构造碰撞对。"""
    chars = []
    for _ in range(K):
        chars.append(BASES[key & 3])
        key >>= 2
    return "".join(reversed(chars))


def test_low32_collision_does_not_fool_full_key_check(kernel):
    """构造一对低 32 位相同、高 30 位不同的键：只收录其一，另一个不得假阳。"""
    rng = random.Random(99)
    key_a = rng.getrandbits(62)
    # 高 30 位替换为不同值、低 32 位原样保留 => 必然低 32 位碰撞且整键不同
    key_b = ((key_a ^ 0x3fffffffffffffff) & ~0xffffffff) | (key_a & 0xffffffff)
    key_b &= (1 << 62) - 1
    assert key_b != key_a and (key_b & 0xffffffff) == (key_a & 0xffffffff)
    seq_a, seq_b = _mer_from_key(key_a), _mer_from_key(key_b)
    assert encode_seq(seq_a) == key_a and encode_seq(seq_b) == key_b

    kernel.build([RefSite(1, seq_a, 3)])
    res = kernel.scan([seq_b])
    assert res.total_hits == 0  # 低 32 位碰撞被整键复核拦下，无假阳
    # 收录的真身仍精确命中
    assert kernel.scan([seq_a]).total_hits == 1
