"""第一重检验：密排块 / 逆序跳步两套原生视图与纯脚本参考解严格等价。

覆盖：零碰撞匹配、N 断窗（含"N 硬编成 A"回归断言）、重叠计数、八轮
增删屏蔽、短读段、全 N、全屏蔽词典、非连续位点号、同级最小位点号、
首中位置以及一轮随机化属性测试。
"""
from __future__ import annotations

import random

import pytest

from kernel.native import NativeConfig, NativeKernel
from ref.reference_kernel import K, RefResult, RefSite, ReferenceKernel

BASES = "ACGT"


def mer(rng: random.Random) -> str:
    return "".join(rng.choice(BASES) for _ in range(K))


def unique_mer(rng, used: set[str]) -> str:
    s = mer(rng)
    while s in used:
        s = mer(rng)
    used.add(s)
    return s


@pytest.fixture(params=[
    NativeConfig(view=0, use_prefilter=1),
    NativeConfig(view=0, use_prefilter=0),
    NativeConfig(view=1, use_prefilter=0),
    NativeConfig(view=1, use_prefilter=1),
], ids=["dense+prefilter", "dense-plain", "stride", "stride+prefilter"])
def kernel(request):
    k = NativeKernel(request.param)
    yield k
    k.close()


def make_ref(sites):
    ref = ReferenceKernel()
    ref.build(sites)
    return ref


def assert_same(native_res: RefResult, ref_res: RefResult) -> None:
    assert (native_res.total_hits, native_res.max_risk,
            native_res.min_site_id, native_res.first_pos,
            native_res.first_read) == (
        ref_res.total_hits, ref_res.max_risk, ref_res.min_site_id,
        ref_res.first_pos, ref_res.first_read)


def test_basic_hit_and_first_position(kernel):
    rng = random.Random(1)
    used: set[str] = set()
    sites = [RefSite(10, unique_mer(rng, used), 2),
             RefSite(20, unique_mer(rng, used), 4)]
    kernel.build(sites)
    ref = make_ref(sites)
    probe = sites[0].seq
    reads = ["".join(rng.choice(BASES) for _ in range(40)) + probe +
             "".join(rng.choice(BASES) for _ in range(9))]  # 长 80
    assert_same(kernel.scan(reads), ref.scan(reads))
    r1 = kernel.scan(reads)
    assert r1.total_hits == 1 and r1.first_read == 0
    assert r1.first_pos == 40  # 探针起点


def test_overlapping_hits_all_counted(kernel):
    """1 碱基错位的两条 31-mer：窗 0 与窗 1 各计一次，重叠命中不漏不重。"""
    rng = random.Random(2)
    s1 = mer(rng)
    # 确定性错位构造：read = s1 + 尾碱基，则 read[1:32] 与 s1 错开 1 位
    read = s1 + "A"
    s2 = read[1:32]
    sites = [RefSite(1, s1, 1), RefSite(2, s2, 3)]
    kernel.build(sites)
    ref = make_ref(sites)
    res = kernel.scan([read])
    assert_same(res, ref.scan([read]))
    assert res.total_hits == 2  # 窗 0 命中 s1，窗 1 命中 s2，重叠但各计一次
    assert res.first_pos == 0

    # 连续错位链：31 个相邻窗全部命中时，命中数必须等于窗数
    chain = "".join(rng.choice(BASES) for _ in range(60))
    chain_sites = [RefSite(100 + i, chain[i:i + K], 2) for i in range(30)]
    kernel.build(chain_sites)
    ref2 = make_ref(chain_sites)
    res2 = kernel.scan([chain])
    assert_same(res2, ref2.scan([chain]))
    assert res2.total_hits == 30


def test_n_resets_window_no_false_positive(kernel):
    """N 断窗回归：把 N 硬编成 A 会误报的场景，内核必须零命中。"""
    rng = random.Random(3)
    true_mer = mer(rng)
    # 污染读段：前 30 碱基 + N + 真实探针末位碱基。若 N 被当成 A，
    # 滑出的窗会恰好等于 true_mer（当 true_mer 第 31 位同尾且前面凑齐）。
    head = true_mer[:30]
    dirty = head + "N" + true_mer[30] + "".join(rng.choice(BASES) for _ in range(40))
    sites = [RefSite(7, true_mer, 4)]
    kernel.build(sites)
    ref = make_ref(sites)
    res = kernel.scan([dirty])
    assert_same(res, ref.scan([dirty]))
    assert res.total_hits == 0
    # N 之后干净区重新累计到满窗仍可正常命中
    clean_tail = true_mer
    ok_read = "N" * 5 + clean_tail
    res2 = kernel.scan([ok_read])
    assert_same(res2, ref.scan([ok_read]))
    assert res2.total_hits == 1 and res2.first_pos == 5


def test_short_reads_all_n_and_empty(kernel):
    rng = random.Random(4)
    used: set[str] = set()
    sites = [RefSite(i, unique_mer(rng, used), rng.randint(1, 4)) for i in range(50)]
    kernel.build(sites)
    ref = make_ref(sites)
    reads = ["", "A", "N" * 200, "ACGT", "N",
             "".join(rng.choice(BASES) for _ in range(K - 1)),
             "NNN" + sites[0].seq]
    assert_same(kernel.scan(reads), ref.scan(reads))
    assert kernel.scan(reads).total_hits == ref.scan(reads).total_hits == 1


def test_full_masking_empty_dictionary(kernel):
    rng = random.Random(5)
    used: set[str] = set()
    sites = [RefSite(i * 3 + 1, unique_mer(rng, used), rng.randint(1, 4))
             for i in range(40)]  # 非连续位点号
    kernel.build(sites)
    kernel.update(deletes=[s.site_id for s in sites])  # 全屏蔽
    ref = make_ref(sites)
    for s in sites:
        ref.delete(s.site_id)
    reads = [s.seq for s in sites] + [mer(rng) for _ in range(20)]
    res = kernel.scan(reads)
    assert_same(res, ref.scan(reads))
    empty = RefResult()
    assert_same(res, empty)
    assert kernel.active == 0


def test_eight_rounds_of_add_upsert_delete(kernel):
    rng = random.Random(6)
    used: set[str] = set()
    sites = [RefSite(i, unique_mer(rng, used), rng.randint(1, 4)) for i in range(300)]
    kernel.build(sites)
    ref = make_ref(sites)
    next_id = 10_000
    for rnd in range(8):
        adds = [RefSite(next_id + j, unique_mer(rng, used), rng.randint(1, 4))
                for j in range(40)]
        next_id += 40
        ups = [RefSite(s.site_id, s.seq, rng.choice([x for x in range(1, 5)
                                                      if x != s.risk]))
               for s in rng.sample(sites, 20)]
        dels = [s.site_id for s in rng.sample(sites, 25)]
        kernel.update(adds=adds, upserts=ups, deletes=dels)
        for a in adds:
            ref.add(a)
        for u in ups:
            ref.upsert(u)
        for d in dels:
            ref.delete(d)
        alive = {s.site_id: s for s in sites if s.site_id not in dels}
        for a in adds:
            alive[a.site_id] = a
        for u in ups:
            alive[u.site_id] = u
        sites = list(alive.values())

        reads = [unique_mer(rng, set()) for _ in range(60)]
        reads += [a.seq for a in adds[:10]]
        reads += [u.seq for u in ups[:10]]
        reads += ["N" * 10 + adds[0].seq, "A" * 30 + "N" + "T" * 60]
        assert_same(kernel.scan(reads), ref.scan(reads))
    assert kernel.active == ref.active


def test_tombstone_reuse_and_rehash_cycle(kernel):
    """反复增删同一批位点号，逼迫墓碑复用/紧致重哈希，结果始终与参考一致。"""
    rng = random.Random(7)
    used: set[str] = set()
    sites = [RefSite(i, unique_mer(rng, used), 1) for i in range(200)]
    kernel.build(sites)
    ref = make_ref(sites)
    for cycle in range(6):
        victims = [s for s in sites if s.site_id % 3 == cycle % 3]
        kernel.update(deletes=[v.site_id for v in victims])
        for v in victims:
            ref.delete(v.site_id)
        reborn = [RefSite(v.site_id, v.seq, rng.randint(1, 4)) for v in victims]
        kernel.update(upserts=reborn)
        for v in reborn:
            ref.upsert(v)
        reads = [v.seq for v in victims] + [mer(rng) for _ in range(30)]
        assert_same(kernel.scan(reads), ref.scan(reads))


def test_max_risk_and_min_site_tie_break(kernel):
    rng = random.Random(8)
    s_low = mer(rng)
    s_hi_a = mer(rng)
    s_hi_b = mer(rng)
    sites = [RefSite(101, s_low, 1), RefSite(505, s_hi_a, 4),
             RefSite(303, s_hi_b, 4)]
    kernel.build(sites)
    ref = make_ref(sites)
    read = s_hi_b + "GGG" + s_low + "GGG" + s_hi_a
    res = kernel.scan([read])
    assert_same(res, ref.scan([read]))
    assert res.max_risk == 4
    assert res.min_site_id == 303  # 同级 4 级中取最小位点号
    assert res.first_read == 0 and res.first_pos == 0


def test_randomized_property_equivalence(kernel):
    """随机化属性测试：随机面板 + 随机读段（含 N），逐轮比对。"""
    rng = random.Random(99)
    used: set[str] = set()
    sites = [RefSite(i, unique_mer(rng, used), rng.randint(1, 4))
             for i in range(500)]
    kernel.build(sites)
    ref = make_ref(sites)
    next_id = 5000

    def rand_read():
        alphabet = BASES + "N" * 2  # 约 1/3 概率混入 N
        length = rng.randint(0, 120)
        return "".join(rng.choice(alphabet) for _ in range(length))

    for rnd in range(10):
        if rnd % 2 == 0:
            adds = [RefSite(next_id + j, unique_mer(rng, used), rng.randint(1, 4))
                    for j in range(30)]
            next_id += 30
            kernel.update(adds=adds)
            for a in adds:
                ref.add(a)
        else:
            live = list(ref._by_id.keys())
            dels = rng.sample(live, min(40, len(live)))
            kernel.update(deletes=dels)
            for d in dels:
                ref.delete(d)
        reads = [rand_read() for _ in range(200)]
        # 再植入若干活动探针保证阳性样本存在
        for sid in rng.sample(list(ref._by_id.keys()), min(10, len(ref._by_id))):
            key = ref._by_id[sid]
            seq = ref._panel[key][2]
            reads.append(rand_read()[:50] + seq)
        assert_same(kernel.scan(reads), ref.scan(reads))
