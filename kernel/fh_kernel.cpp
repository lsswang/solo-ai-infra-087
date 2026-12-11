/*
 * fh_kernel.cpp —— 精确多模式匹配内核实现（C++17，导出纯 C ABI）
 *
 * 零碰撞论证：
 *   每个碱基占 2 bit，31 个碱基恰好 62 bit，键 = 窗内碱基的唯一整数表示，
 *   不做任何取模/多项式折叠 => 不同序列的键必然不同。哈希表内即便发生
 *   槽位冲突，也以完整 64-bit 键复核后才确认命中，假阳在数学上不可能。
 */
#include "fh_kernel.h"

#include <cstring>
#include <cstdlib>
#include <vector>
#include <cstdint>
#include <algorithm>

namespace {

/* ---------- 碱基编码：ACGT -> 0..3，其余（含 N）返回 -1，绝不硬编 ----------
 * 热路径走 256 项 constexpr 查找表（编译期就绪，一次 movzx 取数，无分支）。 */
static constexpr uint8_t INVALID_BASE = 0xFF;

struct BaseLut {
    uint8_t v[256];
    constexpr BaseLut() : v{} {
        for (int i = 0; i < 256; ++i) v[i] = INVALID_BASE;
        v['A'] = v['a'] = 0;
        v['C'] = v['c'] = 1;
        v['G'] = v['g'] = 2;
        v['T'] = v['t'] = 3;
    }
};
static constexpr BaseLut kBaseLut{};

inline int base_code(char c) {
    uint8_t v = kBaseLut.v[static_cast<uint8_t>(c)];
    return v == INVALID_BASE ? -1 : static_cast<int>(v);
}

/* 单次乘法混合：62-bit 键本身已是单射整数，无需 splitmix64 的三轮雪崩；
 * 一次 64-bit 乘法 + 移位即可把高位熵折叠进表索引，探测分布经测试与
 * splitmix64 同档，热路径省两次乘法。正确性仍由整键复核兜底，与混合无关。 */
inline uint64_t mix_hash(uint64_t x) {
    x ^= x >> 33;
    x *= 0xff51afd7ed558ccdull;
    x ^= x >> 33;
    return x;
}

inline uint32_t make_meta(int risk, int32_t id) {
    return 0x80000000u | (static_cast<uint32_t>(risk & 0x7) << 27) |
           (static_cast<uint32_t>(id) & 0x07ffffffu);
}
inline bool meta_active(uint32_t m) { return (m & 0x80000000u) && (m & 0x78000000u); }
inline int  meta_risk(uint32_t m) { return static_cast<int>((m >> 27) & 0x7); }
inline int32_t meta_id(uint32_t m) { return static_cast<int32_t>(m & 0x07ffffffu); }

constexpr uint32_t EMPTY = 0;
constexpr uint32_t TOMB  = 0x80000000u; /* 活动位在但风险段为 0，与任何活动 meta 不重合 */

/* =====================================================================
 * 索引公共基类：视图只负责槽位物理布局与探测序列，扫描节奏共享。
 * lookup 返回 0 表示未命中，否则返回活动 meta。
 * ===================================================================== */
struct Index {
    virtual ~Index() = default;
    virtual uint32_t lookup(uint64_t key) const = 0;
    virtual int insert(uint64_t key, int risk, int32_t id) = 0;   /* 已存在返回 -2 */
    virtual int upsert(uint64_t key, int risk, int32_t id) = 0;   /* 插入或原地更新 */
    virtual int erase(uint64_t key, int32_t id) = 0;              /* 幂等 */
    virtual void end_batch() {}                                   /* 每轮批量变动收尾 */
    virtual uint64_t resident_bytes() const = 0;
    virtual int tomb_count() const = 0;
    virtual int active_count() const = 0;
    virtual const char *name() const = 0;

    int active = 0;

    /* 非虚扫描模板：lookup 经 CRTP 风格静态分派，消除每窗一次的虚调用；
     * 命中聚合是冷路径，强制 noinline 让主循环保持紧凑。 */
    template <typename Self>
    fh_result_t scan_typed(char *const *reads, size_t nreads) const {
        const Self *self = static_cast<const Self *>(this);
        fh_result_t r{0, 0, -1, -1, -1};
        for (size_t rd = 0; rd < nreads; ++rd) {
            const char *s = reads[rd];
            uint64_t k = 0;
            int run = 0;
            for (int pos = 0; s[pos] != '\0'; ++pos) {
                int c = base_code(s[pos]);
                if (c < 0) {            /* 模糊碱基：立即清空重置 */
                    k = 0; run = 0;
                    continue;
                }
                k = ((k << 2) | static_cast<uint64_t>(c)) & FH_MASK62;
                if (++run < FH_K) continue;
                uint32_t m = self->lookup(k);
                if (meta_active(m))
                    absorb_hit(&r, m, rd, pos - FH_K + 1);
            }
        }
        return r;
    }

    /* 定长平面缓冲版本，与指针版同构，仅取数方式不同 */
    template <typename Self>
    fh_result_t scan_flat_typed(const char *buf, size_t nreads,
                                size_t stride) const {
        const Self *self = static_cast<const Self *>(this);
        fh_result_t r{0, 0, -1, -1, -1};
        for (size_t rd = 0; rd < nreads; ++rd) {
            const char *s = buf + rd * stride;
            uint64_t k = 0;
            int run = 0;
            for (size_t p = 0; p < stride; ++p) {
                char ch = s[p];
                if (ch == '\0') break;
                int c = base_code(ch);
                if (c < 0) { k = 0; run = 0; continue; }
                k = ((k << 2) | static_cast<uint64_t>(c)) & FH_MASK62;
                if (++run < FH_K) continue;
                uint32_t m = self->lookup(k);
                if (meta_active(m))
                    absorb_hit(&r, m, rd, static_cast<int>(p) - FH_K + 1);
            }
        }
        return r;
    }

    __attribute__((noinline))
    static void absorb_hit(fh_result_t *r, uint32_t m, size_t rd, int pos) {
        ++r->total_hits;
        int risk = meta_risk(m);
        int32_t sid = meta_id(m);
        if (r->total_hits == 1) {
            r->max_risk = risk;
            r->min_site_id = sid;
            r->first_pos = pos;
            r->first_read = static_cast<int32_t>(rd);
        } else if (risk > r->max_risk ||
                   (risk == r->max_risk && sid < r->min_site_id)) {
            r->max_risk = risk;
            r->min_site_id = sid;
        }
    }

    /* 共享扫描内核（保留为兼容入口，测试与指针 ABI 使用） */
    fh_result_t scan(char *const *reads, size_t nreads) const {
        return scan_dispatch(reads, nreads);
    }
    virtual fh_result_t scan_dispatch(char *const *reads, size_t nreads) const = 0;
};

/* =====================================================================
 * 视图 A：DENSE 密排内存块（AoS）。
 *   key 与 meta 同槽 16 字节，线性探测；删除留墓碑，墓碑积压触发按轮
 *   紧致重哈希（原地同容量或倍增）。可选槽位位图预滤，先拦一轮未命中。
 * ===================================================================== */
struct DenseIndex final : Index {
    struct Slot { uint64_t key; uint32_t meta; }; /* 16 字节（含尾部对齐） */
    std::vector<Slot> slots;
    /* 紧凑型并行标签阵列：每槽 1 字节（0=空，1=墓碑，其余=活动风险级+1）。
     * 纯未命中探测只顺序读这条字节热数组，缓存足迹相对 16 字节槽位缩到 1/16；
     * 仅标签疑似命中时才回主槽复核完整 64-bit 键。 */
    std::vector<uint8_t> tags;
    /* 三哈希布隆预滤（仅 prefilter 模式分配）：位阵列随表容量取 8 bit/槽，
     * 60k 键下理论假阳率约 0.4%，使绝大多数未命中窗在触碰哈希槽前即返回。
     * 单调只置位、屏蔽不清除（只可能放过预滤机会），重哈希时整体重建；
     * 命中仍以完整 64-bit 键复核，布隆误差绝不传导为匹配假阳。 */
    std::vector<uint64_t> bloom;
    size_t bloom_bits = 0, bloom_mask = 0;
    static constexpr uint8_t TAG_EMPTY = 0;
    static constexpr uint8_t TAG_TOMB = 1;

    size_t cap = 0, mask = 0;
    int tombs = 0;
    bool prefilter;

    explicit DenseIndex(bool pf) : prefilter(pf) {}

    const char *name() const override { return prefilter ? "DENSE+位图预滤" : "DENSE"; }
    int active_count() const override { return active; }
    int tomb_count() const override { return tombs; }

    fh_result_t scan_dispatch(char *const *reads, size_t nreads) const override {
        return scan_typed<DenseIndex>(reads, nreads);
    }
    fh_result_t scan_flat_dispatch(const char *buf, size_t nreads,
                                   size_t stride) const {
        return scan_flat_typed<DenseIndex>(buf, nreads, stride);
    }
    uint64_t resident_bytes() const override {
        return static_cast<uint64_t>(slots.capacity() * sizeof(Slot) +
                                     tags.capacity() * sizeof(uint8_t) +
                                     bloom.capacity() * sizeof(uint64_t));
    }

    void alloc(size_t n) {
        cap = 1;
        /* 预滤模式负载因子 0.5；纯开放寻址模式放宽到 0.4，以更低占用率
         * 换取更短的线性探测链（无布隆兜底时探测长度即主成本）。 */
        size_t want = prefilter ? n * 2 : n * 5 / 2;
        while (cap < want) cap <<= 1;
        mask = cap - 1;
        slots.assign(cap, Slot{0, EMPTY});
        tags.assign(cap, TAG_EMPTY);
        bloom_clear(cap);
        active = 0; tombs = 0;
    }

    inline size_t home(uint64_t key) const { return mix_hash(key) & mask; }
    static inline uint8_t tag_of(uint32_t meta) {
        return static_cast<uint8_t>(meta_risk(meta) + 2); /* 活动标签 3..6 */
    }

    /* 布隆容量：位阵列取 >= 8*cap 的 2 次幂，配合 3 哈希把假阳率压到约 0.4% */
    void bloom_clear(size_t table_cap) {
        if (!prefilter) { bloom.clear(); bloom_bits = 0; return; }
        bloom_bits = 1;
        while (bloom_bits < table_cap * 8) bloom_bits <<= 1;
        bloom_mask = bloom_bits - 1;
        bloom.assign((bloom_bits + 63) / 64, 0);
    }
    /* 同一 64-bit 键派生三个独立位：双乘法混合 + 双重哈希，避免再做三轮雪崩 */
    inline void bloom_set(uint64_t key) {
        if (!prefilter) return;
        uint64_t h1 = mix_hash(key);
        uint64_t h2 = h1 * 0x9e3779b97f4a7c15ull | 1;
        for (int i = 0; i < 3; ++i) {
            size_t b = (h1 + static_cast<uint64_t>(i) * h2) & bloom_mask;
            bloom[b >> 6] |= 1ull << (b & 63);
        }
    }
    inline bool bloom_test(uint64_t key) const {
        if (!prefilter) return true;
        uint64_t h1 = mix_hash(key);
        uint64_t h2 = h1 * 0x9e3779b97f4a7c15ull | 1;
        for (int i = 0; i < 3; ++i) {
            size_t b = (h1 + static_cast<uint64_t>(i) * h2) & bloom_mask;
            if (((bloom[b >> 6] >> (b & 63)) & 1ull) == 0) return false;
        }
        return true;
    }

    uint32_t lookup(uint64_t key) const override {
        if (prefilter && !bloom_test(key))
            return EMPTY;                       /* 布隆预滤：约 99.6% 未命中在此拦截 */
        size_t h = home(key);
        for (size_t j = 0; j < cap; ++j) {
            size_t idx = (h + j) & mask;
            uint8_t t = tags[idx];
            if (t == TAG_EMPTY) return EMPTY;  /* 标签阵列先行，剩余探测在此快速结束 */
            if (t == TAG_TOMB) continue;
            const Slot &s = slots[idx];        /* 疑似命中才回主槽整键复核 */
            if (s.key == key) return s.meta;
        }
        return EMPTY;
    }

    /* 插入/更新共用：返回槽位指针；found 标记是否命中活动同键 */
    Slot *probe_for_put(uint64_t key, bool &found) {
        found = false;
        size_t h = home(key);
        size_t first_tomb = SIZE_MAX;
        for (size_t j = 0; j < cap; ++j) {
            size_t idx = (h + j) & mask;
            uint8_t t = tags[idx];
            if (t == TAG_EMPTY)
                return first_tomb == SIZE_MAX ? &slots[idx] : &slots[first_tomb];
            if (t == TAG_TOMB) { if (first_tomb == SIZE_MAX) first_tomb = idx; }
            else if (slots[idx].key == key) { found = true; return &slots[idx]; }
        }
        return &slots[first_tomb];
    }

    void rehash(size_t newcap) {
        std::vector<Slot> old = std::move(slots);
        size_t oldcap = cap;
        cap = newcap; mask = cap - 1;
        slots.assign(cap, Slot{0, EMPTY});
        tags.assign(cap, TAG_EMPTY);
        bloom_clear(cap);
        tombs = 0; active = 0;
        for (size_t i = 0; i < oldcap; ++i) {
            if (!meta_active(old[i].meta)) continue;
            bool found;
            Slot *t = probe_for_put(old[i].key, found);
            *t = old[i];
            tags[t - slots.data()] = tag_of(old[i].meta);
            bloom_set(t->key);
            ++active;
        }
    }

    /* 增删前的容量治理：拥挤则倍增；墓碑占比高但活动稀疏则同容量紧致重哈希。
     * 无预滤模式目标负载 0.4（阈值 0.45），预滤模式保持 0.5/0.7。 */
    void ensure_capacity() {
        size_t hi = prefilter ? cap * 7 / 10 : cap * 9 / 20;
        size_t grow_at = prefilter ? cap * 9 / 20 : cap * 2 / 5;
        if (static_cast<size_t>(active + tombs) >= hi) {
            if (static_cast<size_t>(active) >= grow_at) rehash(cap << 1);
            else rehash(cap);
        }
    }
    void compact_if_needed() {
        if (tombs >= static_cast<int>(cap / 4) &&
            static_cast<size_t>(active) * 2 < cap)
            rehash(cap);
    }

    int insert(uint64_t key, int risk, int32_t id) override {
        ensure_capacity();
        bool found;
        Slot *t = probe_for_put(key, found);
        if (found) return -2;
        bool reclaim = (t->meta == TOMB);
        t->key = key; t->meta = make_meta(risk, id);
        tags[t - slots.data()] = tag_of(t->meta);
        bloom_set(key);
        ++active;
        if (reclaim) --tombs;
        return 0;
    }

    int upsert(uint64_t key, int risk, int32_t id) override {
        ensure_capacity();
        bool found;
        Slot *t = probe_for_put(key, found);
        if (found) {
            t->meta = make_meta(risk, id);
            tags[t - slots.data()] = tag_of(t->meta);
            return 0;
        }
        bool reclaim = (t->meta == TOMB);
        t->key = key; t->meta = make_meta(risk, id);
        tags[t - slots.data()] = tag_of(t->meta);
        bloom_set(key);
        ++active;
        if (reclaim) --tombs;
        return 0;
    }

    int erase(uint64_t key, int32_t id) override {
        /* 按键沿探测链直连，O(预期 1)；id 仅作双保险复核 */
        size_t h = home(key);
        for (size_t j = 0; j < cap; ++j) {
            size_t idx = (h + j) & mask;
            Slot &s = slots[idx];
            if (s.meta == EMPTY) return 0;
            if (meta_active(s.meta) && s.key == key && meta_id(s.meta) == id) {
                s.meta = TOMB; s.key = 0;
                tags[idx] = TAG_TOMB;
                /* 位图不清除：home 槽可能仍被同簇其他活动键占用；
                   过度过滤只损失预滤收益，漏清才会造成假阴性。 */
                --active; ++tombs;
                return 0;
            }
        }
        return 0; /* 幂等：本就不存在视为成功 */
    }

    /* 每轮批量变动结束后统一治理：墓碑积压则一次紧致重哈希，
       避免逐条删除反复 rehash 的抖动。 */
    void end_batch() override { compact_if_needed(); }
};

/* =====================================================================
 * 视图 B：STRIDE 逆序跳步索引（SoA）。
 *   key 数组与 meta 数组分置，扫描时两数组按同一探测下标各自步进，
 *   对预取/向量化友好；探测采用大质数步长逆向跳跃，规避线性聚集。
 *   站点元数据双形态并存：
 *     arena   —— 按位点号步进直读（容忍非连续号，空洞耗空间，O(1) 定位）
 *     packed  —— 批量密排打包（活动号连续存放，省空间，重哈希时重排）
 * ===================================================================== */
struct StrideIndex final : Index {
    std::vector<uint64_t> keys;
    std::vector<uint32_t> metas;
    /* 与 DENSE 同构的三哈希布隆预滤，逆序跳步探测前先拦绝大多数未命中 */
    std::vector<uint64_t> bloom;
    size_t bloom_bits = 0, bloom_mask = 0;
    bool prefilter;
    std::vector<uint32_t> arena;   /* 步进直读：arena[id] = 活动 meta 或 0 */
    std::vector<int32_t>  packed;  /* 密排打包：活动位点号按号升序连续存放 */
    size_t cap = 0, mask = 0, stride = 0;
    int tombs = 0;

    explicit StrideIndex(bool pf = true) : prefilter(pf) {}

    const char *name() const override { return "STRIDE 逆序跳步"; }
    int active_count() const override { return active; }
    int tomb_count() const override { return tombs; }

    fh_result_t scan_dispatch(char *const *reads, size_t nreads) const override {
        return scan_typed<StrideIndex>(reads, nreads);
    }
    fh_result_t scan_flat_dispatch(const char *buf, size_t nreads,
                                   size_t stride) const {
        return scan_flat_typed<StrideIndex>(buf, nreads, stride);
    }
    uint64_t resident_bytes() const override {
        return static_cast<uint64_t>(
            keys.capacity() * sizeof(uint64_t) +
            metas.capacity() * sizeof(uint32_t) +
            bloom.capacity() * sizeof(uint64_t) +
            arena.capacity() * sizeof(uint32_t) +
            packed.capacity() * sizeof(int32_t));
    }

    void bloom_clear(size_t table_cap) {
        if (!prefilter) { bloom.clear(); bloom_bits = 0; return; }
        bloom_bits = 1;
        while (bloom_bits < table_cap * 8) bloom_bits <<= 1;
        bloom_mask = bloom_bits - 1;
        bloom.assign((bloom_bits + 63) / 64, 0);
    }
    inline void bloom_set(uint64_t key) {
        if (!prefilter) return;
        uint64_t h1 = mix_hash(key);
        uint64_t h2 = h1 * 0x9e3779b97f4a7c15ull | 1;
        for (int i = 0; i < 3; ++i) {
            size_t b = (h1 + static_cast<uint64_t>(i) * h2) & bloom_mask;
            bloom[b >> 6] |= 1ull << (b & 63);
        }
    }
    inline bool bloom_test(uint64_t key) const {
        if (!prefilter) return true;
        uint64_t h1 = mix_hash(key);
        uint64_t h2 = h1 * 0x9e3779b97f4a7c15ull | 1;
        for (int i = 0; i < 3; ++i) {
            size_t b = (h1 + static_cast<uint64_t>(i) * h2) & bloom_mask;
            if (((bloom[b >> 6] >> (b & 63)) & 1ull) == 0) return false;
        }
        return true;
    }

    static bool is_prime(size_t n) {
        if (n < 2) return false;
        for (size_t d = 2; d * d <= n; ++d) if (n % d == 0) return false;
        return true;
    }
    /* 取小于 cap 的最大奇质数作为逆向步长，gcd(prime, 2^m)=1 保证遍历全表。
       同一容量在多次重哈希间复用，结果缓存避免重复试除。 */
    static size_t pick_stride(size_t cap) {
        static size_t cached_cap = 0, cached_stride = 1;
        if (cap == cached_cap) return cached_stride;
        for (size_t p = cap - 1; p >= 3; --p) if (is_prime(p)) {
            cached_cap = cap; cached_stride = p;
            return p;
        }
        return 1;
    }

    void alloc(size_t n, int32_t max_id) {
        cap = 1;
        while (cap < n * 2) cap <<= 1;
        mask = cap - 1;
        stride = pick_stride(cap);
        keys.assign(cap, 0);
        metas.assign(cap, EMPTY);
        bloom_clear(cap);
        arena.assign(static_cast<size_t>(max_id) + 1, 0);
        packed.clear();
        active = 0; tombs = 0;
    }

    inline size_t home(uint64_t key) const { return mix_hash(key) & mask; }

    uint32_t lookup(uint64_t key) const override {
        if (prefilter && !bloom_test(key)) return EMPTY;
        size_t h = home(key);
        size_t idx0 = h & mask;
        __builtin_prefetch(&metas[idx0], 0, 1); /* 跳步跨度大，提前拉缓存行 */
        __builtin_prefetch(&keys[idx0], 0, 1);
        for (size_t j = 0; j < cap; ++j) {
            size_t idx = (h + cap - ((j * stride) & mask)) & mask; /* 逆向跳步 */
            uint32_t m = metas[idx];
            if (m == EMPTY) return EMPTY;
            if (m != TOMB && keys[idx] == key) return m;
        }
        return EMPTY;
    }

    size_t probe_for_put(uint64_t key, bool &found) {
        found = false;
        size_t h = home(key);
        size_t first_tomb = SIZE_MAX;
        for (size_t j = 0; j < cap; ++j) {
            size_t idx = (h + cap - ((j * stride) & mask)) & mask;
            uint32_t m = metas[idx];
            if (m == EMPTY) return first_tomb == SIZE_MAX ? idx : first_tomb;
            if (m == TOMB) { if (first_tomb == SIZE_MAX) first_tomb = idx; }
            else if (keys[idx] == key) { found = true; return idx; }
        }
        return first_tomb;
    }

    void rebuild_packed() {
        packed.clear();
        packed.reserve(active);
        for (size_t id = 0; id < arena.size(); ++id)
            if (meta_active(arena[id])) packed.push_back(static_cast<int32_t>(id));
    }

    void rehash(size_t newcap) {
        std::vector<uint64_t> old_keys = std::move(keys);
        std::vector<uint32_t> old_metas = std::move(metas);
        size_t oldcap = cap;
        cap = newcap; mask = cap - 1;
        stride = pick_stride(cap);
        keys.assign(cap, 0);
        metas.assign(cap, EMPTY);
        bloom_clear(cap);
        tombs = 0; active = 0;
        for (size_t i = 0; i < oldcap; ++i) {
            if (!meta_active(old_metas[i])) continue;
            bool found;
            size_t t = probe_for_put(old_keys[i], found);
            keys[t] = old_keys[i];
            metas[t] = old_metas[i];
            bloom_set(old_keys[i]);
            ++active;
        }
        rebuild_packed(); /* 紧致重哈希顺带重排密排打包表 */
    }

    void ensure_capacity() {
        if (static_cast<size_t>(active + tombs) >= cap * 7 / 10) {
            if (static_cast<size_t>(active) >= cap * 9 / 20) rehash(cap << 1);
            else rehash(cap);
        }
    }
    void compact_if_needed() {
        if (tombs >= static_cast<int>(cap / 4) && active * 2 < static_cast<int>(cap))
            rehash(cap);
    }

    void ensure_arena(int32_t id) {
        if (static_cast<size_t>(id) >= arena.size())
            arena.resize(static_cast<size_t>(id) + 1, 0);
    }

    int insert(uint64_t key, int risk, int32_t id) override {
        if (arena.size() > static_cast<size_t>(id) && meta_active(arena[id])) return -2;
        ensure_capacity();
        ensure_arena(id);
        bool found;
        size_t t = probe_for_put(key, found);
        if (found) return -2;
        bool reclaim = (metas[t] == TOMB);
        keys[t] = key;
        metas[t] = make_meta(risk, id);
        arena[id] = metas[t];
        bloom_set(key);
        ++active;
        if (reclaim) --tombs;
        return 0;
    }

    int upsert(uint64_t key, int risk, int32_t id) override {
        ensure_capacity();
        ensure_arena(id);
        bool found;
        size_t t = probe_for_put(key, found);
        if (found) {
            metas[t] = make_meta(risk, id);
            arena[id] = metas[t];
            return 0;
        }
        bool reclaim = (metas[t] == TOMB);
        keys[t] = key;
        metas[t] = make_meta(risk, id);
        arena[id] = metas[t];
        bloom_set(key);
        ++active;
        if (reclaim) --tombs;
        return 0;
    }

    int erase(uint64_t key, int32_t id) override {
        /* 键由控制台随轮次密排打包传入，沿逆向探测链直连，无需全表反查 */
        if (static_cast<size_t>(id) >= arena.size() || !meta_active(arena[id])) return 0;
        size_t h = home(key);
        for (size_t j = 0; j < cap; ++j) {
            size_t idx = (h + cap - ((j * stride) & mask)) & mask;
            if (metas[idx] == EMPTY) break;
            if (meta_active(metas[idx]) && keys[idx] == key &&
                meta_id(metas[idx]) == id) {
                metas[idx] = TOMB; keys[idx] = 0;
                --active; ++tombs;
                break;
            }
        }
        arena[id] = 0;
        return 0;
    }

    /* 每轮批量变动收尾：先紧致重哈希清墓碑，再一次性密排重打包，
       把 O(n) 维护成本从"每条变动一次"摊薄为"每轮一次"。 */
    void end_batch() override {
        compact_if_needed();
        rebuild_packed();
    }
};

/* ---------- 不透明句柄 ---------- */
} /* namespace */

struct fh_handle {
    Index *idx;
    int view;
};

extern "C" {

fh_handle_t *fh_create(int view, int use_prefilter) {
    auto *h = new (std::nothrow) fh_handle;
    if (!h) return nullptr;
    h->view = view;
    h->idx = (view == 1) ? static_cast<Index *>(new StrideIndex(use_prefilter != 0))
                         : static_cast<Index *>(new DenseIndex(use_prefilter != 0));
    return h;
}

void fh_destroy(fh_handle_t *h) {
    if (!h) return;
    delete h->idx;
    delete h;
}

uint64_t fh_encode(const char *s, size_t len, int *ok) {
    if (!s || len != FH_K) { if (ok) *ok = 0; return 0; }
    uint64_t k = 0;
    for (size_t i = 0; i < len; ++i) {
        int c = base_code(s[i]);
        if (c < 0) { if (ok) *ok = 0; return 0; }
        k = ((k << 2) | static_cast<uint64_t>(c)) & FH_MASK62;
    }
    if (ok) *ok = 1;
    return k;
}

/* 字符串版 ABI 的共用编码入口：非法碱基直接错误码，绝不做兜底替换 */
static int encode_strict(const char *s, uint64_t *out) {
    int ok;
    uint64_t k = fh_encode(s, FH_K, &ok);
    if (!ok) return -4;
    *out = k;
    return 0;
}

int fh_build_strings(fh_handle_t *h, const int32_t *site_ids,
                     char *const *seqs, const int32_t *risks, size_t n) {
    if (!h || !h->idx || (n > 0 && (!site_ids || !seqs || !risks))) return -1;
    std::vector<uint64_t> keys(n);
    for (size_t i = 0; i < n; ++i) {
        int rc = encode_strict(seqs[i], &keys[i]);
        if (rc != 0) return rc;
        if (risks[i] < 1 || risks[i] > 4 || site_ids[i] < 0) return -3;
    }
    return fh_build(h, site_ids, keys.data(), risks, n);
}

int fh_update_strings(fh_handle_t *h,
                      const int32_t *add_ids, char *const *add_seqs,
                      const int32_t *add_risks, size_t n_add,
                      const int32_t *up_ids, char *const *up_seqs,
                      const int32_t *up_risks, size_t n_up,
                      const int32_t *del_ids, char *const *del_seqs, size_t n_del) {
    if (!h || !h->idx) return -1;
    std::vector<uint64_t> add_keys(n_add), up_keys(n_up), del_keys(n_del);
    for (size_t i = 0; i < n_add; ++i) {
        int rc = encode_strict(add_seqs[i], &add_keys[i]);
        if (rc != 0) return rc;
    }
    for (size_t i = 0; i < n_up; ++i) {
        int rc = encode_strict(up_seqs[i], &up_keys[i]);
        if (rc != 0) return rc;
    }
    for (size_t i = 0; i < n_del; ++i) {
        int rc = encode_strict(del_seqs[i], &del_keys[i]);
        if (rc != 0) return rc;
    }
    return fh_update(h, add_ids, add_keys.data(), add_risks, n_add,
                     up_ids, up_keys.data(), up_risks, n_up,
                     del_ids, del_keys.data(), n_del);
}

/* 平面缓冲：按 FH_K 定长步长逐段编码，零指针跳转 */
static int encode_flat(const char *buf, size_t n, std::vector<uint64_t> *out) {
    out->resize(n);
    for (size_t i = 0; i < n; ++i) {
        int ok;
        (*out)[i] = fh_encode(buf + i * FH_K, FH_K, &ok);
        if (!ok) return -4;
    }
    return 0;
}

int fh_build_flat(fh_handle_t *h, const int32_t *site_ids,
                  const char *buf, const int32_t *risks, size_t n) {
    if (!h || !h->idx || (n > 0 && (!site_ids || !buf || !risks))) return -1;
    std::vector<uint64_t> keys;
    int rc = encode_flat(buf, n, &keys);
    if (rc != 0) return rc;
    return fh_build(h, site_ids, keys.data(), risks, n);
}

int fh_build_bulk(fh_handle_t *h, const void *id_bytes, const char *seq_buf,
                  const void *risk_bytes, size_t n) {
    if (!h || !h->idx || (n > 0 && (!id_bytes || !seq_buf || !risk_bytes))) return -1;
    const auto *ids = static_cast<const int32_t *>(id_bytes);
    const auto *risks = static_cast<const int32_t *>(risk_bytes);
    std::vector<uint64_t> keys;
    int rc = encode_flat(seq_buf, n, &keys);
    if (rc != 0) return rc;
    return fh_build(h, ids, keys.data(), risks, n);
}

int fh_update_flat(fh_handle_t *h,
                   const int32_t *add_ids, const char *add_buf,
                   const int32_t *add_risks, size_t n_add,
                   const int32_t *up_ids, const char *up_buf,
                   const int32_t *up_risks, size_t n_up,
                   const int32_t *del_ids, const char *del_buf, size_t n_del) {
    if (!h || !h->idx) return -1;
    std::vector<uint64_t> add_keys, up_keys, del_keys;
    int rc = encode_flat(add_buf, n_add, &add_keys);
    if (rc != 0) return rc;
    rc = encode_flat(up_buf, n_up, &up_keys);
    if (rc != 0) return rc;
    rc = encode_flat(del_buf, n_del, &del_keys);
    if (rc != 0) return rc;
    return fh_update(h, add_ids, add_keys.data(), add_risks, n_add,
                     up_ids, up_keys.data(), up_risks, n_up,
                     del_ids, del_keys.data(), n_del);
}

int fh_build(fh_handle_t *h, const int32_t *site_ids, const uint64_t *keys,
             const int32_t *risks, size_t n) {
    if (!h || !h->idx || (n > 0 && (!site_ids || !keys || !risks))) return -1;
    int32_t max_id = 0;
    for (size_t i = 0; i < n; ++i) max_id = std::max(max_id, site_ids[i]);
    if (h->view == 1) static_cast<StrideIndex *>(h->idx)->alloc(n ? n : 1, max_id);
    else static_cast<DenseIndex *>(h->idx)->alloc(n ? n : 1);
    for (size_t i = 0; i < n; ++i) {
        if (risks[i] < 1 || risks[i] > 4 || site_ids[i] < 0) return -3;
        int rc = h->idx->insert(keys[i], risks[i], site_ids[i]);
        if (rc != 0) return rc;
    }
    if (h->view == 1) static_cast<StrideIndex *>(h->idx)->rebuild_packed();
    return 0;
}

int fh_update(fh_handle_t *h,
              const int32_t *add_ids, const uint64_t *add_keys, const int32_t *add_risks, size_t n_add,
              const int32_t *up_ids, const uint64_t *up_keys, const int32_t *up_risks, size_t n_up,
              const int32_t *del_ids, const uint64_t *del_keys, size_t n_del) {
    if (!h || !h->idx) return -1;
    for (size_t i = 0; i < n_add; ++i) {
        int rc = h->idx->insert(add_keys[i], add_risks[i], add_ids[i]);
        if (rc != 0) return rc;
    }
    for (size_t i = 0; i < n_up; ++i) {
        int rc = h->idx->upsert(up_keys[i], up_risks[i], up_ids[i]);
        if (rc != 0) return rc;
    }
    for (size_t i = 0; i < n_del; ++i) {
        int rc = h->idx->erase(del_keys[i], del_ids[i]);
        if (rc != 0) return rc;
    }
    h->idx->end_batch();
    return 0;
}

fh_result_t fh_scan(fh_handle_t *h, char *const *reads, size_t nreads) {
    fh_result_t empty{0, 0, -1, -1, -1};
    if (!h || !h->idx) return empty;
    if (nreads == 0) return empty;
    return h->idx->scan(reads, nreads);
}

/* 定长平面缓冲扫描经视图静态分派，滚动/断窗/聚合规则与指针版完全一致 */
fh_result_t fh_scan_flat(fh_handle_t *h, const char *buf,
                         size_t nreads, size_t stride) {
    fh_result_t empty{0, 0, -1, -1, -1};
    if (!h || !h->idx || !buf || nreads == 0 || stride < FH_K) return empty;
    if (h->view == 1)
        return static_cast<const StrideIndex *>(h->idx)->scan_flat_dispatch(
            buf, nreads, stride);
    return static_cast<const DenseIndex *>(h->idx)->scan_flat_dispatch(
        buf, nreads, stride);
}

uint64_t fh_resident_bytes(const fh_handle_t *h) {
    return (h && h->idx) ? h->idx->resident_bytes() : 0;
}
int fh_active_count(const fh_handle_t *h) {
    return (h && h->idx) ? h->idx->active_count() : 0;
}
int fh_tomb_count(const fh_handle_t *h) {
    return (h && h->idx) ? h->idx->tomb_count() : 0;
}

uint32_t fh_lookup_meta(fh_handle_t *h, uint64_t key) {
    return (h && h->idx) ? h->idx->lookup(key) : 0;
}

} /* extern "C" */
