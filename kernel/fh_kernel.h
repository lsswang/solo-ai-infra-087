/*
 * fh_kernel.h —— 多模式精确匹配内核（C ABI，供 Python ctypes 跨界调用）
 *
 * 核心设计（参见 design.md）：
 *   1. 31 碱基定长窗，A/C/G/T 以 2 bit 编码，滚动后落入 64 位整数的低 62 位。
 *      映射单射 => 编码本身零碰撞；开放寻址槽位碰撞一律整键复核，杜绝哈希假阳。
 *   2. 两套物理索引视图：
 *      view 0 = DENSE  密排内存块（AoS：key|meta 同槽，原地墓碑 + 按轮紧致重哈希）
 *      view 1 = STRIDE 逆序跳步索引（SoA：key/meta 分置，逆向质数步探测；
 *                                     站点元数据按 id 步进直读，另附密排打包视图）
 *   3. 模糊碱基 N（及一切非 ACGT 字符）立即清空滚动窗，绝不硬编为 A。
 */
#ifndef FH_KERNEL_H
#define FH_KERNEL_H

#include <stdint.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

#define FH_K 31 /* 定长窗碱基个数 */
#define FH_MASK62 0x3fffffffffffffffull

/* 批量扫描聚合结果；28 字节，字段全为定宽整型，与 ctypes Structure 二进制对齐 */
typedef struct fh_result {
    uint64_t total_hits;     /* 总命中数（重叠窗逐窗计入） */
    int32_t  max_risk;       /* 最高临床风险等级 1..4；无命中为 0 */
    int32_t  min_site_id;    /* 最高风险同级中的最小位点号；无命中为 -1 */
    int32_t  first_pos;      /* 首次命中在该读段内的 0 基偏移；无命中为 -1 */
    int32_t  first_read;     /* 首次命中所在读段序号；无命中为 -1 */
} fh_result_t;

/* 句柄不透明化，内核内部持有具体视图对象 */
typedef struct fh_handle fh_handle_t;

/* 创建索引。view: 0=DENSE 密排视图, 1=STRIDE 逆序跳步视图；use_prefilter: 位图预滤开关 */
fh_handle_t *fh_create(int view, int use_prefilter);
void         fh_destroy(fh_handle_t *h);

/* 初始建词典（位点号可非连续）。返回 0 成功，负数为错误码 */
int fh_build(fh_handle_t *h, const int32_t *site_ids, const uint64_t *keys,
             const int32_t *risks, size_t n);

/* 字符串版建库/更新：编码下沉到原生侧，Python 仅跨界传字节指针数组，
 * 避免六万序列在解释器里逐字符 2-bit 编码的巨额编组开销。
 * 每个 seq 必须恰为 FH_K 个 ACGT 字符，否则返回 -4。 */
int fh_build_strings(fh_handle_t *h, const int32_t *site_ids,
                     char *const *seqs, const int32_t *risks, size_t n);
int fh_update_strings(fh_handle_t *h,
                      const int32_t *add_ids, char *const *add_seqs,
                      const int32_t *add_risks, size_t n_add,
                      const int32_t *up_ids, char *const *up_seqs,
                      const int32_t *up_risks, size_t n_up,
                      const int32_t *del_ids, char *const *del_seqs, size_t n_del);

/* 平面缓冲快路径：所有 31 碱基序列紧密拼成一块 n*FH_K 字节缓冲，
 * 内核按定长步长直读，Python 侧一次 bytes.join 即可完成编组，
 * 彻底消除数万个独立 c_char_p 对象的构造开销。buf 无需 NUL 结尾。 */
int fh_build_flat(fh_handle_t *h, const int32_t *site_ids,
                  const char *buf, const int32_t *risks, size_t n);

/* 整库批量建库：ids/risks 为调用方零拷贝交来的原始连续字节
 * （native endian int32），序列为 n*FH_K 平面缓冲；全程不回解释器。 */
int fh_build_bulk(fh_handle_t *h, const void *id_bytes, const char *seq_buf,
                  const void *risk_bytes, size_t n);
int fh_update_flat(fh_handle_t *h,
                   const int32_t *add_ids, const char *add_buf,
                   const int32_t *add_risks, size_t n_add,
                   const int32_t *up_ids, const char *up_buf,
                   const int32_t *up_risks, size_t n_up,
                   const int32_t *del_ids, const char *del_buf, size_t n_del);

/* 读段平面缓冲：定长步长 stride（≥ FH_K），共 nreads 条；
 * 短于 stride 的读段以 NUL 占位，内核遇 NUL 视同读段结束。 */
fh_result_t fh_scan_flat(fh_handle_t *h, const char *buf,
                         size_t nreads, size_t stride);

/* 八轮变动：整轮编成一批、单次跨界调用。
 * add 语义：位点号已存在（含墓碑）则报错码 -2；upsert 允许复活并改风险；
 * del 幂等，键由调用方随批密排打包传入，内核沿探测链直连、不做全表反查。
 * 批次结束统一做墓碑治理/重打包，避免逐条抖动。 */
int fh_update(fh_handle_t *h,
              const int32_t *add_ids, const uint64_t *add_keys, const int32_t *add_risks, size_t n_add,
              const int32_t *up_ids, const uint64_t *up_keys, const int32_t *up_risks, size_t n_up,
              const int32_t *del_ids, const uint64_t *del_keys, size_t n_del);

/* 批量扫描 nreads 条读段（每条为以 \0 结尾的 C 字符串），单线程。 */
fh_result_t fh_scan(fh_handle_t *h, char *const *reads, size_t nreads);

/* 常驻字节估算（索引槽位 + 站点元数据 + 预滤位图） */
uint64_t fh_resident_bytes(const fh_handle_t *h);
int      fh_active_count(const fh_handle_t *h);
int      fh_tomb_count(const fh_handle_t *h);

/* 按键直查活动 meta（risk<<27|id，活动位 0x80000000）；未命中返回 0。
 * 供 Python 侧在无需自行 2-bit 编码的前提下完成键->位点元数据解析。 */
uint32_t fh_lookup_meta(fh_handle_t *h, uint64_t key);

/* 编解码工具：31 碱基字符串 <-> 62-bit 键。含非 ACGT 字符返回 0 且 ok 置 0。 */
uint64_t fh_encode(const char *s, size_t len, int *ok);

#ifdef __cplusplus
}
#endif
#endif
