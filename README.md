# 六万基因位点多模式精确匹配内核 + 临床检出复核台

定长 31 碱基、六万初始位点、八轮增补/屏蔽、单批四万条 200 碱基短读段的
精确多模式匹配系统。C++17 原生内核经 ctypes 供 Python 复核台调用，配纯
脚本参考解做严格正确性基准。

## 目录结构

```
kernel/
  fh_kernel.h      C ABI 接口（句柄、建库、八轮更新、平面/指针扫描、元数据查询）
  fh_kernel.cpp    两套视图 + 滚动扫描 + 布隆/标签阵列 + 墓碑重哈希
  native.py        ctypes 桥接，三层 ABI（整数键 / 字符串指针 / 平面零拷贝）
ref/
  reference_kernel.py  纯 Python 参考解（单射键 + dict 整键复核，性能分母）
console/
  panel.py         面板版本管理与只读快照归档（旧版回查）
  review_console.py  SQLite 复核台：质控锁/医师名额/历史单触发器守护
benchmarks/
  datagen.py       确定性数据：60k 位点、8 轮变动、40k 读段（含 N/短段/全 N）
  bench.py         五连测重压：p50/p99、阶段拆分、RSS、15x/250ms/180MB 门禁
  demo.py          端到端小样本走查
tests/             53 项 pytest（等价性 / 复核台 / 零碰撞专项）
design.md          架构权衡与零碰撞、N 断窗论证
```

## 快速开始

```bash
make                       # 编译 libfhkernel.so（-O3，单线程，无第三方依赖）
python3 -m pytest tests/ -q   # 53 项测试：四组视图×预滤组合对齐参考解
python3 benchmarks/demo.py    # 复核台端到端规则走查
python3 benchmarks/bench.py   # 六万×八轮×四万重压，连测五次出报告
```

## 核心正确性承诺

- **零哈希假阳**：31×2=62bit 单射编码不取模；槽位冲突一律整键复核。
- **N 立即断窗**：任何非 ACGT 字符清空滚动窗，绝不硬编成 A。
- **重叠全计**：逐碱基滑窗，每个满 31 的窗独立查询，重叠命中逐个计数。
- **八轮一致**：增补/改判/屏蔽后，两套视图结果与纯脚本参考解逐字段相等。
- **边界吻合**：短于 31、全 N、全屏蔽词典均与参考解一致（零命中）。

## 最近一次重压结果（单核，五次连测）

| 配置 | 单回 p50 | p99 | 加速比(vs 纯脚本) | 峰值 RSS | 索引常驻 |
| --- | --- | --- | --- | --- | --- |
| DENSE + 布隆预滤 | ~54 ms | ~58 ms | ~17.5x | ~86 MB | 2.36 MB |
| DENSE 纯开放寻址 | ~57 ms | ~57 ms | ~16.7x | ~86 MB | 4.46 MB |
| STRIDE + 布隆预滤 | ~57 ms | ~57 ms | ~16.7x | ~86 MB | 2.45 MB |

阶段耗时（均值，ms）：建词典 ~10、八轮更新 ~6、批量扫描 ~35、SQLite 落库 ~3。
门禁：单回 ≤250ms、加速 ≥15x、RSS ≤180MB，三套配置全部通过；数字随机器
负载波动，以 `bench.py` 实跑为准。

## 复核台状态机

```
样本质控锁置位            -> QC_REJECTED（拒收，不占医师名额）
锁解除 + 检出阳性 + 有名额 -> POSITIVE_PENDING（占名额，审批后 POSITIVE_ISSUED）
锁解除 + 检出阳性 + 无名额 -> REVIEW_QUEUED（排队，不占名额）
锁解除 + 阴性             -> NEGATIVE_ISSUED（直签，不占名额）
```

历史复核单由 SQLite BEFORE UPDATE/DELETE 触发器永久守护，面板快照只读
归档，旧版面板可随时回查。
