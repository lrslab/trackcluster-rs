# 独立聚类命令的区域并行与调度统一修改意见

日期：2026-10-30。状态：待实施。

建议保持 `flow` 和 `clusterj_batch` 按 gene 并行，将独立 `clusterj` 和 `cluster` 的并行任务细化为现有的 locus，并共享有限数量 worker 的调度、进度和错误处理。目标是让同一染色体、同一链上的独立区域也能同时计算，同时保留聚类结果和各入口的失败策略。

基线为 `v0.3.2/main`（`6f8662e`）及当前工作区。实施前应固定包含相关未提交改动的对照版本，记录源码指纹，避免把其他功能改动算作本次差异。本文只提出修改方案，不代表功能已经实施。

## 1 现状与修改理由

| 入口 | 当前并行任务 | 任务内部 |
| --- | --- | --- |
| `flow` 两种 cluster mode | gene | 单线程调用聚类 |
| `clusterj_batch` | gene | 单线程调用聚类 |
| 独立 `clusterj` 和 `cluster` | 染色体与链方向组成的分区 | 按 span 拆成 locus，依次计算 |

`flow` 先去重、分配基因并准备各基因的输入；独立命令直接接受 BED12，不要求 gene 注释。[准备代码](../../src/flow/preparedir.rs)允许一个 read 分配给多个基因，因此把独立命令直接改成按 gene 拆分，会引入新的归属、复制和结果合并规则。

这里的 locus 指当前算法按染色体、链方向和 span 重叠关系形成的连通区域，由参考和 reads 共同确定。它不等同于注释中的 gene：一个 locus 可能包含多个重叠基因，一个 gene 也不保证只有一个几何区域。拆分必须复用现有边界规则，不能简单按 gene 名称、固定窗口或 read 数量切块。

现有 [clusterj](../../src/cluster/clusterj.rs) 和 [overlap](../../src/cluster/cluster_overlap.rs) 都已在分区内部独立处理 locus。因此可以把这一层循环提升为并行任务，而不重新定义聚类的比较范围。当输入只有一个染色体和链方向的分区时，当前即使设置多个线程也只有一个聚类 worker；细化任务后，多个独立 locus 可以使用不同 worker。

此外，两种独立聚类路径都使用 `recv().expect("worker hung up")`。需要将任务失败、任务 panic 和调度故障带着原始上下文传回调用方，并确保 worker 与 heartbeat 正常收尾。

## 2 修改范围与兼容性

本次调整任务调度和失败报告，不调整基因归属、read 去重、junction correction、SL 与末端保护、batching、合并阈值、计数和修饰分析语义。CLI 参数、默认值和结果文件 schema 保持不变。

- `flow` 与 `clusterj_batch` 保持 gene 任务，每个基因内部传入聚类线程数 `1`，不产生嵌套线程池。
- 独立命令继续接受没有 gene 注释的 BED12；不会隐式执行 `addgene` 或 `preparedir`。
- 独立 `clusterj` 保留现有 per-locus cap 和抽样规则；overlap 不借此新增 cap。flow 的 per-gene cap 和回标规则也保持原样。
- 不增加 `--parallel-by gene|locus` 等新的生物分区选项。`--threads` 继续控制最多同时计算的任务数量。
- 进度输出可以明确显示 `genes` 或 `loci`，以及正在计算的区域；已有机器可读的 flow 汇总字段保持兼容。
- 单个巨大 locus 仍作为一个任务。本次不能解决该区域内部的计算瓶颈，也不承诺减少全量 BED 输入的常驻内存。

## 3 独立命令按 locus 调度

### 3.1 任务规划

将当前分区处理拆成任务规划、单 locus 计算、结果汇总三个阶段。规划阶段沿用各算法现有的排序和 span 拆分规则，并生成稳定的任务编号。

每个任务至少保存原始分区编号、locus 编号、染色体、链、区间，以及有序的参考和 read 索引。计算所需的 `Track` 尽量在 worker 领取任务后建立，避免为全部待执行任务预先复制完整数据。原始 read 实例索引必须贯穿规划、聚类和汇总；不同记录即使 QNAME 相同，也不能在此阶段被去重或重新编号。

缺少参考锚点的 reads 仍按原规则归入 unused。只有参考、空输入、未知链等情况保持当前输出；不得因为没有普通计算任务而漏掉参考或已有的 unused 记录。

首版按稳定的任务顺序领取工作。较大任务优先等额外调度优化另行评估，避免同时改变过多行为。

### 3.2 单 locus 计算

`clusterj` 的任务边界必须是 junction correction **之前**的完整 locus。任务内部保留以下顺序：

1. 执行现有 locus 抽样。
2. 对完整 locus 进行 junction correction，记录 rare reads。
3. 沿用现有逻辑拆分 corrected loci。
4. 在各 corrected locus 上冻结末端支持度，再执行原有 batching 和合并。

不能为了增加任务数，提前按 batch 或外显子将一个 locus 切开；否则校正和末端保护的支持数会改变。

overlap 则在现有 locus 上执行原有 `batch_overlap_merge`。两种算法分别保留自己的内部步骤，只共享调度工具，不合并为一套聚类规则。

### 3.3 结果汇总与确定性

worker 完成顺序不得决定输出顺序。先按稳定任务编号恢复结果，再执行现有合并、身份校验和序列化。

特别保留两种算法不同的汇总作用域：当前 `clusterj` 在分区内收集所有 locus 结果后，再生成结构 ID、合并代表并计算 `name2` coverage；overlap 在每个 locus 内完成这些步骤。首版继续保留各自的作用域，不能仅为统一函数结构就把 coverage 计算移动到新的层次。

抽样必须沿用 `seed_for_locus(base_seed, &reads)` 及其现有 read 顺序。这个调用使用 locus 中的 reads 计算种子，不应改成参考加 reads，也不能加入 worker 编号、完成顺序或新任务编号。

## 4 共享执行工具与失败处理

建议增加私有执行模块，例如 `src/execution.rs`，仅封装有界 worker、任务上下文、结果收集和生命周期管理。它不读取 BED、不解释 gene、不决定抽样，也不持有 flow 的 manifest、计数和发布逻辑。不引入新的线程库或通用工作流框架。

执行工具需要支持借用只读输入、稳定任务编号及调用方选择的失败策略。活跃计算任务数不得超过 `min(threads, task_count)`；零任务应直接返回。单线程路径也经过同样的任务错误封装，避免线程数改变诊断质量。

| 调用方 | 任务失败后的处理 |
| --- | --- |
| 独立聚类 | 发现失败后停止领取新任务，等待已运行任务收尾，整体返回失败；未执行任务明确标为取消 |
| flow 默认 continue | 记录并排除失败 gene，继续其他 gene，保留现有汇总和退出策略 |
| flow strict | 仍完成现有基因批次和错误报告，再按 strict 策略失败；不改成首错立即终止 |
| 调度或基础设施故障 | 整体失败，不伪装成可忽略的 gene 错误 |

每个任务报告应包含任务类型、gene 或 locus key、计算阶段，以及原始错误链或 panic 文本。非字符串 panic 使用明确的占位说明。同一组已收集的失败按稳定任务编号排列，避免按通道到达顺序任意选择一个错误覆盖其余错误。取消的任务集合允许随并发进度不同，报告应明确列出取消数量。

`catch_unwind` 只包围任务计算，将可以展开的 panic 转为任务失败；不能吞掉失败并继续发布不完整的独立聚类结果。worker 线程本身的异常退出、通道断开和缺失结果，也必须作为错误处理。禁止用 `flatten()` 静默丢掉缺少的结果，或依靠固定接收次数等待永远不会送达的消息。

正常、失败和提前返回路径都必须停止并 join heartbeat 与 worker。调度队列被 poison 时不能无条件把不确定的状态当作有效队列继续执行。该机制不提供进程隔离，也不能恢复 `panic=abort`、进程被终止或内存耗尽导致的中止。

独立命令在全部聚类任务成功、结果校验完成后才进入发布阶段。聚类失败时，已有结果文件应保持原样；这不扩展现有多文件发布为跨文件事务。

### Rust 错误接口

现有 `try_cluster*` 和 `ClusteringConfig::cluster_gene` 返回 `ParameterError`，其含义主要是参数与输入身份错误。不能把运行时任务失败塞进 `InvalidIdentity`，或统一包装成“invalid clustering options”。

本次采用保留公开签名的兼容路线：增加私有的完整执行错误类型和内部入口，区分参数错误、任务错误、任务 panic 与基础设施错误。CLI 和 flow 使用这一内部入口，按 `Result` 处理运行失败；flow 将任务 panic 映射回既有的 panic 分类，避免改变错误统计。

已有公开函数转调同一个执行内核。参数错误继续按原类型返回；原来会 panic 的运行故障仍保留 panic 行为，但提供完整任务上下文。旧包装层只做错误适配，不另保留一套调度实现。若后续要向库调用者公开完整运行错误，应另行安排 API 迁移并更新 [Rust API 政策](../RUST_API.md)。

## 5 必需的回归测试

先固定修改前版本及相同参数下的输出，再比较修改后 `--threads 1/2/8`。两种聚类模式分别与自己的基线比较；不要求独立命令与 flow 互相产生相同结果，因为它们的准备与默认参数本就不同。

| 场景 | 必须验证的行为 |
| --- | --- |
| 单染色体同一链上的多个分离 locus | 任务确实进入多个 worker，结果与旧版本及新单线程结果一致 |
| 同染色体不同链、多个染色体 | 不发生跨链或跨区域合并，任务和输出顺序稳定 |
| 没有 gene 字段、`A\|\|B` 字段、重叠参考基因 | 不引入 gene 复制、重新赋值或额外去重 |
| 相同 QNAME 的多个实例，分别位于同一或不同 locus | 原始实例身份与成员去向守恒，不能仅按名称集合检查 |
| 空 reads、空参考、仅参考 locus、无参考锚点 reads | 返回值、参考保留及 unused 行为与基线一致 |
| junction correction 后 locus 再拆分 | 支持度、rare 分类和校正后的坐标保持一致 |
| SL 和 3′ 保护，跨 499/500/501-read 批次 | 沿用已有端点保护回归，不因任务切分丢失证据 |
| locus 抽样关闭、触发及边界，固定种子 | 保留和丢弃的 read 实例、isoform ID、映射与基线一致 |
| `name2` 为 none、coverage、full | coverage 数值、完整成员信息和序列化结果一致 |
| 单线程和多线程任务失败或 panic | 报告含任务 key 与原始原因，无死等、无部分结果发布，线程均收尾 |
| flow continue、strict、resume、count-only | gene 任务、错误分类、完成记录、旧失败产物排除和计数行为保持兼容 |

确定性检查应覆盖 isoform BED、read-to-isoform TSV、unused BED 和 rejected-read TSV；在同一输入、参数及种子下比较字节内容。stderr 中时间、任务完成先后和 heartbeat 内容不要求字节一致。flow 中源码指纹等版本信息允许更新，科学结果及统计含义必须一致。

并行性测试使用测试专用的同步门和超时，记录实际活跃任务数，证明单分区的多个 locus 能重叠执行且不超过线程上限。不要用“运行得更快”作为单元测试断言。故障注入只存在于测试代码，不增加生产环境变量或隐藏 CLI 开关。

主要扩展现有 `integration_clusterj.rs`、`integration_cluster_overlap.rs`、`integration_flow.rs` 和 `integration_clusterj_batch.rs`。执行工具自身补充有界并发、取消、缺失结果和异常收尾测试；迁移 flow 时也覆盖当前工作区的 `flow-gene` 路径。

## 6 性能验证

在同一台机器上使用 release 构建，固定输入、参数、种子、Rust 版本和源码版本，分别运行旧版本与新版本。每种设置至少重复五次，报告中位耗时、峰值 RSS、实际 worker 数及输出校验结果。

- 单染色体同链、多独立 locus：验证新增并行确实降低计算耗时；数据量应足以让聚类时间超过启动和输入读取开销。
- 少量较重 locus 加大量较轻 locus：检查任务负载分配和长尾。
- 单个巨大 locus：记录边界，不能靠改变抽样或拆散支持度来制造提速。
- 小输入及 `--threads 1`：检查规划和调度开销，稳定出现超过 10% 的耗时或峰值 RSS 退化时应先调查。

多线程的临时内存可能增加，应随线程数一起记录；不能把 worker 数限制宣传成严格的内存上限。性能数据放入实施记录，不把绝对耗时门槛加入普通 CI。

## 7 建议的实施顺序

| 阶段 | 交付范围 | 合入要求 |
| --- | --- | --- |
| PR1 统一独立聚类的执行与错误处理 | 增加私有执行工具及错误适配，先继续按现有染色体与链分区调度 | 正常输出不变；串行和并行故障都有原始上下文；无死等或部分发布 |
| PR2 将独立命令细化为 locus 任务 | 分别提取两种算法的单 locus 计算，保留原有汇总作用域 | 单分区多 locus 实际并行；全部结果等价、抽样及性能验收通过 |
| PR3 复用 gene 执行工具并完善说明 | 将 flow 的线程生命周期和任务封装迁入共享工具，领域统计仍留在 flow；更新 CLI、行为文档及 API 说明 | continue、strict、resume、count-only 和 flow-gene 回归通过，无嵌套线程池 |

每阶段单独可审阅、可回退。PR1 和 PR2 的成果不依赖重写 flow；PR3 只抽取已经证明共通的执行逻辑，不把 `ExecutionReport`、manifest 或 gene 错误策略搬进通用模块。

改动涉及 `src/cluster/clusterj.rs`、`src/cluster/cluster_overlap.rs`、`src/flow/executor.rs`、`src/flow/config.rs`、`src/flow/full.rs`、相关 CLI 适配，以及私有模块注册。文档更新覆盖 `docs/CLI.md`、`docs/behavior/cluster.md`、`docs/RUST_API.md` 和发布说明。

实施完成后运行定向回归，再通过现有 CI 要求的格式、Clippy、全量测试、benchmark 编译、rustdoc、打包和发布 smoke 检查。本文属于内部设计文档，沿用 `docs/design/**` 的发布排除规则，不加入用户安装产物。
