# 单 gene 完整流程最终计划：`flow-gene`

- 状态：最终计划稿，待实施；已合并两轮审阅结论，修订记录见第 14 节。
- 日期：2026-10-18。
- 本次交付：只更新本 Markdown，不修改代码、测试、现有 CLI 或运行结果，不做 Git 跟踪或提交。

## 1. 目标与已确认需求

新增一个类似 `flow` 的单 gene 入口，用于测试、参数比较和数据挖掘。
用户提供一个只包含目标 gene 参考转录本的 bigg 文件，程序从完整 reads 中筛选
对应数据，然后完成 isoform finding、counting、annotation 和修饰分析。

已确认的输入含义：

- 单 gene bigg 是目标 gene 的参考转录本文件，不是预先提取好的 reads 文件。
- 一个 gene 可以包含多个 reference isoform，因此 bigg 可以有多行。
- 不要求用户提供 gene name，也不通过 gene name 在全量 annotation 中检索。
- 当前交付最终实施计划，不启动功能开发。

参数比较意味着同一个 gene 会被反复运行。设计需要让后续运行不必每次重新扫描
全量 reads（见 6.1）。

下文固定 v1 的设计约定；所有新增命令、参数和行为均尚未实现。现有代码的行为与
本计划要求新增的行为分别说明，不把设计约定当作已有功能。

## 2. 入口与输入约定

新增 `trackcluster flow-gene`。它是现有 `flow` 的单 gene 模式，不另建一条平行流水线：

- CLI 层用 clap `#[command(flatten)]` 复用 `flow::Args`，再加单 gene 专属参数。
  参数名、默认值和校验只有一份定义，不维护第二套科学参数默认值。
- 执行层调用同一个 `flow::run`（增加运行模式）。复用 clustering、assignment、count、
  desc、poly(A) 和修饰算法；新增单 gene 准备、修饰读取范围及对应的发布/校验约定。
- 不复制或另行拆出整套 poly(A)/修饰编排。共享调用链需要传递规范化 reference、
  选择 provenance、修饰范围和零 assignment 策略；修饰 generation 必须相应扩展。

| 输入 | 约定 |
| --- | --- |
| `--reference gene.bigg` | 必填；只含目标 gene 的参考转录本，保留完整 exon 结构 |
| `--reads reads.bigg` | 单样本完整 reads，与 `--manifest` 互斥 |
| `--manifest samples.tsv` | 一个或多个样本，沿用 `sample`、`reads`、可选 `group` 的格式 |
| `--output-root`、`--prefix` | 沿用现有输出目录和前缀规则 |
| `--gene-label`（新增，可选） | 只设置内部分析标签，不触发任何检索；用途见第 3 节 |
| `--selection-provenance`（新增，可选） | 复用 selected-reads 快照时，指定上一轮的 `<prefix>_selection.json`，校验等价性条件 |
| `--mod-manifest` | 可选；提供现有标准化修饰 observations、assay metadata 等输入 |
| `--mod-analysis-threshold` | 启用修饰分析时，每个 assay 必须显式给出阈值 |

部分 `flow` 参数在单 gene 下的处理：

| `flow` 参数 | 单 gene 模式 |
| --- | --- |
| `--strict-gene-errors` | 正常执行 clustering 时采用 strict 策略；不把该 CLI 标志无条件设为 true。count-only 不启用 clustering 的 strict 策略；显式传入该标志与 count-only 时沿用原有冲突报错 |
| `--downsample-gene` | 拒绝；它要求预先知道 gene ID。是否下采样由 `--max-reads-per-gene` 决定 |
| `--emit-pooled-reads` | 拒绝；它会写出全量 pooled reads，由第 6 节的 selected-reads 快照替代 |
| `--threads` | 接受公共参数，但 v1 单 gene clustering 的有效线程数固定为 1；记录 requested/effective 值，传入大于 1 时提示，不宣称有 gene 内并行加速 |
| `--prepare-fraction-read`、`--prepare-fraction-ref` | 用作目标筛选阈值，默认 `0.01`、`0.05` |
| 其余 clustering、platform preset、SL/末端证据、assignment、poly(A)、修饰参数 | 原样沿用 |

第一版只处理仓库当前支持的文本 bigGenePred-like / BED12 文件。
这里的 `.bigg` 不是二进制 bigBed；不增加 BED3/BED6 区域文件输入，以免把区域
错误解释成参考 exon 结构。坐标沿用 0-based、half-open。

修饰输入继续要求 manifest 模式和 `--assignment-mode unique`（与 `flow` 现有校验一致）。
只有一个样本时，使用一行 `samples.tsv` 即可运行完整的发现、计数和修饰流程。
`--reads` 模式可完成发现、计数和 annotation；第一版不额外引入修饰 sample 命名规则。

`--selection-provenance` 仅与正常运行的 `--reads` 或 `--manifest` 一起使用，与
`--count-only` 互斥。它声明本次输入是已有快照，程序必须执行 6.1 的验证。
未提供此参数时，输入按用户给定的 reads 数据集处理，不声称其等价于任何历史全量输入。

## 3. 单 gene 参考文件的解释

整份 reference bigg 定义一个分析单元，多个 reference isoform 参与同一次发现与计数。
不能直接沿用现有回退行为：gene ID 缺失时，`preparedir` 的 `reference_gene_field`
和 `addgene::gene_name` 都用 transcript name 代替 gene ID。一份单 gene 文件会因此
被拆成多个 gene，isoform 竞争、usage 分母和修饰比较都会改变。

输入校验：

1. 文件非空，BED/exon 结构有效，reference transcript ID 唯一。
2. 所有 reference transcript 位于同一染色体、同一个明确的 `+` 或 `-` 链。
3. 单 gene 的生物学归属由输入文件约定；仅凭坐标不能证明多条 transcript 属于同一 gene。
4. 缺失 gene metadata 允许通过。明确冲突的多个 gene ID 报错，用来发现混入其他 gene
   的 reference，而不是要求用户按 gene name 选择。单条记录的 gene 字段为 `A||B`
   也算冲突。别名等合理冲突用 `--gene-label` 解决，不需要改文件。

内部 gene 标签按以下优先级确定：

1. `--gene-label`：覆盖所有记录的标签，原始 metadata 记入映射。
2. 文件中一个一致的有效 gene ID：保留该值，并给缺失字段的 reference 补齐。
3. 全部缺失：使用由染色体、跨度和链生成的稳定本地标签，例如
   `locus_chr1_100_500_plus`，并明确记录为程序生成的分析标签。
   新增一条改变跨度的 reference isoform 会改变标签，进而改变下采样 seed 和
   per-gene 缓存键；需要固定标签时使用 `--gene-label`。

其他约定：

- 不把每条 reference 的 transcript ID 当作不同 gene ID。
- `--gene-label` 必须是一个有效的单一标签，不接受 `A||B`；它可以覆盖原始别名，
  但不绕过同染色体、同链、reference 结构和 transcript ID 的校验。
- 规范化只作用于派生副本；原始 reference、transcript ID 和 exon 坐标保持不变。
- 输出原始 metadata 到内部标签的映射，便于追溯；目录名继续使用现有安全路径编码。

### 3.1 所有下游阶段必须使用规范化副本

`run_full_flow` 当前在 count/desc 阶段会按 `opts.reference` 重新读取 reference。如果
继续使用缺少 gene ID 的原始文件，`desc` 的 gene 匹配会漏掉分类；fusion 判断中的
`add_gene` 还可能按 transcript name 回退，把同一 gene 的多条 reference 当成多个 gene。

因此：

- 规范化 reference 写入 gene 目录的 `<key>_gff.bed`，它是 clustering、unique assignment、
  count 的 gene 列、desc/fusion 和修饰 gene key 的唯一参考来源。
- 原始文件用于初始读取、校验、指纹和标签映射；形成规范化副本后，下游使用该副本。
- 验收要求缺失 gene ID 的多 isoform reference 仍产生完整的 desc/classification，
  且不因多条 reference 而产生错误 fusion 行。

## 4. Reads 筛选与去重

### 4.1 选择规则

在每个样本内部按 read ID 去重后，判断保留的 alignment 是否与至少一条目标
reference transcript 满足以下条件：

- 染色体相同、链完全相同。
- transcript span 有正长度重叠。
- 满足以下任一项：
  - span 判定：`overlap / read_span >= --prepare-fraction-read` 且
    `overlap / reference_span >= --prepare-fraction-ref`；
  - exon 判定：read 的 exon 碱基至少一半落在该 transcript 的 exon 内。
    长基因内的短 read（例如末端 exon 内的 3' 片段）不满足 span 判定，
    由这一项保留。对应 `selection_policy`
    `global_longest_first_span_or_exon_overlap_v2`。

沿用当前默认值 `0.01` 和 `0.05`，以及 `flow` 的去重规则：保留 exon 总长度
最大的 alignment；等长时保留输入中先出现的记录。

链的判定与 `preparedir` 一致：链为 `.` 的 read 不会匹配 `+`/`-` reference。
`selection.tsv` 单独统计这类 read，因为 cDNA 方向问题通常会在这里暴露。

逐条 reference 判断，命中任一条即可。不要仅用所有 reference 的最外侧边界形成
一个大窗口来判断，也不要要求 read 完全落在 reference 范围内。筛选基于 span，
不要求已知 junction 或纯 exon 重叠，以免在 discovery 前排除 intron retention、
部分 reads 或 novel isoform。保留选中 read 的完整结构，不裁剪坐标。

同一 read 命中多条 reference 仍只保留一个 molecule，不按命中条数重复计数。
跨样本同名 reads 则按不同 molecule 处理，沿用 `<sample>::<read_id>` 标识。

### 4.2 必须先全局去重，再决定是否选中

不能先删除区域外 alignment 再去重。例如，同一个 read 在目标区域有一条较短
alignment，在其他区域有一条较长 alignment；现有 `flow` 会保留较长的那条，
单 gene 入口也必须据此判断，不能把较短的目标区域 alignment 重新计入。

### 4.3 实现：两遍扫描，共用 `preparedir` 的判定代码

不直接调用 `preparedir`：输入超过 64 MiB 时它走 bucketed 路径，会把全部 reads 写成
256 个临时 bucket，并发布包含所有去重 reads 的 `_dedup.bed` 和未分配 reads 的
`_novel.bed`。单 gene 场景不需要这些全量/非目标数据副本。两遍扫描只读不写全量数据：

1. 第一遍扫描完整 reads，按 sample 收集"至少一条 alignment 满足目标筛选条件"的 read ID。
2. 第二遍扫描完整 reads，仅对这些候选 ID 的所有 alignment 执行原有最长记录去重。
3. 对去重胜出的记录重新执行目标筛选，得到最终 selected reads。
4. 按 `(chrom, tx_start, tx_end, name)` 排序（与 in-memory `preparedir` 的
   `sort_indices_by_coord` 相同），写出 gene 目录的 `<key>_nano.bed`，再进入 clustering。

判定逻辑不重新实现，而是从现有代码抽出共享：

- 去重比较：`exon_len`，只有严格更长才替换（`dedup_longest_by_name` 与 bucketed 路径共用的规则）。
- overlap 判定：span 重叠、两个比例阈值、链完全相同（`RefOverlapIndex::collect_gene_names` 使用的规则）。
- read 解析：两遍都使用与 `preparedir` 相同的 reader 和 `--invalid-read-policy skip|fail`。
  不做轻量解析，避免两遍对 malformed 行的判定不一致。malformed 审计只计入一次，
  写入现有 `<prefix>_rejected_reads.tsv`。
- sample 标记：`tagged_read_name`。

两遍扫描时都流式计算每个源文件的 SHA-256。两遍结果不一致时失败，不发布混合来源的
选择结果；该哈希同时作为 `<prefix>_selection.json` 的源输入指纹。先在 staging 中
完成规范化 reference、reads、统计及快照，再发布选择完成标记；不把中途写出的文件
视为已完成的可复用输入。

等价性用 proptest 验证，仿照现有 `in_memory_and_bucketed_preparation_are_equivalent`：
随机 reads（含多 alignment、等长、`.` 链）加单 gene reference 时，两遍选择的结果集合
必须等于使用相同规范化 reference 的 `prepare_dir` 为该 gene 生成的 `_nano.bed`。

这仍需要顺序扫描完整 BED 两遍；第一版不承诺索引式随机访问。主要收益是只保留目标
候选、只建立一个分析单元、只对这一个 gene 执行后续 clustering；重复运行的扫描成本
由 6.1 的快照工作流消除。

诊断明确区分原始 alignment 记录数与候选/选中 molecule 数，扫描计数只累计一遍。
本方案不保存所有区域外 read ID，因此不承诺计算“全基因组去重后未选中的 molecule
总数”；不能用原始行数减去 selected molecule 数来代替它。

### 4.4 邻近与嵌套 gene 的 reads

`0.01`/`0.05` 的阈值很宽松：同链邻近 gene 的 reads（UTR 重叠、read-through）、以及
跨越嵌套 gene 所在 intron 的宿主 gene reads 都会被选中。

- 全量 `flow` 中这类 read 同样进入目标 gene 目录，但 count 阶段按 read 被分配到的
  isoform 数平分（`count_by_read_to_isoform`）。确实在两个 gene 各获得一个 assignment
  的 molecule 各计 0.5；只有 span overlap 不保证最后产生 assignment。
  `desc` 可利用邻近 gene 的 reference 识别符合现有判据的 fusion。
- 单 gene unique 模式中，若该 read 获得 assignment，就以完整权重计入目标 gene 的
  isoform；只有一个 gene 的 reference 无法识别跨 gene fusion。

第一版不需要完整 annotation：`selection.tsv` 报告 span 超出 reference 合并跨度的
selected molecule 数（分 5'/3' 两侧）和最大超出长度，供用户检查边界延伸；文档中
写明该统计只表示几何越界，不是污染率：正常的末端延伸也会越界，完全落在目标跨度
内部的其他 gene reads 则可能不越界。5'/3' 按生物学链方向解释。
可选的 `--context-reference`（完整 annotation，用于其他 gene 命中和 fusion 的诊断）
推迟到后续版本。v1 不据此自动删除 reads，也不把“零越界”解释为“无污染”。

## 5. 完整处理流程

```text
单 gene reference bigg + 完整 reads / sample manifest
    -> 输入校验与 reference 标签规范化（派生副本）
    -> 两遍扫描：全局去重语义下的目标 reads 筛选
    -> 写入 gene 目录（_gff.bed / _nano.bed）、选择统计、provenance 和 per-sample 快照
    -> clusterj / cluster：发现目标 gene 的 isoform（v1 有效聚类线程数为 1）
    -> read-to-isoform assignment
    -> counts、sample/group usage、desc 等 annotation（使用规范化 reference）
    -> 可选 poly(A)
    -> 有 mod-manifest 时：observations 区域过滤、按 assignment 读取 coverage、修饰聚合/QC/design
    -> 有 mod-contrasts 时：执行指定 contrasts
    -> 发布完成状态与结果
```

### 5.1 Isoform finding

- 复用现有 `clusterj` / `cluster` 实现和各自参数。
- 所有选中 reads 与该 gene 的全部 reference isoform 共同参与发现。
- 多样本先进行 pooled discovery，再按 sample/group 计数。
- 支持 SL、junction correction、3' 末端支持等现有机制，不增加新的聚类算法。
- v1 单 gene clustering 保持单线程。两种现有算法都只在 `(chrom, strand)` 分区之间
  并行；本入口只有一个这样的分区，直接传入更多线程不会加速。验收检查实际有效线程数，
  不把“线程参数不同但输出一致”当作已实现并行的证据。真正的 gene 内并行另行设计。

### 5.2 Counting 与 annotation

- 默认使用现有 unique assignment，保留候选 mapping 和最终 unique mapping。
- 计数、usage、poly(A) 和修饰使用同一份最终 assignment。
- 未启用修饰和 poly(A) 时可沿用 fractional assignment；启用时必须 unique。
- sample/group 信息从原 manifest 保留，样本没有选中 reads 时也不删除该样本列。
- `desc` 等分类以规范化后的这个 gene 的参考为比较基准（3.1）。
- 单 gene 下每个 molecule 只在目标 gene 内分配，不存在跨 gene 分摊（与全量 flow 的差异见第 8 节）。

### 5.3 修饰分析

- 复用现有 normalized modification manifest 和 aggregation 接口。
- 不从 bigg 推断修饰概率；Dorado/m6Anet 导入继续使用已有命令。
- observations 中的 sample/read ID 必须与最终 assignment 一致，不重新编号。
- 只为目标 gene 的最终 isoform 生成修饰结果。

全基因组 observations 的处理：现有 aggregation 会把整份 observations 读入内存，并且
`mod_site_join_qc.tsv` 会为 observations 中出现的每个 site 生成一行。单 gene 运行若直接
使用全基因组 observations，会载入全基因组数据并输出全基因组 site QC。

#### 5.3.1 Observations 范围与 QC

v1 在读取 observations 时过滤，范围定义固定为 `selected_read_span_union_v1`：

- 使用所有样本**下采样前** selected reads 的 `(chrom, strand, [start, end))` 区间并集。
  合并重叠/相接区间，保留不相接区间之间的空隙；不用最外侧边界填满空隙，也不用
  reference 边界裁剪 reads 的延伸部分。该范围不随 clustering 或下采样参数变化。
- 区域内 site 的全部 observations 都保留，不管其 read 是否被选中或最终获得 assignment。
  因此同一 site 的 observation join QC 分母与完整输入一致；不能先按 assigned read ID
  过滤 observations，否则会丢掉未匹配记录并人为提高 site QC。
- 流式解析全部记录，执行基本格式、坐标、概率和 sample/assay 身份校验，再做区域判定。
  只在保留区域内执行现有去重及冲突重复检查、保存记录；继续接受现有 reader 支持的
  无序输入，不额外要求先排序全基因组 observations。
- 区域外记录不进入聚合，区域外重复的唯一性不在本次局部审计范围内。完整源文件仍取
  SHA-256 指纹；这不代表对区域外数据完成了全量语义验证。
- 按 sample/assay 在 `<prefix>.mod_region_filter.tsv` 记录 `source_rows`、
  `in_scope_rows`、`out_of_scope_rows`。三者按解析成功的数据行、去重前计数，满足
  `source_rows = in_scope_rows + out_of_scope_rows`；header 不计入，非法行仍按既有严格
  修饰解析规则报错。去重前/后的数量分别保留，避免与唯一 observation 数混淆。
- 单 gene 的 `mod_join_qc.tsv` 中，`input_rows` 表示区域内去重前输入，`valid_rows`
  沿用区域内 reader 的去重后语义。新增 `input_scope` 和 `join_status` 字段，并记录
  schema 版本；`mod_site_join_qc.tsv` 只列出保留区域的 site。全量 flow 的默认输出契约不变。
- `read_join_rate` 分母仍是最终 assigned reads。扫描时如发现已 assigned read 的
  observations 位于该范围外，报告 BED/observations 坐标或链不一致并失败，不能静默
  丢弃后声称 join QC 与完整输入等价。未 assigned reads 的区域外记录正常计入过滤统计。

#### 5.3.2 零 assignment 样本

现有 aggregation 对零分母返回 join rate `0.0`，随后会触发默认最低 join rate 检查。
所以“保留零 reads 样本”需要明确的单 gene 策略，不能仅写成沿用现有行为：

- 以最终 assignment 为准。某 sample 的 `assigned_reads == 0` 时，保留该 sample 及
  sample/assay QC 行，写 `join_status=no_assigned_reads`、`read_join_rate=NA`，仅跳过
  该项最低 read join rate 检查。不跳过格式、身份、assay、阈值和 strict 输入校验。
- 无 selected reads、有 selected reads 但未获得 assignment、下采样后不再有 assignment，
  都按上述规则处理。counts 保留零值；usage 分母为零时保留不可计算状态。
- 若其他输入形成了可报告的 site universe，保留对应的零证据记录；缺失的修饰比例、
  效应量和不可计算的比较为 `NA`，不伪造“0% 修饰”。没有 site universe 时，site/design
  表可只有表头，由 QC 明确解释原因。
- `assigned_reads > 0` 但没有匹配的 observations 属于 join 失败，仍按现有阈值和显式
  allow-low-join 参数处理，不自动豁免。这与真正的零 assignment 样本不同。

该策略通过显式运行模式传入共享 aggregation；普通 `flow` 和独立修饰命令的默认行为
不因新增入口而改变。

#### 5.3.3 Coverage BAM 与 FASTA

仅过滤 observations 不足以控制内存：现有 coverage reader 会保留整份 BAM 的 primary
alignments 和 read ID 集合。单 gene 模式新增受 assignment 约束的读取入口：

- 顺序扫描 BAM，只保存本 sample **所有最终 assigned molecules** 的 primary alignment。
  没有修饰 observations 的 assigned read 也必须保留，才能正确计算 `n_covering`、
  candidate/callable rate；不能只保留有修饰 call 的 reads。
- 保留所需 reads 的重复 primary 检查、缺失检查、染色体/链和 match block 校验，以及
  聚合阶段 observation 与实际覆盖的一致性检查。格式解码错误仍报错；不为区域外的
  无关 read ID 建立全量去重集合。在 `mod_region_filter.tsv` 同一 sample/assay 行记录
  BAM 扫描量、所需及保留 read 数；未提供 coverage 时这些字段为 `NA`，注明局部校验范围。
- FASTA 只校验保留 site 集合所需的位置；strict profile 的覆盖、FASTA、caller provenance
  和质量条件仍成立，不能因局部分析放宽。

v1 控制的是保留数据量，不承诺跳过全量 observations/BAM 的顺序 I/O，也不新增 BAM
索引依赖。内存随目标范围内 observations、最终 assigned reads 和 site 数增长。

#### 5.3.4 Generation 与结果发布

修饰范围、零 assignment 策略和过滤统计必须进入现有 generation 契约：

- generation 的 options/inputs 记录范围算法版本、准确区间、QC schema/零 assignment
  策略版本、`selection.json` 与 `_nano.bed` 指纹；继续记录完整源 observations、coverage
  BAM、manifest、isoform、mapping、FASTA 及现有其他输入的指纹。
- 新增输入参与执行前/后的稳定性校验，不能只在 selection 文件里记录而被修饰缓存忽略。
- `<prefix>.mod_region_filter.tsv` 作为受管理的 generation 输出，与 join QC、site QC、
  sites/design/contrasts 一起 staging、校验、记录哈希、发布；current pointer 最后发布。
  不允许新过滤统计配旧 site 表而仍被视为一个有效 generation。
- 失败时沿用现有 current pointer 失效/不发布规则；flat 文件不是有效性的依据。新增文件
  也纳入命名保留、旧结果识别和清理规则，避免同一 prefix 关闭修饰或切换模式后误读。

其他科学约定保持不变：未知/缺失值不能转成未修饰，计数的下采样 scale factor 不能用于
放大修饰 molecule/site 证据；contrasts 仅在提供明确 specification 时运行，保留现有
效应量与 `NA` p/q 值语义。没有 `--mod-manifest` 时明确报告修饰阶段未运行，不把核心
流程成功描述为修饰完成。

### 5.4 下采样

沿用 `flow` 的默认 cap，当前为 `--max-reads-per-gene 5000`，避免同名参数在两个命令中
有不同默认含义。测试、参数比较与数据挖掘示例显式使用 `0`，分析全部 selected reads。

不需要新增下采样记录：现有实现在内存中做 reservoir sampling，`<key>_nano.bed` 始终是
下采样前的完整 selected reads；per-gene `downsample.tsv` 已记录 `original_reads`、
`sampled_reads`、`target_reads`、`seed`、`scale_factor` 和输入指纹。核心计数沿用已有
缩放语义，修饰与 poly(A) 证据仍使用实际 assigned molecules。

注意 per-gene seed 由基础 seed 与 gene 标签的哈希组合而成（`seed_for_gene`），
reservoir 结果还取决于 `_nano.bed` 的记录顺序，所以标签和排序都会影响抽样结果。

## 6. 输出与可复现性

沿用现有 `flow` 的主要文件命名和结果 schema；单 gene 新增的诊断与 QC 扩展单独版本化。
pooled selected reads 保存在 gene 目录中，不在顶层另写一份 `<prefix>_selected_reads.bed`；
manifest 模式另存可直接输入的 per-sample 快照。

| 输出 | 用途 |
| --- | --- |
| `<key>/<key>_nano.bed` | 下采样前的 selected reads 快照（复用现有文件）；manifest 模式带 sample 前缀 |
| `<key>/<key>_gff.bed` | 规范化后的 reference |
| `<key>/run.json`、`downsample.tsv`、`rejected_reads.tsv` 等 | 复用现有中间文件和 completion manifest |
| `<prefix>_selected_reads/<sample-key>.bed`（新增，仅 manifest 模式） | 按 sample 拆分并恢复原始 read ID 的快照；零 selected reads 样本也保留空文件 |
| `<prefix>_selected_samples.tsv`（新增，仅 manifest 模式） | 指向上述快照的 manifest，保留 sample/group，可直接作为下次 `--manifest` |
| `<prefix>_selection.tsv`（新增） | 各 sample 的扫描/有效/`.` 链/目标染色体 alignment 数、候选 molecule 数、全局去重胜出记录不再符合筛选的 molecule 数、最终选中及几何越界 molecule 数 |
| `<prefix>_selection.json`（新增） | 版本、选择完成状态、源输入及所有快照指纹、筛选签名、标签映射、上游快照来源；详见 6.1 |
| `<prefix>_rejected_reads.tsv` | 复用现有 malformed read 审计 |
| `<prefix>_gene.txt`、`<prefix>_gene_paths.tsv` | 只包含一个分析单元及其安全路径映射 |
| `<prefix>_isoform.bed`、`<prefix>_unused.bed` | 发现的 isoform 与现有 unused 分类结果 |
| `<prefix>_read_to_isoform.tsv`、`<prefix>_read_to_isoform.unique.tsv` | 候选与最终 assignment |
| `<prefix>_isoform_count.csv` | 汇总计数 |
| `<prefix>.isoform_counts.matrix.tsv`、`<prefix>.isoform_usage.long.tsv` | 多样本 counts 与 gene 内 usage |
| `<prefix>.isoform_usage.group.tsv` | 有 group 时的汇总结果 |
| `<prefix>_desc.txt`、`_class4.txt`、`_fusion.txt`、`_class12.txt` | 沿用现有 annotation 输出 |
| `<prefix>.isoform_polya.tsv` 等 | 提供 poly(A) 输入时生成，沿用现有输出 |
| `<prefix>.mod_region_filter.tsv`（新增） | 修饰 observations 区域过滤统计和 coverage 读取量；纳入修饰 generation |
| `<prefix>.mod_join_qc.tsv`、`<prefix>.mod_site_join_qc.tsv` | 修饰关联审计 |
| `<prefix>.isoform_mod_sites.tsv`、`<prefix>.isoform_mod_design.tsv` | isoform/site 修饰结果和比较输入 |
| `<prefix>.isoform_mod_contrasts.tsv` | 提供 contrasts 时生成 |
| `<prefix>.mod.generations/`、`<prefix>.mod.current.json` | 沿用修饰结果 generation 与 current pointer |

不生成 `<prefix>_dedup.bed`、`<prefix>_novel.bed` 和 `<prefix>_pooled_reads.bed`；
实施时同一 prefix 下的旧文件不得被当作本次结果。区域外 reads 不写入
`<prefix>_unused.bed`，避免与“已选中但未用于 isoform”的语义混淆；源输入的扫描记录量
和目标候选 molecule 的去留由选择统计记录，计数单位见 4.3。

per-sample 快照与 `_nano.bed` 的重复存储是为直接重跑保留的明确成本，规模随目标 gene
测序深度增长；不假设每个 gene 都很小。
`--reads` 模式下 `_nano.bed` 本身就是原始 read ID，可直接作为下次的 `--reads`。

### 6.1 参数比较工作流

第一次运行扫描全量 reads；后续以快照作 `--reads` 或 `--manifest`，并显式提供
`--selection-provenance <上次的 selection.json>`。这是声明并验证与历史源输入的等价性，
不靠文件所在目录猜测来源。

`selection.json` 至少记录：

- `schema_version`、选择状态、工具/筛选策略版本、解析/invalid-read 策略、排序与去重规则。
- 原始及规范化 reference 的完整哈希、逐条 reference 的筛选签名、内部标签和原始 metadata 映射。
- 原始 reads/manifest 哈希、sample 身份及 group、两个筛选阈值；两遍扫描的稳定性校验结果。
- `_nano.bed`、`_gff.bed`、每个 per-sample 快照、生成的 sample manifest 的哈希和路径映射。
- 若本次输入也是快照，记录父 `selection.json` 的路径/哈希及它声明的历史源输入指纹。

筛选签名使用规范排序、去重后的逐条 `(chrom, strand, tx_start, tx_end)`，加筛选策略版本；
不能只保存 reference 的最外侧范围。增加一条更短的 reference 会改变比例阈值的分母，
即使最外侧范围不变，也可能需要原快照中不存在的 reads。

验证与重跑约定：

1. 上次选择必须已完成；验证所供输入确实是该 provenance 记录的快照，sample 身份及
   per-sample 文件哈希必须匹配，生成 manifest 本身也受哈希保护。不接受被改写的快照
   冒充原始选择结果；本次两遍扫描得到的哈希必须与父 provenance 匹配，不能仅检查扫描前
   的文件。零样本空文件不能省略，sample 前缀不能重复添加。
2. 新 reference 的筛选签名必须相同，两个 `--prepare-fraction-*` 阈值均不得小于产生
   该快照时的阈值；解析和去重策略须兼容。满足条件时，快照里的全局胜出 alignment
   仍是完整源输入的胜出记录，重新筛选与扫描**当时的**完整源输入等价。
3. reference 的 exon/转录本 metadata 可以改变，但不得改变上述 span 签名；实际完整
   reference 指纹仍进入本次 clustering/annotation。`--gene-label` 可以显式改变并记录，
   同时接受 novel ID、seed 和缓存键随之变化。
4. 放宽任一阈值、改变 reference span 签名、sample 身份或相关策略时，拒绝声称等价并
   要求回到全量 reads。v1 不尝试证明不同 reference 范围之间的子集关系。
5. 新 output root 必须与快照所在的旧 output root 分离，遵守现有输入/输出保护。
   快照复用不重读或重算原始全量 reads 的哈希，因此只能追溯历史来源，不能证明当前
   磁盘上的原始全量文件仍未变化。
6. 标准 sample manifest 格式保持不变；本轮 group 按输入 manifest 保留。需要修改 group
   时先以完整输入重新建立 provenance，或将修改后的快照作为普通输入运行，后者不声明
   历史全量等价性。修饰 observations 仍按 5.3 读取，v1 不提供 observations 快照。

## 7. 失败、重跑与缓存行为

- 参考文件无效、跨染色体/链、参数不兼容、manifest 身份冲突：尽早报错。
- 全部样本最终选中 reads 为零：报错，不启动 clustering 或修饰分析；报错前先写出
  `selection.tsv` 和 `selection.json`，状态为 `no_selected_reads`，不是可复用的成功选择。
  错误信息提示常见原因：染色体命名不一致
  （`chr1` 与 `1`）、reads 链为 `.`、基因组版本不一致。
  部分样本为零时保留样本列和空快照；修饰按 5.3.2 的最终 assignment 规则处理。
- 核心单 gene 处理失败时整条命令失败，不适用多 gene 流程的"跳过该 gene 后继续"。
- 修饰失败时不发布新的修饰 current pointer；不能把旧 flat 文件当作本次完整结果。
- 支持 `--force` 和 `--count-only`，沿用已有冲突检查：二者互斥，显式
  `--strict-gene-errors` 与 count-only 互斥。单 gene 的正常运行 strict 策略不注入
  count-only，否则会导致该模式无法使用。
- 普通重跑总是重新执行选择，与现有 `flow` 每次重新 prepare 的做法一致。`_nano.bed`
  和 `_gff.bed` 完成发布后，由 `run.json` 的输入及配置哈希决定是否复用 clustering 结果。
  不设单独的选择缓存，是为减少缓存状态和失效规则；哈希全量文件与解析筛选并非同等成本。
  参数比较优先使用 6.1 的快照。
- `--count-only` 不读取或哈希源 reads 的内容。它需要已完成的 selection 与 gene 产物，
  校验当前 reference 规范化后的结果和标签、既有筛选配置，以及 `_nano.bed`/`_gff.bed`
  与 selection/run manifest 中的指纹；失败时要求重新完整运行。manifest 模式仍需提供
  sample manifest，以校验 sample/group 和修饰输入身份，但不据此重新扫描 reads。
- count-only 使用已保存的 discovery 配置；CLI 未显式给出的 preset、筛选、下采样和
  clustering 默认值不得覆盖它。显式传入与既有产物冲突的 discovery 参数时报错，要求
  完整运行；实施时需保留参数的显式/默认来源。assignment、计数、修饰及 contrasts
  参数按各自阶段重新执行和校验，不把 count-only 当作更改 discovery 的捷径。
- 缓存按阶段区分：选择依据变化需重新选择；clustering 的输入/参数变化需重新发现；
  assignment 参数变化需重新分配；修饰 profile/threshold/contrasts 变化使相应下游
  generation 失效。线程请求数和进度显示不作为科学配置变更。
- count-only 与快照复用都不检测历史全量 reads 是否变化；这项限制写入正式文档。
- 继续遵守 output-root 所有权、路径编码、输入输出不互相覆盖和原子发布规则。
  内部生成的选读结果通过内部准备结果传递，不伪装成外部输入重新调用公开 CLI。

## 8. 与全量 `flow` 的一致性边界

相同原始输入、目标 reference、参数和 gene 标签下，单 gene 模式保留原有去重、
clustering 和 assignment 算法语义。但单 gene 结果不一定等于全量结果的简单切片，
差异来源如下：

1. 跨 gene 分摊：全量 flow 在每个 gene 目录内各自做 unique 选择后合并，
   `count_by_read_to_isoform` 再按 read 出现的 isoform 数平分。确实在两个 gene 各获得
   assignment 的 molecule，在全量计数中各计 0.5，在单 gene 计数中计 1.0。
   修饰 aggregation 要求一个 read 对应唯一 isoform；全量 mapping 若含跨 gene 多重
   assignment，会被修饰阶段拒绝，不能把 count 的 1/k 规则外推为修饰证据分摊。
2. fusion：只有一个 gene 的 reference 无法识别 fusion（4.4）。
3. 下采样：seed 依赖 gene 标签，reservoir 结果依赖 `_nano.bed` 顺序。全量 flow 中，
   输入不超过 64 MiB 时走 in-memory 路径，per-gene reads 按坐标排序；超过时走 bucketed
   路径，per-gene reads 按哈希 bucket 顺序写出，不排序。所以开启下采样时，只有标签和
   顺序都相同才可比。

验收时分三类比较：

1. 目标与其他 gene 无 read 共享的 fixture，`--max-reads-per-gene 0`，`--gene-label`
   设为全量 flow 中的 gene ID：目标 isoform、mapping、counts 和修饰数值应与全量
   `flow` 一致。修饰比较使用符合 join 条件、BED/observations/coverage 坐标一致的输入；
   逐 site QC 分母也应一致。运行时间、路径、hash manifest、全量 QC 输入统计与单 gene
   的零 assignment 状态不要求字节一致。无下采样时覆盖小文件和 bucketed 大文件路径。
2. 开启下采样时，只用小于 64 MiB 的 fixture（in-memory 路径）并使用相同标签比较。
3. 重叠 gene 或跨区域多 alignment fixture：检查明确规定的全局去重语义和
   1.0 与 1/k 的计数差异，不以全量 count 切片作为唯一真值。

全量 flow 下采样结果可能随准备路径变化（是否超过 64 MiB），这是现有行为，不在本计划
修复范围内。v1 单 gene 统一排序并记录规则，保证自身重复运行的可复现性。

## 9. 推荐代码落点与实施顺序

| 位置 | 计划职责 |
| --- | --- |
| `src/cli/mod.rs`、新增 `src/cli/flow_gene.rs` | 注册入口；flatten `flow::Args`，增加 `--gene-label`、`--selection-provenance`，保留参数来源并拒绝不适用组合 |
| `src/cli/flow.rs` | `run` 接收模式；复用 poly(A)/修饰编排，传递 reference、修饰范围、零 assignment 策略及 generation 输入 |
| `src/flow/full.rs` | `FullFlowOptions` 增加准备模式；规范化 reference 贯穿下游；strict 仅作用于正常 clustering；校验 count-only，记录 requested/effective threads |
| 新增 `src/flow/single_gene.rs` | reference 规范化、两遍选择、selection artifacts、per-sample 快照及 provenance 等价性校验 |
| `src/flow/preparedir.rs`、`src/annotate/addgene.rs` | 抽出共享的去重比较与 overlap 判定，供两条路径共用，行为不变 |
| `src/io/mod_calls.rs`、`src/io/coverage.rs` | 流式区域筛选 observations；按完整 assignment 集合读取 coverage；保留相应校验与统计 |
| `src/cli/mod_aggregate.rs`、`src/modification/aggregate.rs` | 传递局部范围、零 assignment 策略和 QC schema；普通模式默认行为不变 |
| `src/modification/generation.rs` | 扩展 scope/options/inputs；把过滤统计纳入 staging、哈希、发布及 stale-output 校验 |
| `src/flow/artifact_layout.rs`、`artifact_manifest.rs`、`path_key.rs` | 新 artifacts 的保留名称、路径编码和 count-only 校验 |
| 新增 `tests/integration_flow_gene.rs` | 新入口的端到端与边界测试 |
| `docs/CLI.md`、`docs/PIPELINE.md`、`README.md` | 功能实现后的正式用法与输出说明 |

建议按以下顺序实施，每一步都有可检查的结果：

1. 按第 12 节固定的 v1 决策定义 CLI 模式、selection/QC schema 和阶段输入契约。
2. 从 `preparedir` 抽出共享判定代码，不改变行为，运行相关现有测试。
3. 实现 reference 规范化、两遍选择、selection artifacts 和快照校验，加入 proptest。
4. 接入 `run_full_flow`：规范化 reference 贯穿下游；验证单样本、多样本、两种 cluster
   mode、有效线程数和 count-only，避免正常运行 strict 策略污染 count-only。
5. 接入修饰 observations/coverage 局部读取、零 assignment 策略和 generation 扩展，
   验证 sample/read join、strict 条件、逐 site 分母和 contrasts。
6. 完成失败恢复、阶段失效、快照参数比较工作流及现有 `flow` 的相关回归验证。
7. 更新正式文档及 changelog；提供一份可直接运行的最小示例。

第一版不增加新的 modification caller、catalog filtering 算法、跨 gene 联合定量、
基于 gene name 的检索、真正的 gene 内并行和 `--context-reference`，也不修改现有
`flow` 的科学默认值。

## 10. 验收标准

- [ ] 含多条 reference isoform 的单 gene bigg 只产生一个分析单元。
- [ ] gene metadata 缺失时仍可完成流程，transcript ID 不导致拆 gene。
- [ ] 缺失 gene ID 的多 isoform reference 产生完整 desc/classification，且不产生错误 fusion；count 和修饰使用同一规范化 reference。
- [ ] `--gene-label` 可覆盖原始标签冲突，但参数本身不能为 `A||B`；无覆盖时多个明确 gene ID 报错，结构校验不被绕过。
- [ ] 正/负链、`.` 链 read、同名不同染色体、边界相接但无重叠及 overlap 阈值均有验证。
- [ ] read 可延伸到 reference span 之外，完整 exon 结构保留；IR/partial reads 不被提前排除。
- [ ] 一个 read 命中多个 reference 不重复计数；跨样本同名 read 不互相覆盖。
- [ ] 区域外更长 alignment 和等长 alignment 的选择与现有去重规则一致。
- [ ] proptest：两遍选择结果与 `prepare_dir` 生成的该 gene `_nano.bed` 记录集合一致。
- [ ] malformed reads 的 skip/fail 行为与统计在两遍扫描中一致；两遍之间源文件改变时拒绝发布。
- [ ] 两种 cluster mode、单样本与多样本完成 discovery/count/annotation。
- [ ] `--threads 1` 与 `--threads N` 输出一致，实际有效 clustering 线程数均为 1；日志与 provenance 不虚报并行。
- [ ] 无共享 reads、关闭下采样、标签相同的目标 gene 与全量 flow 的目标生物学结果一致。
- [ ] 有共享 reads 的 fixture 按局部语义验证，1.0 与 1/k 的差异有明确解释。
- [ ] 快照加 `--selection-provenance`，在相同逐条 reference span 和相同/更严格阈值下与历史完整输入重新筛选一致。
- [ ] reference 外界不变但新增较短 transcript、扩大 span、放宽阈值、修改 sample 或篡改快照/manifest 均被 provenance 校验拒绝。
- [ ] 快照保留零样本空文件，sample 前缀不重复添加；新 output root 不覆盖旧输入。
- [ ] 修饰结果使用最终 unique assignment；区域外 observations 不进入结果和 site QC，过滤统计可追溯。
- [ ] 修饰范围来自所有样本下采样前 reads 的区间并集；末端延伸保留，不相接区间的空隙不被填满。
- [ ] 区域内 site 的全部 observations 保留，逐 site QC 分母等于未过滤输入；原始行数、去重后行数和重复统计能核对。
- [ ] 无序 observations 继续可用；范围内冲突重复、非法概率、sample/assay 不匹配和 assigned read 范围外记录均按约定失败。
- [ ] coverage 包含所有 assigned reads，包括没有修饰 call 的 reads；重复/缺失 primary、链或位置不一致能被发现。
- [ ] 大型 observations/BAM 测试确认只保留目标范围数据与所需 read ID；仍允许顺序扫描整个文件，不宣称已实现索引访问。
- [ ] 单样本的一行 manifest、多个 assay、修饰阈值和 contrasts 可端到端运行。
- [ ] strict 修饰条件不足时失败或按现有规则标记不合格，不自动放宽要求。
- [ ] 缺失/未知修饰保持相应状态；不把下采样 abundance scale 用于修饰证据。
- [ ] 全部零 reads 时写出失败诊断且不发布成功选择；部分样本零 assignment 时保留零计数、`NA` join rate 和不可计算的修饰值。
- [ ] 有 assignment 但无匹配修饰 observations 仍受原有 join 阈值约束，不能与零 assignment 样本混淆。
- [ ] 下采样前快照、实际聚类数量、seed 和计数缩放可从现有 `downsample.tsv` 追溯。
- [ ] 同样输入重跑结果确定；选择、clustering、assignment、修饰各阶段的失效规则可验证。
- [ ] count-only 不扫描源 reads，使用保存的 discovery 配置；显式冲突参数拒绝，默认值不覆盖已有 preset。
- [ ] count-only 可正常执行，显式 strict/force/selection-provenance 冲突有清晰错误。
- [ ] 任一必要阶段失败时不报告完整成功；新过滤统计、scope 和 selection 指纹均受修饰 generation 校验，失败或篡改不能留下可信的新旧混合结果。
- [ ] 现有 `flow`、preparedir、count、modification 和输出目录保护测试保持通过。

## 11. 计划命令示例

以下命令用于审阅接口，`flow-gene` 尚未实现。

单样本发现、计数和 annotation：

```bash
trackcluster flow-gene \
  --reference gene.bigg \
  --reads all_reads.bigg \
  --output-root out/gene_test \
  --prefix gene_test \
  --max-reads-per-gene 0 \
  --threads 1
```

一个或多个样本的完整修饰流程：

```bash
trackcluster flow-gene \
  --reference gene.bigg \
  --manifest samples.tsv \
  --output-root out/gene_mod \
  --prefix gene_mod \
  --max-reads-per-gene 0 \
  --assignment-mode unique \
  --mod-manifest mod_samples.tsv \
  --mod-analysis-threshold assay1=0.5
```

`assay1` 必须与修饰 manifest 中的 assay ID 一致。需要 contrasts 时追加
`--mod-contrasts contrasts.tsv`；需要 strict 分析时追加对应 profile、coverage、FASTA
和 provenance 输入，具体要求沿用现有修饰文档。

以上一次的快照做参数比较（输出到新的 output root）：

```bash
trackcluster flow-gene \
  --reference gene.bigg \
  --manifest out/gene_mod/gene_mod_selected_samples.tsv \
  --selection-provenance out/gene_mod/gene_mod_selection.json \
  --output-root out/gene_mod_rna004 \
  --prefix gene_mod_rna004 \
  --max-reads-per-gene 0 \
  --platform-preset rna004
```

该示例比较 discovery/count 结果；若本轮也分析修饰，继续提供 `--mod-manifest`、
`--mod-analysis-threshold` 和所需的 contrasts/strict 输入。

与全量 flow 对照时固定标签：

```bash
trackcluster flow-gene \
  --reference gene.bigg \
  --reads all_reads.bigg \
  --gene-label GENE_ID_IN_FULL_FLOW \
  --output-root out/gene_vs_full \
  --prefix gene_vs_full \
  --max-reads-per-gene 0
```

## 12. v1 设计决策

下表是本最终稿采用的实施边界；不再把已确定的取舍留为实现时的隐含选择。

| 决策 | 最终约定 | 影响 |
| --- | --- | --- |
| 命令入口 | `flow-gene` 作为 `flow` 的单 gene 模式，flatten `flow::Args` | 参数和下游阶段只有一份实现；需给 `flow::run` 加运行模式 |
| 选择实现 | 两遍扫描，共用 `preparedir` 判定代码并用 proptest 约束 | 不写全量副本；扫描两遍全量 reads |
| 缺失 gene metadata | 自动生成稳定本地标签，保留 transcript ID | 不要求用户整理 gene name；跨度变化会改变标签 |
| 明确冲突的 gene metadata | 报错；缺失值不算冲突；可用 `--gene-label` 解决 | 可发现混入其他 gene 的 reference，别名不需要改文件 |
| `--gene-label` | 新增可选参数，只设置标签 | 便于与全量 flow 对照、固定 seed 和缓存键 |
| `--threads` | 公共参数保留，单 gene clustering 有效值为 1 | 现有算法只做分区间并行；真正的 gene 内并行后续另行设计 |
| 下采样默认值 | 与 flow 一致；测试和参数比较示例显式设为 `0` | 避免科学参数的默认行为分叉 |
| 选中 reads 的保存 | 只用 `_nano.bed`；manifest 模式另写 per-sample 快照和 manifest | 不在顶层重复写快照；参数比较无需重扫全量 reads |
| 快照来源与等价性 | 显式 `--selection-provenance`，校验文件、样本、逐条 reference span 和阈值 | 不允许放宽筛选或更换范围后仍误称等价于全量输入 |
| 选择缓存 | 不设；每次重新选择，依赖 `run.json` 复用 clustering | 设计更简单；每次正常运行扫描全量 reads 两遍 |
| 修饰 observations | 按下采样前 selected reads 区间并集过滤，保留区域内 site 的全部记录 | 保留逐 site 分母，QC 明示局部 scope；仍扫描源文件 |
| Coverage BAM | 只保存全部最终 assigned reads 的 primary alignments | 不遗漏无 call 的覆盖证据，不载入全基因组 read ID 集合 |
| 修饰 generation | scope、selection 指纹及过滤统计共同受管理 | 防止错误复用或新旧结果混用 |
| 零 assignment 样本 | `no_assigned_reads`、join rate `NA`；仅豁免零分母的 join 检查 | 有 assignment 却 join 失败的样本仍受 QC 约束 |
| count-only | 重用保存的 discovery 状态；strict 仅在正常 clustering 生效 | 不扫描全量 reads；参数默认值不能改变历史 discovery 配置 |
| 邻近/嵌套 gene | v1 报告几何越界；`--context-reference` 推迟 | 不需要完整 annotation，但越界数不是污染率 |
| 所有样本零 selected reads | 写出诊断后报错；部分样本为零仍保留 | 避免把空发现结果当作完整分析，并能定位原因 |
| 单样本修饰入口 | 使用一行 sample manifest | 沿用已有 sample/read 身份契约 |

## 13. 相关现有文档

- [完整流程](../PIPELINE.md)
- [CLI 参数](../CLI.md)
- [输入输出格式](../FORMATS.md)
- [修饰验证](../MODIFICATION_VALIDATION.md)
- [计数说明](../COUNTING.md)

## 14. 修订记录

第一稿确定了单 gene reference bigg、从完整 reads 筛选、复用发现/计数/修饰流程的目标。

第二稿确定的主要方向在本稿保留：共用 `flow::Args` 与编排；规范化 reference 贯穿下游；
新增 `--gene-label`；两遍选择与共享去重/overlap 判定；per-sample 快照；observations
区域过滤；明确跨 gene 分摊、fusion 和下采样差异。第二稿有关线程、零样本和“不改修饰
阶段”的未充分约定，以下述最终修订为准。

最终稿根据再次核对代码与边界情况补齐：

1. **规范化与 count-only：** 不仅防止错误 fusion，也要求完整 desc 分类；strict 只在
   正常 clustering 生效，避免与 count-only 冲突。count-only 明确使用保存的 discovery
   配置，显式冲突参数报错，CLI 默认值不覆盖历史 preset。
2. **线程：** 撤销“把 threads 传进去即可加速”的表述。现有两种算法按 chrom/strand
   分区并行，单 gene 只有一个分区，v1 有效 clustering 线程数为 1。
3. **快照复用：** 新增显式 `--selection-provenance`，完整绑定 per-sample 文件和
   manifest；等价性依赖逐条 reference span、阈值、sample 身份和策略，不能只检查
   gene 最外侧范围，也不能忽略改变 reference 后漏选的风险。
4. **零 assignment：** 区分零 assignment 和 join 失败；前者保留样本并报告 `NA`，
   后者仍受现有门槛约束。不再依赖会把零分母算成 0.0 的现有默认行为。
5. **修饰读取：** 范围固定为下采样前区间并集，逐 site 保留全部 observations；补齐
   原始/去重统计口径、无序输入、范围外 assigned observation 检查，以及只保留全部
   assigned molecules 的 coverage 读取，防止内存仍随全基因组 BAM 增长。
6. **发布与科学边界：** scope、selection 指纹、零样本策略和过滤统计纳入修饰 generation；
   明确局部 QC schema、失败发布、几何越界不等于污染、全量跨 gene assignment 在修饰
   聚合中的唯一性限制。验收标准同步覆盖以上情况。

本稿仅为实施计划；上述新行为、参数、schema 和测试均须在后续开发中实现与验证。
