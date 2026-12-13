# Phase 3 跨属验证试点方案

**状态为待选，尚未启动试点。** 2026-12-13 仅完成集群环境与已有文件快检。未下载数据、构建重复库、运行 TE 注释或跨物种分诊。以下方案使用 TEBoundAudit v0.1.0a6，零调参。

| 方案 | 首轮范围 | 已具备 | 启动前仍需解决 |
|---|---|---|---|
| **A · 首选 Col-0 TAIR10** | 核染色体 `4`，先核对一小批窗口 | 参考序列和基因 GFF3，既有 REXdb 域库 | 同版 TE 轨道、经筛选的异属宿主蛋白。配对试验另需可追溯的 Col-0 RNA |
| **B · 备选 Chiifu v3.1** | `A10`，同样先核对小批窗口 | 参考与 GFF、已筛 Col-0 宿主库、4 份短读剪接表 | 同版 TE 轨道。现有剪接表仅能支撑部分证据类型 |

**建议优先选 A，前提是补齐相应输入。** 若希望先用现有转录数据检验跨属迁移，可选 B。两套均未核实匹配的 TE 轨道，最先要决定轨道来源。优先采用能追溯到同一组装、带类别的既有注释。若需另建轨道，先核验核酸库和一小段序列上的输出，再决定是否扩大。下文“方案 A/B”指两个物种选择，“A 组/B 组”分别指无转录证据和加入转录证据的审计。

## 快检记录与工具可用范围

LSF 作业 [488769](../runs/pre3.4vOQ84WQ/488769.out) 在 `normal` 队列的 `compute31` 上使用 2 槽，耗时 66 秒。快检快照 [cb9f660](../runs/pre3.4vOQ84WQ/check/REVISION)。[归档](../runs/pre3.4vOQ84WQ/check.tar.gz) SHA-256 为 `eb8eea371e945fc0b7b45e57abbf5a18bad5e234f81bf24ffc112fa86327a85f`，附[包内清单](../runs/pre3.4vOQ84WQ/check/SHA256SUMS.txt)。

[工具清单](../runs/pre3.4vOQ84WQ/check/PHASE3_TOOLS_CHECK.tsv) 记录 12 个安装入口。[逐条日志复核表](PHASE3_TOOL_REVIEW.tsv) 保留退出码并补充横幅、版本与依赖警告的判读，原始清单不改写。[命令记录](../runs/pre3.4vOQ84WQ/check/tool_evidence/parameters.json) 和[依赖表](../runs/pre3.4vOQ84WQ/check/tool_evidence/dependencies.tsv) 区分了实际执行和仅发现路径。探测使用各前缀的 `bin` 加系统路径，未执行各环境激活钩子。下表以原始输出为准，`$APP` 指 `/gss1/App_dir/anaconda3/envs`，大小写区分环境。

| 工具 | 已验证 | 仍须验证 |
|---|---|---|
| EDTA | `$APP/EDTA/bin/EDTA.pl --help` 返回 0，[横幅明确为 v2.0.1](../runs/pre3.4vOQ84WQ/check/tool_evidence/001.txt)。Perl、Python、blastn、blastx、makeblastdb、GenomeTools、Java 版本探测均成功 | 汇总列为 `UNCONFIRMED`，但入口已启动。ltr_finder、LTR_retriever、mdust、trf 等只查到路径。未做 EDTA 内部依赖检查或端到端注释 |
| RepeatMasker | `-version` 被识别为未知选项并返回 1，仍打印版本和用法。可优先验证 [4.1.1](../runs/pre3.4vOQ84WQ/check/tool_evidence/002.txt) 配 [$APP/EDTA 的 rmblastn 2.10.0+](../runs/pre3.4vOQ84WQ/check/tool_evidence/022.txt)，备选 [4.1.2-p1](../runs/pre3.4vOQ84WQ/check/tool_evidence/007.txt) 配 [$APP/edta 的 2.11.0+](../runs/pre3.4vOQ84WQ/check/tool_evidence/031.txt) | 尚未用实际核酸库跑过屏蔽。用户 `LTR_retriever` 环境的 [4.2.2](../runs/pre3.4vOQ84WQ/check/tool_evidence/005.txt) 可显示帮助，rmblastn 版本在 3 秒内未返回。独立安装 4.1.0 的探测路径缺 trf 和搜索引擎 |
| TEsorter | 两个 EDTA 环境均输出 [1.3](../runs/pre3.4vOQ84WQ/check/tool_evidence/003.txt)，包记录为 1.3.0。[帮助](../runs/pre3.4vOQ84WQ/check/tool_evidence/004.txt) 正常，DRMAA 告警指向内置网格调度。`$HOME/anaconda3/envs/xk` 的 [1.5.1](../runs/pre3.4vOQ84WQ/check/tool_evidence/010.txt) 返回 0 | 用户 `LTR_retriever` 环境的 TEsorter 版本探测在 7 秒超时，该处 1.5.1 仅据包记录。其 [hmmsearch](../runs/pre3.4vOQ84WQ/check/tool_evidence/028.txt) 和 [hmmscan](../runs/pre3.4vOQ84WQ/check/tool_evidence/029.txt) 可启动。尚未用 TEsorter 做序列分类 |

### 三类库分别决定哪些步骤能做

1. **TE 核酸库与坐标轨道。** [库清单](../runs/pre3.4vOQ84WQ/check/tool_evidence/libraries.tsv) 的明确植物核酸候选 `rice6.9.5.liban` 有水稻标记。未验证其对两种十字花科目标的覆盖。不会用水稻库强行补缺，也不将 `RMRBMeta.embl` 的 Oryza 元数据当作可用核酸家族。若无现成轨道，首选验证同物种或适用类群核酸库的家族、分类、许可和校验和，再用显式库做 RepeatMasker 小试。若无合格库，暂停并另议取数或 EDTA 建库，避免以少量窗口建立的库代表全基因组。
2. **Dfam 覆盖。** [FamDB 记录](../runs/pre3.4vOQ84WQ/check/tool_evidence/famdb.tsv) 中，两个旧入口均返回 [Dfam 3.2 全库 6,953 条共识序列、6,915 个 HMM](../runs/pre3.4vOQ84WQ/check/tool_evidence/045.txt)。[Viridiplantae 名称查询](../runs/pre3.4vOQ84WQ/check/tool_evidence/046.txt) 只证明存在分类节点。新环境直接查单个文件时[提示应指定目录](../runs/pre3.4vOQ84WQ/check/tool_evidence/049.txt)，改查目录可读 [Dfam 3.9](../runs/pre3.4vOQ84WQ/check/tool_evidence/050.txt)，仅有根分区 0，237 条共识、199 个 HMM。分区 5（rosids）及 6 均缺失。没有证据支持直接用默认物种库产出完备轨道。
3. **蛋白域与宿主蛋白。** `LTR_retriever` 环境的 REXdb Viridiplantae v4.0 和 TIR v3 两份 HMM 与 Phase 1 摘要一致。可复用既有 HMMER 域检索，无法由此得到 TE 核酸坐标。跨属宿主蛋白另看[宿主表](../runs/pre3.4vOQ84WQ/check/assets/hosts.tsv)和[筛选规则](PHASE1_RESULTS.md)。路径启发式会把用户名 `radishlab6014` 中的 `radish` 也算作来源提示，甚至给 TAIR10 蛋白同时标出两个属。汇总中的 118 和 119 仅为路径线索，不能据此认定物种、独立库数量或筛选质量。

## 数据现状与两套试点

[定向检索](../runs/pre3.4vOQ84WQ/check/assets/SEARCH_SCOPE.tsv) 查看了 1,990 个条目，6 处触及上限，无记录的读取错误。对 BrassiTrace 只读历史清单列出的具体文件。未检索在线公共库。[未确认](../runs/pre3.4vOQ84WQ/check/assets/GAPS.tsv) 只描述本轮集群范围。[参考清单](../runs/pre3.4vOQ84WQ/check/assets/sources.tsv) 中大文件核对了大小和修改时间，SHA-256 来自历史记录。实际启用前须重验选中输入的内容摘要，见[本次读取清单](../runs/pre3.4vOQ84WQ/check/assets/INPUT_MANIFEST.tsv)。

### 方案 A · Col-0 TAIR10，序列 4

- **目标。** 用拟南芥检验同一套编码边界判据是否可迁移。固定 Ensembl Plants 63 的 TAIR10 未屏蔽 FASTA 和同版基因 GFF3。release 62 保留作来源对照。两版各有 69 条属性关键词提示，既有特征类型核对未给出独立 TE 轨道。优先取得同组装 TE 注释，核对序列名、长度、起止坐标和家族映射，记录 `4` 与可能的 `Chr4` 命名差异。
- **异属宿主。** 排除所有 Arabidopsis 蛋白，包括已筛选的 Col-0 库。优先核验萝卜 NAU-RG 的 `$HOME/workstation/changeT2Tgenome/RG_T2T_reference/LB.evm.prot.fa` 与原始 GFF3、CDS 翻译及版本的一致性。按 Phase 1 规则检查关键词、全部异构体风险和两套 REXdb 域，逐基因保留最长合格蛋白。冻结去留表、驯化复核表、筛选方法及摘要。不得使用 a5 推荐草案或按本轮输出挑选参考。
- **转录证据。** 集群未核实匹配的 Col-0 公共 RNA-seq 或 Iso-Seq。若仅具备轨道和洁净宿主库，首轮限 A 组。获准取数后优先选择有登记号、材料和组织记录的独立 Col-0 样本，核实与目标注释构建的关系、参考字典、链特异性及索引。B 组使用合格短读证据，独立全长分子尽量留作盲核。没有证据时保留缺测。

### 方案 B · Chiifu v3.1，A10

- **目标。** 以 `Brara_Chiifu_V3.1` 组装配同版基因模型。无 exon 行时仅评估 CDS 代理边界。不能套用 v4.1 的轨道或将 v3.5 模型当作分子证据。使用经本次摘要复核的 `runs/p1.mdARXBWJ/prep/clean_host.faa`，共 27,307 条 Col-0 筛后蛋白。排除同属 Brassica 蛋白。
- **配对证据。** [四份 STAR SJ](../runs/pre3.4vOQ84WQ/check/assets/chiifu_sj.tsv) 均匹配历史摘要、样本日志和 v3.1 索引长度字典，逐行检查未见越界。CRR589120、CRR589121 为根，CRR589126、CRR589127 为地上部。每样本仅前 750,000 对读段。B 组分样本读唯一比对接头，核对链、基序及 overhang，不叠加两份复核副本。字典一致仍需核实建索引用序列。SJ 可检验新接头，无法证明外显子内部跨界、完整覆盖或真实零表达。
- **留出缺口。** [SRR17023434、SRR17023435](../runs/pre3.4vOQ84WQ/check/assets/subreads.tsv) 为前缀原始 subreads，历史记录分别为 3,443 和 669 条，未核实完整 FLNC。没有全长分子时只报告证据与分类变化。

## 资源预算、验收与停止条件

下表为单节点 `normal` 队列的**规划范围**，一次选一个物种。时间指计算墙钟，不含排队、下载、环境修复或人工复核。先核对输入和小批结果，再决定是否扩大。未实测的时段仅用于安排试跑。

| 工作 | 建议槽数 | 预留时间 | 适用范围 |
|---|---:|---:|---|
| 版本、摘要、坐标和类别核验 | 2 | 5–15 分钟 | 两种方案均需。已有可用轨道时跳过屏蔽 |
| 备选 RepeatMasker 小试 | 2–4 | 10–30 分钟 | 仅在核酸库核实后，取固定短片段核对运行、分类与坐标。单染色体屏蔽另按实测速率估算 |
| 萝卜宿主库筛选 | 8–12 | 15–60 分钟 | 仅方案 A，取决于 ID 对应、蛋白总量及翻译异常。B 复核已有摘要 |
| 固定小批窗口 | 4–8 | 10–30 分钟 | 每方案先选最多 100 个完整父窗口，保留所有成员和邻近区 |
| 一条染色体正式复核 | 12 | 约 0.5–2 小时 | 仅在轨道与库到位后。A 可先做无转录组，B 用现有 SJ 做配对。另建索引、RNA 比对或 EDTA 建库均未计入 |

估算依据为 [Phase 2C 实测资源](../runs/a5.5Zr0SRl6.review.488599/LSF_RESOURCES.tsv)、[阶段耗时](../runs/a5.5Zr0SRl6.review.488599/STAGES.tsv)和[窗口计数](../runs/a5.5Zr0SRl6.review.488599/genome/counts.tsv)。从头计算的萝卜 Chr8、Chr6 均用 12 槽，分别有 1,600、3,091 个父事件，墙钟 2,658、5,151 秒。Chr8 的投影和拆簇分别占 1,998、513 秒。未用复用旧投影的 Chr1 或中断续跑用时外推。新物种的家族构成、窗口密度、异构体、宿主库规模和文件系统负载均会影响耗时。先用小批记录每窗耗时、补投影比例和内存峰值，再修订预算。

**冻结与验收。** 沿用[Phase 2C](PHASE2C_RESULTS.md) 的七类、82 列与全部数值阈值，启用 a6 原接头保护。冻结配置摘要 `f488a7f6f1601375c662f6d9ee5e3cce03574b92dd7c8d2a15cf04581ddc002d`。若获得 EDTA GFF3，先逐类对照 `Classification`、坐标、链向与嵌套重复的并集长度，单列无法映射的类型。仅有 RepeatMasker 轨道时，不能据此宣称已在真实 EDTA GFF3 上通过验证。在查看预测和转录支持前，按父事件 ID 排序锁定小批名单，两个证据组共用相同事件。报告基因唯一归属、明确 TE 与未定重复各自分母、投影完整性、七类与弃权原因、A 到 B 的逐事件流转及 ≥10% CDS 重叠基线。结构建议只读，保护事件不写草案。若参考错配、宿主来源不明、投影查询缺失或分母不一致，先暂停并保留异常记录。未获得独立真值时不估算准确率，不以阳性数量决定参数或替换染色体。
