# TEBoundAudit v0.1.0a3 · NAU-RG Chr1 同源与 RNA-seq 对照

**结论**　本次在 3,509 个候选基因上拆除 1,842 条缺少同源支持的边，释放 2,706 个新单基因事件。仅同源与域证据下，事件弃权率由 94.24% 降至 81.91%。加入 13 份 BAM 后，11 个事件达到 TE 外显子化的转录证据门槛，178 个原已分类事件转为冲突弃权，整体弃权率升至 86.77%。没有吞并或纯 TE 清除判定。最值得先看的是 `g3866`，13 个样本均支持旧草案新增的三个规范接头，原注释跳过这段的接头在 13 份 BAM 合计为 0。

本轮仅覆盖 Chr1。没有更改 FASTA、GFF3、重复注释、BAM 或索引。所有建议均限人工复核。真实数据缺少独立真值，无法据此给出真实误杀率、准确率或证明 RepeatMasker 导致注释错误。

## 1　版本、复算与证据

LSF 运行于 2026-12-12，队列 `normal`，单节点，环境 `liftoff_lb`。项目根目录为 `/gss1/home/radishlab6014/workstation/TEBoundAudit`。复算命令见 [README](../README.md)。报告中的文件链接相对本地已校验的解包目录。

| 证据包 | 包内校验 | SHA-256 |
|---|---:|---|
| [主包](../runs/a3.mK84kr9k.tar.gz) · [清单](../runs/a3.mK84kr9k/SHA256SUMS.txt) | 395/395 | `cfe6a4b153647b7bd5944200370a4645c4749dd19c690ef0b7996eea9156412b` |
| [逐位点补充包](../runs/cases.3jvTDNiF.tar.gz) · [清单](../runs/cases.3jvTDNiF/SHA256SUMS.txt) | 13/13 | `09d89298d1e39724bd44fbe9400193b44da5c77dea2f5c2e7e9c7612e8dfd562` |

- 核心分析快照 `3f936e2`，A 组的兼容性修正 `a0b0c31`，汇总脚本 `92724c6`，补充核查 `b7ee699`。首次集成回归暴露无草案事件缺字段，补齐后整个单测与回归在新目录重跑。A 首次提交因旧 Bash 在 `set -u` 下展开空数组失败，未进入证据分析。修正启动参数后重提 A，失败记录及实际使用的 `A/retry.lsf` 一并保留。复算请用仓库当前 `cluster/a3.lsf` 或主包 `post/a3.lsf`。
- [输入摘要](../runs/a3.mK84kr9k/INPUT_MANIFEST.tsv) · [参数](../runs/a3.mK84kr9k/PARAMETERS.json) · [资源](../runs/a3.mK84kr9k/LSF_RESOURCES.tsv) · [合成回归](../runs/a3.mK84kr9k/regression/summary.tsv) · [单测日志](../runs/a3.mK84kr9k/tests.log)。主包提供三组真值与独立评分、子事件及继承投影、A/B 结果、原始输入路径与摘要。重跑上游需要集群中已核验的父投影、域原表、参考和 BAM，未重复归档这些外部资产。
- [A 组审计](../runs/a3.mK84kr9k/A/result/audit.tsv) · [B 组审计](../runs/a3.mK84kr9k/B/result/audit.tsv) · [七类](../runs/a3.mK84kr9k/report/labels.tsv) · [弃权原因](../runs/a3.mK84kr9k/report/reasons.tsv) · [A→B 转移](../runs/a3.mK84kr9k/report/transitions.tsv) · [完整统计](../runs/a3.mK84kr9k/report/summary.json)。

| 阶段 | LSF 作业 | 槽位 | 墙钟秒 | LSF 记录峰值 MB |
|---|---:|---:|---:|---:|
| 单测与回归 | 488335 | 12 | 21 | 28 |
| 链向标定 | 488337 | 2 | 30 | 59 |
| 拆簇 | 488338 | 12 | 75 | 452 |
| A | 488343 | 12 | 15 | 284 |
| B | 488340 | 12 | 114 | 1,396 |

汇总与补充核查分别为 488345、488351，各 2 槽位。运行时间不包含历史 miniprot 与 hmmsearch 重算，内存为调度器采样值。

## 2　代码及回归

1. `scan-loci` 的同链候选边仍要求间隔 ≤25 kb、明确 TE ≥100 bp。`refine` 仅检查相邻成员。可信投影需同链、氨基酸一致性 ≥60%、查询覆盖 ≥30% 且 ≥30 aa。两侧在同一参考各锚定 ≥30 aa，或同一个投影在两侧均有实际分配残基时保留。仅跨过坐标区间不算桥接。桥接保边不降低最终裂分判定的双侧 30 aa 门槛。判定不使用真值、旧标签或新草案。
2. 保留父窗口原始坐标，按参考摘要、染色体、链和有序成员重新生成子事件 ID。重建带 30 kb 侧翼的窗口和 2 kb 局部重复上下文，保留兄弟基因竞争。跨子窗或触及已拆出成员 CDS 的命中不截短复用。父窗口原先的检索限制仍生效。
3. BAM 使用 `unstranded`、`fr-firststrand` 或 `fr-secondstrand`。第一链文库 R1 与转录方向相反、R2 同向，第二链相反。非链特异 BAM 有合法 XS 时使用 XS，缺失时方向未知。XS 冲突、非法 mate 标记、次级、补充、质控失败和重复标记读段排除。MAPQ ≥20，有 NH 时要求 NH=1。按样本和读名对每个接头及边界去重，双端之间的插入区不算跨界。B 中 SJ 不参与计数。
4. `Ty3-CHD`、`CHD` 及共享辅助域单列，`LINE-ENDO` 纳入 TE 编码域。`triage` 在判定后复核可输出的草案，区分 `intronic_te_split` 和 `repeat_masked_exon_split`。新增 CDS 与明确 TE 相交时默认 `HOLD_TE_OVERLAP`。新增的九个审计字段见 [74 列字典](AUDIT_SCHEMA.tsv)。

97 项单测通过。三组各以已冻结的真实 miniprot 投影重跑拆簇、证据、分诊和独立评分。每组 10 个变化均为场景 03 机制字段细分，新增误判为 0。场景 08 在两组分化数据中各保留一次旧弃权。

| 合成组 | a2 → a3 正确数 | 03 | 08 | 总弃权率 | 非预期弃权率 |
|---|---:|---:|---:|---:|---:|
| [主组](../runs/a3.mK84kr9k/regression/p1.mdARXBWJ/score/metrics.tsv) | 120 → 120 | 10/10 | 10/10 | 33.33% | 0 |
| [首次分化](../runs/a3.mK84kr9k/regression/p1.SIJ0CltD/score/metrics.tsv) | 118 → 118 | 10/10 | 9/10 | 35.00% | 2.50% |
| [独立留出](../runs/a3.mK84kr9k/regression/p1.pS8QyJgQ/score/metrics.tsv) | 116 → 116 | 10/10 | 9/10 | 36.67% | 5.00% |

每组误清除和误判伪影均为 0/20，各自 95% CI 为 0–16.11%。串联旁系误裂分为 0/10，95% CI 为 0–27.75%。小样本未见错误仍有统计不确定性。

## 3　Chr1 归属和七类对照

原组来自 `p2.Xh5vAWXU`。沿用原始 `LB.fa`、`LB_final.evm.gff3`、`LB.fa.out` 白名单扫描、27,307 条 Col-0 清洁宿主蛋白产生的隔离窗口 miniprot 投影，以及 REXdb v4.0 与 TIR v3 原始 domtblout。A 与 B 的每个事件、成员、投影、域、CDS 重叠及配置摘要均逐项核对。a2 与 A 同时包含拆簇与域白名单变动。A 与 B 的差异来自 BAM 证据。

[逐基因归属](../runs/a3.mK84kr9k/report/gene_ownership.tsv) · [逐事件亲缘](../runs/a3.mK84kr9k/report/events.tsv) · [保边证据](../runs/a3.mK84kr9k/refined/edges.tsv) · [唯一性核验](../runs/a3.mK84kr9k/report/ownership.json)

- Chr1 共 3,879 个基因，每个恰有一条归属记录。3,509 个原候选各进入一个正式事件。另 370 个原窗外基因分配唯一单基因 ID 并标记 `outside_te_window`，未进入 A/B 分母，也未算作阴性。
- 1,912 条边中切断 1,842 条，保留 70 条，其中仅共享参考 48 条、仅桥接 2 条、两者都满足 20 条。904 个父簇被拆分。单基因事件从 679 增到 3,385，多基因事件从 918 降到 54。余下 46 个双成员、3 个三成员、4 个四成员和 1 个七成员簇。保留有依据的连通关系，未按固定大小强制截断。
- 3,439 个子事件中，2,603 个局部有明确 TE，621 个只有不确定重复，215 个局部无重复。后两组仍保留归属。按同一组 3,509 个候选基因计，落入弃权事件的基因数分别为 3,415、2,881、3,050。

| 分诊标签 | a2 | A | B |
|---|---:|---:|---:|
| CLEAN_INTACT_BOUNDARY | 88 | 613 | 442 |
| TE_SPLIT_GENE | 1 | 1 | 0 |
| MASKING_TRUNCATED_GENE | 3 | 8 | 2 |
| TE_SWALLOWED_EXON | 0 | 0 | 0 |
| PURE_TE_MISANNOTATED_AS_GENE | 0 | 0 | 0 |
| GENUINE_TE_EXONIZATION | 0 | 0 | 11 |
| AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE | 1,505 | 2,817 | 2,984 |
| **总事件** | **1,597** | **3,439** | **3,439** |
| **弃权率** | **94.24%** | **81.91%** | **86.77%** |

完整边界中 `tandem_intact` 分别为 1、5、4。A 的 9 项草案均为 HOLD。B 保留 `g2294`、`g3186` 两项截断建议，均为 HOLD。

| 首要弃权原因 | a2 | A | B |
|---|---:|---:|---:|
| ambiguous_paralog_or_tandem_split | 905 | 53 | 34 |
| gray_zone_overlap_or_coverage | 69 | 266 | 151 |
| insufficient_evidence | 220 | 1,200 | 905 |
| projection_unresolved | 13 | 435 | 408 |
| repeat_class_unresolved | 288 | 621 | 469 |
| no_repeat_after_refinement | 0 | 215 | 159 |
| te_domestication_conflict | 1 | 0 | 0 |
| te_exon_lacks_transcript_evidence | 9 | 27 | 22 |
| homology_transcript_conflict | 0 | 0 | 821 |
| weak_positive | 0 | 0 | 15 |

A、B 的 `projection_unresolved` 都是 `off_locus_competition`。没有对每个新子窗再运行 miniprot，原父窗的异位竞争会使缺少本地命中的子事件保守弃权。B 中主因减少源于其他原因优先，不能据此推断比对改善。

## 4　链向与冲突来源

[正负链统计](../runs/a3.mK84kr9k/strand/diagnostics.tsv) · [建库表](../runs/a3.mK84kr9k/strand/libraries.tsv) · [45,617 行样本证据](../runs/a3.mK84kr9k/B/evidence/sample_support.tsv) · [逐接头读数](../runs/a3.mK84kr9k/B/evidence/junctions.tsv) · [补充核验](../runs/cases.3jvTDNiF/diagnostics.json)

Chr1 正负链各预选 80 个无邻基因重叠、无 CDS TE 和域、ORF 完整且有强宿主投影的多外显子基因。按样本保留至少 30 个合格片段的基因，分别要求每链至少 5 个基因、200 个片段。R1 反向且 R2 同向占比均 ≥90% 判第一链，反之判第二链，方向在 40%–60% 内判非链特异。逐链结果一致才接入。12 个 RG-P 样本为第一链，合并正负链的 R1 同向比例为 3.94%–7.44%。`RG_Leaf` 为非链特异，34,418 个片段，R1 同向 50.05%。只按索引读取 Chr1 对应区域，使用全量文件且未下采样。

821 个冲突事件中，820 个至少存在一个与原模型共享供体或受体、支持数 ≥3 的替代接头，22 个有明确 TE 与 CDS 重叠。A 中 643 个本已弃权，另 171 个完整、6 个截断、1 个裂分转入冲突。当前规则对原模型的竞争剪接优先否决，可能阻止有证据的替代模型。下轮建议区分支持拟议修复、支持原注释和支持第三种结构的接头，本轮未改权重或冲突优先级。

## 5　原 4 项草案的独立验证

从 `check.efwjo3vv` 与 a2 的只读建议重新取坐标，在预测完成后独立逐样本回查。下表每一行来自同一份 BAM，接头和边界按基因组坐标升序。评审采用保守条件，新增 GT–AG 接头各 ≥3 个片段，同外显子各边界两侧至少锚定 10 bp 且各 ≥3 个片段，新增每碱基深度 ≥3，被替换接头均 <3。终端编码起止点不凭 RNA 单独放行。每个示例样本中所有新增碱基均达到 3×。

| 原位点 | 新增 CDS / 其中 TE bp | 达标样本 | 示例样本 | 新规范接头片段 | 同外显子跨界片段 | 原被替换接头片段 |
|---|---:|---:|---|---|---|---|
| g479/g478 | 100 / 96 | 6/13 | RG-P2-Xy-1 | 20, 12 | 27, 27 | 2 |
| g887 | 567 / 299 | 2/13 | RG_Leaf | 3, 8, 7, 7, 8 | 11, 8, 8, 7, 9 | 0, 0 |
| g3586 | 153 / 3 | 0/13 | RG-P2-Ph-2 | 无新增 | 206, 271 | 无 |
| g3866 | 159 / 40 | 13/13 | RG-P3-Xy-1 | 114, 122, 104 | 126 | 0 |

- **g479/g478**　间隔内明确 TE 共 101 bp，草案纳入编码区 96 bp，另 5 bp 为内含子。归为 `repeat_masked_exon_split`。两个新接头合计分别有 112、54 个片段，竞争原接头累计 30 个。存在并行剪接的可能，不宜直接合并。
- **g887**　五个新接头的全组计数依次为 48、83、67、33、54，原两个跳接均为 0。`RG-P1-Ph-2` 与 `RG_Leaf` 各自独立达标，支持新增编码区对应的转录结构。
- **g3586**　13 个样本均覆盖整个延长区。仅 3 bp 与 TE 相交，4 个样本另有替代剪接，未观测到能定位新翻译起点的独立证据。保留 `HOLD_TE_OVERLAP`。
- **g3866**　三个接头全组分别有 1,245、1,277、1,206 个片段，跨界 1,365，原跳接 0。优先复核该结构。

g479/g478、g887 和 g3866 的独立复核记 `RNA_SUPPORTED_REVIEW`。这三项分别有 9、13、13 个样本的替代接头与草案吻合。**B 正式分诊对原四项均为 `homology_transcript_conflict`，没有自动输出或应用这些修复。** 独立复核可支持转录结构，不能证明编码起止点、翻译或过屏蔽的因果关系。

[四项摘要](../runs/a3.mK84kr9k/report/prior_drafts.tsv) · [4×13 逐样本](../runs/a3.mK84kr9k/report/prior_draft_support.tsv) · [触发冲突的接头](../runs/cases.3jvTDNiF/alternative_splices.tsv)

## 6　原缺证据组和新释放位点

| 组别 | 事件 | 外显子化候选 | 吞并 | 弃权 | 其中 13 份 BAM 的 CDS 均零覆盖 |
|---|---:|---:|---:|---:|---:|
| 原 9 个缺证据单基因 | 9 | 0 | 0 | 9 | 7 |
| 多基因拆出且有明确 TE 与 CDS 相交的单基因 | 59 | 7 | 0 | 52 | 15 |
| 另列拆小后仍为多基因且存在 CDS 重叠的事件 | 2 | 0 | 0 | 2 | 0 |

原组零覆盖为 g1764、g2823、g2874、g2883、g2887、g2995、g3037。g2941 在 RG-P3-Xy-2 仅 1 个 CDS 片段，TE 接头为 0、1，标弱阳性并保护。g1746 在 RG_Leaf 有 145 个 CDS 片段，接头 15、内部跨界 17 和 26，因竞争剪接弃权。未观测到片段仅说明这些样本和过滤条件下无覆盖。

59 个新单基因中的 7 个外显子化候选为 g246、g522、g1123、g1547、g2240、g2428、g3638。52 个弃权按互斥解释拆为 15 个全零、13 个低覆盖、11 个弱阳性、10 个冲突、3 个有覆盖但证据不足。单样本最高 CDS 片段为 1–4 的低覆盖共 15 个，其中 2 个同时触发优先保护，不能重复计数。全 Chr1 另外 4 个外显子化候选为 g198、g935、g1743、g1744。

11 个候选均受保护，8 个有链特异样本达标。**g1744、g2240、g3638 仅非链特异 RG_Leaf 达标**，需补核方向和潜在邻近转录。例举 g246 在 RG-P3-Xy-1 有 428 个 CDS 片段，规范接头 100，TE 两侧跨界 76、92，53 个 TE 碱基全部 ≥3×。g1123 在 RG-P3-Ph-1 有 177 个片段，TE 接头 12、18，内部跨界 19、18，跳读 0，39 个 TE 碱基全部 ≥3×。g2240 在 RG_Leaf 的接头 16、6，内部跨界 5、4，43 个 TE 碱基全部 ≥3×。读数支持当前模型的转录，不能单凭重叠和转录推断外显子的演化来源。

[逐位点示例与深度](../runs/cases.3jvTDNiF/CASES.md) · [事件表](../runs/a3.mK84kr9k/report/cohorts.tsv) · [逐转录本及样本](../runs/a3.mK84kr9k/report/cohort_samples.tsv) · [分组统计](../runs/a3.mK84kr9k/report/cohorts.json)。原 9 个及 11 个外显子化候选重读 BAM 共 260 行，按读名合并碱基区间，核对宿主和 CDS 片段及覆盖。其余模型提供宿主覆盖广度和片段数，未重算的深度以缺失表示。

## 7　33 个 REXdb 阳性模型

原 33 个达到域并集 ≥100 aa 或 ≥25%、i-E ≤1e-5 的模型，拆簇后全部独立成事件。a3 达标名单无增减。该名单含仅命中 GAG 的 g1823、g2501、g2881，不能笼统称为 33 个催化域阳性。RH 17、aRH 6、TPase 9、PROT 4、INT 1、ENDO 1，类别可重叠。g1197 纳入 LINE-ENDO 和 LINE-RH。g885 的 Ty3-CHD 命中位于 328–383 aa，i-E 为 2.6e-8，原来就未达到 33 例的门槛。新版计入辅助表，正式域 0 aa，A/B 均按局部无重复弃权，不再触发驯化冲突。

| 局部明确 TE 重叠 | 明确 TE / CDS bp | 域 | 有 CDS 片段的样本数 |
|---|---:|---|---:|
| g1231 | 1,644 / 2,874 | Ty1-INT、Ty1-PROT、Ty3-INT | 2 |
| g1251 | 682 / 1,200 | LINE-RH、Ty3-aRH | 0 |
| g2881 | 465 / 1,341 | Ty3-GAG | 0 |
| g2941 | 813 / 3,879 | MuDR-TPase | 1 |
| g2989 | 112 / 324 | LINE-RH | 0 |
| g3657 | 263 / 684 | LINE-RH、Ty3-aRH | 1 |

其余 27 个没有明确 TE 与 CDS 重叠。由原始 LB.fa.out 重新相交，33 个的 Unknown 和全部 uncertain 均为 0 bp。15 个有 CDS 片段，18 个全零。只有 g2000 有合格宿主投影 AT1G24095.1，无强匹配。没有模型达到 80%。本轮不新增判定档。下轮若建立人工复核队列，先看上述 6 个部分重叠位点，单独标记仅 GAG 的 g2881。该组没有 Unknown 阳性实例，无法用于评估未分类重复规则。

[33 模型一览](../runs/a3.mK84kr9k/domains33/REPORT.md) · [逐模型重叠、域、宿主与决策](../runs/a3.mK84kr9k/domains33/models.tsv) · [逐样本](../runs/a3.mK84kr9k/domains33/samples.tsv) · [域坐标](../runs/a3.mK84kr9k/domains33/domains.tsv) · [重复原始交集](../runs/a3.mK84kr9k/domains33/repeat_hits.tsv) · [辅助命中](../runs/a3.mK84kr9k/B/evidence/review_auxiliary.tsv)
