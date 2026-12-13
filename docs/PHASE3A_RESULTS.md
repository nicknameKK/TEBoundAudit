# Phase 3A　Col-0 TAIR10 Chr4 跨属零调参审计

**4,174 个编码基因全部唯一归属，1,605 个正式事件中有 49 个受显式保护，而朴素 10% 规则会将这 49 个全部标记为拟清除。** 仅有 1 个纯 TE 候选和 1 个裂分候选，两者均有需要人工核查的反向证据。唯一导出的草案为 `REVIEW_ONLY`，原始基因注释未改写。以下路径以精简证据包的 `review/` 为根。

[精简证据包](../runs/p3release.aYveJbUp/p3release.aYveJbUp.tar.gz) 共 116,285,153 字节，SHA-256 为 `0ad5b2611875e0917c682777cc0df0eb54e510896fa57f98f4da55f70107a3a2`。封装快照 `faa2331`，LSF 作业 488976。[包外摘要](../runs/p3release.aYveJbUp/ARCHIVE.sha256)、[包内清单](../runs/p3release.aYveJbUp/review/SHA256SUMS.txt)和[独立复算结果](../runs/p3release.aYveJbUp/RECHECK.json)均已回传，集群及本地核验 507/507。此归档索引在封装后补入，仅见于包外文档。

可直接查阅[正式原表](../runs/p3release.aYveJbUp/review/chr4/A/result/audit.tsv)、[候选及保护清单](../runs/p3release.aYveJbUp/review/details/focus.tsv)、[逐事件基线](../runs/p3release.aYveJbUp/review/chr4/topics/coordinate_baseline.tsv)、[EDTA 原始轨道](../runs/p3release.aYveJbUp/review/edta/Col-0.EDTA.TEanno.gff3)和[跨属查询库](../runs/p3release.aYveJbUp/review/preparation/host/clean_host_naurg.faa)。

## Chr4 编码基因归属

原 GFF3 中 Chr4 有 4,180 条 `gene` 特征。其中 6 条为 `nontranslating_CDS`，在总表归入 `no_coding_transcript`，不计入 4,174 个 `protein_coding` 基因。按照原件逐一比对 ID、染色体、链与坐标，共 4,174/4,174 个编码基因唯一归属，零重复、零遗漏。

| 归属 | 编码基因 |
|---|---:|
| 正式 TE 邻近事件 | 1,667 |
| 扫描窗外 | 1,990 |
| 拆簇后窗外 | 517 |
| 整个编码基因因模型拒收退出 | 0 |
| 合计 | 4,174 |

992 个父窗含 2,184 个基因。拆簇得到 2,122 个子事件，迁出 517 个单基因事件后，1,605 个正式事件中 1,581 个有明确 TE，24 个仅有不确定重复。逐基因核算见 `chr4/topics/genes.tsv` 与 `chr4/refined/gene_ownership.tsv`。模型拒收表共 0 条。初始 3,782 条候选转录本有 3,770 条进入域检索，12 条翻译质控未通过（8 条在正式事件中，4 条已迁出），单列于 `followup/domain_exclusions.tsv`。这些条目不能解读为域阴性，也不等于整基因被拒收。

### 全量投影与复核

三分片以同一 53,625 条查询库逐窗运行 miniprot 0.18。992 个父窗和 205 个独立子窗的耗时中位数分别为 5.537、4.254 秒。补投影占正式事件 205/1,605（12.77%）。另有父窗核心复查 21 次、子窗核心复查 183 次。独立重读全部 1,401 份压缩投影，共 75,128,625 个查询与窗口组合，未发现错窗、查询缺失、额外查询或截流，每查询单次最多 18 条记录，低于输出上限 30。1,582 个正式事件投影状态完整，23 个有窗内其他位点竞争，其中 21 个最终以 `projection_unresolved` 弃权。逐次检验见 `details/raw_queries.tsv`。

## 同分母 A 组与坐标基线

按 a5 规则，每事件任一转录本明确 TE 与 CDS 重叠比例 ≥10% 即记为拟清除，事件只计一次。从逐 CDS 区间重新求交得到相同的 218 个事件，涉及 220 个基因、361 条达标转录本。若只看代表组合，拟清除事件为 214。按事件 CDS 并集复核也为 214。两种口径均不改变正式统计。

| 冻结标签 | A 组事件 | 其中朴素规则拟清除 |
|---|---:|---:|
| TE_SWALLOWED_EXON | 0 | 0 |
| TE_SPLIT_GENE | 1 | 0 |
| MASKING_TRUNCATED_GENE | 0 | 0 |
| PURE_TE_MISANNOTATED_AS_GENE | 1 | 1 |
| GENUINE_TE_EXONIZATION | 0 | 0 |
| CLEAN_INTACT_BOUNDARY | 314 | 0 |
| AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE | 1,289 | 217 |
| 合计 | 1,605 | 218 |

弃权率 80.31%。朴素规则拟清除 13.58% 的正式事件，其中 49 个有显式保护，168 个为无显式保护的弃权，1 个为纯 TE 候选。49 个事件均可在同一转录本上核实保护与坐标命中。唯一裂分草案未达到 10%。无 RNA 时，不能把 49 个保护冲突当成已证实驯化，也不能根据吞并和外显子化均为 0 推断它们生物学上不存在。

| 弃权原因 | 事件 | 其中朴素规则拟清除 |
|---|---:|---:|
| insufficient_evidence | 667 | 0 |
| gray_zone_overlap_or_coverage | 353 | 69 |
| te_exon_lacks_transcript_evidence | 108 | 86 |
| ambiguous_paralog_or_tandem_split | 54 | 6 |
| te_domestication_conflict | 49 | 49 |
| repeat_class_unresolved | 24 | 0 |
| projection_unresolved | 21 | 7 |
| isoform_conflict | 13 | 0 |

### 多异构体的聚合行为

1,667 个正式基因对应 2,874 个转录本、2,895 个成员组合。固定同簇其他成员，仅切换目标基因转录本，610 个多异构体基因中有 467 个主标签稳定，143 个出现标签变化，其中 13 个发生明确结论互斥。按事件计，593 个多组合事件中，331 个标签与原因一致，121 个只有弃权原因不同，128 个兼有明确结论和弃权，13 个因互斥触发 `isoform_conflict`。95 个事件的最终主标签与代表组合不同。

`AT4G05430` 是截断候选未升级为正式草案的例子。其 .1 为灰区，.2 触发截断恢复，.3 为完整边界。基因最终以 `isoform_conflict` 弃权且无草案，故正式截断数仍为 0。详见 `chr4/topics/multi_isoform_genes.tsv`、`chr4/topics/isoform_conflict.tsv` 和 `chr4/A/result/transcript_decisions.tsv`。

## 位点复核与解释边界

### 唯一纯 TE 候选 AT4G29090

Chr4 正链 14,333,528–14,335,255。原 CDS 的 1,728/1,728 bp 与 `DNA/Helitron` 重叠，检索完整且未检出合格宿主匹配。575 aa 蛋白中的 LINE-RH 与两个 Ty3-aRH 命中重叠于 433–549 aa，最小 i-Evalue 为 3.4×10⁻²⁶。三者并集仅 117 aa（20.35%），依靠 ≥100 aa 分支过门，未达 25% 分支。

原 GFF3 和 [NCBI Gene](https://www.ncbi.nlm.nih.gov/gene/829030) 都将该位点注为 RNase H 样蛋白。TE 轨道与域来源分属不同类别，三个命中也集中在同一片段。保留冻结判定，优先核查重复边界、邻近结构和宿主同源来源，不据此删除基因。该位点没有导出草案。

### 唯一裂分候选 AT4G24680 / AT4G24690

原模型为 [MOS1](https://www.ncbi.nlm.nih.gov/gene/828570) 和 [NBR1](https://www.ncbi.nlm.nih.gov/gene/828571)，共 6 条转录本。两基因间距 937 bp，其中 488 bp 命中 DNA/Helitron，全部原 CDS 的明确 TE 占比为 0。萝卜 `Chr4.t889` 蛋白长 2,115 aa，单条连续投影覆盖两个成员，序列一致性 69.58%，成员覆盖并集 95.51%，增益 31.54 个百分点。草案为 `intronic_te_split`，新增 128 bp、移去 110 bp 原 CDS，新增 CDS 与明确 TE 重叠 0 bp，3 个新增内含子无独立 RNA 数据可核。

在 6 条保留投影中，只有这 1 条跨两个成员。另有 `Chr2.t4982` 和 `Chr2.t4983` 分别命中 MOS1 与 NBR1，查询覆盖率 100% 和 98.16%，一致性 71.84% 和 78.69%，两条均未通过完整 ORF 检查。独立双基因解释仍有支持。应先排查桥接参考的融合注释及真实跨基因剪接，现阶段维持两条原注释。详见 `followup/split_projections.tsv` 及唯一只读草案 `chr4/A/result/proposed_fixes.gff3`。

### 显式保护实例与经典基因

- `AT4G09800/RPS18C` 的 CDS 459/459 bp 命中 DNA/Helitron，宿主投影 `Chr9.t4292` 一致性 98.68%，查询覆盖 99.34%。原模型受保护，未输出修复草案。
- `AT4G02590/UNE12` 三条 CDS 均 100% 落入 DNA/Helitron，`Chr1.t161` 一致性 80.86%。.1 与 .2 触发保护，.3 落在灰区，事件最终保持 `te_domestication_conflict` 和 `protected=true`。
- `AT4G05540` 的 CDS 1,991/2,070 bp 与 DNA/DTM 或 DNA/Helitron 重叠，宿主匹配 `Chr9.t4627` 一致性 71.13%，同样受保护。上述三例均会被朴素规则标记。
- [FAR1](https://www.ncbi.nlm.nih.gov/gene/827173)（AT4G15090，4:8,614,060–8,618,173，5 条 mRNA）在初筛窗外，没有被拟清除或修复，不能计为保护规则命中。[FHY3](https://www.ncbi.nlm.nih.gov/gene/821781) 在 Chr3。本次未审计其他染色体的基因。
- 对照 [MUSTANG 家族研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC3435246/) 的 MUG1–8 位点，未见 Chr4 成员。原 GFF3 的各类特征 ID 和父子关系可定位 MUG3（Chr1）、MUG7（Chr3），其余 6 个预列 ID 未匹配，不能据此推断基因组缺失。补查 [FRS 位点](https://academic.oup.com/plphys/article/199/2/kiaf475/8268018) 时，FRS1 在拆簇后迁出，FRS5、FRS9 均在初筛窗外。以上经典位点没有进入本轮可测的显式保护分母。

事后查阅原 GFF3 与公开位点记录仅用于解释结果，未用于筛选参考、选择窗口或分诊。按位点核对可查 `chr4/topics/landmarks.tsv`、`followup/panel_all_features.tsv`、`followup/source_annotations.tsv`、`details/focus.tsv` 和 `chr4/topics/protection.tsv`。

## 冻结范围与独立输入

推断版本为 `v0.1.0a6`，对照提交 `80bc660fe244870dc95e5fff5b13fb2bda93f8e4`。各作业核对源码、配置、Phase 1 清洗器、域检索器及表结构摘要。配置 SHA-256 为 `f488a7f6f1601375c662f6d9ee5e3cce03574b92dd7c8d2a15cf04581ddc002d`。七类标签及阈值保持冻结，纯 TE 门槛仍为 80%。新增脚本只负责准备输入、选取父窗口、运行和核对结果。目标是测试换物种、换 TE 轨道与多异构体输入的行为。A 组仅有跨属同源和 REXdb 域，未提供 RNA、Iso-Seq 或独立真值，不能报告生物学准确率或真实误杀率。

### 原始萝卜查询库

只读使用原始 `LB.fa`、`LB_final.evm.gff3`、`LB.evm.prot.fa`，不使用 a5/a6 草案或拟南芥蛋白。逐 CDS 翻译与原蛋白核对通过 54,221/54,221。沿用 Phase 1 关键词、基因级排除、REXdb Viridiplantae v4.0 和 TIR v3 双库 hmmsearch 及逐基因保留最长合格蛋白规则。两库分别命中 596 和 118 条，后者均在前者内，排除并集为 596，最终 53,625 条对应 53,625 个基因。关键词与驯化名录分别为 0 条，EVM 描述较少，空表不能排除未命名驯化基因。

`preparation/host/` 收录 `clean_host_naurg.faa`、去留表、`domestication_review.tsv`、`translation_check.tsv`、两份原始域表和 `INPUT_MANIFEST.tsv`。宿主 FASTA 的 SHA-256 为 `84976d307b77f1859bb68ec6ea91cf8c0a31f0b3a57b3a552fbce2cc2b89844a`。

### 目标参考和 EDTA 实测

Ensembl Plants 63 TAIR10 未屏蔽参考全长 119,667,750 bp。去除 Mt 366,924 bp 和 Pt 154,478 bp 后，保留原 ID 1–5 的核序列共 **119,146,348 bp**。逐序列长度和散列见 `preparation/reference/contigs.tsv`。核 FASTA 的 SHA-256 为 `1b2b999431bdca667b3181c15dcbdc6b38b64001da07eec8149b674a28848754`，原始基因 GFF3.gz 的 SHA-256 为 `39f97354999cc9599ee93198c196d23355f1c34162ae0b98e2b82197cf325903`。

EDTA 2.0.1 先在 `4:1–2,000,000` 冒烟，检查依赖并实际运行 LTR_FINDER、LTR_retriever、TIR-Learner、HelitronScanner、RepeatModeler 和 RepeatMasker。仅冒烟额外启用 `--sensitive 1`。切片输出 193 条通过坐标和解析核对，169 条明确、24 条不确定。局部中间文件无重复命中、部分密码子提醒及补充库无 HMM 命中后跳过二次分类均可在日志中追溯，未发现子程序执行错误。

通过后在新目录以整套核序列从头建库，使用 `EDTA.pl --genome Col-0.fa --species others --anno 1 --threads 4`。申请 LSF 16 槽，考虑内部多线程，EDTA 设 4 个工作线程。正式运行按标准默认值跳过 RepeatModeler 扩展，不提供宿主 CDS，不使用切片生成的库。原生 GFF3 与 `edta/Col-0.EDTA.TEanno.gff3` 摘要均为 `a8a206755f61432eaa7f5046528729c0c1f375513c1a416efe8b1b61a2a315b4`。

| 范围 | 总记录 | 明确 TE | 不确定 | 全部区间并集 bp | 明确并集 bp | 不确定并集 bp | 两类交叠 bp |
|---|---:|---:|---:|---:|---:|---:|---:|
| 五条核染色体 | 25,965 | 25,009 | 956 | 17,066,142 | 16,476,095 | 600,594 | 10,547 |
| Chr4 | 4,633 | 4,431 | 202 | 3,080,761 | 2,920,009 | 162,165 | 1,413 |

全部记录均读取 `Classification`，属性回退、越界和重复特征 ID 均为 0。1,035 条父子链接经过核查。GFF3 的 1 基闭区间转成 0 基半开区间后按染色体求并集，包含嵌套区间。全库直接相加为 19,316,797 bp，并集后减少 2,250,655 bp，覆盖核序列 14.3237%。Chr4 直接相加为 3,505,675 bp，并集后减少 424,914 bp，覆盖 16.5765%，明确 TE 覆盖 15.7116%。

全库共 14 种原始类别。DNA 17,015 条、LTR 7,994 条均按冻结规则映射为明确 TE，含 `DNA/Helitron` 12,047 条及 `LTR/unknown` 1,346 条。另有 `MITE/DTA` 96、`MITE/DTC` 13、`MITE/DTH` 48、`MITE/DTM` 796、`MITE/DTT` 3 条未映射为明确 TE。保留其不确定状态，不并入 10% 或 80% 门槛的明确 TE 分子。Chr4 的 202 条未映射记录中，DTA、DTC、DTH、DTM 依次为 16、3、8、175 条，DTT 为 0。详见 `edta/review/genome_qc/` 和 `details/edta_by_seqid_class.tsv`，不同类别的并集长度不可直接相加。

## 100 窗口放行核验

先扫描整条 Chr4，再按父事件 ID 的字典序锁定前 100 个完整窗口。未截断簇成员或上下文，列表 SHA-256 为 `3a04a24893922bd8516fca319aef69371e8b09cf4cc06c07a4ecfd75ba4f8be9`。这 100 个窗口是全量复核的子集，未与全量分母相加。

- 221 个父窗基因经 114 条断边得到 214 个子事件。52 个单基因迁出，169 个基因落入 162 个正式事件，归属逐一核对。60 个多异构体基因分布在 59 个事件中，`isoform_conflict` 为 0。
- 21 个父窗口涉及补投影，27 个独立子窗占正式事件的 16.67%。另有 3 次父窗和 22 次子窗核心区复查。原始 152 次搜索逐条核对 8,151,000 个查询和窗口组合，参考错配、缺失、额外查询、达到输出上限均为 0。4 个 `projection_unresolved` 均为 `off_locus_competition`。
- 父窗 miniprot 耗时中位数 5.341 秒，独立子窗 4.381 秒。父窗三分片并行跨度 220.77 秒，单进程峰值 RSS 0.540 GB，LSF 作业峰值 652 MB。逐窗数据见 `pilot/timing/windows.tsv`，原始查询复核见 `pilot/check/searches.tsv`。
- 29 个完整边界、1 个纯 TE 候选、132 个弃权。小试通过并校验输入锁后，全量独立重跑全部父窗，包含这 100 个窗口。

## 作业与复算

LSF 全部使用 `normal`、`span[hosts=1]`。下表为 LSF 的运行时长及整作业内存峰值，不含队列等待。EDTA 使用独立 conda 环境，其余分析在 liftoff_lb 运行。

| 步骤 | 作业号 | 槽位 | 秒 | 峰值 MB |
|---|---|---:|---:|---:|
| NAU-RG 清洗 | 488831 | 12 | 45 | 408 |
| 切片冒烟 | 488832 | 16 | 450 | 288 |
| 核基因组 EDTA | 488839 | 16 | 11,557 | 1,762 |
| 100 窗口 | 488858 | 12 | 302 | 652 |
| 全 Chr4 | 488859 | 12 | 2,560 | 1,458 |
| 逐查询复核 | 488950 | 2 | 130 | 361 |

原始运行目录依次为 `p3host.cfsv8CkM`、`p3smoke.U9sHwCFu`、`p3edta.Z2HJ8QiP`、`p3chr.JbvwKxji`、`p3chr.Xmcx9fmS` 和 `p3details.JxQuko4P`。位点复核作业 488974 在 `p3qc.ili8268q` 运行。封存作业与所有推断阶段分离。

- `chr4/A/result/audit.tsv` 为 82 列正式原表。坐标除特别注明外按 0 基半开区间，GFF3 以及上文位点用 1 基闭区间。只读草案权限为 0444，未将任何草案应用到原 GFF3。
- `chr4/topics/` 包括全基因、转录本、坐标基线、七类统计、弃权原因及案例表。`chr4/A/evidence/domains.tsv` 保留原始域显著性和接受状态。`pilot/` 为前 100 窗口的独立记录。
- 小试与全量间 162 个正式事件的特征和审计行逐字段相同。共 5 个事件、86 条域记录的 i-Evalue 数值不同，两次检索的目标蛋白集合大小不同。域身份、区间、接受状态及最终决策均未变化。详见包根目录 `RECHECK.json` 的 `comparison`。
- 在解包后的 `review/` 内用 Python 3.11+ 运行 `python cluster/p3a_recheck.py .`。脚本校验 `SHA256SUMS.txt`，重算 EDTA 区间、归属和坐标基线，比较小试与全量。宿主强度来自决策轨迹。该脚本无需外部软件，不重新执行比对或域检索。
- 各阶段 `SOURCE_SHA256SUMS.txt` 是集群原件清单，包内总清单以 `review/SHA256SUMS.txt` 为准。原始压缩投影、大型中间 JSON 与原始参考基因组留在集群。`pilot/raw_projections.tsv` 与 `chr4/raw_projections.tsv` 保留相对于各作业 `work/` 的路径、大小和 SHA-256。EDTA 建库原始输出按作业清单核对文件大小，打包时另计算库文件 SHA-256。
