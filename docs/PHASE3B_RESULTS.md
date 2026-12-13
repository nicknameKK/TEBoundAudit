# TEBoundAudit v0.1.0-rc1　Phase 3B 全核基因组跨属审计

**结论**　Col-0 的 27,420 个核编码基因逐 ID 唯一归属。10,205 个正式事件中，朴素 10% 规则拟清除 1,469 个。其中 358 个事件内有 365 个基因在同一转录本上同时满足强宿主匹配、10% 坐标命中和显式驯化冲突保护。新护栏拦截 1/5 个结构裂分候选，正是 MOS1/NBR1。剩余 4 个裂分、2 个截断和 11 个纯 TE 判定均需复核。

本轮仅运行 A 组，同源与域证据均独立于待审计的拟南芥蛋白序列。没有输入 Col-0 RNA 或外部真值，以上为候选及规则差异，不能解释为已证实的误删率、真实裂分数或保护灵敏度。原始输入均未改写。以下路径以精简包内 `review/` 为根。

## 1　冻结范围与两侧回归

软件发行标记为 `v0.1.0-rc1`，Python 版本串为 `0.1.0rc1`。配置 SHA-256 为 `9fe43125851f064057a4a3acf6bfb687670caa26f479d034f0a43ef95ccd02e7`。单测逐项验证配置相对于 a6 仅在 `repeats.include_classes` 增加 `MITE`。保持七类、全部数值阈值及 82 列原表，纯 TE 仍要求明确 CDS 重叠 ≥80%。含问号的 MITE 仍属于不确定重复。

在每个转录本组合中，先确定符合原判据的单投影桥接候选，再检验能否将其分解为独立单成员参考。排除桥接参考。同链可信命中沿用 30 aa 锚定规则，若同一条参考在该组合中能锚定多个成员，即使是不同局部投影也不充当独立证人。每个成员均须有不同参考满足 identity ≥60%、fs 和 ptc 均为 0、成员上的查询覆盖 ≥80% 且对该成员模型 CDS 覆盖 ≥80%。不要求独立参考的投影为完整 ORF。查询覆盖由落在成员 CDS 上的查询氨基酸并集计算。

在形成一致的裂分结论并复核独立转录证据后，只要有一组完整的分解证据，且草案未达到 `RNA_SUPPORTED_RECOVERY`，即以 `reference_chimera_or_split_conflict` 保护性弃权，不写出修复。保留原接头否决优先级。对有独立参考竞争的内含子裂分，严格的同样本 BAM 支持或同样本至少两条覆盖整条投影 CDS 剪接链的独立全长分子，可在具备跨成员新增剪接时提供支持。单纯表达、来自不同样本的零散片段不能代替桥接实证。该路径用构造样例验证，本轮没有提供 Col-0 转录样本。

| 基准 | 正确数 | 场景 03 | 场景 08 | 场景 11 | 三项红线 | 对 a6 新错误 |
|---|---:|---:|---:|---:|---|---:|
| 主组 | 120/120 | 10/10 | 10/10 | 10/10 | 0 / 0 / 0 | 0 |
| 首次跨属分化 | 118/120 | 10/10 | 9/10 | 10/10 | 0 / 0 / 0 | 0 |
| 独立留出 | 116/120 | 10/10 | 9/10 | 10/10 | 0 / 0 / 0 | 0 |

- 作业 489015 通过 154 项单测，含 11 项新增测试。用三套封存的模拟输入重新扫描、投影、拆簇、提取证据、分诊并独立评分。360 个事件逐项核对标签、原因、保护、机制及草案 ID，变化 0。既有错误保留。红线依次为误清除、误判伪影与串联旁系误裂分。见 `gate/tests.log`、`gate/regression/summary.tsv`。
- 作业 489016 从 a6 的 46,718 个 B 组事件锁定全部 8 个正式裂分事件，核验九条染色体的原投影、扫描和域文件以及 13 份 BAM 和索引。只对这 8 项重取证，8/8 的标签、审查状态、支持样本和导出资格不变，104/104 条逐样本记录与封存列完全一致。6 项为 REVIEW_ONLY。RNA 支持的两项中，Chr5.g5481/g5482 为 13/13，Chr2.g5259/g5260 为 1/13（RG-P1-Ph-1）。8 项均无全成员独立参考分解证据。见 `nau/splits.tsv` 与 `nau/draft_support.tsv`。

## 2　分母与输入核对

用 Ensembl Plants 63 原始 TAIR10 GFF3.gz 重新盘点。原件 27,655 条 `gene` 包括 27,420 个核 `protein_coding`、25 条核 `nontranslating_CDS`、Mt 122 条和 Pt 88 条。所有 27,445 条核 gene 在总账均有唯一记录。25 条不翻译的核基因归入 `no_coding_transcript`。核编码基因核算如下。

| 核序列 | 编码基因 | 正式基因 | 初筛窗外 | 拆簇迁出 | 整基因拒收 | 正式事件 | 基线拟清除事件 | 高保守保护基因且命中基线 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 7,149 | 2,627 | 3,488 | 1,034 | 0 | 2,554 | 355 | 120 |
| 2 | 4,315 | 1,888 | 1,837 | 590 | 0 | 1,830 | 257 | 53 |
| 3 | 5,455 | 2,060 | 2,691 | 704 | 0 | 1,988 | 325 | 68 |
| 4 | 4,174 | 1,668 | 1,984 | 522 | 0 | 1,604 | 222 | 51 |
| 5 | 6,327 | 2,309 | 3,158 | 860 | 0 | 2,229 | 310 | 73 |
| 合计 | 27,420 | 10,552 | 13,158 | 3,710 | 0 | 10,205 | 1,469 | 365 |

6,487 个父窗口拆成 13,915 个子事件，迁出 3,710 个后得到 10,205 个正式事件。模型拒收表 0 行。初筛候选转录本 24,516 条，其中 24,450 条进入 REXdb Viridiplantae v4.0 和 TIR v3 检索，66 条因翻译质控排除，不能按域阴性解读。见 `census/`、`genome/gene_ownership.tsv`、`genome/topics/genes.tsv` 和各染色体 `domains/translations.tsv`。

使用已核验的 119,146,348 bp 核序列、同一 EDTA 2.0.1 整库轨道和 53,625 条洁净 NAU-RG 宿主参考。均未重建或修改。关键散列见 `genome/summary.json` 与每条染色体的 `INPUT_LOCK.sha256`。五条染色体均重新扫描并真实投影，未重用 Chr4 的 a6 决策。

### MITE 的实际影响

25,965/25,965 条 EDTA 特征均由 Classification 明确识别，坐标错误、属性回退、不确定、未识别均为 0。DNA 17,015 条、LTR 7,994 条、MITE 956 条。MITE/DTA、DTC、DTH、DTM、DTT 依次为 96、13、48、796、3 条。MITE 并集 600,594 bp，和既有明确 TE 重叠 10,547 bp，净增 590,047 bp。明确 TE 并集从 16,476,095 bp 增至 17,066,142 bp（14.3237%），没有重复累加嵌套区间。识别完整性仅指轨道内的记录。

固定 rc1 的 10,205 个事件，仅在坐标交集计算中去掉 MITE 再比较。加入 MITE 后，28 个事件中的 41 条转录本增加重叠，基线拟清除从 1,449 个事件升至 1,469 个，净增 20。与实际 a6 Chr4 逐 ID 比较，1,602 个共同事件、3 个仅见于 a6、2 个仅见于 rc1，6 个共同事件的标签变化。原来 49 个显式驯化冲突事件逐 ID 全部保留。见 `details/mite_contribution.tsv`、`details/chr4_transition.tsv`、`edta/review/genome_qc/`。

## 3　七类分布与朴素坐标交集基线

同一正式事件内任一转录本明确 TE 并集占 CDS 长度 ≥10% 就标记该事件一次。1,469 个拟清除事件（14.39%）涉及 1,493 个实际越线基因和 2,363 条越线转录本。只看代表组合会得到 1,453 个，改用所有 CDS 区间的并集会得到 1,451 个。本报告维持逐转录本检验、事件去重的原规则。

| 标签 | 事件 | 基线拟清除 | 导出草案 |
|---|---:|---:|---:|
| TE_SWALLOWED_EXON | 0 | 0 | 0 |
| TE_SPLIT_GENE | 4 | 0 | 4 |
| MASKING_TRUNCATED_GENE | 2 | 0 | 1 |
| PURE_TE_MISANNOTATED_AS_GENE | 11 | 11 | 0 |
| GENUINE_TE_EXONIZATION | 0 | 0 | 0 |
| CLEAN_INTACT_BOUNDARY | 1,996 | 0 | 0 |
| AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE | 8,192 | 1,458 | 0 |
| 全部 | 10,205 | 1,469 | 5 |

8,192 个弃权事件占 80.27%。其中 360 个带显式保护，包括 359 个驯化冲突及 1 个参考蛋白分解冲突。不能把普通弃权计作显式保护。

| 弃权原因 | 事件 | 其中拟清除 |
|---|---:|---:|
| insufficient_evidence | 4,392 | 0 |
| gray_zone_overlap_or_coverage | 2,188 | 424 |
| te_exon_lacks_transcript_evidence | 786 | 628 |
| te_domestication_conflict | 359 | 358 |
| ambiguous_paralog_or_tandem_split | 293 | 29 |
| isoform_conflict | 101 | 0 |
| projection_unresolved | 72 | 19 |
| reference_chimera_or_split_conflict | 1 | 0 |

在 72 个 `projection_unresolved` 事件中，65 个代表组合直接显示邻位竞争，7 个代表组合显示完整、其他异构体组合发生邻位竞争。详见 `diagnostics/projection_contexts.tsv`。原始查询无缺失或截流。

### 高保守基因及多异构体

- 1,469 个基线拟清除事件包含 358 个显式保护事件、1,100 个无显式保护的弃权及 11 个纯 TE 候选。基线也完全漏过 6 个结构恢复候选。两项结果均属于判定差异。
- 6,859 个正式基因有强宿主匹配，735 个在同一转录本上达到强宿主匹配及 10% 重叠。全体有 366 个基因自身触发驯化冲突。取三条件同一转录本的交集，得到 **575 条转录本、365 个去重基因、358 个事件**。365 个基因占基线越线基因的 24.45%。这些基因未必都源于驯化，保守宿主序列与重复轨道重叠也可触发保护。
- 18,126 条正式转录本，共 18,152 个成员组合。固定同簇其他成员，3,868 个多异构体基因中 2,873 个主标签不变（74.28%），995 个有标签变化，其中 101 个有互斥明确结论（2.61%）。按事件，3,803 个多组合事件中，2,083 个标签与原因均一致，731 个只有弃权原因不同，888 个兼有明确标签和弃权，101 个互斥。650 个最终主标签与仅使用代表组合不同。

| 显式保护基因 | 明确 TE / CDS | 代表强参考 | 一致性 | 该成员查询覆盖 |
|---|---|---|---:|---:|
| AT4G09800 / RPS18C | 459/459 | Chr9.t4292 | 98.68% | 99.34% |
| AT3G27830 / RPL12-A | 576/576 | Chr4.t2452 | 85.42% | 99.48% |
| AT4G02590 / UNE12 | 933/933 | Chr1.t161 | 80.86% | 95.54% |
| AT4G05540 | 1,991/2,070 | Chr9.t4627 | 71.13% | 81.35% |

`details/guard_genes.tsv` 每个基因取越线且触发自身保护的重叠比例最高转录本，并列时取较长 CDS。逐转录本证据在 `details/guard_transcripts.tsv` 和 `genome/topics/transcripts.tsv`。原始分类完全独立于这一展示顺序。

## 4　裂分护栏与导出复核

**MOS1/NBR1 是唯一触发新护栏的事件。** Chr4 的 AT4G24680 和 AT4G24690 虽然被 Chr4.t889 连续桥接，全部 5 个组合均有 Chr2.t4982 和 Chr2.t4983 分别独立支持。以组合 0 为例，两个独立参考的氨基酸一致性为 71.84% 和 78.69%，在成员上的查询覆盖为 98.15% 和 96.46%，模型 CDS 覆盖为 95.73% 和 98.16%。二者均 fs=ptc=0 且 complete=false。输出 `protected=true`、`reference_chimera_or_split_conflict`，无 fix_id。10 条逐成员证据见 `genome/A/independent_split_refs.tsv`。结构复核字段可保留 REVIEW_ONLY，实际导出以 fix_id 与 GFF3 共同核实。

| 位点 | 当前结果 | 复核重点 |
|---|---|---|
| AT1G51840 / AT1G51830 | 裂分，已导出 | Chr5.t4811 桥接，增加 6 bp，移去 78 bp |
| AT3G53350 / AT3G53340 | 裂分，已导出 | RIP3 / NF-YB10，增加 10 bp，移去 273 bp。仅后者有合格独立参考 Chr3.t4332 |
| AT5G13650 / AT5G13660 | 裂分，已导出 | 仅前者有 Chr7.t736 等单侧支持，移去 78 bp |
| AT5G24330 / AT5G24320 | 裂分，已导出 | Chr4.t1872 桥接，增加 63 bp，移去 18 bp |
| AT1G31200 / PP2-A9 | 截断，未导出 | 恢复 49 aa，投影与 AT1G31190 的基因区间重叠 8 bp |
| AT2G38255 | 截断，已导出 | 恢复 140 aa，新增 429 bp，移去 45 bp |

剩余 4 个裂分事件仅表示未满足完整分解条件。建议优先人工查看 RIP3 / NF-YB10。所有 5 份草案均为 REVIEW_ONLY 且文件权限为 0444。11 个纯 TE 候选均未导出删除操作。Chr4 的 AT4G29090 仍为纯 TE 候选，原 DNA/Helitron 轨道与 LINE/LTR 的 RNase H 类域不一致，延续人工复核。见 `details/focused_events.tsv`、`diagnostics/export_decisions.tsv`、`diagnostics/alternative_refs.tsv`。

## 5　经典驯化基因面板

只在预测结束后按公开 AGI 号逐层查找。面板来源见 [FRS 家族研究](https://academic.oup.com/plphys/article/199/2/kiaf475/8268018) 和 [MUSTANG 家族研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC3435246/)。单纯别名线索不代替原件稳定 ID 匹配。22 个预列基因中精确匹配 16 个。

| 去向 | 位点 |
|---|---|
| 进入正式审计，3 个 | FHY3（AT3G22170）、FRS10（AT5G28530）、FRS11（AT1G10240） |
| 拆簇后迁出，2 个 | FRS1、FRS3 |
| 初筛窗外，11 个 | FAR1、FRS2、FRS4–9、FRS12、MUG3、MUG7 |
| 原注释未匹配，6 个 | MUG1、MUG2、MUG4、MUG5、MUG6、MUG8 |

进入正式审计的 3 个基因明确 TE 与 CDS 重叠比例均为 0，均为 insufficient_evidence 弃权。面板未出现拟清除、吞并、修复或其他事件草案跨入面板位点的情况。没有面板成员命中显式保护。窗外或原注释缺失不构成保护测试，不能据此证明全家族均受保护，也不能推断 6 个未匹配基因在基因组上缺失。逐条位置、状态、别名证据和来源见 `panel/landmarks.tsv`、`panel/match_evidence.tsv` 和 `cluster/rc_landmarks.tsv`。

## 6　资源、文件与复算

五个单节点任务在 LSF normal 队列使用 liftoff_lb 环境，每个 12 槽，miniprot 0.18 按染色体内的三个分片逐窗投影。命令、输入锁和工作目录记录在各 `Chr*/` 下。各作业运行时间有重叠。

| 核序列 | 作业 | 秒 | 峰值 MB | 父窗口 | 补投影 | 核心区复查 | 全部搜索 |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1 | 489020 | 4,550 | 1,380 | 1,694 | 271 | 278 | 2,243 |
| 2 | 489023 | 2,817 | 1,091 | 1,063 | 267 | 280 | 1,610 |
| 3 | 489022 | 3,785 | 1,109 | 1,314 | 223 | 231 | 1,768 |
| 4 | 489019 | 2,616 | 1,252 | 984 | 209 | 206 | 1,399 |
| 5 | 489021 | 4,273 | 1,139 | 1,432 | 257 | 254 | 1,943 |

作业 489024 核查来源，489060 合并并重读原始压缩投影，489064 核对导出和替代参考。全量 6,487 个父窗、1,227 个独立子窗、1,249 个核心区复查，共 8,963 次。逐窗核对 DNA、目标和 53,625 个查询 ID，共 480,640,875 个查询与窗口组合，缺失、额外、截流均为 0，单查询最多 22 条记录。原始压缩投影总计 4,138,842,187 字节，留在集群。详见 `raw_summary.tsv`、各 `Chr*/raw_projections.tsv`、`raw_projections.sha256` 及 `raw_query_checks.tsv`，路径相对于 `resources.tsv` 中对应作业的 `work/` 目录。

- `genome/A/audit.tsv` 为全核基因组正式表，`genome/A/proposed_fixes.gff3` 为只读建议。普通区间为 0 基半开，GFF3 和标有 start1 的展示坐标为 1 基闭区间。
- `genome/by_chromosome.tsv` 与 `genome/reasons_by_chromosome.tsv` 用于按染色体重算。`genome/topics/coordinate_baseline.tsv` 为逐事件基线。单个事件可以含多个基因和多个转录本。
- 在解包后 `review/` 中用 Python 3.11+ 运行 `python cluster/rc_verify.py .`，脚本核对总清单、EDTA 区间、事件归属、保护、CDS 重叠、基线、合并结果和 GFF3。核验结果在包根目录 `RECHECK.json`。主清单为 `review/SHA256SUMS.txt`。各阶段的 SOURCE_SHA256SUMS.txt 描述原集群文件，含未回传的大型中间文件。
- 精简包提供查询库、EDTA GFF3、输入散列、逐事件结果和原始证据索引。离线复核使用存档宿主及域指标。重跑实际投影、HMM 检索或 NAU-RG RNA 复核仍需原始输入和计算环境。

## 7　回传索引与最终校验

本节在回传核验后追加于包外文档。封包使用版本 `aa72835dfbcbebbafda28ed465573da2f55a57ad`，LSF 作业 489066。包内原始报告与本文第 1–6 节对应。集群离线复算通过，本地复验归档与清单内全部 1,059 项文件，均一致。

| 核验项 | SHA-256 |
|---|---|
| [精简包，530,892,064 字节](../runs/rcseal.CcMu4CSy/rcseal.CcMu4CSy.tar.gz) | `c072a2cb0029d895ed21ed480f442a85a461570aa00236b6d6f1c5ef64660caa` |
| [逐文件清单](../runs/rcseal.CcMu4CSy/review/SHA256SUMS.txt) | `afa1a13e1cb0de3d07a6c1ab18f6be27b49668e3e92f54554749a76c8e231c4e` |
| [封包原报告](../runs/rcseal.CcMu4CSy/review/REPORT.md) | `a2cc6e12ac3353582bf9fa856e1ad9b1140ba763435418fa399ae0143ea13d90` |
| [正式审计表](../runs/rcseal.CcMu4CSy/review/genome/A/audit.tsv) | `e76ef0ba6cf6db3041941dab216b1a40752256ba588a37268b607a4fff633671` |

- **核验依据**　[归档散列](../runs/rcseal.CcMu4CSy/ARCHIVE.sha256) · [离线复算](../runs/rcseal.CcMu4CSy/RECHECK.json) · [LSF 资源表](../runs/rcseal.CcMu4CSy/review/resources.tsv) · [原始投影核查](../runs/rcseal.CcMu4CSy/review/raw_summary.tsv)
- **回归证据**　[三组基准](../runs/rcseal.CcMu4CSy/review/gate/regression/summary.tsv) · [NAU-RG 裂分复核](../runs/rcseal.CcMu4CSy/review/nau/splits.tsv) · [逐样本证据](../runs/rcseal.CcMu4CSy/review/nau/draft_support.tsv)
- **分母与对照**　[基因归属](../runs/rcseal.CcMu4CSy/review/genome/gene_ownership.tsv) · [分染色体结果](../runs/rcseal.CcMu4CSy/review/genome/by_chromosome.tsv) · [弃权原因](../runs/rcseal.CcMu4CSy/review/genome/reasons_by_chromosome.tsv) · [朴素过滤基线](../runs/rcseal.CcMu4CSy/review/genome/topics/coordinate_baseline.tsv) · [MITE 增量](../runs/rcseal.CcMu4CSy/review/details/mite_contribution.tsv)
- **位点复核**　[独立参考](../runs/rcseal.CcMu4CSy/review/genome/A/independent_split_refs.tsv) · [受保护基因](../runs/rcseal.CcMu4CSy/review/details/guard_genes.tsv) · [面板](../runs/rcseal.CcMu4CSy/review/panel/landmarks.tsv) · [重点事件](../runs/rcseal.CcMu4CSy/review/details/focused_events.tsv) · [草案导出依据](../runs/rcseal.CcMu4CSy/review/diagnostics/export_decisions.tsv) · [只读草案](../runs/rcseal.CcMu4CSy/review/genome/A/proposed_fixes.gff3)
