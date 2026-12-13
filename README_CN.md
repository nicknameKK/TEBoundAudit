<div align="center">

<img src="docs/assets/banner.png" alt="TEBoundAudit — 植物基因与转座子边界伪影只读法医审计工具" width="100%" />

# TEBoundAudit

**面向高转座子植物与非模式真核基因组 GFF3 注释的 TE–基因编码边界伪影只读法医审计工具。**

[![CI](https://github.com/nicknameKK/TEBoundAudit/actions/workflows/ci.yml/badge.svg)](https://github.com/nicknameKK/TEBoundAudit/actions/workflows/ci.yml)
[![Version](https://img.shields.io/badge/version-0.1.0-2563eb.svg)](CHANGELOG.md)
[![Python](https://img.shields.io/badge/python-3.11%E2%80%933.12-3776ab.svg)](pyproject.toml)
[![Platform](https://img.shields.io/badge/platform-Linux-111827.svg)](#安装指南)
[![License: MIT](https://img.shields.io/badge/license-MIT-16a34a.svg)](LICENSE)
[![Read-Only](https://img.shields.io/badge/mode-read--only%20audit-0d9488.svg)](#核心工程原则与安全红线)

[English](README.md) · [为什么需要 TEBoundAudit？](#为什么需要-teboundaudit) · [一分钟示例](#一分钟快速示例纯合成-demo) · [命令行用法](#命令行用法) · [基准与全基因组实测](#基准验证与全基因组实测汇总) · [变更日志](CHANGELOG.md)

</div>

---

## 为什么需要 TEBoundAudit？

在高转座子（TE）比例的植物基因组中，自动基因注释流程（`EVM`、`MAKER`、`BRAKER`、`Helixer` 等）频繁在 TE 与基因边界产生结构伪影：侧翼或内含子 TE 被吞并进编码外显子、单个保守宿主基因被插入的 TE 割裂成两个基因模型、过度 repeat masking 截断真实保守外显子，或纯转座酶/逆转录酶 ORF 被误注为宿主基因。反过来，若按坐标交集一刀切删除所有与重复序列重叠的基因或外显子（如 `bedtools intersect`），又会误杀有真实转录表达的 TE 外显子化与高保守宿主基因，同时对基因裂分和屏蔽截断完全盲区。

**TEBoundAudit** 是一款**严格只读**的命令行审计工具，联合未屏蔽基因组 FASTA、已有 GFF3 基因模型、TE 注释（`RepeatMasker .out` 或 `EDTA GFF3`）、跨物种非 TE 宿主参考蛋白投影（`miniprot`），以及可选的独立转录组（`BAM` / `STAR SJ.out.tab` / 全长 `BED12` 或 `GFF3`）和定位明确的 TE 蛋白结构域（`hmmsearch` / `TEsorter`）证据，对每个 TE 邻近或重叠位点输出可复算的法医分诊结果与只读审查草案。

| 工具类别 | 代表软件 | 核心定位 | TEBoundAudit 的差异化切口 |
| :--- | :--- | :--- | :--- |
| **上游 TE 文库清洗与分类** | `EDTA`、`ProtExcluder`、`RepeatModeler`、`TEsorter`、`TE-Aid` | 在注释前清洗/分类重复文库 | 直接审计**已产出的 GFF3 基因模型**的编码边界与外显子结构 |
| **RNA-seq 嵌合转录本检测** | `ChimeraTE`、`TEProf2`、`TEProf3`、`TEchim` | 从转录组挖掘 TE–基因嵌合转录本 | 面向基因组级 **GFF3 结构伪影法医分诊**（吞并、裂分、截断、纯 TE、完整对照与显式弃权） |
| **坐标过滤与语法校验器** | `bedtools intersect`、`AGAT`、`gff3validator` | 区间重叠剔除或 GFF3 格式检查 | 综合 ORF 完整性、规范剪接、跨物种蛋白边界、串联/嵌合参考防误并及转录可测性 |
| **TEBoundAudit** | `teboundaudit` | **只读 TE–基因边界法医审计** | 七类互斥主标签、强制互斥 `reason_code` 弃权、只读 `0444` 审阅草案与全链路 SHA-256 溯源 |

---

## 核心工程原则与安全红线

- **严格只读，绝不篡改原始输入**：绝不原地改写用户基因组 FASTA、GFF3、TE 注释或 BAM。结构修正建议仅写入独立的 `0444` 只读文件 `proposed_fixes.gff3`，且仅面向 `TE_SWALLOWED_EXON`、`TE_SPLIT_GENE` 与 `MASKING_TRUNCATED_GENE`；`PURE_TE_MISANNOTATED_AS_GENE` 永不自动删除。
- **安全红线优先于召回率**：最小化对真实 TE 外显子化与保守/驯化宿主基因的误清除风险，严格优先于最大化伪影检出。
- **“无表达证据 ≠ 伪影”**：具有规范剪接与完整无 PTC 读框的 TE 重叠外显子，在缺乏转录组数据或宿主基因零表达时，**既不可臆断为 `GENUINE_TE_EXONIZATION`，也严禁草率判为 `TE_SWALLOWED_EXON`**，必须显式弃权（`te_exon_lacks_transcript_evidence`）。
- **非循环同源溯源**：强制拒绝目标物种自身蛋白作为查询库（`reject_self_reference = true`），要求外部跨物种蛋白库附完整去 TE 溯源清单（`provenance.json`、`kept_proteins.tsv`、`excluded_proteins.tsv`）。
- **内置多层植物生物学护栏**：
  - **串联旁系防误合并护栏**：真裂分必须由单条连续蛋白投影有序 N→C 桥接（`max_shorter_segment_overlap <= 0.15`），被 TE 隔开的完整串联重复旁系（`tandem_intact`）须在合并前核验独立支持。
  - **参考蛋白嵌合融合护栏（`reference_chimera_or_split_conflict`）**：当裂分候选簇的每个成员基因均可被不同非桥接参考蛋白独立完整覆盖（`qcov >= 0.80`、`model_cds_coverage >= 0.80`、`identity >= 0.60`、`fs = ptc = 0`）且缺少跨基因转录桥接实证时，保护性阻断误合并。
  - **原接头与竞争异构体阻断**：当恢复/裂分草案替换的原规范接头或 TE 局域第三竞争接头在任一文库达到 `>= 3` 片段且相对比例 `>= 10%` 时，保护性弃权并禁止导出草案。
  - **多异构体安全聚合**：逐转录本评估后合并，仅当同基因不同异构体得出互斥明确标签时触发 `isoform_conflict`，任一受保护或弱阳性异构体均可否决清除。
- **端到端可复算证据链**：每个子命令自动产出 `PARAMETERS.json`、`INPUT_MANIFEST.tsv`、`run.log` 与 `SHA256SUMS.txt`；所有 `miniprot` 关键参数（`-p 0.50`、`-G 50000`、`-e 20000`、`--outs=0.50`、`--outc=0.10`、`--gff`、`-u`）均从 `config/defaults.toml` 显式传入并记录。

---

## 七类互斥法医分诊体系

每个审计事件（单个 TE 邻近基因或同源关联的多基因簇，全基因组 100% 唯一基因归属、零重复计数）输出恰好一个互斥顶层 `label`：

| 顶层主标签 | 性质 | 机制亚型（`mechanism_tag`）与核心判定口径 |
| :--- | :--- | :--- |
| **`TE_SWALLOWED_EXON`** | 注释伪影 | `terminal_te_extension`、`internal_te_pseudo_exon`：跨物种宿主蛋白在 TE 前清晰终止或跳过疑段，且满足宿主表达背景下的可测零跨界支持，或存在非规范剪接/定位 TE 编码域硬污染。 |
| **`TE_SPLIT_GENE`** | 注释伪影 | `intronic_te_split`、`repeat_masked_exon_split`：间隔 `<= 25 kb` 且含 `>= 100 bp` 明确 TE 的相邻同链模型，由单条连续宿主蛋白沿 N→C 有序桥接（并集覆盖 `>= 80%`、增益 `>= 15%`、短段重叠 `<= 15%`），且无串联/嵌合参考冲突。 |
| **`MASKING_TRUNCATED_GENE`** | 注释伪影 | `N_coding_recovery`、`C_coding_recovery`、`internal_coding_recovery`：未屏蔽 DNA 重投影在距 TE `<= 500 bp` 处恢复 `>= 20 aa`（增益 `>= 10%`、恢复后覆盖 `>= 80%`）的完整 ORF 且规范剪接宿主保守编码区。 |
| **`PURE_TE_MISANNOTATED_AS_GENE`** | 注释伪影 | `te_coding_model`：保守三项联合门控——全 CDS 明确 TE 重叠 `>= 80%` **且** 定位明确的 TE 核心编码域并集 `>= 25%` 或 `>= 100 aa`（`i-E <= 1e-5`，排除 `CHD` 等宿主共享辅助域）**且** 完整宿主检索零可信宿主匹配。 |
| **`GENUINE_TE_EXONIZATION`** | 受保护真实生物 | `lineage_specific_te_exonization`（`suspect_host_coverage <= 0.10`）、`conserved_host_or_ancient_te_exon`（`>= 0.50`）、`supported_coding_exon`：与非 TE 宿主 CDS 相连的编码 TE 重叠，获独立规范剪接链（每侧 `>= 3` 唯一片段）或 `>= 2` 条全长分子支持且 ORF 完整。 |
| **`CLEAN_INTACT_BOUNDARY`** | 阴性对照 | `nearby_te`、`intronic_te`、`tandem_intact`：强跨物种宿主匹配、双向 CDS 一致 `>= 90%`、剪接一致、端差 `<= 6 bp`、ORF 完整且无边界污染。 |
| **`AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE`** | 显式弃权 | 必填唯一互斥 `reason_code`：`assembly_n_gap_in_locus`、`te_domestication_conflict`、`homology_transcript_conflict`、`reference_chimera_or_split_conflict`、`te_exon_lacks_transcript_evidence`、`weak_positive`、`ambiguous_paralog_or_tandem_split`、`isoform_conflict`、`projection_unresolved`、`repeat_class_unresolved`、`no_repeat_after_refinement`、`gray_zone_overlap_or_coverage`、`multiple_artifact_hypotheses` 或 `insufficient_evidence`。 |

---

## 流程总览

```text
scan-loci  ──▶  project  ──▶  refine  ──▶  audit-evidence  ──▶  triage
(GFF3/TE)      (miniprot)   (同源拆簇与    (ORF、RNA BAM/SJ、   (七类 audit.tsv
                             子窗补投影)    全长分子、TE 域)     + 0444 只读草案)
                                                                       │
                                                                       ▼
                                                            score（零耦合独立评分器，
                                                            仅用于 Tier 1 合成基准）
```

---

## 安装指南

### 运行依赖
- **Python** `>= 3.11`
- **`miniprot`** `0.18-r281`（实时投影需要，示例回放可省略）
- **`pysam`** `>= 0.22`（可选，仅接入带索引的 RNA-seq `BAM` 时必需）
- **`hmmsearch`**（HMMER 3.x）或 **`TEsorter`**（可选，用于预先生成定位明确的 TE 蛋白结构域表）

### 源码安装

```bash
git clone https://github.com/nicknameKK/TEBoundAudit.git
cd TEBoundAudit

# 核心 CLI（仅依赖 Python 标准库）
python -m pip install .

# 完整测试需要 BAM 支持
python -m pip install ".[bam]"

# 验证 CLI 入口与全部单元测试
teboundaudit --version
teboundaudit --help
python -m unittest discover -s tests
```

---

## 一分钟快速示例（纯合成 Demo）

仓库内置精简的纯合成示例 [examples/quickstart/](examples/quickstart/README.md)（显式标记 `SYNTHETIC_DEMO`），可在 1 分钟内端到端验证完整命令链：

```bash
bash examples/quickstart/run_quickstart.sh
# 可选，使用 PATH 上的 miniprot 0.18-r281 现场投影
bash examples/quickstart/run_quickstart.sh --live
```

默认使用 Bash 离线回放原始投影。8 个合成位点中，7 个由原生 Tier 1 评分器评分，另 1 个单独校验嵌合参考阻断和禁止导出。示例不计入正式基准。若环境中已有 setuptools >=77.0.3，可在源码根目录执行 `python -m pip install --no-index --no-build-isolation .` 离线安装。

---

## 命令行用法

每个子命令要求输出至全新目录，并自动校验上游 `SHA256SUMS.txt` 与冻结配置一致性。

```bash
# 1. 扫描基因 GFF3 与 TE 注释（支持 RepeatMasker .out 或 EDTA GFF3）
teboundaudit scan-loci \
  --fasta genome.fa \
  --genes genes.gff3 \
  --te repeats.EDTA.TEanno.gff3 \
  --species "Arabidopsis thaliana" \
  --assembly TAIR10 \
  --sample col0 \
  --out run/scan

# 2. 用外部跨物种洁净宿主蛋白在隔离未屏蔽窗口上运行 miniprot 投影
teboundaudit project \
  --scan run/scan \
  --proteins clean_host.faa \
  --provenance provenance.json \
  --miniprot miniprot \
  --threads 12 \
  --recheck-empty \
  --out run/project

# 3. 投影后同源驱动拆簇（可选对异位竞争子窗独立补投影）
teboundaudit refine \
  --scan run/scan \
  --project run/project \
  --reproject \
  --proteins clean_host.faa \
  --provenance provenance.json \
  --miniprot miniprot \
  --threads 12 \
  --out run/refined

# 4. 整合可选 RNA-seq（BAM / STAR SJ）、全长分子（BED12 / GFF3）与 TE 结构域证据
teboundaudit audit-evidence \
  --scan run/refined \
  --project run/refined \
  --libraries libraries.tsv \
  --domains rexdb.domtblout \
  --workers 8 \
  --out run/evidence

# 5. 确定性七类法医分诊并导出只读 0444 审查草案
teboundaudit triage \
  --evidence run/evidence \
  --libraries libraries.tsv \
  --out run/result

# 6. 独立示例，仅对与合成真值匹配的 Tier 1 输出评分
teboundaudit score \
  --truth benchmark/truth.tsv \
  --predictions benchmark/result/audit.tsv \
  --out benchmark/score
```

### 核心输入输出约定

- **TE 注释（`--te`）**：支持 RepeatMasker `.out`（推荐，含完整 class/family）与标准 `EDTA` `.TEanno.gff3`。默认明确 TE 大类为 `DNA`、`LTR`、`LINE`、`SINE`、`RC`、`Retroposon` 和 `MITE`；排除 `Satellite`、`Simple_repeat`、`Low_complexity`、`ARTEFACT` 及非 TE RNA；带 `?` 或 `Unknown` 的重复单列记账、不单独触发伪影。
- **跨物种宿主库（`--proteins`、`--provenance`）**：须配套 `provenance.json`、`kept_proteins.tsv` 与 `excluded_proteins.tsv`，核验外部物种与去 TE 清洗摘要；严禁使用待审物种自身蛋白。
- **多样本 RNA-seq（`--libraries`）**：制表符分隔表，表头为 `sample`、`bam`、`library_strand`（`unstranded`、`fr-firststrand` 或 `fr-secondstrand`）。按样本和片段名去重；同源读段的 BAM 与 STAR SJ 严禁叠加。单一建库也可使用可重复参数 `--bam`、`--sj`、`--full`（`[SAMPLE=]FILE`）。
- **TE 蛋白域（`--domains`）**：支持标准化 TSV（`transcript_id`、`domain`、`start_aa`、`end_aa`、`i_evalue`）、`hmmsearch --domtblout` 或带蛋白坐标的 `TEsorter` GFF3。
- **核心输出文件**：
  - `result/audit.tsv` 与 `result/audit.json`：82 列逐事件审计总表（字段定义见 [docs/AUDIT_SCHEMA.tsv](docs/AUDIT_SCHEMA.tsv)），数组列采用 JSON 编码，缺失标量在 TSV 中记 `.`，在 JSON 中记 `null`。
  - `result/proposed_fixes.gff3`：只读（`0444`）结构审查草案，按 `draft_review` 区分 `RNA_SUPPORTED_RECOVERY`、`HOLD_TE_OVERLAP` 与 `REVIEW_ONLY`，绝不修改或删除原始注释。
  - `result/transcript_decisions.tsv`、`result/draft_review.tsv`、`result/original_splice_conflicts.tsv`、`result/independent_split_refs.tsv`、`result/decision_trace.tsv`：完整逐异构体与逐规则回溯明细。
- **全基因组并行扩展**：支持 `scan-loci --seqid <CHR>` 按染色体限定扫描（保留全参考哈希）以及 `project --shard-count N --shard-index i` 轮转分片并行投影。

---

## 基准验证与全基因组实测汇总

下列所有指标均来自冻结配置、封存证据包与独立复核脚本（总索引见 [docs/MASTER_EVIDENCE_INDEX.md](docs/MASTER_EVIDENCE_INDEX.md)）。

### 1. Tier 1 可控机制合成基准（`SYNTHETIC_BENCHMARK`）

在三套独立的 12 场景合成队列（每队列 `120` 事件，含 `40` 个预期弃权事件；基于萝卜真实洁净多外显子模板与完整 `27,307` 条洁净 `Col-0` 跨属蛋白库的真实 `miniprot` 隔离投影；rc1 的 `154` 项单元测试全部通过）上实测：

| 队列（跨属配对氨基酸一致性） | 总体正确率 | False-Purge (06+12) | False-Artifact (07+08) | Tandem False-Split (08) | 非预期弃权 (01–08) | 仅同源模式真实外显子化 (06) |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| **主组**（98.2%–99.4%） | **120/120** (100.0%) | **0/20** (0–16.1%) | **0/20** (0–16.1%) | **0/10** (0–27.8%) | **0/80** (0.0%) | **10/10** 安全弃权（0 误清除） |
| **首次分化组**（80.6%–89.7%） | **118/120** (98.3%) | **0/20** (0–16.1%) | **0/20** (0–16.1%) | **0/10** (0–27.8%) | **2/80** (2.5%) | **10/10** 安全弃权（0 误清除） |
| **独立留出组**（82.5%–89.3%） | **116/120** (96.7%) | **0/20** (0–16.1%) | **0/20** (0–16.1%) | **0/10** (0–27.8%) | **4/80** (5.0%) | **10/10** 安全弃权（0 误清除） |
| *朴素 ≥10% 坐标过滤（主组 / 留出）* | *仅二元清除* | *两组均为 18/20 (90%)* | *NA* | *NA* | *NA* | *NA* |
| *朴素规则基线（主组 / 留出）* | *50/120 (41.7%)* | *20/20 (100%)* | *10/20 (50%)* | *10/10 (100%)* | *0/80* | *NA* |

前三行的完整证据结果取自 rc1 回归，同源单模态与基线取自各组原归档。主组和独立留出组的场景 06 中，朴素坐标过滤均拟清除 8/10，朴素七分类规则均拟清除 10/10。

*95% 置信区间为事件级 Wilson 区间；合成 TE/转录/域构造与较小红线分母不代表真实基因组误杀风险为零。*

### 2. 双物种全基因组真实审计（跨属、跨 TE 注释器零调参迁移）

| 真实基因组审计 | 规模与输入资产 | 正式事件 / 基因唯一归属 | 对比朴素 ≥10% CDS-TE 过滤的关键实证发现 |
| :--- | :--- | :--- | :--- |
| **萝卜 *Raphanus sativus* `NAU-RG` T2T**（9 条染色体，469.97 Mb；a5 A/B、a6 B、rc1 复核 8 个裂分） | `LB_final.evm.gff3` + `RepeatMasker .out` + 27,307 条洁净 `Col-0` 蛋白 + REXdb HMM + **13 份全量 RNA-seq BAM**（2.97 亿对 reads，12 份 `fr-firststrand` + 1 份 `unstranded`） | **46,718** 个正式事件 / **54,221/54,221** 基因唯一归属；a5 抽检 32 个事件 × 13 份文库，**9,248/9,248** 项独立 BAM CIGAR 复算全一致 | • **220** 个独立 RNA 支持的 `GENUINE_TE_EXONIZATION` 候选（208 个链特异；含 7 个谱系特异、196 个保守/古老、17 个支持编码）：朴素 10% 规则拟误清除 **41/220（18.64%）**，含 3/7 谱系特异（`Chr1.g522`、`Chr2.g3278`、`Chr2.g2214`）。<br>• **39** 个 `RNA_SUPPORTED_RECOVERY` 恢复候选（35 截断、4 裂分；经原接头/竞争阻断后导出 27 份，如 `Chr5.g5481/g5482`、`Chr1.g3866`、`Chr1.g1037`、`Chr9.g4636` 均获 13/13 样本支持）：朴素过滤 **39/39 全部漏标**。<br>• **1** 个正式 `PURE_TE_MISANNOTATED_AS_GENE`（`Chr9.g1304`：81.45% LINE/L1 + 272 aa `LINE-RT`）+ **65** 个部分屏蔽非 GAG 核心催化域人工复核候选。 |
| **拟南芥 *Arabidopsis thaliana* `Col-0` TAIR10**（5 条核染色体，119.15 Mb；`v0.1.0-rc1` 无 RNA A 组） | Ensembl Plants 63 多异构体 GFF3（18,126 条正式转录本）+ 从头 **`EDTA 2.0.1` GFF3**（25,965/25,965 条全识别，含 956 条 `MITE/*`）+ 53,625 条洁净 `NAU-RG` 蛋白 + REXdb HMM | **10,205** 个正式事件 / **27,420/27,420** 核编码基因唯一归属；**480,640,875** 次查询×窗口核查（零缺失/零截流） | • 多异构体稳健性：3,868 个多异构体基因中 **74.28%**（2,873 个）主标签稳定，仅 **2.61%**（101 个）触发互斥 `isoform_conflict`。<br>• 朴素 10% EDTA 过滤标记 1,469 个事件（1,493 个越线基因），其中 **365 个高保守宿主基因（24.45%）**——含 `RPS18C`（98.68% 一致性）、`RPL12-A`（85.42%）、`UNE12`（80.86%）——获 `TEBoundAudit` 显式保护。<br>• `reference_chimera_or_split_conflict` 护栏凭萝卜独立同源蛋白 `Chr2.t4982` + `Chr2.t4983` 阻断了 `MOS1/NBR1`（`AT4G24680/AT4G24690`）合并草案。<br>• 22 个 `FRS`/`MUSTANG` 面板位点精确匹配 16 个。仅 `FHY3`、`FRS10`、`FRS11` 进入正式审计，三者均因证据不足弃权，无拟清除，未触发显式保护。 |

*口径边界说明：真实基因组审计尚无外部生物学真值集，且 `Col-0` 仅使用同源与域证据（无 `Col-0` RNA-seq）。上述统计代表证据支持下的候选发现与规则对照差异，不直接等同于已证实的生物学误杀率。*

---

## 详细文档与可复算证据

- [全项目总证据索引](docs/MASTER_EVIDENCE_INDEX.md) · [总归档 SHA-256 清单](docs/MASTER_SHA256SUMS.txt)
- [冻结运行参数](config/defaults.toml) · [82 列输出字段字典](docs/AUDIT_SCHEMA.tsv)
- [方法学架构与设计规格](docs/PHASE1_DESIGN.md)
- 里程碑实测报告：[Phase 0](docs/PHASE0.md) · [Phase 1](docs/PHASE1_RESULTS.md) · [Phase 1.5](docs/PHASE15_RESULTS.md) · [Phase 2C（NAU-RG 全 9 染色体）](docs/PHASE2C_RESULTS.md) · [v0.1.0a6（原接头保护）](docs/A6_RESULTS.md) · [Phase 3B（Col-0 全 5 染色体）](docs/PHASE3B_RESULTS.md)
- [集群历史复算记录](docs/CLUSTER_REPLAY.md) · [变更日志](CHANGELOG.md)

---

## 引用与开源协议

TEBoundAudit 采用 [MIT License](LICENSE) 开源发布。若本工具对您的研究有帮助，请按 [CITATION.cff](CITATION.cff) 引用本仓库。
