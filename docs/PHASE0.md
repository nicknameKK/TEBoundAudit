# Phase 0 核验记录

2026-12-12，项目根目录 `/gss1/home/radishlab6014/workstation/TEBoundAudit`。以下表格将 `/gss1/home/radishlab6014` 缩写为 `$HOME`。范围仅限文件检查和软件盘点。

## 作业与证据

| 项目 | 实测 |
|---|---|
| LSF | `488224`，`tebound_p0`，`normal`，`compute24`，单节点 1 核，DONE，退出码 0，stderr 为空 |
| 时间和资源 | 2026-12-12 18:00:57 至 18:01:54（UTC+8），运行 57 s，CPU 35.24 s，峰值内存 170 MB |
| GPFS 用户配额 | 3,287,655,936 / 5,368,709,120 KiB，约 3.062 / 5 TiB，名义余量 1.938 TiB。另有 in_doubt 1,981,952 KiB |
| 文件系统 | `gss1` 容量使用 95%，全局可用约 50.48 TiB。组配额未设上限，全局可用量不等于用户余额 |
| 作业原件 | [结果目录](../runs/p0.gMLtL1mx/) · [LSF 输出](../runs/p0.gMLtL1mx/488224.out) · [磁盘](../runs/p0.gMLtL1mx/DISK_QUOTA.txt) · [参数](../runs/p0.gMLtL1mx/PARAMETERS.json) · [18 项校验和](../runs/p0.gMLtL1mx/SHA256SUMS.txt) |
| 计算节点清单 | [22 条路径](../runs/p0.gMLtL1mx/INPUT_MANIFEST.tsv)，包括 16 条指定输入、5 条发现记录和 1 份来源表。8 项与已有哈希相符，其他 14 项建立本次哈希 |
| 定点补核 | [合并清单](../runs/review.Wb7hJeeE/INPUT_MANIFEST.tsv) · [输入校验和](../runs/review.Wb7hJeeE/INPUT_SHA256SUMS.txt) · [核验参数](../runs/review.Wb7hJeeE/PARAMETERS.json) · [14 项校验和](../runs/review.Wb7hJeeE/SHA256SUMS.txt)。37 条路径、33 个不同文件摘要，不代表 33 份独立生物学证据 |

**检索限制**　[范围表](../runs/p0.gMLtL1mx/SEARCH_SCOPE.tsv) 显示大目录 BrassiTrace 耗尽了额外发现的 30 万个文件名预算。预先指定的三套参考文件不受此限制。登录节点只对已知位置的 15 个小文件补做 stat 和 SHA-256，每项上限 5 MiB，标为 `HASHED_SMALL`。没有再次提交作业。未发现的材料只能记作“本次范围内未核实”。

作业原件按原样留存。`INPUT_SHA256SUMS.txt` 初版每行只有一个分隔空格，复核目录已规范为两个空格，可供 GNU sha256sum 使用。第一次补核因该分隔符中断，目录 `review.wVvsTE3V` 标记为 INCOMPLETE，不参与复核。请以 `review.Wb7hJeeE` 为准。复核目录还记录了调度器最终写出的 stdout/stderr 摘要。源代码中的后续盘点脚本已改为先查转录目录、按根目录分配预算并规范摘要格式，这些修改未重跑。作业内的 `defaults.toml` 为当时快照，仓库内的评审稿后续补入了重复类别和投影参数等条目。

## 工具

激活 `$HOME/anaconda3/envs/liftoff_lb`。Python 3.11.18、pysam 0.23.3、minimap2 2.31-r1302 在该环境中。另有两个依赖通过绝对路径验证。未来作业应在激活环境后按 [参数记录](../runs/p0.gMLtL1mx/PARAMETERS.json) 中的 `selected_tools` 和 `tool_sha256` 复核版本与文件摘要。

| 软件 | 探测结果 |
|---|---|
| miniprot | 0.18-r281，`$HOME/BrassiTrace/tools/miniprot-0.18/miniprot` |
| samtools | 1.9，`$HOME/anaconda3/envs/cutadapt/bin/samtools` |
| 其他版本探测通过 | hmmsearch / HMMER 3.4、bedtools 2.30.0、gffread 0.12.7、STAR 2.7.10b |
| 仅确认可执行文件 | EDTA、RepeatMasker、TEsorter。未执行注释、分类或依赖测试 |
| 指定 PATH、Conda 与独立安装目录未检出 | AGAT、ChimeraTE、TEProf3 |

[完整环境表](../runs/p0.gMLtL1mx/ENVIRONMENT.tsv) 中 `PRESENT` 只表示可执行路径存在。版本探测仅针对各工具首个返回成功的实现。

[miniprot 原始帮助](../runs/p0.gMLtL1mx/MINIPROT_HELP.txt) 和 [参数摘录](../runs/p0.gMLtL1mx/MINIPROT_DEFAULTS.tsv) 来自无位置参数的帮助输出。该模式退出 1，未加载任何序列。为保留默认显示值，只有这次帮助探测不覆写参数。版本探测使用配置显式传参。帮助显示 `-p 0.7`、`-G 200k`、`--outs=0.99`、`--outn=1000`、`--outc=0.1`、`-N 30`、`-t 4`，`--gff` 为显式开关。[上游 v0.18 参数处理](https://github.com/lh3/miniprot/blob/v0.18/main.c) 可供核对。以上是帮助文字，尚未通过比对估计有效桥接范围或召回率。

## 参考数据

[FASTA 记录](../runs/p0.gMLtL1mx/FASTA_CHECK.tsv) · [坐标快检](../runs/p0.gMLtL1mx/COORDINATE_CHECK.tsv) · [特征分类](../runs/p0.gMLtL1mx/FEATURE_TYPES.tsv)

9 组注释与相应 FASTA 的序列 ID 未知数、坐标越界数和基础格式异常数均为 0。该检查不能证明碱基序列版本、注释来源或独立性完全一致。未做全基因组比对、重注释、翻译验证或结构分诊。

| 材料 | 已核实位置和规模 | 使用边界 |
|---|---|---|
| NAU-RG T2T | `$HOME/workstation/changeT2Tgenome/RG_T2T_reference/{LB.fa,LB_final.evm.gff3}`，9 条序列、469,974,945 bp、54,221 个 gene、253,030 个 CDS | 两项与 FrameTrace 历史摘要相符 |
| NAU-RG 重复 | `$HOME/workstation/T2T/7_Annotation/1_Repeat/{LB.fa.out,LB.fa.out.gff}`，各 945,174 条命中 | `$HOME/workstation/T2T_based_pangenomes/LB.TE.out.gff` 与上述 GFF 同哈希。只用一份。未核实单独 EDTA 注释 |
| Chiifu v3.1 | `$HOME/BrassiTrace/data/brassica_rapa/Chiifu/Brara_Chiifu_V3.1.{fa,gff}.gz`，353,140,194 bp、46,878 个 gene | 只有 gene、mRNA 和 CDS。CDS 仅代理编码边界，不能补推 UTR |
| Chiifu v3.5 | `$HOME/BrassiTrace/data/validation/Chiifu/Brara_Chiifu_V3.5.gff.gz`，47,249 个 gene | 在 v3.1 FASTA 上通过范围检查。只作独立版本候选，禁止回填 v3.1 模型或充当独立原始分子证据 |
| Chiifu v4.1 | `$HOME/reference_genome/白菜/Brapa_chiifu_v41_*`，425,870,626 bp、47,526 个 gene | 不得直接复用 v3 STAR 坐标。两套白菜参考均未核实匹配的 TE 注释 |
| Col-0 | `$HOME/BrassiTrace/data/arabidopsis/TAIR10_EnsemblPlants63/` 和 `$HOME/reference_genome/At/`（release 62）各有 FASTA、GFF3、pep.all。119,667,750 bp、27,655 个 gene、48,321 条蛋白 | 两份 FASTA 同 SHA-256。两套全蛋白均未证明去除 TE，不允许直接作宿主库。未核实配套独立 TE 注释 |

萝卜的两份 GFF 只有 `dispersed_repeat` 类型。对应 `.out` 有 543,739 条 Satellite、205,597 条 Unknown、1,417 条 Simple_repeat、2 条 ARTEFACT，另有 330 条类名带问号。按草案家族白名单汇总，剩 194,089 条可进入明确 TE 候选池。这是按原表汇总的命中条数，未做区间合并或基因扫描。

## Chiifu 转录材料与隔离

- [STAR 索引记录](../runs/review.Wb7hJeeE/STAR_INDEX.txt) 指向 `chiifu_v3_star_2_7_10b/index`。四个不同哈希的 `SJ.out.tab` 位于 `$HOME/BrassiTrace/results/transcript_validation/` 下的 `chiifu_cra008542_prefix750000/CRR5891{20,26}/` 和 `chiifu_cra008542_rep2_round4/CRR5891{21,27}/`。另两份 5prime 复核表与第一组同哈希，不得叠加深度。
- [第一组](../runs/review.Wb7hJeeE/RNA_REP1.json) 与 [第二组](../runs/review.Wb7hJeeE/RNA_REP2.json) 为根和地上部各两组对照样本，每个样本均仅前 750,000 对 reads。第一组 4 个 FASTQ 已由作业重算摘要。第二组 FASTQ 只记录来源清单中的历史摘要，未在本次重算。必须保留可测性与子集标志。
- [原始 subread 记录](../runs/review.Wb7hJeeE/SUBREAD_SOURCE.json) 中 SRR17023434 和 SRR17023435 分别为 3,443 和 669 条前缀 subreads。两个实际前缀文件已核验，原有 [归档状态](../runs/review.Wb7hJeeE/PACBIO_STATUS.json) 为 `flnc_status=not_retrieved`。尚未确认全长独立留出真值，不能把前缀、派生 GFF 或其复核表当作 FLNC。
- Tier 2 需先核实完整分子及独立性。优先用正交短读输入、Iso-Seq 完全留出。若分两组 Iso-Seq，按样本与分子冻结清单，检查来源交集。独立的同源单模态对照不能读取任何转录衍生信息。

## 复核方法

在项目根目录可检查轻量记录。以下命令不会读取原始基因组。重算大输入摘要时应另在获准的 LSF 计算作业内对复核目录中的 `INPUT_SHA256SUMS.txt` 使用 `sha256sum -c`。

```bash
(cd runs/p0.gMLtL1mx && sha256sum -c SHA256SUMS.txt)
(cd runs/review.Wb7hJeeE && sha256sum -c SHA256SUMS.txt && sha256sum -c JOB_LOG_SHA256SUMS.txt)
```
