# Phase 2B 留出资产核对

本次只盘点已有文件。未下载、未补跑 TE 注释、未将转录证据加入 Phase 2A 预测。2026-12-12 两次检查分别由 LSF 作业 488288 和 488298 在 2 核单节点完成。运行目录为 `runs/p2.Xh5vAWXU`。下表区分能直接配对的文件和未证实的资产。

| 目标 | 核对结果 | 下一步依据 |
|---|---|---|
| Chiifu v3.1 | 有组装及 `Brara_Chiifu_V3.1.gff.gz`，46,878 个 gene，未确认同版 RepeatMasker 或 EDTA 轨道 | 需同组装 TE 坐标、类别、生成方法及版本 |
| Chiifu v4.1 | 有组装及 `Brapa_chiifu_v41_gene20230413.gff3.gz`，47,526 个 gene，83,470 条 mRNA，未确认同版 TE 轨道 | 单独获取 v4.1 轨道，禁止直接沿用 v3.1 坐标 |
| NAU-RG RNA-seq | 13 个样本各有可追到全量输入的 STAR SJ 及同读段带索引 BAM | 已有后续剪接复核候选。正式使用前核实链特异性、覆盖和独立留出关系，无需重复上传这 13 份 |
| NAU-RG Iso-Seq | 本轮未核实可用独立全长分子 | 仍需有样本、分子 ID 和来源的全长数据 |
| Col-0 TAIR10 | Ensembl Plants 62 与 63 的基因 GFF3 都存在，各有 69 条带转座相关属性提示的特征，未发现专用 TE 坐标轨道 | 需匹配 TAIR10 序列命名及版本的 TE GFF3，基因功能关键词不能替代 |
| SRR17023434、SRR17023435 | 各有一份 `_prefix.fastq.gz`，源清单和状态文件指向局部 subreads，未确认任一完整 FLNC | 需要可追溯的完整 FLNC，原始子读段及其截取片段都不可直接当作全长证据 |

## RG 样本核对

- 以 `$HOME/BrassiTrace/results/radish_transfer/rg_t2t_rg_rnaseq_full_v1/evaluation/samples.tsv` 为基准，逐样本对照 STAR 的 `Log.out`、`Log.final.out`、输入 R1/R2、比对使用的 FASTA 路径、染色体长度字典及所有 SJ 行的坐标。13 个样本合计 297,292,231 对输入读段。
- 对应 BAM 在 `$HOME/FrameTrace/runs/t1_rg_star.aYMfAD/star/<sample>/<sample>.bam`。检查了 BAM 头、排序、源读段、索引可用性及 Chr1 随机访问。未全量重验每个 BAM 的所有记录。每份 BAM 与 SJ 源读段相同，不能相加。前缀版、重复路径和历史复核件不可当独立重复。
- [原始字典匹配盘点](../runs/p2.Xh5vAWXU/assets/GAPS.tsv) 包含 217 条 BAM 路径和 44 条 SJ 候选路径。BAM 中 179 条来自 bwa，25 条来自 minimap2，只有 13 条符合本次 RG STAR 配对规则。按 [逐样本核验表](../runs/p2.Xh5vAWXU/qualification/RG_pairs.tsv) 取数。`SJ.out.tab` 无法单独证明同一外显子内部的末端零跨界。
- [已有基因 GFF 全表核对](../runs/p2.Xh5vAWXU/qualification/gene_gff_checks.tsv) 记录每个文件的特征类型、来源与关键词。两份 [PacBio 文件](../runs/p2.Xh5vAWXU/assets/PACBIO.tsv) 与 [来源元数据](../runs/p2.Xh5vAWXU/assets/SAMPLE_METADATA.tsv) 分开留存。

## 范围与限制

直接检查 `reference_genome/白菜`、`reference_genome/At`、BrassiTrace 下的物种目录、radish_transfer 及 transcript_validation 等线索目录，再分目标有界检索。每个根目录最多检查 40,000 个条目，每类目标独立计预算。部分大型工作目录触及上限，未追踪目录软链接。直接检查的已知物种目录均完成，错误日志无记录。未核实的项目仍可能存在于其他目录或本地盘。

[检索范围及上限](../runs/p2.Xh5vAWXU/assets/SEARCH_SCOPE.tsv) · [检索错误](../runs/p2.Xh5vAWXU/assets/SEARCH_ERRORS.tsv) · [候选路径及摘要状态](../runs/p2.Xh5vAWXU/assets/INPUT_MANIFEST.tsv) · [补核清单](../runs/p2.Xh5vAWXU/qualification/INPUT_MANIFEST.tsv)
