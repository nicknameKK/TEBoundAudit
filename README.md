# TEBoundAudit

**0.1.0a1 · Phase 1**　植物高重复基因组已有 GFF3 编码边界的只读审计 CLI。输入为未屏蔽 DNA、基因模型、TE 注释、跨物种非 TE 宿主蛋白，以及可选的独立转录和结构域证据。所有结构建议均需人工复核。当前验证范围为 Tier 1 合成基准，尚未进行 Tier 2 真实位点独立留出验证。仓库尚未公开发布。

- [Phase 0 数据和环境](docs/PHASE0.md)
- [冻结设计](docs/PHASE1_DESIGN.md) · [运行参数](config/defaults.toml) · [65 列字典](docs/AUDIT_SCHEMA.tsv)
- [Phase 1 实测与复核](docs/PHASE1_RESULTS.md)

## 在集群上复算

登录节点仅负责提交。已有运行目录不覆盖。以下入口创建新的 Git 快照，先核验配置摘要，在 `normal` 单节点 12 核作业内激活 `liftoff_lb`，单测通过才运行清洗、合成、独立窗口投影、证据整合、分诊、基线、评分和交叉核验。作业还需要已记录的外部 miniprot、hmmsearch、两个 REXdb HMM 库和只读参考文件。参数见 [作业](cluster/phase1.lsf) 和 [输入定义](benchmarks/tier1/prepare.py)。

```bash
cd /gss1/home/radishlab6014/workstation/TEBoundAudit
bash cluster/submit_phase1.sh
```

附加分化组使用 `bash cluster/submit_phase1.sh --divergence`，80% 至不足 85% 和 85% 至不足 90% 的模板各 5 对。保持相同的全查询库和分诊配置。

首次没有比较对象。若需要比较指定成功作业，可在提交脚本后附同仓库下的 `p1.XXXXXXXX` 运行目录名。两次投影的时间戳、工作目录、运行用时和压缩头会不同。比较的是冻结输入、真实命中原表、分诊与评分文件的内容摘要。

## CLI

以下为独立新运行目录内的计算节点示例，假设已有项目快照、模拟输入和已清洗的参考库。每一级必须使用相同配置，指定不存在的输出目录。源码方式使用 Python 3.11 和 `PYTHONPATH`，安装后可用 `teboundaudit` 替代 `python -m teboundaudit`。BAM 输入还需 pysam 及来源匹配的只读索引。

```bash
export PYTHONPATH="$PWD/src:$PWD"
python -m teboundaudit scan-loci --fasta sim/events.fa --genes sim/genes.gff3 \
  --te sim/repeats.gff3 --species 'Raphanus sativus' --assembly SYNTHETIC_BENCHMARK \
  --sample tier1 --out scan
python -m teboundaudit project --scan scan --proteins prep/clean_host.faa \
  --provenance prep/provenance.json --miniprot "$HOME/BrassiTrace/tools/miniprot-0.18/miniprot" \
  --out project
python -m teboundaudit audit-evidence --scan scan --project project \
  --sj sim/sj.tab --full sim/full.bed12 --domains sim/domains.tsv --out evidence
python -m teboundaudit triage --evidence evidence --out result
python -m teboundaudit score --truth sim/truth.tsv --predictions result/audit.tsv --out score
```

### 输入约定

- `scan-loci` 解析 GFF3 的 gene → mRNA/transcript → CDS、exon、stop_codon 层级。外显子缺失时以 CDS 作为编码边界代理。无法可靠解析的 CDS 层级或坐标会使作业失败。非编码与窗外基因见 `excluded.tsv`。RepeatMasker 建议用带 class/family 的 .out。仅标 dispersed_repeat 且没有分类信息的 GFF 不提供肯定 TE 证据。
- `project` 只接收独立物种、通过筛查的库。参见 `prep/provenance.json` 及其同目录下的 `kept_proteins.tsv`、`excluded_proteins.tsv`。加载时校验来源声明、清单和蛋白序列摘要。人仍须核实物种与原始来源。审计目标自己的蛋白不得作为查询。每个事件分别对全库做一次 miniprot 投影，保留 `project/raw/*.gff3.gz` 的 ##PAF、GFF3 和未命中 ID。
- `audit-evidence` 的 `--sj`、`--full`、`--bam`、`--domains` 可以省略或重复。转录资料可指定 `sample=path`，例如 `--sj root=root.SJ.out.tab --full root=root.bed12`。默认均归入同一样本，不能把不同组织的证据混算。BED12 或 GFF3 的分子 ID 必须独立，不可用预测模型代替。BAM 使用同链唯一比对。读段方向与覆盖可测性须事先核验。该版本接收已比对证据，未在 CLI 内处理原始转录本 FASTQ。
- 标准化 TE 域表为制表符分隔，表头依次为 `transcript_id domain start_aa end_aa i_evalue`，氨基酸坐标 1 基闭区间。也可用 hmmsearch domtblout 和有坐标的 TEsorter 蛋白域 GFF3。无坐标的分类或属性只作线索。
- 仅同源模式不传上述证据。全模型高 TE 重叠和强宿主保守共存优先保护。域缺失时不得报纯 TE。单个全长分子缺少独立接头支持时保留 weak_positive，禁止清除。
- `triage` 的 `audit.tsv` 使用标准 TSV 引号转义，复杂字段为 JSON。建议用 `csv.DictReader(..., delimiter="\t")` 解析后再解码数组。`.` 表示缺失。独立 `proposed_fixes.gff3` 权限为 0444，绝不原位替换或删除输入。
- `score` 的真值表只用于 Tier 1 评估，包含 `event_id scenario template_id expected_label expected_reason_code gene_ids seqid`。额外、重复、缺失或分簇不符都会记录为完整性错误。没有外部真值的真实位点不运行此评分器。

## 可复算性和适用范围

各阶段的 `PARAMETERS.json`、`INPUT_MANIFEST.tsv` 和 `SHA256SUMS.txt` 独立保存。归档内保留了运行当时的源码与配置。评分器可不依赖软件包单独执行。证据包含完整的去留清单和查询序列，应按原数据来源的许可条件使用。该软件为研究原型，尚未针对全基因组规模优化内存和批处理吞吐量。
