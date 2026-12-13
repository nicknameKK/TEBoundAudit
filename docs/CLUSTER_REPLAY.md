# TEBoundAudit

**v0.1.0-rc1 · NAU-RG 全基因组与 Col-0 五条核染色体跨属只读审计**　植物高重复基因组已有 GFF3 编码边界的只读审计 CLI。输入为未屏蔽 DNA、基因模型、TE 注释、跨物种非 TE 宿主蛋白，以及可选的独立转录和结构域证据。所有结构建议均需人工复核。Phase 2C 对照覆盖 NAU-RG 全部九条染色体和 13 份 RNA-seq BAM。Tier 2 真实位点独立真值验证仍待开展。仓库尚未公开发布。

- [Phase 0 数据和环境](../docs/PHASE0.md)
- [冻结设计](../docs/PHASE1_DESIGN.md) · [运行参数](../config/defaults.toml) · [82 列字典](../docs/AUDIT_SCHEMA.tsv)
- [Phase 1 实测与复核](../docs/PHASE1_RESULTS.md) · [Phase 1.5 变更及独立留出](../docs/PHASE15_RESULTS.md)
- [Chr1 单染色体试点](../docs/PHASE2A_RESULTS.md) · [Phase 2B 资产和缺口](../docs/PHASE2B_ASSETS.md)
- [v0.1.0a3 的 A/B 实测报告和证据索引](../docs/A3_RESULTS.md)
- [v0.1.0a4 的 Chr1 配对复测与逐样本核验](../docs/A4_RESULTS.md)

- [v0.1.0a5 全基因组报告与证据索引](../docs/PHASE2C_RESULTS.md)

- [v0.1.0a6 原接头安全复测](../docs/A6_RESULTS.md) · [Phase 3 工具快检与备选方案](../docs/PHASE3_PLAN.md)
- [Phase 3A 冻结版跨属审计、EDTA 分类与风险位点](../docs/PHASE3A_RESULTS.md)

- [Phase 3B 五条核染色体审计、回归与复算](../docs/PHASE3B_RESULTS.md)

## v0.1.0-rc1 独立参考冲突保护

本版将明确 MITE 纳入 TE 类别。请从 scan-loci 开始重跑旧版轨道。使用旧版配置、分母或缺少独立参考信息的证据无法复现 rc1 结果。

当单个蛋白桥接的裂分候选同时可被不同的非桥接蛋白独立解释，且缺少合格转录桥接支持时，输出 `reference_chimera_or_split_conflict` 保护性弃权。每个独立参考只锚定一个成员，在该成员上的查询和模型 CDS 覆盖均至少 80%，一致性至少 60%，无移码和提前终止，无需投影两端完整。详见 triage 的 `independent_split_refs.tsv`，实际输出以 fix_id 和只读 GFF3 为准。该标志表示证据冲突，不能单独证明参考蛋白为嵌合体。

## v0.1.0a6 原接头保护

只要一个样本中被替换的任一原接头有至少 3 个合格片段，且该接头读数占它与同一样本最弱必需新接头读数之和的至少 10%，截断或裂分恢复候选即以 `homology_transcript_conflict` 保护性弃权。没有必需新接头时按新接头支持为零处理。只统计真实基因内接头。分样本使用 BAM 或独立的规范 STAR SJ，BAM 优先，同一文库不叠加。单靠 SJ 无法确认同外显子跨界或整段覆盖。

`original_splice_conflicts.tsv` 逐条列出达到绝对读数门槛的原接头，坐标为 0 起点半开区间。低于相对门槛时保留 `competing_original_splice`，不因本规则阻断。达到门槛时另记 `original_splice_veto`，并清空 `fix_id`。草案支持状态保留作审计证据，只有实际写入只读 GFF3 的记录才属于导出集合。冻结配置见 `config/A6_FREEZE.sha256`。

## v0.1.0a5 全基因组审计（历史版本）

以下 a5 命令仅适用于 Phase 2C 封存快照。

沿用 a4 冻结的七类标签、全部配置和字段顺序。`mechanism_tag` 仅细分受保护的 `GENUINE_TE_EXONIZATION`。只用同链且通过宿主身份、查询覆盖及 CDS 锚定过滤的命中。代表转录本的 `suspect_host_coverage` ≤0.10 为 `lineage_specific_te_exonization`，≥0.50 为 `conserved_host_or_ancient_te_exon`。覆盖缺失或位于中间区间时为 `supported_coding_exon`。没有可信宿主命中时主表覆盖为 `.`，与可信投影下的零覆盖分开。多异构体的逐条标签见 `transcript_decisions.tsv`。

冻结字典的 `draft_review` 说明沿用了早期的 `RNA_SUPPORTED_REVIEW` 拼写。自 a4 起实际输出为 `RNA_SUPPORTED_RECOVERY`。它表示有独立文库支持新增的重叠 TE 的编码序列，存在其他样本竞争时仍可因保护而不导出。`REVIEW_ONLY` 和 `HOLD_TE_OVERLAP` 均未获得该升级。原 GFF3 不作修改。

### 集群复算

这些脚本针对具有原输入目录、三组合成基准和历史 Chr1 快照的 LSF 环境。仅在登录节点提交，所有数据处理均由计算作业执行。首条命令打印全新的运行目录。回归门控成功后将示例目录名替换为实际名称，按可用配额分批提交。

```bash
cd /gss1/home/radishlab6014/workstation/TEBoundAudit
bash cluster/submit_a5_gate.sh
# GATE_PASS 产生后
run=a5.XXXXXXXX
bash cluster/submit_a5_chr.sh "$run" Chr1 Chr2 Chr3 Chr4 Chr5
bash cluster/submit_a5_chr.sh "$run" Chr6 Chr7 Chr8 Chr9
# Chr1 成功后可独立检查汇总与计数脚本
bash cluster/submit_a5_post.sh "$run" smoke
# 九条染色体和 smoke 均成功后，后续三步依次在上一作业成功后提交
bash cluster/submit_a5_post.sh "$run" report
bash cluster/submit_a5_post.sh "$run" recount
bash cluster/submit_a5_post.sh "$run" seal
```

`submit_a5_post.sh` 还接受前置作业编号列表，要求全部 `done` 后再执行。单条染色体使用 12 个槽位，一次在同一节点执行 3 个分片，每片 miniprot 3 线程。分片仅改变任务调度，每个窗口均独立搜索全部 27,307 条蛋白。Chr1 重算扫描和域检索，核对扫描、配置、源文件和清单后复用已封存的独立投影。全染色体的 A 与 B 证据和决策都重新生成。

### 精简包复核

在解包目录按 `SHA256SUMS.txt` 逐文件核验。`python cluster/a5_replay.py .` 使用 Python 3.11+ 标准库检查分母并从 CDS、重复区间、域、转录与决策明细重建朴素坐标基线、三份专题表及分层计数，逐字节比对。集群上请通过计算作业执行。重读完整 BAM 需原始输入及 `pysam`。`RAW_PROJECTIONS.tsv` 提供集群原始 gzip 投影路径、字节数及 SHA-256。

## 在集群上复算 v0.1.0a4

历史版本使用 `55ada18`。

只在登录节点提交作业。下列脚本都使用全新的运行目录和当前 Git 快照。第一次执行 `submit_a4.sh` 运行单测和三组合成基准，独立评分后与 a3 同一事件逐项比较。通过后将后续命令中的 `a4.XXXXXXXX` 替换为首次返回的运行目录名。第二次执行提交 Chr1 和 A/B 两组，最后两条可在 A、B 排队时提交。

```bash
cd /gss1/home/radishlab6014/workstation/TEBoundAudit
bash cluster/submit_a4.sh
bash cluster/submit_a4.sh a4.XXXXXXXX
bash cluster/submit_a4_report.sh a4.XXXXXXXX
bash cluster/submit_a4_recount.sh a4.XXXXXXXX
```

- 复用 a2 已封存的原始投影与 REXdb 两份域表，保留 a3 的建库标定及 13 个 BAM。输入摘要、原始真值、对比结果、LSF 资源和脚本分阶段保留。复测需要可读的原集群资产。普通新数据请按下文 CLI 示例独立扫描和投影。
- `refine --reproject --proteins ... --provenance ... --miniprot ... --threads 12` 自动选择拆簇后仍有明确 TE 且父窗口搜索完整、无局部同链命中、有竞争信号的事件。对每个子窗重搜全宿主库。如单基因子窗仅见邻居，再做一次核心区检索，核心命中只用于否决无同源断言。其余事件复用原命中。重搜选择、每次命令及结果分别为 `reprojection_selection.tsv`、`reprojection_commands.jsonl` 和 `reprojection.tsv`。省略 `--reproject` 时保留竞争状态，便于复核历史合成基准。
- 拆簇后局部 ±2 kb 内没有任何明确 TE 或不确定重复的单基因记入 `excluded.tsv`，原窗外基因仍独立标识。全体基因可在 `gene_ownership.tsv` 追踪。仅不确定重复的事件仍在分母中。
- 草案接头归属由无转录的结构证据先确定。每样本单独计数，达到 ≥3 且竞争占比 ≥10% 的局部替代接头才触发冲突。多个共享端点分别计算，任一达到门槛即保留警示。没有共享端点且跨越疑段的接头按无规范端点支持处理。远端宿主可变剪接单列。若剪接跳过整个模型与草案的编码范围，两端均在范围外，则记录 `bypasses_locus`，不将其归于该基因的局部竞争。`unstranded_only_support` 指仅非链特异样本达到相应支持要求。
- 第二次提交可指定已封存的同源阶段，例如 `bash cluster/submit_a4.sh a4.XXXXXXXX a4.9s8aZ5qx`。脚本逐文件检查源清单、投影相关代码、配置与输入锁，再完整复制已核验的 `refined/`。A、B 的证据与决策均重新计算。省略第二个目录参数时从原始父窗投影独立重跑子窗筛选与比对。
- `report/` 保存同分母的版本对照与逐事件去向。`validation/` 复核竞争比例、支持来源、BAM 和 BAI 及两库原表摘要。单独的 `recount.XXXXXXXX` 重新从 BAM 读取四个历史草案区域，按片段名独立复算。

## v0.1.0a3 历史复算

使用 v0.1.0a3 的仓库版本 `a7f9a05`。

使用冻结的三组合成投影和 Chr1 试点原始投影、两份 domtblout，不会扩至全基因组。需要相同历史输入及原始 BAM 和索引。登录节点仅提交。用首次命令返回的实际运行目录名替换下文的占位符。第二条在回归成功后运行，第三条可在 A/B 排队时提交，最后一条在主包封存后运行。

```bash
cd /gss1/home/radishlab6014/workstation/TEBoundAudit
bash cluster/submit_a3.sh
bash cluster/submit_a3.sh a3.XXXXXXXX
bash cluster/submit_a3_report.sh a3.XXXXXXXX
bash cluster/submit_a3_cases.sh a3.XXXXXXXX
```

每次运行使用独立目录。主包以 `SHA256SUMS.txt` 封存，基因归属和统计表见 `report/`，原 33 模型见 `domains33/`，逐位点示例另存于 `cases.XXXXXXXX`。报告的运行目录和摘要见上方链接。

## 历史阶段的复算入口

以下旧阶段脚本保留原分组流程。复现已验收的历史结果请使用对应证据包的代码快照。新版同源拆簇与链向标定请使用上面的 a3 入口。

登录节点仅负责提交。已有运行目录不覆盖。以下入口创建新的 Git 快照，先核验配置摘要，在 `normal` 单节点 12 核作业内激活 `liftoff_lb`，单测通过才运行清洗、合成、独立窗口投影、证据整合、分诊、基线、评分和交叉核验。作业还需要已记录的外部 miniprot、hmmsearch、两个 REXdb HMM 库和只读参考文件。参数见 [作业](../cluster/phase1.lsf) 和 [输入定义](../benchmarks/tier1/prepare.py)。

```bash
cd /gss1/home/radishlab6014/workstation/TEBoundAudit
bash cluster/submit_phase1.sh
```

附加分化组使用 `bash cluster/submit_phase1.sh --divergence`，80% 至不足 85% 和 85% 至不足 90% 的模板各 5 对。保持相同的全查询库和分诊配置。

首次没有比较对象。若需要比较指定成功作业，可在提交脚本后附同仓库下的 `p1.XXXXXXXX` 运行目录名。两次投影的时间戳、工作目录、运行用时和压缩头会不同。比较的是冻结输入、真实命中原表、分诊与评分文件的内容摘要。

### v0.1.0a2 的跨属留出与染色体试点

`bash cluster/submit_phase1.sh --holdout` 基于两个已锁定的历史模板清单，排除既有模板与配对参考，保持之前的查询库和阈值。新组重新做 miniprot，旧两组从已验证的投影重新计算特征、分诊和独立评分。

在项目根目录以一个精确的组装序列名和分片数提交。每次在不同运行目录创建独立快照。投影使用单节点 12 个槽位，资产盘点及归档作业各 2 个。队列决定实际并发。资产盘点通过可选的 `--with-assets` 启用。第二条命令的参数用第一条返回的运行目录名替换，可直接依赖该批作业完成。

```bash
bash cluster/submit_phase2.sh Chr1 8 --with-assets
bash cluster/submit_postflight.sh p2.XXXXXXXX
```

- 归档时以原始 CDS 和 RepeatMasker 的逐碱基交集独立检查建议。若 `direct/draft_review.tsv` 标记 `HOLD_TE_OVERLAP`，先搁置，核实新增重复序列的编码和剪接证据。已封存的旧试点可用 `bash cluster/submit_direct_check.sh p2.XXXXXXXX` 另起只读核对。
- `scan-loci --seqid Chr1` 在保留全参考文件摘要的前提下限制扫描序列。每个分片在相同扫描上执行 `project --shard-index i --shard-count n`，零基轮转分配，独立目录内保留全部原生命中和 `project_commands.jsonl`。
- `--recheck-empty` 对完整检索且只见邻居强命中的单基因事件补做一次核心区域全库检索，单独保留窗口与 PAF。核心区只作缺失复核，不能作为边界修复投影。主窗口截流、核心区未完整检索、仍有竞争或出现目标命中均不能判无同源。
- `audit-evidence --project project` 支持单一目录或 `project/shards.json` 中的同级分片目录。索引示例为 `{"shards":["part000","part001"]}`。合并前检查扫描摘要、查询库、分片文件、事件集合和顺序。
- 真实模式只用 Col-0 清洗库进行 miniprot 投影。目标物种候选 CDS 翻译只供 REXdb v4.0 和 TIR v3 的 hmmsearch 使用。单独列出异常翻译、未识别域和辅助域。该试点不自动使用资产检索发现的转录组。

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
python -m teboundaudit refine --scan scan --project project --out refined
python -m teboundaudit audit-evidence --scan refined --project refined \
  --sj sim/sj.tab --full sim/full.bed12 --domains sim/domains.tsv --out evidence
python -m teboundaudit triage --evidence evidence --out result
python -m teboundaudit score --truth sim/truth.tsv --predictions result/audit.tsv --out score
```

### 输入约定

- `scan-loci` 解析 GFF3 的 gene → mRNA/transcript → CDS、exon、stop_codon 层级。外显子缺失时以 CDS 作为编码边界代理。异常子特征或层级问题按模型记录在 `rejected_models.tsv`，保留同一基因的其他合法转录本。非编码与窗外基因见 `excluded.tsv`。RepeatMasker 建议用带 class/family 的 .out。仅标 dispersed_repeat 且没有分类信息的 GFF 不提供肯定 TE 证据。
- `project` 只接收独立物种、通过筛查的库。参见 `prep/provenance.json` 及其同目录下的 `kept_proteins.tsv`、`excluded_proteins.tsv`。加载时校验来源声明、清单和蛋白序列摘要。人仍须核实物种与原始来源。审计目标自己的蛋白不得作为查询。每个事件分别对全库进行隔离窗口 miniprot 投影，保留 `project/raw/*.gff3.gz` 的 ##PAF、GFF3 和未命中 ID。
- `refine` 在投影后逐边审核相邻基因，输出 `edges.tsv`、`lineage.tsv`、`hit_lineage.tsv` 和子窗口。将 `--scan` 与 `--project` 一起指向 `refined`，下游即按子事件分诊。原始投影及父窗口仍可追溯。
- 对多份 BAM，推荐 `audit-evidence --libraries strand/libraries.tsv --workers 10`，表头依次为 `sample`、`bam`、`library_strand`，分隔符为制表符。该模式排斥同时输入 `--bam` 与 `--sj`。在 `triage` 再传同一份 `--libraries` 可显式校验文库表与证据阶段一致。未传表时按证据阶段记录的 BAM 和链向复核。单一建库方案可用 `--bam sample=path --library-strand fr-firststrand`。支持 `unstranded`、`fr-firststrand`、`fr-secondstrand`。未给定模式时读配置，默认无链特异性。样本统计见 `sample_support.tsv` 和 `junctions.tsv`。
- `audit-evidence` 的 `--sj`、`--full`、`--bam`、`--domains` 可以省略或重复。转录资料可指定 `sample=path`，例如 `--sj root=root.SJ.out.tab --full root=root.bed12`。默认均归入同一样本，不能把不同组织的证据混算。BED12 或 GFF3 的分子 ID 必须独立，不可用预测模型代替。BAM 按建库方向、XS、比对质量和多重比对标签筛选，同一读名在同一接头或边界只计一次。读段方向与覆盖可测性须事先核验。该版本接收已比对证据，未在 CLI 内处理原始转录本 FASTQ。
- 标准化 TE 域表为制表符分隔，表头依次为 `transcript_id domain start_aa end_aa i_evalue`，氨基酸坐标 1 基闭区间。也可用 hmmsearch domtblout 和有坐标的 TEsorter 蛋白域 GFF3。无坐标的分类或属性只作线索。
- 仅同源模式不传上述证据。全模型高 TE 重叠和强宿主保守共存优先保护。域缺失时不得报纯 TE。单个全长分子缺少独立接头支持时保留 weak_positive，禁止清除。
- `triage` 的 `audit.tsv` 使用标准 TSV 引号转义，复杂字段为 JSON。建议用 `csv.DictReader(..., delimiter="\t")` 解析后再解码数组。`.` 表示缺失。逐转录本和跨基因组合的结论见 `transcript_decisions.tsv`。互斥的明确标签触发 `isoform_conflict`，证据不足保留具体弃权原因，保护和弱阳性否决所有清除。独立 `proposed_fixes.gff3` 权限为 0444，绝不原位替换或删除输入。
- 在 `draft_review.tsv`、`audit.tsv` 和只读草案检查 `draft_review`。新加 CDS 与明确 TE 相交时默认 `HOLD_TE_OVERLAP`。符合条件的恢复或裂分草案标记 `RNA_SUPPORTED_RECOVERY`，仍需人工审阅。有第三种竞争接头的样本不能为该方案提供升级依据。若其他样本达标但存在真冲突，表中独立记录审查状态，保护弃权且不写出 GFF3。仅移除共享辅助域对分诊的影响，原始辅助命中可查 `review_auxiliary.tsv`。
- `score` 的真值表只用于 Tier 1 评估，包含 `event_id scenario template_id expected_label expected_reason_code gene_ids seqid`。额外、重复、缺失或分簇不符都会记录为完整性错误。没有外部真值的真实位点不运行此评分器。

## 可复算性和适用范围

各阶段的 `PARAMETERS.json`、`INPUT_MANIFEST.tsv` 和 `SHA256SUMS.txt` 独立保存。归档内保留了运行当时的源码与配置。评分器可不依赖软件包单独执行。证据包含完整的去留清单和查询序列，应按原数据来源的许可条件使用。已验证按染色体扫描和分片投影。超多转录本组合、超大染色体以及其他组装的内存和运行时间仍需分别评估。
