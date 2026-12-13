# v0.1.0a6 · NAU-RG 原接头保护复测

2026-12-13，LSF normal 队列，单节点。a6 在 B 组原有 110 份草案中阻断 9 份。保留的 101 份逐条核对了 GFF3 内容摘要，含原先全部 27 份有 RNA 支持的恢复草案。原始注释与 a5 证据没有改写。这里的保护判断反映证据冲突，无法单凭这些数据认定某一异构体为唯一真值。

## 方法与盲核

对经过结构检查的截断和裂分恢复候选，分别构建每个原基因的内含子再取并集，不在相邻基因之间虚构原接头。在同一个样本内，逐条比较原模型独有接头与草案全部必需新接头中的最小支持数。原接头至少 3 个合格片段且占两者之和至少 10% 即阻断。任一必需新接头为 0 时占比为 1。没有必需新接头的删除型草案也按新支持 0 处理。各样本独立，强阳性样本不能抵消另一份样本中的冲突。

沿用原 BAM 片段去重和链向过滤，12 份 fr-firststrand 与 RG_Leaf 非链特异，不叠加 STAR SJ。另支持独立 SJ 样本参与原接头竞争检查，不能凭 SJ 证明同外显子跨界或完整覆盖。只增加配置开关 `original_splice_veto = true`，七类标签、82 列、全部数值阈值均不变，含纯 TE 的 80%。通过门槛时保留 `competing_original_splice`，新增 `original_splice_veto`，置 `protected=true`，原因 `homology_transcript_conflict`，清空机制和修复编号，禁止 GFF 导出。只过 3 片段而低于 10% 时保留原标记，不触发此项阻断。

独立脚本只读 a5 的候选类型与逐样本证据来预测阻断，再对照 a6。新旧草案证据逐行一致。46,718 个正式事件的身份、顺序和基因归属一致，覆盖 47,657 个正式事件内的基因。全注释 54,221 基因的范围归属沿用已封存的 Phase 2C 结果，本次没有重扫范围外基因或重跑 A 组。

| a5 导出审查状态 | a5 | 新增阻断 | a6 导出 |
|---|---:|---:|---:|
| REVIEW_ONLY | 35 | 5 | 30 |
| HOLD_TE_OVERLAP | 48 | 4 | 44 |
| RNA_SUPPORTED_RECOVERY | 27 | 0 | 27 |
| 合计 | 110 | 9 | 101 |

148 个结构候选中 101 个替换了原接头。独立检查 1,924 份候选与样本组合，其中 112 份触发保护，涉及 142 条原接头观察、14 个事件。5 个原本已弃权，仅增加证据标记。另 9 个首次弃权，涉及 3 个裂分和 6 个截断。27 份导出恢复草案的 351 份样本记录全部复核，通过 25 份截断、2 份裂分。39 个至少在一份样本满足 RNA 支持条件的候选中，12 个继续不导出。例如 Chr1.g479/g478 有 5 份支持样本，同时有 3 份触发原接头竞争，原先已受保护。

## 九份被撤出导出集的草案

下表原接头峰值是单接头在任一样本中的最高片段数，新增接头列为各新接头独立峰值。各列峰值可能来自不同样本，不能跨列计算比例。删除 bp 是草案相对原 CDS 将丢失的编码碱基数。

| 位点 | 原审查状态 | 删除 bp | 原接头峰值 | 各新增接头峰值 |
|---|---|---:|---:|---|
| Chr7.g3211/g3212 | REVIEW_ONLY | 1,884 | 19 | 0 |
| Chr9.g4466/g4467 | REVIEW_ONLY | 1,527 | 13 | 0 |
| Chr4.g4644/g4643 | REVIEW_ONLY | 726 | 23 | 0 |
| Chr2.g4088 | REVIEW_ONLY | 43 | 409 | 2, 208 |
| Chr6.g7047 | REVIEW_ONLY | 0 | 20 | 无新增接头 |
| Chr9.g6582 | HOLD_TE_OVERLAP | 24 | 11 | 54, 56, 0 |
| Chr3.g439 | HOLD_TE_OVERLAP | 0 | 75 | 75, 48 |
| Chr6.g1599 | HOLD_TE_OVERLAP | 0 | 69 | 166, 134, 95, 0 |
| Chr2.g5583 | HOLD_TE_OVERLAP | 0 | 157 | 183, 0 |

前三个裂分草案在 13、7、11 份样本中存在有力原接头证据，均没有新接头支持。Chr2.g4088 在 RG_Leaf 的原接头为 409，两个新接头为 1 和 186，故比较比例为 409/410。Chr3.g439 在 RG-P2-Ph-1 的原接头为 9，新接头为 19 和 8，比例为 9/17。Chr6.g7047 虽未删除 CDS 碱基，但失去受支持的旧剪接接头且没有新接头，按上文保守约定阻断。

## 同一分母的 B 组变化

| 顶层标签 | a5 | a6 | 变化 |
|---|---:|---:|---:|
| TE_SWALLOWED_EXON | 0 | 0 | 0 |
| TE_SPLIT_GENE | 11 | 8 | −3 |
| MASKING_TRUNCATED_GENE | 99 | 93 | −6 |
| PURE_TE_MISANNOTATED_AS_GENE | 1 | 1 | 0 |
| GENUINE_TE_EXONIZATION | 220 | 220 | 0 |
| CLEAN_INTACT_BOUNDARY | 8,792 | 8,792 | 0 |
| AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE | 37,595 | 37,604 | +9 |

弃权率从 80.4722% 升至 80.4915%，增加 0.0193 个百分点。唯一变化的弃权原因是同源与转录冲突，从 171 增至 180。受保护事件从 607 增至 616。独立对照确认 46,718/46,718 事件符合预期，差异异常为 0。

## 可复算证据

[最终精简证据包](../runs/a6.fLMXGIzD/a6.fLMXGIzD.review.tar.gz) 的 SHA-256 为 `2cb2776d59cb1c2a8ca6473c841c6ffb86b0cc5344b3c4945bb3a8069bd7865d`。封装快照 `cb1ad68`，作业 [488815](../runs/a6.fLMXGIzD/488815.out)，核对 [522 个文件](../runs/a6.fLMXGIzD/review/SHA256SUMS.txt)并独立重建 11 张表，逐字节一致。另附[包外摘要](../runs/a6.fLMXGIzD/ARCHIVE.sha256)、[旧草案去向](../runs/a6.fLMXGIzD/review/comparison/prior_proposals.tsv)、[新草案审查表](../runs/a6.fLMXGIzD/review/genome/PROPOSAL_REVIEW.tsv)和[独立对照](../runs/a6.fLMXGIzD/review/comparison/summary.json)。

封装时从 a5 封存包取回旧审查表，保留原始 GFF3 的 0444 权限，并检查大小写不敏感文件系统中的重名。早期作业 488812 的 Linux 归档含同名文件 GATE 与目录 gate，已由本版取代。最终包中的元数据名为 GATE_SNAPSHOT.txt，结果表与计算作业未变。

- 测试快照 `a36d998`，作业 488772，12 槽，29 秒，峰值 29 MB。143 项单测通过。主组、首次分化组、独立留出组分别 120/120、118/120、116/120。与 a5 逐事件比较无变化、无新增错误。三组的误清除、误判伪影、串联旁系误裂分指标均为 0。见 `gate/tests.log`、`gate/regression/summary.tsv` 及各组 score 目录。
- B 组快照 `80bc660`，作业 488773，12 槽，110 秒，峰值 717 MB。a5 精简包 SHA-256 为 `a88623cbe68167e4770639ff8171e99964ba4f4a8ac00d8c9a0cd5ddd824a419`。以封存清单锁定输入，核对 1,362 个文件、9 套投影、18 张域表及 13 对 BAM 和索引。输入核验 41.73 秒，最多 3 条染色体并行的分诊用时 36.81 秒。未重跑 miniprot、hmmsearch 或 audit-evidence。详见 `replay/` 和 `logs/`。
- 正式表见 `genome/B/audit.tsv`、`genome/PROPOSAL_REVIEW.tsv` 与只读 `genome/B/proposed_fixes.gff3`。逐接头证据见 `genome/B/original_splice_conflicts.tsv`。各染色体 `Chr*/B/result/` 下保留审计、轨迹及逐样本草案证据。表中坐标为从 0 开始的半开区间，GFF3 使用从 1 开始的闭区间。
- `comparison/veto_events.tsv` 包含全部 14 个阻断事件，`disposition=withdrawn_by_gate` 筛出 9 份原已导出草案。另见 `blocking_samples.tsv`、`prior_proposals.tsv`、`prior_recovery.tsv` 和 `prior_recovery_samples.tsv`。a5 对照原表在 `prior/`。包内不复制 BAM 或原始投影，受保护的证据可由表格独立复算，重读 BAM 需集群原始输入。
- 在解包后的 `review` 根目录用 Python 3.11+ 运行 `python cluster/a6_verify.py .`。脚本核对总清单，再在临时目录从两版逐事件表和 a5 原始计数重建对照，校验 GFF、汇总及逐行结果。计算节点使用上述 LSF 环境，复测入口为 `cluster/submit_a6_gate.sh` 与 `cluster/submit_a6.sh`。
