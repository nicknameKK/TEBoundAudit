"""Write the human-readable Phase 2C summary using only verified event tables."""
from pathlib import Path
import sys
import json
import csv
from collections import Counter, defaultdict

root=Path(sys.argv[1])
gen=root/"genome"
def read(name):
    with (root/name).open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))
def load(p):
    return json.loads(p.read_text(encoding="utf8"))
def pct(n,d):
    return f"{n/d:.2%}" if d else "无分母"
def value(x):
    return f"{x:,}" if type(x)==int else str(x)
def md(headers,rows):
    output = ["| "+" | ".join(headers)+" |", "|---"+"|---:"*(len(headers)-1)+"|"]
    for row in rows:
        output.append("| "+" | ".join(map(value,row))+" |")
    return "\n".join(output)
def values(row,*keys):
    return [row[k] for k in keys]
def genes(r):
    return "/".join(json.loads(r["genes"]))
def vector(r,key):
    return "/".join(map(str,json.loads(r[key]))) or "—"
def hashref(name):
    return (root/name).read_text().strip()[:12]
def selected(rows,n=5):
    return "、".join(genes(r) for r in rows[:n]) or "无"

allstats=load(gen/"summary.json")
m=allstats["total"]
counts=m["counts"]
t=load(gen/"topics/summary.json")
ind=load(gen/"recount/summary.json")
b=t["baseline"]
g=t["genuine"]["all"]
rec=t["recovery"]
positive=read("genome/topics/genuine.tsv")
recovered=read("genome/topics/recovery.tsv")
te=read("genome/topics/te_review.tsv")
kept=[r for r in recovered if r["exported"]=="true"]
other=[r for r in recovered if r["exported"]!="true"]
runners=read("LSF_RESOURCES.tsv")
raw=read("PROJECTION_COUNTS.tsv")
nums=read("genome/counts.tsv")
reds=read("regression/summary.tsv")
n=counts["events"]
pa=m["labels"]["A"]
pb=m["labels"]["B"]
proposed=b["proposed_removal"]
nc=counts["no_coding_transcript"]
clock=sum(float(r["cpu_s"] or 0) for r in runners if r["cpu_s"]!=".")
peaks=[float(r["observed_peak_mb"]) for r in runners if r["observed_peak_mb"]!="."]
assert n==b["events"] and n==sum(pa.values())==sum(pb.values())
assert g["events"]==len(positive)==pb["GENUINE_TE_EXONIZATION"]
assert len(kept)+len(other)==rec["all"]["events"]
assert ind["discrepancies"]==0 and counts["owned_genes"]==54221
tab_class=md(["七类主标签","A","B","B − A"],[(k,pa[k],pb[k],pb[k]-pa[k]) for k in pa])
reasons=m["reasons"]
tab_reason=md(["首要弃权原因","A","B"],[(k,*(reasons[a].get(k,0) for a in "AB"))
             for k in sorted(set(reasons["A"])|set(reasons["B"]))])
tab_chr=md(["染色体","基因","纳入基因","事件","明确 TE","仅不确定","A 弃权率","B 弃权率","B 外显子化","RNA 恢复","其中导出"],
        [(r["seqid"], *(int(r[k]) for k in ("gff_genes","candidate_genes","events","confirmed","uncertain_only")),
          f'{float(r["A_abstention_rate"]):.2%}',f'{float(r["B_abstention_rate"]):.2%}',
          *((t if r["seqid"]=="ALL" else t["by_chromosome"][r["seqid"]])[kind][sub]["events"]
            for kind,sub in (("genuine","all"),("recovery","all"),("recovery","exported")))) for r in nums])
tab_g=md(["机制","事件","有链特异支持","仅非链特异","拟清除","拟清除中有链特异支持"],
        [(k,v["events"],v["stranded"],v["unstranded_only"],v["proposed_removal"],v["by_stranded"]["proposed_removal"])
         for k,v in t["genuine"].items()])
tab_r=md(["恢复草案","全部","导出","受限未导出","基线未标记","基线拟清除"],
         [(k,*(rec[mode]["by_candidate"][k]["events"] for mode in ("all","exported","withheld")),
           r["not_flagged"],r["proposed_removal"]) for k,r in rec["all"]["by_candidate"].items()])
tab_top=md(["基因","结构候选","达标文库","代表文库","新接头片段","跨界片段","替代前片段","新增 TE bp"],
           [(genes(r),r["recovery_candidate"],int(r["passing"]),r["representative_sample"],vector(r,"novel_reads"),
            vector(r,"crossing_reads"),vector(r,"original_reads"),int(r["draft_added_te_bp"])) for r in kept[:10]])
reviews=[]
for chrom in allstats["chromosomes"]:
    samples=defaultdict(list)
    for row in read(chrom+"/B/result/draft_support.tsv"):
        samples[row["event_id"]].append(row)
    for dr in read(chrom+"/B/result/draft_review.tsv"):
        if dr["fix_id"]==".":
            continue
        batch=samples[dr["event_id"]]
        assert len({s["sample"] for s in batch})==len(batch)==13
        changed=json.loads(dr["draft_novel_introns0"])
        matrix=[json.loads(s["novel_reads"]) for s in batch]
        original=[json.loads(s["original_reads"]) for s in batch]
        lost=int(dr["draft_lost_bp"])
        assert all(len(vec)==len(changed) for vec in matrix)
        reviews.append(dict(seqid=chrom,event_id=dr["event_id"],gene_ids=dr["gene_ids"],
                   label=dr["label"],fix_id=dr["fix_id"],draft_review=dr["draft_review"],
                   split_subtype=dr["split_subtype"],draft_added_bp=dr["draft_added_bp"],
                   draft_lost_bp=lost,added_te_bp=dr["draft_added_te_bp"],
                   new_junctions=len(changed),novel_reads_all_zero=bool(changed and not any(map(any,matrix))),
                   maximum_per_new_junction=[max(nums) for nums in zip(*matrix)],
                   maximum_per_replaced_junction=[max(nums) for nums in zip(*original)],
                   samples_meeting_evidence=sum(s["supported"]=="true" for s in batch),
                   competing_original_samples=sum("competing_original_splice" in json.loads(s["limitations"]) for s in batch),
                   evidence_flags=dr["evidence_flags"]))
assert len(reviews)==counts["B_drafts"]
reviews.sort(key=lambda r:(-r["draft_lost_bp"],r["event_id"]))
review_path=gen/"PROPOSAL_REVIEW.tsv"
with review_path.open("x",encoding="utf8",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(reviews[0]),delimiter="\t",lineterminator="\n")
    w.writeheader()
    for row in reviews:
        w.writerow({k:v if isinstance(v,str) else json.dumps(v,separators=(",",":")) for k,v in row.items()})
review_path.chmod(0o444)
limits=Counter(r["draft_review"] for r in reviews)
risk=[r for r in reviews if r["draft_lost_bp"]>0 and r["novel_reads_all_zero"]]
table_risk=md(["基因","审查状态","未保留原 CDS bp","新增接头数","原接头竞争样本数"],
              [("/".join(json.loads(r["gene_ids"])),r["draft_review"],r["draft_lost_bp"],
                r["new_junctions"],r["competing_original_samples"]) for r in risk[:8]])
tab_splits=md(["基因","达标样本","链特异达标","代表样本","新接头片段","跨界片段","新增 TE bp","导出"],
              [(genes(r),r["passing"],r["stranded"],r["representative_sample"],vector(r,"novel_reads"),vector(r,"crossing_reads"),
                r["draft_added_te_bp"],"是" if r["exported"]=="true" else "否")
               for r in recovered if r["recovery_candidate"]=="TE_SPLIT_GENE"])
pure_notes=[]
for r in te:
    if r["pure"]=="true":
        for mod in json.loads(r["models"]):
            pure_notes.append(f'- **{mod["gene_id"]}** 的原 CDS 中有 {mod["te_bp"]:,}/{mod["cds_bp"]:,} bp 与明确 TE 重叠（{mod["cds_te_fraction"]:.2%}）。核心域为 {"、".join(mod["domain_ids"])}，并集 {mod["domain_aa"]} aa，占比 {mod["domain_fraction"]:.2%}。宿主参考命中为 {r["host_ref_ids"]}，转录状态为 {r["transcript_state"]}。')
pure_text="\n".join(pure_notes)
tab_te=md(["B 组类别或人工队列","事件","涉及基因","基线拟清除","基线未标记"],
          [(k,v["events"],v["genes"],v["proposed_removal"],v["not_flagged"]) for k,v in t["te_review"].items()])
review=t["te_review"]["partial_mask_rexdb"]
tab_reg=md(["合成组","a4 正确","a5 正确","新增错误","红线事件"],[tuple(values(r,"panel","a4_correct","a5_correct","new_errors","redline_events")) for r in reds])
first=next(r for r in runners if r["task"]=="regression")
last=next(r for r in reversed(runners) if r["task"]=="recount")
failed=[r["job_id"] for r in runners if r["successful"]!="true"]
text=f"""# TEBoundAudit v0.1.0a5　NAU-RG T2T 全基因组只读审计

计算窗口为 {first['start']} 至 {last['end']}（LSF 集群时间）。冻结分类代码 `{hashref('REVISION')}`，汇总和复算快照 `{hashref('POST_REVISION')}`。报告按原始 GFF3 的 gene 记录和正式事件分别计数。真实基因组缺少独立的生物学真值，以下数字描述观察证据与规则之间的差异。

## 1　分母与范围

原注释的 **{counts['owned_genes']:,} 个基因**全部唯一归属。{counts['candidate_genes']:,} 个基因进入 {n:,} 个正式事件，含 {counts['multi_gene_events']:,} 个多基因事件。其余包括原始窗口外 {counts['outside_te_window']:,} 个、拆簇后窗口外 {counts['outside_te_window_after_refinement']:,} 个、无合格编码模型 {nc:,} 个。另记 {counts['rejection_rows']} 条模型拒收记录，避免将转录本拒收数重复加到基因分母中。

{tab_chr}

[全基因归属](genome/gene_ownership.tsv) · [排除原因](genome/excluded.tsv) · [模型拒收](genome/rejected_models.tsv) · [全套分母核对](genome/counts.tsv)

## 2　同分母 A/B 结果

A 使用 27,307 条洁净 Col-0 宿主蛋白的隔离投影及 REXdb Viridiplantae v4.0、TIR v3 的检索结果。B 逐事件复用这些证据，另加 12 份 fr-firststrand 和 1 份 unstranded 的 BAM。13 份样本均独立计数，未叠加 SJ。两组配置、染色体、事件 ID、基因、CDS、域和投影逐条一致。

{tab_class}

{tab_reason}

A 弃权率 {counts["A_abstention_rate"]:.2%}，B 弃权率 {counts["B_abstention_rate"]:.2%}，变化 {(counts["B_abstention_rate"]-counts["A_abstention_rate"])*100:+.2f} 个百分点。共有 {counts["label_changes"]:,} 个事件的主标签变化。B 组导出 {counts["B_drafts"]} 份只读建议，未写入原注释。

[A 审计表](genome/A/audit.tsv) · [B 审计表](genome/B/audit.tsv) · [B 草案 GFF3](genome/B/proposed_fixes.gff3) · [标签流转](genome/transitions.tsv) · [含弃权的流转](genome/outcomes.tsv)

## 3　朴素交集过滤与受保护外显子

纯 Python 独立重算原 CDS 和白名单明确 TE 的坐标交集，同一碱基最多计算一次。沿用合成基准规则，事件内任一原转录本达到 `10 × 交集 bp ≥ CDS bp` 即标记一次拟清除。全基因组 {proposed:,}/{n:,} 个事件达标（{pct(proposed,n)}）。合并全部成员 CDS 后的敏感性计数为 {b['event_union_ge10']:,}，未替换正式口径。

**{g['proposed_removal']}/{g['events']} 个独立 RNA 支持的外显子化候选将被拟清除**（{pct(g['proposed_removal'],g['events'])}）。这些是受保护事件与过滤规则的冲突，不能直接等同于已证实的生物学误删率。

{tab_g}

可信投影沿用同链、身份和编码锚点过滤。疑段宿主覆盖 ≤0.10 记为谱系特异候选，≥0.50 记为宿主保守或古老 TE 外显子。没有合格命中或处于灰区时保留 supported_coding_exon。多异构体时按与主表覆盖率对应的代表转录本标记，分转录本记录另存。仅非链特异文库达标时保留 `unstranded_only_support`。单一跨属参考不足以确证插入年代或演化起源。

谱系特异的示例为 {selected([r for r in positive if r["mechanism_tag"]=="lineage_specific_te_exonization"],10)}。被交集规则标记的候选示例为 {selected([r for r in positive if r["proposed_removal"]=="true"])}。

[坐标基线逐事件原表](genome/topics/coordinate_baseline.tsv) · [外显子化与样本支持](genome/topics/genuine.tsv) · [所有分层计数](genome/topics/summary.tsv)

## 4　RNA 支持的恢复草案

共 {len(recovered)} 份 `RNA_SUPPORTED_RECOVERY`。{len(kept)} 份已进入只读草案，{len(other)} 份因跨样本竞争等原因未导出。坐标基线完全未标记 {rec["all"]["not_flagged"]} 份，其中 {rec["exported"]["not_flagged"]} 份为正式导出候选。其余 {rec["all"]["proposed_removal"]} 份会被标记清除。单纯的清除规则无法生成任何恢复建议。

{tab_r}

### 有样本达标的裂分草案

{tab_splits}

### 正式导出的前十项

{tab_top}

按达标样本数、链特异达标数、代表样本最弱接头或跨界片段数降序排列。代表样本须独自满足完整门控。斜杠分隔同一文库不同接头或边界的片段数，空项表示无相应边界。审查通过要求所有新增规范接头和同外显子跨界均有 ≥3 个片段，新增碱基全部达到 ≥3×，被替换接头各 <3 个片段，没有过门槛的第三竞争接头。若另一个样本存在强竞争，审查状态与保护性弃权可同时出现。

独立脚本使用 A 组 GFF3、原 CDS、明确重复和窗口序列重新构建候选，再直接解析 BAM 的 CIGAR。抽检 {ind["events"]} 个事件、{ind["rows"]} 个事件与样本组合，覆盖 {len(ind["by_chromosome"])} 条染色体。8 项主要测量共核对 {ind["checks"]:,} 次，加上坐标、方向、竞争和状态共 {ind["all_checks"]:,} 次，差异 {ind["discrepancies"]}。抽检包含高排名、未导出和 Chr1 预先指定的对照，不能外推为全库准确率。

[全部恢复清单](genome/topics/recovery.tsv) · [抽样依据](genome/recount/selection.tsv) · [独立逐样本计数](genome/recount/recount.tsv) · [差异清单](genome/recount/discrepancies.tsv)

### 导出建议中的证据缺口

B 组草案中 {limits['RNA_SUPPORTED_RECOVERY']} 份具有 RNA 支持恢复标签，{limits['HOLD_TE_OVERLAP']} 份暂缓，{limits['REVIEW_ONLY']} 份仅供审查。冻结的升级规则要求有新增明确 TE 编码碱基，未新增 TE 的草案即使部分文库达标也保留 REVIEW_ONLY。导出不代表批准修改。{len(risk)} 份草案同时涉及原 CDS 减少及新增接头在 13 份 BAM 中均为零，以下按原 CDS 减少量列出前八项。

{table_risk}

其中 {sum(r["competing_original_samples"]>0 for r in risk)} 份还存在原接头竞争，需优先核对原有异构体。未检出接头不能证明外显子不存在。[全部导出建议及其证据](genome/PROPOSAL_REVIEW.tsv)

## 5　吞并、纯 TE 和部分屏蔽人工复核

{tab_te}

{pure_text}

部分屏蔽队列按同一模型联合门控。要求明确 TE 占比大于零且低于 80%，核心域通过原长度或比例门槛，至少有一个非 GAG 核心域，无强宿主匹配。共 {review["qualifying_transcripts"]} 条合格转录本、{review["qualifying_genes"]} 个合格基因。其中 {review["events_with_strong_host_elsewhere"]} 个事件另有成员出现强宿主匹配，复核时须按表内具体合格模型定位。另列剔除全部 GAG 区间后重新计算仍达标的子集。复核队列与主标签可重叠，不能加总，未改变任何正式分类或保护标记。

[全景复核表](genome/topics/te_review.tsv) · [按类别和原因拆分的摘要](genome/topics/summary.json)

## 6　冻结版本、投影与资源

{tab_reg}

冻结时 123 项单元测试全部通过，后续增加的 10 项合并与专题测试全部通过。每组 120 个事件，误清除、误判伪影、串联旁系误裂分三项红线均为 0。仅修改主标签为外显子化时的机制细分。Chr1 的投影与 a4 逐项核验后复用，重新执行结构域检索和 A/B 证据与决策。其余染色体逐窗重新检索。独立子窗补投影共 {counts["reprojected"]:,} 个，完整检索 {counts["reprojection_complete"]:,} 个，其中异位竞争消解 {counts["reprojection_resolved"]:,} 个。

除打包作业以外，记录的作业合计使用 {clock/3600:.2f} CPU 小时，最高单作业峰值内存 {max(peaks):,.0f} MB。每个染色体作业 12 槽，单节点 normal 队列。已计入曾中断的尝试（作业 {", ".join(failed) if failed else "无"}）。初版调度脚本在旧版 Bash 下展开无 RNA 的空参数数组失败。修正驱动后，已完成阶段先验摘要再复用。对照组不传文库参数，实验组显式传入同一份冻结文库表。

[冻结单测](tests.log) · [合成对照](regression/summary.tsv) · [作业资源](LSF_RESOURCES.tsv) · [阶段时间](STAGES.tsv) · [投影统计](PROJECTION_COUNTS.tsv) · [原始压缩投影清单](RAW_PROJECTIONS.tsv)

## 7　复算与边界

精简包提供审计表、CDS 与重复坐标、分样本证据、域、决策轨迹和分类代码。`python cluster/a5_replay.py .` 可在解包目录用 Python 3.11 或以上核验摘要、基因守恒、两组标签与弃权原因，并逐字节重建坐标基线、三份专题表和分层计数。原始 BAM、参考序列、投影及完整中间文件保留在集群。逐个验证的原始压缩投影为 {sum(int(r['total']) for r in raw):,} 个。`RAW_PROJECTIONS.sha256` 适用于集群原路径。`SHA256SUMS.txt` 覆盖精简包内容。所有 GFF3 建议仅供复核。
"""
(root/"REPORT.md").write_text(text,encoding="utf8")
