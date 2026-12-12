"""Read-only follow-up on the sealed A/B comparison. No new predictions."""
import csv
import json
import os
from pathlib import Path
from collections import defaultdict,Counter
from teboundaudit.common import load, dump, table, readtsv, digest

csv.field_size_limit(128*1024**2)
run = Path("SOURCE").read_text().strip()
folder = Path(run)
def rows(name):
    return readtsv(folder/name)
def is_abstain(r):
    return r["label"]=="AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE"


def cohort_detail():
    per = defaultdict(list)
    for r in rows("report/cohort_samples.tsv"):
        per[r["event_id"]].append(r)
    output = []
    for item in rows("report/cohorts.tsv"):
        group = json.loads(item["groups"])
        if "reduced_multi" in group:
            continue
        samples = per[item["event_id"]]
        if len(samples)!=13:
            raise ValueError("Expected one gene and one transcript")
        def rank(r):
            return (r["state"]=="supported", int(r["overlapping_fragments"]), int(r["host_covered_bp"]))
        best = max(samples,key=rank)
        hits = [r for r in samples if r["state"]=="supported"]
        if "B_genuine" in group and (not hits or item["B_protected"]!="true"):
            raise ValueError("Genuine cohort lacks support")
        model = json.loads(best["model_junction_reads"])
        blocks = json.loads(best["cds_intervals0"])
        touched = json.loads(best["te_intervals0"])
        terminal = json.loads(best["terminal_crossing_reads"])
        adjacent = []
        if terminal:
            if any(x==blocks[0][0] and y<blocks[0][1] for x,y in touched):
                adjacent.append(model[0] if model else None)
            if any(y==blocks[-1][1] and x>blocks[-1][0] for x,y in touched):
                adjacent.append(model[-1] if model else None)
        row = dict(gene=best["gene_id"],group=group,label=item["B_label"],outcome=item["B_outcome"],
                   reason=item["B_reason_code"],te_bp=best["cds_te_bp"],cds_bp=best["cds_bp"],
                   with_cds=sum(int(r["overlapping_fragments"])>0 for r in samples),
                   supported=len(hits),strand_specific=sum(r["library_strand"]!="unstranded" for r in hits),
                   chosen_sample=best["sample"],state=best["state"],cds_fragments=best["overlapping_fragments"],
                   host_covered=best["host_covered_bp"],host_bp=best["host_bp"],
                   TE_junctions=json.loads(best["te_junction_reads"]),terminal_adjacent=adjacent,
                   terminal=terminal,internal=json.loads(best["internal_crossing_reads"]),
                   skip=json.loads(best["skip_junction_reads"]),
                   te_ge3x_bp=best["te_ge3x_bp"],te_covered=best["te_covered_bp"],
                   mean_te_depth=best["te_mean_fragment_depth"],mean_cds_depth=best["cds_mean_fragment_depth"],
                   model_junctions=model,te_intervals0=touched,host_ref=json.loads(item["host_ref_ids"]),
                   samples=[r["sample"] for r in hits],event_id=item["event_id"])
        output.append(row)
    table("singletons.tsv",output)
    reports = ["# Chr1 局域 TE 与 CDS 交界证据","","分组沿用 a2 九个缺证据位点、拆簇新释放的 59 个含明确 TE 的单基因，以及其余 B 组外显子化候选。外显子化候选另列一次，组间有重叠。每行只展示一个样本，先选支持原注释边界的样本，再选 CDS 相交片段最多者。无覆盖时显示全组零。片段数按样本及读名去重。同一样本各接头、跨界列按基因组坐标升序。相邻接头列仅对应同一外显子的末端延长。空项表示无对应几何或未逐碱基复算。", "",
        "支持数为在同一样本达到规范接头与直接跨界要求的样本数，括号内为其中链特异样本数。宿主覆盖为非明确 TE 的 CDS 碱基至少一次被覆盖的长度。均深为该样本 TE 编码区的片段均深。结果只表示转录支持，不能单独判定重复来源及翻译。"]
    for key,title in [("B_genuine","B 组外显子化候选"),("original_missing_rna","原缺证据组"),("released_single","拆簇新释放单基因")]:
        reports.extend(["","## "+title,"","| 基因 | 结论 | TE/CDS bp | 有片段样本 | 支持数 | 示例样本 | 片段 | 宿主覆盖 bp | TE 接头 | 相邻接头 | 末端跨界 | 内部跨界 | 跳读 | TE ≥3× bp | 均深 |","|---|---|---:|---:|---:|---|---:|---:|---|---|---|---|---|---:|---:|"])
        for r in output:
            if key not in r["group"]:
                continue
            def show(k):
                return ",".join(map(str,r[k])) or "—"
            sample = r["chosen_sample"] if r["with_cds"] else "—"
            depth = "—" if r["mean_te_depth"]=="." else f"{float(r['mean_te_depth']):.2f}"
            name = {"GENUINE_TE_EXONIZATION":"外显子化","abstain_weak_positive":"弱阳性",
                    "abstain_conflict":"冲突","abstain_no_cds_coverage":"零覆盖","abstain_low_coverage":"低覆盖",
                    "abstain_covered_insufficient_rna":"转录不足","abstain_other":"其他弃权"}.get(r["outcome"],r["outcome"])
            reports.append(f"| {r['gene']} | {name} | {r['te_bp']}/{r['cds_bp']} | {r['with_cds']} | "
                           f"{r['supported']} ({r['strand_specific']}) | {sample} | {r['cds_fragments']} | "
                           f"{r['host_covered']}/{r['host_bp']} | {show('TE_junctions')} | {show('terminal_adjacent')} | "
                           f"{show('terminal')} | {show('internal')} | {show('skip')} | {r['te_ge3x_bp']} | {depth} |")
    Path("CASES.md").write_text("\n".join(reports)+"\n")
    return [r for r in output if "B_genuine" in r["group"]]


def details():
    sets = {k:{r["event_id"]:r for r in load(folder/(k+"/result/audit.json"))} for k in ("A","B")}
    a,b = sets["A"],sets["B"]
    frozen = load(folder/"report/prior_drafts.json")
    prior = {r["B_event_id"][0]:r for r in frozen}
    conflicts = {e:r for e,r in b.items() if r["reason_code"]=="homology_transcript_conflict"}
    supporting,alts = defaultdict(set),defaultdict(list)
    for j in rows("B/evidence/junctions.tsv"):
        e = j["event_id"]
        if e not in conflicts or j["kind"]!="alternative" or int(j["unique_reads"])<3:
            continue
        supporting[e].add(j["sample"])
        if e in prior:
            link = [int(j[k]) for k in ("start0","end0")]
            alts[e].append(dict(genes=prior[e]["genes"],event_id=e,sample=j["sample"],junction0=link,
                                supports_prior_proposal=link in prior[e]["novel_junctions0"],fragments=int(j["unique_reads"])))
    table("alternative_splices.tsv",[r for ev in alts.values() for r in ev])
    table("conflict_events.tsv",[dict(event_id=e,genes=r["gene_ids"],has_te_cds=sum(r["cds_te_bp"])>0,
                A_label=a[e]["label"],B_transcript_state=r["transcript_state"],samples=sorted(supporting[e])) for e,r in conflicts.items()])
    g885 = {k:next(r for r in group.values() if "Chr1.g885" in r["gene_ids"]) for k,group in sets.items()}
    case = dict(chd={k:{z:r[z] for z in ("label","reason_code","domain_aa","protected","host_ref_ids")} for k,r in g885.items()},
        projection_unresolved={k:Counter(r["projection_status"] for r in group.values()
                                      if r["reason_code"]=="projection_unresolved") for k,group in sets.items()},
        alternatives={",".join(p["genes"]):dict(alt_samples=len(supporting[e]),
            matches_draft=len({r["sample"] for r in alts[e] if r["supports_prior_proposal"]}),
            non_draft=len({r["sample"] for r in alts[e] if not r["supports_prior_proposal"]})) for e,p in prior.items()},
        conflict_total=len(conflicts),conflict_with_alternative=sum(bool(supporting[e]) for e in conflicts),
        conflict_te_cds=sum(sum(r["cds_te_bp"])>0 for r in conflicts.values()),
        conflict_a_labels=Counter(a[e]["label"] for e in conflicts),
        primary_accepted_to_conflict=sum(not is_abstain(a[e]) for e in conflicts),
        local_repeat_state=Counter(r["local_repeat_state"] for r in rows("refined/lineage.tsv")),
        per_gene_abstain={k:sum(r[k]=="AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE" for r in rows("report/events.tsv")
                                 for _ in range(int(r["size"]))) for k in ("orig_label","A_label","B_label")})
    case["samples"] = {r["sample"]:[r["library_strand"],r["pairs"],round(float(r["read1_sense_fraction"]),5)]
                       for r in rows("strand/diagnostics.tsv") if r["gene_strand"]=="both"}
    genuine = cohort_detail()
    case.update(genuine_with_stranded=sum(bool(r["strand_specific"]) for r in genuine),
                genuine_only_leaf=[r["gene"] for r in genuine if not r["strand_specific"]],
                genuine_shorter_than_anchor=[r["gene"] for r in genuine if int(r["te_bp"])<10])
    dump("diagnostics.json",case)
    dump("PARAMETERS.json",dict(job=os.environ["LSB_JOBID"],input=run,
         source_manifest=digest(folder/"SHA256SUMS.txt"),analysis="Post-hoc only, thresholds unchanged"))
    table("INPUT_MANIFEST.tsv",[dict(path=str(folder/p),sha256=digest(folder/p)) for p in
          ("SHA256SUMS.txt","report/cohorts.tsv","report/cohort_samples.tsv","report/events.tsv","report/prior_drafts.json",
           "A/result/audit.json","B/result/audit.json","B/evidence/junctions.tsv","refined/lineage.tsv","strand/diagnostics.tsv")])


if __name__=="__main__":
    details()
