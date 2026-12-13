"""Explain proposal eligibility and retained single-member alternatives post hoc."""
from collections import Counter, defaultdict
from pathlib import Path
import csv,sys,tomllib
from teboundaudit.common import load, readtsv, digest, table, dump, length, intersect, union
from teboundaudit.features import hits_for, on_model
from teboundaudit.triage import decide, contexts, eligible_draft, annotate_review, TRUNC, SPLIT
from rc_topics import CONFIG, check
csv.field_size_limit(64<<20)


def main(works):
    out=Path("diagnostics")
    out.mkdir()
    cfg=tomllib.loads(CONFIG.read_text())
    hcfg=cfg["homology"]
    audits,alternatives,unresolved=[],[],[]
    for work in works:
        calls={r["event_id"]:r for r in readtsv(work/"A/result/audit.tsv")}
        proj={r["event_id"]:r for r in load(work/"refined/project.json")["events"]}
        scan={e["event_id"]:e for e in load(work/"refined/scan.json")["events"] if
              calls[e["event_id"]]["recovery_candidate"]==SPLIT}
        for obj in load(work/"A/evidence/evidence.json"):
            f=obj["f"]
            eid=f["event_id"]
            a=calls[eid]
            if a["reason_code"]=="projection_unresolved" or f["projection_status"]!="complete":
                statuses=Counter(x["f"]["projection_status"] for x in contexts(obj,cfg))
                unresolved.append(dict(seqid=f["seqid"],event_id=eid,gene_ids=f["gene_ids"],
                    summary_status=f["projection_status"],context_statuses=statuses,reason=a["reason_code"]))
            res,hit=decide(obj,cfg)
            kind=res["label"]
            if kind not in (SPLIT,TRUNC):
                continue
            old=eligible_draft(obj,res,hit,cfg)
            others={g[2]:length(intersect(hit["cds"],[g[:2]])) for g in obj["others"]
                    if hit and intersect(hit["cds"],[g[:2]])}
            reasons=[]
            if not hit:
                reasons.append("no_consensus_draft")
            else:
                if others:
                    reasons.append("overlap_other_gene")
                if obj["competing"]:
                    reasons.append("competing_hits")
                if not hit["complete"] or hit["ptc"] or hit["fs"]:
                    reasons.append("ORF")
                if any(m not in cfg["transcript"]["canonical"] for m in hit["motifs"]):
                    reasons.append("splice_motifs")
            write,_=annotate_review(obj,res,hit,[],cfg)
            if res["reason_code"]:
                reasons.append(res["reason_code"])
            check(res["label"]==a["label"] and write==(a["fix_id"]!=".") and
                  write==bool(not reasons),"unexplained disposition "+eid)
            audits.append(dict(seqid=f["seqid"],event_id=eid,genes=f["gene_ids"],structural_call=kind,
                        pre_guard_eligible=old,final_label=res["label"],exported=write,
                        limitations=reasons,overlap_other_gene_bp=others))
            if kind!=SPLIT:
                continue
            hits,_=hits_for(scan[eid],proj[eid]["hits"],cfg)
            for idx,ctx in enumerate(contexts(obj,cfg)):
                ms=ctx["models"]
                candidates=defaultdict(list)
                ownership=defaultdict(set)
                for h in hits:
                    if h["ref"]==ctx["bridge"]["ref"]:
                        continue
                    for m in ms:
                        aa=length(union(h["segments"][m["tid"]]))
                        if aa>=hcfg["min_anchor_aa"]:
                            ownership[h["ref"]].add(m["gid"])
                            candidates[m["gid"]].append((h,aa/h["L"],on_model(h,m)/length(m["cds"])))
                for m in ms:
                    options=candidates[m["gid"]]
                    if not options:
                        alternatives.append(dict(seqid=f["seqid"],event_id=eid,context_index=idx,
                             gene_id=m["gid"],tid=m["tid"],eligible=False,limitations=["no_other_anchored_ref"]))
                    for h,q,c in options:
                        bad=[k for k,v in dict(multiple_members=len(ownership[h["ref"]])!=1,
                             fs=h["fs"]!=0,ptc=h["ptc"]!=0,short_query=q<hcfg["strong_query_fraction"],
                             short_model=c<hcfg["strong_model_fraction"]).items() if v]
                        alternatives.append(dict(seqid=f["seqid"],event_id=eid,context_index=idx,
                              gene_id=m["gid"],tid=m["tid"],bridge=ctx["bridge"]["ref"],ref=h["ref"],
                              hit_id=h["hit_id"],identity=h["identity"],query_on_member=q,
                              cds_fraction=c,complete=h["complete"],fs=h["fs"],ptc=h["ptc"],
                              eligible=not bad,limitations=bad))
    table(out/"export_decisions.tsv",audits)
    table(out/"alternative_refs.tsv",alternatives)
    table(out/"projection_contexts.tsv",unresolved)
    summary=Counter((r["summary_status"],r["reason"]) for r in unresolved)
    print(summary)
    dump(out/"summary.json",dict(status="PASS",proposal_rows=len(audits),alternative_rows=len(alternatives),
         exported=sum(r["exported"] for r in audits),contexts=[dict(status=s,reason=r,count=c)
          for (s,r),c in sorted(summary.items())]))
    (out/"SHA256SUMS.txt").write_text("".join(digest(p)+"  "+p.name+"\n" for p in sorted(out.iterdir())))


if __name__=="__main__":
    main([Path(s) for s in sys.argv[1:]])
