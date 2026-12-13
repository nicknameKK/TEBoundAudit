"""Short evidence tables for the two new guards and the coordinate comparator."""
import json
from collections import Counter, defaultdict
from pathlib import Path
import csv
import sys
import tomllib
from teboundaudit.common import digest, readtsv, dump, table
from teboundaudit.triage import decide, annotate_review, SPLIT, CHIMERA, PURE, TRUNC, SWALLOW
from rc_topics import CONFIG
csv.field_size_limit(64<<20)


def check(ok,why):
    if not ok:
        raise ValueError(why)


def rows(p):
    return {r["event_id"]:r for r in readtsv(p)}


def main(roots):
    out=Path("details")
    out.mkdir()
    cfg=tomllib.loads(CONFIG.read_text())
    calls=rows("genome/A/audit.tsv")
    events=rows("genome/topics/events.tsv")
    genes={r["gff_id"]:r for r in readtsv("genome/topics/genes.tsv")}
    tx=list(readtsv("genome/topics/transcripts.tsv"))
    refs=defaultdict(list)
    for r in readtsv("genome/A/independent_split_refs.tsv"):
        refs[r["event_id"]].append(r)
    focus,prior,guards=[],[],[]
    for root in roots:
        # Recover the pre-export decision without editing evidence or model configuration.
        for obj in json.loads((root/"A/evidence/evidence.json").read_text()):
            eid=obj["f"]["event_id"]
            call=calls[eid]
            result,hit=decide(obj,cfg)
            before=result["label"]
            if before==SPLIT:
                supported,unused=annotate_review(obj,result,hit,[],cfg)
                check(result["label"]==call["label"] and (result["reason_code"] or ".")==call["reason_code"] and
                      supported==(call["fix_id"]!="."),"pre/post review mismatch "+eid)
                prior.append(dict(event_id=eid,seqid=call["seqid"],gene_ids=call["gene_ids"],prior_label=before,
                    prior_proposal=bool(hit),bridge=call["host_ref_ids"],label=call["label"],
                    reason=call["reason_code"],blocked=bool(refs[eid]),fix_id=call["fix_id"],
                    combinations=1+len(obj.get("alternatives",[])),
                    decompositions=len({r["context_index"] for r in refs[eid]}),
                    witness_refs=sorted({r["ref"] for r in refs[eid]})))
            if call["reason_code"]==CHIMERA or call["label"] in (PURE,SPLIT,TRUNC,SWALLOW):
                members=json.loads(call["gene_ids"])
                focus.append(dict(seqid=call["seqid"],start1=int(call["start0"])+1,end1=call["end0"],
                    members=members,names=[genes[x]["name"] for x in members],
                    naive_10pct=events[eid]["naive_10pct"],independent_refs=sorted({r["ref"] for r in refs[eid]}),
                    **{k:call[k] for k in ("label","reason_code","protected","fix_id","draft_review",
                    "split_subtype","host_ref_ids","aa_identity","union_query_coverage","coverage_gain",
                    "recovered_aa","draft_added_bp","draft_lost_bp","draft_added_te_bp","cds_te_fraction",
                    "domain_ids","domain_aa","te_classes","event_id")}))
    check({r["event_id"] for r in prior if r["blocked"]}==
          {e for e,c in calls.items() if c["reason_code"]==CHIMERA},"incomplete split record")
    focus.sort(key=lambda r:(r["reason_code"],r["label"],r["seqid"],r["start1"]))
    table(out/"focused_events.tsv",focus)
    table(out/"pre_export_split_review.tsv",prior)
    examples={}
    for m in tx:
        if not all(m[k]=="true" for k in ("own_domestication_guard","naive_10pct","strong_host")):
            continue
        eid=m["event_id"]
        g=m["gene_id"]
        c=calls[eid]
        top=json.loads(m["strong_host_hits"])[0]
        rec=dict(event_id=eid,seqid=c["seqid"],gene_id=g,name=m["name"],transcript=m["transcript_id"],
                 CDS_bp=m["cds_bp"],confirmed_bp=m["confirmed_te_bp"],overlap=m["cds_te_fraction"],
                 domain_aa=m["domain_aa"],te_classes=m["overlapping_te_classes"],
                 strong_ref=top["ref"],identity=top["identity"],query_fraction=top["qcov_on_member"],
                 model_cds_coverage=top["model_cds_coverage"],strong_hit_ids=m["strong_hit_ids"],
                 reason=c["reason_code"],protection=c["protected"])
        guards.append(rec)
        key=(float(rec["overlap"]),int(rec["CDS_bp"]))
        if g not in examples or key>examples[g][0]:
            examples[g]=key,rec
    table(out/"guard_transcripts.tsv",guards)
    by_gene=[examples[k][1] for k in sorted(examples)]
    table(out/"guard_genes.tsv",by_gene)
    result=dict(status="PASS",pre_export_splits=len(prior),blocked=sum(r["blocked"] for r in prior),
                retained=sum(r["label"]==SPLIT for r in prior),strong_flagged_guard_genes=len(by_gene),
                strong_flagged_guard_transcripts=len(guards),
                strong_flagged_guard_events=len({r["event_id"] for r in guards}),
                strong_flagged_guard_by_chr=Counter(r["seqid"] for r in by_gene),
                review_by_label=Counter(r["label"] for r in focus),review_by_status=Counter(r["draft_review"] for r in focus))
    check(result["strong_flagged_guard_genes"]==json.loads(Path("genome/summary.json").read_text())["strong_flagged_guard_genes"],
          "nonmatching guard denominator")
    dump(out/"summary.json",result)
    (out/"SHA256SUMS.txt").write_text("".join(digest(p)+"  "+p.name+"\n" for p in sorted(out.iterdir())))
    print(result)


if __name__=="__main__":
    main([Path(s) for s in sys.argv[1:]])
