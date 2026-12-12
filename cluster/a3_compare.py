"""Postflight only. Compare locked Chr1 predictions and query prior proposed CDS independently."""
from collections import Counter, defaultdict
from contextlib import ExitStack
from pathlib import Path
import argparse
import csv
import os
import shutil
import tomllib

import pysam

from teboundaudit.common import attrs, digest, dump, load, orf, readtsv, table
from teboundaudit.draft import review
from teboundaudit.features import libraries
from teboundaudit.triage import ABSTAIN, CLEAN, SPLIT, TRUNC, SWALLOW, PURE, TRUE
from a3_ownership import ownership
from a3_cohorts import cohorts

csv.field_size_limit(128*1024**2)
LABELS = [CLEAN,SPLIT,TRUNC,SWALLOW,PURE,TRUE,ABSTAIN]


def summarize(rows):
    labels = Counter(r["label"] for r in rows)
    if set(labels)-set(LABELS) or any(r["seqid"]!="Chr1" for r in rows):
        raise ValueError("Invalid input to Chr1 comparison")
    return dict(events=len(rows),labels={k:labels[k] for k in LABELS},
                abstentions=labels[ABSTAIN],abstention_rate=labels[ABSTAIN]/len(rows),
                reasons=Counter(r["reason_code"] for r in rows if r["label"]==ABSTAIN),
                protected=sum(bool(r["protected"]) for r in rows),
                draft_counts=Counter(r.get("draft_review","a2_draft") for r in rows if r["fix_id"]),
                split_subtypes=Counter(r["mechanism_tag"] for r in rows if r["label"]==SPLIT),
                tandem_intact=sum(r["mechanism_tag"]=="tandem_intact" for r in rows),
                transcript_states=Counter(r["transcript_state"] for r in rows))


def prior_drafts(pilot, out, cfg, arms):
    # The four recorded a2 proposals are selected only after A and B have been sealed.
    prior_path = pilot.parent/"check.efwjo3vv/draft_review.tsv"
    if digest(prior_path)!="d5850b6a6a96409b5889d448f1ddc84ab0e135f98823b2ba485aa9c02a76aa2a":
        raise ValueError("Original draft review digest changed")
    old = {r["event_id"]:r for r in readtsv(prior_path) if r["review"]=="HOLD_TE_OVERLAP"}
    proposed = defaultdict(list)
    for line in (pilot/"result/proposed_fixes.gff3").read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        c = line.split("\t")
        if c[2]=="CDS":
            event = attrs(c[-1])["Parent"].removeprefix("review_").removesuffix(".t")
            proposed[event].append([int(c[3])-1,int(c[4])])
    events = [e for e in load(pilot/"scan/scan.json")["events"] if e["event_id"] in old]
    if len(events)!=4 or {g for e in events for g in e["gene_ids"]}!={"Chr1.g"+n for n in ("478","479","887","3586","3866")}:
        raise ValueError("Prior draft cohort mismatch")
    samples, summary = [], []
    with ExitStack() as stack:
        handles = [(s,stack.enter_context(pysam.AlignmentFile(str(path),"rb",require_index=True)),mode)
                   for s,path,mode in libraries("strand/libraries.tsv")]
        for e in sorted(events,key=lambda e:e["start0"]):
            eid = e["event_id"]
            cds = sorted(proposed[eid])
            obj = dict(f=e,models=[dict(cds=t["cds"]) for g in e["genes"] for t in g["transcripts"]],
                       te=e["te"],member_ranges=[[g["a"],g["b"]] for g in e["genes"]])
            hit = dict(cds=cds,motifs=orf(e,cds)["motifs"])
            geom, rows = review(obj,hit,handles,cfg)
            if (len(rows)!=13 or not geom["draft_added_te_bp"] or
                any(geom["draft_"+k]!=int(old[eid][k]) for k in ("added_bp","added_te_bp","lost_bp"))):
                raise ValueError("Incomplete draft evidence")
            samples.extend(rows)
            def vector(k, fn):
                return [fn(v) for v in zip(*(r[k] for r in rows),strict=True)]
            def min_link(r):
                vals = r["novel_reads"]+r["crossing_reads"]
                return min(vals,default=0)
            best = max(rows,key=lambda r:(r["supported"],min_link(r),r["added_bp_at_threshold"],
                                          r["added_covered_bp"],sum(r["novel_reads"]+r["crossing_reads"])))
            item = dict(genes=e["gene_ids"],event_id=eid,seqid=e["seqid"],strand=e["strand"],
                        prior_host=old[eid].get("host"),prior_cds0=cds,**geom)
            for arm in ("A","B"):
                children = [r for r in arms[arm] if r["parent_event_id"]==eid]
                for k in ("event_id","label","reason_code","draft_review"):
                    item[arm+"_"+k] = [r[k] for r in children]
            for k in ("novel_junctions0","novel_motifs","replaced_junctions0","edges0","terminal"):
                item[k] = best[k]
            for k in ("novel_reads","original_reads","crossing_reads"):
                item[k+"_sum"] = vector(k,sum)
                item[k+"_max"] = vector(k,max)
                item["best_"+k] = best[k]
            item.update(best_sample=best["sample"],best_covered_bp=best["added_covered_bp"],
                        best_te_covered_bp=best["te_covered_bp"],best_bp_at_threshold=best["added_bp_at_threshold"],
                        best_te_bp_at_threshold=best["te_bp_at_threshold"],best_limitations=best["limitations"],
                        observed_samples=sum(bool(r["added_covered_bp"]) for r in rows),
                        covered_samples=sum(r["added_covered_bp"]==r["added_bp"] for r in rows),
                        all_novel_supported_samples=sum(bool(r["novel_reads"]) and
                            min(r["novel_reads"])>=cfg["min_unique_reads_per_junction"] for r in rows),
                        all_edges_supported_samples=sum(bool(r["crossing_reads"]) and
                            min(r["crossing_reads"])>=cfg["min_unique_reads_per_junction"] for r in rows))
            summary.append(item)
    table(out/"prior_draft_support.tsv",samples)
    table(out/"prior_drafts.tsv",summary)
    dump(out/"prior_drafts.json",summary)
    return summary


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pilot",type=Path,required=True)
    ap.add_argument("--out",type=Path,required=True)
    args = ap.parse_args()
    pilot, out = args.pilot.resolve(),args.out
    out.mkdir()
    cfg = tomllib.loads(Path("config/defaults.toml").read_text())
    if cfg["overlap"]["pure_cds_fraction"]!=0.80:
        raise ValueError("Pure TE gate changed")
    inputs = {k:load(p/"result/audit.json") for k,p in (("a2",pilot),("A",Path("A")),("B",Path("B")))}
    stats = {k:summarize(v) for k,v in inputs.items()}
    if stats["a2"]["events"]!=1597 or round(stats["a2"]["abstention_rate"]*100,2)!=94.24:
        raise ValueError("Wrong baseline")
    for key in ("labels","reasons"):
        keys = LABELS if key=="labels" else sorted(set().union(*(v[key] for v in stats.values())))
        table(out/(key+".tsv"),[dict(category=k,**{a:v[key].get(k,0) for a,v in stats.items()}) for k in keys])
    transitions = Counter()
    for a,b in zip(inputs["A"],inputs["B"],strict=True):
        for k in ("event_id","parent_event_id","gene_ids","host_ref_ids","projection_ids","domain_ids",
                  "domain_aa","domain_fraction","cds_te_bp","config_sha256"):
            if a[k]!=b[k]:
                raise ValueError("Different evidence in arms "+k+" "+a["event_id"])
        if b["protected"] and (b["label"] in (SWALLOW,PURE) or b["fix_id"]):
            raise ValueError("Protection breach")
        transitions[(a["label"],b["label"])] += 1
    table(out/"transitions.tsv",[dict(A=a,**{b:transitions[a,b] for b in LABELS}) for a in LABELS])
    copy = out/"a2"
    copy.mkdir()
    for p in ("result/audit.tsv","result/proposed_fixes.gff3","../check.efwjo3vv/draft_review.tsv"):
        shutil.copy2(pilot/p,copy)
    print("Reconciling genes",flush=True)
    genes = ownership(pilot,out)
    print("Checking earlier draft geometry",flush=True)
    drafts = prior_drafts(pilot,out,cfg["transcript"],inputs)
    print("Evaluating transcript subsets",flush=True)
    groups = cohorts(pilot,out)
    stats.update(ownership=genes, prior_drafts=drafts,cohorts=groups,domains=load("domains33/summary.json"),
                 strand=load("strand/PARAMETERS.json")["calls"])
    dump(out/"summary.json",stats)
    manifest = {}
    for folder in ["refined","A/evidence","A/result","B/evidence","B/result","domains33"]:
        for row in readtsv(Path(folder)/"INPUT_MANIFEST.tsv"):
            if row["path"] in manifest and row["sha256"]!=manifest[row["path"]]["sha256"]:
                raise ValueError("Input changed "+row["path"])
            manifest[row["path"]] = row
    for p in [pilot/x for x in ("result/audit.json","result/audit.tsv","../check.efwjo3vv/draft_review.tsv",
                                  "result/proposed_fixes.gff3","scan/scan.json","SHA256SUMS.txt")]:
        manifest[str(p)] = dict(path=str(p),bytes=p.stat().st_size,sha256=digest(p))
    table("INPUT_MANIFEST.tsv",[manifest[p] for p in sorted(manifest)])
    dump("PARAMETERS.json",dict(kind="REAL_CHROMOSOME_UNLABELLED",chromosome="Chr1",baseline=str(pilot),
        revision=Path("REVISION").read_text().strip(),post_revision=Path("POST_REVISION").read_text().strip(),
        report_job=os.environ["LSB_JOBID"],stages=list(readtsv("JOBS.tsv")),config=cfg,arms={
            "A":"refined homology + REXdb","B":"same evidence + 13 BAM only, library-specific strand"},
        samples=list(readtsv("strand/libraries.tsv")),drafts="review only, original GFF3 unchanged"))
    for name in ("labels","reasons"):
        print((out/(name+".tsv")).read_text(),flush=True)


if __name__=="__main__":
    main()
