"""Independent checks on paired inputs, per-library conflicts and candidate review."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import os
from pathlib import Path
import tomllib

csv.field_size_limit(64<<20)
OUT = Path("validation")
POS = "GENUINE_TE_EXONIZATION"
UP = "RNA_SUPPORTED_RECOVERY"
AMB = "AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE"


def read(p):
    with Path(p).open(encoding="utf8",newline="") as f:
        yield from csv.DictReader(f,delimiter="\t")


def save(p, rows):
    rows = list(rows)
    with Path(p).open("x",encoding="utf8",newline="") as f:
        w = csv.writer(f,delimiter="\t",lineterminator="\n")
        fields = list(dict.fromkeys(k for r in rows for k in r))
        w.writerow(fields or ["event_id"])
        for r in rows:
            w.writerow([r[k] if isinstance(r.get(k),str) else json.dumps(r.get(k),separators=(",",":"))
                        for k in fields])


def load(p):
    return json.loads(Path(p).read_text(encoding="utf8"))


def sha(p):
    with Path(p).open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def manifest(prior):
    sources = {}
    for stage in ("refined","A/evidence","A/result","B/evidence","B/result"):
        for row in read(Path(stage)/"INPUT_MANIFEST.tsv"):
            name = row["path"]
            if name in sources:
                require(row["sha256"]==sources[name]["sha256"],"inconsistent input "+name)
            sources[name]=row
    def files(prefix):
        return {r["path"]:r["sha256"] for r in read(prefix/"B/evidence/INPUT_MANIFEST.tsv")
                if r["path"].endswith((".bam",".bai",".domtblout"))}
    old,new = files(prior),files(Path("."))
    require(new==old and len(new)==28,"changed BAM, BAI or HMM inputs")
    require(sha(prior/"strand/libraries.tsv")==sha("strand/libraries.tsv"),"different libraries")
    for path in (prior/"SHA256SUMS.txt",prior/"B/evidence/INPUT_MANIFEST.tsv",
                 prior/"B/result/audit.tsv",prior/"A/result/audit.tsv"):
        sources[str(path)] = dict(path=str(path),bytes=path.stat().st_size,sha256=sha(path))
    save("INPUT_MANIFEST.tsv",[sources[k] for k in sorted(sources)])
    for arm in ("A","B"):
        cfg=load(arm+"/evidence/PARAMETERS.json")
        for name in ("sj","full"):
            require(not cfg["evidence_files"][name], "unexpected extra transcript evidence")
        require(len(cfg["evidence_files"]["bam"])==(13 if arm=="B" else 0),"BAM roster")
        require(Path(arm+"/result/proposed_fixes.gff3").stat().st_mode & 0o777==0o444,"draft permissions")


def inspect_drafts(audit, modes, cfg):
    approved, conflicts, supported = defaultdict(set),defaultdict(set),[]
    rows = defaultdict(list)
    for r in read("B/result/draft_support.tsv"):
        e,s = r["event_id"],r["sample"]
        calls = audit[e]
        novel=json.loads(r["novel_reads"])
        check = [bool(novel),all(x=="GT-AG" for x in json.loads(r["novel_motifs"])),
                 min(novel,default=0)>=3, min(json.loads(r["crossing_reads"]),default=3)>=3,
                 int(r["added_bp_at_threshold"])==int(r["added_bp"]),
                 max(json.loads(r["original_reads"]),default=0)<3,r["terminal"]=="false"]
        third = []
        for detail in json.loads(r["third_junctions"]):
            n,c = detail["alt_reads"],detail["canonical_reads"]
            veto = detail["scope"]=="third" and n>=3 and (not c or 10*n>=n+c)
            require(veto==detail["conflict"],"third junction threshold mismatch")
            if veto:
                third.append([detail["start0"],detail["end0"],n,c])
        ok = all(check) and not third
        require((r["supported"]=="true")==ok,"inconsistent recovery "+e+" "+s)
        require(modes[s]==r["library_strand"],"incorrect mode "+s)
        if calls["recovery_candidate"]:
            idx = calls["rna_sample_order"].index(s)
            require(calls["draft_support_reads"][idx]==novel,"different draft pre/post junction counts "+e+" "+s)
        if ok:
            approved[e].add(s)
        if third:
            conflicts[e].add(s)
        rows[e].append(dict(sample=s,passed=ok,passed_before_ratio=all(check),third=third,novel=novel,
                            replaced=json.loads(r["original_reads"]),cross=json.loads(r["crossing_reads"]),
                            added=int(r["added_bp"]),depth3=int(r["added_bp_at_threshold"]),
                            reasons=json.loads(r["limitations"])))
    for e,ev in rows.items():
        call = audit[e]
        require(set(call["draft_rna_samples"])==approved[e],"incomplete sample listing")
        require(set(call["third_conflict_samples"])==conflicts[e],"different draft conflicts "+e)
        if call["draft_added_te_bp"] and call["recovery_candidate"]:
            require(call["draft_review"]==(UP if approved[e] else "HOLD_TE_OVERLAP"),"incorrect review "+e)
        best = max(ev,key=lambda v:(v["passed"],v["passed_before_ratio"],v["depth3"],
                       min(v["novel"]+v["cross"],default=0),sum(v["novel"]+v["cross"])))
        supported.append(dict(genes=call["gene_ids"],label=call["label"],reason=call["reason_code"],
             review=call["draft_review"],exported=bool(call["fix_id"]),samples_before_ratio=sum(x["passed_before_ratio"] for x in ev),
             passing=len(approved[e]),stranded=sum(modes[s]!="unstranded" for s in approved[e]),
             conflicts=sorted(conflicts[e]),lost_to_third=[r for r in ev if r["passed_before_ratio"] and r["third"]],
             example=best,flags=call["evidence_flags"],event_id=e))
    save(OUT/"recovery.tsv",supported)
    return supported


def check_splices(audit):
    counts,events=Counter(),defaultdict(set)
    details=[]
    selected = {e for e,row in audit.items() if row["recovery_candidate"] or row["label"]==POS or
        any(g in {"Chr1.g"+str(n) for n in (231,1385,2159,1544,2033,3193)} for g in row["gene_ids"])}
    for r in read("B/evidence/junctions.tsv"):
        e = r["event_id"]
        if r["kind"]=="draft_support":
            require([int(r["start0"]),int(r["end0"])] in audit[e]["draft_novel_introns0"] and
                    r["conflict"]=="false","draft junction counted as clash")
            continue
        if r["kind"] not in ("alternative","remote_alternative"):
            continue
        alt,can = int(r["alt_reads"]),int(r["canonical_reads"])
        require(alt>0 and abs(float(r["alt_ratio"])-alt/(alt+can))<1e-12,"bad fraction "+e)
        remote = r["scope"]=="remote"
        bypass = r["bypasses_locus"]=="true"
        require(not bypass or remote,"non-local junction used as conflict")
        large = alt>=3 and (can==0 or 10*alt>=can+alt)
        require((r["conflict"]=="true")== (not remote and large),"wrong clash "+e)
        why = ("remote" if remote else "below_absolute" if alt<3 else
               "below_relative" if not large else "conflict")
        key = r["scope"]+"_"+why
        if remote and alt>=3:
            key="remote_at_least_three"
        if bypass:
            key = "bypasses_locus_three_or_more" if alt>=3 else "bypasses_locus_fewer_than_three"
        counts[key]+=1
        events[key].add(e)
        if e in selected and alt>=3:
            details.append(dict(genes=audit[e]["gene_ids"],sample=r["sample"],kind=r["scope"],
                          interval0=[int(r["start0"]),int(r["end0"])],alt=alt,canonical=can,
                          ratio=round(alt/(alt+can),6),decision=why,bypasses_locus=bypass,transcript=r["transcript_id"],event_id=e))
    save(OUT/"selected_alternatives.tsv",details)
    return {k:dict(sample_transcript_junctions=n,events=len(events[k])) for k,n in sorted(counts.items())}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prior",required=True,type=Path)
    prior = ap.parse_args().prior
    cfg = tomllib.loads(Path("config/defaults.toml").read_text())
    require(cfg["transcript"]["min_alt_junction_ratio"]==0.1 and
            cfg["transcript"]["min_unique_reads_per_junction"]==3 and
            cfg["overlap"]["pure_cds_fraction"]==0.80, "threshold change")
    OUT.mkdir()
    manifest(prior)
    modes = {r["sample"]:r["library_strand"] for r in read("strand/libraries.tsv")}
    calls = {k:{r["event_id"]:r for r in load(k+"/result/audit.json")} for k in ("A","B")}
    a,b = calls["A"],calls["B"]
    old = {k:{r["event_id"]:r for r in load(prior/k/"result/audit.json")} for k in ("A","B")}
    searched = {r["event_id"] for r in read("refined/reprojection.tsv") if r["reprojected"]=="true"}
    aliases = set()
    for e,r in b.items():
        for k in ("projection_ids","host_ref_ids","domain_ids","domain_aa","cds_te_bp","recovery_candidate","config_sha256"):
            require(r[k]==a[e][k],"arms differ "+e+" "+k)
        if e not in searched:
            for k in ("label","reason_code","projection_ids","domain_aa"):
                require(old["A"][e][k]==a[e][k],"unexpected A change outside reprojected set "+e+" "+k)
        if r["label"]==POS or r["draft_review"]==UP:
            names=r["support_samples"]
            require(bool(names) and [modes[s] for s in names]==r["support_modes"],"support attribution")
            only=all(modes[s]=="unstranded" for s in names)
            if only:
                aliases.add(e)
            require(("unstranded_only_support" in r["evidence_flags"])==only, "mode flag "+e)
        else:
            require("unstranded_only_support" not in r["evidence_flags"],"unrelated flag")
        require(not (r["protected"] and r["fix_id"]),"protected proposal")
    stats=dict(verified_inputs="13 BAM + 13 BAI + 2 domtblout",same_reference_evidence=True,
               checked_events=len(b),reused=len(b)-len(searched),unstranded_only=sorted(b[e]["gene_ids"] for e in aliases),
               before={k:dict(n=len(x),excluded=Counter(v["reason_code"] for e,v in x.items() if e not in b),
                               excluded_nonabstained=sum(v["label"]!=AMB for e,v in x.items() if e not in b)) for k,x in old.items()})
    stats["alternatives"]=check_splices(b)
    stats["drafts"]=inspect_drafts(b,modes,cfg)
    stats["focal_genes"]=[]
    candidates = [r for r in b.values() if r["label"]==POS or
                  set(r["gene_ids"]) & {"Chr1.g"+str(n) for n in (231,1385,2159,1544,2033,3193)}]
    samples = defaultdict(list)
    for r in read("B/evidence/sample_support.tsv"):
        samples[r["event_id"]].append(r)
    for r in sorted(candidates,key=lambda v:v["start0"]):
        ev = samples[r["event_id"]]
        best = max(ev,key=lambda s:(s["state"]=="supported",s["library_strand"]!="unstranded",int(s["overlapping_fragments"])))
        stats["focal_genes"].append(dict(genes=r["gene_ids"],a3=old["B"][r["event_id"]]["label"],
              label=r["label"],reason=r["reason_code"],TE_bp=sum(r["cds_te_bp"]),samples=r["support_samples"],
              stranded=sum(m!="unstranded" for m in r["support_modes"]),flags=r["evidence_flags"],
              sample=best["sample"],te=best["te_junction_reads"],internal=best["internal_crossing_reads"],
              terminal=best["terminal_crossing_reads"],host=best["host_covered_bp"]+"/"+best["host_bp"]))
    save(OUT/"positive_and_focal.tsv",stats["focal_genes"])
    (OUT/"diagnostics.json").write_text(json.dumps(stats,indent=2)+"\n")
    (OUT/"SHA256SUMS.txt").write_text("".join(sha(p)+"  "+p.name+"\n" for p in sorted(OUT.iterdir())))
    params=dict(kind="CHR1_UNLABELLED_PAIRED_AUDIT",prior=str(prior),config=cfg,
                revision=Path("REVISION").read_text().strip(),report_revision=Path("POST_REVISION").read_text().strip(),
                report_job=os.environ["LSB_JOBID"],jobs=list(read("JOBS.tsv")),modes=modes,
                scope="Only local repeat-positive or uncertain windows after refinement, shared IDs in both versions",
                draft_mode="0444",SJ_used=False)
    Path("PARAMETERS.json").write_text(json.dumps(params,indent=2)+"\n")
    print("Independently verified",len(b),"events",len(stats["drafts"]),"drafts",flush=True)


if __name__=="__main__":
    main()
