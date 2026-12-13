"""Expand EDTA QC by chromosome and recheck every raw Chr4 PAF query on the compute node."""
from collections import Counter, defaultdict
from pathlib import Path
import json
import sys

from p3a_checkpilot import Pilot, COUNT, indexed, rows, save, sha, load, check
from p3a_recheck import Union, attributes, edta


def mapping(gen, out):
    by_class = {}
    for r in rows(gen/"review/genome_qc/classes.tsv"):
        by_class[r["raw_class"]] = r
    coords = defaultdict(list)
    qc, _ = edta(gen)
    with (gen/"Col-0.EDTA.TEanno.gff3").open() as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            fields = line.rstrip().split("\t")
            name = attributes(fields[8])["Classification"]
            coords[fields[0],name].append((int(fields[3])-1, int(fields[4])))
    data = []
    for (seq,name), spans in sorted(coords.items()):
        r = by_class[name]
        data.append(dict(seqid=seq, classification=name, a6_class=r["a6_class"],
                         state=r["state"], rows=len(spans), summed_bp=sum(b-a for a,b in spans),
                         union_bp=Union(spans).bp))
    for name, r in by_class.items():
        for k in ("rows","union_bp"):
            check(sum(d[k] for d in data if d["classification"]==name)==int(r[k]), name+" "+k)
    save(out/"edta_by_seqid_class.tsv",data)
    return [d for d in data if d["seqid"]=="4"]


def full_check(work, host, out):
    checker = Pilot(work,None,host)
    checker.host_ids()
    times = {(r["stage"],r["event_id"],r["kind"]):r for r in rows(work/"timing/windows.tsv")}
    check(len(times)==sum(1 for _ in rows(work/"timing/windows.tsv")),"duplicate resource rows")
    for source in ("scan","refined"):
        scan = work/source/"scan.json"
        events = {e["event_id"]:e for e in load(scan)["events"]}
        parts = (["project/"+k for k in load(work/"project/shards.json")["shards"]]
                 if source=="scan" else ["refined"])
        for i,stage in enumerate(parts):
            batch = dict(list(events.items())[i::len(parts)])
            checker.projections(work/stage,stage,batch,sha(scan))
            print("checked",stage,len(checker.searches),flush=True)
    for s in checker.searches:
        t = times.pop((s["stage"],s["event_id"],s["window"]))
        check(t["raw_path"]==s["raw_path"],"timing mismatch")
        s.update(sha256=t["sha256"],wall_s=t["wall_s"],peak_rss_GB=t["peak_rss_GB"])
    check(not times,"unexamined raw projections")
    save(out/"raw_queries.tsv",checker.searches)
    return dict(windows=len(checker.searches),query_window_pairs=COUNT*len(checker.searches),
                max_records_per_query=max(r["max_records_per_query"] for r in checker.searches),
                **{k:sum(r[k] for r in checker.searches) for k in ("missing","unexpected","capped")})


def cases(work, out):
    audit = indexed(work/"A/result/audit.tsv")
    focus = {"PURE_TE_MISANNOTATED_AS_GENE","MASKING_TRUNCATED_GENE","TE_SPLIT_GENE","TE_SWALLOWED_EXON"}
    def key(r):
        return r["reason_code"] if r["reason_code"]!="." else r["label"]
    def eligible(r):
        return r["label"] in focus or r["reason_code"] in {"te_domestication_conflict","isoform_conflict"}
    chosen = sorted(filter(eligible, audit.values()),key=lambda r:(key(r),int(r["start0"]),r["event_id"]))
    cols = ("gene_ids strand cds_te_fraction domain_ids domain_aa host_ref_ids aa_identity "
            "member_query_coverage single_projection_bridge recovered_aa draft_added_bp draft_lost_bp "
            "draft_review protected fix_id event_id").split()
    save(out/"focus.tsv",[dict(category=key(r),start1=int(r["start0"])+1,end1=r["end0"],
                               **{k:r[k] for k in cols}) for r in chosen])
    return dict(focus=Counter(key(r) for r in chosen),
                projection_status=Counter(r["projection_status"] for r in audit.values()),
                unresolved_status=Counter(r["projection_status"] for r in audit.values()
                                          if r["reason_code"]=="projection_unresolved"))


if __name__=="__main__":
    gen, host, work = [Path(p).resolve(strict=True) for p in sys.argv[1:]]
    out = Path("details")
    out.mkdir()
    report = dict(chr4_classes=mapping(gen,out),**cases(work,out))
    report["raw"] = full_check(work,host,out)
    report.update(status="PASS",work=str(work),edta=str(gen),host=str(host))
    (out/"summary.json").write_text(json.dumps(report,indent=2)+"\n")
    (out/"SHA256SUMS.txt").write_text("".join(sha(p)+"  "+p.name+"\n" for p in sorted(out.iterdir())))
    print(report["raw"])
