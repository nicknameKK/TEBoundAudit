"""Extract unmodified miniprot v0.18 per-process resource records."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import re
from statistics import median

METRIC = re.compile(r"Real time:\s*([\d.]+) sec;\s*CPU:\s*([\d.]+) sec;\s*Peak RSS:\s*([\d.]+) GB")
def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def rows(p):
    with p.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))


def save(p,data):
    with p.open("x",encoding="utf8",newline="") as f:
        w = csv.DictWriter(f,fieldnames=list(data[0]),delimiter="\t",lineterminator="\n")
        w.writeheader()
        w.writerows(data)


def main(work):
    out=work/"timing"
    out.mkdir()
    parts=json.loads((work/"project/shards.json").read_text())["shards"]
    attempts=[]
    stages=[]
    event_ids={r["event_id"] for r in rows(work/"scan/events.tsv")}
    nominal=Counter()
    for part in [*("project/"+n for n in parts),"refined"]:
        d=work/part
        p=json.loads((d/"PARAMETERS.json").read_text())
        stages.append(dict(stage=part,started=p["started"],ended=p["ended"],wall_s=p["ended"]-p["started"]))
        for path in sorted((d/"raw").glob("*.gff3.gz")):
            stem=path.name.removesuffix(".gff3.gz")
            core=stem.endswith(".core")
            eid=stem.removesuffix(".core")
            log=path.with_name(stem+".log")
            hits=METRIC.findall(log.read_text(errors="replace"))
            if len(hits)!=1 or path.with_suffix("").exists():
                raise ValueError("ambiguous time record or uncompressed projection "+str(path))
            wall,cpu,rss=map(float,hits[0])
            if part!="refined" and not core:
                nominal[eid]+=1
            attempts.append(dict(stage=part,event_id=eid,kind="core" if core else "padded",
                                 wall_s=wall,cpu_s=cpu,peak_rss_GB=rss,
                                 raw_path=str(path),bytes=path.stat().st_size,sha256=sha(path),log_sha256=sha(log)))
    if nominal!=Counter(event_ids):
        raise ValueError("timing does not cover each parent once")
    save(out/"windows.tsv",attempts)
    save(out/"stages.tsv",stages)
    stats={}
    for k,group in [("parent",[r for r in attempts if r["stage"]!="refined"]),
                    ("child",[r for r in attempts if r["stage"]=="refined"])]:
        windows=[r for r in group if r["kind"]=="padded"]
        stats[k]=dict(n=len(windows),core_rechecks=len(group)-len(windows),
                      total_process_seconds=sum(r["wall_s"] for r in group),
                      median_padded_seconds=median(r["wall_s"] for r in windows) if windows else None,
                      peak_process_rss_GB=max((r["peak_rss_GB"] for r in group),default=None))
    audit=rows(work/"A/result/audit.tsv")
    txs=rows(work/"A/result/transcript_decisions.tsv")
    candidates={r["event_id"] for r in audit}
    genes={g for r in audit for g in json.loads(r["gene_ids"])}
    reps={g:set() for g in genes}
    for r in txs:
        if r["event_id"] not in candidates:
            raise ValueError("unowned transcript")
        reps[r["gene_id"]].add(r["transcript_id"])
    if any(not ts for ts in reps.values()):
        raise ValueError("missing transcript decisions")
    multi={g for g,t in reps.items() if len(t)>1}
    stats.update(formal_events=len(audit),formal_genes=len(genes),multi_isoform_genes=len(multi),
                 multi_isoform_events=sum(bool(set(json.loads(r["gene_ids"]))&multi) for r in audit),
                 isoform_conflicts=sum(r["reason_code"]=="isoform_conflict" for r in audit),
                 child_reruns_per_parent=stats["child"]["n"]/len(event_ids),
                 status="PASS")
    (out/"summary.json").write_text(json.dumps(stats,indent=2)+"\n")
    print(json.dumps(stats))
    (out/"SHA256SUMS.txt").write_text("".join(sha(p)+"  "+p.name+"\n" for p in sorted(out.iterdir())))


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("work",type=Path)
    main(cli.parse_args().work.resolve(strict=True))
