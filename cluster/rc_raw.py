"""Recheck native query rosters for every isolated parent, child and core search."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
import gzip
import json
from pathlib import Path
import sys

from p3a_portable import check, digest, load, records, projections, verify, write
from rc_topics import HOST, CONFIG, CHROMS

csv.field_size_limit(64<<20)


def roster(host):
    file=host/"clean_host_naurg.faa"
    check(digest(file)==HOST,"NAU-RG library mismatch")
    ids={r["protein_id"].encode() for r in records(host/"kept_proteins.tsv")}
    with file.open("rb") as f:
        names=[line[1:].split()[0] for line in f if line.startswith(b">")]
    check(len(ids)==len(names)==53625 and ids==set(names),"NAU-RG query roster")
    return ids


def inspect(entry):
    work,host,seq=entry
    work,host=Path(work),Path(host)
    ids=roster(host)
    out=Path("raw_checks")/("Chr"+seq)
    out.mkdir()
    stages={}
    attempts=[]
    panels=load(work/"project/shards.json")["shards"]
    scan={}
    for stage in [*("project/"+part for part in panels),"refined"]:
        folder=work/stage
        stages[stage]=verify(folder)
        meta=load(folder/"PARAMETERS.json")
        check(meta["status"]=="SUCCESS" and meta["config_sha256"]==digest(CONFIG),"projection stage lock")
        if stage==("project/"+panels[0]) or stage=="refined":
            target=folder/"scan.json" if stage=="refined" else work/"scan/scan.json"
            scan={r["event_id"]:r for r in load(target)["events"]}
            target_hash=digest(target)
        proj=load(folder/"project.json")
        check(proj["query_sha256"]==HOST and proj["scan_sha256"]==target_hash,"different search input")
        for event in proj["events"]:
            if stage=="refined" and event["projection_scope"]=="inherited_parent_window":
                continue
            eid=event["event_id"]
            window=scan[eid]
            for core in (False,True):
                if core and event["core_result"]=="not_run":
                    continue
                basename=eid+(".core" if core else "")
                prefix=folder/"raw"/basename
                dna=window["dna"]
                if core:
                    dna=dna[window["start0"]-window["offset"]:window["end0"]-window["offset"]]
                check(Path(str(prefix)+".fa").read_text().splitlines()==[">"+eid,dna],"wrong isolated target "+eid)
                path=Path(str(prefix)+".gff3.gz")
                count=Counter()
                mapped=0
                with gzip.open(path,"rb") as f:
                    for line in f:
                        if not line.startswith(b"##PAF\t"):
                            continue
                        fields=line.split(b"\t",7)
                        count[fields[1]]+=1
                        if fields[5]!=b"*":
                            check(fields[6]==eid.encode(),"wrong PAF target "+eid)
                            mapped+=1
                missing=len(ids-count.keys())
                extra=len(count.keys()-ids)
                capped=sum(x>=30 for x in count.values())
                status=event["core_status" if core else "status"]
                check(not (extra or missing) and len(count)==event["core_queries" if core else "queries_seen"]
                      and mapped==event["core_hits" if core else "total_hits"]
                      and status==("capped" if capped else "complete"),"query or hit mismatch "+eid)
                attempts.append(dict(seqid=seq,stage=stage,event_id=eid,kind="core" if core else "padded",
                                 target_bp=len(dna),queries=len(count),missing=missing,unexpected=extra,
                                 capped_queries=capped,max_records=max(count.values()),mapped=mapped,status=status))
        print(seq,stage,len(attempts),flush=True)
    result=projections(work,out,stages)
    check(result["raw_projections"]==len(attempts),"query attempts")
    write(out/"raw_query_checks.tsv",attempts[0].keys(),attempts)
    result.update(seqid=seq,queries_per_window=len(ids),query_window_pairs=len(attempts)*len(ids),
                  max_records=max(r["max_records"] for r in attempts),
                  missing_queries=sum(r["missing"] for r in attempts),
                  unexpected_queries=sum(r["unexpected"] for r in attempts),
                  capped_queries=sum(r["capped_queries"] for r in attempts),
                  capped_windows=sum(r["status"]=="capped" for r in attempts))
    return result


if __name__=="__main__":
    host=sys.argv[1]
    out=Path("raw_checks")
    out.mkdir()
    with ProcessPoolExecutor(max_workers=5) as pool:
        stats=list(pool.map(inspect,[(w,host,s) for w,s in zip(sys.argv[2:],CHROMS,strict=True)]))
    write(out/"by_chromosome.tsv",stats[0].keys(),stats)
    (out/"SHA256SUMS.txt").write_text("".join(digest(p)+"  "+str(p.relative_to(out))+"\n"
                                             for p in sorted(out.rglob("*")) if p.is_file()))
