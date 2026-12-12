"""Optional isolated re-search of unresolved child windows after partitioning."""
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from contextlib import ExitStack
import csv
import json
from pathlib import Path
import shutil
import subprocess

from .common import digest, table
from .projection import options, search_event, validate_library, write_command, write_hits


def eligible(child, inherited):
    """Select on local evidence only. No predictions or transcript data are inputs."""
    return bool(child["te"] and inherited["status"] == "complete"
                and inherited["off_locus"] and not inherited["hits"])


def effective(entry):
    if entry["status"] != "complete":
        return entry["status"]
    if not entry["hits"] and entry["off_locus"]:
        return "off_locus_competition"
    return "complete"


def comparison(scope,old,new,selected,rerun):
    return dict(event_id=old["event_id"],parent_event_id=old["parent_event_id"],scope=scope,
                eligible=selected,reprojected=rerun,old_status=old["status"],
                old_off_locus=old["off_locus"],old_aligned_hits=len(old["hits"]),
                new_status=new["status"],new_off_locus=new["off_locus"],
                new_aligned_hits=len(new["hits"]),queries_seen=new.get("queries_seen"),
                core_result=new.get("core_result","not_run"),core_queries=new.get("core_queries"),
                core_status=new.get("core_status"),effective_status=effective(new),
                projection_scope=new["projection_scope"],capped=new.get("capped",[]),
                core_capped=new.get("core_capped",[]))


def rerun_windows(args,st,scan,query_sha,selected):
    """Execute only the frozen selection. Keep every PAF, including unmapped queries."""
    if not selected:
        return {}
    if not getattr(args,"proteins",None) or not getattr(args,"provenance",None):
        raise ValueError("--reproject requires --proteins and --provenance")
    lib = Path(args.proteins).resolve()
    prov = Path(args.provenance).resolve()
    st.record(lib,prov,prov.parent/"kept_proteins.tsv",prov.parent/"excluded_proteins.tsv")
    ids, verified = validate_library(lib,prov,scan)
    if not query_sha or query_sha != verified["clean_sha256"]:
        raise ValueError("Reprojection requires exactly the verified parent query library")
    table(st.out/"reprojection_provenance.tsv",[verified])
    path = shutil.which(getattr(args,"miniprot",None) or "miniprot")
    if not path:
        raise ValueError("miniprot not found for isolated child reprojection")
    mp = str(Path(path).resolve())
    st.record(mp)
    c,H = st.cfg["miniprot"],st.cfg["homology"]
    slots = getattr(args,"threads",None) or c["threads"]
    options(c,slots)  # enforce the total LSF budget before subdividing
    workers = min(len(selected),max(1,slots//4))
    threads = slots if workers == 1 else slots//workers-1
    cmd = [mp,*options(c,threads)]
    raw = st.out/"raw"
    raw.mkdir()
    stream = st.out/"reprojection_commands.jsonl"
    st.params.update(reprojection_slots=slots,reprojection_workers=workers,
                     miniprot_threads_per_worker=threads,query_count=len(ids),
                     commands_path=stream.name,miniprot_sha256=digest(mp),recheck_empty=True)
    def execute(e):
        # One writer per event prevents concurrent corruption of the argv log.
        log_path = raw/(e["event_id"]+".commands.jsonl")
        with log_path.open("x",encoding="utf8") as log:
            hits,core,aligned,audit = search_event(e,raw,cmd,lib,ids,c,H,log,True)
        return log_path,hits,core,aligned,audit

    updates = {}
    with ExitStack() as stack:
        log = stack.enter_context(stream.open("x",encoding="utf8"))
        ver = cmd+["--version"]
        write_command(log,ver,"version")
        version = subprocess.check_output(ver,text=True).strip()
        if version != c["version"]:
            raise ValueError("Unexpected miniprot version "+version)
        st.params["miniprot_version"] = version
        writers = [csv.writer(stack.enter_context((st.out/name).open("x",encoding="utf8",newline="")),
                              delimiter="\t",lineterminator="\n")
                   for name in ("hits.tsv","projected_exons.tsv","query_segments.tsv")]
        writers[1].writerow(["event_id","hit_id","start0","end0"])
        writers[2].writerow(["event_id","hit_id","transcript_id","ref","query_intervals","residues"])
        header = False
        pool = stack.enter_context(ThreadPoolExecutor(max_workers=workers))
        for i,(log_path,hits,core,aligned,audit) in enumerate(pool.map(execute,selected),1):
            e = selected[i-1]
            eid = e["event_id"]
            if audit["event_id"] != eid or eid in updates:
                raise ValueError("Duplicate or reordered isolated projection")
            log.write(log_path.read_text(encoding="utf8"))
            log.flush()
            for batch in (hits,core):
                if batch and not header:
                    writers[0].writerow(batch[0].keys())
                    header = True
                write_hits(batch,writers)
            updates[eid] = dict(audit,hits=aligned,projection_scope="independent_child_window",
                                parent_event_id=e["parent_event_id"],parent_window_id=e["parent_window_id"])
            print("reprojected",i,len(selected),eid,audit["status"],audit["core_result"],flush=True)
        if not header:
            writers[0].writerow(["event_id","hit_id"])
    if set(updates) != {e["event_id"] for e in selected}:
        raise ValueError("Unaccounted isolated projection")
    if digest(lib) != query_sha or digest(mp) != st.params["miniprot_sha256"]:
        raise ValueError("Projection inputs changed during execution")
    st.params.update(commands_sha256=digest(stream),
                     core_rechecks=sum(r["core_result"]!="not_run" for r in updates.values()),
                     reprojection_states=dict(Counter(effective(r) for r in updates.values())))
    return updates
