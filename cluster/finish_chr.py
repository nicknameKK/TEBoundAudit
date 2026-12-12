"""Reconcile the completed LSF jobs, raw search traces and chromosome evidence.

Compute-node postflight only. This does not import the classifier, change any
predictions, or measure accuracy on unlabeled real events.
"""
import csv
from collections import Counter
from datetime import datetime
import hashlib
import json
import os
from pathlib import Path
import re
import sys
import tomllib

csv.field_size_limit(128*1024**2)


def read(name):
    with open(name,newline="") as f:
        yield from csv.DictReader(f,delimiter="\t")


def write(name,rows,header=None):
    with open(name,"x",newline="") as f:
        out = csv.DictWriter(f,fieldnames=header or list(rows[0]),delimiter="\t",lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def sha(path):
    with open(path,"rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def load(path):
    return json.loads(Path(path).read_text())


def check(ok, text):
    if not ok:
        raise ValueError(text)


def jobs():
    resources = []
    for j in read("JOBS.tsv"):
        key, jid = j["task"], j["job_id"]
        base = Path("logs")/(key+"."+jid)
        lines = Path(str(base)+".log").read_text().splitlines()
        text = Path(jid+".out").read_text()
        check("Successfully completed." in text and lines[-1].endswith("rc=0") and
              Path(str(base)+".exit").read_text().strip()=="0","failed stage "+key)
        def field(name):
            m = re.search(r"^\s*"+name+r"\s*:\s*([\d.]+)\s+(\w+)",text,re.M)
            if not m:
                return None
            n = float(m[1])
            return n*dict(KB=1/1024,GB=1024).get(m[2],1)
        start, stop = (datetime.fromisoformat(x.split()[1]) for x in [lines[0],lines[-1]])
        resources.append(dict(task=key,job_id=jid,node=lines[0].split("host=")[1].split()[0],
                        slots=int(lines[0].split("slots=")[-1]),start=start.isoformat(),end=stop.isoformat(),
                        wall_s=(stop-start).total_seconds(),lsf_runtime_s=field("Run time"),
                        lsf_turnaround_s=field("Turnaround time"),cpu_s=field("CPU time"),
                        observed_peak_mb=field("Max Memory")))
    write("LSF_RESOURCES.tsv",resources)
    a = [r for r in resources if r["task"] not in ("assets","review")]
    def span(steps):
        return (max(datetime.fromisoformat(r["end"]) for r in steps)-
                min(datetime.fromisoformat(r["start"]) for r in steps)).total_seconds()
    return dict(audit_wall_seconds=span(a),project_wall_seconds=span([r for r in a if r["task"].startswith("part")]),
                audit_cpu_seconds=round(sum(r["cpu_s"] or 0 for r in a),2),
                max_observed_job_memory_mb=max(r["observed_peak_mb"] or 0 for r in a),
                max_slots_per_job=max(r["slots"] for r in a))


def reconcile():
    cfg = tomllib.loads(Path("config/defaults.toml").read_text())
    ids = [e["event_id"] for e in read("scan/events.tsv")]
    check(ids and len(ids)==len(set(ids)),"invalid scan")
    check([r["event_id"] for r in read("result/audit.tsv")]==ids,"scan and audit differ")
    check(Path("result/proposed_fixes.gff3").stat().st_mode & 0o777 == 0o444,"draft permissions")
    shards = load("project/shards.json")["shards"]
    check(len(shards)==int(Path("SHARD_COUNT").read_text()),"part count")
    summary = []
    for i,name in enumerate(shards):
        p = Path("project")/name
        meta = load(p/"PARAMETERS.json")
        check(meta["config_sha256"]==sha("config/defaults.toml") and meta["status"]=="SUCCESS" and
              meta["config"]["miniprot"]["isolate_event_windows"] and
              meta["query_count"]==27307 and meta["shard_count"]==len(shards) and
              meta["shard_index"]==i and meta["options"]["threads"]<=20,"part metadata "+name)
        stream = p/"project_commands.jsonl"
        check(sha(stream)==meta["commands_sha256"],"command digest")
        records = [json.loads(line) for line in stream.read_text().splitlines()]
        main = [r["event_id"] for r in records if r["kind"]=="window"]
        cores = [r["event_id"] for r in records if r["kind"]=="core"]
        windows = list(read(p/"windows.tsv"))
        check(main == ids[i::len(shards)] == [r["event_id"] for r in windows],"window IDs")
        check(cores == [r["event_id"] for r in windows if r["core_result"]!="not_run"],"rechecks")
        check(len(records)==1+len(main)+len(cores) and records[0]["kind"]=="version","trace size")
        check(all(r["argv"][:-2]==records[0]["argv"][:-1] for r in records[1:]),"options changed")
        check(all(r["argv"][-1].endswith("/prep/clean_host.faa") for r in records[1:]),"query source")
        for r in records[1:]:
            fasta = Path(r["argv"][-2])
            stem = r["event_id"] + (".core" if r["kind"]=="core" else "")
            check(fasta.stem==stem and fasta.parent.resolve()==(p/"raw").resolve() and fasta.is_file()
                  and (p/"raw"/(stem+".gff3.gz")).is_file(),"missing isolated window")
        summary.append(dict(shard=name,windows=len(main),core_rechecks=len(cores),
                            complete=sum(r["status"]=="complete" and int(r["queries_seen"])==27307 for r in windows),
                            core_complete=sum(r["core_status"]=="complete" and r["core_queries"]=="27307" for r in windows),
                            mapped_hits=sum(int(r["total_hits"]) for r in windows),
                            overlapping_hits=sum(int(r["aligned_hits"]) for r in windows),
                            sha256=meta["commands_sha256"]))
    write("SHARDS.tsv",summary)
    events = {r["event_id"]:r for r in read("review/events.tsv")}
    check(set(events)==set(ids),"review mismatch")
    models = list(read("review/models.tsv"))
    high = [m for m in models if m["high_te"]=="true"]
    both = [m for m in high if m["domain_gate"]=="true"]
    def annotate(m):
        event = events[m["event_id"]]
        return dict(m,**{k:event[k] for k in ("n_genes","label","reason","protected","core_result")})
    extra = ["n_genes","label","reason","protected","core_result"]
    write("review_high_cds_te.tsv",[annotate(m) for m in high],list(models[0])+extra)
    flags = []
    by_id = {m["transcript_id"]:m for m in models}
    for d in read("evidence/domains.tsv"):
        if (d["i_evalue"]!="." and float(d["i_evalue"])<=cfg["overlap"]["domain_i_evalue_max"] and
             (d["status"]!="accepted" or re.search("-(?:CHD|HEL[12])$",d["domain"]))):
            flags.append(dict(annotate(by_id[d["transcript_id"]]),domain=d["domain"],
                              eval=d["i_evalue"],status=d["status"],start_aa=d["start_aa"],end_aa=d["end_aa"]))
    write("review_auxiliary.tsv",flags,list(models[0])+extra+["domain","eval","status","start_aa","end_aa"])
    bridges = [r for r in events.values() if r.get("bridge_selected")=="true"]
    write("review_bridges.tsv",bridges,list(next(iter(events.values()))))
    return dict(projection={k:sum(x[k] for x in summary) for k in list(summary[0])[1:-1]},
                high_te_models=len(high),high_te_with_domain=len(both),
                high_te_domain_by_disposition=Counter(annotate(m)["reason"] for m in both),
                high_te_domain_in_clusters=sum(int(annotate(m)["n_genes"])>1 for m in both),
                high_te_domain_strong_host=sum(int(m["strong_host_hits"])>0 for m in both),
                confirmed_domains=sum(int(m["domain_aa"])>0 for m in models),
                domain_gate_models=sum(m["domain_gate"]=="true" for m in models),
                selected_bridge_events=len(bridges),
                selected_bridge_geometry=sum(r["geometry_ok"]=="true" for r in bridges),
                selected_bridge_disposition=Counter(r["reason"] for r in bridges),
                any_pair=sum(r.get("pair_ref",".")!="." for r in events.values()))


def main():
    if not os.environ.get("LSB_JOBID"):
        raise SystemExit("Use the LSF postflight")
    info = dict(source=Path("REVISION").read_text().strip(),argv=sys.argv,kind="READ_ONLY_UNLABELED_PILOT",
                reference_sequence=Path("SEQID").read_text().strip(),postflight_job=os.environ["LSB_JOBID"],
                config_sha256=sha("config/defaults.toml"),runtime=jobs(),**reconcile())
    refs = {}
    for f in (list(Path(".").glob("*/INPUT_MANIFEST.tsv"))+list(Path("project").glob("*/INPUT_MANIFEST.tsv"))):
        if f.parent.name in ("assets","qualification"):
            continue
        for entry in read(f):
            fname = Path(entry["path"]).resolve()
            if not fname.is_relative_to(Path.cwd()):
                refs[str(fname)] = {k:entry[k] for k in ("path","bytes","sha256")}
    for key,r in refs.items():
        check(sha(key)==r["sha256"],"input changed during audit "+key)
    write("INPUT_MANIFEST.tsv",list(refs.values()))
    Path("PARAMETERS.json").write_text(json.dumps(info,indent=2)+"\n")
    print(json.dumps(info),flush=True)


if __name__ == "__main__":
    main()
