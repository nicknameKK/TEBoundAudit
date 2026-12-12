"""Build a compact, independently replayable evidence directory on a compute node."""
from collections import Counter
from datetime import datetime
import hashlib
import json
from pathlib import Path
import re
import shutil
import sys
from teboundaudit.common import digest, readtsv, table, load, dump

run,post,pilot,out = [Path(p).resolve(strict=True) for p in sys.argv[1:]]
seqs = ["Chr"+str(i) for i in range(1,10)]


def require(ok,msg):
    if not ok:
        raise ValueError(msg)


def copy(p,rel=None):
    if not p.is_file():
        raise FileNotFoundError(p)
    dest = out/(rel or p.relative_to(run))
    dest.parent.mkdir(parents=True,exist_ok=True)
    require(not dest.is_file() or digest(dest)==digest(p),f"Bundle name collision {p}")
    if not dest.is_file():
        shutil.copy2(p,dest)


def tree(folder,rel=None):
    for p in sorted(folder.rglob("*")):
        if p.is_file():
            copy(p,None if rel is None else Path(rel)/p.relative_to(folder))


def resources():
    records, stages = [],[]
    tasks = [j for j in readtsv(run/"JOBS.tsv") if j["task"]!="seal"]
    last = {j["task"]:j["job_id"] for j in tasks}
    require({*seqs,"regression","report","recount"} <= last.keys(),"Incomplete job tracking")
    for j in tasks:
        task,jid = j["task"],j["job_id"]
        p = run/"logs"/(task+"."+jid+".log")
        copy(p)
        lines = p.read_text().splitlines()
        stdout = run/(jid+".out")
        copy(stdout)
        if (run/(jid+".err")).is_file():
            copy(run/(jid+".err"))
        status = p.with_suffix(".exit")
        if status.is_file():
            copy(status)
        text = stdout.read_text()
        start = lines[0]
        end = next(line for line in reversed(lines) if line.startswith("finish "))
        t0,t1 = (datetime.fromisoformat(x.split()[1]) for x in (start,end))
        success = "Successfully completed." in text and end.endswith("rc=0")
        if last[task]==jid:
            require(success and status.read_text().strip()=="0","Unsuccessful job "+jid)
        def field(name):
            hit = re.search(r"^\s*"+name+r"\s*:\s*([\d.]+)\s+(\w+)",text,re.M)
            if not hit:
                return None
            return float(hit[1])*dict(KB=1/1024,GB=1024).get(hit[2],1)
        slots = int(start.split("slots=")[-1])
        require(slots<=20 and "queue <normal>" in text,"Unexpected queue or slots "+jid)
        records.append(dict(task=task,job_id=jid,successful=success,final_attempt=last[task]==jid,
                            node=start.split("host=")[1].split()[0],slots=slots,start=t0.isoformat(),end=t1.isoformat(),
                            wall_s=(t1-t0).total_seconds(),lsf_runtime_s=field("Run time"),
                            lsf_turnaround_s=field("Turnaround time"),cpu_s=field("CPU time"),
                            observed_peak_mb=field("Max Memory"),completion=end,
                            error=next((line for line in lines if "unbound variable" in line),None)))
        marks = [line.split() for line in lines if line.startswith("stage ")]
        for i,(_,ts,stage) in enumerate(marks):
            right=datetime.fromisoformat(marks[i+1][1]) if i+1<len(marks) else t1
            stages.append(dict(task=task,job_id=jid,stage=stage,start=ts,end=right.isoformat(),
                               wall_s=(right-datetime.fromisoformat(ts)).total_seconds()))
    table(out/"LSF_RESOURCES.tsv",records)
    table(out/"STAGES.tsv",stages)


def sources():
    for rel in ("config","src","benchmarks","docs","strand","genome","regression"):
        tree(run/rel)
    for rel in ("cluster","tests"):
        tree(post/rel,rel)
    for p in run.glob("cluster/a5*"):
        require(digest(p)==digest(out/"cluster"/p.name),"Driver drift "+p.name)
    for p in run.glob("cluster/submit_a5*"):
        if digest(p)!=digest(out/"cluster"/p.name):
            # The second snapshot was materialized before the login-side quoting fix.
            require(p.name=="submit_a5_chr.sh" and
                    digest(p)=="9f0557cb11ff98224b50458649062ebe23721cb2efd78879856b1a1e96b9680c" and
                    digest(out/"cluster"/p.name)=="b5293683b2578fe5df0088c28defe674f2a53b2bf66a34f33c571c0279535d22",
                    "Unrecognized submission script change "+p.name)
            (out/"SUBMISSION_NOTE.md").write_text(
                "# 作业提交记录\n\n登录节点实际提交使用 0f7038c 的 cluster/submit_a5_chr.sh。"
                "runner_v2 保存前一次生成的快照及原摘要。其登录提交脚本因引号错误未提交作业。"
                "二者的计算节点脚本和配对核验程序逐字节一致，分类源文件另由 FROZEN.sha256 锁定。\n")
    for name in ("a5_chr.lsf","a5_check.py","submit_a5_chr.sh"):
        copy(run/"cluster"/name,Path("runner_v2/cluster")/name)
    copy(run/"RUNNER_V2.sha256","runner_v2/RUNNER_V2.sha256")
    copy(run/"RUNNER_V2_REVISION","runner_v2/RUNNER_V2_REVISION")
    if (run/"runner_v1").exists():
        tree(run/"runner_v1")
    for rel in ("REVISION","FROZEN.sha256","JOBS.tsv","INPUT_LOCK.sha256","prior_bam.tsv","prior_revision",
                "tests.log","pyproject.toml"):
        copy(run/rel)
    for glob in ("full.*.log","*.target","gene_census.*.tsv"):
        for p in run.glob(glob):
            copy(p)
    copy(post/"REVISION","POST_REVISION")
    copy(run/"README.md","README_FROZEN.md")
    (out/"POST.sha256").write_text((post/"POST.sha256").read_text().replace("  REVISION\n","  POST_REVISION\n"))
    # Exact original freeze plus the postprocessing suite. FROZEN covers only tests run at release.
    report = load(run/"genome/summary.json")
    require(report["observed_genes"]==54221 and report["unique_gene_ownership"] and report["same_A_B_events"],
            "Raw gene count or audit ownership mismatch")
    require(load(run/"genome/recount/summary.json")["discrepancies"]==0,"Recount mismatch")
    require(load(run/"regression/summary.json")["status"]=="PASS","Regression gate failed")


def collect():
    files = []
    external = {}
    raw,inventory = [],[]
    for seq in seqs:
        folder=run/seq
        require((folder/"SUCCESS").exists(),"Incomplete chromosome "+seq)
        copy(folder/"CHECK.json")
        if seq=="Chr1":
            copy(folder/"reused_paths.txt")
            copy(folder/"parent_shards.json")
        for kind in ("scan","domains","refined","A/evidence","B/evidence","A/result","B/result"):
            stage=folder/kind
            sums=stage/"SHA256SUMS.txt"
            checks = {r.split("  ",1)[1].removeprefix("./"):r.split("  ",1)[0]
                      for r in sums.read_text().splitlines()}
            copy(sums,Path("provenance")/seq/kind/"FULL_STAGE.sha256")
            for name,h in checks.items():
                src=stage/name
                if name.startswith("raw/"):
                    continue
                small = (name in ("INPUT_MANIFEST.tsv","PARAMETERS.json","run.log") or
                         kind.endswith("result") and name!="audit.json" or
                         kind.endswith("evidence") and name.endswith(".tsv") or
                         kind=="refined" and name.endswith((".tsv",".jsonl")) or
                         kind=="domains" and name.endswith((".tsv",".domtblout")) or
                         kind=="scan" and name.endswith(("events.tsv","rejected_models.tsv","excluded.tsv")))
                if small:
                    require(digest(src)==h,"Stale file "+str(src))
                    copy(src)
                files.append(dict(path=str(src),bytes=src.stat().st_size,sha256=h,in_bundle=small))
            for r in readtsv(stage/"INPUT_MANIFEST.tsv"):
                path=Path(r["path"])
                if not path.is_relative_to(run):
                    require(external.setdefault(path,r)==r,"Conflicting input hashes "+str(path))
        project=(pilot if seq=="Chr1" else folder)/"project"
        shards=load(project/"shards.json")["shards"]
        copy(project/"shards.json",Path("provenance")/seq/"project/shards.json")
        kind_count=Counter()
        for sub in [project/name for name in shards]+[folder/"refined"]:
            part="child" if sub.name=="refined" else "parent"
            stage=Path("provenance")/seq/"project"/sub.name
            if part=="parent":
                for item in ("PARAMETERS.json","INPUT_MANIFEST.tsv","project_commands.jsonl","windows.tsv","SHA256SUMS.txt"):
                    copy(sub/item,stage/item)
                if (project/(sub.name+".stdout")).is_file():
                    copy(project/(sub.name+".stdout"))
            expect={}
            for line in (sub/"SHA256SUMS.txt").read_text().splitlines():
                h,rel=line.split("  ",1)
                if rel.endswith(".gff3.gz"):
                    expect[(sub/rel).resolve()]=h
            actual=set((sub/"raw").glob("*.gff3.gz"))
            require(actual==expect.keys() and not any((sub/"raw").glob("*.gff3")),"Raw inventory mismatch "+str(sub))
            for p,h in sorted(expect.items()):
                require(digest(p)==h,"Compressed PAF digest mismatch "+str(p))
                core=".core." in p.name
                kind_count[part+("_core" if core else "_windows")]+=1
                raw.append(dict(seqid=seq,part=part,core=core,event_id=p.name.split(".")[0],
                                path=str(p),bytes=p.stat().st_size,sha256=h))
        with (folder/"scan/events.tsv").open() as f:
            n=sum(1 for _ in f)-1
        params=load(folder/"refined/PARAMETERS.json")
        require(kind_count["parent_windows"]==n and kind_count["child_windows"]==params["reprojected_windows"],
                "Missing parent or child projection "+seq)
        inventory.append(dict(seqid=seq,**{k:kind_count[k] for k in
                    ("parent_windows","parent_core","child_windows","child_core")},total=sum(kind_count.values()),
                    protein_queries_per_window=27307,source="verified_a4" if seq=="Chr1" else "new_a5"))
        print(seq,"compressed PAFs verified",sum(kind_count.values()),flush=True)
    table(out/"RAW_PROJECTIONS.tsv",raw)
    table(out/"PROJECTION_COUNTS.tsv",inventory)
    table(out/"INPUT_MANIFEST.tsv",[external[p] for p in sorted(external)])
    table(out/"STAGE_FILES.tsv",files)
    (out/"RAW_PROJECTIONS.sha256").write_text("".join(r["sha256"]+"  "+r["path"]+"\n" for r in raw))


sources()
resources()
collect()
