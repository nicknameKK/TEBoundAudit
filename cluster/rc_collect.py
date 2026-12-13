"""Assemble the portable rc1 review tree with complete raw-file indexes."""
import csv
import hashlib
import json
from pathlib import Path
import re
import shutil
import sys

from p3a_portable import digest, load, check, portable_files, verify, local, records, write
from rc_topics import CONFIG, CHROMS, HOST, TE, REF

csv.field_size_limit(64<<20)
CFG=digest(CONFIG)
OUT=Path("review")
ROOT=Path("/gss1/home/radishlab6014/workstation/TEBoundAudit/runs")
SUMS="SHA256SUMS.txt"


def copy(src,dst):
    src=Path(src)
    p=OUT/dst
    check(src.is_file() and not src.is_symlink() and not p.exists() and ".." not in p.parts,"bad path "+str(p))
    p.parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(src,p)
    check(digest(src)==digest(p),"checksum in transit "+str(p))
    if p.name=="proposed_fixes.gff3":
        p.chmod(0o444)


def tree(src,dst):
    src=Path(src)
    check(not src.is_symlink() and not (OUT/dst).exists(),"bad tree "+str(src))
    for p in sorted(src.rglob("*")):
        check(not p.is_symlink(),"unexpected link "+str(p))
        if p.is_file():
            copy(p,Path(dst)/p.relative_to(src))


def stage(folder,dst):
    hashes=verify(folder)
    files={p.relative_to(folder).as_posix() for p in folder.rglob("*") if p.is_file()}
    check(files==set(hashes)|{SUMS},"stage inventory mismatch "+str(folder))
    if "PARAMETERS.json" in hashes:
        meta=load(folder/"PARAMETERS.json")
        check(meta["status"]=="SUCCESS" and meta["config_sha256"]==CFG,"stage lock "+str(folder))
    else:
        check(load(folder/"summary.json")["status"]=="PASS","check failed "+str(folder))
    copy(folder/SUMS,dst/"SOURCE_SHA256SUMS.txt")
    for key,h in hashes.items():
        p=Path(key)
        if len(p.parts)==1 and (key in ("PARAMETERS.json","summary.json") or
                                p.suffix in (".tsv",".log",".jsonl",".gff3",".domtblout")):
            copy(folder/key,dst/key)
            check(digest(OUT/dst/key)==h,"changed original output "+key)


def metadata(run,group,*files):
    for name in ("REVISION","FROZEN.sha256","RUN_IDS",*files):
        copy(run/name,Path(group)/name)


def joblog(run):
    logs=list(run.glob("[0-9]*.out"))
    check(len(logs)==1,"job log ambiguous "+str(run))
    log=logs[0]
    text=log.read_text(errors="replace")
    check("Successfully completed" in text,"not successful "+str(run))
    for p in (log,log.with_suffix(".err")):
        copy(p,"logs/"+p.name)
    def number(label):
        m=re.search(label+r"\s*:\s*([\d.]+)",text)
        return m[1].rstrip(".") if m else "."
    return dict(run=run.name,job=log.stem,wall_s=number("Run time"),cpu_s=number("CPU time"),
                peak_MB=number("Max Memory"),revision=(run/"REVISION").read_text().strip())


def main(run):
    verify(run,"PASS.sha256")
    targets=[ROOT/name for name in (run/"RUN_IDS").read_text().splitlines()]
    chrs=targets[:5]
    gate,nau,counter=targets[5:]
    OUT.mkdir()
    resources=[]
    for target in [*targets,run]:
        check(digest(target/"FROZEN.sha256")==digest(Path("FROZEN.sha256")),"frozen snapshot mismatch")
        resources.append(joblog(target))
    diag=ROOT/"rcreview.Y66BgNzq"
    verify(diag,"PASS.sha256")
    verify(diag/"diagnostics")
    check(digest(diag/"FROZEN.sha256")==digest(Path("FROZEN.sha256")) and
          (diag/"RUN_IDS").read_text().splitlines()==[r.name for r in chrs],"diagnostics sources")
    resources.append(joblog(diag))
    tree(diag/"diagnostics","diagnostics")
    metadata(diag,"checks/diagnostics","PASS.sha256")
    write(OUT/"resources.tsv",resources[0].keys(),resources)
    metadata(run,"merge","PASS.sha256")
    tree(run/"logs","merge/logs")
    for item in ("genome","panel","details","raw_checks"):
        verify(run/item)
        if item!="raw_checks":
            tree(run/item,item)
    copy(run/"raw_checks/by_chromosome.tsv","raw_summary.tsv")
    for seq,target in zip(CHROMS,chrs,strict=True):
        group=Path("Chr"+seq)
        for name in ("FULL_PASS.sha256","AUDIT_COMPLETE.sha256"):
            verify(target,name)
        verify(target,"INPUT_LOCK.sha256",external=True)
        metadata(target,group,"FULL_PASS.sha256","AUDIT_COMPLETE.sha256","INPUT_LOCK.sha256","STAGES.tsv")
        work=target/"work"
        tree(target/"logs",group/"logs")
        copy(work/"project/shards.json",group/"project/shards.json")
        pieces=load(work/"project/shards.json")["shards"]
        for key in ("scan","domains",*("project/"+k for k in pieces),"refined","A/evidence","A/result","topics","timing"):
            stage(work/key,group/key)
        for file in (run/"raw_checks"/group).iterdir():
            copy(file,group/file.name)
        print("verified",seq,flush=True)
    for target in (gate,nau,counter):
        verify(target,"PASS.sha256")
    for target,key in ((nau,"nau"),(counter,"census")):
        verify(target/key)
        tree(target/key,key)
        metadata(target,"checks/"+key,"PASS.sha256")
    metadata(gate,"gate","PASS.sha256","tests.log","regress.log","edta_qc.log")
    verify(gate/"genome_qc")
    tree(gate/"genome_qc","edta/review/genome_qc")
    source=ROOT/"p3edta.Z2HJ8QiP"
    edta=source/"Col-0.EDTA.TEanno.gff3"
    check(digest(edta)==TE and digest(source/"genome/Col-0.fa")==REF,"wrong EDTA source")
    copy(edta,"edta/"+edta.name)
    copy(source/"review/genome/PARAMETERS.json","edta/EDTA_PARAMETERS.json")
    copy(source/"review/genome/edta.log","edta/edta.log")
    host=ROOT/"p3host.cfsv8CkM"/"host"
    verify(host)
    check(digest(host/"clean_host_naurg.faa")==HOST,"host library")
    for p in host.iterdir():
        if p.name not in ("naurg_for_screen.faa","domestication_review.faa"):
            copy(p,"host/"+("SOURCE_SHA256SUMS.txt" if p.name==SUMS else p.name))
    regression=gate/"regression"
    verify(regression)
    for p in regression.iterdir():
        dest=Path("gate/regression")/p.name
        if p.is_file():
            copy(p,dest.with_name("SOURCE_SHA256SUMS.txt") if p.name==SUMS else dest)
        else:
            for item in p.iterdir():
                if item.is_file():
                    copy(item,dest/item.name)
                elif item.name in ("score","result"):
                    tree(item,dest/item.name)
                else:
                    for key in (SUMS,"PARAMETERS.json","INPUT_MANIFEST.tsv","project_commands.jsonl"):
                        if (item/key).is_file():
                            copy(item/key,dest/item.name/("SOURCE_SHA256SUMS.txt" if key==SUMS else key))
    for key in ("config","src","tests","benchmarks"):
        tree(key,key)
    for key in ("pyproject.toml","README.md","FROZEN.sha256","docs/AUDIT_SCHEMA.tsv","docs/PHASE3B_RESULTS.md"):
        copy(key,key)
    copy("docs/PHASE3B_RESULTS.md","REPORT.md")
    copy("REVISION","SEAL_REVISION")
    for pattern in ("rc_*","submit_rc.sh","p3a_portable.py","chr_domains.py"):
        for file in Path("cluster").glob(pattern):
            copy(file,file)
    files=portable_files(OUT)
    (OUT/SUMS).write_text("".join(digest(files[p])+"  "+p+"\n" for p in sorted(files)))
    print("review files",len(files),flush=True)


if __name__=="__main__":
    main(Path(sys.argv[1]).resolve(strict=True))
