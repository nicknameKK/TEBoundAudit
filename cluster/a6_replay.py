"""Replay only B triage on the frozen Phase 2C evidence in an LSF snapshot.

Usage: python -u cluster/a6_replay.py RUN PRIOR REVIEW
The pinned review manifest authenticates the full stage manifests as well
as STAGE_FILES.tsv. No executable code is loaded from PRIOR or REVIEW.
"""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from datetime import datetime
import hashlib
import json
import os
from pathlib import Path
import re
import socket
import subprocess
import sys
import time
import tomllib


REVIEW_SHA = "e11bb0e6640b0afac720c11242ed036f9e3c336b03cf564d5330673c94272592"
A5_CFG = "7d33eeac32ee4a504e0c0ef779507025341167d5d4259ff78fadb65b0d5a77e6"
A6_CFG = "f488a7f6f1601375c662f6d9ee5e3cce03574b92dd7c8d2a15cf04581ddc002d"
CHROMS = tuple(f"Chr{i}" for i in range(1,10))
CONFIG = "config/defaults.toml"
SCHEMA = "docs/AUDIT_SCHEMA.tsv"
LIBRARIES = "strand/libraries.tsv"
SUMS = "SHA256SUMS.txt"
DOMAINS = ("viridiplantae.domtblout","tir.domtblout")
REQUIRED = {"domains":set(DOMAINS),
            "refined":{"project.json","scan.json","PARAMETERS.json","INPUT_MANIFEST.tsv"},
            "B/evidence":{"evidence.json","INPUT_MANIFEST.tsv","PARAMETERS.json","sample_support.tsv"},
            "B/result":{"audit.tsv","audit.json","proposed_fixes.gff3","draft_support.tsv",
                        "PARAMETERS.json","INPUT_MANIFEST.tsv"}}


def require(ok,msg):
    if not ok:
        raise ValueError(msg)


def now():
    return datetime.now().astimezone().isoformat(timespec="milliseconds")


def sha(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def stamp(p):
    st = p.stat()
    return st.st_size,st.st_mtime_ns,st.st_ctime_ns,st.st_dev,st.st_ino


def save(path,rows):
    rows = list(rows)
    if not rows:
        return
    fields = list(dict.fromkeys(k for r in rows for k in r))
    with path.open("x",encoding="utf8",newline="") as f:
        w = csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(fields)
        for r in rows:
            w.writerow([json.dumps(v,separators=(",",":")) if isinstance(v,(list,dict,bool)) else v
                        for v in (r.get(k,".") for k in fields)])


def dump(path,data):
    with path.open("x",encoding="utf8") as f:
        json.dump(data,f,indent=2,default=str)
        f.write("\n")


def read(p):
    with p.open(encoding="utf8",newline="") as f:
        yield from csv.DictReader(f,delimiter="\t")


def index(p):
    out = {}
    for r in read(p):
        path = Path(r["path"])
        require(path.is_absolute() and path not in out and re.fullmatch("[0-9a-f]{64}",r["sha256"]),
                "invalid manifest entry "+str(path))
        out[path] = r
    return out


def checksums(p):
    out = {}
    for line in p.read_text(encoding="utf8").splitlines():
        h,name = line.split("  ",1)
        name = name.removeprefix("./")
        rel = Path(name)
        require(re.fullmatch("[0-9a-f]{64}",h) and rel.parts and not rel.is_absolute()
                and ".." not in rel.parts and str(rel)==name and name not in out,
                "invalid checksum line in "+str(p))
        out[name] = h
    require(out,"empty checksum file "+str(p))
    return out


def measure(item):
    p,expected,size,source = item
    require(p.is_file() and p.resolve(strict=True)==p,"missing or redirected input "+str(p))
    before = stamp(p)
    value = sha(p)
    ok = (stamp(p)==before and (expected is None or value==expected)
          and (size is None or before[0]==int(size)))
    return p,before,dict(path=str(p),bytes=before[0],sha256=value,mtime_ns=before[1],ctime_ns=before[2],
                         expected_sha256=expected or ".",expected_bytes=size if size is not None else ".",
                         source=source,status="MATCH" if ok and expected else "RECORDED" if ok else "FAILED")


class Replay:
    def __init__(self,run,prior,review,slots):
        self.run,self.prior,self.review = run,prior,review
        self.out = run/"replay"
        self.out.mkdir()
        self.io,self.workers = min(4,slots),min(3,slots)
        self.files,self.stamps = {},{}
        self.stages,self.commands,self.libraries = [],[],[]
        self.stats = dict(status="FAILED",job_id=os.environ["LSB_JOBID"],started=now(),
                          review_sha256=REVIEW_SHA,chromosomes=list(CHROMS),triage_workers=self.workers,
                          hash_workers=self.io,projection_runs=0,evidence_runs=0)

    def verify(self,items):
        items = list(items)
        paths = {p for p,*_ in items}
        require(len(items)==len(paths) and not paths.intersection(self.files),"duplicate hash request")
        with ThreadPoolExecutor(max_workers=self.io) as pool:
            for p,signature,r in pool.map(measure,items):
                self.files[p],self.stamps[p] = r,signature
                require(r["status"]!="FAILED","checksum, size or stability mismatch "+str(p))

    def check_stable(self):
        for path,sig in self.stamps.items():
            require(stamp(path)==sig,"input changed since verification "+str(path))

    def verify_sources(self):
        review,prior,run = self.review,self.prior,self.run
        self.verify([(review/SUMS,REVIEW_SHA,None,"review_anchor")])
        lock = checksums(review/SUMS)
        self.verify((review/name,h,None,"review_manifest") for name,h in lock.items())
        self.stats["review_files"] = len(lock)
        print("review verified",len(lock),flush=True)
        require(lock[CONFIG]==A5_CFG and {"STAGE_FILES.tsv","INPUT_MANIFEST.tsv"}<=lock.keys(),
                "review metadata mismatch")
        inventory = index(review/"STAGE_FILES.tsv")
        plan = [(prior/n,lock[n],None,"a5_review_copy") for n in
                (LIBRARIES,CONFIG,SCHEMA,"genome/B/audit.tsv","genome/B/proposed_fixes.gff3")]
        plan.append((run/CONFIG,A6_CFG,None,"a6_config_pin"))
        runtime = [Path(__file__).resolve(),run/SCHEMA,*sorted((run/"src/teboundaudit").glob("*.py"))]
        plan.extend((p,None,None,"a6_runtime") for p in runtime)
        for seq in CHROMS:
            for stage,required in REQUIRED.items():
                base = prior/seq/stage
                manifest = f"provenance/{seq}/{stage}/FULL_STAGE.sha256"
                plan.append((base/SUMS,lock[manifest],None,"a5_full_stage_manifest"))
                hashes = checksums(review/manifest)
                require(required <= hashes.keys(),"stage files missing "+str(base))
                selected = required if stage=="refined" else set(hashes)
                if stage.startswith("B/"):
                    actual = {str(p.relative_to(base)) for p in base.rglob("*") if p.is_file()}
                    require(actual==selected|{SUMS},"unexpected old B stage contents "+str(base))
                for name in sorted(selected):
                    p = base/name
                    r = inventory[p]
                    require(r["sha256"]==hashes[name],"stage inventory mismatch "+str(p))
                    if r["in_bundle"]=="true":
                        require(lock[str(p.relative_to(prior))]==hashes[name],"bundle copy mismatch "+str(p))
                    plan.append((p,hashes[name],int(r["bytes"]),"a5_stage_files_and_full_stage"))
                self.stages.append(dict(seqid=seq,stage=stage,manifest=str(base/SUMS),
                                        manifest_sha256=lock[manifest],files_checked=len(selected),
                                        scope=sorted(selected) if stage=="refined" else "all"))
        self.verify(plan)
        a5 = tomllib.loads((prior/CONFIG).read_text())
        a6 = tomllib.loads((run/CONFIG).read_text())
        require(a6["transcript"].pop("original_splice_veto",None) is True and a6==a5,
                "configuration drift outside original_splice_veto")
        print("verified original results, evidence, domain tables and refined inputs",flush=True)

    def verify_libraries(self):
        prior = self.prior
        external = index(self.review/"INPUT_MANIFEST.tsv")
        samples = list(read(prior/LIBRARIES))
        modes = {s["sample"]:s["library_strand"] for s in samples}
        require(len(modes)==len(samples)==13 and list(modes.values()).count("fr-firststrand")==12
                and modes.get("RG_Leaf")=="unstranded","unexpected library roster")
        paths,plan = set(),[]
        for sample in samples:
            bam = Path(sample["bam"])
            bai = Path(str(bam)+".bai")
            require(bam.suffix==".bam" and bam not in paths,"duplicate or invalid BAM")
            for p in (bam,bai):
                r = external[p]
                paths.add(p)
                plan.append((p,r["sha256"],int(r["bytes"]),"review_external_and_nine_B_manifests"))
            self.libraries.append(dict(**sample,bai=str(bai),bam_sha256=external[bam]["sha256"],
                                       bai_sha256=external[bai]["sha256"]))
        require(len({r["bam_sha256"] for r in self.libraries})==13,"repeated BAM content")
        # All BAMs and indexes are read in full exactly once, before any CLI launch.
        self.verify(plan)
        for seq in CHROMS:
            base = prior/seq
            evidence = base/"B/evidence"
            domains = {base/"domains"/n for n in DOMAINS}
            common = {prior/LIBRARIES,prior/CONFIG}
            refined = {base/"refined"/n for n in ("project.json","scan.json","PARAMETERS.json",SUMS)}
            source = {evidence/n for n in ("evidence.json","PARAMETERS.json",SUMS)}
            self.verify_manifest(evidence,common|paths|domains|refined)
            self.verify_manifest(base/"B/result",common|source|{prior/SCHEMA})
            params = json.loads((evidence/"PARAMETERS.json").read_text())
            data = params["evidence_files"]
            require(params["status"]=="SUCCESS" and params["config_sha256"]==A5_CFG
                    and params["library_strand"]==modes and not data["sj"] and not data["full"]
                    and data["bam"]==[s["sample"]+"="+s["bam"] for s in samples]
                    and {(base/p).resolve() for p in data["domains"]}==domains,
                    "unexpected evidence inputs "+seq)
        self.stats.update(bams=13,indexes=13,bam_and_index_bytes=sum(self.files[p]["bytes"] for p in paths),
                          bam_hash_passes=1,old_B_manifests=18,domain_tables=18,refined_projects=9)
        print("13 BAM and BAI verified against review and all B evidence manifests",flush=True)

    def verify_manifest(self,folder,expected):
        actual = index(folder/"INPUT_MANIFEST.tsv")
        require(set(actual)==expected,f"input roster drift {folder}: {set(actual)^expected}")
        for p,r in actual.items():
            verified = self.files[p]
            require(verified["sha256"]==r["sha256"] and verified["bytes"]==int(r["bytes"]),
                    "input reference differs "+str(p))

    def triage(self,cmd):
        env = dict(os.environ,PYTHONNOUSERSITE="1",PYTHONDONTWRITEBYTECODE="1",PYTHONHASHSEED="0",
                   PYTHONPATH=str(self.run/"src"),OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",
                   MKL_NUM_THREADS="1")
        cmd.update(start=now(),status="STARTED")
        t0 = time.monotonic()
        with (self.out/cmd["log"]).open("xb") as log:
            with subprocess.Popen(cmd["argv"],cwd=self.run,env=env,stdin=subprocess.DEVNULL,
                                  stdout=log,stderr=subprocess.STDOUT) as proc:
                # wait4 binds resource accounting to this exact child even when
                # three chromosome processes finish in a different order.
                _,status,usage = os.wait4(proc.pid,0)
                proc.returncode = os.waitstatus_to_exitcode(status)
                cmd.update(pid=proc.pid,exit_code=proc.returncode,end=now(),wall_s=time.monotonic()-t0,
                           user_s=usage.ru_utime,system_s=usage.ru_stime,peak_rss_kib=usage.ru_maxrss,
                           status="SUCCESS" if proc.returncode==0 else "FAILED")
        print(cmd["seqid"],cmd["status"],cmd["exit_code"],"wall_s",round(cmd["wall_s"],2),flush=True)

    def execute(self):
        start = time.monotonic()
        self.verify_sources()
        self.verify_libraries()
        self.check_stable()
        self.stats["verification_s"] = time.monotonic()-start
        for seq in CHROMS:
            dest = self.run/seq/"B/result"
            require(dest.resolve()==dest and not dest.exists(),"unsafe or existing output "+str(dest))
            argv = [sys.executable,"-u","-m","teboundaudit","triage",
                    "--config",str(self.run/CONFIG),"--libraries",str(self.prior/LIBRARIES),
                    "--evidence",str(self.prior/seq/"B/evidence"),"--out",str(dest)]
            self.commands.append(dict(seqid=seq,argv=argv,log=seq+".log",status="PENDING"))
        dump(self.out/"plan.json",[r["argv"] for r in self.commands])
        t0 = time.monotonic()
        with ThreadPoolExecutor(max_workers=self.workers) as pool:
            list(pool.map(self.triage,self.commands))
        self.stats["triage_wall_s"] = time.monotonic()-t0
        self.check_stable()
        require(all(c["status"]=="SUCCESS" for c in self.commands),"triage failed, see replay logs")
        for cmd in self.commands:
            seq = cmd["seqid"]
            dest = self.run/seq/"B/result"
            files = checksums(dest/SUMS)
            require(REQUIRED["B/result"]<=files.keys() and all(sha(dest/n)==h for n,h in files.items()),
                    "new result verification failed "+seq)
            params = json.loads((dest/"PARAMETERS.json").read_text())
            require(params["status"]=="SUCCESS" and params["config_sha256"]==A6_CFG
                    and (dest/"proposed_fixes.gff3").stat().st_mode & 0o777 == 0o444,
                    "invalid result state or GFF permissions "+seq)
            self.verify_manifest(dest,{self.run/CONFIG,self.run/SCHEMA,self.prior/LIBRARIES}|
                                 {self.prior/seq/"B/evidence"/n for n in ("evidence.json","PARAMETERS.json",SUMS)})
            cmd.update(result_manifest_sha256=sha(dest/SUMS),audit_sha256=files["audit.tsv"],
                       fixes_sha256=files["proposed_fixes.gff3"])
        self.check_stable()
        self.stats.update(status="PASS",inputs_unchanged=True,verified_results=len(self.commands))

    def finish(self):
        save(self.out/"INPUT_MANIFEST.tsv",[self.files[p] for p in sorted(self.files)])
        save(self.out/"stages.tsv",self.stages)
        save(self.out/"libraries.tsv",self.libraries)
        save(self.out/"commands.tsv",self.commands)
        self.stats.update(finished=now(),verified_input_paths=len(self.files),
                          input_bytes=sum(r["bytes"] for r in self.files.values()))
        dump(self.out/"summary.json",self.stats)
        text = "".join(f"{sha(p)}  {p.name}\n" for p in sorted(self.out.iterdir()) if p.is_file())
        (self.out/SUMS).write_text(text,encoding="utf8")
        print(json.dumps(self.stats),flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("run","prior","review"):
        parser.add_argument(key,type=Path)
    args = parser.parse_args()
    run,prior,review = (p.resolve(strict=True) for p in (args.run,args.prior,args.review))
    slots = int(os.getenv("LSB_DJOB_NUMPROC","0"))
    require(os.getenv("LSB_JOBID") and slots>0 and run==Path.cwd() and
            all(not run.is_relative_to(p) and not p.is_relative_to(run) for p in (prior,review))
            and prior!=review,"expected separate RUN, PRIOR and REVIEW directories inside an LSF job")
    job = Replay(run,prior,review,slots)
    dump(job.out/"PARAMETERS.json",dict(argv=sys.argv,host=socket.gethostname(),run=run,prior=prior,review=review,
         python=sys.executable,job_id=os.environ["LSB_JOBID"],slots=slots,hash_workers=job.io,
         triage_workers=job.workers,review_sha256=REVIEW_SHA,a5_config_sha256=A5_CFG,a6_config_sha256=A6_CFG))
    try:
        job.execute()
    except Exception as exc:
        job.stats["error"] = repr(exc)
        raise
    finally:
        job.finish()


if __name__=="__main__":
    main()
