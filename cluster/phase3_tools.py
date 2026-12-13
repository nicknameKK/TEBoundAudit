"""Bounded, offline Phase 3 installation check. Run on LSF in liftoff_lb.

Only local version/help and database metadata commands are allowed. No
sequence argument is passed to a program. No index or configuration builder
is invoked. A working help command does not certify an annotation pipeline.
"""
import argparse
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import resource
import shutil
import signal
import socket
import subprocess
import sys
import time


HOME = Path("/gss1/home/radishlab6014")
USER = HOME/"anaconda3/envs"
APP = Path("/gss1/App_dir")
SHARED = APP/"anaconda3/envs"
STANDALONE = APP/"RepeatMasker"
PREFIXES = (SHARED/"EDTA",USER/"LTR_retriever",SHARED/"edta",USER/"xk",STANDALONE,
            SHARED/"repeatmasker",SHARED/"repeatmodeler",SHARED/"ltr_retriever",
            SHARED/"Maker",USER/"liftoff_lb")
TOOLS = {"EDTA":("EDTA.pl","EDTA","edta"),"RepeatMasker":("RepeatMasker","repeatmasker"),
         "TEsorter":("TEsorter","tesorter")}
DEPS = {
    "EDTA":"perl python3|python blastn blastx makeblastdb RepeatMasker TEsorter gt "
           "ltr_finder|LTR_FINDER_parallel LTR_retriever mdust trf java",
    "RepeatMasker":"perl trf rmblastn|cross_match|nhmmer",
    "TEsorter":"python3|python hmmsearch hmmscan",
}
OTHER = {
    "EDTA":"RepeatModeler BuildDatabase HelitronScanner TIR-Learner|TIR-Learner.py "
           "AnnosINE|AnnoSINE.py grf cd-hit-est bedtools samtools Rscript muscle mafft "
           "blastp tblastn hmmsearch hmmscan",
    "RepeatMasker":"rmblastn makeblastdb cross_match nhmmer hmmsearch famdb.py python3|python",
    "TEsorter":"blastp makeblastdb hmmpress hmmstat",
}
VERSIONS = {"perl":["-v"],"python":["--version"],"python3":["--version"],"gt":["-version"],
            "blastn":["-version"],"rmblastn":["-version"],"java":["-version"],
            "blastx":["-version"],"makeblastdb":["-version"],"nhmmer":["-h"],
            "hmmsearch":["-h"],"hmmscan":["-h"]}
PLANT = re.compile(r"viridiplantae|streptophyta|embryophyta|angiosperm|eudicot|magnoliopsida|"
                   r"brassic|arabidopsis|thaliana|oryza|zea[_ .]mays|rice|maize|plant|"
                   r"rapa|grasses|rosids|poaceae|glycine.max|triticum|solanum|gossypium",re.I)
PINNED = {"REXdb_protein_database_viridiplantae_v4.0.hmm":
          "361533077184f805066b89787ab56590cbcb380c00759c3f826564c00888247f",
          "REXdb_v3_TIR.hmm":"88fe86310a91c21c053f8e9b947df2975f86e4344be0deb66dd6f0edd5d85b72"}
SUMMARY = ("tool","prefix","installation","executable","resolved_path","sha256","conda_version",
           "launch","version","version_source","exit_code","evidence","key_missing_on_path",
           "key_probe_failed","plant_dna_candidates","plant_hmm_candidates","famdb_files","scope")


class Budget(Exception):
    pass


def alarm(*_):
    raise Budget


def digest(p):
    with p.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def save(path,rows,columns):
    with path.open("x",encoding="utf8",newline="") as f:
        w = csv.writer(f,delimiter="\t",lineterminator="\n")
        w.writerow(columns)
        for row in rows:
            w.writerow([json.dumps(x,separators=(",",":")) if isinstance(x,(list,dict)) else x
                        for x in (row.get(c,".") for c in columns)])


def limits():
    resource.setrlimit(resource.RLIMIT_FSIZE,(512<<10,512<<10))
    resource.setrlimit(resource.RLIMIT_CORE,(0,0))


def bindir(prefix):
    return prefix if prefix==STANDALONE else prefix/"bin"


def package(prefix,name):
    for f in sorted((prefix/"conda-meta").glob(name.lower()+"-*.json")):
        try:
            data = json.loads(f.read_text())
            if data["name"].lower()==name.lower():
                return data["version"],str(f)
        except (KeyError,OSError,ValueError):
            continue
    return ".","."


class Probe:
    def __init__(self,out):
        self.out = out
        self.logs = out/"tool_evidence"
        self.logs.mkdir()
        self.scratch = self.logs/"scratch"
        self.scratch.mkdir()
        self.start = time.monotonic()
        self.commands,self.summary,self.deps,self.libs,self.errors = [],[],[],[],[]
        self.fingerprints,self.checks = {},{}
        self.famdb = []
        self.status = "COMPLETE"

    def fingerprint(self,p):
        real = p.resolve()
        if real not in self.fingerprints:
            size = real.stat().st_size
            self.fingerprints[real] = digest(real) if size <= 32<<20 else "."
        return self.fingerprints[real]

    def run(self,prefix,argv,why,timeout=4):
        """Child environment isolates the target bin from the calling Conda env."""
        if time.monotonic()-self.start>80:
            raise Budget
        env = dict(PATH=f"{bindir(prefix)}:/usr/bin:/bin",LC_ALL="C",LANG="C",
                   HOME=str(self.scratch),TMPDIR=str(self.scratch),XDG_CACHE_HOME=str(self.scratch),
                   MPLCONFIGDIR=str(self.scratch),PYTHONDONTWRITEBYTECODE="1",PYTHONNOUSERSITE="1",
                   OMP_NUM_THREADS="1",OPENBLAS_NUM_THREADS="1",MKL_NUM_THREADS="1",
                   BLAST_USAGE_REPORT="false",CONDA_OFFLINE="true",PERL_USE_UNSAFE_INC="0")
        if prefix!=STANDALONE:
            env.update(CONDA_PREFIX=str(prefix),CONDA_DEFAULT_ENV=prefix.name)
        log = self.logs/f"{len(self.commands)+1:03d}.txt"
        args = list(map(str,argv))
        rec = dict(purpose=why,prefix=str(prefix),argv=args,timeout_s=timeout,log=log.name)
        self.commands.append(rec)
        before = time.monotonic()
        rc = "INTERRUPTED"
        with log.open("xb") as stream:
            try:
                proc = subprocess.Popen(args,cwd=self.scratch,env=env,stdin=subprocess.DEVNULL,
                                        stdout=stream,stderr=subprocess.STDOUT,start_new_session=True,
                                        preexec_fn=limits)
                try:
                    rc = proc.wait(timeout=timeout)
                except subprocess.TimeoutExpired:
                    rc = "TIMEOUT"
                finally:
                    if proc.poll() is None:
                        try:
                            os.killpg(proc.pid,signal.SIGKILL)
                        except ProcessLookupError:
                            pass
                        proc.wait(timeout=2)
            except (OSError,subprocess.SubprocessError) as exc:
                rc = "START_ERROR"
                stream.write(str(exc).encode())
            finally:
                rec.update(exit_code=rc,elapsed_s=round(time.monotonic()-before,3))
        return rc,log.read_text(errors="replace"),log.name

    def launch(self,prefix,tool,path):
        version,meta = package(prefix,tool)
        row = dict(tool=tool,prefix=str(prefix),installation="standalone" if prefix==STANDALONE
                   else "conda" if (prefix/"conda-meta").is_dir() else "directory",
                   executable=str(path),resolved_path=str(path.resolve()),sha256=self.fingerprint(path),
                   conda_version=version,package_record=meta,scope="startup_and_local_metadata_only")
        self.summary.append(row)
        if not os.access(path,os.X_OK):
            row["launch"] = "NOT_EXECUTABLE"
            return
        flags = {"EDTA":["--help"],"RepeatMasker":["-version","-help"],
                 "TEsorter":["--version","-h"]}[tool]
        for flag in flags:
            rc,text,log = self.run(prefix,[path,flag],tool+flag,timeout=7)
            marker = re.search(r"(?i)\b"+tool+r"(?:\.pl)?\b",text)
            usage = re.search(r"(?im)^\s*(?:usage|synopsis|options)\b",text)
            failed = re.search(r"(?i)traceback \(|can't locate |compilation failed|command not found|"
                               r"error while loading|ModuleNotFoundError|not configured|syntax error",text)
            match = re.search(r"(?i)\b"+tool+r"(?:\.pl)?(?:\s+version)?[\s:=,v-]{1,20}(\d+\.\d+[\w.\-]*)",text)
            if not match and "version" in flag:
                match = re.fullmatch(r"\s*[vV]?(\d+\.\d+[\w.-]*)\s*",text)
            ok = not failed and (match or (marker and usage))
            status = ("OK" if rc==0 and ok else "HELP_NONZERO" if marker and usage and not failed
                      and isinstance(rc,int) and rc>0 else "TIMEOUT" if rc=="TIMEOUT" else "UNCONFIRMED")
            row.update(exit_code=rc,launch=status,evidence="tool_evidence/"+log,
                       version=match[1] if match else version,
                       version_source="command" if match else "conda_meta" if version!="." else "unknown")
            if status in ("OK","HELP_NONZERO","TIMEOUT"):
                break

    def dependencies(self,row):
        prefix,tool = Path(row["prefix"]),row["tool"]
        missing,failed = [],[]
        for level,spec in (("key",DEPS[tool]),("additional",OTHER[tool])):
            for names in spec.split():
                path = next((p for n in names.split("|") if
                             (p:=shutil.which(n,path=f"{bindir(prefix)}:/usr/bin:/bin"))),None)
                rec = dict(prefix=str(prefix),tool=tool,level=level,dependency=names,
                           path=path or ".",status="PRESENT" if path else "NOT_ON_PATH")
                if not path and level=="key":
                    missing.append(names)
                linked = next((r for r in self.summary if r["executable"]==path),None)
                if linked:
                    rec.update(status=linked.get("launch","UNCONFIRMED"),exit_code=linked.get("exit_code","."),
                               evidence=Path(linked.get("evidence",".")).name)
                    if rec["status"] not in ("OK","HELP_NONZERO"):
                        failed.append(names)
                elif path and Path(path).name in VERSIONS and level=="key":
                    if (prefix,path) not in self.checks:
                        self.checks[prefix,path] = self.run(prefix,[path,*VERSIONS[Path(path).name]],
                                                            "dependency_version",3)
                    rc,msg,log = self.checks[prefix,path]
                    rec.update(exit_code=rc,evidence=log,status="OK" if rc==0 and msg.strip() else "FAILED")
                    if rec["status"]=="FAILED":
                        failed.append(names)
                self.deps.append(rec)
        row.update(key_missing_on_path=missing,key_probe_failed=failed)

    def location(self,prefix,tool,exe):
        folders = [exe.resolve().parent,exe.parent]
        if tool=="TEsorter":
            yield from prefix.glob("lib/python*/site-packages/TEsorter/database")
            yield from prefix.glob("lib/python*/site-packages/tesorter/database")
        else:
            folders += list(prefix.glob("share/"+("repeatmasker*" if tool=="RepeatMasker" else "edta*")))
            folders += list(prefix.glob("share/"+tool+"*"))
        for root in folders:
            for n in ("Libraries","database","Database","db"):
                if (root/n).is_dir():
                    yield root/n

    def inspect(self,prefix,tool,p):
        n = p.name.lower().removesuffix(".gz")
        if not (n.endswith((".embl",".hmm",".h5",".fa",".fna",".fasta",".lib",".ref",".cons",
                           ".liban",".fas")) or "repbase" in n or "telib" in n):
            return
        if not p.is_file():
            return
        row = dict(prefix=str(prefix),tool=tool,path=str(p),bytes=p.stat().st_size,
                   sha256=self.fingerprint(p),kind="other",plant="unconfirmed",check="not_parsed")
        self.libs.append(row)
        if p.name in PINNED:
            row["phase1_sha256"] = "MATCH" if row["sha256"]==PINNED[p.name] else "DIFFERENT"
        if n.endswith(".h5"):
            row.update(kind="famdb_container",check="file_only")
            return
        opener = gzip.open if p.suffix.lower()==".gz" else open
        with opener(p,"rb") as f:
            sample = f.read(256<<10).decode(errors="replace")
        if sample.startswith("HMMER"):
            row.update(kind="protein_hmm" if re.search(r"(?m)^ALPH\s+amino",sample) else "hmm",
                       check="HMMER_header",indexed=all(Path(str(p)+".h3"+k).is_file() for k in "ifmp"))
            names = ""
        elif sample.lstrip().startswith(">"):
            names = "\n".join(x for x in sample.splitlines() if x.startswith(">"))
            sequence = "".join(x.strip() for x in sample.splitlines() if not x.startswith(">")).upper()
            dna = len(sequence)>=20 and not set(sequence)-set("ACGTRYSWKMBDHVN.-")
            row.update(kind="nucleotide_fasta" if dna else "fasta_unresolved",
                       check="prefix_256KiB",classified=bool(re.search(r"#[^\s]+",names)))
        elif n.endswith(".embl"):
            row.update(kind="embl",check="prefix_256KiB")
            names = "\n".join(x for x in sample.splitlines() if x.startswith(("OS ","OC ","ID ","CC ")))
        else:
            return
        marker = PLANT.search(names)
        tag = marker or PLANT.search(p.name)
        if tag:
            row.update(plant="sampled_metadata" if marker else "filename_only",plant_marker=tag[0])

    def libraries(self,prefix,tool,roots):
        seen = set()
        for folder in roots:
            folder = folder.resolve()
            if folder in seen:
                continue
            seen.add(folder)
            for here,dirs,files in os.walk(folder,followlinks=False):
                here = Path(here)
                dirs[:] = sorted(d for d in dirs if not d.startswith("."))[:24] if len(
                    here.relative_to(folder).parts)<3 else []
                for n in sorted(files)[:300]:
                    try:
                        self.inspect(prefix,tool,here/n)
                    except (OSError,EOFError) as exc:
                        self.errors.append(dict(path=str(here/n),error=str(exc)))

    def check_famdb(self):
        # info and names are read-only FamDB local metadata requests. A taxon
        # name may be present even if its particular family partition is absent.
        seen = set()
        for lib in self.libs:
            if lib["tool"]!="RepeatMasker" or lib["kind"]!="famdb_container":
                continue
            prefix = Path(lib["prefix"])
            db = Path(lib["path"])
            target = db.parent if "famdb" in db.parent.name.lower() else db
            if target in seen or len(seen)>=4:
                continue
            seen.add(target)
            root = (bindir(prefix)/"RepeatMasker").resolve().parent
            cli = next((d/"famdb.py" for d in (bindir(prefix),root,root/"util")
                        if (d/"famdb.py").is_file()),None)
            rec = dict(prefix=str(prefix),target=str(target),status="NO_FAMDB_CLI")
            self.famdb.append(rec)
            if not cli:
                continue
            cmd = [cli] if os.access(cli,os.X_OK) else [bindir(prefix)/"python",cli]
            rc,text,log = self.run(prefix,[*cmd,"-i",target,"info"],"famdb_info")
            rec.update(info_log=log,status="INFO_RETURNED" if rc==0 and text.strip() else "INFO_UNCONFIRMED")
            if rec["status"]=="INFO_RETURNED":
                rc,text,log = self.run(prefix,[*cmd,"-i",target,"names","Viridiplantae"],"famdb_taxonomy")
                rec.update(names_log=log,plant_taxon="TAXON_ONLY" if rc==0 and
                           re.search(r"\b33090\b",text) else "UNCONFIRMED")

    def execute(self):
        for prefix in PREFIXES:
            for tool,aliases in TOOLS.items():
                path = next((bindir(prefix)/n for n in aliases if (bindir(prefix)/n).is_file()),None)
                if not path:
                    continue
                try:
                    self.launch(prefix,tool,path)
                except OSError as exc:
                    self.errors.append(dict(path=str(path),error=str(exc)))
        # Probe each installation before spending remaining time on dependencies.
        for row in self.summary:
            prefix,tool,exe = Path(row["prefix"]),row["tool"],Path(row["executable"])
            self.libraries(prefix,tool,self.location(prefix,tool,exe))
        self.libraries(HOME,"RepeatMasker_cache",[HOME/".RepeatMaskerCache"])
        for row in self.summary:
            self.dependencies(row)
        self.check_famdb()

    def finish(self):
        for tool in TOOLS:
            if not any(r["tool"]==tool for r in self.summary):
                self.summary.append(dict(tool=tool,launch="NOT_FOUND_IN_SCOPE" if self.status=="COMPLETE"
                                         else "NOT_CONFIRMED_WITHIN_LIMIT"))
        for row in self.summary:
            libs = [r for r in self.libs if r["prefix"]==row.get("prefix") and r["tool"]==row["tool"]]
            row.update(plant_dna_candidates=sum(r["kind"]=="nucleotide_fasta" and r["plant"]!="unconfirmed"
                                                for r in libs),
                       plant_hmm_candidates=sum(r["kind"]=="protein_hmm" and r["plant"]!="unconfirmed" for r in libs),
                       famdb_files=sum(r["kind"]=="famdb_container" for r in libs))
        save(self.out/"PHASE3_TOOLS_CHECK.tsv",self.summary,(*SUMMARY,"package_record"))
        save(self.logs/"dependencies.tsv",self.deps,
             ("prefix","tool","level","dependency","path","status","exit_code","evidence"))
        save(self.logs/"libraries.tsv",self.libs,("prefix","tool","path","bytes","sha256","kind","plant",
             "plant_marker","check","classified","indexed","phase1_sha256"))
        save(self.logs/"errors.tsv",self.errors,("path","error"))
        save(self.logs/"famdb.tsv",self.famdb,
             ("prefix","target","status","info_log","plant_taxon","names_log"))
        params = dict(job=os.getenv("LSB_JOBID"),host=socket.gethostname(),slots=os.getenv("LSB_DJOB_NUMPROC"),
                      status=self.status,seconds=round(time.monotonic()-self.start,2),limits_s=85,
                      source_sha256=digest(Path(__file__)),python=sys.executable,
                      prefixes=list(map(str,PREFIXES)),commands=self.commands,
                      scope="Prefix bin plus /usr/bin and /bin. Activation hooks were not sourced. "
                      "Package versions may differ from runtime. Missing PATH entries may be bundled. "
                      "A plant name or HDF5 container cannot establish usable taxon coverage. "
                      "Profile HMMs are separate from nucleotide libraries. No annotation was performed.",
                      file_limits="Database directories depth 3, 24 subdirectories and 300 files per folder. "
                      "SHA-256 only through 32 MiB. Read up to 256 KiB of library metadata.")
        (self.logs/"parameters.json").write_text(json.dumps(params,indent=2)+"\n")
        print("tool checks",self.status,len(self.summary),"installations",len(self.commands),"commands",
              len(self.libs),"database candidates",params["seconds"],"seconds",flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    args = parser.parse_args()
    if not os.getenv("LSB_JOBID") or Path(sys.prefix)!=USER/"liftoff_lb":
        raise SystemExit("Run in the liftoff_lb LSF job")
    out = args.out.resolve()
    out.mkdir(exist_ok=True,parents=True)
    probe = Probe(out)
    signal.signal(signal.SIGALRM,alarm)
    signal.alarm(85)
    try:
        probe.execute()
    except Budget:
        probe.status = "TIME_LIMIT"
    finally:
        signal.alarm(0)
    probe.finish()


if __name__=="__main__":
    main()
