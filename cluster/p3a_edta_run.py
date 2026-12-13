"""Run EDTA in a private working directory and fail closed on child errors."""
import json
import os
from pathlib import Path
import re
import selectors
import shutil
import signal
import socket
import subprocess
import sys
import time


FAIL = re.compile(
    r"Traceback \(most recent call last\)|(?:^|\s)(?:fatal error|error|fatal|panic)\s*[:!]|"
    r"ModuleNotFoundError|ImportError:|SyntaxError:|Can't locate \S+ in @INC|"
    r"segmentation fault|out of memory|command not found|unrecognized option|unknown option:|"
    r"cannot execute binary file|error while loading shared libraries|aborted \(core dumped\)|"
    r"no space left on device|permission denied|uncaught exception|"
    r"could not (?:find or load main class|open .* for reading)|java\.[a-z.]+Exception[: ]|"
    r"(?:Can't|cannot) (?:open|find|load) |No such file or directory|"
    r"(?:is|was) not (?:installed|found) (?:in|at)|compilation failed|"
    r"(?:^|\s)Killed(?:\s|$)|(?:Value|Type|Runtime|Attribute|Index|Key|OSError)Error:",re.I)


def stop(proc):
    if proc.poll() is None:
        try:
            os.killpg(proc.pid,signal.SIGTERM)
            proc.wait(timeout=6)
        except subprocess.TimeoutExpired:
            os.killpg(proc.pid,signal.SIGKILL)
            proc.wait()
        except ProcessLookupError:
            proc.wait()


def run(cmd,folder,log,meta,phase):
    start=time.time()
    path = log/(phase+".log")
    record=dict(argv=cmd,phase=phase,started=start,cwd=str(folder))
    meta["commands"].append(record)
    (log/"PARAMETERS.json").write_text(json.dumps(meta,indent=2)+"\n")
    print(time.ctime(),phase,cmd,flush=True)
    offsets = {}
    def check(text,where):
        for line in text.splitlines():
            if FAIL.search(line):
                raise RuntimeError(f"{phase} child error in {where}: "+line[:1500])
    def side_logs():
        for p in folder.rglob("*"):
            if p.suffix not in (".err",".log",".stderr") or p.is_symlink() or not p.is_file():
                continue
            try:
                size = p.stat().st_size
                offset = offsets.get(p,0)
                if size==offset:
                    continue
                with p.open("rb") as stream:
                    stream.seek(max(0,offset-192) if size>offset else 0)
                    while data:=stream.read(256*1024):
                        for line in data.splitlines():
                            if FAIL.search(line.decode(errors="replace")):
                                target = log/("failed_child"+p.suffix)
                                shutil.copyfile(p,target)
                                check(line.decode(errors="replace"),p.relative_to(folder))
                    offsets[p]=stream.tell()
            except FileNotFoundError:
                continue
    with path.open("xb") as dst, selectors.DefaultSelector() as selector:
        proc = subprocess.Popen(cmd,cwd=folder,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,
                                start_new_session=True)
        selector.register(proc.stdout,selectors.EVENT_READ)
        scanned,tails=0,b""
        try:
            while True:
                if selector.select(2):
                    data = os.read(proc.stdout.fileno(),65536)
                    if not data:
                        break
                    dst.write(data)
                    dst.flush()
                    check((tails+data).decode(errors="replace"),path.name)
                    tails=(tails+data)[-192:]
                if time.monotonic()-scanned>=4:
                    side_logs()
                    scanned=time.monotonic()
            rc = proc.wait()
            side_logs()
            if rc:
                raise RuntimeError(f"{phase} exited {rc}, see {path.name}")
        finally:
            stop(proc)
            record.update(exit_code=proc.returncode,ended=time.time())
            (log/"PARAMETERS.json").write_text(json.dumps(meta,indent=2)+"\n")
    if phase=="dependencies" and "All passed!" not in path.read_text(errors="replace"):
        raise ValueError("EDTA did not confirm dependency checks")


def main():
    name = sys.argv[1]
    if name not in ("smoke","genome") or int(os.environ["LSB_DJOB_NUMPROC"])!=16:
        raise ValueError("run via the appropriate 16-slot LSF job")
    prefix = Path("/gss1/App_dir/anaconda3/envs/EDTA")
    if Path(os.environ["CONDA_PREFIX"])!=prefix:
        raise ValueError("EDTA conda prefix mismatch")
    work = Path(name).resolve()
    logs = Path("review",name).resolve()
    fasta = "slice.fa" if name=="smoke" else "Col-0.fa"
    expected = work/(fasta+".mod.EDTA.TEanno.gff3")
    exe = str(prefix/"bin/EDTA.pl")
    meta = dict(job=os.environ["LSB_JOBID"],hostname=socket.gethostname(),prefix=str(prefix),
                commands=[],threads=4,status="STARTED")
    try:
        tools = ["EDTA.pl","RepeatMasker","RepeatModeler","BuildDatabase","TEsorter","LTR_retriever",
                 "ltr_finder","java","blastn","makeblastdb","gt","mdust","trf","grf-main","perl","python"]
        with (logs/"path.tsv").open("x") as f:
            print("command","resolved",sep="\t",file=f)
            for tool in tools:
                print(tool,shutil.which(tool) or ".",sep="\t",file=f)
        run([exe,"--check_dependencies"],work,logs,meta,"dependencies")
        # EDTA 2.0.1 skips RepeatModeler by default. Enable it only in the requested all-tool smoke.
        cmd=[exe,"--genome",fasta,"--species","others","--anno","1","--threads","4"]
        if name=="smoke":
            cmd.extend(["--sensitive","1"])
        run(cmd,work,logs,meta,"edta")
        if not expected.exists():
            expected=work/(fasta+".EDTA.TEanno.gff3")
        if not expected.is_file() or not expected.stat().st_size:
            raise RuntimeError("missing native EDTA TEanno.gff3")
        if name=="smoke":
            families = list(work.rglob("RM_*/consensi.fa"))
            if not any(x.stat().st_size for x in families) and not any(
                    x.stat().st_size for x in work.rglob("*.RM.consensi.fa")):
                raise RuntimeError("RepeatModeler execution not verified by a consensus output")
        shutil.copyfile(expected,logs/"TEanno.gff3")
        meta.update(status="OUTPUT_PRESENT",native_output=str(expected))
    except Exception as exc:
        meta.update(status="STOP",error=str(exc))
        print(str(exc),file=sys.stderr,flush=True)
        raise SystemExit(2)
    finally:
        (logs/"PARAMETERS.json").write_text(json.dumps(meta,indent=2)+"\n")
        with (logs/"artifacts.tsv").open("w") as out:
            print("path","bytes",sep="\t",file=out)
            for path in sorted(work.rglob("*")):
                if path.is_file() and not path.is_symlink():
                    print(path.relative_to(work),path.stat().st_size,sep="\t",file=out)


if __name__=="__main__":
    main()
