"""Collect completed job accounting. Include earlier failed submissions explicitly."""
from datetime import datetime
from pathlib import Path
import re
from teboundaudit.common import table, readtsv as read


def jobs():
    resources = []
    tasks = list(read("JOBS.tsv"))
    last = {j["task"]:j["job_id"] for j in tasks}
    if set(last)!={"regression","probe","refine","A","B"}:
        raise ValueError("Unexpected jobs")
    for j in tasks:
        key, jid = j["task"], j["job_id"]
        base = Path("logs")/(key+"."+jid)
        lines = Path(str(base)+".log").read_text().splitlines()
        text = Path(jid+".out").read_text()
        success = ("Successfully completed." in text and lines[-1].endswith("rc=0") and
                   Path(str(base)+".exit").read_text().strip()=="0")
        if not success and last[key]==jid:
            raise ValueError("Unsuccessful final job "+key)
        def field(name):
            m = re.search(r"^\s*"+name+r"\s*:\s*([\d.]+)\s+(\w+)",text,re.M)
            if not m:
                return None
            n = float(m[1])
            return n*dict(KB=1/1024,GB=1024).get(m[2],1)
        start, stop = (datetime.fromisoformat(x.split()[1]) for x in [lines[0],lines[-1]])
        resources.append(dict(task=key,job_id=jid,successful=success,node=lines[0].split("host=")[1].split()[0],
                        slots=int(lines[0].split("slots=")[-1]),start=start.isoformat(),end=stop.isoformat(),
                        wall_s=(stop-start).total_seconds(),lsf_runtime_s=field("Run time"),
                        lsf_turnaround_s=field("Turnaround time"),cpu_s=field("CPU time"),
                        observed_peak_mb=field("Max Memory")))
    table("LSF_RESOURCES.tsv",resources)


if __name__=="__main__":
    jobs()
