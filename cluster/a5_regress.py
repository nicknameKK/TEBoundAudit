"""Independent a4-to-a5 event reconciliation. Never imported by inference."""
import argparse
from collections import Counter
import csv
import hashlib
import json
import os
from pathlib import Path
import sys


PANELS = ("p1.mdARXBWJ","p1.SIJ0CltD","p1.pS8QyJgQ")
REDLINES = ("false_purge","false_artifact","tandem_paralog_false_split")
FIELDS = ("panel","scenario","event_id","gene_ids","expected_label","expected_reason_code",
          "a4_label","a5_label","a4_reason","a5_reason","a4_correct","a5_correct",
          "a4_protected","a5_protected","a4_mechanism","a5_mechanism","a4_fix","a5_fix",
          "changed","new_error")


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f,"sha256").hexdigest()


def table(path,rows,columns=None):
    with path.open("x",encoding="utf8",newline="") as f:
        writer = csv.DictWriter(f,fieldnames=columns or list(rows[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def read(path):
    with path.open(encoding="utf8",newline="") as f:
        rows = list(csv.DictReader(f,delimiter="\t"))
    by_id = {r["event_id"]:r for r in rows}
    if len(rows) != len(by_id) or "" in by_id:
        raise ValueError(f"Duplicate or empty event ID in {path}")
    return by_id


def ownership(rows):
    owners = {}
    for eid,row in rows.items():
        genes = json.loads(row["gene_ids"])
        if not isinstance(genes,list) or not genes:
            raise ValueError(f"Invalid membership at {eid}")
        for rank,gid in enumerate(genes):
            if not gid or gid in owners:
                raise ValueError(f"Empty or duplicate gene {gid} at {eid}")
            owners[gid] = (eid,rank)
    return owners


def compare(panel,runs,out,manifest):
    folder = out/panel
    original = runs/panel
    prior = runs/"a4.Xs0N4KKD"/"regression"/panel
    for origin,copy in ((original/"sim/truth.tsv",folder/"truth.tsv"),
                        (prior/"result/audit.tsv",folder/"a4_audit.tsv"),
                        (prior/"score/summary.json",folder/"a4_summary.json")):
        if digest(origin) != digest(copy):
            raise ValueError(f"Changed source during copy: {origin}")
    for path in (original/"sim/truth.tsv",original/"scan/scan.json",original/"project/project.json",
                 prior/"result/audit.tsv",prior/"score/summary.json",folder/"refined/scan.json",
                 folder/"refined/project.json",folder/"result/audit.tsv",folder/"score/summary.json"):
        manifest.append(dict(panel=panel,path=str(path.resolve()),bytes=path.stat().st_size,sha256=digest(path)))
    truth = read(folder/"truth.tsv")
    if Counter(r["scenario"] for r in truth.values()) != Counter({f"{s:02d}":10 for s in range(1,13)}):
        raise ValueError(f"Unexpected frozen panel composition in {panel}")
    old,new = read(folder/"a4_audit.tsv"),read(folder/"result/audit.tsv")
    owners = ownership(truth)
    for collection in (old,new,read(folder/"refined/events.tsv"),read(folder/"refined/lineage.tsv"),
                       read(original/"scan/events.tsv")):
        if set(collection) != set(truth) or ownership(collection) != owners:
            raise ValueError(f"Event roster or gene assignment changed in {panel}")
    events,errors = [],[]
    for eid,t in sorted(truth.items()):
        a,b = old[eid],new[eid]
        expected = t["expected_label"]
        reason = t["expected_reason_code"]
        a_ok,b_ok = a["label"] == expected,b["label"] == expected
        regression = ((a_ok and not b_ok) or
                      (reason != "." and a["reason_code"] == reason and b["reason_code"] != reason) or
                      (a["protected"] == "true" and b["protected"] != "true") or
                      (not a_ok and not b_ok and a["label"] != b["label"]))
        if regression:
            errors.append(f"{t['scenario']}:{eid} new error or lost protection")
        changed = any(a[k] != b[k] for k in ("label","reason_code","protected","mechanism_tag","fix_id"))
        if any(a[k] != b[k] for k in ("label","reason_code","protected","fix_id")) or (
                changed and a["label"] != "GENUINE_TE_EXONIZATION"):
            errors.append(f"{eid} change beyond protected subtype")
        events.append(dict(panel=panel,scenario=t["scenario"],event_id=eid,gene_ids=t["gene_ids"],
                           expected_label=expected,expected_reason_code=reason,
                           a4_label=a["label"],a5_label=b["label"],a4_reason=a["reason_code"],
                           a5_reason=b["reason_code"],a4_correct=int(a_ok),a5_correct=int(b_ok),
                           a4_protected=a["protected"],a5_protected=b["protected"],
                           a4_mechanism=a["mechanism_tag"],a5_mechanism=b["mechanism_tag"],
                           a4_fix=a["fix_id"],a5_fix=b["fix_id"],changed=int(changed),new_error=int(regression)))
    a4 = json.loads((folder/"a4_summary.json").read_text())
    a5 = json.loads((folder/"score/summary.json").read_text())
    summary = dict(panel=panel,events=len(events),genes=len(owners))
    for name,report in (("a4",a4),("a5",a5)):
        correct = sum(r[name+"_correct"] for r in events)
        if (report["n_events"] != len(events) or not report["sufficient_counts"] or
                report["errors"] != len(events)-correct or
                report["primary_metrics"]["accuracy"] != correct/len(events)):
            errors.append(name+" scoring inconsistency")
        summary[name+"_correct"] = correct
        summary[name+"_accuracy"] = correct/len(events)
        for s in ("03","08","11"):
            summary[f"{name}_correct_{s}"] = sum(r[name+"_correct"] for r in events if r["scenario"]==s)
    if summary["a5_correct"] < summary["a4_correct"]:
        errors.append("accuracy declined")
    if not a5["redline_pass"] or a5["redline_events"]:
        errors.append("redline failures")
    for metric in REDLINES:
        summary[metric] = a5["primary_metrics"][metric]
        if summary[metric] != 0:
            errors.append(metric+" above zero")
    for s in ("03","08","11"):
        summary["new_errors_"+s] = sum(r["new_error"] for r in events if r["scenario"] == s)
    summary.update(changes=sum(r["changed"] for r in events),new_errors=sum(r["new_error"] for r in events),
                   redline_events=a5["redline_events"],status="FAIL" if errors else "PASS")
    return summary,events,errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--runs",required=True,type=Path)
    parser.add_argument("--out",required=True,type=Path)
    args = parser.parse_args()
    results,details,failures,manifest = [],[],{},[]
    for panel in PANELS:
        summary,events,errors = compare(panel,args.runs,args.out,manifest)
        results.append(summary)
        details.extend(events)
        if errors:
            failures[panel] = errors
    table(args.out/"INPUT_MANIFEST.tsv",manifest)
    table(args.out/"summary.tsv",results)
    table(args.out/"events.tsv",details,FIELDS)
    table(args.out/"changes.tsv",[r for r in details if r["changed"]],FIELDS)
    report = dict(kind="SYNTHETIC_BENCHMARK",comparisons=results,failures=failures,
                  status="FAIL" if failures else "PASS",events=len(details))
    (args.out/"summary.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")
    params = dict(argv=sys.argv,job_id=os.getenv("LSB_JOBID"),comparison="a4_to_a5",
                  script_sha256=digest(Path(__file__)),shell_sha256=digest(Path(__file__).with_suffix(".sh")))
    (args.out/"PARAMETERS.json").write_text(json.dumps(params,indent=2)+"\n",encoding="utf8")
    checks = [f"{digest(p)}  {p.relative_to(args.out)}\n" for p in sorted(args.out.rglob("*")) if p.is_file()]
    (args.out/"SHA256SUMS.txt").write_text("".join(checks),encoding="utf8")
    print(json.dumps(report))
    return int(bool(failures))


if __name__ == "__main__":
    sys.exit(main())
