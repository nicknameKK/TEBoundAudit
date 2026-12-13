"""SYNTHETIC_DEMO quickstart. Exercise installed CLI stages without importing the classifier."""
import argparse
import csv
import gzip
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time

from synthetic import KIND, generate, sha, table


HERE = Path(__file__).resolve().parent


def read(path):
    with path.open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def check(ok, message):
    if not ok:
        raise ValueError(message)


def record(out):
    """Save only actual miniprot stdout and input hashes, with no local file paths."""
    raw = out/"project/raw"
    commands = [json.loads(s) for s in (out/"project/project_commands.jsonl").read_text().splitlines()]
    version = json.loads((out/"project/PARAMETERS.json").read_text())["miniprot_version"]
    windows = {}
    for event in json.loads((out/"scan/scan.json").read_text())["events"]:
        eid = event["event_id"]
        key = sha((">"+eid+"\n"+event["dna"]+"\n").encode())
        with gzip.open(raw/(eid+".gff3.gz"), "rt", encoding="ascii") as f:
            windows[key] = f.read()
    check(len(windows) == 8 and [c["kind"] for c in commands].count("window") == 8
          and not any(c["kind"] == "core" for c in commands), "Unexpected projection request")
    archive = dict(kind=KIND, version=version, options=commands[0]["argv"][1:-1],
                   library_sha256=sha((out/"inputs/host.faa").read_bytes()), windows=windows)
    (out/"replay.json").write_text(json.dumps(archive, indent=2)+"\n", encoding="ascii")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="New output directory. Default is a fresh directory here.")
    parser.add_argument("--live", action="store_true", help="Run miniprot 0.18-r281 instead of replay")
    parser.add_argument("--miniprot", default="miniprot", help="Executable for --live")
    args = parser.parse_args()
    started = time.monotonic()
    if args.out:
        out = args.out.resolve()
        out.mkdir(parents=True, exist_ok=False)
    else:
        out = Path(tempfile.mkdtemp(prefix="tebound-demo-", dir=Path.cwd()))
    mode = "live" if args.live else "replay"
    print(f"{KIND} | {mode} | {out}", flush=True)
    (out/KIND).write_text("Artificial sequences and evidence. Demonstration only.\nMode: "+mode+"\n")
    truth = generate(out)
    data = out/"inputs"
    cli = ["teboundaudit"] if shutil.which("teboundaudit") else [sys.executable, "-m", "teboundaudit"]

    def run(command, destination, *options):
        print(f"{KIND} | {command}", flush=True)
        subprocess.run([*cli, command, *options, "--out", out/destination], check=True)

    if args.live:
        mp = args.miniprot
    else:
        mp = data/"replay.py"
        shutil.copyfile(HERE/"replay.py", mp)
        shutil.copyfile(HERE/"replay.json", data/"replay.json")
        mp.chmod(0o755)
    refs = ["--proteins", data/"host.faa", "--provenance", data/"provenance.json",
            "--miniprot", mp, "--threads", "1"]
    run("scan-loci", "scan", "--fasta", data/"genome.fa", "--genes", data/"genes.gff3",
        "--te", data/"repeats.gff3", "--sample", KIND, "--assembly", "toy-target",
        "--species", "Synthetic target")
    run("project", "project", "--scan", out/"scan", "--recheck-empty", *refs)
    if args.live:
        record(out)
    run("refine", "refined", "--scan", out/"scan", "--project", out/"project", "--reproject", *refs)
    run("audit-evidence", "evidence", "--scan", out/"refined", "--project", out/"refined",
        "--full", data/"molecules.bed", "--domains", data/"domains.tsv")
    run("triage", "result", "--evidence", out/"evidence")

    # The frozen Tier 1 scorer only accepts its twelve historical scenarios.
    # The extra split veto is assessed separately and is never relabelled.
    pred = read(out/"result/audit.tsv")
    sample = {t["event_id"] for t in truth if t["scenario"] != "guard"}
    check(len(pred) == 8 and {p["event_id"] for p in pred} == {t["event_id"] for t in truth},
          "Expected eight distinct designed events. Inspect result/audit.tsv and refined/lineage.tsv")
    table(out/"score_predictions.tsv", " ".join(pred[0]), [r for r in pred if r["event_id"] in sample])
    run("score", "score", "--truth", out/"score_truth.tsv", "--predictions", out/"score_predictions.tsv")
    score = json.loads((out/"score/summary.json").read_text())
    expected = {r["event_id"]: r for r in truth}
    draft = out/"result/proposed_fixes.gff3"
    draft_text = draft.read_text(encoding="utf8")
    witnesses = read(out/"result/independent_split_refs.tsv")
    correct = 0
    for p in sorted(pred, key=lambda r: r["seqid"]):
        t = expected[p["event_id"]]
        ok = (p["seqid"] == t["seqid"] and p["gene_ids"] == t["gene_ids"] and
              p["label"] == t["expected_label"] and p["reason_code"] == t["expected_reason_code"])
        if t["scenario"] in ("06", "guard"):
            ok = (ok and p["protected"] == "true" and p["fix_id"] == "."
                  and p["event_id"] not in draft_text)
        if t["scenario"] == "guard":
            flags = json.loads(p["evidence_flags"])
            refs = {r["gene_id"]: r["ref"] for r in witnesses if r["event_id"] == p["event_id"]
                    and r["blocked"] == "true" and r["bridge_ref"] != r["ref"]}
            ok = (ok and "independent_split_refs" in flags and t["expected_reason_code"] in flags
                  and set(refs) == set(json.loads(t["gene_ids"])) and len(set(refs.values())) == 2)
        correct += int(ok)
        print(p["seqid"], p["label"], p["reason_code"], "PASS" if ok else "FAIL", sep="\t")
    check((draft.stat().st_mode & 0o777) == 0o444 and len(pred[0]) == 82, "Draft mode or schema drift")
    check(score["n_events"] == 7 and not score["errors"] and score["redline_pass"] and correct == 8,
          "Unexpected demo decisions. Compare expected.tsv and result/audit.tsv")
    report = dict(kind=KIND, status="PASS", mode=mode, checks_passed=correct, events=len(pred),
                  score_correct=7-score["errors"], score_events=score["n_events"], split_guard="PASS",
                  elapsed_seconds=round(time.monotonic()-started, 3))
    (out/"summary.json").write_text(json.dumps(report, indent=2)+"\n")
    print(f"{KIND} | PASS | 8/8 checks | score 7/7 + 1 split veto | {report['elapsed_seconds']} s")
    print(out/"result/audit.tsv")


if __name__ == "__main__":
    main()
