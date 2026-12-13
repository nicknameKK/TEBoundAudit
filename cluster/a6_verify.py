"""Offline recheck of the portable a6 evidence bundle, using Python 3.11+."""
from collections import Counter
import csv
import json
from pathlib import Path
import shutil
import sys
import tempfile

from a6_compare import CHROMS, compare, digest, require


def check(root):
    root = root.resolve(strict=True)
    count = 0
    for line in (root/"SHA256SUMS.txt").read_text().splitlines():
        h,name = line.split("  ",1)
        p = (root/name).resolve(strict=True)
        require(p.is_relative_to(root) and digest(p)==h, "Mismatch "+name)
        count += 1
    with tempfile.TemporaryDirectory() as scratch:
        run = Path(scratch)
        for part in ("genome/B", *(s+"/B/result" for s in CHROMS)):
            dest = run/part
            dest.mkdir(parents=True)
            names = ["audit.tsv","proposed_fixes.gff3"] if part=="genome/B" else [
                     "audit.tsv","draft_support.tsv","original_splice_conflicts.tsv"]
            for name in names:
                shutil.copyfile(root/part/name,dest/name)
        report = compare(run,root/"prior")
        require(report["status"]=="PASS", "Unexpected event or GFF change")
        rebuilt = run/"comparison"
        saved = root/"comparison"
        require(json.loads((saved/"summary.json").read_text())==report, "Summary changed")
        tables = [p for p in rebuilt.glob("*.tsv") if p.name!="INPUT_MANIFEST.tsv"]
        for p in tables:
            require(digest(p)==digest(saved/p.name), "Changed table "+p.name)
        with (rebuilt/"prior_proposals.tsv").open(encoding="utf8",newline="") as stream:
            matrix = Counter((row["a5_draft_review"], row["disposition"])
                             for row in csv.DictReader(stream,delimiter="\t"))
        print(json.dumps(dict(verified_files=count,compared_tables=len(tables),events=report["verified"],
                              changes=report["label_changes"],exports={k+" / "+v:n for (k,v),n in matrix.items()},
                              independent_comparison=report["status"]),indent=2))


if __name__=="__main__":
    check(Path(sys.argv[1]))
