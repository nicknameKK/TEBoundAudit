"""Rebuild Phase 2C tables from the compact review files using only Python 3.11+."""
import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import sys
import tempfile

import a5_themes as t


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verify(root):
    paths = set()
    for line in (root/"SHA256SUMS.txt").read_text(encoding="utf8").splitlines():
        check,name = line.split("  ",1)
        path = (root/name).resolve(strict=True)
        if not path.is_relative_to(root) or path in paths or sha(path) != check:
            raise ValueError("Checksum, scope or duplicate: "+name)
        paths.add(path)
    print("Verified files",len(paths))


def replay(root, dst):
    g = root/"genome"
    m = json.loads((g/"summary.json").read_text(encoding="utf8"))
    owners = {}
    excluded = set()
    by_event = {}
    for r in t.rows(g/"gene_ownership.tsv"):
        gid = r["gene_id"]
        if gid in owners:
            raise ValueError("Duplicate gene "+gid)
        owners[gid] = r["scope"]
        if r["scope"]=="candidate":
            by_event.setdefault(r["event_id"],set()).add(gid)
        else:
            excluded.add(gid)
    if len(owners)!=54221 or len(owners)!=m["observed_genes"] or {r["gene_id"] for r in t.rows(g/"excluded.tsv")}!=excluded:
        raise ValueError("Gene roster mismatch")
    print("Genes",len(owners),Counter(owners.values()))
    for arm in ("A","B"):
        labels, reasons, seen = Counter(),Counter(),set()
        for r in t.rows(g/arm/"audit.tsv"):
            e = r["event_id"]
            if e in seen or by_event[e]!=set(t.array(r["gene_ids"])):
                raise ValueError("Membership error "+e)
            seen.add(e)
            labels[r["label"]]+=1
            if r["reason_code"]!=".":
                reasons[r["reason_code"]]+=1
            if r["label"]==t.GENUINE:
                val = r["suspect_host_coverage"]
                expected = t.MECHANISMS[2]
                if val!=".":
                    x = float(val)
                    if x <= .10:
                        expected = t.MECHANISMS[0]
                    if x >= .50:
                        expected = t.MECHANISMS[1]
                if r["mechanism_tag"]!=expected:
                    raise ValueError("Subtype mismatch "+e)
        if (seen != by_event.keys() or labels != Counter(m["total"]["labels"][arm]) or
                reasons != Counter(m["total"]["reasons"][arm])):
            raise ValueError("Label/reason mismatch "+arm)
        print(arm,len(seen),labels)
    # Reuse the original inputs without modifying the sealed output directory.
    outputs = {k:[] for k in ("coordinate_baseline","recovery","genuine","te_review")}
    merged = {arm:t.indexed(g/arm/"audit.tsv",t.fingerprint) for arm in ("A","B")}
    for seq in t.CHROMS:
        t.chromosome(root/seq,merged,outputs)
    if any(merged.values()):
        raise ValueError("Missing shard")
    outputs["recovery"].sort(key=lambda r:(-r["passing"],-r["stranded"],-r["weakest_reads"],r["event_id"]))
    for i,r in enumerate(outputs["recovery"],1):
        r["rank"]=i
    report, summary = t.stratify(outputs)
    for seq in t.CHROMS:
        summary.extend(t.stratify(outputs,seq)[1])
    common = list(outputs["coordinate_baseline"][0])
    common = common[:common.index("host_ref_ids")+1]
    for name,rows in outputs.items():
        cols = common+t.TOPIC_COLUMNS[name] if name in t.TOPIC_COLUMNS else None
        t.write_table(dst/(name+".tsv"),rows,cols)
    t.write_table(dst/"summary.tsv",summary)
    for f in sorted(dst.glob("*.tsv")):
        if sha(f)!=sha(g/"topics"/f.name):
            raise ValueError("Not byte-identical: "+f.name)
        print("Reproduced",f.name,sha(f))
    print("Paired evidence replay PASS")


if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("review",type=Path)
    ap.add_argument("--skip-digests",action="store_true",help="For pre-seal verification only")
    args=ap.parse_args()
    root=args.review.resolve(strict=True)
    csv.field_size_limit(64<<20)
    if not args.skip_digests:
        verify(root)
    with tempfile.TemporaryDirectory() as scratch:
        replay(root,Path(scratch))
