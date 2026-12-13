"""Stage complete TAIR10 chromosome 4 scan parents for the first-100 trial.

Usage: python p3a_view.py SCAN OUT
This is a selection of immutable parent records, not a scan of a shorter
reference or an ownership report for the chromosome. OUT must be new.
"""
from __future__ import annotations

import argparse
from collections import defaultdict
import csv
import hashlib
import json
import os
from pathlib import Path
import re
import sys
import tempfile
import time


COUNT = 100
TABLES = ("events", "windows", "models", "te_overlaps", "gaps")
REQUIRED = {"scan.json", "PARAMETERS.json", "INPUT_MANIFEST.tsv", "windows.fa",
            "excluded.tsv", "rejected_models.tsv", *(f"{k}.tsv" for k in TABLES)}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def packed(value):
    return json.dumps(value, ensure_ascii=False, separators=(",", ":"), allow_nan=False)


def value_hash(value):
    return hashlib.sha256(packed(value).encode("utf8")).hexdigest()


def encode(x):
    if x is None:
        return "."
    return packed(x) if isinstance(x, (bool, list, dict, tuple)) else str(x)


def dump(path, obj):
    path.write_text(json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False)+"\n", encoding="utf8")


def table(path, columns, rows):
    with path.open("x", encoding="utf8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(columns)
        for row in rows:
            w.writerow([encode(row[k]) for k in columns])


def verify_scan(folder):
    checks = folder/"SHA256SUMS.txt"
    hashes = {"SHA256SUMS.txt": sha(checks)}
    for line in checks.read_text(encoding="utf8").splitlines():
        digest, name = line.split("  ", 1)
        rel = Path(name)
        require(not rel.is_absolute() and ".." not in rel.parts and str(rel) not in hashes,
                f"Invalid entry in {checks}: {name}")
        path = folder/rel
        require(path.resolve(strict=True).is_relative_to(folder) and sha(path) == digest,
                "Upstream checksum mismatch "+name)
        hashes[str(rel)] = digest
    require(REQUIRED <= hashes.keys(), "Unverified input files: "+str(sorted(REQUIRED-hashes.keys())))
    return hashes


def select(scan):
    events = scan["events"]
    require(len(events) >= COUNT, f"Expected at least {COUNT} complete parent events")
    ref = scan["genome_sha256"]
    require(re.fullmatch(r"[0-9a-f]{64}", ref) and scan["species"], "Missing reference metadata")
    seqid = events[0]["seqid"]
    require(seqid in ("4", "Chr4"), "Expected TAIR10 chromosome 4")
    index, owners = {}, set()
    for row_no, e in enumerate(events, 1):
        eid = e["event_id"]
        require(eid not in index and e["window_id"] == eid and e["seqid"] == seqid,
                "Repeated event or unexpected window "+eid)
        genes = e["genes"]
        ids = [g["id"] for g in genes]
        require(ids and ids == e["gene_ids"] and len(ids) == len(set(ids)) and owners.isdisjoint(ids),
                "Duplicate or inconsistent gene membership "+eid)
        owners.update(ids)
        members = [[g["id"], g["a"], g["b"]] for g in genes]
        # Frozen common.key uses json.dumps with its default ASCII escaping.
        payload = json.dumps([ref, seqid, e["strand"], members], separators=(",", ":")).encode("utf8")
        require("E"+hashlib.sha256(payload).hexdigest()[:24] == eid, "Parent event key mismatch "+eid)
        require(e["strand"] in ("+", "-") and e["start0"] == min(g["a"] for g in genes)
                and e["end0"] == max(g["b"] for g in genes)
                and 0 <= e["offset"] <= e["start0"] < e["end0"] <= e["offset"]+len(e["dna"]),
                "Parent coordinates inconsistent "+eid)
        index[eid] = (row_no, e)
    chosen = sorted(index)[:COUNT]
    return index, chosen


def check_tables(e, block):
    eid = e["event_id"]
    for name in ("events", "windows"):
        require(len(block[name]) == 1, f"Expected one {name} record for {eid}")
        record = block[name][0]
        expected = dict(e, end=e["offset"]+len(e["dna"]))
        require(all(encode(expected[k]) == v for k, v in record.items()), f"{name} disagrees with {eid}")
    txs = [(g["id"], t) for g in e["genes"] for t in g["transcripts"]]
    require(txs and len(txs) == len(block["models"]), "Model count mismatch "+eid)
    for (gene, t), r in zip(txs, block["models"], strict=True):
        require(r["gene_id"] == gene and r["transcript_id"] == t["id"]
                and all(r[k] == encode(t[k]) for k in ("cds", "phases", "exons", "scope")),
                "Transcript mismatch "+eid)
    repeats = ((t["id"], *rep) for _, t in txs for rep in e["repeats"])
    for expected, r in zip(repeats, block["te_overlaps"], strict=True):
        keys = ("transcript_id", "start0", "end0", "repeat_id", "classification", "confirmed_te")
        require(tuple(map(encode, expected)) == tuple(r[k] for k in keys), "Repeat mismatch "+eid)
    bases = 0
    for r in block["gaps"]:
        a, b = int(r["start0"]), int(r["end0"])
        require(e["start0"] <= a < b <= e["end0"] and
                e["dna"][a-e["offset"]:b-e["offset"]] == "N"*(b-a), "Gap mismatch "+eid)
        bases += b-a
    require(bases == e["n_gap_bp"], "Gap length mismatch "+eid)


def companion_tables(src, out, index, chosen):
    blocks = {eid: defaultdict(list) for eid in chosen}
    headers = {}
    for name in TABLES:
        with (src/(name+".tsv")).open(encoding="utf8", newline="") as f:
            data = csv.DictReader(f, delimiter="\t")
            require(data.fieldnames and "event_id" in data.fieldnames, "Missing table key "+name)
            headers[name] = data.fieldnames
            for row in data:
                eid = row["event_id"]
                require(eid in index and None not in row and None not in row.values(),
                        "Foreign event or malformed row in "+name)
                if eid in blocks:
                    blocks[eid][name].append(row)
    for eid in chosen:
        check_tables(index[eid][1], blocks[eid])
    if headers["gaps"] == ["event_id"]:
        headers["gaps"] = ["event_id", "start0", "end0"]
    for name in TABLES:
        table(out/(name+".tsv"), headers[name],
              (row for eid in chosen for row in blocks[eid][name]))
    # Full-scan exclusions and rejected models are properties of the source
    # census. Copying them would make refine charge them to this subset.
    for name, columns in (("excluded", ["gene_id", "reason"]),
                          ("rejected_models", ["gene_id", "transcript_id", "seqid", "line_no",
                                               "feature", "reason_code", "detail"])):
        table(out/(name+".tsv"), columns, [])
    return {k: sum(len(blocks[eid][k]) for eid in chosen) for k in TABLES}


def windows(src, out, index, chosen):
    # Frozen scan writes exactly one unwrapped DNA line per parent.
    seen = set()
    with (src/"windows.fa").open(encoding="utf8") as f:
        for header in f:
            eid = header.rstrip("\r\n").removeprefix(">")
            require(header.startswith(">") and eid in index and eid not in seen, "Invalid FASTA window "+eid)
            require(next(f).rstrip("\r\n") == index[eid][1]["dna"], "FASTA disagrees with scan "+eid)
            seen.add(eid)
    require(index.keys() == seen, "Missing FASTA windows")
    with (out/"windows.fa").open("x", encoding="utf8") as f:
        for eid in chosen:
            print(">"+eid, index[eid][1]["dna"], sep="\n", file=f)


def build(src, target, out):
    started = time.time()
    hashes = verify_scan(src)
    prior = json.loads((src/"PARAMETERS.json").read_text(encoding="utf8"))
    scan = json.loads((src/"scan.json").read_text(encoding="utf8"))
    index, chosen = select(scan)
    selected = [index[eid][1] for eid in chosen]
    count = companion_tables(src, out, index, chosen)
    windows(src, out, index, chosen)
    dump(out/"scan.json", dict(scan, events=selected))
    restored = json.loads((out/"scan.json").read_text(encoding="utf8"))
    require(restored == dict(scan, events=selected), "Serialized view changed source records")
    selection = []
    for rank, e in enumerate(restored["events"], 1):
        eid = e["event_id"]
        source_rank, raw = index[eid]
        require(raw == e and eid == chosen[rank-1], "Parent record changed "+eid)
        selection.append(dict(rank=rank, source_rank=source_rank, event_id=eid, seqid=e["seqid"],
                              strand=e["strand"], start0=e["start0"], end0=e["end0"], offset=e["offset"],
                              window_end0=e["offset"]+len(e["dna"]), gene_ids=e["gene_ids"],
                              transcript_ids=[t["id"] for g in e["genes"] for t in g["transcripts"]],
                              dna_sha256=hashlib.sha256(e["dna"].encode("ascii")).hexdigest(),
                              context_sha256=value_hash(e["others"]), event_sha256=value_hash(raw)))
    table(out/"selection.tsv", list(selection[0]), selection)
    (out/"selected_event_ids.txt").write_text("\n".join(chosen)+"\n", encoding="utf8")
    script = Path(__file__).resolve()
    manifest = [dict(path=str(src/name), bytes=(src/name).stat().st_size, sha256=checksum)
                for name, checksum in sorted(hashes.items())]
    manifest.append(dict(path=str(script), bytes=script.stat().st_size, sha256=sha(script)))
    table(out/"INPUT_MANIFEST.tsv", ["path", "bytes", "sha256"], manifest)
    params = dict(argv=sys.argv, job_id=os.getenv("LSB_JOBID"), started=started, ended=time.time(),
                  stage="parent_event_view", status="SUCCESS", parent_scan=str(src),
                  options=dict(scan=str(src), out=str(target), seqid=selected[0]["seqid"]),
                  config=prior["config"], config_sha256=prior["config_sha256"],
                  source_sha256={script.name: sha(script)}, parent_scan_sha256=hashes["scan.json"],
                  parent_manifest_sha256=hashes["INPUT_MANIFEST.tsv"], genome_sha256=scan["genome_sha256"],
                  parent_event_count=len(index), selected_event_count=COUNT,
                  selected_gene_count=sum(len(e["genes"]) for e in selected), table_counts=count,
                  selection="First 100 event_id strings in ascending lexical order, ranks are one-based",
                  selection_sha256=sha(out/"selected_event_ids.txt"),
                  scope="Selected complete parent events only. All original context remains in the records. "
                        "Exclusions, rejections and chromosome ownership belong to the full scan.")
    dump(out/"PARAMETERS.json", params)
    (out/"run.log").write_text(f"verified source {hashes['scan.json']}\nselected {COUNT}/{len(index)} "
                               "parents by ascending event_id\n", encoding="utf8")
    require(hashes == verify_scan(src), "Source scan changed during selection")
    sums = "".join(f"{sha(p)}  {p.name}\n" for p in sorted(out.iterdir()))
    (out/"SHA256SUMS.txt").write_text(sums, encoding="utf8")
    verify_scan(out)
    return params


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scan", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    csv.field_size_limit(max(csv.field_size_limit(), 64 << 20))
    src, target = args.scan.resolve(strict=True), args.out.resolve()
    require(not args.out.is_symlink() and not target.exists() and src not in target.parents,
            "OUT must be a new directory outside SCAN")
    target.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(prefix=".p3a-view-", dir=target.parent) as tmp:
        out = Path(tmp)/"view"
        out.mkdir()
        params = build(src, target, out)
        out.rename(target)
    print(packed({k: params[k] for k in ("parent_scan_sha256", "selection_sha256", "parent_event_count",
                                        "selected_event_count", "selected_gene_count", "table_counts")}))


if __name__ == "__main__":
    main()
