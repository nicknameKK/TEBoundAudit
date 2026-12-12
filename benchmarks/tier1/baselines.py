"""Two transparent controls on the same event features. Never read truth."""
import argparse
import csv
from datetime import datetime, timezone
from fractions import Fraction
import hashlib
import json
import os
from pathlib import Path
import platform
import shutil
import sys
import tomllib


FIELDS = ("event_id", "seqid", "gene_ids", "cds_te_fraction", "cds_te_bp",
          "local_te_fraction", "has_shared_ref", "terminal_te_bp")
OUTPUT = ("event_id", "seqid", "gene_ids", "label", "reason_code")


def decisions(row, config):
    overlap = config["overlap"]
    def numbers(field, fractions=False):
        vals = json.loads(row[field], parse_float=Fraction)
        if not isinstance(vals, list) or any(
                type(v) not in (int, Fraction) or v < 0 or
                (v > 1 if fractions else type(v) is not int) for v in vals):
            raise ValueError(f"invalid {field} for {row['event_id']}")
        return vals

    genes = json.loads(row["gene_ids"])
    whole = numbers("cds_te_fraction", True)
    bp = numbers("cds_te_bp")
    local = numbers("local_te_fraction", True)
    terminal = int(row["terminal_te_bp"])
    shared = row["has_shared_ref"].lower()
    if (not isinstance(genes, list) or not genes or len(whole) < len(genes)
            or len(bp) != len(local) or terminal < 0 or shared not in ("true", "false")):
        raise ValueError(f"malformed feature arrays for {row['event_id']}")
    flag = max(whole) >= Fraction(str(config["benchmark"]["baseline_cds_threshold"]))
    if len(genes) >= 2 and shared == "true":
        label = "TE_SPLIT_GENE"
    elif max(whole) >= Fraction(str(overlap["pure_cds_fraction"])):
        label = "PURE_TE_MISANNOTATED_AS_GENE"
    elif terminal >= overlap["terminal_extension_bp"] or any(
            n >= overlap["min_local_cds_bp"] and f >= Fraction(str(overlap["min_local_cds_fraction"]))
            for n, f in zip(bp, local, strict=True)):
        label = "TE_SWALLOWED_EXON"
    else:
        label = "CLEAN_INTACT_BOUNDARY"
    return ("PURGE" if flag else "KEEP"), label


def generate(source, out, config):
    with source.open(encoding="utf-8-sig", newline="") as f, \
            (out/"overlap.tsv").open("x", encoding="utf-8", newline="") as simple, \
            (out/"naive.tsv").open("x", encoding="utf-8", newline="") as naive:
        reader = csv.DictReader(f, delimiter="\t")
        header = reader.fieldnames or []
        if not set(FIELDS).issubset(header) or len(header) != len(set(header)):
            raise ValueError(f"invalid feature header, missing {set(FIELDS)-set(header)}")
        if set(header) & {"scenario", "expected_label", "expected_reason_code", "label", "truth"}:
            raise ValueError("unexpected label or scenario in inference features")
        writers = [csv.writer(x, delimiter="\t", quotechar=None, quoting=csv.QUOTE_NONE,
                              lineterminator="\n") for x in (simple, naive)]
        for writer in writers:
            writer.writerow(OUTPUT)
        seen = set()
        for record in reader:
            if None in record or None in record.values():
                raise ValueError(f"malformed row {reader.line_num}")
            row = {name: record[name] for name in FIELDS}
            event = row["event_id"]
            if event in seen or event in ("", "."):
                raise ValueError(f"duplicate or missing event at line {reader.line_num}")
            seen.add(event)
            for writer, label in zip(writers, decisions(row, config), strict=True):
                writer.writerow((event, row["seqid"], row["gene_ids"], label, "."))
        if not seen:
            raise ValueError("empty feature table")
        return len(seen)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def now():
    return datetime.now(timezone.utc).isoformat()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    for key in ("features", "config", "out"):
        ap.add_argument("--"+key, type=Path, required=True)
    args = ap.parse_args(argv)
    out = args.out.absolute()
    if ".." in out.parts or any(p.is_symlink() for p in (out, *out.parents)):
        ap.error("unsafe output path")
    out.mkdir(parents=True, exist_ok=False)
    params = dict(started=now(), argv=sys.argv if argv is None else ["baselines", *map(str, argv)],
                  python=sys.version, host=platform.node(), cwd=str(Path.cwd()), fields=FIELDS,
                  lsf={k: os.getenv(k) for k in ("LSB_JOBID", "LSB_DJOB_NUMPROC", "LSB_QUEUE", "CONDA_PREFIX")},
                  status="FAILED")
    try:
        inputs = {"features": args.features, "config": args.config, "baselines": Path(__file__)}
        hashes = {name: digest(path) for name, path in inputs.items()}
        params["sha256"] = hashes
        with (out/"INPUT_MANIFEST.tsv").open("x", encoding="utf-8", newline="") as stream:
            w = csv.writer(stream, delimiter="\t", lineterminator="\n")
            w.writerow(["role", "path", "bytes", "sha256"])
            w.writerows((k, v.resolve(), v.stat().st_size, hashes[k]) for k, v in inputs.items())
        shutil.copyfile(__file__, out/"baselines.py")
        shutil.copyfile(args.config, out/"defaults.toml")
        config = tomllib.loads((out/"defaults.toml").read_text(encoding="utf-8"))
        params["benchmark"] = config["benchmark"]
        params["overlap"] = config["overlap"]
        params["events"] = generate(args.features, out, config)
        if any(digest(v) != hashes[k] for k, v in inputs.items()):
            raise ValueError("input changed during baseline evaluation")
        params["status"] = "OK"
        return 0
    except Exception as exc:
        params["error"] = repr(exc)
        raise
    finally:
        params["finished"] = now()
        (out/"PARAMETERS.json").write_text(json.dumps(params, indent=2)+"\n", encoding="utf-8")
        (out/"run.log").write_text(f"{params['finished']} {params['status']} {params.get('error', '')}\n",
                                   encoding="utf-8")
        (out/"SHA256SUMS.txt").write_text("".join(f"{digest(p)}  {p.name}\n" for p in sorted(out.iterdir())),
                                          encoding="utf-8")


if __name__ == "__main__":
    sys.exit(main())
