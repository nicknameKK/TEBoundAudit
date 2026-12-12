"""Standalone Tier 1 scorer. No imports from the inference pipeline."""
import argparse
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import random
import shutil
from statistics import NormalDist
import sys
import tomllib


SWALLOW = "TE_SWALLOWED_EXON"
SPLIT = "TE_SPLIT_GENE"
TRUNC = "MASKING_TRUNCATED_GENE"
PURE = "PURE_TE_MISANNOTATED_AS_GENE"
GENUINE = "GENUINE_TE_EXONIZATION"
CLEAN = "CLEAN_INTACT_BOUNDARY"
ABSTAIN = "AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE"
ARTIFACTS = (SWALLOW, SPLIT, TRUNC, PURE)
LABELS = ARTIFACTS + (GENUINE, CLEAN, ABSTAIN)
BINARY = ("PURGE", "KEEP")
TRUTH = dict(zip((f"{i:02d}" for i in range(1, 13)),
                 (SWALLOW, SWALLOW, SPLIT, TRUNC, PURE, GENUINE, CLEAN, CLEAN,
                  ABSTAIN, ABSTAIN, ABSTAIN, ABSTAIN), strict=True))
REASONS = {"09": "te_exon_lacks_transcript_evidence", "10": "assembly_n_gap_in_locus",
           "11": "homology_transcript_conflict", "12": "te_domestication_conflict"}
NA = "NA"


def wilson(k, n, level=0.95):
    if not n:
        return NA, NA
    z = NormalDist().inv_cdf((1 + level) / 2)
    p = k / n
    denom = 1 + z*z/n
    center = (p + z*z/(2*n)) / denom
    width = z * math.sqrt(p*(1-p)/n + z*z/(4*n*n)) / denom
    return 0.0 if not k else center-width, 1.0 if k == n else center+width


def ratio(k, n, level):
    return (k/n if n else NA, *wilson(k, n, level))


def percentile(sorted_values, probability):
    if not sorted_values:
        return NA
    position = (len(sorted_values)-1) * probability
    lo = math.floor(position)
    hi = math.ceil(position)
    return sorted_values[lo] + (position-lo)*(sorted_values[hi]-sorted_values[lo])


def bootstrap(events, labels, cfg):
    """Resample whole source templates, preserving all within-template pairs."""
    groups = defaultdict(Counter)
    for e in events:
        groups[e["template_id"]][e["target"], e["label"]] += 1
    blocks = [groups[k] for k in sorted(groups)]
    rng = random.Random(cfg["seed"])
    scores = {c: [] for c in labels}
    for _ in range(cfg["bootstrap_replicates"]):
        matrix = Counter()
        for block in rng.choices(blocks, k=len(blocks)):
            matrix.update(block)
        for c in labels:
            denom = sum(matrix[c, x] + matrix[x, c] for x in labels)
            if denom:
                scores[c].append(2*matrix[c, c]/denom)
    alpha = (1-cfg["ci_level"])/2
    intervals = {}
    for label, values in scores.items():
        values.sort()
        intervals[label] = percentile(values, alpha), percentile(values, 1-alpha), len(values)
    return intervals


def table(path, fields, rows):
    with path.open("x", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n", quoting=csv.QUOTE_NONE,
                            quotechar=None)
        writer.writerow(fields.split())
        writer.writerows(rows)


def read_table(path, truth, binary, errors):
    role = "truth" if truth else "predictions"
    required = {"event_id", "gene_ids", "seqid"}
    required.update(("scenario", "template_id", "expected_label", "expected_reason_code")
                    if truth else ("label", "reason_code"))
    data = {}
    members = {}
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        cols = reader.fieldnames or []
        if not required.issubset(cols) or len(set(cols)) != len(cols):
            errors.append((role, ".", "invalid_header", ",".join(sorted(required-set(cols))) or "duplicate"))
            return data
        for row in reader:
            key = row["event_id"] or "."
            if None in row or None in row.values() or key == "." or row["seqid"] in ("", "."):
                errors.append((role, key, "malformed_row", reader.line_num))
                continue
            if key in data:
                errors.append((role, key, "duplicate_event", reader.line_num))
                continue
            try:
                genes = json.loads(row["gene_ids"])
                if (not isinstance(genes, list) or not genes or
                        any(not isinstance(g, str) or g in ("", ".") for g in genes)
                        or len(set(genes)) != len(genes)):
                    raise ValueError()
            except ValueError:
                errors.append((role, key, "invalid_gene_ids", reader.line_num))
                continue
            row["gene_ids"] = genes
            for gene in genes:
                previous = members.setdefault((row["seqid"], gene), key)
                if previous != key:
                    errors.append((role, key, "reused_member", previous))
            if truth:
                s = row["scenario"].zfill(2)
                row["scenario"] = s
                if (s not in TRUTH or TRUTH[s] != row["expected_label"] or
                        (row["expected_reason_code"] or ".") != REASONS.get(s, ".") or
                        row["template_id"] in ("", ".")):
                    errors.append((role, key, "invalid_truth", reader.line_num))
            else:
                label = row["label"]
                reason = row["reason_code"] or "."
                if label not in (BINARY if binary else LABELS):
                    errors.append((role, key, "invalid_label", label))
                if (label == ABSTAIN) != (reason != ".") or any(c in reason for c in ",;| "):
                    errors.append((role, key, "invalid_reason", reader.line_num))
            data[key] = row
    if not data:
        errors.append((role, ".", "empty_table", 0))
    return data


def reconcile(truth, pred, errors):
    for key in sorted(truth.keys() - pred.keys()):
        errors.append(("predictions", key, "missing_event", "."))
    for key in sorted(pred.keys() - truth.keys()):
        errors.append(("predictions", key, "extra_event", "."))
    for key in sorted(pred.keys() & truth.keys()):
        for field in ("seqid", "gene_ids"):
            if pred[key][field] != truth[key][field]:
                errors.append(("predictions", key, "cluster_mismatch", field))


def compare(t, p, binary):
    s = t["scenario"]
    target = t["expected_label"]
    if binary:
        target = "PURGE" if target in (SWALLOW, PURE) else "KEEP"
    label = p["label"]
    purge = label in (SWALLOW, PURE, "PURGE")
    flags = []
    if s in ("06", "12") and purge:
        flags.append("false_purge")
    if s in ("07", "08") and label in (*ARTIFACTS, "PURGE"):
        flags.append("false_artifact" if not binary else "control_purge")
    if s == "08" and label == SPLIT:
        flags.append("tandem_false_split")
    if s in REASONS and label in (*ARTIFACTS, GENUINE, "PURGE"):
        flags.append("forced_call" if not binary else "abstention_control_purge")
    return dict(event_id=t["event_id"], scenario=s, template_id=t["template_id"], seqid=t["seqid"],
                gene_ids=json.dumps(t["gene_ids"], ensure_ascii=False, separators=(",", ":")),
                expected_label=t["expected_label"], target=target, label=label, correct=int(label == target),
                expected_reason_code=t["expected_reason_code"] or ".", reason_code=p["reason_code"] or ".",
                correct_reason=int(p["reason_code"] == REASONS[s]) if s in REASONS and not binary else NA,
                redlines=",".join(flags) or ".")


def score(out, events, binary, cfg):
    level = cfg["ci_level"]
    labels = BINARY if binary else LABELS
    matrix = Counter((e["target"], e["label"]) for e in events)
    red = [e for e in events if e["redlines"] != "."]
    for name, rows in (("events", events), ("redlines", red)):
        table(out / (name + ".tsv"), " ".join(events[0]), (row.values() for row in rows))
    table(out/"confusion_matrix.tsv", "truth " + " ".join(labels),
          ((c, *(matrix[c, pred] for pred in labels)) for c in labels))
    intervals = bootstrap(events, labels, cfg)
    by_class = []
    for c in labels:
        tp = matrix[c, c]
        fp = sum(matrix[x, c] for x in labels if x != c)
        fn = sum(matrix[c, x] for x in labels if x != c)
        denom = 2*tp + fp + fn
        by_class.append((c, tp, fp, fn, *ratio(tp, tp+fp, level), *ratio(tp, tp+fn, level),
                         2*tp/denom if denom else NA, *intervals[c]))
    table(out/"per_class.tsv", "label tp fp fn precision precision_low precision_high recall recall_low "
          "recall_high f1 f1_low f1_high bootstrap_valid", by_class)
    metrics = []
    def rate(name, subset, condition, group="all"):
        k = sum(bool(condition(e)) for e in subset)
        n = len(subset)
        metrics.append((name, group, k, n, *ratio(k, n, level)))

    def select(*scenarios):
        return [e for e in events if e["scenario"] in scenarios]

    def purge(e):
        return e["label"] in (SWALLOW, PURE, "PURGE")

    def abstain(e):
        return e["label"] == ABSTAIN

    rate("accuracy", events, lambda e: e["correct"])
    rate("false_purge", select("06", "12"), purge)
    for s in ("06", "12"):
        rate("false_purge", select(s), purge, s)
    rate("control_purge", select("07", "08"), purge)
    for s in TRUTH:
        rate("scenario_accuracy", select(s), lambda e: e["correct"], s)
    if not binary:
        rate("false_artifact", select("07", "08"), lambda e: e["label"] in ARTIFACTS)
        rate("tandem_paralog_false_split", select("08"), lambda e: e["label"] == SPLIT)
        rate("abstention", events, abstain)
        rate("unexpected_abstention", [e for e in events if e["scenario"] not in REASONS], abstain)
        for s in TRUTH:
            rate("abstention_by_scenario", select(s), abstain, s)
        for c in LABELS:
            rate("abstention_by_class", [e for e in events if e["target"] == c], abstain, c)
        abstentions = [e for e in events if abstain(e)]
        for reason in sorted(set(REASONS.values()) | {e["reason_code"] for e in abstentions}):
            def counted(e):
                return e["reason_code"] == reason
            rate("abstention_by_reason", events, counted, reason)
            rate("fraction_of_abstentions", abstentions, counted, reason)
        for s in REASONS:
            rate("forced_call", select(s), lambda e: e["label"] in (*ARTIFACTS, GENUINE), s)
            rate("incorrect_clean", select(s), lambda e: e["label"] == CLEAN, s)
            rate("reason_accuracy", select(s), lambda e: e["correct_reason"], s)
    else:
        # KEEP cannot distinguish a clean prediction from abstention.
        for name in ("false_artifact", "tandem_paralog_false_split", "abstention"):
            metrics.append((name, "all", NA, NA, NA, NA, NA))
        for s in REASONS:
            rate("abstention_control_purge", select(s), purge, s)
    by_template = defaultdict(lambda: defaultdict(list))
    for e in select("06", "09"):
        by_template[e["template_id"]][e["scenario"]].append(e)
    pairs = []
    for template, subsets in sorted(by_template.items()):
        pos, neg = subsets["06"], subsets["09"]
        ok_pos = sum(e["correct"] for e in pos)
        ok_neg = sum(e["correct"] and (binary or e["correct_reason"]) for e in neg)
        both = int(ok_pos == len(pos) and ok_neg == len(neg)) if pos and neg else NA
        pairs.append((template, len(pos), len(neg), ok_pos, ok_neg, both))
    table(out/"paired_templates.tsv", "template_id n06 n09 correct06 correct09 all_correct", pairs)
    rate("paired_all_correct", [r for r in pairs if r[-1] != NA], lambda r: r[-1])
    rate("template_all_correct", list({e["template_id"] for e in events}),
         lambda t: all(e["correct"] for e in events if e["template_id"] == t))
    table(out/"metrics.tsv", "metric group numerator denominator value ci_low ci_high", metrics)
    counts = Counter(e["scenario"] for e in events)
    return dict(kind=cfg["kind"], mode="binary" if binary else "seven_class",
                n_events=len(events), n_templates=len({e["template_id"] for e in events}),
                scenario_counts=counts, sufficient_counts=all(counts[s] >= cfg["events_per_scenario"] for s in TRUTH),
                redline_events=len(red), redline_pass=not red, errors=sum(1-e["correct"] for e in events),
                primary_metrics={m: v for m, g, k, n, v, l, h in metrics if g == "all"})


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def now():
    return datetime.now(timezone.utc).isoformat()


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__)
    for name in ("truth", "predictions", "config", "out"):
        ap.add_argument("--"+name, type=Path, required=True)
    ap.add_argument("--binary", action="store_true", help="Compare PURGE vs KEEP")
    args = ap.parse_args(argv)
    out = args.out.absolute()
    if ".." in out.parts or any(p.is_symlink() for p in (out, *out.parents)):
        ap.error("unsafe output path")
    out.mkdir(parents=True, exist_ok=False)
    params = dict(started=now(), argv=sys.argv if argv is None else ["score", *map(str, argv)],
                  python=sys.version, host=platform.node(), cwd=str(Path.cwd()), binary=args.binary,
                  lsf={k: os.getenv(k) for k in ("LSB_JOBID", "LSB_DJOB_NUMPROC", "LSB_QUEUE", "CONDA_PREFIX")},
                  ci="Wilson for rates, percentile bootstrap by template_id for F1",
                  binary_truth="PURGE for TE_SWALLOWED_EXON or PURE_TE_MISANNOTATED_AS_GENE, KEEP otherwise",
                  status="FAILED")
    try:
        inputs = {"truth": args.truth, "predictions": args.predictions, "config": args.config,
                  "scorer": Path(__file__)}
        hashes = {name: digest(path) for name, path in inputs.items()}
        params["sha256"] = hashes
        table(out/"INPUT_MANIFEST.tsv", "role path bytes sha256",
              ((k, v.resolve(), v.stat().st_size, hashes[k]) for k, v in inputs.items()))
        shutil.copyfile(__file__, out/"score.py")
        shutil.copyfile(args.config, out/"defaults.toml")
        cfg = tomllib.loads((out/"defaults.toml").read_text(encoding="utf-8"))["benchmark"]
        params["benchmark"] = cfg
        errors = []
        truth = read_table(args.truth, True, args.binary, errors)
        pred = read_table(args.predictions, False, args.binary, errors)
        reconcile(truth, pred, errors)
        table(out/"integrity_errors.tsv", "source event_id error detail", errors)
        if errors:
            params["integrity_errors"] = len(errors)
            raise ValueError(f"{len(errors)} integrity error(s), see {out}/integrity_errors.tsv")
        events = [compare(truth[k], pred[k], args.binary) for k in sorted(truth)]
        summary = score(out, events, args.binary, cfg)
        if any(digest(v) != hashes[k] for k, v in inputs.items()):
            raise ValueError("input changed during scoring")
        (out/"summary.json").write_text(json.dumps(summary, indent=2)+"\n", encoding="utf-8")
        params["status"] = "OK"
        print(json.dumps(summary))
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
