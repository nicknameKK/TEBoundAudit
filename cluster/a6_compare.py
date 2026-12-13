"""Independent a5 -> a6 B-arm safety comparison, run with RUN PRIOR.

Inputs are immutable. The predictor uses ONLY the old structural candidate type
and a5 per-sample replaced/novel junction counts. It never imports inference
code or uses a6 flags to predict a veto.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import tempfile
from urllib.parse import unquote


CHROMS = tuple(f"Chr{i}" for i in range(1, 10))
SPLIT, TRUNC = "TE_SPLIT_GENE", "MASKING_TRUNCATED_GENE"
CANDIDATES = {TRUNC, SPLIT}
ABSTAIN = "AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE"
LABELS = ("TE_SWALLOWED_EXON", SPLIT, TRUNC, "PURE_TE_MISANNOTATED_AS_GENE",
          "GENUINE_TE_EXONIZATION", "CLEAN_INTACT_BOUNDARY", ABSTAIN)
RECOVERY = "RNA_SUPPORTED_RECOVERY"
REASON = "homology_transcript_conflict"
VETO = "original_splice_veto"
OLD_FLAG = "competing_original_splice"
DECISIONS = ("label", "reason_code", "protected", "mechanism_tag", "fix_id", "evidence_flags")
SAMPLE_FIELDS = ("event_id", "seqid", "genes", "recovery_candidate", "a5_label", "a5_fix_id",
                 "a5_draft_review", "sample", "library_strand", "supported", "replaced_junctions0",
                 "original_reads", "novel_junctions0", "novel_reads", "min_novel_reads",
                 "no_novel_junctions", "blocking_junctions0", "blocking_original_reads",
                 "blocking_ratios", "veto")
LINK_FIELDS = ("event_id", "seqid", "genes", "sample", "library_strand", "start0", "end0",
               "orig_reads", "min_novel_reads", "ratio", "conflict")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def array(value):
    result = [] if value in (".", "") else json.loads(value)
    require(isinstance(result, list), "Expected a TSV array")
    return result


def packed(value):
    return json.dumps(value, ensure_ascii=False, separators=(",", ":"), allow_nan=False)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def fingerprint(record):
    return hashlib.sha256(packed(sorted(record.items())).encode("utf8")).digest()


def table(path, rows, fields=None):
    fields = fields or list(rows[0])
    with path.open("x", encoding="utf8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(fields)
        for row in rows:
            w.writerow(["." if x is None else packed(x) if isinstance(x, (bool, list, tuple, dict)) else x
                        for x in (row[k] for k in fields)])


class Inputs:
    def __init__(self):
        self.files = {}

    def record(self, path):
        if path not in self.files:
            self.files[path] = dict(path=str(path), bytes=path.stat().st_size, sha256=digest(path))
        return path

    def rows(self, path):
        with self.record(path).open(encoding="utf8", newline="") as f:
            data = csv.DictReader(f, delimiter="\t")
            require(data.fieldnames and len(set(data.fieldnames)) == len(data.fieldnames), f"Bad header {path}")
            for row in data:
                require(None not in row and None not in row.values(), f"Malformed row {path}")
                yield row

    def index(self, path, keys=("event_id",), hashed=False):
        by_key = {}
        for r in self.rows(path):
            key = tuple(r[k] for k in keys)
            require(all(v and v != "." for v in key), f"Empty key in {path}")
            if len(keys) == 1:
                key = key[0]
            require(key not in by_key, f"Duplicate key {key} in {path}")
            by_key[key] = fingerprint(r) if hashed else r
        return by_key


def gff_index(path):
    """Check the exported gene, mRNA, exon and phased CDS block of every fix.

    Preserve feature order and every attribute in the digest. Comments and
    inter-record whitespace are not features.
    """
    records, seen = {}, set()
    with path.open(encoding="utf8") as f:
        require(f.readline().rstrip() == "##gff-version 3", f"Invalid GFF3 header {path}")
        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\r\n").split("\t")
            require(len(fields) == 9, f"Malformed GFF3 {path}")
            meta = dict(item.split("=", 1) for item in fields[8].split(";") if item)
            if fields[2] == "gene":
                eid = meta["event_id"]
                require(eid not in records and meta["ID"] not in seen, f"Repeated GFF3 draft {eid}")
                seen.add(meta["ID"])
                records[eid] = dict(fix_id=meta["ID"], seqid=fields[0], strand=fields[6],
                                    gene_ids=[unquote(g) for g in meta["Derives_from"].split(",")],
                                    draft_review=meta["draft_review"], features=[])
                require(meta["status"] == "review_only", f"Unexpected GFF3 status {eid}")
            require(records and fields[2] in ("gene", "mRNA", "exon", "CDS"), f"Unknown GFF3 feature {path}")
            item = records[eid]
            require((fields[0], fields[6]) == (item["seqid"], item["strand"]), "Mixed GFF3 draft "+eid)
            if fields[2] != "gene":
                parent = item["fix_id"] if fields[2] == "mRNA" else item["fix_id"]+".t"
                require(meta["Parent"] == parent, "Invalid draft Parent "+eid)
                if fields[2] == "mRNA":
                    require(meta["ID"] == item["fix_id"]+".t", "Invalid draft transcript "+eid)
            item["features"].append(fields)
    for eid, record in records.items():
        block = record.pop("features")
        require(len(block) >= 4 and len(block) % 2 == 0 and block[1][2] == "mRNA"
                and block[0][3:5] == block[1][3:5], "Incomplete GFF3 block "+eid)
        intervals, bp = [], 0
        for exon, cds in zip(block[2::2], block[3::2], strict=True):
            a, b = int(cds[3])-1, int(cds[4])
            require(0 <= a < b and exon[2] == "exon" and cds[2] == "CDS" and exon[3:5] == cds[3:5]
                    and int(cds[7]) == (-bp) % 3, "Invalid draft CDS "+eid)
            bp += b-a
            intervals.append([a, b])
        require(intervals == sorted(intervals, reverse=record["strand"] == "-")
                and int(block[0][3])-1 == min(x for x, _ in intervals)
                and int(block[0][4]) == max(y for _, y in intervals), "Draft span/order "+eid)
        record.update(cds0=intervals, sha256=hashlib.sha256(
            "".join("\t".join(r)+"\n" for r in block).encode("utf8")).hexdigest())
    return records


def safety_reads(original, novel):
    """Integer form of the inclusive 10% gate, with no pooling of samples."""
    minimum = min(novel, default=0)
    return minimum, [(i, n, n/(n+minimum), 9*n >= minimum)
                     for i, n in enumerate(original) if n >= 3]


def parse_sample(row, sample):
    """Independently recompute every sufficiently supported original junction."""
    eid, sid = row["event_id"], sample["sample"]
    require(array(sample["genes"]) == array(row["gene_ids"]) and
            all(row[k] == sample[k] for k in ("event_id", "seqid", "strand")),
            f"Sample identity changed {eid} {sid}")
    lost, original, novel0, novel = (array(sample[k]) for k in
                                    ("replaced_junctions0", "original_reads", "novel_junctions0", "novel_reads"))
    require(all(type(v) is int and v >= 0 for v in original+novel) and
            len(original) == len(lost) and len(novel) == len(novel0) and
            all(len(j) == 2 and 0 <= j[0] < j[1] for j in lost+novel0) and
            len({tuple(j) for j in lost+novel0}) == len(lost)+len(novel0), f"Invalid junction counts {eid} {sid}")
    require(novel0 == array(row["draft_novel_introns0"]), f"Draft junction order changed {eid} {sid}")
    minimum, tests = safety_reads(original, novel)
    info = dict(event_id=eid, seqid=row["seqid"], genes=array(row["gene_ids"]), sample=sid,
                library_strand=sample["library_strand"])
    links = [dict(**info, start0=lost[i][0], end0=lost[i][1], orig_reads=n,
                  min_novel_reads=minimum, ratio=ratio, conflict=hit) for i, n, ratio, hit in tests]
    blocks = [j for j in links if j["conflict"]]
    detail = dict(**info, recovery_candidate=row["recovery_candidate"], a5_label=row["label"],
                  a5_fix_id=row["fix_id"], a5_draft_review=row["draft_review"],
                  supported=sample["supported"], replaced_junctions0=lost, original_reads=original,
                  novel_junctions0=novel0, novel_reads=novel, min_novel_reads=minimum,
                  no_novel_junctions=not novel, blocking_junctions0=[[j["start0"], j["end0"]] for j in blocks],
                  blocking_original_reads=[j["orig_reads"] for j in blocks],
                  blocking_ratios=[j["ratio"] for j in blocks], veto=bool(blocks))
    return detail, links


def check_links(path, src, expected, errors):
    """The production trace is a cross-check, never the source of a predicted veto."""
    def key(r):
        return r["event_id"], r["sample"], int(r["start0"]), int(r["end0"])
    wanted = {key(r): r for r in expected}
    require(len(wanted) == len(expected), "Repeated independent junction key")
    for row in src.rows(path):
        k = key(row)
        test = wanted.pop(k, None)
        if test is None:
            errors[k[0]].append(f"unexpected trace {k[1:]}")
            continue
        if (int(row["orig_reads"]) != test["orig_reads"] or
                int(row["min_novel_reads"]) != test["min_novel_reads"] or
                not math.isclose(float(row["ratio"]), test["ratio"], abs_tol=1e-12) or
                row["conflict"] != packed(test["conflict"])):
            errors[k[0]].append(f"incorrect trace {k[1:]}")
    for k in wanted:
        errors[k[0]].append(f"missing trace {k[1:]}")


def verify_gff(call, block):
    if not block:
        return call["fix_id"] == "."
    return (call["fix_id"] == block["fix_id"] and call["seqid"] == block["seqid"]
            and call["strand"] == block["strand"] and array(call["gene_ids"]) == block["gene_ids"]
            and call["protected"] == "false" and call["draft_review"] == block["draft_review"])


def compare_event(old, new, prior_gff, current_gff, samples, errors):
    blockers = [s for s in samples if s["veto"]]
    veto = bool(blockers)
    expected = {k: old[k] for k in DECISIONS}
    flags = set(array(old["evidence_flags"]))
    if veto:
        expected.update(label=ABSTAIN, reason_code=REASON, protected="true", mechanism_tag=".", fix_id=".")
        flags.update((OLD_FLAG, VETO))
    if old.keys() != new.keys():
        errors.append("audit schema changed")
    changed = sorted(k for k in old if old[k] != new.get(k) and k != "config_sha256")
    for k in old:
        if k in ("config_sha256", "evidence_flags"):
            continue
        if new.get(k) != expected.get(k, old[k]):
            errors.append("unexpected "+k)
    emitted = array(new["evidence_flags"])
    if set(emitted) != flags or len(set(emitted)) != len(emitted):
        errors.append("unexpected evidence_flags")
    if not verify_gff(old, prior_gff) or not verify_gff(new, current_gff):
        errors.append("GFF and audit disagree")
    if bool(current_gff) != (bool(prior_gff) and not veto):
        errors.append("incorrect export decision")
    if prior_gff and current_gff and prior_gff["sha256"] != current_gff["sha256"]:
        errors.append("retained GFF features changed")
    if prior_gff:
        outcome = "retained" if current_gff else "withdrawn_by_gate" if veto else "unexpected_loss"
    else:
        outcome = "unexpected_gain" if current_gff else "not_exported"
    row = dict(event_id=old["event_id"], seqid=old["seqid"], start0=old["start0"], end0=old["end0"],
               strand=old["strand"], gene_ids=array(old["gene_ids"]), recovery_candidate=old["recovery_candidate"],
               has_replacements=any(s["replaced_junctions0"] for s in samples),
               samples_checked=len(samples), predicted_veto=veto,
               blocking_samples=[s["sample"] for s in blockers],
               n_blocking_junction_observations=sum(len(s["blocking_junctions0"]) for s in blockers),
               expected_label=expected["label"], expected_reason_code=expected["reason_code"],
               changed_fields=changed, disposition=outcome, matches_prediction=not errors)
    for version, call, block in (("a5", old, prior_gff), ("a6", new, current_gff)):
        for k in (*DECISIONS, "draft_review", "draft_rna_samples"):
            row[f"{version}_{k}"] = call[k]
        row[version+"_exported"] = bool(block)
        row[version+"_gff_sha256"] = block["sha256"] if block else None
        row[version+"_draft_cds0"] = block["cds0"] if block else None
    return row


def compare_chromosome(src, seqid, prior, run, fingerprints, gffs, result):
    olddir, newdir = (root/seqid/"B/result" for root in (prior, run))
    old, new = (src.index(folder/"audit.tsv") for folder in (olddir, newdir))
    require(old and old.keys() == new.keys(), "Event roster changed "+seqid)
    for version, records in (("a5", old), ("a6", new)):
        for eid, r in records.items():
            require(r["seqid"] == seqid and r["label"] in LABELS, "Misplaced/unknown event "+eid)
            require(fingerprints[version].pop(eid, None) == fingerprint(r),
                    f"Genome vs chromosome mismatch {version} {eid}")
    errors = result["errors"]
    prior_rows = src.index(olddir/"draft_support.tsv", ("event_id", "sample"))
    current_rows = src.index(newdir/"draft_support.tsv", ("event_id", "sample"))
    for eid, sample in prior_rows.keys() | current_rows.keys():
        require(eid in old, "Foreign sample event "+eid)
        if prior_rows.get((eid, sample)) != current_rows.get((eid, sample)):
            errors[eid].append("input evidence changed "+sample)
    by_event = defaultdict(list)
    links = []
    for (eid, sample), evidence in sorted(prior_rows.items()):
        call = old[eid]
        if call["recovery_candidate"] not in CANDIDATES:
            continue
        detail, endpoints = parse_sample(call, evidence)
        by_event[eid].append(detail)
        links.extend(endpoints)
        result["samples"].append(detail)
    check_links(newdir/"original_splice_conflicts.tsv", src, links, errors)
    result["links"].extend(links)
    for eid, call in old.items():
        details = by_event[eid]
        if call["recovery_candidate"] in CANDIDATES:
            require(details and Counter(d["sample"] for d in details) == Counter(array(call["rna_sample_order"])),
                    "Incomplete candidate library matrix "+eid)
            require(len({packed(d["replaced_junctions0"]) for d in details}) == 1,
                    "Sample-specific replacement list "+eid)
        result["events"].append(compare_event(call, new[eid], gffs["a5"].get(eid), gffs["a6"].get(eid),
                                               details, errors[eid]))


def group_summary(events):
    before = [r for r in events if r["a5_exported"]]
    recovery = [r for r in before if r["a5_draft_review"] == RECOVERY]
    candidates = [r for r in events if r["recovery_candidate"] in CANDIDATES]
    gates = [r for r in candidates if r["predicted_veto"]]
    def disposition(rows):
        return dict(total=len(rows), retained=sum(r["a6_exported"] for r in rows),
                    withdrawn=sum(not r["a6_exported"] for r in rows),
                    predicted_veto=sum(r["predicted_veto"] for r in rows),
                    verified=sum(r["matches_prediction"] for r in rows),
                    by_a5_label=Counter(r["a5_label"] for r in rows),
                    by_a6_label=Counter(r["a6_label"] for r in rows))
    summary = dict(events=len(events), candidates=len(candidates),
                   with_replacements=sum(r["has_replacements"] for r in candidates),
                   predicted_veto=len(gates), veto_by_candidate=Counter(r["recovery_candidate"] for r in gates),
                   veto_already_abstained=sum(r["a5_label"] == ABSTAIN for r in gates),
                   veto_sample_pairs=sum(len(r["blocking_samples"]) for r in gates),
                   veto_junction_observations=sum(r["n_blocking_junction_observations"] for r in gates),
                   prior_exports=disposition(before), prior_recovery_exports=disposition(recovery),
                   compared=len(events), verified=sum(r["matches_prediction"] for r in events),
                   label_changes=sum(r["a5_label"] != r["a6_label"] for r in events),
                   reason_changes=sum(r["a5_reason_code"] != r["a6_reason_code"] for r in events))
    for version in ("a5", "a6"):
        labels = Counter(r[version+"_label"] for r in events)
        reasons = Counter(r[version+"_reason_code"] for r in events if r[version+"_label"] == ABSTAIN)
        supported = [r for r in events if r[version+"_draft_review"] == RECOVERY]
        summary[version] = dict(labels={k: labels[k] for k in LABELS}, abstentions=labels[ABSTAIN],
                                abstention_rate=labels[ABSTAIN]/len(events), reasons=reasons,
                                protected=sum(r[version+"_protected"] == "true" for r in events),
                                exported=sum(r[version+"_exported"] for r in events),
                                recovery_all=len(supported),
                                recovery_exported=sum(r[version+"_exported"] for r in supported))
    summary["abstention_delta"] = summary["a6"]["abstentions"] - summary["a5"]["abstentions"]
    summary["abstention_rate_delta"] = summary["abstention_delta"]/len(events)
    return summary


def distribution(report, field):
    records = []
    for seqid, group in [("ALL", report), *report["chromosomes"].items()]:
        a, b = group["a5"][field], group["a6"][field]
        for key in LABELS if field == "labels" else sorted(set(a) | set(b)):
            n, m = a.get(key, 0), b.get(key, 0)
            records.append(dict(seqid=seqid, category=key, denominator=group["events"],
                                a5_count=n, a6_count=m, delta=m-n, a5_event_fraction=n/group["events"],
                                a6_event_fraction=m/group["events"]))
    return records


def write_comparison(out, src, result):
    events = result["events"]
    issues = [dict(event_id=e, issue=issue) for e, messages in sorted(result["errors"].items())
              for issue in messages]
    prior = [r for r in events if r["a5_exported"]]
    recovery = [r for r in prior if r["a5_draft_review"] == RECOVERY]
    recovery_ids = {r["event_id"] for r in recovery}
    samples = result["samples"]
    report = group_summary(events)
    report.update(status="FAIL" if issues else "PASS", issues=len(issues),
                  chromosomes={c: group_summary([r for r in events if r["seqid"] == c]) for c in CHROMS},
                  prior_recovery_veto_ids=[r["event_id"] for r in recovery if r["predicted_veto"]],
                  prior_recovery_withdrawn_ids=[r["event_id"] for r in recovery if not r["a6_exported"]],
                  prior_exports_withdrawn_ids=[r["event_id"] for r in prior if not r["a6_exported"]],
                  prior_recovery_samples_checked=sum(r["event_id"] in recovery_ids for r in samples),
                  candidate_samples_checked=len(samples), junctions_ge3=len(result["links"]),
                  audit_arm="B", predictor="a5 recovery_candidate and per-library B/result/draft_support.tsv",
                  thresholds=dict(min_original_reads=3, min_original_fraction=0.10,
                                  formula="original / (original + minimum novel), minimum defaults to zero"),
                  denominator="Same formal genome-wide B events, verified against each chromosome audit",
                  verification="Each original export checked against a6 audit, evidence flags and complete GFF block. "
                               "A predicted veto withdraws the draft even if another library supports recovery. "
                               "Candidate support and actual export are counted separately.")
    table(out/"events.tsv", events)
    table(out/"prior_proposals.tsv", prior, list(events[0]))
    table(out/"prior_recovery.tsv", recovery, list(events[0]))
    table(out/"veto_events.tsv", [r for r in events if r["predicted_veto"]], list(events[0]))
    table(out/"prior_recovery_samples.tsv", [s for s in samples if s["event_id"] in recovery_ids], SAMPLE_FIELDS)
    table(out/"blocking_samples.tsv", [s for s in samples if s["veto"]], SAMPLE_FIELDS)
    table(out/"original_junctions.tsv", result["links"], LINK_FIELDS)
    table(out/"labels.tsv", distribution(report, "labels"))
    table(out/"abstentions.tsv", distribution(report, "reasons"),
          ("seqid", "category", "denominator", "a5_count", "a6_count", "delta",
           "a5_event_fraction", "a6_event_fraction"))
    changes = Counter((r["a5_label"], r["a6_label"]) for r in events)
    table(out/"transitions.tsv", [dict(a5_label=a, a6_label=b, events=changes[a, b])
                                  for a in LABELS for b in LABELS])
    table(out/"validation_errors.tsv", issues, ("event_id", "issue"))
    table(out/"INPUT_MANIFEST.tsv", [src.files[p] for p in sorted(src.files)])
    (out/"summary.json").write_text(json.dumps(report, indent=2, ensure_ascii=False)+"\n", encoding="utf8")
    files = sorted(out.iterdir())
    (out/"SHA256SUMS.txt").write_text("".join(f"{digest(p)}  {p.name}\n" for p in files), encoding="utf8")
    return report


def compare(run, prior):
    csv.field_size_limit(max(csv.field_size_limit(), 64 << 20))
    run, prior = (p.resolve(strict=True) for p in (run, prior))
    require(run != prior, "Comparison requires two different runs")
    src = Inputs()
    src.record(Path(__file__).resolve())
    hashes, gffs = {}, {}
    for version, root in (("a5", prior), ("a6", run)):
        merged = root/"genome/B"
        hashes[version] = src.index(merged/"audit.tsv", hashed=True)
        gffs[version] = gff_index(src.record(merged/"proposed_fixes.gff3"))
        require(gffs[version].keys() <= hashes[version].keys(), "Unowned GFF export "+version)
    require(hashes["a5"].keys() == hashes["a6"].keys(), "Different formal B denominators")
    result = dict(events=[], samples=[], links=[], errors=defaultdict(list))
    for seqid in CHROMS:
        compare_chromosome(src, seqid, prior, run, hashes, gffs, result)
    require(not any(hashes.values()), "Unmatched merged events")
    destination = run/"comparison"
    require(not destination.is_symlink(), "Comparison destination is a symlink")
    destination.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=run, prefix=".comparison-") as tmp:
        out = Path(tmp)
        report = write_comparison(out, src, result)
        for p in sorted(out.iterdir(), key=lambda path: path.name == "SHA256SUMS.txt"):
            p.chmod(0o444)
            p.replace(destination/p.name)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("prior", type=Path)
    args = parser.parse_args()
    report = compare(args.run, args.prior)
    print(packed({k: v for k, v in report.items() if k != "chromosomes"}))
    return int(report["status"] != "PASS")


if __name__ == "__main__":
    raise SystemExit(main())
