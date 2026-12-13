"""Validate and merge nine a6 B results against the frozen a5 B roster.

Usage: python cluster/a6_merge.py RUN PRIOR
The A arm and prior files are never written. Outputs are regular 0444 files.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
import json
from pathlib import Path
import tempfile

if __package__:
    from . import a5_merge as a5
else:
    import a5_merge as a5


REVIEW_FIELDS = (
    "seqid event_id gene_ids label fix_id draft_review split_subtype draft_added_bp draft_lost_bp "
    "added_te_bp new_junctions novel_reads_all_zero maximum_per_new_junction "
    "maximum_per_replaced_junction samples_meeting_evidence competing_original_samples evidence_flags"
).split()
CONFLICT_FIELDS = "event_id sample start0 end0 orig_reads min_novel_reads ratio conflict".split()
IDENTITY = ("event_id", "sample_id", "assembly_id", "seqid", "strand", "start0", "end0",
            "parent_event_id", "gene_ids", "transcript_ids", "rna_sample_order")


def regular(root, relative):
    """Reject symlinked components in source bundles, including the final file."""
    path = root
    for part in Path(relative).parts:
        path /= part
        a5.require(not path.is_symlink(), f"Symlink in input {path}")
    a5.require(path.is_file(), f"Missing file {path}")
    return path


def prior_rows(root, inputs):
    path = regular(root, "genome/B/audit.tsv")
    manifest = regular(root, "genome/SHA256SUMS.txt")
    inputs.record(manifest)
    recorded = [checksum for checksum, name in (line.split("  ", 1)
                for line in manifest.read_text(encoding="utf8").splitlines())
                if name.removeprefix("./") == "B/audit.tsv"]
    a5.require(recorded == [inputs.record(path)], "Unverified merged a5 B roster")
    with path.open(encoding="utf8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fields = reader.fieldnames
        a5.require(fields and len(set(fields)) == len(fields), "Invalid a5 audit header")
        inputs.headers["audit.tsv"] = fields
        for row in reader:
            a5.require(None not in row and None not in row.values(), "Malformed a5 audit row")
            yield row


def verify_identity(current, prior, seqid, known, owners, settings):
    eid = current["event_id"]
    a5.require(prior is not None and current["seqid"] == seqid and eid not in known,
               "Unexpected or duplicate event "+eid)
    a5.require(all(current[k] == prior[k] for k in IDENTITY),
               f"a5/a6 order, coordinates or membership mismatch at {seqid} {eid}")
    known.add(eid)
    genes = json.loads(current["gene_ids"])
    a5.require(genes and len(genes) == len(set(genes)) and all(g and g != "." for g in genes)
               and owners.isdisjoint(genes), "Empty or duplicated gene ownership "+eid)
    owners.update(genes)
    samples = json.loads(current["rna_sample_order"])
    a5.require(len(samples) == len(set(samples)) == 13 and all(s and s != "." for s in samples)
               and settings.setdefault("samples", samples) == samples, "Invalid sample roster "+eid)
    a5.require(current["label"] in a5.LABELS and current["protected"] in ("true", "false")
               and (current["label"] == a5.AB) == (current["reason_code"] != ".")
               and (current["protected"] != "true" or current["fix_id"] == "."),
               "Invalid decision or protected export "+eid)
    key = "config_sha256"
    a5.require(current[key] not in ("", ".") and settings.setdefault(key, current[key]) == current[key],
               "Inconsistent a6 configuration "+eid)


def proposal(call, batch):
    """One a5-compatible review row for an actual export, across the full panel."""
    eid = call["event_id"]
    panel = json.loads(call["rna_sample_order"])
    a5.require(len(batch) == len(set(panel)) == 13 and set(batch) == set(panel),
               "Incomplete proposal sample panel "+eid)
    changed = json.loads(call["draft_novel_introns0"])
    lost = json.loads(batch[panel[0]]["replaced_junctions0"])
    novel, original = [], []
    passing = []
    competing = 0
    for name in panel:
        sample = batch[name]
        reads, previous = json.loads(sample["novel_reads"]), json.loads(sample["original_reads"])
        a5.require(json.loads(sample["novel_junctions0"]) == changed
                   and json.loads(sample["replaced_junctions0"]) == lost
                   and len(reads) == len(changed) and len(previous) == len(lost)
                   and all(type(v) is int and v >= 0 for v in reads+previous),
                   f"Inconsistent junction columns {eid} {name}")
        novel.append(reads)
        original.append(previous)
        if sample["supported"] == "true":
            passing.append(name)
        competing += "competing_original_splice" in json.loads(sample["limitations"])
    a5.require(sorted(passing) == sorted(json.loads(call["draft_rna_samples"])),
               "Inconsistent draft support roster "+eid)
    return dict(seqid=call["seqid"], event_id=eid, gene_ids=call["gene_ids"], label=call["label"],
                fix_id=call["fix_id"], draft_review=call["draft_review"], split_subtype=call["split_subtype"],
                draft_added_bp=call["draft_added_bp"], draft_lost_bp=int(call["draft_lost_bp"]),
                added_te_bp=call["draft_added_te_bp"], new_junctions=len(changed),
                novel_reads_all_zero=bool(changed and not any(map(any, novel))),
                maximum_per_new_junction=[max(col) for col in zip(*novel, strict=True)],
                maximum_per_replaced_junction=[max(col) for col in zip(*original, strict=True)],
                samples_meeting_evidence=len(passing), competing_original_samples=competing,
                evidence_flags=call["evidence_flags"])


def proposal_rows(folder, inputs, calls, panel):
    by_event = defaultdict(dict)
    for r in inputs.rows(folder/"draft_support.tsv"):
        eid, sample = r["event_id"], r["sample"]
        a5.require(eid in calls and sample in panel and sample not in by_event[eid]
                   and r["supported"] in ("true", "false") and r["seqid"] == calls[eid]["seqid"]
                   and r["strand"] == calls[eid]["strand"] and json.loads(r["genes"]) == json.loads(calls[eid]["gene_ids"]),
                   f"Misplaced or duplicate sample {eid} {sample}")
        by_event[eid][sample] = r
    reviews = inputs.index(folder/"draft_review.tsv")
    a5.check_keys(reviews, {eid for eid, r in calls.items() if r["draft_review"] != "."}, "B draft roster")
    a5.check_keys(by_event, reviews, "B draft evidence roster")
    output = []
    for eid, r in reviews.items():
        call = calls[eid]
        a5.require(all(call[k] == v for k, v in r.items()), "Draft review disagrees with audit "+eid)
        a5.check_keys(by_event[eid], panel, "Incomplete B sample panel "+eid)
        if call["fix_id"] != ".":
            output.append(proposal(call, by_event[eid]))
    return output


def conflicts(path, inputs, calls, panel, columns):
    """Keep the exact a6 trace fields and accept a header-only empty shard."""
    result, seen = [], set()
    with inputs.verify(path).open(encoding="utf8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        fields = reader.fieldnames
        if fields == ["event_id"]:
            a5.require(next(reader, None) is None, "Malformed nonempty conflict table "+str(path))
            return result
        a5.require(fields and len(set(fields)) == len(fields) and set(CONFLICT_FIELDS) <= set(fields),
                   "Invalid conflict trace schema "+str(path))
        if not columns:
            columns.extend(fields)
        a5.require(columns == fields, "Inconsistent conflict trace header "+str(path))
        for r in reader:
            a5.require(None not in r and None not in r.values(), "Malformed conflict trace "+str(path))
            eid, sample = r["event_id"], r["sample"]
            a, b = int(r["start0"]), int(r["end0"])
            key = eid, sample, a, b
            a5.require(eid in calls and calls[eid]["recovery_candidate"] in (a5.TRUNC, a5.SPLIT)
                       and sample in panel and key not in seen and 0 <= a < b and int(r["orig_reads"]) >= 3
                       and int(r["min_novel_reads"]) >= 0 and 0 <= float(r["ratio"]) <= 1
                       and r["conflict"] in ("true", "false"), "Invalid conflict key "+str(key))
            seen.add(key)
            result.append(r)
    return result


def merge(run, prior):
    a5.require(not run.is_symlink() and not prior.is_symlink(), "Run directories may not be links")
    run, prior = run.resolve(strict=True), prior.resolve(strict=True)
    a5.require(run != prior and prior not in run.parents, "Output must be separate from a5")
    inputs = a5.Inputs()
    inputs.record(Path(__file__).resolve())
    inputs.record(Path(a5.__file__).resolve())
    old = prior_rows(prior, inputs)
    known, owners, settings = set(), set(), {}
    traces, trace_columns, reviews, summary = [], [], [], {}
    with tempfile.TemporaryDirectory(prefix=".merge-b-", dir=run) as tmp:
        out = Path(tmp)
        (out/"B").mkdir()
        with (out/"B/audit.tsv").open("x", encoding="utf8", newline="") as audit, \
                (out/"B/proposed_fixes.gff3").open("x", encoding="utf8") as gff:
            print("##gff-version 3", file=gff)
            writer = None
            previous = next(old, None)
            for seqid in a5.CHROMS:
                rel = Path(seqid)/"B/result"
                for name in ("SHA256SUMS.txt", "audit.tsv", "draft_review.tsv", "draft_support.tsv",
                             "original_splice_conflicts.tsv", "proposed_fixes.gff3"):
                    regular(run, rel/name)
                folder = run/rel
                calls = inputs.index(folder/"audit.tsv")
                a5.require(calls, "Empty B audit "+seqid)
                if writer is None:
                    writer = csv.DictWriter(audit, fieldnames=inputs.headers["audit.tsv"],
                                            delimiter="\t", lineterminator="\n")
                    writer.writeheader()
                genes_before = len(owners)
                for call in calls.values():
                    verify_identity(call, previous, seqid, known, owners, settings)
                    writer.writerow(call)
                    previous = next(old, None)
                count = a5.drafts(inputs.verify(folder/"proposed_fixes.gff3"), seqid, calls, gff)
                proposed = proposal_rows(folder, inputs, calls, settings["samples"])
                a5.require(count == len(proposed), "Review and GFF exports differ "+seqid)
                reviews.extend(proposed)
                batch = conflicts(folder/"original_splice_conflicts.tsv", inputs, calls,
                                  settings["samples"], trace_columns)
                traces.extend(batch)
                summary[seqid] = dict(events=len(calls), genes=len(owners)-genes_before,
                                      B_drafts=count, trace_rows=len(batch))
            a5.require(previous is None, "a6 is missing trailing a5 events")
        a5.save(out/"B/original_splice_conflicts.tsv", traces, trace_columns or CONFLICT_FIELDS)
        reviews.sort(key=lambda row: (-row["draft_lost_bp"], row["event_id"]))
        encoded = [{k: v if isinstance(v, str) else json.dumps(v, separators=(",", ":")) for k, v in r.items()}
                   for r in reviews]
        a5.save(out/"PROPOSAL_REVIEW.tsv", encoded, REVIEW_FIELDS)
        a5.save(out/"INPUT_MANIFEST.tsv", inputs.records.values(), ["path", "bytes", "sha256"])
        report = dict(arm="B", events=len(known), genes=len(owners), B_drafts=len(reviews),
                      draft_reviews=Counter(r["draft_review"] for r in reviews),
                      trace_rows=len(traces), chromosomes=summary, settings=settings,
                      same_a5_event_and_gene_order=True, complete_13_sample_review=True)
        (out/"summary.json").write_text(json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf8")
        files = sorted(p.relative_to(out) for p in out.rglob("*") if p.is_file())
        sums = "".join(f"{a5.sha(out/rel)}  {rel.as_posix()}\n" for rel in files)
        (out/"SHA256SUMS.txt").write_text(sums, encoding="utf8")
        target = run/"genome"
        for directory in (target, target/"B"):
            a5.require(not directory.is_symlink(), "Refusing symlink output "+str(directory))
            directory.mkdir(exist_ok=True)
        for rel in files+[Path("SHA256SUMS.txt")]:
            a5.require(not (target/rel).is_symlink(), "Refusing symlink output "+str(rel))
            (out/rel).chmod(0o444)
            (out/rel).replace(target/rel)
        return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run", type=Path)
    p.add_argument("prior", type=Path)
    args = p.parse_args()
    print(json.dumps(merge(args.run, args.prior), ensure_ascii=False))


if __name__ == "__main__":
    main()
