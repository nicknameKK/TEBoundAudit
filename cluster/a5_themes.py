"""Read-only genome-wide a5 topics and independent coordinate baseline.

The comparison unit is a formal refined event. RNA evidence is observational,
not a genome-wide truth set. Run with python cluster/a5_themes.py RUN.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import re


GENUINE = "GENUINE_TE_EXONIZATION"
SWALLOWED = "TE_SWALLOWED_EXON"
PURE = "PURE_TE_MISANNOTATED_AS_GENE"
RECOVERY = "RNA_SUPPORTED_RECOVERY"
CANDIDATES = ("MASKING_TRUNCATED_GENE", "TE_SPLIT_GENE")
MECHANISMS = ("lineage_specific_te_exonization", "conserved_host_or_ancient_te_exon",
              "supported_coding_exon")
STRANDED = {"fr-firststrand", "fr-secondstrand"}
PARTIAL = "partial_mask_rexdb"
STRICT = "partial_mask_rexdb_non_gag_threshold"
GAG = re.compile(r"(?<![a-z0-9])gag(?![a-z0-9])", re.I)
CHROMS = tuple(f"Chr{i}" for i in range(1, 10))
SUPPORT_COLUMNS = ("passing stranded support_samples support_modes stranded_samples support_class").split()
TOPIC_COLUMNS = {
    "recovery": SUPPORT_COLUMNS + (
        "draft_rna_samples split_subtype draft_added_bp draft_added_te_bp draft_added_te_intervals0 "
        "third_conflict_samples representative_sample representative_mode weakest_reads novel_junctions0 "
        "novel_motifs novel_reads edges0 crossing_reads original_reads added_bp_at_threshold te_bp_at_threshold rank"
    ).split(),
    "genuine": SUPPORT_COLUMNS + (
        "representative_sample representative_mode representative_transcript host_fragments host_coverage_fraction "
        "te_junction_reads host_junction_reads terminal_crossing_reads internal_crossing_reads suspect_host_coverage "
        "suspect_interval0 model_cds_coverage"
    ).split(),
    "te_review": (
        "swallowed pure partial_mask_rexdb strict_partial partial_transcripts strict_partial_transcripts "
        "partial_genes strong_host_elsewhere domain_ids domain_aa domain_fraction transcript_state "
        "suspect_interval0 terminal_te_bp suspect_host_coverage models"
    ).split(),
}


def check(ok, message):
    if not ok:
        raise ValueError(message)


def packed(value):
    return json.dumps(value, ensure_ascii=False, separators=(",", ":"), allow_nan=False)


def array(text):
    value = [] if text in (".", "") else json.loads(text)
    check(isinstance(value, list), f"Expected an array, got {text[:120]}")
    return value


def rows(path):
    with path.open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            check(None not in r and None not in r.values(), f"Malformed row in {path}")
            yield r


def indexed(path, transform=None):
    result = {}
    for r in rows(path):
        eid = r["event_id"]
        check(eid and eid not in result, f"Empty or repeated event in {path}: {eid}")
        result[eid] = transform(r) if transform else r
    return result


def write_table(path, records, fields=None):
    fields = fields or list(records[0])
    with path.open("x", encoding="utf-8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(fields)
        for r in records:
            check(r.keys() == set(fields), "Inconsistent table schema "+str(path))
            w.writerow(["." if v is None else packed(v) if isinstance(v, (bool, tuple, list, dict))
                        else v for v in (r[k] for k in fields)])


def fingerprint(row):
    return hashlib.sha256(packed(sorted(row.items())).encode("utf-8")).digest()


def merge(intervals):
    """Union of zero-based half-open coordinates, independent of the CLI."""
    out = []
    for a, b in sorted(intervals):
        check(0 <= a < b, f"Invalid interval [{a},{b})")
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return out


def size(intervals):
    return sum(b-a for a, b in intervals)


def overlap(blocks, repeats):
    i = j = 0
    total = 0
    while i < len(blocks) and j < len(repeats):
        a, b = blocks[i]
        x, y = repeats[j]
        total += max(0, min(b, y)-max(a, x))
        if b <= y:
            i += 1
        else:
            j += 1
    return total


def coordinates(models, repeats):
    """Use only source CDS coordinates and confirmed repeat intervals.

    Never sum per-repeat overlap columns. The original benchmark flags an
    event if any one transcript reaches one tenth, including equality.
    """
    te = merge([(a, b) for a, b, _, confirmed in repeats if confirmed])
    whole = merge([block for _, _, cds in models for block in cds])
    lengths, hits, blocks, flagged = [], [], [], []
    for _, tid, cds in models:
        check(cds and merge(cds) == cds, f"Noncanonical CDS order/overlap for {tid}")
        bp = size(cds)
        parts = [overlap([c], te) for c in cds]
        lengths.append(bp)
        hits.append(sum(parts))
        blocks.extend(parts)
        if 10*sum(parts) >= bp:
            flagged.append(tid)
    check(bool(whole), "Empty CDS event")
    fractions = [n/d for n, d in zip(hits, lengths)]
    pooled, total = overlap(whole, te), size(whole)
    classes = sorted({group for a, b, group, confirmed in repeats
                      if confirmed and overlap(whole, [(a, b)])})
    return dict(transcript_ids=[tid for _, tid, _ in models], cds_bp=lengths, cds_te_bp=blocks,
                transcript_te_bp=hits, cds_te_fraction=fractions, max_cds_te_fraction=max(fractions),
                flagged_transcripts=flagged, any_transcript_ge10=bool(flagged), proposed_removal=bool(flagged),
                event_union_cds_bp=total, event_union_te_bp=pooled, event_union_fraction=pooled/total,
                event_union_ge10=10*pooled >= total, overlapping_te_classes=classes)


def source_coordinates(folder, events):
    models, repeats = defaultdict(list), defaultdict(dict)
    for r in rows(folder/"models.tsv"):
        models[r["event_id"]].append((r["gene_id"], r["transcript_id"], array(r["cds"])))
    check(events.keys() == models.keys(), f"Missing or foreign CDS models in {folder}")
    for r in rows(folder/"te_overlaps.tsv"):
        eid = r["event_id"]
        check(eid in events and r["confirmed_te"] in ("true", "false"), f"Invalid repeat {eid}")
        repeat = (int(r["start0"]), int(r["end0"]), r["classification"], r["confirmed_te"] == "true")
        key = (r["repeat_id"], repeat[0], repeat[1])
        check(repeats[eid].setdefault(key, repeat) == repeat, f"Repeat classification changed at {eid}")
    for eid, r in events.items():
        check(list(dict.fromkeys(g for g, _, _ in models[eid])) == array(r["gene_ids"]),
              f"Gene membership mismatch at {eid}")
        yield eid, coordinates(models[eid], repeats[eid].values())


def check_baseline(eid, values, *audits):
    for row in audits:
        for key in ("transcript_ids", "cds_bp", "cds_te_bp", "cds_te_fraction"):
            check(values[key] == array(row[key]), f"Coordinate recomputation differs for {eid} {key}")


def exported_gff(path):
    ids = {}
    with path.open(encoding="utf-8") as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            col = line.rstrip().split("\t")
            if col[2] == "gene":
                attrs = dict(v.split("=", 1) for v in col[8].split(";") if v)
                eid = attrs["event_id"]
                check(eid not in ids, "Duplicate draft gene "+eid)
                ids[eid] = attrs["ID"]
    return ids


def evidence(samples, row):
    """Support rosters include only samples independently meeting each gate."""
    names = array(row["support_samples"])
    modes = array(row["support_modes"])
    check(names and len(names) == len(set(names)) == len(modes), "Invalid roster "+row["event_id"])
    roster = dict(zip(names, modes))
    check(all(mode in STRANDED | {"unstranded"} and samples.get(s) == mode for s, mode in roster.items()),
          "Sample mode mismatch "+row["event_id"])
    directional = sorted(s for s in names if roster[s] in STRANDED)
    check(("unstranded_only_support" in array(row["evidence_flags"])) == (not directional),
          "Inconsistent direction flag "+row["event_id"])
    return dict(passing=len(names), stranded=len(directional), support_samples=names, support_modes=modes,
                stranded_samples=directional, support_class="stranded" if directional else "unstranded_only")


def draft_pass(r, cfg):
    novel, links, motifs = (array(r[k]) for k in ("novel_junctions0", "novel_reads", "novel_motifs"))
    crosses = array(r["crossing_reads"])
    check(len(novel) == len(links) == len(motifs) and len(crosses) == len(array(r["edges0"])),
          "Mismatched draft evidence "+r["event_id"])
    n = cfg["min_unique_reads_per_junction"]
    return (bool(novel) and all(m in cfg["canonical"] for m in motifs) and min(links+crosses) >= n
            and all(x < n for x in array(r["original_reads"])) and int(r["third_conflict_count"]) == 0
            and r["terminal"] == "false" and int(r["added_bp_at_threshold"]) == int(r["added_bp"])
            and int(r["te_bp_at_threshold"]) == int(r["added_te_bp"]))


def recovery_row(base, row, support, cfg):
    eid = row["event_id"]
    check(row["recovery_candidate"] in CANDIDATES and int(row["draft_added_te_bp"]) > 0,
          "Unexpected recovery "+eid)
    check(set(support) == set(array(row["rna_sample_order"])), "Incomplete draft evidence "+eid)
    confirmed = {}
    for sample, r in support.items():
        passed = draft_pass(r, cfg)
        check(passed == (r["supported"] == "true") and passed == (not array(r["limitations"])),
              f"Draft gate mismatch {eid} {sample}")
        if passed:
            check(array(r["novel_junctions0"]) == array(row["draft_novel_introns0"])
                  and int(r["added_te_bp"]) == int(row["draft_added_te_bp"]), "Draft geometry mismatch "+eid)
            confirmed[sample] = r["library_strand"]
    check(set(confirmed) == set(array(row["draft_rna_samples"])) == set(array(row["support_samples"])),
          "Recovery support disagreement "+eid)
    stats = evidence(confirmed, row)
    if base["exported"]:
        check(row["label"] == row["recovery_candidate"] and row["protected"] == "false",
              "Unsafe recovery export "+eid)
    def rank(s):
        r = support[s]
        counts = array(r["novel_reads"])+array(r["crossing_reads"])
        return -min(counts), -sum(counts), confirmed[s] not in STRANDED, s
    rep = min(confirmed, key=rank)
    picked = support[rep]
    return dict(base, **stats, draft_rna_samples=array(row["draft_rna_samples"]),
                split_subtype=row["split_subtype"], draft_added_bp=int(row["draft_added_bp"]),
                draft_added_te_bp=int(row["draft_added_te_bp"]),
                draft_added_te_intervals0=array(row["draft_added_te_intervals0"]),
                third_conflict_samples=array(row["third_conflict_samples"]),
                representative_sample=rep, representative_mode=confirmed[rep],
                weakest_reads=-rank(rep)[0], novel_junctions0=array(picked["novel_junctions0"]),
                novel_motifs=array(picked["novel_motifs"]), novel_reads=array(picked["novel_reads"]),
                edges0=array(picked["edges0"]), crossing_reads=array(picked["crossing_reads"]),
                original_reads=array(picked["original_reads"]),
                added_bp_at_threshold=int(picked["added_bp_at_threshold"]),
                te_bp_at_threshold=int(picked["te_bp_at_threshold"]))


def genuine_row(base, row, samples):
    eid = row["event_id"]
    check(row["mechanism_tag"] in MECHANISMS and row["protected"] == "true" and not base["exported"],
          "Invalid genuine label or protection "+eid)
    verified = {}
    for r in samples:
        check(r["state"] == "supported" and r["host_anchor"] == "true"
              and r["library_strand"] == r["support_mode"], "Inconsistent sample support "+eid)
        verified[r["sample"]] = r["support_mode"]
    stats = evidence(verified, row)
    chosen = [r for r in samples if r["sample"] in stats["support_samples"]]
    rep = min(chosen, key=lambda r: (r["support_mode"] not in STRANDED, -int(r["host_fragments"]),
                                     r["sample"], r["transcript_id"]))
    return dict(base, **stats, representative_sample=rep["sample"], representative_mode=rep["support_mode"],
                representative_transcript=rep["transcript_id"], host_fragments=int(rep["host_fragments"]),
                host_coverage_fraction=rep["host_coverage_fraction"],
                te_junction_reads=array(rep["te_junction_reads"]),
                host_junction_reads=array(rep["host_junction_reads"]),
                terminal_crossing_reads=array(rep["terminal_crossing_reads"]),
                internal_crossing_reads=array(rep["internal_crossing_reads"]),
                suspect_host_coverage=row["suspect_host_coverage"],
                suspect_interval0=array(row["suspect_interval0"]), model_cds_coverage=array(row["model_cds_coverage"]))


def partial_domain(model, hits, cfg):
    """All predicates must hold on a single transcript, including the host veto."""
    length = int(model["cds_bp"])
    te = sum(model["bp"])
    check(model["strong"] == bool(model["strong_hits"]), "Host strength mismatch "+model["tid"])
    ids = sorted({h["domain"] for h in hits})
    check(ids == sorted(model["domain_ids"]), "Core domain membership mismatch "+model["tid"])
    protein = {int(h["protein_len"]) for h in hits}
    check(len(protein) <= 1, "Inconsistent protein lengths "+model["tid"])
    n = next(iter(protein), 0)
    all_ranges, catalytic = [], []
    nongag = set()
    for h in hits:
        start, end = int(h["start_aa"])-1, int(h["end_aa"])
        check(0 <= start < end <= n and 0 <= float(h["i_evalue"]) <= cfg["domain_i_evalue_max"],
              "Invalid accepted domain "+model["tid"])
        all_ranges.append([start, end])
        if not GAG.search(h["domain"].rsplit(":", 1)[-1]):
            nongag.add(h["domain"])
            catalytic.append([start, end])
    total, strict = size(merge(all_ranges)), size(merge(catalytic))
    check(total == model["domain_aa"] and (total/n if n else 0.0) == model["domain_fraction"],
          "Domain union mismatch "+model["tid"])
    def passes(aa):
        return aa >= cfg["min_domain_aa"] or (n > 0 and aa/n >= cfg["min_domain_fraction"])
    domain_pass = passes(total)
    partial = (0 < te and Fraction(te, length) < Fraction(str(cfg["pure_cds_fraction"]))
               and domain_pass and bool(nongag) and not model["strong"])
    return dict(gene_id=model["gid"], transcript_id=model["tid"], cds_bp=length, te_bp=te,
                cds_te_fraction=te/length, domain_pass=domain_pass, domain_ids=ids, domain_aa=total,
                domain_fraction=total/n if n else 0.0, non_gag_domain_ids=sorted(nongag),
                non_gag_aa=strict, non_gag_fraction=strict/n if n else 0.0, only_gag=bool(ids) and not nongag,
                strong_host=model["strong"], strong_hits=model["strong_hits"], partial=partial,
                strict_partial=partial and passes(strict))


def te_row(base, row, models, domains, cfg):
    details = [partial_domain(m, domains.get((row["event_id"], m["tid"]), []), cfg) for m in models]
    partial = [r for r in details if r["partial"]]
    strict = [r for r in partial if r["strict_partial"]]
    if not partial and row["label"] not in (PURE, SWALLOWED):
        return None
    if row["label"] in (PURE, SWALLOWED):
        check(row["protected"] == "false", "Protected purge label "+row["event_id"])
    return dict(base, swallowed=row["label"] == SWALLOWED, pure=row["label"] == PURE,
                partial_mask_rexdb=bool(partial), strict_partial=bool(strict),
                partial_transcripts=[r["transcript_id"] for r in partial],
                strict_partial_transcripts=[r["transcript_id"] for r in strict],
                partial_genes=sorted({r["gene_id"] for r in partial}),
                strong_host_elsewhere=bool(partial) and any(r["strong_host"] for r in details),
                domain_ids=array(row["domain_ids"]), domain_aa=array(row["domain_aa"]),
                domain_fraction=array(row["domain_fraction"]), transcript_state=row["transcript_state"],
                suspect_interval0=array(row["suspect_interval0"]), terminal_te_bp=max(m["terminal"] for m in models),
                suspect_host_coverage=row["suspect_host_coverage"], models=details)


def evidence_files(folder, b):
    drafts, supported, domains, trace = defaultdict(dict), defaultdict(list), defaultdict(list), {}
    recoveries = {eid for eid, r in b.items() if r["draft_review"] == RECOVERY}
    genuine = {eid for eid, r in b.items() if r["label"] == GENUINE}
    interesting = {eid for eid, r in b.items() if r["label"] in (SWALLOWED, PURE)
                   or (any(array(r["domain_aa"])) and any(array(r["cds_te_bp"])))}
    for r in rows(folder/"result/draft_support.tsv"):
        eid, sample = r["event_id"], r["sample"]
        if eid in recoveries:
            check(sample not in drafts[eid], f"Duplicate draft sample {eid} {sample}")
            drafts[eid][sample] = r
    for r in rows(folder/"evidence/sample_support.tsv"):
        eid = r["event_id"]
        if eid in genuine and r["state"] == "supported":
            supported[eid].append(r)
    for r in rows(folder/"evidence/domains.tsv"):
        if r["event_id"] in interesting and r["status"] == "accepted":
            check(Path(r["source"]).name in ("viridiplantae.domtblout", "tir.domtblout"),
                  "Unexpected non-REXdb domain source "+r["source"])
            domains[r["event_id"], r["transcript_id"]].append(r)
    for r in rows(folder/"result/decision_trace.tsv"):
        eid = r["event_id"]
        if eid in interesting:
            check(eid not in trace, "Duplicate trace "+eid)
            trace[eid] = array(r["models"])
            check([m["tid"] for m in trace[eid]] == array(b[eid]["transcript_ids"]) and
                  [m["domain_aa"] for m in trace[eid]] == array(b[eid]["domain_aa"]) and
                  [n for m in trace[eid] for n in m["bp"]] == array(b[eid]["cds_te_bp"]) and
                  [m["cds_bp"] for m in trace[eid]] == array(b[eid]["cds_bp"]), "Trace mismatch "+eid)
    check(set(trace) == interesting, "Incomplete domain review trace "+str(folder))
    return drafts, supported, domains, trace


def chromosome(folder, merged, outputs):
    seqid = folder.name
    events = indexed(folder/"refined/events.tsv")
    a, b = (indexed(folder/arm/"result/audit.tsv") for arm in ("A", "B"))
    check(events and events.keys() == a.keys() == b.keys(), "Unequal chromosome rosters "+seqid)
    for arm, calls in (("A", a), ("B", b)):
        for eid, row in calls.items():
            check(merged[arm].pop(eid, None) == fingerprint(row), f"Genome merge mismatch {arm} {seqid} {eid}")
    cfg = json.loads((folder/"B/result/PARAMETERS.json").read_text(encoding="utf-8"))["config"]
    check(Fraction(str(cfg["benchmark"]["baseline_cds_threshold"])) == Fraction(1, 10),
          "Unexpected coordinate baseline")
    exports = exported_gff(folder/"B/result/proposed_fixes.gff3")
    check(exports == {eid: r["fix_id"] for eid, r in b.items() if r["fix_id"] != "."},
          "Exported draft roster mismatch "+seqid)
    drafts, supported, domains, traces = evidence_files(folder/"B", b)
    for eid, metrics in source_coordinates(folder/"refined", events):
        row, event = b[eid], events[eid]
        check(event["seqid"] == seqid and all(a[eid][k] == row[k] == event[k]
              for k in ("seqid", "gene_ids", "strand", "start0", "end0")), "Coordinate identity "+eid)
        check_baseline(eid, metrics, a[eid], row)
        genes = array(row["gene_ids"])
        base = dict(event_id=eid, seqid=seqid, start0=int(row["start0"]), end0=int(row["end0"]),
                    strand=row["strand"], genes=genes, gene_ids=genes, A_label=a[eid]["label"],
                    A_reason_code=a[eid]["reason_code"], label=row["label"], reason_code=row["reason_code"],
                    mechanism_tag=row["mechanism_tag"], protected=row["protected"] == "true",
                    evidence_flags=array(row["evidence_flags"]), fix_id=row["fix_id"], exported=eid in exports,
                    draft_review=row["draft_review"], recovery_candidate=row["recovery_candidate"],
                    proposed_removal=metrics["proposed_removal"], max_cds_te_fraction=metrics["max_cds_te_fraction"],
                    cds_te_fraction=metrics["cds_te_fraction"], overlapping_te_classes=metrics["overlapping_te_classes"],
                    host_ref_ids=array(row["host_ref_ids"]))
        outputs["coordinate_baseline"].append({**base, **metrics})
        if row["draft_review"] == RECOVERY:
            outputs["recovery"].append(recovery_row(base, row, drafts[eid], cfg["transcript"]))
        if row["label"] == GENUINE:
            outputs["genuine"].append(genuine_row(base, row, supported[eid]))
        if eid in traces:
            item = te_row(base, row, traces[eid], domains, cfg["overlap"])
            if item:
                outputs["te_review"].append(item)
    return len(events)


def statistics(records):
    proposed = sum(r["proposed_removal"] for r in records)
    return dict(events=len(records), genes=len({g for r in records for g in r["genes"]}),
                proposed_removal=proposed, not_flagged=len(records)-proposed,
                exported=sum(r["exported"] for r in records),
                stranded=sum(r.get("support_class") == "stranded" for r in records),
                unstranded_only=sum(r.get("support_class") == "unstranded_only" for r in records))


def stratify(outputs, seqid="genome"):
    def subset(key):
        return [r for r in outputs[key] if seqid == "genome" or r["seqid"] == seqid]
    baseline, recovery, genuine, review = map(subset, ("coordinate_baseline", "recovery", "genuine", "te_review"))
    groups = []
    def add(topic, stratum, records):
        stats = statistics(records)
        groups.append(dict(seqid=seqid, topic=topic, stratum=stratum, **stats))
        return stats
    base = add("baseline", "all", baseline)
    base["event_union_ge10"] = sum(r["event_union_ge10"] for r in baseline)
    base["label_counts"] = Counter(r["label"] for r in baseline)
    positives = {}
    for kind in ("all", *MECHANISMS):
        selected = [r for r in genuine if kind == "all" or r["mechanism_tag"] == kind]
        item = add("genuine", kind, selected)
        for support in ("stranded", "unstranded_only"):
            item["by_"+support] = add("genuine_"+support, kind,
                                      [r for r in selected if r["support_class"] == support])
        positives[kind] = item
    candidates = {}
    for status, roster in (("all", recovery), ("exported", [r for r in recovery if r["exported"]]),
                           ("withheld", [r for r in recovery if not r["exported"]])):
        item = add("recovery", status, roster)
        item["by_candidate"] = {k: add("recovery_"+status, k,
                                    [r for r in roster if r["recovery_candidate"] == k]) for k in CANDIDATES}
        item["by_final_label"] = Counter(r["label"] for r in roster)
        item["by_reason"] = Counter(r["reason_code"] for r in roster if r["reason_code"] != ".")
        candidates[status] = item
    panorama = {}
    for group, column in ((SWALLOWED, "swallowed"), (PURE, "pure"), (PARTIAL, "partial_mask_rexdb"),
                          (STRICT, "strict_partial")):
        selected = [r for r in review if r[column]]
        item = add("te_review", group, selected)
        item["by_label"] = Counter(r["label"] for r in selected)
        item["by_mechanism"] = Counter(r["mechanism_tag"] for r in selected)
        item["by_reason"] = Counter(r["reason_code"] for r in selected if r["reason_code"] != ".")
        item["by_te_class_nonexclusive"] = Counter(c for r in selected for c in r["overlapping_te_classes"])
        if group in (PARTIAL, STRICT):
            key = "partial" if group == PARTIAL else "strict_partial"
            hits = [m for r in selected for m in r["models"] if m[key]]
            item["qualifying_transcripts"] = len(hits)
            item["qualifying_genes"] = len({m["gene_id"] for m in hits})
            item["events_with_strong_host_elsewhere"] = sum(r["strong_host_elsewhere"] for r in selected)
        panorama[group] = item
    return dict(baseline=base, genuine=positives, recovery=candidates, te_review=panorama), groups


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def run(root):
    csv.field_size_limit(max(csv.field_size_limit(), 64 << 20))
    genome = root/"genome"
    merged = {arm: indexed(genome/arm/"audit.tsv", fingerprint) for arm in ("A", "B")}
    check(merged["A"].keys() == merged["B"].keys(), "Different genome A/B event sets")
    total = len(merged["B"])
    outputs = {k: [] for k in ("coordinate_baseline", "recovery", "genuine", "te_review")}
    by_chr = {seqid: chromosome(root/seqid, merged, outputs) for seqid in CHROMS}
    check(not any(merged.values()) and total == sum(by_chr.values()) == len(outputs["coordinate_baseline"]),
          "Formal event denominator mismatch")
    recovery = outputs["recovery"]
    recovery.sort(key=lambda r: (-r["passing"], -r["stranded"], -r["weakest_reads"], r["event_id"]))
    for i, row in enumerate(recovery, 1):
        row["rank"] = i
    report, strata = stratify(outputs)
    report["by_chromosome"] = {}
    for seqid in CHROMS:
        split, counts = stratify(outputs, seqid)
        report["by_chromosome"][seqid] = split
        strata.extend(counts)
    report["verification"] = dict(formal_events=total, by_chromosome=by_chr, same_A_B_roster=True,
                                  shard_rows_match_genome=True, cds_and_te_recomputed=True,
                                  gff_exports_verified=True, sample_evidence_verified=True)
    report["definitions"] = dict(
        comparison="Formal B events. RNA-supported labels are observations, not an estimate of an error rate.",
        proposed_removal="Any original transcript with 10 * confirmed TE/CDS intersection bp >= CDS bp. "
                         "Deduplicate overlapping repeats. The union-of-CDS statistic is a sensitivity check.",
        recovery="All B draft_review RNA_SUPPORTED_RECOVERY including withheld candidates. "
                 "Export requires an actual B GFF3 gene feature and matching fix_id.",
        missed="not_flagged counts recoveries with no coordinate flag. A removal rule has no recovery output.",
        passing="Number of independent libraries passing in one sample; stranded is a subset.",
        representative_sample="Recovery: highest weakest novel junction/edge, then total reads, "
                              "then stranded mode, then sample ID. Genuine: stranded preferred, then host fragments.",
        rank="Descending passing, stranded and representative minimum reads, then ascending event ID.",
        partial_mask_rexdb="Within one transcript: primary accepted domain gate, at least one non-GAG hit, "
                            "0 < confirmed CDS overlap < 80%, no strong host projection. Review only.",
        strict_partial="Same predicates, recompute the length/fraction gate on the union after GAG removal.",
        te_review="Queues can overlap. One row per event, with qualifying transcripts and any other strong host hit.",
        units="All group counts are events unless explicitly genes or transcripts. Coordinates are zero-based half-open.")
    out = genome/"topics"
    out.mkdir(exist_ok=True)
    common = list(outputs["coordinate_baseline"][0])
    common = common[:common.index("host_ref_ids")+1]
    for name, records in outputs.items():
        fields = common+TOPIC_COLUMNS[name] if name in TOPIC_COLUMNS else None
        write_table(out/(name+".tsv"), records, fields)
    write_table(out/"summary.tsv", strata)
    (out/"summary.json").write_text(json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf-8")
    files = [out/(k+".tsv") for k in outputs] + [out/"summary.tsv", out/"summary.json"]
    sums = out/"SHA256SUMS.txt"
    sums.write_text("".join(f"{sha(path)}  {path.name}\n" for path in files), encoding="utf-8")
    for path in files+[sums]:
        path.chmod(0o444)
    return report


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    args = parser.parse_args()
    result = run(args.run)
    print(packed({k: result[k] for k in ("baseline", "genuine", "recovery", "te_review")}))
