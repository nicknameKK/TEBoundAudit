"""Trace pilot loci through refinement and the paired Chr1 A/B audits.

Run from the snapshot root. The unit of comparison is one refined event.
Samples are never pooled for an evidence threshold. These are descriptions
of the audit, without reference labels or rates of annotation error.
"""
from __future__ import annotations

from collections import Counter, defaultdict
import csv
import json
from pathlib import Path

from teboundaudit.common import intersect, length, minus, readtsv, table, union
from teboundaudit.support import read_strand


MISSING = "te_exon_lacks_transcript_evidence"
GENUINE = "GENUINE_TE_EXONIZATION"
SWALLOWED = "TE_SWALLOWED_EXON"
ABSTAIN = "AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE"
GROUPS = ("original_missing_rna", "released_single", "reduced_multi", "B_genuine", "B_swallowed")
DEPTH_GROUPS = {"original_missing_rna", "B_genuine", "B_swallowed"}
JUNCTIONS = ("model_junction_reads", "host_junction_reads", "te_junction_reads", "skip_junction_reads",
             "terminal_crossing_reads", "terminal_reach_reads", "internal_crossing_reads")


def index(path, key="event_id"):
    result = {}
    for r in readtsv(path):
        if not r[key] or r[key] in result:
            raise ValueError(f"Empty or duplicate {key} in {path}: {r[key]}")
        result[r[key]] = r
    return result


def select(pilot):
    old = index(pilot/"result/audit.tsv")
    lineage = index(Path("refined/lineage.tsv"))
    a = index(Path("A/result/audit.tsv"))
    b = index(Path("B/result/audit.tsv"))
    if not lineage.keys() == a.keys() == b.keys():
        raise ValueError("A/B event sets differ from refinement")
    children, events = defaultdict(list), {}
    for eid, link in lineage.items():
        pid = link["parent_event_id"]
        parent = old[pid]
        genes, previous = (json.loads(link[k]) for k in ("gene_ids", "parent_gene_ids"))
        if not genes or previous != json.loads(parent["gene_ids"]) or not set(genes) <= set(previous):
            raise ValueError("Invalid parent membership: "+eid)
        children[pid].extend(genes)
        for audit in (a[eid], b[eid]):
            if (json.loads(audit["gene_ids"]) != genes or audit["parent_event_id"] != pid or
                    any(audit[k] != link[k] for k in ("seqid", "strand", "start0", "end0"))):
                raise ValueError("Audit disagrees with lineage: "+eid)
        for k in ("transcript_ids", "cds_bp", "cds_te_bp", "suspect_interval0"):
            if json.loads(a[eid][k]) != json.loads(b[eid][k]):
                raise ValueError(f"A/B model mismatch for {k} at {eid}")
        row = b[eid]
        has_te = any(n > 0 for n in json.loads(row["cds_te_bp"]))
        smaller = len(previous) > len(genes)
        flags = (parent["reason_code"] == MISSING, smaller and len(genes) == 1 and has_te,
                 smaller and len(genes) > 1 and has_te, row["label"] == GENUINE, row["label"] == SWALLOWED)
        groups = [name for name, include in zip(GROUPS, flags, strict=True) if include]
        if not groups:
            continue
        event = dict(groups=groups, parent_event_id=pid, event_id=eid, parent_gene_ids=previous,
                     gene_ids=genes, seqid=link["seqid"], strand=link["strand"],
                     start0=int(link["start0"]), end0=int(link["end0"]),
                     parent_label=parent["label"], parent_reason_code=parent["reason_code"])
        for run, values in (("A", a[eid]), ("B", b[eid])):
            for k in ("label", "reason_code", "mechanism_tag", "transcript_state", "protected",
                      "evidence_flags", "fix_id", "draft_review"):
                event[run+"_"+k] = values.get(k, ".")
        for k in ("transcript_ids", "cds_bp", "cds_te_bp", "cds_te_fraction", "suspect_interval0",
                  "host_ref_ids", "model_cds_coverage", "domain_ids", "domain_aa"):
            event[k] = json.loads(row[k])
        event["targeted_depth"] = bool(DEPTH_GROUPS.intersection(groups))
        events[eid] = event
    if children.keys() != old.keys() or any(
            Counter(children[pid]) != Counter(json.loads(r["gene_ids"])) for pid, r in old.items()):
        raise ValueError("Refined events must partition each pilot event")
    return events


def model_index(events):
    """Attach the correct gene to each sample row, retaining shared transcript parents."""
    models = defaultdict(list)
    for r in readtsv(Path("refined/models.tsv")):
        eid = r["event_id"]
        if eid not in events:
            continue
        cds = json.loads(r["cds"])
        te = intersect(cds, events[eid]["suspect_interval0"])
        host = minus(cds, te)
        models[eid].append(dict(gene_id=r["gene_id"], transcript_id=r["transcript_id"],
                                cds=cds, host=host, te=te))
    for eid, event in events.items():
        ms = models[eid]
        if ([m["transcript_id"] for m in ms] != event["transcript_ids"] or
                set(m["gene_id"] for m in ms) != set(event["gene_ids"]) or
                [length(m["cds"]) for m in ms] != event["cds_bp"] or
                [length(intersect([c], m["te"])) for m in ms for c in m["cds"]] != event["cds_te_bp"]):
            raise ValueError("Refined models disagree with audit: "+eid)
        event["te_gene_ids"] = list(dict.fromkeys(m["gene_id"] for m in ms if m["te"]))
        event["te_transcript_ids"] = [m["transcript_id"] for m in ms if m["te"]]
    return models


def sample_rows(events, models, libs):
    by_event = defaultdict(list)
    # B writes one row per model per library in refined model order. Counting
    # within each library also handles two gene parents sharing one transcript.
    position = Counter()
    for r in readtsv(Path("B/evidence/sample_support.tsv")):
        eid, sample = r["event_id"], r["sample"]
        if eid not in events:
            continue
        event = events[eid]
        m = models[eid][position[eid, sample]]
        position[eid, sample] += 1
        if (libs[sample]["library_strand"] != r["library_strand"] or
                r["transcript_id"] != m["transcript_id"] or int(r["host_bp"]) != length(m["host"]) or
                any(r[k] != event[k] for k in ("strand", "seqid"))):
            raise ValueError(f"Sample/model mismatch at {eid}, {sample}")
        for k in (*JUNCTIONS, "overlapping_fragments", "host_fragments", "host_covered_bp",
                  "host_coverage_fraction", "bam_contig_present", "host_active", "host_anchor"):
            r[k] = None if r[k] == "." else json.loads(r[k])
        present = r["bam_contig_present"]
        if present != (r["overlapping_fragments"] is not None):
            raise ValueError(f"Inconsistent BAM visibility at {eid}, {sample}")
        row = dict(groups=event["groups"], parent_event_id=event["parent_event_id"],
                   gene_id=m["gene_id"], **r, cds_bp=length(m["cds"]), cds_te_bp=length(m["te"]),
                   cds_intervals0=m["cds"], te_intervals0=m["te"],
                   any_cds_coverage=r["overlapping_fragments"] > 0 if present else None,
                   any_host_coverage=r["host_fragments"] > 0 if present else None,
                   depth_check="not_requested" if present else "missing_contig")
        for run in ("A", "B"):
            for k in ("label", "reason_code"):
                row[run+"_"+k] = event[run+"_"+k]
        by_event[eid].append(row)
    for eid in events:
        if any(position[eid, sid] != len(models[eid]) for sid in libs):
            raise ValueError("Incomplete library by transcript matrix: "+eid)
    return by_event


def summarize_depth(blocks, fragments):
    """Endpoint sweep of QNAME-unioned aligned blocks. Denominator includes uncovered bases."""
    span = length(blocks)
    edges = Counter()
    count = 0
    for aligned in fragments:
        clipped = intersect(aligned, blocks)
        if clipped:
            count += 1
        for start, end in clipped:
            edges[start] += 1
            edges[end] -= 1
    previous = depth = area = covered = three = 0
    for x, change in sorted(edges.items()):
        width = x-previous
        area += depth*width
        if depth:
            covered += width
        if depth >= 3:
            three += width
        depth += change
        previous = x
    return dict(fragments=count, covered_bp=covered, coverage_fraction=covered/span if span else None,
                mean_fragment_depth=area/span if span else None, ge3x_bp=three,
                ge3x_fraction=three/span if span else None)


def recount(bam, row, min_mapq):
    """Bound BAM I/O to the selected transcript. Use get_blocks independently of CIGAR parsing."""
    cds, te = row["cds_intervals0"], row["te_intervals0"]
    host = minus(cds, te)
    reads, rejected = defaultdict(list), set()
    for read in bam.fetch(row["seqid"], cds[0][0], cds[-1][1]):
        if (read.flag & 0xF04 or read.mapping_quality < min_mapq or
                (read.has_tag("NH") and read.get_tag("NH") != 1)):
            continue
        name = read.query_name
        if not name or name == "*":
            continue
        if read_strand(read, row["library_strand"]) not in (row["strand"], "."):
            rejected.add(name)
        else:
            reads[name].extend(read.get_blocks())
    fragments = [union(v) for name, v in reads.items() if name not in rejected]
    for kind, blocks in (("cds", cds), ("host", host), ("te", te)):
        values = summarize_depth(blocks, fragments)
        for key, value in values.items():
            field = kind+"_"+key
            if field == "cds_fragments":
                field = "overlapping_fragments"
            if field in row and row[field] != value:
                raise ValueError(f"Coverage recount mismatch {row['event_id']} "
                                 f"{row['transcript_id']} {row['sample']} {field}")
            row[field] = value
    row["depth_check"] = "recounted"


def targeted_depth(events, samples, libs, cfg):
    import pysam
    by_sample = defaultdict(list)
    for eid, event in events.items():
        if event["targeted_depth"]:
            for row in samples[eid]:
                if row["bam_contig_present"]:
                    by_sample[row["sample"]].append(row)
    for sid, rows in by_sample.items():
        with pysam.AlignmentFile(libs[sid]["bam"], "rb", require_index=True) as bam:
            for row in sorted(rows, key=lambda r: (r["seqid"], r["cds_intervals0"][0][0])):
                recount(bam, row, cfg["min_bam_mapq"])


def coverage(rows, floor):
    if not rows:
        return "not_applicable"
    peak = max((row["overlapping_fragments"] or 0 for row in rows), default=0)
    if not peak and any(not row["bam_contig_present"] for row in rows):
        return "unobservable"
    if peak == 0:
        return "no_cds_coverage"
    return "low_coverage" if peak < floor else "covered"


def describe(event, rows, cfg):
    floor = cfg["min_unique_host_reads"]
    te_rows = [r for r in rows if r["cds_te_bp"]]
    event["coverage"] = coverage(rows, floor)
    event["te_model_coverage"] = coverage(te_rows, floor)
    event["sample_count"] = len({r["sample"] for r in rows})
    for k, test in (("any_cds", lambda r: r["any_cds_coverage"]),
                    ("any_host", lambda r: r["any_host_coverage"]),
                    ("active_host", lambda r: r["host_active"]),
                    ("te_model_cds", lambda r: r["cds_te_bp"] and r["any_cds_coverage"]),
                    ("supported", lambda r: r["state"] == "supported"),
                    ("conflict", lambda r: r["state"] == "conflict")):
        event["samples_"+k] = sorted({r["sample"] for r in rows if test(r)})
    for k in ("overlapping_fragments", "host_fragments", "host_covered_bp", "host_coverage_fraction",
              "cds_mean_fragment_depth", "cds_ge3x_bp", "cds_ge3x_fraction", "host_mean_fragment_depth",
              "host_ge3x_bp", "te_mean_fragment_depth", "te_ge3x_bp"):
        event["max_"+k] = max((r[k] for r in rows if r.get(k) is not None), default=None)
    for k in JUNCTIONS:
        event["max_"+k] = max((n for r in rows for n in (r[k] or [])), default=None)
    label, reason = event["B_label"], event["B_reason_code"]
    if label != ABSTAIN:
        outcome = label
    elif reason.endswith("_conflict") or event["samples_conflict"]:
        outcome = "abstain_conflict"
    elif reason == "weak_positive":
        outcome = "abstain_weak_positive"
    elif event["coverage"] != "covered":
        outcome = "abstain_"+event["coverage"]
    elif not event["samples_any_host"]:
        outcome = "abstain_no_host_fragments"
    elif reason == MISSING:
        outcome = "abstain_covered_insufficient_rna"
    else:
        outcome = "abstain_other"
    event["B_outcome"] = outcome


def summarize(rows):
    abstained = [r for r in rows if r["B_label"] == ABSTAIN]
    summary = dict(events=len(rows), parents=len({r["parent_event_id"] for r in rows}),
                   genes=len({g for r in rows for g in r["gene_ids"]}),
                   te_genes=len({g for r in rows for g in r["te_gene_ids"]}),
                   targeted_depth_events=sum(r["targeted_depth"] for r in rows))
    for run in ("A", "B"):
        labels = Counter(r[run+"_label"] for r in rows)
        for k in (GENUINE, SWALLOWED, ABSTAIN):
            labels.setdefault(k, 0)
        summary[run+"_labels"] = labels
        summary[run+"_reasons"] = Counter(r[run+"_reason_code"] for r in rows if r[run+"_label"] == ABSTAIN)
    summary["B_outcomes"] = Counter(r["B_outcome"] for r in rows)
    summary["coverage"] = Counter(r["coverage"] for r in rows)
    summary["te_model_coverage"] = Counter(r["te_model_coverage"] for r in rows)
    summary["abstention_coverage"] = Counter(r["coverage"] for r in abstained)
    summary["abstain_no_cds_coverage"] = sum(r["coverage"] == "no_cds_coverage" for r in abstained)
    summary["abstain_low_coverage"] = sum(r["coverage"] == "low_coverage" for r in abstained)
    summary["abstain_conflict"] = sum(r["B_outcome"] == "abstain_conflict" for r in abstained)
    summary["B_transitions"] = Counter(r["A_label"]+" -> "+r["B_label"] for r in rows)
    return summary


def cohorts(pilot: Path, out: Path) -> dict:
    csv.field_size_limit(max(csv.field_size_limit(), 16*1024*1024))
    out.mkdir(parents=True, exist_ok=True)
    libs = index(Path("strand/libraries.tsv"), "sample")
    if not libs:
        raise ValueError("No B libraries")
    cfg = json.loads(Path("B/evidence/PARAMETERS.json").read_text(encoding="utf8"))["config"]["transcript"]
    events = select(pilot)
    models = model_index(events)
    samples = sample_rows(events, models, libs)
    targeted_depth(events, samples, libs, cfg)
    for eid, event in events.items():
        describe(event, samples[eid], cfg)
    rows = sorted(events.values(), key=lambda r: (r["seqid"], r["start0"], r["event_id"]))
    details = [r for event in rows for r in samples[event["event_id"]]]
    table(out/"cohorts.tsv", rows)
    table(out/"cohort_samples.tsv", details)
    report = dict(
        unit="refined_event", libraries=sorted(libs), sample_transcript_rows=len(details),
        depth_recount_rows=sum(r["depth_check"] == "recounted" for r in details),
        groups={g: summarize([r for r in rows if g in r["groups"]]) for g in GROUPS},
        unique_events=summarize(rows),
        definitions=dict(
            groups="Membership may overlap. The union uses each refined event once.",
            original_missing_rna="All descendants of pilot events with reason "+MISSING,
            released_single="Multi-gene parent to singleton, with positive confirmed CDS/TE overlap.",
            reduced_multi="Smaller multi-gene child with confirmed CDS/TE overlap.",
            B_genuine=GENUINE, B_swallowed=SWALLOWED,
            coverage="Maximum overlapping CDS fragments in one library and one transcript; no pooling.",
            te_model_coverage="Same statistic restricted to transcripts with confirmed CDS/TE overlap.",
            no_cds_coverage="All BAM contigs visible, zero aligned CDS fragments in every sample and model.",
            low_coverage=f"Observed CDS fragments >0 and <{cfg['min_unique_host_reads']} at the maximum. "
                         "Descriptive only. Does not replace the host junction gate.",
            host="Coding bases outside confirmed TE overlap. Host coverage alone cannot establish a junction.",
            B_outcomes="One per event. Within abstentions conflict and weak positive precede coverage. "
                       "abstention_coverage independently includes all abstentions.",
            depth="Only original_missing_rna, B_genuine and B_swallowed. Unions of aligned blocks per QNAME "
                  "with B strand and quality filters. Means include all uncovered bases. ge3x counts bases "
                  "covered by at least three distinct fragments in one sample. Missing depth is not zero.",
            maxima="Each max_* column is independent. Consult cohort_samples.tsv for coherent evidence.",
            thresholds={k: cfg[k] for k in ("min_bam_mapq", "min_anchor_bp", "min_unique_host_reads",
                                            "min_unique_reads_per_junction")}))
    (out/"cohorts.json").write_text(json.dumps(report, ensure_ascii=False, indent=2)+"\n", encoding="utf8")
    return report
