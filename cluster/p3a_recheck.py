"""Read-only Python 3.11 cross-check of the Phase 3A portable review.

Usage: python cluster/p3a_recheck.py REVIEW
No project imports, external commands, original paths or network access.
"""
from bisect import bisect_right
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
from pathlib import Path
import sys
from urllib.parse import unquote


REF = "1b2b999431bdca667b3181c15dcbdc6b38b64001da07eec8149b674a28848754"
CFG = "f488a7f6f1601375c662f6d9ee5e3cce03574b92dd7c8d2a15cf04581ddc002d"
MOVED = "outside_te_window_after_refinement"
AB = "AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE"
LABELS = ("TE_SWALLOWED_EXON", "TE_SPLIT_GENE", "MASKING_TRUNCATED_GENE",
          "PURE_TE_MISANNOTATED_AS_GENE", "GENUINE_TE_EXONIZATION", "CLEAN_INTACT_BOUNDARY", AB)
csv.field_size_limit(64 << 20)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def verify(root):
    sums = root/"SHA256SUMS.txt"
    seen = set()
    for line in sums.read_text(encoding="utf8").splitlines():
        digest, rel = line.split("  ", 1)
        file = (root/rel).resolve(strict=True)
        require(root in file.parents and file not in seen and file != sums and
                file.is_file() and sha(file) == digest, "manifest mismatch: " + rel)
        seen.add(file)
    require(seen and seen == {f for f in root.rglob("*") if f.is_file() and f != sums},
            "unlisted or missing review files")
    return dict(verified_files=len(seen), manifest_sha256=sha(sums))


def rows(path):
    with path.open(encoding="utf8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for r in reader:
            require(None not in r and None not in r.values(), f"malformed {path}:{reader.line_num}")
            yield r


def index(path, *keys):
    out = {}
    keys = keys or ("event_id",)
    for r in rows(path):
        k = tuple(r[c] for c in keys) if len(keys) > 1 else r[keys[0]]
        require(k not in out, f"duplicate {k} in {path}")
        out[k] = r
    return out


def same(actual, expected, what):
    if actual != expected:
        raise ValueError(f"{what}: got {str(actual)[:250]}, expected {str(expected)[:250]}")


def agree(data, expected, what):
    for k, v in expected.items():
        same(data[k], v, what+"."+k)


def summary(folder):
    data = json.loads((folder/"summary.json").read_text(encoding="utf8"))
    same(data["status"], "PASS", str(folder))
    return data


def attributes(text):
    return {k: unquote(v) for item in text.split(";") if "=" in item
            for k, v in [item.split("=", 1)]}


class Union:
    def __init__(self, spans):
        self.starts, self.stops = [], []
        for a, b in sorted(spans):
            if self.stops and self.stops[-1] >= a:
                self.stops[-1] = max(self.stops[-1], b)
            else:
                self.starts.append(a)
                self.stops.append(b)
        self.bp = sum(self.stops)-sum(self.starts)

    def overlap(self, a, b):
        i, total = bisect_right(self.stops, a), 0
        while i < len(self.starts) and self.starts[i] < b:
            total += min(self.stops[i], b)-max(a, self.starts[i])
            i += 1
        return total


def edta(folder):
    qc = folder/"review/genome_qc"
    report, seqs = summary(qc), index(qc/"seqids.tsv", "seqid")
    lengths = {s: int(r["fasta_bp"]) for s, r in seqs.items()}
    require(set(lengths) == set("12345") and sum(lengths.values()) == 119146348,
            "expected all five nuclear sequences")
    known = set("DNA LTR LINE SINE RC RETROPOSON".split())
    skip = set("SATELLITE SIMPLE_REPEAT LOW_COMPLEXITY ARTEFACT RRNA SNRNA TRNA SCRNA".split())
    spans = defaultdict(list)
    with (folder/"Col-0.EDTA.TEanno.gff3").open(encoding="utf8") as f:
        for num, line in enumerate(f, 1):
            if line.startswith("#") or not line.strip():
                continue
            seq, _, _, start, end, _, _, _, detail = line.rstrip("\r\n").split("\t")
            loc = int(start)-1, int(end)
            require(0 <= loc[0] < loc[1] <= lengths[seq], f"EDTA bounds line {num}")
            raw = attributes(detail)["Classification"]
            name = "RC/Helitron" if raw == "helitron" else "DNA/TIR" if raw.upper().startswith("TIR_") else raw
            base = name.split("/")[0].upper()
            if base not in known | skip:
                base = base.split("_")[0]
            spans[seq, "all"].append(loc)
            if base not in skip:
                spans[seq, "retained"].append(loc)
                state = "confirmed" if base in known and "?" not in name else "uncertain"
                spans[seq, state].append(loc)
    stats, tracks = {}, {}
    for seq, r in seqs.items():
        metrics = dict(fasta_bp=lengths[seq], rows=len(spans[seq, "all"]))
        for scope in ("all", "retained", "confirmed", "uncertain"):
            merged = Union(spans[seq, scope])
            field = scope+"_union_bp"
            metrics[field] = merged.bp
            if scope != "all":
                same(merged.bp, int(r[field]), f"Chr{seq} {field}")
            if seq == "4":
                tracks[scope] = merged
        same(metrics["rows"], int(r["rows"]), "EDTA chromosome rows")
        stats[seq] = metrics
    totals = {k: sum(m[k] for m in stats.values()) for k in stats["4"]}
    agree(report, dict(**totals, errors={}, classification_fallback_rows=0, suitable_for_audit=True), "EDTA")
    for m in (totals, *stats.values()):
        m["confirmed_fraction"] = m["confirmed_union_bp"]/m["fasta_bp"]
    return dict(total=totals, by_seqid=stats), tracks


def canonical(owners, ids, strand):
    coords = [[g, int(owners[g]["start0"]), int(owners[g]["end0"])] for g in ids]
    require(coords and all(owners[g]["strand"] == strand and owners[g]["seqid"] == "4" for g in ids)
            and sorted(coords, key=lambda t: t[1:], reverse=strand == "-") == coords, "bad locus order")
    key = json.dumps([REF, "4", strand, coords], separators=(",", ":")).encode()
    return "E"+hashlib.sha256(key).hexdigest()[:24]


def census(work, tracks):
    parents = index(work/"scan/events.tsv")
    original = index(work/"scan/excluded.tsv", "gene_id")
    own = index(work/"refined/gene_ownership.tsv", "gene_id")
    excluded = index(work/"refined/excluded.tsv", "gene_id")
    children = index(work/"refined/lineage.tsv")
    formal = index(work/"refined/events.tsv")
    audit = index(work/"A/result/audit.tsv")
    features = index(work/"A/evidence/features.tsv")
    require(formal and formal.keys() == audit.keys() == features.keys(), "audit/evidence denominator")
    require(not list(rows(work/"A/evidence/sample_support.tsv")), "arm A contains sample support")
    same(excluded, {g: r for g, r in own.items() if r["scope"] != "candidate"}, "excluded genes")
    for g, r in excluded.items():
        same(r["reason"], r["scope"], "exclusion reason "+g)
        same(r["event_id"], canonical(own, [g], r["strand"]), "exclusion ID "+g)
    same({g: r["scope"] for g, r in own.items() if r["parent_event_id"] == "."},
         {g: r["reason"] for g, r in original.items()}, "scan exclusions")
    for table, key, omitted in ((parents, "parent_event_id", original), (children, "event_id", original),
                                 (formal, "event_id", excluded)):
        seen = set()
        for e, r in table.items():
            ids = json.loads(r["gene_ids"])
            require(len(set(ids)) == len(ids) and seen.isdisjoint(ids) and r["seqid"] == "4"
                    and canonical(own, ids, r["strand"]) == e and all(own[g][key] == e for g in ids),
                    "invalid or repeated membership "+e)
            same(int(r["start0"]), min(int(own[g]["start0"]) for g in ids), "start "+e)
            same(int(r["end0"]), max(int(own[g]["end0"]) for g in ids), "end "+e)
            seen.update(ids)
        same(seen, own.keys()-omitted.keys(), "gene coverage")
    for e, row in children.items():
        pid, ids = row["parent_event_id"], json.loads(row["gene_ids"])
        same(row["parent_gene_ids"], parents[pid]["gene_ids"], "lineage "+e)
        a, b = int(row["start0"])-2000, int(row["end0"])+2000
        state = ("confirmed" if tracks["confirmed"].overlap(a, b) else
                 "uncertain_only" if tracks["uncertain"].overlap(a, b) else "none")
        scope = MOVED if state == "none" and len(ids) == 1 else "candidate"
        require(row["local_repeat_state"] == state and row["scope"] == scope and
                (e in formal) == (scope == "candidate") and
                all(own[g]["scope"] == scope and own[g]["parent_event_id"] == pid for g in ids),
                "refinement scope "+e)
        if e in formal:
            same(formal[e]["gene_ids"], row["gene_ids"], "formal membership "+e)
            agree(audit[e], dict(**formal[e], parent_event_id=pid, config_sha256=CFG), "audit "+e)
    before = index(work/"scan/models.tsv", "gene_id", "transcript_id")
    after = index(work/"refined/models.tsv", "gene_id", "transcript_id")
    require({g for g, t in before} == own.keys()-original.keys() and
            all(r["event_id"] == own[g]["parent_event_id"] for (g, t), r in before.items()),
            "parent transcript membership")
    same(after, {(g, t): dict(m, event_id=own[g]["event_id"]) for (g, t), m in before.items()
                 if g not in excluded}, "refined transcript roster")
    stats = dict(chr4_genes=len(own), all_gene_scope=Counter(r["scope"] for r in own.values()),
                 parents=len(parents), refined_children=len(children), events=len(formal), models=len(after))
    return dict(parents=parents, own=own, children=children, audit=audit, features=features,
                before=before, after=after, stats=stats)


def timings(work, data):
    recorded = summary(work/"timing")
    attempts = index(work/"timing/windows.tsv", "stage", "event_id", "kind")
    raw = index(work/"raw_projections.tsv", "stage", "event_id", "kind")
    same(raw.keys(), attempts.keys(), "timing records vs raw index")
    child = index(work/"refined/reprojection.tsv")
    same(child.keys(), data["children"].keys(), "reprojection roster")
    selected = set()
    for e, r in child.items():
        eligible = (data["children"][e]["local_repeat_state"] == "confirmed" and
                    r["old_off_locus"] == "true" and int(r["old_aligned_hits"]) == 0)
        same(r["eligible"], json.dumps(eligible), "eligibility "+e)
        same(r["reprojected"], r["eligible"], "reprojection "+e)
        if eligible:
            selected.add(e)
    groups = defaultdict(Counter)
    time = defaultdict(list)
    for key, r in attempts.items():
        stage, e, kind = key
        agree(raw[key], {k: r[k] for k in ("bytes", "sha256", "log_sha256")}, "projection index "+e)
        group = "child" if stage == "refined" else "parent"
        require((stage == "refined" or stage.startswith("project/part")) and kind in {"core", "padded"}
                and all(math.isfinite(float(r[k])) and float(r[k]) >= 0
                        for k in ("wall_s", "cpu_s", "peak_rss_GB")), "bad timing "+e)
        groups[group, kind][e] += 1
        time[group].append(float(r["wall_s"]))
    result = {}
    for group, expected in (("parent", set(data["parents"])), ("child", selected)):
        same(groups[group, "padded"], Counter(expected), group+" padded projections")
        core = groups[group, "core"]
        require(core <= Counter(expected), group+" orphan core projections")
        agree(recorded[group], dict(n=len(expected), core_rechecks=len(core)), group+" attempts")
        require(math.isclose(sum(time[group]), recorded[group]["total_process_seconds"]), group+" seconds")
        result[group] = dict(windows=len(expected), core_rechecks=len(core), process_seconds=sum(time[group]))
    agree(recorded, dict(formal_events=len(data["audit"]),
                         formal_genes=len({g for g, t in data["after"]})), "timing denominator")
    return result


def recount(work, data, tracks):
    audit = data["audit"]
    models, domains = defaultdict(list), defaultdict(list)
    trace = index(work/"A/result/decision_trace.tsv")
    same(trace.keys(), audit.keys(), "trace roster")
    for m in data["after"].values():
        models[m["event_id"]].append(m)
    for r in rows(work/"A/evidence/domains.tsv"):
        if r["status"] == "accepted":
            domains[r["event_id"], r["transcript_id"]].append((int(r["start_aa"])-1, int(r["end_aa"])))
    drafts = {}
    for line in (work/"A/result/proposed_fixes.gff3").read_text(encoding="utf8").splitlines():
        if not line or line.startswith("#"):
            continue
        fields = line.split("\t")
        if fields[2] == "gene":
            at = attributes(fields[8])
            e = at["event_id"]
            require(e not in drafts and at["status"] == "review_only" and
                    audit[e]["label"] in LABELS[:3] and audit[e]["protected"] == "false", "unsafe draft "+e)
            drafts[e] = at["ID"]
    same(drafts, {e: r["fix_id"] for e, r in audit.items() if r["fix_id"] != "."}, "draft exports")
    records, flagged_genes = {}, set()
    for e, r in audit.items():
        require(r["label"] in LABELS and (r["label"] == AB) == (r["reason_code"] != ".")
                and r["transcript_state"] == "not_provided", "arm A result "+e)
        detail = {(x["gid"], x["tid"]): x for x in json.loads(trace[e]["models"])}
        pieces, sizes, overlaps, hits, guards, tids = [], [], [], [], [], []
        for m in models[e]:
            g, t = m["gene_id"], m["transcript_id"]
            tids.append(t)
            cds = json.loads(m["cds"])
            bp = sum(b-a for a, b in cds)
            require(bp > 0 and bp == Union(cds).bp and all(a < b for a, b in cds), "bad CDS "+t)
            counts = [tracks["confirmed"].overlap(a, b) for a, b in cds]
            pieces.extend(counts)
            sizes.append(bp)
            overlaps.append(sum(counts))
            if 10*sum(counts) >= bp:
                flagged_genes.add(g)
                hits.append(t)
            aa = Union(domains[e, t]).bp
            same(aa, detail[g, t]["domain_aa"], "accepted domain union "+t)
            if detail[g, t]["strong"] and (aa or 10*sum(counts) >= 8*bp):
                guards.append(t)
        for k, v in dict(transcript_ids=tids, cds_bp=sizes, cds_te_bp=pieces,
                         cds_te_fraction=[n/d for n, d in zip(overlaps, sizes, strict=True)]).items():
            same(json.loads(r[k]), v, k+" "+e)
        same(r["protected"], json.dumps(bool(guards)), "guard "+e)
        same("domestication_guard" in json.loads(r["evidence_flags"]), bool(guards), "guard flag "+e)
        records[e] = dict(label=r["label"], reason_code=r["reason_code"], fix_id=r["fix_id"],
                          protected=bool(guards), guard_transcripts=guards, transcript_te_bp=overlaps,
                          flagged_transcripts=hits, naive_10pct=bool(hits), proposed_removal=bool(hits),
                          any_transcript_ge10=bool(hits))
    counts = Counter(r["label"] for r in records.values())
    reasons = Counter(r["reason_code"] for r in records.values() if r["label"] == AB)
    flagged = [r for r in records.values() if r["naive_10pct"]]
    stats = dict(labels={k: counts[k] for k in LABELS}, reasons=reasons, abstentions=counts[AB],
                 explicit_guard_events=sum(r["protected"] for r in records.values()),
                 guard_and_flagged=sum(r["protected"] for r in flagged), drafts=len(drafts))
    baseline = dict(denominator_events=len(records), flagged_events=len(flagged),
                    flagged_genes=len(flagged_genes), any_isoform_recomputed=len(flagged),
                    flagged_transcripts=sum(len(r["flagged_transcripts"]) for r in flagged),
                    by_label={k: sum(r["label"] == k for r in flagged) for k in LABELS},
                    by_reason=Counter(r["reason_code"] for r in flagged if r["label"] == AB))
    return records, stats, baseline


def topics(folder, data, records, stats, baseline):
    report = summary(folder)
    agree(report, dict(**data["stats"], **stats, unique_ownership=True, reference_sha256=REF,
                       config_sha256=CFG), "topics")
    agree(report["coordinate_baseline"], baseline, "topics baseline")
    genes = index(folder/"genes.tsv", "gff_id")
    same(genes.keys(), data["own"].keys(), "gene census")
    for g, source in genes.items():
        agree(data["own"][g], {k: source[k] for k in ("event_id", "parent_event_id", "scope",
                                                      "strand", "start0", "end0")}, "gene "+g)
    same(sum(r["biotype"] == "protein_coding" for r in genes.values()), report["coding_genes"], "coding genes")
    for name in ("events", "coordinate_baseline", "protection"):
        table = index(folder/(name+".tsv"))
        expected = {e for e, r in records.items() if name != "protection" or r["protected"] or r["naive_10pct"]}
        same(table.keys(), expected, name+" roster")
        for e, r in table.items():
            for k, v in records[e].items():
                same(r[k] if isinstance(v, str) else json.loads(r[k]), v, f"{name}.{k} {e}")
    for name, field in (("labels", "label"), ("reasons", "reason_code")):
        table = index(folder/(name+".tsv"), "category")
        same(table.keys(), stats[name].keys(), name+" categories")
        for value, row in table.items():
            subset = [r for r in records.values() if r[field] == value]
            for k, n in dict(events=len(subset), naive_10pct=sum(r["naive_10pct"] for r in subset),
                             protected=sum(r["protected"] for r in subset),
                             protected_and_flagged=sum(r["protected"] and r["naive_10pct"] for r in subset),
                             drafts=sum(r["fix_id"] != "." for r in subset)).items():
                same(int(row[k]), n, value+" "+k)


def domain_changes(root, events):
    def read(group):
        out = defaultdict(Counter)
        for name in ("domains", "review_auxiliary"):
            for r in rows(root/group/"A/evidence"/(name+".tsv")):
                if r["event_id"] not in events:
                    continue
                # The source path may be absolute in one snapshot. Its basename identifies the search.
                key = (name, Path(r["source"]).name, r["transcript_id"], r["domain"],
                       r["start_aa"], r["end_aa"], r["status"], r["protein_len"])
                out[r["event_id"]][key, r["i_evalue"]] += 1
        return out

    p, f = read("pilot"), read("chr4")
    diffs = {}
    for e in sorted(events):
        left, right = p[e]-f[e], f[e]-p[e]
        if not left and not right:
            continue
        shapes = []
        for remainder in (left, right):
            shape = Counter()
            for (key, val), n in remainder.items():
                shape[key] += n
            shapes.append(shape)
        first, second = shapes
        diffs[e] = dict(changed_i_evalue=(first & second).total(), pilot_only=(first-second).total(),
                        chr4_only=(second-first).total())
    return dict(pilot_rows=sum(x.total() for x in p.values()), chr4_rows=sum(x.total() for x in f.values()),
                changed_i_evalue_rows=sum(x["changed_i_evalue"] for x in diffs.values()),
                i_evalue_only_events=sum(not x["pilot_only"] and not x["chr4_only"] for x in diffs.values()),
                other_domain_change_events=sum(bool(x["pilot_only"] or x["chr4_only"]) for x in diffs.values()),
                per_event=diffs)


def compare(root, p, f):
    chosen = sorted(f["parents"])[:100]
    require(len(chosen) == 100 and chosen == list(p["parents"]), "not the lexical first 100 parent IDs")
    pilot = root/"pilot/scan"
    same((pilot/"selected_event_ids.txt").read_text(encoding="utf8").splitlines(), chosen, "pilot ID list")
    selection = index(pilot/"selection.tsv")
    same(list(selection), chosen, "selection order")
    rank = {k: n for n, k in enumerate(f["parents"], 1)}
    for n, e in enumerate(chosen, 1):
        same((int(selection[e]["rank"]), int(selection[e]["source_rank"])), (n, rank[e]), "selection "+e)
    parent_ids = set(chosen)
    ids = {e for e, r in f["children"].items() if r["parent_event_id"] in parent_ids}
    expected = ids & f["audit"].keys()
    same(p["audit"].keys(), expected, "pilot formal events in full run")
    same(p["children"].keys(), ids, "pilot refined denominator")
    same(p["own"], {g: r for g, r in f["own"].items() if r["parent_event_id"] in parent_ids},
         "pilot gene ownership in full run")
    for name, scope in (("parents", parent_ids), ("before", parent_ids), ("after", expected)):
        same(p[name], {k: r for k, r in f[name].items() if r["event_id"] in scope}, "pilot "+name)
    for name in ("windows", "te_overlaps", "gaps"):
        def subset(group):
            return Counter(tuple(sorted(r.items())) for r in rows(root/group/"scan"/(name+".tsv"))
                           if group == "pilot" or r["event_id"] in parent_ids)
        same(subset("pilot"), subset("chr4"), "pilot scan "+name)
    outcome = ("label", "reason_code", "protected", "fix_id")
    report = dict(selection="first 100 ascending event_id strings", parent_windows=len(chosen),
                  child_windows=len(ids), formal_events=len(expected), genes=len(p["own"]),
                  equal_input_and_denominators=True, domains=domain_changes(root, expected))
    for name in ("children", "features", "audit"):
        changed, transitions, columns = {}, {}, Counter()
        for e, a in p[name].items():
            b = f[name][e]
            same(a.keys(), b.keys(), name+" schema")
            keys = sorted(k for k in a if a[k] != b[k])
            if keys:
                changed[e] = keys
                columns.update(keys)
            if name == "audit" and any(k in keys for k in outcome):
                transitions[e] = {k: dict(pilot=a[k], chr4=b[k]) for k in outcome if k in keys}
        report[name] = dict(equal_rows=len(p[name])-len(changed), changed_rows=len(changed),
                            by_column=columns, per_event=changed)
        if name == "audit":
            report["decision_transitions"] = transitions
    return report


def run(root, result):
    result["integrity"] = verify(root)
    result["edta"], tracks = edta(root/"edta")
    same(sha(root/"pilot/INPUT_LOCK.sha256"), sha(root/"chr4/INPUT_LOCK.sha256"), "input lock")
    data = {}
    for group in ("pilot", "chr4"):
        work = root/group
        d = data[group] = census(work, tracks)
        timing = timings(work, d)
        records, stats, baseline = recount(work, d, tracks)
        if group == "chr4":
            topics(work/"topics", d, records, stats, baseline)
        result[group] = dict(**d["stats"], **stats, coordinate_baseline=baseline, timing=timing,
                             ownership_scope="selected parent genes" if group == "pilot" else "whole chromosome")
    result["comparison"] = compare(root, data["pilot"], data["chr4"])
    result["scope"] = ("Internal cross-check of archived tables and EDTA intervals. Host strength comes "
                       "from decision traces. Raw projections and source annotations are not rerun. "
                       "PASS requires matching denominators, not identical domain values or labels.")
    result["status"] = "PASS"


if __name__ == "__main__":
    result = {"status": "FAIL"}
    try:
        require(len(sys.argv) == 2, "usage: python cluster/p3a_recheck.py REVIEW")
        run(Path(sys.argv[1]).resolve(strict=True), result)
    except Exception as exc:
        result["error"] = f"{type(exc).__name__}: {exc}"
    print(json.dumps(result, indent=2, allow_nan=False))
    sys.exit(0 if result["status"] == "PASS" else 1)
