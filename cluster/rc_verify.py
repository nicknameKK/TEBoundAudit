"""Read-only Python 3.11 cross-check of the TEBoundAudit rc1 portable genome review.

Usage: python cluster/rc_verify.py REVIEW
No project imports, external commands, original paths or network access.
"""
from bisect import bisect_right
from collections import Counter, defaultdict
import csv
import hashlib
import json
import math
import tomllib
from itertools import chain, zip_longest
from pathlib import Path
import sys
from urllib.parse import unquote


REF = "1b2b999431bdca667b3181c15dcbdc6b38b64001da07eec8149b674a28848754"
GFF = "39f97354999cc9599ee93198c196d23355f1c34162ae0b98e2b82197cf325903"
HOST = "84976d307b77f1859bb68ec6ea91cf8c0a31f0b3a57b3a552fbce2cc2b89844a"
CHRS = ("1", "2", "3", "4", "5")
SPLIT_CONFLICT = "reference_chimera_or_split_conflict"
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
    require(not sums.is_symlink(), "linked manifest")
    for line in sums.read_text(encoding="utf8").splitlines():
        digest, rel = line.split("  ", 1)
        file = (root/rel).resolve(strict=True)
        require(root in file.parents and file not in seen and file != sums and
                file.is_file() and sha(file) == digest, "manifest mismatch: " + rel)
        seen.add(file)
    require(not any(f.is_symlink() for f in root.rglob("*")), "linked review entries")
    require(seen and seen == {f for f in root.rglob("*") if f.is_file() and f != sums},
            "unlisted or missing review files")
    return dict(verified_files=len(seen), manifest_sha256=sha(sums))


def rows(path):
    with path.open(encoding="utf8", newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        keys = reader.fieldnames
        require(keys and len(set(keys)) == len(keys), "missing or repeated columns: "+str(path))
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


def edta(folder, config):
    qc = folder/"review/genome_qc"
    report, seqs = summary(qc), index(qc/"seqids.tsv", "seqid")
    lengths = {s: int(r["fasta_bp"]) for s, r in seqs.items()}
    require(set(lengths) == set(CHRS) and sum(lengths.values()) == 119146348,
            "expected all five nuclear sequences")
    known = {x.upper() for x in config["include_classes"]}
    skip = {x.upper() for x in config["exclude_classes"]}
    same(known, set("DNA LTR LINE SINE RC RETROPOSON MITE".split()), "rc1 inclusion classes")
    same(skip, set("SATELLITE SIMPLE_REPEAT LOW_COMPLEXITY ARTEFACT RRNA SNRNA TRNA SCRNA".split()),
         "rc1 exclusion classes")
    require(config["uncertain_marker"] == "?" and config["merge_by_union"], "repeat policy")
    gff = folder/"Col-0.EDTA.TEanno.gff3"
    inputs = index(qc/"INPUT_MANIFEST.tsv", "role")
    same(inputs["edta_gff3"]["sha256"], sha(gff), "EDTA input")
    same(inputs["fasta"]["sha256"], REF, "EDTA reference")
    spans = defaultdict(list)
    with gff.open(encoding="utf8") as f:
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
            if base in skip:
                spans[seq, "excluded"].append(loc)
                continue
            spans[seq, "retained"].append(loc)
            state = "confirmed" if base in known and "?" not in name else "uncertain"
            spans[seq, state].append(loc)
            if base not in known:
                spans[seq, "unrecognized"].append(loc)
            if state == "confirmed":
                spans[seq, "mite" if base == "MITE" else "non_mite"].append(loc)
    stats, tracks = {}, defaultdict(dict)
    coverage = index(qc/"coverage.tsv", "seqid", "scope")
    scopes = ("all", "retained", "confirmed", "uncertain", "excluded", "unrecognized")
    for seq, r in seqs.items():
        metrics = dict(fasta_bp=lengths[seq], rows=len(spans[seq, "all"]),
                       mite_rows=len(spans[seq, "mite"]), confirmed_rows=len(spans[seq, "confirmed"]))
        for scope in (*scopes, "mite", "non_mite"):
            merged = Union(spans[seq, scope])
            metrics[scope+"_union_bp"] = merged.bp
            if scope in scopes:
                row = coverage[seq, scope]
                same(merged.bp, int(row["union_bp"]), seq+" "+scope)
                same(len(spans[seq, scope]), int(row["valid_rows"]), seq+" "+scope+" records")
            if scope in ("retained", "confirmed", "uncertain"):
                same(merged.bp, int(r[scope+"_union_bp"]), f"Chr{seq} {scope}")
                tracks[seq][scope] = merged
        same(metrics["rows"], int(r["rows"]), "EDTA chromosome rows")
        metrics["mite_additional_bp"] = metrics["confirmed_union_bp"]-metrics["non_mite_union_bp"]
        stats[seq] = metrics
    totals = {k: sum(m[k] for m in stats.values()) for k in stats["1"]}
    require(totals["mite_rows"] > 0, "no confirmed MITE intervals")
    for scope in scopes:
        same(totals[scope+"_union_bp"], int(coverage["ALL", scope]["union_bp"]), scope+" total")
    main = {k: totals[k] for k in ["fasta_bp", "rows", "confirmed_rows"]+[s+"_union_bp" for s in scopes]}
    agree(report, dict(**main, errors={}, classification_fallback_rows=0, suitable_for_audit=True), "EDTA")
    for m in (totals, *stats.values()):
        m["confirmed_fraction"] = m["confirmed_union_bp"]/m["fasta_bp"]
    return dict(total=totals, by_seqid=stats), tracks


def canonical(seq, owners, ids, strand):
    coords = [[g, int(owners[g]["start0"]), int(owners[g]["end0"])] for g in ids]
    require(coords and all(owners[g]["strand"] == strand and owners[g]["seqid"] == seq for g in ids)
            and sorted(coords, key=lambda t: t[1:], reverse=strand == "-") == coords, "bad locus order")
    key = json.dumps([REF, seq, strand, coords], separators=(",", ":")).encode()
    return "E"+hashlib.sha256(key).hexdigest()[:24]


def stage_locks(work, seq, config, cfg_hash, te_hash):
    for stage in ("scan", "refined", "domains", "A/evidence", "A/result"):
        meta = json.loads((work/stage/"PARAMETERS.json").read_text(encoding="utf8"))
        agree(meta, dict(status="SUCCESS", config_sha256=cfg_hash, config=config), stage)
        if stage == "scan":
            opts = meta["options"]
            agree(opts, dict(seqid=seq, assembly="TAIR10"), "scan target")
            sources = list(rows(work/"scan/INPUT_MANIFEST.tsv"))
            for k, v in dict(fasta=REF, genes=GFF, te=te_hash, config=cfg_hash).items():
                found = [r["sha256"] for r in sources if Path(r["path"]).name == Path(opts[k]).name]
                same(found, [v], "scan input "+k)
        elif stage == "refined":
            same(meta["query_sha256"], HOST, "host reference")
        elif stage == "A/evidence":
            files = meta["evidence_files"]
            require(not any(files[k] for k in ("bam", "sj", "full")), "RNA input in arm A")


def census(work, seq, tracks, cfg_hash):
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
    for g, r in own.items():
        require(r["scope"] in ("candidate", MOVED, "outside_te_window", "no_coding_transcript") and
                (r["scope"] == "candidate") == (r["reason"] == ".") and
                (r["parent_event_id"] != ".") == (r["scope"] in ("candidate", MOVED)), "gene scope "+g)
    for g, r in excluded.items():
        same(r["reason"], r["scope"], "exclusion reason "+g)
        same(r["event_id"], canonical(seq, own, [g], r["strand"]), "exclusion ID "+g)
    same({g: r["scope"] for g, r in own.items() if r["parent_event_id"] == "."},
         {g: r["reason"] for g, r in original.items()}, "scan exclusions")
    for table, key, omitted in ((parents, "parent_event_id", original), (children, "event_id", original),
                                 (formal, "event_id", excluded)):
        seen = set()
        for e, r in table.items():
            ids = json.loads(r["gene_ids"])
            require(len(set(ids)) == len(ids) and seen.isdisjoint(ids) and r["seqid"] == seq
                    and canonical(seq, own, ids, r["strand"]) == e and all(own[g][key] == e for g in ids),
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
            agree(audit[e], dict(**formal[e], parent_event_id=pid, config_sha256=cfg_hash), "audit "+e)
    before = index(work/"scan/models.tsv", "gene_id", "transcript_id")
    after = index(work/"refined/models.tsv", "gene_id", "transcript_id")
    require({g for g, t in before} == own.keys()-original.keys() and
            all(r["event_id"] == own[g]["parent_event_id"] for (g, t), r in before.items()),
            "parent transcript membership")
    same(after, {(g, t): dict(m, event_id=own[g]["event_id"]) for (g, t), m in before.items()
                 if g not in excluded}, "refined transcript roster")
    stats = dict(gff_genes=len(own), all_gene_scope=Counter(r["scope"] for r in own.values()),
                 parents=len(parents), refined_children=len(children), events=len(formal), models=len(after))
    rejected = list(rows(work/"scan/rejected_models.tsv"))
    stats["rejected_rows"] = len(rejected)
    same(rejected, list(rows(work/"refined/rejected_models.tsv")),
         "rejected model roster")
    for e, r in audit.items():
        agree(features[e], {k: r[k] for k in ("seqid", "gene_ids", "transcript_ids", "cds_bp",
                                               "cds_te_bp", "cds_te_fraction", "domain_aa")}, "evidence "+e)
    return dict(parents=parents, own=own, children=children, audit=audit, after=after, stats=stats)


def timings(work, data):
    recorded = summary(work/"timing")
    attempts = index(work/"timing/windows.tsv", "stage", "event_id", "kind")
    raw = index(work/"raw_projections.tsv", "stage", "event_id", "kind")
    same(raw.keys(), attempts.keys(), "timing records vs raw index")
    child = index(work/"refined/reprojection.tsv")
    same(child.keys(), data["children"].keys(), "reprojection roster")
    selected = set()
    for e, r in child.items():
        line = data["children"][e]
        agree(r, {k: line[k] for k in ("scope", "parent_event_id")}, "projection lineage "+e)
        eligible = (line["scope"] == "candidate" and line["local_repeat_state"] == "confirmed" and
                    r["old_status"] == "complete" and
                    r["old_off_locus"] == "true" and int(r["old_aligned_hits"]) == 0)
        same(r["eligible"], json.dumps(eligible), "eligibility "+e)
        same(r["reprojected"], r["eligible"], "reprojection "+e)
        if line["scope"] == "candidate":
            require(r["new_status"] == "complete" and int(r["queries_seen"]) == 53625 and
                    not json.loads(r["capped"]) and not json.loads(r["core_capped"]) and
                    (r["core_result"] == "not_run" or
                     (r["core_status"] == "complete" and int(r["core_queries"]) == 53625)),
                    "incomplete projection metadata "+e)
        if eligible:
            selected.add(e)
    data["stats"]["reprojected"] = len(selected)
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


def features(path):
    with path.open(encoding="utf8") as f:
        same(f.readline().strip(), "##gff-version 3", "draft GFF header")
        for line in f:
            require(not line.startswith("##gff-version"), "duplicate GFF header")
            if line.strip() and not line.startswith("#"):
                yield line.rstrip("\r\n")


def validate_drafts(work, seq, audit, models, confirmed, size):
    """Check hierarchy, exon pairing, transcription order, phases and geometry."""
    blocks, current = {}, None
    for line in features(work/"A/result/proposed_fixes.gff3"):
        chrom, src, kind, x, y, score, strand, phase, detail = line.split("\t")
        a, b, at = int(x)-1, int(y), attributes(detail)
        require(chrom == seq and src == "TEBoundAudit" and score == "." and 0 <= a < b <= size,
                "draft source or coordinates")
        if kind == "gene":
            current = at["event_id"]
            r = audit[current]
            require(current not in blocks and at["ID"] == r["fix_id"] == "review_"+current and
                    at["status"] == "review_only" and r["label"] in LABELS[:3] and
                    r["protected"] == "false" and at["draft_review"] == r["draft_review"] and
                    at["Derives_from"].split(",") == json.loads(r["gene_ids"]), "unsafe draft "+current)
            blocks[current] = []
        require(current and strand == audit[current]["strand"], "orphan or wrong-strand draft feature")
        blocks[current].append((kind, a, b, phase, at))
    same(blocks.keys(), {e for e, r in audit.items() if r["fix_id"] != "."}, "draft exports")
    for e, block in blocks.items():
        r = audit[e]
        fid, tid = r["fix_id"], r["fix_id"]+".t"
        require(len(block) >= 4 and len(block) % 2 == 0, "truncated draft "+e)
        _, start, stop, phase, _ = block[0]
        require(phase == "." and block[1] == ("mRNA", start, stop, ".", {"ID": tid, "Parent": fid}),
                "mRNA hierarchy "+e)
        bp, coords = 0, []
        for i in range(2, len(block), 2):
            kind, a, b, phase, at = block[i]
            require(kind == "exon" and phase == "." and at == {"ID": f"{fid}.e{i//2}", "Parent": tid}
                    and block[i+1] == ("CDS", a, b, str((-bp) % 3), {"ID": fid+".cds", "Parent": tid}),
                    "draft phase or exon/CDS mismatch "+e)
            coords.append((a, b))
            bp += b-a
        if r["strand"] == "-":
            coords.reverse()
        require(bp % 3 == 0 and start == coords[0][0] and stop == coords[-1][1] and
                all(b <= c for (_, b), (c, _) in zip(coords, coords[1:])), "draft order "+e)
        old = Union(x for m in models[e] for x in json.loads(m["cds"]))
        retained = sum(old.overlap(a, b) for a, b in coords)
        same(bp-retained, int(r["draft_added_bp"]), "added bases "+e)
        same(old.bp-retained, int(r["draft_lost_bp"]), "lost bases "+e)
        # Subtract original CDS before intersecting with the independently parsed TE track.
        added = []
        for a, b in coords:
            i = bisect_right(old.stops, a)
            while i < len(old.starts) and old.starts[i] < b:
                if a < old.starts[i]:
                    added.append((a, old.starts[i]))
                a = max(a, old.stops[i])
                i += 1
            if a < b:
                added.append((a, b))
        te = sum(confirmed.overlap(a, b) for a, b in added)
        same(te, int(r["draft_added_te_bp"]), "draft TE bases "+e)
        reported = Union(json.loads(r["draft_added_te_intervals0"]))
        require(reported.bp == te == sum(reported.overlap(a, b) for a, b in added)
                and te == sum(confirmed.overlap(a, b) for a, b in zip(reported.starts, reported.stops)),
                "draft TE intervals "+e)
    return len(blocks)


def split_guards(work, audit, trace, homology, tx):
    """Verify blocked witnesses and all final contexts, without rerunning miniprot."""
    affected = {e for e, r in audit.items() if r["reason_code"] == SPLIT_CONFLICT}
    contexts = defaultdict(dict)
    for row in rows(work/"A/result/transcript_decisions.tsv"):
        e, g = row["event_id"], row["gene_id"]
        require(e in audit and (row["reason_code"] == SPLIT_CONFLICT) == (e in affected),
                "split veto mismatch in transcript decision "+e)
        if e not in affected:
            continue
        key = e, row["context_index"]
        require(g not in contexts[key], "duplicate transcript member "+e)
        contexts[key][g] = row["transcript_id"]
        agree(row, {k: audit[e][k] for k in ("label", "protected", "reason_code", "fix_id")}, "vetoed context "+e)
        same(guard_flags(row), guard_flags(audit[e]), "vetoed context flags "+e)
    witnesses = defaultdict(dict)
    for row in rows(work/"A/result/independent_split_refs.tsv"):
        e, g = row["event_id"], row["gene_id"]
        same(row["blocked"], json.dumps(e in affected), "split blocked "+e)
        require(e in affected, "unblocked arm A witness "+e)
        key = e, row["context_index"]
        require(contexts[key].get(g) == row["transcript_id"] and g not in witnesses[key],
                "invalid split evidence member "+e)
        require(row["ref"] not in (".", "", row["bridge_ref"]) and row["hit_id"] not in ("", ".")
                and row["complete"] in ("true", "false") and int(row["fs"]) == int(row["ptc"]) == 0
                and homology["min_aa_identity"] <= float(row["identity"]) <= 1
                and homology["strong_query_fraction"] <= float(row["qcov_on_member"]) <= 1
                and homology["strong_model_fraction"] <= float(row["model_cds_coverage"]) <= 1,
                "unqualified independent witness "+e)
        metrics = json.loads(tx[g, row["transcript_id"]]["strong_host_hits"])
        match = [h for h in metrics if h["hit_id"] == row["hit_id"]]
        require(len(match) == 1 and match[0]["ref"] == row["ref"] and
                all(math.isclose(float(row[k]), match[0][k], rel_tol=1e-10, abs_tol=1e-12)
                    for k in ("identity", "qcov_on_member", "model_cds_coverage")) and
                json.loads(row["complete"]) == match[0]["complete"] and
                match[0]["ptc"] == match[0]["fs"] == 0, "untraceable witness "+e)
        witnesses[key][g] = row
    require({e for e, c in witnesses} == affected, "missing blocked witness")
    flags = defaultdict(set)
    for (e, c), w in witnesses.items():
        ids = json.loads(audit[e]["gene_ids"])
        same(w.keys(), set(ids), "split witness members "+e)
        refs = [w[g]["ref"] for g in ids]
        require(len(ids) >= 2 and len(set(refs)) == len(ids) and
                len({x["bridge_ref"] for x in w.values()}) == 1, "ambiguous witness refs "+e)
        flags[e].add("independent_split_refs:"+",".join(refs))
    for e, r in audit.items():
        if e in affected:
            require(r["label"] == AB and r["protected"] == "true" and r["fix_id"] == "." and
                    "domestication_guard" not in json.loads(r["evidence_flags"]), "unprotected split veto "+e)
            same(guard_flags(r), flags[e] | {SPLIT_CONFLICT, "independent_split_refs"}, "split flags "+e)
            same(guard_flags(trace[e]), guard_flags(r), "trace split flags "+e)
            ids = set(json.loads(r["gene_ids"]))
            for i in range(int(trace[e]["context_count"])):
                same(contexts[e, str(i)].keys(), ids, "vetoed context roster "+e)
        else:
            require(SPLIT_CONFLICT not in guard_flags(r), "spurious conflict flag "+e)
    return affected


def guard_flags(row):
    return {s for s in json.loads(row["evidence_flags"]) if s == SPLIT_CONFLICT or
            s == "independent_split_refs" or s.startswith("independent_split_refs:")}


def encoded_values(row, expected, label):
    for k, v in expected.items():
        same(row[k] if isinstance(v, str) else json.loads(row[k]), v, label+"."+k)


def strong_hits(summary_row, model, homology):
    hits = json.loads(summary_row["strong_host_hits"])
    ids = [h["hit_id"] for h in hits]
    same(ids, model["strong_hits"], "strong hits "+model["tid"])
    same(len(set(ids)), len(ids), "duplicate hit ID")
    for hit in hits:
        require(hit["trusted"] and hit["strong"] and
                homology["min_aa_identity"] <= hit["identity"] <= 1 and
                homology["strong_query_fraction"] <= hit["qcov_on_member"] <= 1 and
                homology["strong_model_fraction"] <= hit["model_cds_coverage"] <= 1,
                "inconsistent strong host metrics "+model["tid"])
    same(bool(hits), model["strong"], "strong state "+model["tid"])
    return bool(hits)


def recount(work, seq, data, tracks, config, size):
    audit = data["audit"]
    models, domains = defaultdict(list), defaultdict(list)
    trace = index(work/"A/result/decision_trace.tsv")
    tx = index(work/"topics/transcripts.tsv", "gff_id", "transcript_id")
    same(tx.keys(), data["after"].keys(), "topic transcript roster")
    same(trace.keys(), audit.keys(), "trace roster")
    affected = split_guards(work, audit, trace, config["homology"], tx)
    for m in data["after"].values():
        models[m["event_id"]].append(m)
    for r in rows(work/"A/evidence/domains.tsv"):
        if r["status"] == "accepted":
            require(0 <= float(r["i_evalue"]) <= config["overlap"]["domain_i_evalue_max"] and
                    1 <= int(r["start_aa"]) <= int(r["end_aa"]) <= int(r["protein_len"]),
                    "domain threshold "+r["transcript_id"])
            domains[r["event_id"], r["transcript_id"]].append((int(r["start_aa"])-1, int(r["end_aa"])))
    drafts = validate_drafts(work, seq, audit, models, tracks["confirmed"], size)
    records, gene_sets = {}, defaultdict(set)
    for e, r in audit.items():
        require(r["label"] in LABELS and r["label"] != "GENUINE_TE_EXONIZATION"
                and (r["label"] == AB) == (r["reason_code"] != ".")
                and r["transcript_state"] == "not_provided" and not json.loads(r["rna_sample_order"]),
                "arm A result "+e)
        agree(trace[e], {k: r[k] for k in ("label", "reason_code", "protected", "fix_id", "evidence_flags")},
              "trace "+e)
        detail_rows = json.loads(trace[e]["models"])
        detail = {(x["gid"], x["tid"]): x for x in detail_rows}
        require(len(detail) == len(detail_rows) == len(models[e]), "trace model counts "+e)
        pieces, sizes, overlaps, hits, guards, tids, amino = [], [], [], [], [], [], []
        for m in models[e]:
            g, t = m["gene_id"], m["transcript_id"]
            tids.append(t)
            cds = json.loads(m["cds"])
            bp = sum(b-a for a, b in cds)
            require(bp > 0 and bp == Union(cds).bp and cds == sorted(cds)
                    and all(0 <= a < b <= size for a, b in cds), "bad CDS "+t)
            counts = [tracks["confirmed"].overlap(a, b) for a, b in cds]
            te = sum(counts)
            pieces.extend(counts)
            sizes.append(bp)
            overlaps.append(te)
            aa = Union(domains.pop((e, t), [])).bp
            amino.append(aa)
            model = detail[g, t]
            agree(model, dict(domain_aa=aa, bp=counts, cds_bp=bp), "transcript trace "+t)
            strong = strong_hits(tx[g, t], model, config["homology"])
            flagged = 10*te >= bp
            guard = bool(strong and (aa or 10*te >= 8*bp))
            if flagged:
                hits.append(t)
            if guard:
                guards.append(t)
            states = dict(naive_10pct=flagged, strong_host=strong, own_guard=guard,
                          strong_flagged=strong and flagged, strong_flagged_guard=guard and flagged,
                          split_conflict=e in affected)
            for key, value in states.items():
                if value:
                    gene_sets[key].add(g)
            encoded_values(tx[g, t], dict(seqid=seq, event_id=e, cds_bp=bp, confirmed_te_bp=te,
                cds_te_fraction=te/bp, cds_intervals0=cds, cds_te_bp=counts, naive_10pct=flagged,
                uncertain_bp=sum(tracks["uncertain"].overlap(a,b) for a,b in cds), strong_host=strong,
                strong_flagged=strong and flagged, strong_flagged_guard=guard and flagged, domain_aa=aa,
                own_domestication_guard=guard, label=r["label"], reason_code=r["reason_code"],
                split_conflict=e in affected, event_protected=r["protected"] == "true", fix_id=r["fix_id"]),
                "transcript "+t)
        encoded_values(r, dict(transcript_ids=tids, cds_bp=sizes, cds_te_bp=pieces, domain_aa=amino,
                       cds_te_fraction=[n/d for n, d in zip(overlaps, sizes, strict=True)]), "audit "+e)
        protected = bool(guards) or e in affected
        same(r["protected"], json.dumps(protected), "guard "+e)
        same("domestication_guard" in json.loads(r["evidence_flags"]), bool(guards), "guard flag "+e)
        require(not protected or (r["fix_id"] == "." and r["label"] == AB), "protected call "+e)
        records[e] = dict(seqid=seq, label=r["label"], reason_code=r["reason_code"], fix_id=r["fix_id"],
                          protected=protected, domestication_guard=bool(guards), split_conflict=e in affected,
                          guard_transcripts=guards, transcript_te_bp=overlaps, flagged_transcripts=hits,
                          naive_10pct=bool(hits), proposed_removal=bool(hits), any_transcript_ge10=bool(hits))
    require(not domains, "accepted domain outside the transcript denominator")
    counts = Counter(r["label"] for r in records.values())
    reasons = Counter(r["reason_code"] for r in records.values() if r["label"] == AB)
    flagged = [r for r in records.values() if r["naive_10pct"]]
    stats = dict(labels={k: counts[k] for k in LABELS}, reasons=reasons, abstentions=counts[AB],
                 explicit_guard_events=sum(r["domestication_guard"] for r in records.values()),
                 guard_and_flagged=sum(r["domestication_guard"] for r in flagged),
                 protected_events=sum(r["protected"] for r in records.values()),
                 protected_and_flagged=sum(r["protected"] for r in flagged),
                 split_conflict_events=len(affected), split_conflict_genes=len(gene_sets["split_conflict"]),
                 split_conflict_and_flagged=sum(r["split_conflict"] for r in flagged),
                 guard_genes=len(gene_sets["own_guard"]), strong_host_genes=len(gene_sets["strong_host"]),
                 strong_flagged_genes=len(gene_sets["strong_flagged"]),
                 strong_flagged_guard_genes=len(gene_sets["strong_flagged_guard"]),
                 flagged_events=len(flagged), drafts=drafts)
    same_model = [len(set(r["guard_transcripts"]) & set(r["flagged_transcripts"])) for r in flagged]
    stats.update(strong_flagged_guard_events=sum(bool(n) for n in same_model),
                 strong_flagged_guard_transcripts=sum(same_model),
                 same_transcript_guard_and_flagged=sum(bool(n) for n in same_model),
                 protected_genes=sum(len(json.loads(audit[e]["gene_ids"]))
                                     for e, r in records.items() if r["protected"]),
                 independent_split_rows=sum(1 for r in rows(work/"A/result/independent_split_refs.tsv")))
    baseline = dict(denominator_events=len(records), flagged_events=len(flagged),
                    flagged_genes=len(gene_sets["naive_10pct"]), any_isoform_recomputed=len(flagged),
                    flagged_transcripts=sum(len(r["flagged_transcripts"]) for r in flagged),
                    by_label={k: sum(r["label"] == k for r in flagged) for k in LABELS},
                    by_reason=Counter(r["reason_code"] for r in flagged if r["label"] == AB))
    return records, stats, baseline, gene_sets


def strata(folder, records, stats):
    for name, field in (("labels", "label"), ("reasons", "reason_code")):
        table = index(folder/(name+".tsv"), "category")
        same(table.keys(), stats[name].keys(), name+" categories")
        for value, row in table.items():
            subset = [r for r in records.values() if r[field] == value]
            check = dict(events=len(subset), naive_10pct=sum(r["naive_10pct"] for r in subset),
                         protected=sum(r["protected"] for r in subset),
                         domestication_guard=sum(r["domestication_guard"] for r in subset),
                         split_conflict=sum(r["split_conflict"] for r in subset),
                         protected_and_flagged=sum(r["protected"] and r["naive_10pct"] for r in subset),
                         drafts=sum(r["fix_id"] != "." for r in subset))
            for k, n in check.items():
                same(int(row[k]), n, value+" "+k)


def topics(folder, data, records, stats, baseline, sets, cfg_hash, te_hash):
    report = summary(folder)
    genes = index(folder/"genes.tsv", "gff_id")
    same(genes.keys(), data["own"].keys(), "gene census")
    for g, source in genes.items():
        agree(data["own"][g], {k: source[k] for k in ("seqid", "event_id", "parent_event_id", "scope",
                                                      "strand", "start0", "end0")}, "gene "+g)
        if source["scope"] == "candidate":
            encoded_values(source, {k: g in ids for k, ids in sets.items()}, "gene flags "+g)
            e = source["event_id"]
            encoded_values(source, dict(event_protected=records[e]["protected"], label=records[e]["label"],
                                        reason_code=records[e]["reason_code"], fix_id=records[e]["fix_id"]), "gene "+g)
    biotypes = Counter(r["biotype"] for r in genes.values())
    stats.update(coding_genes=biotypes["protein_coding"], formal_genes=data["stats"]["all_gene_scope"]["candidate"])
    agree(report, dict(**data["stats"], **stats, gene_biotypes=biotypes, unique_ownership=True,
                       reference_sha256=REF, config_sha256=cfg_hash, te_sha256=te_hash), "topics")
    agree(report["coordinate_baseline"], baseline, "topics baseline")
    focus = index(folder/"strong_flagged_guard_genes.tsv", "gff_id")
    same(focus, {g: genes[g] for g in sets["strong_flagged_guard"]}, "strong flagged protected genes")
    for name in ("events", "coordinate_baseline", "protection", "split_conflicts"):
        table = index(folder/(name+".tsv"))
        if name == "protection":
            expected = {e for e, r in records.items() if r["protected"] or r["naive_10pct"]}
        elif name == "split_conflicts":
            expected = {e for e, r in records.items() if r["split_conflict"]}
        else:
            expected = records.keys()
        same(table.keys(), expected, name+" roster")
        for e, r in table.items():
            encoded_values(r, records[e], name+" "+e)
    strata(folder, records, stats)


def exact_stream(actual, expected, label):
    n = 0
    for a, b in zip_longest(actual, expected):
        n += 1
        require(a == b, f"genome merge {label} record {n}")
    return n


def merged_files(root, works):
    """Compare full rows in chromosome order, including every draft child feature."""
    out = root/"genome"
    paths = {"A/audit": "A/result/audit", "A/independent_split_refs": "A/result/independent_split_refs",
             "gene_ownership": "refined/gene_ownership", "excluded": "refined/excluded",
             "rejected_models": "refined/rejected_models"}
    topics = ("events genes transcripts coordinate_baseline protection cases contexts source_transcripts "
              "multi_isoform_genes isoform_disagreements isoform_conflict strong_flagged_guard_genes split_conflicts")
    paths.update({"topics/"+s: "topics/"+s for s in topics.split()})
    counts = {}
    for name, local in paths.items():
        concat = chain.from_iterable(rows(w/(local+".tsv")) for w in works)
        counts[name] = exact_stream(rows(out/(name+".tsv")), concat, name)
    gff = chain.from_iterable(features(w/"A/result/proposed_fixes.gff3") for w in works)
    counts["draft_features"] = exact_stream(features(out/"A/proposed_fixes.gff3"), gff, "proposed_fixes.gff3")
    return counts


def aggregate(groups):
    """Sum integer counts without dropping zero-count labels."""
    total = {}
    for group in groups:
        for k, v in group.items():
            if isinstance(v, int):
                total[k] = total.get(k, 0)+v
            elif isinstance(v, dict):
                total.setdefault(k, Counter()).update(v)
    return total


def run(root, result):
    result["integrity"] = verify(root)
    defaults = root/"config/defaults.toml"
    cfg_hash = result["config_sha256"] = sha(defaults)
    config = tomllib.loads(defaults.read_text(encoding="utf8"))
    require(config["scan"]["te_flank_bp"] == 2000 and config["benchmark"]["baseline_cds_threshold"] == 0.10
            and config["overlap"]["pure_cds_fraction"] == 0.80, "rc1 geometry thresholds")
    agree(config["homology"], dict(min_aa_identity=0.60, min_anchor_aa=30, strong_query_fraction=0.80,
                                   strong_model_fraction=0.80), "rc1 host thresholds")
    te_hash = sha(root/"edta/Col-0.EDTA.TEanno.gff3")
    result["edta"], tracks = edta(root/"edta", config["repeats"])
    result["chromosomes"] = {}
    seen_genes, seen_events, combined = set(), set(), {}
    counts, baselines = [], []
    works = [root/("Chr"+seq) for seq in CHRS]
    for seq, work in zip(CHRS, works, strict=True):
        stage_locks(work, seq, config, cfg_hash, te_hash)
        data = census(work, seq, tracks[seq], cfg_hash)
        timing = timings(work, data)
        local_ids = set(data["parents"]) | {r["event_id"] for r in data["own"].values()}
        require(seen_genes.isdisjoint(data["own"]) and seen_events.isdisjoint(local_ids),
                "duplicate cross-chromosome gene or event in "+seq)
        seen_genes.update(data["own"])
        seen_events.update(local_ids)
        bp = result["edta"]["by_seqid"][seq]["fasta_bp"]
        records, stats, baseline, sets = recount(work, seq, data, tracks[seq], config, bp)
        topics(work/"topics", data, records, stats, baseline, sets, cfg_hash, te_hash)
        local = dict(**data["stats"], **stats)
        counts.append(local)
        baselines.append(baseline)
        result["chromosomes"][seq] = dict(**local, coordinate_baseline=baseline, timing=timing)
        combined.update(records)
        del data
    total, base = aggregate(counts), aggregate(baselines)
    require(len(seen_genes) == total["gff_genes"] and len(combined) == total["events"] ==
            base["denominator_events"] == sum(total["labels"].values()) and
            total["abstentions"] == sum(total["reasons"].values()), "genome denominator")
    same(total["protected_events"], total["explicit_guard_events"]+total["split_conflict_events"],
         "protection denominator")
    merged = merged_files(root, works)
    same(merged["A/audit"], len(combined), "merged audit rows")
    same(merged["gene_ownership"], len(seen_genes), "merged gene rows")
    strata(root/"genome/topics", combined, total)
    reported = summary(root/"genome")
    agree(reported, dict(**total, config_sha256=cfg_hash, reference_sha256=REF, gff_sha256=GFF,
                         host_sha256=HOST, te_sha256=te_hash, unique_ownership=True), "genome")
    agree(reported["coordinate_baseline"], base, "genome baseline")
    by_chr = index(root/"genome/by_chromosome.tsv", "seqid")
    by_reason = index(root/"genome/reasons_by_chromosome.tsv", "seqid")
    same(by_chr.keys(), set(CHRS) | {"nuclear"}, "chromosome roster")
    same(by_chr.keys(), by_reason.keys(), "reason roster")
    for seq, stat in zip((*CHRS, "nuclear"), [*counts, total], strict=True):
        numbers = {k: n for k, n in stat.items() if type(n) is int}
        encoded_values(by_chr[seq], {**numbers, **stat["labels"]}, seq+" totals")
        encoded_values(by_reason[seq], {k: stat["reasons"].get(k, 0) for k in total["reasons"]},
                       seq+" abstentions")
    result["genome"] = dict(**total, coordinate_baseline=base, merged_rows=merged, unique_ownership=True)
    result["scope"] = ("Portable consistency audit. TE coverage and CDS intersections are recomputed from GFF3. "
                       "Host and domain checks use archived metrics, not a rerun of miniprot or HMMER. "
                       "The top-level manifest verifies internal integrity, not external authenticity.")
    result["status"] = "PASS"


if __name__ == "__main__":
    result = {"status": "FAIL"}
    try:
        require(len(sys.argv) == 2, "usage: python cluster/rc_verify.py REVIEW")
        run(Path(sys.argv[1]).resolve(strict=True), result)
    except Exception as exc:
        result["error"] = f"{type(exc).__name__}: {exc}"
    print(json.dumps(result, indent=2, allow_nan=False))
    sys.exit(0 if result["status"] == "PASS" else 1)
