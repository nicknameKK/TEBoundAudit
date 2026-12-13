"""Post hoc review of the Arabidopsis landmark panel. No classifier imports.

python cluster/rc_panel.py ORIGINAL_GFF OUT WORK1 WORK2 WORK3 WORK4 WORK5
The five work directories must be in nuclear chromosome order. OUT must be new.
"""
import argparse
from collections import Counter, defaultdict
import csv
import gzip
import hashlib
import json
import os
from pathlib import Path
import re
import sys
import tempfile
from urllib.parse import unquote


CHROMS = "12345"
PANEL = Path(__file__).resolve().with_name("rc_landmarks.tsv")
PURE = "PURE_TE_MISANNOTATED_AS_GENE"
SWALLOWED = "TE_SWALLOWED_EXON"
REPAIR = {"MASKING_TRUNCATED_GENE", "TE_SPLIT_GENE", SWALLOWED}
ABSTAIN = "AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE"
SPLIT_BLOCK = "reference_chimera_or_split_conflict"
FIELDS = {"id", "parent", "gene_id", "gene", "transcript_id", "protein_id", "derives_from",
          "locus_tag", "old_locus_tag", "name", "alias", "gene_synonym", "gene_synonyms",
          "synonym", "synonyms", "gene_name", "gene_symbol", "dbxref", "accession"}
AGI = re.compile(r"AT[1-5]G[0-9]{5}")
GENIC = {"gene", "ncrna_gene", "pseudogene", "transposable_element_gene"}


def check(ok, msg):
    if not ok:
        raise ValueError(msg)


def sha(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def encode(v):
    if v is None:
        return "."
    if isinstance(v, (dict, list, tuple, bool)):
        return json.dumps(v, ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    return str(v)


def rows(path):
    with path.open(encoding="utf8", newline="") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            check(None not in r and None not in r.values(), "Malformed row in "+str(path))
            yield r


def write(path, data, columns=None):
    data = list(data)
    fields = columns or list(dict.fromkeys(k for r in data for k in r))
    check(fields, "Missing header "+str(path))
    with path.open("x", encoding="utf8", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(fields)
        w.writerows([encode(r.get(k)) for k in fields] for r in data)


def attr(s):
    return {k:unquote(v) for item in s.split(";") if "=" in item for k,v in [item.split("=",1)]}


def token(s):
    # Keep periods in clone names. MUG13.5 is not a numbered MUSTANG member.
    key = re.sub(r"[-_\s]+", "", s.strip().upper())
    if re.fullmatch(r"AT(?:FAR1|FHY3|FRS\d+|MUG\d+|MUSTANG\d+)", key):
        key = key[2:]
    return key


def panel():
    items = list(rows(PANEL))
    expected = {"FAR1", "FHY3", *(f"FRS{i}" for i in range(1,13)), *(f"MUG{i}" for i in range(1,9))}
    loci, aliases = {}, {}
    for r in items:
        s, agi = r["symbol"], r["locus"]
        check(AGI.fullmatch(agi) and agi not in loci and r["source"].startswith("https://"), "Bad locus "+s)
        loci[agi] = s
        for text in [s, *r["aliases"].split("|"), r["accession"]]:
            if text != ".":
                key = token(text)
                check(aliases.setdefault(key,s) == s, "Ambiguous alias "+text)
    check(len(loci) == len(expected) and set(loci.values()) == expected, "Incomplete landmark panel")
    return items, loci, aliases


def source(path, loci, aliases):
    """Record exact identifiers and literal field values across all GFF feature types.

    Only an exact AGI on a gene ID is eligible to inherit an audit result.
    Child identifiers, clone names, accessions and other names are trace evidence.
    """
    direct, possible = defaultdict(dict), defaultdict(dict)
    evidence = []
    with (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf8") as f:
        for n,line in enumerate(f,1):
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            x = line.rstrip("\r\n").split("\t")
            check(len(x) == 9, f"Malformed GFF3 at line {n}")
            if x[0] not in CHROMS or len(x[0]) != 1:
                continue
            data = attr(x[8])
            gid = data.get("ID", ".")
            kind = x[2].lower()
            for field, value in data.items():
                k = field.lower()
                if k not in FIELDS:
                    continue
                for text in re.split(r"[,;|]", value):
                    term = text.strip().rsplit(":",1)[-1].upper()
                    base = term.split(".",1)[0]
                    if base in loci:
                        sym = loci[base]
                        method = "agi" if term == base else "child_agi"
                    else:
                        sym = aliases.get(token(term))
                        if not sym and re.fullmatch(r"[A-Z]{2}\d{6}\.\d+",term):
                            sym = aliases.get(base)
                        if not sym:
                            continue
                        method = "symbol" if token(term) == sym else "alias_or_accession"
                    primary = (kind in GENIC and k in ("id","gene_id","locus_tag") and method == "agi")
                    rec = dict(seqid=x[0], gff_id=gid, gene_id=data.get("gene_id",gid.removeprefix("gene:")),
                               feature=x[2], name=data.get("Name","."), start1=int(x[3]), end1=int(x[4]),
                               strand=x[6], biotype=data.get("biotype",data.get("gene_biotype",".")), line_no=n)
                    evidence.append(dict(symbol=sym, **rec, field=field, matched_token=text, method=method,
                                         direct_locus=primary, parent=data.get("Parent",".")))
                    if kind in GENIC:
                        (direct if primary else possible)[sym][n] = rec
    return direct, possible, evidence


class Inputs:
    def __init__(self):
        self.files = {}
        self.sums = {}

    def record(self, p):
        if p not in self.files:
            self.files[p] = dict(path=str(p), bytes=p.stat().st_size, sha256=sha(p))
        return self.files[p]["sha256"]

    def checked(self, work, rel):
        p = work/rel
        stage = p.parent
        if stage not in self.sums:
            src = stage/"SHA256SUMS.txt"
            if not src.is_file():
                src = stage/"SOURCE_SHA256SUMS.txt"
            self.record(src)
            sums = {}
            for line in src.read_text(encoding="utf8").splitlines():
                checksum,name = line.split("  ",1)
                name = name.removeprefix("./")
                check(name not in sums,"Duplicate checksum "+name)
                sums[name] = checksum
            self.sums[stage] = sums
        check(self.record(p) == self.sums[stage].get(p.name), "Checksum mismatch "+str(p))
        return p


class Review:
    def __init__(self, inputs, gff_hash, work, wanted):
        self.genes, self.audit = {}, {}
        self.transcripts, self.drafts = defaultdict(list), defaultdict(list)
        self.settings = set()
        for seq, folder in zip(CHROMS, work, strict=True):
            def path(rel):
                return inputs.checked(folder,rel)
            meta = json.loads(path("topics/summary.json").read_text(encoding="utf8"))
            check(meta["status"] == "PASS" and meta["seqid"] == seq and meta["arm"] == "A"
                  and meta["gff_sha256"] == gff_hash, "Wrong chromosome, annotation or status "+seq)
            self.settings.add(tuple(meta.get(k) for k in ("config_sha256","reference_sha256","te_sha256","host_sha256")))
            for g in rows(path("topics/genes.tsv")):
                if g["gff_id"] in wanted:
                    check(g["seqid"] == seq and g["gff_id"] not in self.genes, "Repeated or misplaced gene")
                    self.genes[g["gff_id"]] = g
            for t in rows(path("topics/transcripts.tsv")):
                if t["gff_id"] in wanted:
                    self.transcripts[t["gff_id"]].append(t)
            draft_ids, found = {}, set()
            for event in rows(path("A/result/audit.tsv")):
                eid = event["event_id"]
                ids = json.loads(event["gene_ids"])
                check(event["seqid"] == seq and event["config_sha256"] == meta["config_sha256"],
                      "Wrong audit input "+eid)
                if event["fix_id"] != ".":
                    check(eid not in draft_ids, "Repeated draft event "+eid)
                    draft_ids[eid] = (event["fix_id"],ids)
                for gid in wanted.intersection(ids):
                    check(gid not in self.audit, "Repeated audit member "+gid)
                    self.audit[gid] = event
            with path("A/result/proposed_fixes.gff3").open(encoding="utf8") as f:
                for line in f:
                    if line.startswith("#") or not line.strip():
                        continue
                    x = line.rstrip("\r\n").split("\t")
                    check(len(x) == 9 and x[0] == seq, "Wrong draft sequence "+seq)
                    if x[2] != "gene":
                        continue
                    a = attr(x[8])
                    eid = a["event_id"]
                    check(eid not in found and draft_ids[eid] == (a["ID"],a["Derives_from"].split(","))
                          and a["status"] == "review_only", "Draft provenance mismatch "+eid)
                    found.add(eid)
                    self.drafts[seq].append((eid, int(x[3]), int(x[4]), x[6]))
            check(found == draft_ids.keys(), "Missing GFF3 drafts on chromosome "+seq)
        check(len(self.settings) == 1, "Mixed chromosome references or configurations")

    def inspect(self, rec):
        gid, seq = rec["gff_id"], rec["seqid"]
        audit = self.audit.get(gid)
        overlaps = [dict(event_id=e, strand=s, span_overlap_bp=min(b,rec["end1"])-max(a,rec["start1"])+1)
                    for e,a,b,s in self.drafts[seq] if a <= rec["end1"] and b >= rec["start1"]
                    and (not audit or e != audit["event_id"])]
        result = dict(rec, scope="non_gene_feature", candidate=False, protection_status="not_assessed",
                      other_draft_span_overlaps=overlaps)
        if rec["feature"].lower() != "gene":
            return result
        g = self.genes[gid]
        check((seq, rec["strand"], rec["start1"], rec["end1"], rec["gene_id"]) ==
              (g["seqid"],g["strand"],int(g["start0"])+1,int(g["end0"]),g["gene_id"]),
              "Topic/source disagreement "+gid)
        result.update(scope=g["scope"], ownership_id=g["event_id"], parent_event_id=g["parent_event_id"],
                      original_mrna=int(g["original_mrna"]), rejected_isoforms=int(g["rejected_isoforms"]),
                      audited_isoforms=int(g["audited_isoforms"]))
        txs = self.transcripts[gid]
        check(len(txs) == len({t["transcript_id"] for t in txs}) == result["audited_isoforms"]
              and bool(audit) == bool(txs) == (g["scope"] == "candidate"), "Gene scope mismatch "+gid)
        if not audit:
            return result
        eid, label = audit["event_id"], audit["label"]
        check(all(g[k] == audit[k] for k in ("event_id","parent_event_id","label","reason_code","fix_id"))
              and g["event_protected"] == audit["protected"], "Audit mismatch "+gid)
        guard, flagged, strong = [], [], []
        for t in txs:
            tid = t["transcript_id"]
            bp, te = int(t["cds_bp"]), int(t["confirmed_te_bp"])
            check(0 <= te <= bp and bp and tid in json.loads(audit["transcript_ids"])
                  and all(t[k] == g[k] for k in ("event_id","gene_id","label","reason_code","event_protected","fix_id")),
                  "Invalid transcript "+tid)
            host = t["strong_host"] == "true"
            own = host and (10*te >= 8*bp or int(t["domain_aa"]) > 0)
            check(t["own_domestication_guard"] == encode(own) and t["naive_10pct"] == encode(10*te >= bp),
                  "Inconsistent transcript guard or baseline "+tid)
            if host:
                strong.append(tid)
            if own:
                guard.append(tid)
            if 10*te >= bp:
                flagged.append(tid)
        event_flagged = any(v >= 0.10 for v in json.loads(audit["cds_te_fraction"]))
        flags = json.loads(audit["evidence_flags"])
        event_guard = "domestication_guard" in flags
        protected = audit["protected"] == "true"
        check(encode(bool(guard)) == g["own_guard"] and encode(bool(flagged)) == g["naive_10pct"]
              and (not guard or (event_guard and protected)) and (not flagged or event_flagged),
              "Gene guard or baseline mismatch "+gid)
        status = ("own_domestication_guard" if guard else "not_explicitly_protected" if not protected
                  else "co_member_domestication_guard" if event_guard else "split_conflict_protection"
                  if audit["reason_code"] == SPLIT_BLOCK else "other_event_protection")
        contexts = {x for t in txs for x in json.loads(t["context_labels"])}
        result.update(candidate=True, event_id=eid, event_gene_ids=json.loads(audit["gene_ids"]),
                      label=label, reason_code=audit["reason_code"], mechanism_tag=audit["mechanism_tag"],
                      protection_status=status, own_guard=bool(guard), event_protected=protected,
                      event_domestication_guard=event_guard, strong_host_tids=strong, guard_tids=guard,
                      unprotected_abstention=label == ABSTAIN and not protected,
                      naive_10pct=bool(flagged), naive_event_10pct=event_flagged, flagged_tids=flagged,
                      max_cds_te_fraction=max(float(t["cds_te_fraction"]) for t in txs),
                      same_transcript_flag_and_guard=bool(set(flagged).intersection(guard)),
                      accepted_domains=sorted({d for t in txs for d in json.loads(t["domains"])}),
                      context_labels=sorted(contexts), context_risk_labels=sorted(contexts & (REPAIR|{PURE})),
                      pure_te_candidate=label == PURE, swallowed_candidate=label == SWALLOWED,
                      repair_candidate=label in REPAIR, draft_exported=audit["fix_id"] != ".",
                      fix_id=audit["fix_id"], draft_review=audit["draft_review"], evidence_flags=flags)
        return result


def totals(data):
    candidates = [r for r in data if r.get("candidate")]
    fields = ("own_guard","event_protected","event_domestication_guard","unprotected_abstention",
              "naive_10pct","naive_event_10pct","same_transcript_flag_and_guard","pure_te_candidate",
              "swallowed_candidate","repair_candidate","draft_exported")
    return dict(panel=len(data), release_match=Counter(x["match"] for x in data),
                scope=Counter(x["scope"] for x in data),
                protection=Counter(x["protection_status"] for x in data),
                formal_genes=len(candidates), formal_events=len({r["event_id"] for r in candidates}),
                labels=Counter(r["label"] for r in candidates),
                other_draft_span_overlap=sum(bool(x.get("other_draft_span_overlaps")) for x in data),
                **{k:sum(x[k] for x in candidates) for k in fields})


def run(gff, out, work):
    inputs = Inputs()
    inputs.record(Path(__file__).resolve())
    inputs.record(PANEL)
    gff_hash = inputs.record(gff)
    items, loci, aliases = panel()
    direct, possible, evidence = source(gff, loci, aliases)
    wanted = {x["gff_id"] for group in (direct,possible) for by_line in group.values()
              for x in by_line.values() if x["feature"].lower() == "gene"}
    review = Review(inputs,gff_hash,work,wanted)
    counts = Counter(r["symbol"] for r in evidence)
    primary, alternative, detail = [], [], []
    claimed = set()
    for item in items:
        s = item["symbol"]
        hits = direct[s]
        extra = {n:r for n,r in possible[s].items() if n not in hits}
        record = dict(item, expected_seqid=item["locus"][2], evidence_rows=counts[s],
                      direct_records=len(hits), alternative_records=len(extra))
        if len(hits) == 1:
            x = next(iter(hits.values()))
            check(x["seqid"] == record["expected_seqid"] and x["line_no"] not in claimed,
                  "Conflicting direct locus identity "+s)
            claimed.add(x["line_no"])
            record.update(match="exact_agi", **review.inspect(x))
            if record["candidate"]:
                for t in review.transcripts[x["gff_id"]]:
                    detail.append(dict(symbol=s, locus=item["locus"], **t))
        else:
            state = ("ambiguous_locus" if hits else "alias_only_review" if extra
                     else "feature_reference_only" if counts[s] else "not_found_in_release")
            record.update(match=state, scope=state, candidate=False, protection_status="not_assessed")
            extra.update(hits)
        primary.append(record)
        for n,x in sorted(extra.items()):
            alternative.append(dict(symbol=s, locus=item["locus"],
                                    match="ambiguous_locus" if n in hits else "unconfirmed_alias",
                                    **review.inspect(x)))

    columns = list(dict.fromkeys(k for r in [*primary,*alternative] for k in r))
    for key in ("gff_id","seqid","event_id","label","reason_code","own_guard","event_protected",
                "naive_10pct","naive_event_10pct","pure_te_candidate","swallowed_candidate",
                "repair_candidate","draft_exported","fix_id"):
        if key not in columns:
            columns.append(key)
    write(out/"landmarks.tsv",primary,columns)
    write(out/"alternative_matches.tsv",alternative,columns)
    write(out/"match_evidence.tsv",evidence,["symbol","seqid","line_no","feature","gff_id","gene_id","parent",
          "name","biotype","start1","end1","strand","field","matched_token","method","direct_locus"])
    write(out/"landmark_transcripts.tsv",detail,None if detail else ["symbol","locus","gff_id","transcript_id"])
    write(out/"INPUT_MANIFEST.tsv",inputs.files.values())
    stats = dict(status="PASS", job_id=os.getenv("LSB_JOBID"), argv=sys.argv, arm="A",
                 gff_sha256=gff_hash, panel_sha256=sha(PANEL), chromosomes=list(CHROMS), total=totals(primary),
                 families={f:totals([r for r in primary if r["family"]==f]) for f in ("FRS","MUSTANG")},
                 unconfirmed_records=len(alternative),
                 unresolved=[r["symbol"] for r in primary if r["match"] != "exact_agi"],
                 review_symbols={k:[r["symbol"] for r in primary if r.get(k)]
                                 for k in ("own_guard","event_protected","naive_10pct","naive_event_10pct",
                                           "pure_te_candidate","swallowed_candidate","repair_candidate",
                                           "draft_exported","other_draft_span_overlaps")},
                 notes=[
                     "Read-only post hoc lookup. The AGI roster comes from the cited papers. "
                     "Only a unique direct locus in the original release can enter the primary analysis.",
                     "Identifier and synonym fields were searched across all nuclear features. "
                     "Names, parent references or cDNA accessions alone cannot establish a replacement AGI. "
                     "Missing records do not establish genomic absence.",
                     "Counts are panel loci except formal_events, which deduplicates event IDs. "
                     "Only formal candidates contribute to decision and guard counts. A dot means not assessed.",
                     "own_guard requires evidence on this locus. Event protection can arise from another member "
                     "or an independent-reference conflict. Abstention alone is not explicit protection.",
                     "naive_10pct refers to a transcript at the named locus. naive_event_10pct includes all members. "
                     "Repair candidates include swallowed, truncated and split labels. Exports are review-only drafts.",
                     "Other draft span overlaps use 1-based inclusive gene bounds on either strand. "
                     "They do not imply CDS overlap or gene editing. No error rate is estimated."])
    (out/"summary.json").write_text(json.dumps(stats,indent=2,ensure_ascii=False)+"\n", encoding="utf8")
    (out/"SHA256SUMS.txt").write_text("".join(f"{sha(p)}  {p.name}\n" for p in sorted(out.iterdir())),
                                       encoding="utf8")
    return stats


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("original_gff", type=Path)
    cli.add_argument("out", type=Path)
    cli.add_argument("work", nargs=5, type=Path)
    args = cli.parse_args()
    csv.field_size_limit(max(csv.field_size_limit(),64<<20))
    target = args.out.resolve()
    check(not args.out.is_symlink() and not target.exists(), "OUT must be new")
    work = [p.resolve(strict=True) for p in args.work]
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=".landmark-",dir=target.parent) as tmp:
        out = Path(tmp)/"panel"
        out.mkdir()
        stats = run(args.original_gff.resolve(strict=True),out,work)
        out.rename(target)
    print(encode(stats))


if __name__ == "__main__":
    main()
