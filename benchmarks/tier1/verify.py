"""Independent, read-only Tier 1 consistency audit. Run in the job directory."""
from collections import Counter
import csv
import gzip
import hashlib
from itertools import product
import json
import math
from pathlib import Path
import shutil
import statistics
import sys
import tomllib
import traceback


OUT = Path("validation")
REPORT = {"checks_failed": [], "runs": {}}
SCENARIOS = []
SW = "TE_SWALLOWED_EXON"
SP = "TE_SPLIT_GENE"
TR = "MASKING_TRUNCATED_GENE"
TE = "PURE_TE_MISANNOTATED_AS_GENE"
AB = "AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE"
LABELS = [SW, SP, TR, TE, "GENUINE_TE_EXONIZATION", "CLEAN_INTACT_BOUNDARY", AB]
CODE = dict(zip(("".join(x) for x in product("TCAG", repeat=3)),
                "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG", strict=True))


def check(ok, msg):
    if not ok:
        REPORT["checks_failed"].append(msg)


def sha(path):
    with Path(path).open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def load(path):
    return json.loads(Path(path).read_text())


def read(path):
    with Path(path).open(newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def index(path, field="event_id"):
    rows = load(path) if path.endswith(".json") else read(path)
    data = {x[field]: x for x in rows}
    check(len(data) == len(rows) and len(data) > 0, path + " empty or duplicate " + field)
    return data


def fa(path):
    data = {}
    with Path(path).open() as f:
        for line in f:
            if line.startswith(">"):
                name = line[1:].split()[0]
                check(name not in data, f"duplicate FASTA record {path} {name}")
                data[name] = ""
            else:
                data[name] += line.strip()
    return data


def library(truth, cfg):
    p = load("prep/provenance.json")
    allseq = fa("prep/col0_for_screen.faa")
    clean = fa("prep/clean_host.faa")
    keep = index("prep/kept_proteins.tsv", "protein_id")
    drop = index("prep/excluded_proteins.tsv", "protein_id")
    source = index("prep/INPUT_MANIFEST.tsv", "role")["col_proteins"]
    check(len(allseq) == p["source_records"] == 48321 and p["te_screened"] and
          p["source_sha256"] == source["sha256"] == source["expected_sha256"] and
          p["species"] == "Arabidopsis thaliana", "invalid Col-0 provenance")
    check(set(keep).isdisjoint(drop) and set(keep) | set(drop) == set(allseq)
          and set(clean) == set(keep) and p["kept"] == len(keep) and p["excluded"] == len(drop)
          and p["clean_sha256"] == sha("prep/clean_host.faa"), "host library partition mismatch")
    for pid, row in (keep | drop).items():
        seq = allseq[pid]
        check(row["sequence_sha256"] == hashlib.sha256(seq.encode()).hexdigest()
              and int(row["length_aa"]) == len(seq) and (pid in keep) == (row["reason"] == "retained")
              and (pid not in keep or (seq == clean[pid] and row["domains_1based_inclusive"] in ("", "."))),
              "bad source row " + pid)
    chosen = load("prep/templates.json")[:cfg["events_per_scenario"]]
    if Path("PANEL").exists():
        excluded = load("prep/primary_id_exclusions.json")
        check(all({r[k] for r in excluded}.isdisjoint(r[k] for r in chosen)
                  for k in ("gene_id", "host_gene_id", "id", "host_id")), "prior-panel reuse")
        check(sum(.80 <= t["aa_identity"] < .85 for t in chosen) == 5 and
              sum(.85 <= t["aa_identity"] < .90 for t in chosen) == 5, "sensitivity strata")
        REPORT["panel"] = Path("PANEL").read_text().strip()
        if REPORT["panel"] == "phase15_holdout":
            cohorts = Counter(r["source"] for r in excluded)
            check(cohorts == {"p1.mdARXBWJ":20,"p1.SIJ0CltD":10}, "incomplete exclusions")
            REPORT["excluded_pairs"] = cohorts
    identities = []
    strings = set(clean.values())
    for t in chosen:
        dna, cds = t["dna"], t["cds"]
        coding = "".join(dna[a:b] for a, b in cds)
        aa = "".join(CODE[coding[i:i+3]] for i in range(0, len(coding), 3))
        ref = clean[t["host_id"]]
        identity = sum(a == b for a, b in zip(aa[:-1], ref, strict=True))/len(ref)
        identities.append(identity)
        check(aa == t["protein"]+"*" and aa.startswith("M") and aa.count("*") == 1
              and not t["repeat_overlap_bp"] and len(cds) >= cfg["min_template_exons"]
              and all(dna[b:b+2] == "GT" and dna[c-2:c] == "AG"
                      for (_, b), (c, _) in zip(cds, cds[1:])), "bad template " + t["id"])
        check(t["id"] not in clean and aa[:-1] not in strings and ref == t["host_protein"]
              and math.isclose(t["aa_identity"], identity), "reference leakage/mismatch " + t["id"])
    check(Counter((r["template_id"], r["scenario"]) for r in truth.values()) ==
          Counter((t["id"], f"{s:02d}") for t in chosen for s in range(1, 13)), "cohort mismatch")
    REPORT["library"] = dict(source=len(allseq), retained=len(keep), excluded=len(drop),
                             species=p["species"], release=p["release"], templates=len(chosen),
                             source_contigs=Counter(t["seqid"] for t in chosen),
                             source_strands=Counter(t["strand"] for t in chosen),
                             identity_min=min(identities), identity_mean=statistics.mean(identities),
                             identity_max=max(identities))
    return set(clean)


def projections(ids, truth, cfg):
    params = load("project/PARAMETERS.json")
    log = Path("project/project_commands.jsonl")
    check(params["commands_sha256"] == sha(log), "command stream digest")
    records = [json.loads(line) for line in log.read_text().splitlines()]
    check(all(r["event_id"] == Path(r["argv"][-2]).stem for r in records if r["event_id"]),
          "command stream event mismatch")
    commands = [r["argv"] for r in records]
    options = []
    for flag, field in zip("tTjepGN", ("threads", "genetic_code", "splice_model", "extension_bp", "p", "G", "N")):
        options.extend(["-"+flag, str(cfg[field])])
    options.extend(["--"+k+"="+str(cfg[k]) for k in ("outn", "outs", "outc")])
    options.extend(["--gff", "-u"])
    calls = Counter()
    versions = 0
    for cmd in commands:
        check(cmd[1:1+len(options)] == options and Path(cmd[0]).name == "miniprot",
              "unexpected parameters " + str(cmd))
        if cmd[-1] == "--version":
            versions += 1
        else:
            check(cmd[-1].endswith("/prep/clean_host.faa") and len(cmd) == len(options)+3
                  and cmd[-2].endswith(".fa"), "wrong input " + str(cmd))
            calls[Path(cmd[-2]).stem] += 1
    check(params["miniprot_version"] == cfg["version"] and versions == 1
          and calls == Counter(truth.keys()), "miniprot version or invocation count mismatch")
    raw = sorted(Path("project/raw").glob("*.gff3.gz"))
    check({p.name[:-8] for p in raw} == set(truth), "raw file keys differ from truth")
    nrows = 0
    for path in raw:
        seen = set()
        with gzip.open(path, "rt") as f:
            for line in f:
                if line.startswith("##PAF\t"):
                    seen.add(line.split("\t", 2)[1])
                    nrows += 1
        check(seen == ids, f"{path} missing={len(ids-seen)} extra={len(seen-ids)}")
    REPORT["projection"] = dict(raw_files=len(raw), commands=len(commands), query_ids=len(ids),
                                version=params["miniprot_version"], paf_rows=nrows)


def draft(folder, rows, cfg):
    path = Path(folder)/"proposed_fixes.gff3"
    check(path.stat().st_mode & 0o777 == int(cfg["file_mode"], 8), f"{path} unsafe permissions")
    seen, parents = set(), set()
    spans = Counter()
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            continue
        fields = line.split("\t")
        attrs = dict(x.split("=", 1) for x in fields[8].split(";"))
        if fields[2] == "gene":
            eid = attrs["event_id"]
            row = rows[eid]
            check(row["label"] in cfg["labels"] and row["protected"] == "false" and eid not in seen
                  and row["fix_id"] == attrs["ID"] and attrs["status"] == "review_only"
                  and attrs["Derives_from"].split(",") == json.loads(row["gene_ids"]),
                  f"{folder} unsafe draft {eid}")
            seen.add(eid)
            parents = {attrs["ID"]}
        else:
            check(fields[2] in ("mRNA", "exon", "CDS") and attrs["Parent"] in parents, "orphan draft")
            if fields[2] == "mRNA":
                parents.add(attrs["ID"])
        check(fields[0] == row["seqid"] and fields[6] == row["strand"], "draft location " + eid)
        spans[eid, fields[2]] += 1
    check(seen == {k for k, v in rows.items() if v["fix_id"] != "."}
          and all(spans[k, "mRNA"] == 1 and spans[k, "exon"] == spans[k, "CDS"] > 0 for k in seen),
          "draft hierarchy/count mismatch " + folder)
    return len(seen)


def recompute(folder, source, truth, cfg):
    pred = index(source)
    binary = folder == "score_overlap"
    keys = ["PURGE", "KEEP"] if binary else LABELS
    check(set(pred) == set(truth), folder+" event mismatch")
    report = REPORT["runs"][folder] = {}
    if source.endswith("/audit.tsv"):
        sub = source.split("/")[0]
        obj = index(sub+"/audit.json")
        check(set(obj) == set(pred) and all(
            obj[k]["label"] == row["label"] and obj[k]["gene_ids"] == json.loads(row["gene_ids"])
            and (obj[k]["reason_code"] or ".") == row["reason_code"] for k, row in pred.items()),
            "audit JSON/TSV mismatch " + folder)
        report["drafts"] = draft(sub, pred, cfg["fixes"])
    observed = Counter()
    calls = []
    for eid, row in truth.items():
        p = pred[eid]
        check(json.loads(p["gene_ids"]) == json.loads(row["gene_ids"]) and p["seqid"] == row["seqid"]
              and p["label"] in keys, "wrong cluster or label " + eid)
        y = row["expected_label"]
        if binary:
            y = "PURGE" if y in (SW, TE) else "KEEP"
        observed[y, p["label"]] += 1
        calls.append((row["scenario"], y, p["label"], p["reason_code"]))
        if folder == "score_homology" and row["scenario"] == "06":
            check(p["label"] == AB, "homology-only 06 not abstained " + eid)
    matrix = index(folder+"/confusion_matrix.tsv", "truth")
    check(set(matrix) == set(keys) and all(int(matrix[y][z]) == observed[y,z]
          for y in keys for z in keys), folder+" matrix mismatch")
    for i in range(1, 13):
        s = f"{i:02d}"
        subset = [r for r in calls if r[0] == s]
        SCENARIOS.append([folder, s, len(subset), sum(y == z for _, y, z, _ in subset),
                          json.dumps(Counter(r[2] for r in subset), sort_keys=True),
                          json.dumps(Counter(r[3] for r in subset), sort_keys=True)])
    metrics = {r["metric"]: r for r in read(folder+"/metrics.tsv") if r["group"] == "all"}
    summary = load(folder+"/summary.json")
    check(summary["n_events"] == len(calls), "summary cardinality " + folder)
    def rate(name, cases, hit):
        rows = [(y, z) for s, y, z, _ in calls if not cases or s in cases]
        k, n = sum(hit(y, z) for y, z in rows), len(rows)
        v = metrics[name]
        check((int(v["numerator"]), int(v["denominator"])) == (k,n) and
              math.isclose(k/n, float(v["value"])) and math.isclose(k/n, summary["primary_metrics"][name]),
              folder+" rate mismatch "+name)
        report[name] = [k,n]
    rate("accuracy", [], lambda y,z: y == z)
    rate("false_purge", ["06","12"], lambda y,z: z in (SW,TE,"PURGE"))
    rate("control_purge", ["07","08"], lambda y,z: z in (SW,TE,"PURGE"))
    if not binary:
        rate("false_artifact", ["07","08"], lambda y,z: z in LABELS[:4])
        rate("tandem_paralog_false_split", ["08"], lambda y,z: z == SP)
        rate("abstention", [], lambda y,z: z == AB)
        rate("unexpected_abstention", [f"{i:02d}" for i in range(1,9)], lambda y,z: z == AB)


def main():
    OUT.mkdir(exist_ok=False)
    try:
        shutil.copyfile(__file__, OUT/"verify.py")
        cfg = tomllib.loads(Path("config/defaults.toml").read_text())
        truth = index("sim/truth.tsv")
        check(len(truth) == cfg["benchmark"]["events_per_scenario"]*12, "truth cardinality")
        ids = library(truth, cfg["benchmark"])
        for stage in ("scan", "project", "evidence", "result", "baselines", "homology_evidence", "homology"):
            paths = [Path(r["path"]).name for r in read(stage+"/INPUT_MANIFEST.tsv")]
            check(set(paths).isdisjoint({"truth.tsv", "templates.json", "transformations.tsv", "self_checks.tsv"}),
                  "truth leakage " + stage)
            if stage == "homology_evidence":
                check(set(paths).isdisjoint({"domains.tsv", "sj.tab", "full.bed12"}), "homology data leakage")
        for path in ("scan/events.tsv", "evidence/features.tsv", "homology_evidence/features.tsv"):
            check(set(index(path)) == set(truth), "event count " + path)
        projections(ids, truth, cfg["miniprot"])
        for folder, source in (("score", "result/audit.tsv"), ("score_overlap", "baselines/overlap.tsv"),
                               ("score_naive", "baselines/naive.tsv"), ("score_homology", "homology/audit.tsv")):
            recompute(folder, source, truth, cfg)
    except Exception:
        REPORT["checks_failed"].append(traceback.format_exc())
    REPORT["status"] = "FAILED" if REPORT["checks_failed"] else "OK"
    with (OUT/"scenarios.tsv").open("x", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["run", "scenario", "events", "correct", "label_counts", "reason_counts"])
        w.writerows(SCENARIOS)
    (OUT/"summary.json").write_text(json.dumps(REPORT, indent=2)+"\n")
    (OUT/"SHA256SUMS.txt").write_text("".join(f"{sha(p)}  {p.name}\n" for p in sorted(OUT.iterdir())))
    print(json.dumps(REPORT))
    return int(bool(REPORT["checks_failed"]))


if __name__ == "__main__":
    sys.exit(main())
