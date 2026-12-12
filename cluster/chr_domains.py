"""Search translated audit models against two pinned REXdb profile libraries.

These local translations are targets for hmmsearch only. They must never enter
the cross-species miniprot query library.
"""
import argparse
from collections import Counter
import hashlib
import math
import os
from pathlib import Path
import re
import shutil
import subprocess

from benchmarks.tier1 import prepare
from teboundaudit.common import Stage, checksums, digest, orient, table
from teboundaudit.support import _domains, _TE


# Source: p1.mdARXBWJ/prep/INPUT_MANIFEST.tsv.
PIN = {
    "hmmsearch": "afbcad8930a4b1252023fcb2f9d35e3a5a5c92ce768370ea6576a3644dff51ab",
    "viridiplantae": "361533077184f805066b89787ab56590cbcb380c00759c3f826564c00888247f",
    "tir": "88fe86310a91c21c053f8e9b947df2975f86e4344be0deb66dd6f0edd5d85b72",
}


def translate(event, tx):
    """CDS records in genomic order. Preserve partial codons across junctions."""
    strand, offset, dna = event["strand"], event["offset"], event["dna"]
    parts, phases = tx["cds"], tx["phases"]
    if strand not in ("+", "-") or tx["strand"] != strand or tx["seqid"] != event["seqid"]:
        raise ValueError("orientation_or_contig_conflict")
    if not parts or len(parts) != len(phases):
        raise ValueError("missing_parts_or_phases")
    if any(not offset <= a < b <= offset+len(dna) for a, b in parts):
        raise ValueError("outside_scan_window")
    if any(r > a for (_, r), (a, _) in zip(parts, parts[1:])):
        raise ValueError("unordered_or_overlapping_cds")
    chunks = []
    total = 0
    errors = []
    for i in (range(len(parts)) if strand == "+" else reversed(range(len(parts)))):
        a, b = parts[i]
        if phases[i] != (-total) % 3:
            errors.append(f"phase_mismatch_at_genomic_part_{i+1}")
        chunks.append(orient(dna[a-offset:b-offset].upper(), strand))
        total += b-a
    coding = "".join(chunks)
    if total % 3:
        errors.append("partial_codon")
    if not coding.startswith("ATG"):
        errors.append("missing_start")
    if set(coding)-set("ACGT"):
        errors.append("ambiguous_bases")
    peptide = "".join(prepare.GENETIC_CODE.get(coding[i:i+3], "X") for i in range(0, total-2, 3))
    if total % 3 == 0 and peptide.endswith("*"):
        peptide = peptide[:-1]
    else:
        errors.append("missing_terminal_stop")
    if "*" in peptide:
        errors.append("internal_stop")
    return peptide.replace("*", "X"), errors


def targets(data, out):
    rows, passed, seen = [], {}, {}
    with (out/"hmm_targets.faa").open("x") as fa, (out/"quarantined.faa").open("x") as quarantine:
        for event in data["events"]:
            for gene in event["genes"]:
                for tx in gene["transcripts"]:
                    tid = tx["id"]
                    try:
                        peptide, issues = translate(event, tx)
                    except ValueError as exc:
                        peptide, issues = "", [str(exc)]
                    if not tid or re.search(r"\s|^>|^#", tid):
                        issues.append("invalid_fasta_identifier")
                    # Shared transcript parents may yield multiple rows but only
                    # one target. Never collapse conflicting translations by ID.
                    signature = (peptide, tuple(issues), event["seqid"], event["strand"], str(tx["cds"]))
                    if tid in seen and seen[tid] != signature:
                        raise ValueError(f"conflicting transcript ID {tid}")
                    if tid in seen:
                        status = "SHARED_EXCLUDED" if issues else "SHARED_TARGET"
                    elif issues:
                        status = "EXCLUDED"
                        if peptide:
                            print(f">excluded_{len(rows)+1}\n{peptide}", file=quarantine)
                    else:
                        status = "SEARCHED"
                        passed[tid] = len(peptide)
                        print(f">{tid}\n{peptide}", file=fa)
                    seen[tid] = signature
                    rows.append(dict(event_id=event["event_id"], gene_id=gene["id"], transcript_id=tid,
                                     seqid=event["seqid"], strand=event["strand"], phases=tx["phases"],
                                     cds=tx["cds"], status=status, issues=issues, length_aa=len(peptide),
                                     masked_x=peptide.count("X"), sha256=hashlib.sha256(peptide.encode()).hexdigest()))
    table(out/"translations.tsv", rows)
    if not passed:
        raise ValueError("no reliable translations, no HMM search performed")
    return passed, Counter(r["status"] for r in rows)


def annotations(library, path):
    with path.open() as f:
        names = [line.split()[1] for line in f if line.startswith("NAME ")]
    if not names or len(names) != len(set(names)):
        raise ValueError("missing or duplicate HMM NAME in "+library)
    return {name: dict(library=library, name=name, recognized=bool(_TE.search(name)),
                       review_auxiliary=bool(re.search(r"-(?:CHD|HEL[12])$", name, re.I)))
            for name in names}


def verify(path, lengths, names, cutoff):
    with path.open() as f:
        if not any(line.startswith("# [ok]") for line in f):
            raise ValueError("missing hmmsearch completion marker: "+str(path))
    counts, passing = Counter(), Counter()
    for tid, name, left, right, ev in _domains(path):
        if (tid not in lengths or name not in names or left is None or right is None
                or not 1 <= left <= right <= lengths[tid] or ev is None or not math.isfinite(ev) or ev < 0):
            raise ValueError(f"unverifiable HMM result {tid} {name}")
        counts[name] += 1
        if ev <= cutoff:
            passing[name] += 1
    return [dict(row, hits=counts[name], hits_at_i_evalue=passing[name]) for name, row in names.items()]


def search(stage, scan):
    src = prepare.sources(Path.home())
    stage.record(__file__, prepare.__file__, *(src[k] for k in PIN))
    for name, expected in PIN.items():
        if stage.files[src[name].resolve()]["sha256"] != expected:
            raise ValueError(f"Phase 1 checksum mismatch for {name}")
    if stage.cfg["miniprot"]["genetic_code"] != 1:
        raise ValueError("translation requires genetic code 1")
    data = stage.previous(scan, "scan.json")
    lengths, stats = targets(data, stage.out)
    del data
    stage.params.update(slots=12, queue=os.getenv("LSB_QUEUE"), conda=os.getenv("CONDA_PREFIX"),
                        translation_counts=stats, unique_targets=len(lengths), source_lock=PIN,
                        policy="Only complete, phase-consistent CDS are searched. Masked translations "
                               "are quarantined. Never use HMM targets as host projection queries.")
    table_path = stage.out/"hmm_targets.faa"
    stage.params["targets_sha256"] = digest(table_path)
    records = []
    for db in ("viridiplantae", "tir"):
        names = annotations(db, src[db])
        dest = stage.out/(db+".domtblout")
        cmd = [str(src["hmmsearch"]), "--cpu", "10", "--noali", "--domtblout",
               str(dest), str(src[db]), str(table_path)]
        stage.params["commands"].append(cmd)
        stage.log("search "+db)
        with (stage.out/(db+".log")).open("x") as log:
            subprocess.run(cmd, check=True, stdout=log, stderr=subprocess.STDOUT)
        records.extend(verify(dest, lengths, names, stage.cfg["overlap"]["domain_i_evalue_max"]))
    table(stage.out/"profile_coverage.tsv", records)
    stage.params.update(unrecognized_profiles=sum(not r["recognized"] for r in records),
                        unmatched_significant_hits=sum(r["hits_at_i_evalue"] for r in records if not r["recognized"]),
                        auxiliary_significant_hits=sum(r["hits_at_i_evalue"] for r in records if r["review_auxiliary"]))
    if digest(table_path) != stage.params["targets_sha256"] or any(
            digest(path) != row["sha256"] for path, row in stage.files.items()):
        raise ValueError("input changed during HMM search")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--config", default="config/defaults.toml", type=Path)
    cli.add_argument("--scan", required=True, type=Path)
    cli.add_argument("--out", required=True, type=Path)
    args = cli.parse_args()
    if (not os.getenv("LSB_JOBID") or os.getenv("LSB_DJOB_NUMPROC") != "12"
            or Path(os.getenv("CONDA_PREFIX", "")).name != "liftoff_lb"):
        raise SystemExit("Requires LSF -n 12 in liftoff_lb")
    stage = Stage(args)
    try:
        shutil.copyfile(__file__, stage.out/"chr_domains.py")
        search(stage, args.scan)
        stage.params["status"] = "SUCCESS"
        stage.finish()
    except Exception as exc:
        stage.params.update(status="FAILED", error=repr(exc))
        stage.log("failed")
        checksums(stage.out)
        raise


if __name__ == "__main__":
    main()
