"""Freeze an independently screened Col-0 library and repeat-free NAU-RG templates.

This preparatory stage never reads a projection, prediction or truth file. No
index is built alongside any input. Only the Col-0 library is a projection query.
"""
from __future__ import annotations

import argparse
from bisect import bisect_left
from collections import Counter, defaultdict
import csv
from datetime import datetime, timezone
import gzip
import hashlib
from itertools import product
import json
import math
import os
from pathlib import Path
import platform
import re
import subprocess
import sys
import tomllib
from urllib.parse import unquote


def sources(home):
    col = home / "BrassiTrace/data/arabidopsis/TAIR10_EnsemblPlants63"
    rg = home / "workstation/changeT2Tgenome/RG_T2T_reference"
    env = home / "anaconda3/envs/LTR_retriever"
    db = env / "lib/python3.8/site-packages/TEsorter/database"
    return {
        "col_proteins": col / "Arabidopsis_thaliana.TAIR10.pep.all.fa.gz",
        "col_genes": col / "Arabidopsis_thaliana.TAIR10.63.gff3.gz",
        "rg_genome": rg / "LB.fa",
        "rg_genes": rg / "LB_final.evm.gff3",
        "rg_translation_check_only": rg / "LB.evm.prot.fa",
        "all_repeats": home / "workstation/T2T/7_Annotation/1_Repeat/LB.fa.out",
        "hmmsearch": env / "bin/hmmsearch",
        "viridiplantae": db / "REXdb_protein_database_viridiplantae_v4.0.hmm",
        "tir": db / "REXdb_v3_TIR.hmm",
    }


# Frozen before template selection. The target translation is solely an ORF check.
SOURCE_LOCK = {
    "col_proteins": "084775e9ad341b0a133ff2d51c68f19a697f2d4a325cd8751ef548c418a3643d",
    "col_genes": "39f97354999cc9599ee93198c196d23355f1c34162ae0b98e2b82197cf325903",
    "rg_genome": "10de92de55f2628374fbdb7519f2faa59fecad7869cdfd4e27b84422d1666326",
    "rg_genes": "8c7eeefb6ba11430f48b106e50248b9fbde9cafdbfa4d9559ce9f4c0d51f3a44",
    "rg_translation_check_only": "658a91900d2ab4e8028888f38f5635eacd16989561d5a50806a3f74575591f7a",
    "all_repeats": "f076ca652fc0a7378c0029dde5bd85eded130669a8b07d90b6ce0283a557b578",
}
TE_PATTERN = re.compile(
    r"\b(?:transpos(?:on|ase|able)(?:s|al)?|retrotranspos\w*|retroelement\w*|"
    r"retroviral|retrovirus|reverse transcriptase|RNA directed DNA polymerase|"
    r"mobile element|integrase|gag|gypsy|copia|helitron|mutator like element|"
    r"non LTR|LTR retro\w*|LINE 1|Ty[13]|CACTA)\b", re.I)
DOMESTICATED = re.compile(
    r"\b(?:FAR1|FHY3|FAR1 related|far red impaired response|"
    r"far red elongated hypocotyl|MUSTANG\d*|SLEEPER\d*|MUG[1-8]|FRS\d+)\b", re.I)
AA = re.compile("[ACDEFGHIKLMNPQRSTVWY]+")
GENETIC_CODE = dict(zip(
    ("".join(c) for c in product("TCAG", repeat=3)),
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
    strict=True))


def sha(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def digest(seq):
    return hashlib.sha256(seq.encode("ascii")).hexdigest()


def write_json(path, value):
    path.write_text(json.dumps(value, indent=2, sort_keys=True, ensure_ascii=False)
                    + "\n", encoding="utf-8")


def table(path, names, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(names)
        writer.writerows(rows)


def reader(path):
    return (gzip.open if path.suffix == ".gz" else open)(path, "rt", encoding="utf-8")


def fasta(path):
    seen = set()
    name, header, chunks = None, "", []
    with reader(path) as handle:
        for line in handle:
            if not line.strip():
                continue
            if line.startswith(">"):
                if name is not None:
                    yield name, header, "".join(chunks)
                header = line[1:].strip()
                name = header.split()[0]
                if name in seen:
                    raise ValueError(f"{path}: duplicate sequence {name}")
                seen.add(name)
                chunks = []
            elif name is None:
                raise ValueError(f"{path}: sequence before FASTA header")
            else:
                chunks.append(line.strip().upper())
    if name is not None:
        yield name, header, "".join(chunks)


def gff(path, types):
    with reader(path) as handle:
        for number, line in enumerate(handle, 1):
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) != 9:
                raise ValueError(f"{path}:{number}: invalid GFF3")
            if f[2] in types:
                attrs = {k: unquote(v) for k, _, v in
                         (part.partition("=") for part in f[8].split(";"))}
                yield f, attrs


def annotations(path):
    """Keep descriptions at both gene and transcript levels, including URL escapes."""
    genes, transcripts = {}, {}
    for f, attrs in gff(path, {"gene", "mRNA"}):
        if f[2] == "gene":
            genes[attrs["ID"].removeprefix("gene:")] = unquote(f[8])
        else:
            transcripts[attrs["ID"].removeprefix("transcript:")] = (
                attrs["Parent"].removeprefix("gene:"), unquote(f[8]))
    return genes, transcripts


def read_domains(path, proteins, cutoff):
    hits = defaultdict(list)
    complete = False
    with reader(path) as handle:
        for line in handle:
            if line.startswith("#"):
                complete |= line.strip() == "# [ok]"
                continue
            if not line.strip():
                continue
            f = line.split()
            if len(f) < 22 or f[0] not in proteins:
                raise ValueError(f"{path}: invalid domain row")
            e, a, b = float(f[12]), int(f[17]), int(f[18])
            if not (0 <= e < math.inf and 1 <= a <= b <= len(proteins[f[0]])):
                raise ValueError(f"{path}: invalid domain coordinates or E-value")
            if e <= cutoff:
                hits[f[0]].append(f"{path.stem}:{f[3]}:{a}-{b}:{f[12]}")
    if not complete:
        raise ValueError(f"{path}: incomplete HMMER result")
    return hits


def classify(proteins, headers, genes, transcripts, hits):
    """One trace per source protein. Quarantine TE signals across sibling isoforms."""
    details, flagged, review, reasons = {}, set(), set(), defaultdict(set)
    for pid, seq in proteins.items():
        head = headers[pid]
        tags = dict(re.findall(r"(?:^|\s)(gene|transcript):([^\s]+)", head))
        tx = tags.get("transcript", pid)
        gid, text = transcripts.get(tx, (tags.get("gene", "."), ""))
        if tx not in transcripts or gid not in genes or tags.get("gene", gid) != gid:
            reasons[pid].add("unverified_source_link")
        combined = re.sub(r"[-_]+", " ", " ".join([head, genes.get(gid, ""), text]))
        terms = sorted(set(TE_PATTERN.findall(combined)))
        if DOMESTICATED.search(combined):
            review.add(gid)
        if terms or hits.get(pid):
            flagged.add(gid)
        if hits.get(pid):
            reasons[pid].add("rexdb_domain")
        if terms:
            reasons[pid].add("annotation_keyword")
        if not AA.fullmatch(seq):
            reasons[pid].add("noncanonical_protein")
        details[pid] = (gid, tx, ",".join(terms) or ".")
    blocked_sequences = {proteins[p] for p in proteins if details[p][0] in flagged}
    retained = {}
    for pid in sorted(proteins, key=lambda p: (-len(proteins[p]), p)):
        gid = details[pid][0]
        if gid in flagged:
            reasons[pid].add("gene_requires_review" if gid in review else "te_signal_at_gene")
        elif proteins[pid] in blocked_sequences:
            reasons[pid].add("same_sequence_as_flagged_gene")
        if not reasons[pid]:
            if gid in retained:
                reasons[pid].add("alternative_isoform")
            else:
                retained[gid] = pid
    return details, review, reasons


def screen(src, out, params, hashes, cutoff):
    headers, proteins = {}, {}
    search_file = out / "col0_for_screen.faa"
    with search_file.open("w") as handle:
        for pid, header, seq in fasta(src["col_proteins"]):
            headers[pid], proteins[pid] = header, seq.removesuffix("*")
            if not proteins[pid]:
                raise ValueError(f"empty protein {pid}")
            handle.write(f">{pid}\n{proteins[pid]}\n")
    if len(proteins) != 48321:
        raise ValueError("unexpected Col-0 Ensembl Plants 63 record count")
    genes, txs = annotations(src["col_genes"])
    hits = defaultdict(list)
    for name in ("viridiplantae", "tir"):
        raw = out / f"{name}.domtblout"
        cmd = [str(src["hmmsearch"]), "--cpu", "10", "--noali", "--domtblout",
               str(raw), str(src[name]), str(search_file)]
        params["commands"].append(cmd)
        write_json(out / "PARAMETERS.json", params)
        print("Screening Col-0 with", src[name], flush=True)
        with (out / f"{name}.log").open("w") as log:
            subprocess.run(cmd, check=True, stdout=log, stderr=subprocess.STDOUT)
        for pid, domains in read_domains(raw, proteins, cutoff).items():
            hits[pid].extend(domains)
    details, review, reasons = classify(proteins, headers, genes, txs, hits)
    keep, exclude, manual = [], [], []
    clean, host_genes = {}, {}
    fields = ["protein_id", "gene_id", "transcript_id", "length_aa", "sequence_sha256",
              "reason", "keywords", "domains_1based_inclusive", "domestication_review"]
    with (out / "clean_host.faa").open("w") as handle, (
            out / "domestication_review.faa").open("w") as candidates:
        for pid in sorted(proteins):
            seq = proteins[pid]
            gid, tx, terms = details[pid]
            row = [pid, gid, tx, len(seq), digest(seq),
                   ",".join(sorted(reasons[pid])) or "retained",
                   terms, ",".join(hits.get(pid, [])) or ".", int(gid in review)]
            if gid in review:
                manual.append(row)
                candidates.write(f">{pid}\n{seq}\n")
            if reasons[pid]:
                exclude.append(row)
            else:
                keep.append(row)
                clean[pid] = seq
                host_genes[pid] = gid
                handle.write(f">{pid}\n{seq}\n")
    for name, rows in [("kept_proteins", keep), ("excluded_proteins", exclude),
                       ("domestication_review", manual)]:
        table(out / f"{name}.tsv", fields, rows)
    if len(clean) < 20000 or not hits:
        raise ValueError("implausible Col-0 screening result, inspect host links and domain hits")
    prov = {
        "species": "Arabidopsis thaliana", "assembly": "TAIR10", "accession": "Col-0",
        "release": "Ensembl Plants 63", "source": str(src["col_proteins"]),
        "source_sha256": hashes["col_proteins"], "annotation_sha256": hashes["col_genes"],
        "clean_sha256": sha(out / "clean_host.faa"), "te_screened": True,
        "method": "linked annotation and header keywords + hmmsearch REXdb viridiplantae 4.0 and TIR v3",
        "hmm_sha256": {name: hashes[name] for name in ("viridiplantae", "tir")},
        "domain_i_evalue_max": cutoff, "isoform": "longest passing per gene, tie by protein ID",
        "kept": len(keep), "excluded": len(exclude), "source_records": len(proteins),
        "domestication_review_records": len(manual),
        "limitations": "Screened candidates only. Withheld domestication candidates require manual "
                       "orthology review. Their absence is not evidence against host function.",
        "tables": {file.name: sha(file) for file in sorted(out.glob("*.tsv"))
                   if file.name != "INPUT_MANIFEST.tsv"},
    }
    write_json(out / "provenance.json", prov)
    print("Screened", len(proteins), "retained", len(clean), flush=True)
    return clean, host_genes


def repeat_index(path):
    """Index all RepeatMasker intervals, including satellites and unknown calls."""
    by_seq = defaultdict(list)
    with reader(path) as handle:
        for line in handle:
            f = line.split()
            if not f or f[0] in {"SW", "score"}:
                continue
            if len(f) < 11 or not f[0].isdigit():
                raise ValueError(f"invalid RepeatMasker record in {path}")
            a, b = int(f[5]) - 1, int(f[6])
            if not 0 <= a < b:
                raise ValueError("invalid RepeatMasker interval")
            by_seq[f[4]].append((a, b))
    index = {}
    for seqid, ranges in by_seq.items():
        starts, stops = [], []
        for a, b in sorted(ranges):
            if not starts or a > stops[-1]:
                starts.append(a)
                stops.append(b)
            elif b > stops[-1]:
                stops[-1] = b
        index[seqid] = (starts, stops)
    return index


def overlaps(intervals, a, b):
    starts, stops = intervals
    i = bisect_left(starts, b)
    return i > 0 and stops[i - 1] > a


def orient(chrom, begin, end, strand, parts):
    dna = chrom[begin:end]
    if strand == "-":
        return (dna.translate(str.maketrans("ACGT", "TGCA"))[::-1],
                sorted((end - b, end - a, ph) for a, b, ph in parts))
    if strand != "+":
        raise ValueError("bad_strand")
    return dna, sorted((a - begin, b - begin, ph) for a, b, ph in parts)


def check_translation(dna, parts, expected):
    """Validate phase without removing partial codons at splice junctions."""
    if set(dna) - set("ACGT"):
        raise ValueError("unknown_bases")
    blocks, total, previous = [], 0, None
    for a, b, phase in parts:
        if not 0 <= a < b <= len(dna) or phase != (-total) % 3:
            raise ValueError("bad_coordinates_or_phase")
        if previous is not None:
            intron = dna[previous:a]
            if len(intron) < 4 or not (intron.startswith("GT") and intron.endswith("AG")):
                raise ValueError("noncanonical_intron")
        blocks.append(dna[a:b])
        total += b - a
        previous = b
    cds = "".join(blocks)
    if total % 3 or not cds.startswith("ATG"):
        raise ValueError("incomplete_orf")
    peptide = "".join(GENETIC_CODE[cds[i:i+3]] for i in range(0, total, 3))
    if not peptide.endswith("*") or "*" in peptide[:-1]:
        raise ValueError("stop_failure")
    if peptide[:-1] != expected.removesuffix("*"):
        raise ValueError("source_translation_mismatch")
    return peptide[:-1]


def choose_sites(parts, size, config):
    lengths = [b - a for a, b, _ in parts]
    total, prefix = size * 3, 0
    splits, recoveries = [], []
    min_anchor = max(30, config["homology"]["min_anchor_aa"])
    min_fraction = config["split"]["min_segment_query_fraction"]
    recovery = config["recovery"]
    for i, n in enumerate(lengths):
        prefix += n
        # Count only codons fully contained in the deleted CDS.
        n_aa = min(total, prefix) // 3 - (prefix - n + 2) // 3
        if (n_aa >= recovery["min_added_aa"] and
                n_aa >= recovery["min_gain_fraction"] * size):
            recoveries.append((i == len(parts) - 1, i == 0, n_aa, i))
        if i == len(parts) - 1:
            break
        short = min(prefix, total - prefix) // 3
        if (n >= 30 and lengths[i + 1] >= 30 and parts[i + 1][0] - parts[i][1] >= 50
                and short >= max(min_anchor, size * min_fraction)):
            splits.append((prefix % 3 == 0, min(i + 1, len(parts) - i - 1) >= 2,
                           short, i))
    if not splits or not recoveries:
        raise ValueError("no_eligible_edit_sites")
    return max(splits)[-1], max(recoveries)[-1]


def candidates(src, config, rejected):
    genes, transcripts, by_chrom = {}, {}, defaultdict(list)
    cds = defaultdict(list)
    for f, attrs in gff(src["rg_genes"], {"gene", "mRNA", "CDS"}):
        if f[2] == "gene":
            genes[attrs["ID"]] = (f[0], int(f[3]) - 1, int(f[4]), f[6])
        elif f[2] == "mRNA":
            tid = attrs["ID"]
            transcripts[tid] = attrs["Parent"]
            by_chrom[f[0]].append(tid)
        else:
            for tid in attrs["Parent"].split(","):
                cds[tid].append((int(f[3]) - 1, int(f[4]), f[7], f[0], f[6]))
    check = {pid: s for pid, _, s in fasta(src["rg_translation_check_only"])}
    repeats = repeat_index(src["all_repeats"])
    if not set(by_chrom) <= set(repeats):
        raise ValueError("RepeatMasker and EVM chromosome namespaces differ")
    output = []
    for seqid, _, chrom in fasta(src["rg_genome"]):
        for tid in by_chrom.pop(seqid, []):
            gid = transcripts[tid]
            try:
                if gid not in genes or tid not in check:
                    raise ValueError("source_link_missing")
                ref, a, b, strand = genes[gid]
                if (ref != seqid or not 0 <= a < b <= len(chrom)
                        or any((c, s) != (seqid, strand) for _, _, _, c, s in cds[tid])):
                    raise ValueError("inconsistent_gene")
                if overlaps(repeats[seqid], a, b):
                    raise ValueError("gene_body_repeat")
                if not config["benchmark"]["min_template_exons"] <= len(cds[tid]) <= 12:
                    raise ValueError("exon_count")
                if b - a > 10000:
                    raise ValueError("span_gt_10kb")
                dna, parts = orient(chrom, a, b, strand,
                                    [(i, j, int(p)) for i, j, p, _, _ in cds[tid]])
                protein = check_translation(dna, parts, check[tid])
                if len(protein) < 150:
                    raise ValueError("short_protein")
                cut, drop = choose_sites(parts, len(protein), config)
            except ValueError as err:
                rejected.append((tid, gid, str(err)))
                continue
            output.append(dict(id=tid, gene_id=gid, seqid=seqid, strand=strand, start0=a,
                               end0=b, dna=dna, cds=[[i, j] for i, j, _ in parts],
                               phases=[p for _, _, p in parts], protein=protein,
                               split_after=cut, recovery_exon=drop, repeat_overlap_bp=0))
    if by_chrom:
        raise ValueError("reference chromosomes missing")
    return output


def match_templates(models, hosts, host_genes, rejected, limit):
    """Equal length candidates, sampled 6-mer seeds, full ungapped AA identity.

    Templates and reference are frozen prior to simulation. This is a homology
    enrichment design and does not infer one-to-one evolutionary orthology.
    """
    seeds = defaultdict(list)
    lengths = {len(m["protein"]) for m in models}
    for pid, s in hosts.items():
        if len(s) in lengths:
            for j in range(0, len(s) - 5, 18):
                seeds[len(s), j, s[j:j+6]].append(pid)
    ranked = []
    for m in models:
        query = m["protein"]
        n = len(query)
        found = Counter(pid for j in range(0, n - 5, 18)
                        for pid in seeds.get((n, j, query[j:j+6]), ()))
        scores = sorted((sum(x == y for x, y in zip(query, hosts[pid])), pid)
                        for pid, k in found.items() if k >= 2)
        if not scores or scores[-1][0] < n * 0.80 or scores[-1][0] == n:
            rejected.append((m["id"], m["gene_id"], "no_distinct_high_identity_col0_pair"))
            continue
        matched, pid = scores[-1]
        rival = scores[-2][0] if len(scores) > 1 else 0
        if matched - rival < 0.05 * n:
            rejected.append((m["id"], m["gene_id"], "ambiguous_seeded_pair"))
            continue
        ref = hosts[pid]
        m.update(host_id=pid, host_gene_id=host_genes[pid], host_protein=ref,
                 aa_matches=matched, aa_identity=matched / n, seeded_runner_up_matches=rival)
        complete_ends = query[:6] == ref[:6] and query[-6:] == ref[-6:]
        robust_exons = min(b - a for a, b in m["cds"]) >= 42
        terminal = m["recovery_exon"] == len(m["cds"]) - 1
        phase_zero = m["phases"][m["split_after"] + 1] == 0
        rank = (matched / n >= 0.90, complete_ends, robust_exons, terminal, phase_zero,
                matched / n, -rival / n, m["id"])
        ranked.append((rank, m))
    chosen, genes, references = [], set(), set()
    for _, m in sorted(ranked, key=lambda r: r[0], reverse=True):
        if m["gene_id"] in genes or m["host_gene_id"] in references:
            rejected.append((m["id"], m["gene_id"], "duplicate_pair_member"))
        elif len(chosen) == limit:
            rejected.append((m["id"], m["gene_id"], "below_frozen_rank_cutoff"))
        else:
            genes.add(m["gene_id"])
            references.add(m["host_gene_id"])
            chosen.append(m)
    return chosen


def divergence_panel(pool, n, seed, rejected, excluded=None):
    """Secondary sensitivity panel. Never read predictions, projections or truth."""
    primary = pool[:n] if excluded is None else excluded
    blocked = {r["host_gene_id"] for r in primary}
    ids = {r["gene_id"] for r in primary}
    previous = {r["id"] for r in primary}
    refs = {r["host_id"] for r in primary}
    selected = []
    for index, (lo,hi) in enumerate(((80,85),(85,90))):
        eligible = [r for r in pool if lo <= 100*r["aa_identity"] < hi
                    and r["host_gene_id"] not in blocked and r["gene_id"] not in ids
                    and r["id"] not in previous and r["host_id"] not in refs]
        eligible.sort(key=lambda r: digest(f'{seed}|{r["id"]}|{r["host_id"]}'))
        selected.extend(eligible[:n//2 if index == 0 else n-n//2])
    chosen = {r["id"] for r in selected}
    rejected.extend((r["id"],r["gene_id"],"outside_sensitivity_panel") for r in pool if r["id"] not in chosen)
    return selected


HISTORY = {
    "p1.mdARXBWJ": "e434cbbc91d88f62a094a4329da91b827b87fe13e1abed10d16f23c47d38806d",
    "p1.SIJ0CltD": "1fb9f2de27a44e15e4b40c9db68fef7c85c038d6d0339492752b7550bd869f5d",
}


def prepare(out, config_path, divergence=False, holdout=None):
    if not os.environ.get("LSB_JOBID") or int(os.environ.get("LSB_DJOB_NUMPROC", "0")) != 12:
        raise RuntimeError("submit preparation with bsub -n 12")
    if Path(os.environ.get("CONDA_PREFIX", "")).name != "liftoff_lb":
        raise RuntimeError("activate liftoff_lb")
    out.mkdir(parents=True, exist_ok=False)
    params = dict(start=datetime.now(timezone.utc).isoformat(), argv=sys.argv, commands=[],
                  python=sys.version, host=platform.node(), lsf_job=os.environ["LSB_JOBID"],
                  slots=12, cwd=os.getcwd(), status="RUNNING", te_regex=TE_PATTERN.pattern,
                  candidate_regex=DOMESTICATED.pattern, max_span_bp=10000, max_exons=12,
                  min_aa=150, kmer=6, stride=18, min_shared_seeds=2,
                  min_identity=0.80, max_identity_exclusive=1.0, min_seeded_margin=0.05,
                  cohort="SYNTHETIC_BENCHMARK", min_split_flank_bp=30, min_intron_bp=50)
    try:
        src = sources(Path.home())
        src.update(script=Path(__file__).resolve(), config=config_path.resolve())
        if holdout:
            src.update({name: holdout.resolve()/name/"prep/templates.json" for name in HISTORY})
        hashes = {name: sha(path) for name, path in src.items()}
        table(out / "INPUT_MANIFEST.tsv", ["role", "path", "bytes", "sha256", "expected_sha256"],
              ((k, p, p.stat().st_size, hashes[k], SOURCE_LOCK.get(k, HISTORY.get(k, "."))) for k, p in src.items()))
        for key, value in (SOURCE_LOCK | (HISTORY if holdout else {})).items():
            if hashes[key] != value:
                raise ValueError(f"source lock mismatch: {key}")
        cfg = tomllib.loads(src["config"].read_text(encoding="utf-8"))
        if cfg["status"] != "PHASE1_FROZEN":
            raise ValueError("requires frozen Phase 1 configuration")
        params.update(config=cfg, hashes=hashes)
        hosts, host_genes = screen(src, out, params, hashes, cfg["overlap"]["domain_i_evalue_max"])
        rejected = []
        models = candidates(src, cfg, rejected)
        n = cfg["benchmark"]["events_per_scenario"]
        pairs = match_templates(models, hosts, host_genes, rejected, len(models) if divergence or holdout else max(20,n))
        if holdout:
            prior = [dict(source=name, **{k:r[k] for k in ("id","gene_id","host_id","host_gene_id")})
                     for name in HISTORY for r in json.loads(src[name].read_text())]
            salt = f"phase15|{cfg['benchmark']['seed']}"
            params.update(panel="phase15_holdout", identity_bins=[[.80,.85],[.85,.90]],
                          selection="SHA256, 5 per bin, exclude all previous templates and paired references",
                          seed_salt=salt, prior_records=len(prior))
            write_json(out / "primary_id_exclusions.json", prior)
            pairs = divergence_panel(pairs, n, salt, rejected, prior)
        elif divergence:
            params.update(panel="additional_divergence", identity_bins=[[.80,.85],[.85,.90]],
                          selection="seeded SHA256, half per bin, exclude all primary gene pairs")
            write_json(out / "primary_id_exclusions.json",
                       [{k:r[k] for k in ("id","gene_id","host_id","host_gene_id")} for r in pairs[:n]])
            pairs = divergence_panel(pairs, n, cfg["benchmark"]["seed"], rejected)
        table(out / "excluded_templates.tsv", ["transcript_id", "gene_id", "reason"], rejected)
        params.update(eligible_rg_templates=len(models), selected=len(pairs),
                      exclusion_counts=dict(Counter(x[-1] for x in rejected)))
        if len(pairs) < n:
            raise ValueError(f"only {len(pairs)} independent pairs for {n} required events")
        if any(sha(src[key]) != value for key, value in hashes.items()):
            raise ValueError("input changed during preparation")
        write_json(out / "templates.json", pairs)
        params.update(status="SUCCESS", templates_sha256=sha(out / "templates.json"))
        print("Frozen template count", len(pairs), flush=True)
    except BaseException as error:
        params.update(status="FAILED", error=repr(error))
        raise
    finally:
        params["finish"] = datetime.now(timezone.utc).isoformat()
        write_json(out / "PARAMETERS.json", params)
        (out / "run.log").write_text(
            f"{params['start']} job={params['lsf_job']} preparation\n"
            f"{params['finish']} {params['status']} {params.get('error', '')}\n", encoding="utf-8")
        sums = [f"{sha(p)}  {p.name}\n" for p in sorted(out.iterdir()) if p.is_file()]
        (out / "SHA256SUMS.txt").write_text("".join(sums), encoding="utf-8")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", required=True, type=Path)
    cli.add_argument("--config", required=True, type=Path)
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--divergence",action="store_true")
    mode.add_argument("--holdout",type=Path,metavar="RUNS")
    args = cli.parse_args()
    prepare(args.out.absolute(), args.config, args.divergence, args.holdout)
