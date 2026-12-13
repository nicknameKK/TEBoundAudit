<div align="center">

<img src="docs/assets/banner.png" alt="TEBoundAudit — Forensic Auditing of TE–Gene Coding Boundary Artifacts" width="100%" />

# TEBoundAudit

**Read-only forensic auditor for transposable element (TE)–gene coding boundary artifacts in plant and non-model eukaryotic GFF3 annotations.**

[![CI](https://github.com/nicknameKK/TEBoundAudit/actions/workflows/ci.yml/badge.svg)](https://github.com/nicknameKK/TEBoundAudit/actions/workflows/ci.yml)
[![Version](https://img.shields.io/badge/version-0.1.0-2563eb.svg)](CHANGELOG.md)
[![Python](https://img.shields.io/badge/python-3.11%E2%80%933.12-3776ab.svg)](pyproject.toml)
[![Platform](https://img.shields.io/badge/platform-Linux-111827.svg)](#installation)
[![License: MIT](https://img.shields.io/badge/license-MIT-16a34a.svg)](LICENSE)
[![Read-Only](https://img.shields.io/badge/mode-read--only%20audit-0d9488.svg)](#core-design-principles--safety-redlines)

[简体中文](README_CN.md) · [Why TEBoundAudit?](#why-teboundaudit) · [Quickstart](#quickstart-synthetic-demo) · [CLI Usage](#cli-usage) · [Benchmarks](#validation--empirical-summary) · [Changelog](CHANGELOG.md)

</div>

---

## Why TEBoundAudit?

High-TE plant genomes routinely confuse automated gene annotation pipelines (`EVM`, `MAKER`, `BRAKER`, `Helixer`), producing coding exons swallowed by flanking/intronic TEs, single host genes split across inserted TEs, conserved exons lost to aggressive repeat masking, and standalone transposase ORFs misannotated as host genes. Yet blindly purging every gene or exon that overlaps a repeat annotation (`bedtools intersect`) is equally dangerous: it deletes expressed genuine TE exonizations and conserved host genes overlapped by repeat annotations, while remaining completely blind to split genes and masking-truncated exons.

**TEBoundAudit** is a strictly read-only CLI that audits existing GFF3 coding models against unmasked genomic DNA, TE annotations (`RepeatMasker .out` or `EDTA GFF3`), external cross-species non-TE host proteins (`miniprot`), and optional independent transcriptomic (`BAM` / `STAR SJ.out.tab` / full-length `BED12` or `GFF3`) and localized TE protein-domain (`hmmsearch` / `TEsorter`) evidence.

| Tool Category | Representative Tools | Primary Scope | How TEBoundAudit Differs |
| :--- | :--- | :--- | :--- |
| **Upstream TE library cleaners & classifiers** | `EDTA`, `ProtExcluder`, `RepeatModeler`, `TEsorter`, `TE-Aid` | Clean/classify repeat libraries before annotation | Audits **already-produced GFF3 gene models** at coding-exon resolution |
| **RNA-seq TE-chimera detectors** | `ChimeraTE`, `TEProf2`, `TEProf3`, `TEchim` | Discover chimeric TE–gene transcripts from RNA-seq | Performs genome-wide **structural forensic triage** (splits, truncations, swallowed exons, pure TEs, clean controls, abstentions) |
| **Coordinate filters & syntax validators** | `bedtools intersect`, `AGAT`, `gff3validator` | Interval overlap filtering or GFF3 syntax checks | Integrates ORF integrity, canonical splicing, cross-species protein boundaries, tandem/chimera guards, and RNA observability |
| **TEBoundAudit** | `teboundaudit` | **Read-only TE–gene boundary forensic auditing** | Seven mutually exclusive classes, explicit abstention with `reason_code`, non-destructive `0444` review drafts, full SHA-256 provenance |

---

## Core Design Principles & Safety Redlines

- **Strictly read-only**: Never modifies input FASTA, GFF3, TE annotations, or BAM files. Structural suggestions are written only to an isolated `0444` file (`proposed_fixes.gff3`) for `TE_SWALLOWED_EXON`, `TE_SPLIT_GENE`, and `MASKING_TRUNCATED_GENE`. `PURE_TE_MISANNOTATED_AS_GENE` never triggers automatic deletion.
- **Safety redline over recall**: Minimizing false purges of genuine TE exonizations and conserved/domesticated host genes strictly outweighs maximizing artifact recall.
- **Absence of expression ≠ artifact**: A canonically spliced, intact-ORF TE-overlapping exon without transcript data (or with zero host expression) is **never** called `TE_SWALLOWED_EXON` and **never** over-claimed as `GENUINE_TE_EXONIZATION`; it abstains explicitly (`te_exon_lacks_transcript_evidence`).
- **Non-circular homology**: Rejects self-reference proteomes (`reject_self_reference = true`) and requires verified external cross-species TE-screened protein provenance (`provenance.json`, `kept_proteins.tsv`, `excluded_proteins.tsv`).
- **Built-in biological guards**:
  - **Tandem-paralog guard**: Requires ordered N→C single-protein bridging (`max_shorter_segment_overlap <= 0.15`) so intact tandem duplicates separated by a TE (`tandem_intact`) are checked for competing support before any proposed merge.
  - **Reference-chimera guard (`reference_chimera_or_split_conflict`)**: Blocks a split-gene merge when distinct non-bridging reference proteins independently cover every member gene (`qcov >= 0.80`, `model_cds_coverage >= 0.80`, `identity >= 0.60`, `fs = ptc = 0`) without independent trans-gene RNA bridging support.
  - **Original-splice & competing-isoform vetoes**: Blocks recovery drafts whenever replaced original splice junctions or TE-local third splice junctions carry `>= 3` fragments and `>= 10%` relative support in any library.
  - **Multi-isoform safety**: Evaluates all coding isoforms per gene, merges concordant calls, flags `isoform_conflict` only on mutually exclusive definite verdicts, and lets any protected/weak-positive isoform veto purging.
- **End-to-end reproducibility**: Every CLI stage writes `PARAMETERS.json`, `INPUT_MANIFEST.tsv`, `run.log`, and `SHA256SUMS.txt`. All `miniprot` parameters (`-p 0.50`, `-G 50000`, `-e 20000`, `--outs=0.50`, `--outc=0.10`, `--gff`, `-u`) are passed explicitly from `config/defaults.toml`.

---

## Seven-Class Forensic Triage Taxonomy

Each audited locus (single TE-proximal gene or homology-linked multi-gene cluster, with 1-to-1 unique gene ownership and zero double counting) receives exactly one mutually exclusive top-level `label`:

| Top-Level Label | Role | Key Subtypes (`mechanism_tag`) & Decision Summary |
| :--- | :--- | :--- |
| **`TE_SWALLOWED_EXON`** | Artifact | `terminal_te_extension`, `internal_te_pseudo_exon` — Homologous protein terminates cleanly before / skips the TE-overlapping coding segment, backed by expressed-host zero-crossing RNA evidence or hard structural TE contamination. |
| **`TE_SPLIT_GENE`** | Artifact | `intronic_te_split`, `repeat_masked_exon_split` — Adjacent same-strand models separated by an explicit TE (`<= 25 kb`, `>= 100 bp` TE) are bridged by a single continuous, ordered N→C host protein alignment (`union >= 80%`, `gain >= 15%`, `overlap <= 15%`) with no tandem/chimera conflict. |
| **`MASKING_TRUNCATED_GENE`** | Artifact | `N_coding_recovery`, `C_coding_recovery`, `internal_coding_recovery` — Unmasked DNA re-projection recovers `>= 20 aa` (`gain >= 10%`, total `>= 80%`) of intact, canonically spliced conserved host CDS within `<= 500 bp` of a TE. |
| **`PURE_TE_MISANNOTATED_AS_GENE`** | Artifact | `te_coding_model` — Conservative 3-gate rule: `>= 80%` CDS explicit-TE overlap **AND** localized core TE coding domain (`>= 25%` or `>= 100 aa`, `i-E <= 1e-5`, excluding host-shared accessory domains like `CHD`) **AND** complete external host search with zero credible host hit. |
| **`GENUINE_TE_EXONIZATION`** | Protected | `lineage_specific_te_exonization` (`suspect_host_coverage <= 0.10`), `conserved_host_or_ancient_te_exon` (`>= 0.50`), `supported_coding_exon` — Coding TE overlap anchored to non-TE host CDS, confirmed by independent canonical splice chains (`>= 3` reads/junction) or `>= 2` full-length molecules with intact ORF. |
| **`CLEAN_INTACT_BOUNDARY`** | Clean Control | `nearby_te`, `intronic_te`, `tandem_intact` — Strong cross-species host concordance (`>= 90%` CDS overlap, matching splice chain, `<= 6 bp` end delta), intact ORF, and no TE boundary corruption. |
| **`AMBIGUOUS_OR_INSUFFICIENT_EVIDENCE`** | Explicit Abstention | Carries one mutually exclusive `reason_code`: `assembly_n_gap_in_locus`, `te_domestication_conflict`, `homology_transcript_conflict`, `reference_chimera_or_split_conflict`, `te_exon_lacks_transcript_evidence`, `weak_positive`, `ambiguous_paralog_or_tandem_split`, `isoform_conflict`, `projection_unresolved`, `repeat_class_unresolved`, `no_repeat_after_refinement`, `gray_zone_overlap_or_coverage`, `multiple_artifact_hypotheses`, or `insufficient_evidence`. |

---

## Pipeline Architecture

```text
scan-loci  ──▶  project  ──▶  refine  ──▶  audit-evidence  ──▶  triage
 (GFF3/TE)     (miniprot)   (decompose     (ORF, RNA BAM/SJ,   (7-class audit.tsv
                             & reproject)   FLNC, TE domains)   + 0444 drafts GFF3)
                                                                       │
                                                                       ▼
                                                            score (standalone, zero
                                                            inference imports, Tier 1)
```

---

## Installation

### Requirements
- **Python** `>= 3.11`
- **`miniprot`** `0.18-r281` (required for live projection, optional for the bundled replay)
- **`pysam`** `>= 0.22` (optional; required only when supplying indexed RNA-seq `BAM` files)
- **`hmmsearch`** (HMMER 3.x) or **`TEsorter`** (optional; for generating localized TE protein-domain tables prior to `audit-evidence`)

### Install from Source

```bash
git clone https://github.com/nicknameKK/TEBoundAudit.git
cd TEBoundAudit

# Core CLI (standard library only)
python -m pip install .

# Add BAM support for the full test suite
python -m pip install ".[bam]"

# Verify CLI and unit test suite
teboundaudit --version
teboundaudit --help
python -m unittest discover -s tests
```

---

## Quickstart (Synthetic Demo)

A compact, self-contained synthetic example (`SYNTHETIC_DEMO`) is bundled in [examples/quickstart/](examples/quickstart/README.md) so you can verify the complete pipeline end-to-end in under one minute:

```bash
bash examples/quickstart/run_quickstart.sh
# Optional live run with miniprot 0.18-r281 on PATH
bash examples/quickstart/run_quickstart.sh --live
```

The default Bash demo replays recorded alignments offline. It checks all eight synthetic loci. The standalone Tier 1 scorer handles seven and a separate check verifies that the reference-chimera guard blocks the eighth merge. Demo results are excluded from the validation cohorts. For offline installation from source, use `python -m pip install --no-index --no-build-isolation .` with setuptools >=77.0.3 already installed.

---

## CLI Usage

Each stage writes to a fresh output directory and validates upstream `SHA256SUMS.txt` and frozen configuration compatibility automatically.

```bash
# 1. Scan GFF3 gene models and TE annotations (RepeatMasker .out or EDTA GFF3)
teboundaudit scan-loci \
  --fasta genome.fa \
  --genes genes.gff3 \
  --te repeats.EDTA.TEanno.gff3 \
  --species "Arabidopsis thaliana" \
  --assembly TAIR10 \
  --sample col0 \
  --out run/scan

# 2. Project external cross-species TE-screened host proteins onto isolated unmasked windows
teboundaudit project \
  --scan run/scan \
  --proteins clean_host.faa \
  --provenance provenance.json \
  --miniprot miniprot \
  --threads 12 \
  --recheck-empty \
  --out run/project

# 3. Homology-guided cluster decomposition (+ optional isolated re-projection of off-locus competition)
teboundaudit refine \
  --scan run/scan \
  --project run/project \
  --reproject \
  --proteins clean_host.faa \
  --provenance provenance.json \
  --miniprot miniprot \
  --threads 12 \
  --out run/refined

# 4. Integrate optional RNA-seq (BAM / STAR SJ), full-length transcripts (BED12 / GFF3), and TE domains
teboundaudit audit-evidence \
  --scan run/refined \
  --project run/refined \
  --libraries libraries.tsv \
  --domains rexdb.domtblout \
  --workers 8 \
  --out run/evidence

# 5. Deterministic 7-class forensic triage + read-only 0444 draft proposals
teboundaudit triage \
  --evidence run/evidence \
  --libraries libraries.tsv \
  --out run/result

# 6. Separate example for a synthetic benchmark with matching truth only
teboundaudit score \
  --truth benchmark/truth.tsv \
  --predictions benchmark/result/audit.tsv \
  --out benchmark/score
```

### Key Input & Output Conventions

- **TE annotations (`--te`)**: Supports RepeatMasker `.out` (preferred over classification-free `.gff`) and standard `EDTA` `.TEanno.gff3`. Default confirmed TE super-classes are `DNA`, `LTR`, `LINE`, `SINE`, `RC`, `Retroposon`, and `MITE`; `Satellite`, `Simple_repeat`, `Low_complexity`, `ARTEFACT`, and structural RNAs are excluded; uncertain (`?` / `Unknown`) classes are tracked separately without triggering artifacts.
- **Cross-species host library (`--proteins`, `--provenance`)**: Must accompany `provenance.json`, `kept_proteins.tsv`, and `excluded_proteins.tsv` documenting an external species screened against TE domains. Self-species proteins are rejected.
- **Multi-library RNA-seq (`--libraries`)**: Tab-delimited file with header `sample`, `bam`, `library_strand` (`unstranded`, `fr-firststrand`, or `fr-secondstrand`). Each library is deduplicated by fragment name; BAM and STAR SJ from the same reads must never be summed. Single-mode inputs also support repeatable `--bam`, `--sj`, and `--full` (`[SAMPLE=]FILE`).
- **TE protein domains (`--domains`)**: Accepts normalized TSV (`transcript_id`, `domain`, `start_aa`, `end_aa`, `i_evalue`), `hmmsearch --domtblout`, or protein-coordinate `TEsorter` GFF3.
- **Outputs**:
  - `result/audit.tsv` & `result/audit.json`: 82-column event-level forensic table (see [docs/AUDIT_SCHEMA.tsv](docs/AUDIT_SCHEMA.tsv)); complex columns are JSON-encoded, missing scalars are `.` in TSV and `null` in JSON.
  - `result/proposed_fixes.gff3`: Read-only (`0444`) structural review proposals with `draft_review` tags (`RNA_SUPPORTED_RECOVERY`, `HOLD_TE_OVERLAP`, or `REVIEW_ONLY`). Never overwrites or deletes original gene models.
  - `result/transcript_decisions.tsv`, `result/draft_review.tsv`, `result/original_splice_conflicts.tsv`, `result/independent_split_refs.tsv`, `result/decision_trace.tsv`: Full per-isoform and per-rule audit trail.
- **Scaling to full chromosomes**: `scan-loci --seqid <CHR>` restricts scanning while hashing the full reference; `project --shard-count N --shard-index i` supports zero-based round-robin parallel sharding across compute nodes.

---

## Validation & Empirical Summary

All reported metrics come from frozen configurations, archived evidence bundles, and independent verification scripts (see [docs/MASTER_EVIDENCE_INDEX.md](docs/MASTER_EVIDENCE_INDEX.md)).

### 1. Tier 1 Controlled Mechanistic Synthetic Benchmarks (`SYNTHETIC_BENCHMARK`)

Evaluated across three independent 12-scenario cohorts (`120` events each; `40` expected abstentions per cohort, `10` source multi-exon *Raphanus* host templates paired with the full `27,307`-protein TE-screened `Col-0` query library via isolated `miniprot` projections; `154` unit tests passing at rc1):

| Cohort (Cross-Genus Pairing aa Identity) | Accuracy | False-Purge (06+12) | False-Artifact (07+08) | Tandem False-Split (08) | Unexpected Abstention (01–08) | Homology-Only Genuine TE Exonization (06) |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| **Main** (98.2%–99.4%) | **120/120** (100.0%) | **0/20** (0–16.1%) | **0/20** (0–16.1%) | **0/10** (0–27.8%) | **0/80** (0.0%) | **10/10** safely abstained (0 purged) |
| **Divergence 1** (80.6%–89.7%) | **118/120** (98.3%) | **0/20** (0–16.1%) | **0/20** (0–16.1%) | **0/10** (0–27.8%) | **2/80** (2.5%) | **10/10** safely abstained (0 purged) |
| **Independent Holdout** (82.5%–89.3%) | **116/120** (96.7%) | **0/20** (0–16.1%) | **0/20** (0–16.1%) | **0/10** (0–27.8%) | **4/80** (5.0%) | **10/10** safely abstained (0 purged) |
| *Naive ≥10% CDS-TE filter (Main / Holdout)* | *Binary only* | *18/20 (90%) in each* | *NA* | *NA* | *NA* | *NA* |
| *Naive rule baseline (Main / Holdout)* | *50/120 (41.7%)* | *20/20 (100%)* | *10/20 (50%)* | *10/10 (100%)* | *0/80* | *NA* |

The first three rows use rc1 full-evidence decisions. Homology-only controls and baseline rows come from the original cohort archives. Scenario 06 was flagged for removal in 8/10 cases by the coordinate rule and 10/10 by the naive seven-class rule in both the main and holdout cohorts.

*95% intervals are event-level Wilson CIs; synthetic TE/transcript/domain perturbations and small redline denominators do not establish zero real-world false-purge risk.*

### 2. Full-Genome Real Plant Audits (Zero Threshold Tuning Across Genera & TE Annotators)

| Genome Audit | Scope & Assets | Formal Events / Unique Gene Ownership | Key Forensic Findings vs. Naive ≥10% CDS-TE Filter |
| :--- | :--- | :--- | :--- |
| ***Raphanus sativus* `NAU-RG` T2T** (9 chromosomes, 469.97 Mb; a5 A/B, a6 B, rc1 check of 8 splits) | `LB_final.evm.gff3` + `RepeatMasker .out` + 27,307 cleaned `Col-0` proteins + REXdb HMMs + **13 full RNA-seq BAMs** (297.3M read pairs; 12 `fr-firststrand` + 1 `unstranded`) | **46,718** events / **54,221/54,221** genes uniquely owned; **9,248/9,248** independent BAM CIGAR checks passed across 32 sampled events and 13 libraries at a5 | • **220** RNA-supported `GENUINE_TE_EXONIZATION` candidates (208 strand-specific; 7 lineage-specific, 196 conserved/ancient, 17 supported coding): naive 10% filter flags **41/220 (18.64%)**, incl. 3/7 lineage-specific (`Chr1.g522`, `Chr2.g3278`, `Chr2.g2214`).<br>• **39** `RNA_SUPPORTED_RECOVERY` candidates (35 truncated, 4 split; 27 exported after original-splice/conflict vetoes, e.g. `Chr5.g5481/g5482`, `Chr1.g3866`, `Chr1.g1037`, `Chr9.g4636` all 13/13 samples): **39/39 missed** by naive filter.<br>• **1** formal `PURE_TE_MISANNOTATED_AS_GENE` (`Chr9.g1304`: 81.45% LINE/L1 + 272 aa `LINE-RT`) + **65** partial-masked non-GAG catalytic-domain manual review candidates. |
| ***Arabidopsis thaliana* `Col-0` TAIR10** (5 nuclear chromosomes, 119.15 Mb; `v0.1.0-rc1` homology+domain A-group) | Ensembl Plants 63 multi-isoform GFF3 (18,126 formal transcripts) + de novo **`EDTA 2.0.1` GFF3** (25,965/25,965 features incl. 956 `MITE/*`) + 53,625 cleaned `NAU-RG` proteins + REXdb HMMs | **10,205** events / **27,420/27,420** nuclear coding genes uniquely owned; **480,640,875** query×window checks (0 missing/capped) | • Multi-isoform stability: **74.28%** (2,873/3,868) stable; only **2.61%** (101) true `isoform_conflict`.<br>• Naive 10% EDTA filter flags 1,469 events (1,493 genes), of which **365 strongly conserved host genes (24.45%)** — incl. `RPS18C` (98.68% aa id), `RPL12-A` (85.42%), `UNE12` (80.86%) — are explicitly protected.<br>• `reference_chimera_or_split_conflict` withheld a proposed merge of `MOS1/NBR1` (`AT4G24680/AT4G24690`) using independent radish references `Chr2.t4982` + `Chr2.t4983`.<br>• 16 of 22 `FRS`/`MUSTANG` landmarks matched. Only `FHY3`, `FRS10` and `FRS11` entered the audit. All three received ordinary abstentions with no proposed deletion or explicit guard. |

*Scope note: Real-genome audits do not have independent ground-truth labels, and the `Col-0` audit uses homology and domain evidence without `Col-0` RNA-seq. Reported counts quantify evidence-supported candidates and rule contrasts rather than verified biological error rates.*

---

## Documentation & Reproducibility

- [Master Evidence Index](docs/MASTER_EVIDENCE_INDEX.md) & [Master SHA-256 Manifest](docs/MASTER_SHA256SUMS.txt)
- [Frozen Default Thresholds](config/defaults.toml) & [82-Column Output Schema](docs/AUDIT_SCHEMA.tsv)
- [Architecture & Triage Specification](docs/PHASE1_DESIGN.md)
- Milestone Reports: [Phase 0](docs/PHASE0.md) · [Phase 1](docs/PHASE1_RESULTS.md) · [Phase 1.5](docs/PHASE15_RESULTS.md) · [Phase 2C (`NAU-RG` 9 Chr)](docs/PHASE2C_RESULTS.md) · [v0.1.0a6 (Original-Splice Veto)](docs/A6_RESULTS.md) · [Phase 3B (`Col-0` 5 Chr)](docs/PHASE3B_RESULTS.md)
- [Historical Cluster Replay Notes](docs/CLUSTER_REPLAY.md) · [Changelog](CHANGELOG.md)

---

## Citation & License

TEBoundAudit is released under the [MIT License](LICENSE). If you use TEBoundAudit in your research, please cite this repository using [CITATION.cff](CITATION.cff).
