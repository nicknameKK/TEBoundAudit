# Changelog

## Unreleased

### 2026-12-18

- With `scan-loci --seqid`, assemble only the requested FASTA record. The scanner still reads the file through the last record to detect duplicate target IDs.
- Stream JSON output and transcript–repeat overlap rows. Both `scan-loci` and `refine` use the same half-open interval calculations.
- Recognize local Windows paths and quoted paths with spaces when reading STAR index locations in the inventory helper.

All 165 unit tests passed on Linux. The bundled replay and a live miniprot run passed all eight synthetic checks and produced identical `audit.tsv` files.

## 0.1.0 — 2026-12-13

This release preserves the seven labels, numerical thresholds, decision rules,
and 82 audit columns from `v0.1.0-rc1`. The [rc1 checksums](config/RC1_FREEZE.sha256)
identify the exact [defaults](config/defaults.toml) and [column dictionary](docs/AUDIT_SCHEMA.tsv).

- Updated the [English](README.md) and [Chinese](README_CN.md) guides. Moved
  site-specific commands to [cluster replay notes](docs/CLUSTER_REPLAY.md)
  and indexed archived analyses in the [evidence index](docs/MASTER_EVIDENCE_INDEX.md).
- Updated CLI packaging and bundled the default configuration and audit
  dictionary for installed use. Stage metadata now uses `platform.node()` to record
  the host name.
- Added a [lightweight synthetic quickstart](examples/quickstart/run_quickstart.sh)
  and continuous integration checks.
- Added the [MIT license](LICENSE) and [software citation](CITATION.cff).

### Reading `draft_review` across versions

The description of `draft_review` in the frozen dictionary retains the a3
spelling `RNA_SUPPORTED_REVIEW`. Since a4, the writer emits
`RNA_SUPPORTED_RECOVERY` for a qualifying RNA-supported recovery. The other
review values are `HOLD_TE_OVERLAP` and `REVIEW_ONLY`. A missing review value
appears as `.` in TSV and `null` in JSON.

Keep the original values when reading archives. The review criteria changed
in a4 as well as the spelling. A supported proposal can still be withheld
because another sample supplies conflicting evidence. To identify an export,
match a populated `fix_id` to the corresponding gene in `proposed_fixes.gff3`.
The dictionary and column order remain byte-for-byte frozen for replay.

## 0.1.0-rc1

Python distributions identify this candidate as `0.1.0rc1`.

- Added `MITE` to the confirmed TE classes. Classifications marked with `?`
  remain uncertain. All numerical thresholds stayed fixed.
- Added `reference_chimera_or_split_conflict`. A unanimous split call can
  be withheld when distinct reference proteins independently support every
  member and the proposed bridge lacks qualifying RNA support. The evidence
  is recorded in `independent_split_refs.tsv`.
- Audited all five nuclear chromosomes of *Arabidopsis thaliana* Col-0
  using homology and domain evidence. The new guard withheld the MOS1/NBR1
  merge. Rechecked all eight a6 NAU-RG split calls and the three synthetic
  cohorts. See [Phase 3B](docs/PHASE3B_RESULTS.md) for the denominators and
  limits of these comparisons.

## 0.1.0a6

- Added `original_splice_veto` for split and truncation proposals. A replaced
  original junction can block export if one sample supplies at least three
  qualifying fragments and at least 10% relative support.
- Withheld nine of 110 previously exported NAU-RG proposals. All 27
  RNA-supported exports remained eligible. The [NAU-RG review](docs/A6_RESULTS.md)
  and [Col-0 chromosome 4 pilot](docs/PHASE3A_RESULTS.md) document the two
  applications of this version.

## 0.1.0a5

- Added descriptive mechanism tags for supported coding exons based on
  host coverage of the suspect segment. These tags leave the top-level
  classification unchanged.
- Compared homology and domain evidence with the same evidence plus 13
  RNA-seq libraries across all nine NAU-RG chromosomes.
  The [Phase 2C report](docs/PHASE2C_RESULTS.md) tracks 46,718 events and accounts for
  all 54,221 genes, including those outside the audit windows.

## 0.1.0a4

- Added targeted reprojection of child windows with unresolved competition
  from nearby loci. Recorded unique gene ownership and separated genes
  outside the TE window after refinement.
- Distinguished support for a draft's new junctions from local competing
  junctions and distant alternatives. Recorded sample-level support even
  when another sample prevents export.
- Adopted `RNA_SUPPORTED_RECOVERY` and expanded the audit to 82 columns.
  See the [chromosome 1 comparison](docs/A4_RESULTS.md) and
  [frozen checksums](config/A4_FREEZE.sha256).

## 0.1.0a3

- Introduced homology-guided cluster refinement, parent-to-child event
  tracking, and strand-aware BAM counting by sample and fragment.
- Separated shared accessory domains from core TE evidence. Added split
  subtypes and review of newly introduced TE sequence in proposed coding
  regions. This version used `RNA_SUPPORTED_REVIEW`.
- Expanded the audit to [74 columns](docs/A3_AUDIT_SCHEMA.tsv). See the
  [NAU-RG chromosome 1 comparison](docs/A3_RESULTS.md).

## 0.1.0a2

- Revised alignment ranking and full-length transcript evidence checks.
  Evaluated all coding isoform combinations and reserved `isoform_conflict`
  for incompatible definite labels.
- Added model-level rejection records, sharded projection, and an
  independent synthetic holdout. See [Phase 1.5](docs/PHASE15_RESULTS.md)
  and the [first NAU-RG chromosome 1 audit](docs/PHASE2A_RESULTS.md).

## 0.1.0a1

- Established the seven-class read-only audit, explicit reasons for
  abstention, and separate structural proposals for manual review.
- Froze the [initial 65 columns](docs/PHASE1_AUDIT_SCHEMA.tsv) and
  [benchmark design](docs/PHASE1_DESIGN.md). Added an independent scorer
  and two baselines for the [12-scenario synthetic benchmark](docs/PHASE1_RESULTS.md).
