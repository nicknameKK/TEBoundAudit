# SYNTHETIC_DEMO

This small Linux demo exercises all six installed TEBoundAudit commands. Every DNA sequence, protein, repeat, domain call and molecule is artificial. The eight examples test software behavior and cannot estimate biological accuracy.

本例的序列、重复注释、结构域和全长分子均为人工构造，仅用于验证软件流程。默认回放已保存的投影，使用 `--live` 可重新比对。七个位点使用原生评分器，嵌合参考冲突单独核对。

From the repository root, with TEBoundAudit installed and Python 3.11 or newer active, run

```bash
bash examples/quickstart/run_quickstart.sh
```

Each run creates a new directory in the current working directory. Set `--out PATH` to choose an unused directory. The demo requires no network, BAM files, external databases or scheduler. The default mode replays saved miniprot output for these exact windows. To rerun the aligner locally, use

```bash
bash examples/quickstart/run_quickstart.sh --live --miniprot miniprot --out demo-live
```

Live mode requires miniprot `0.18-r281` and uses one alignment thread. It saves a new replay archive in the output directory. The copy shipped with the demo remains unchanged.

## What to inspect

| Locus | Evidence | Expected result |
| --- | --- | --- |
| D01 | Two synthetic molecules skip a MITE exon | TE_SWALLOWED_EXON |
| D02 | One reference bridges two models across a repeat | TE_SPLIT_GENE |
| D03 | A complete reference restores a missing terminal exon | MASKING_TRUNCATED_GENE |
| D04 | A TE coding model has a mock transposase domain and no host match | PURE_TE_MISANNOTATED_AS_GENE |
| D05 | Two synthetic molecules include the MITE exon | GENUINE_TE_EXONIZATION |
| D06 | A repeat lies inside an intact intron | CLEAN_INTACT_BOUNDARY |
| D07 | Two separate host references challenge a spanning reference | Protected abstention with `reference_chimera_or_split_conflict` |
| D08 | Same sequence and exon boundaries as D05, with no supporting molecules | Abstention with `te_exon_lacks_transcript_evidence` |

`synthetic.py` builds the fixtures under `inputs/` from a fixed seed. The toy host library excludes its designed decoy by construction. It does not model real proteome cleaning. `expected.tsv` fixes the labels, membership, coordinates encoded in event IDs and reasons before inference. No inference stage reads that file.

In replay mode the alignment adapter reports the archived miniprot version. It validates the command options, host FASTA hash and window FASTA hash before returning saved PAF/GFF3 records. The real `project` parser and all subsequent stages run normally. The adapter cannot align other data.

Inspect `result/audit.tsv`, `result/independent_split_refs.tsv` and the read-only `result/proposed_fixes.gff3`. The last command, `score`, accepts only the historical benchmark scenario codes. It scores the seven applicable loci using `score_truth.tsv` and `score_predictions.tsv`. D07 has no historical code. The runner checks its abstention, protection, independent references and absence of a draft separately. The final `summary.json` records eight checks, seven scored events and the run mode. The scorer's `sufficient_counts=false` is expected for this tiny demo.
