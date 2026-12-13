#!/usr/bin/env bash
# Run inside the rc snapshot after the test suite passes.
set -euo pipefail
: "${LSB_JOBID:?run from the submitted rc LSF job}"
[[ "${CONDA_PREFIX##*/}" == liftoff_lb ]]
root=/gss1/home/radishlab6014/workstation/TEBoundAudit
export PYTHONPATH="$PWD/src:$PWD" PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 PYTHONUTF8=1
panels=(p1.mdARXBWJ p1.SIJ0CltD p1.pS8QyJgQ)
mkdir regression
function run_regression_stage() { python -u -m teboundaudit "$@"; }

# No truth or previous decisions are passed to any inference stage.
for panel in "${panels[@]}"; do
    src="$root/runs/$panel"
    d="regression/$panel"
    mkdir "$d"
    (cd "$src/sim" && sha256sum --quiet -c SHA256SUMS.txt)
    run_regression_stage scan-loci --fasta "$src/sim/events.fa" --genes "$src/sim/genes.gff3" \
        --te "$src/sim/repeats.gff3" --species "Raphanus sativus" --assembly SYNTHETIC_BENCHMARK --sample tier1 --out "$d/scan"
    run_regression_stage project --scan "$d/scan" --proteins "$src/prep/clean_host.faa" \
        --provenance "$src/prep/provenance.json" --miniprot "$HOME/BrassiTrace/tools/miniprot-0.18/miniprot" \
        --threads 12 --out "$d/project" > "$d/project.log"
    run_regression_stage refine --scan "$d/scan" --project "$d/project" --out "$d/refined"
    run_regression_stage audit-evidence --scan "$d/refined" --project "$d/refined" \
        --sj "$src/sim/sj.tab" --full "$src/sim/full.bed12" --domains "$src/sim/domains.tsv" \
        --out "$d/evidence"
    run_regression_stage triage --evidence "$d/evidence" --out "$d/result"
done

for panel in "${panels[@]}"; do
    src="$root/runs/$panel"
    d="regression/$panel"
    old="$root/runs/a6gate.TpgrnvNO/regression/$panel"
    for folder in "$src/sim" "$old/result" "$old/score" "$d/refined" "$d/evidence" "$d/result"; do
        (cd "$folder" && sha256sum --quiet -c SHA256SUMS.txt)
    done
    cp "$src/sim/truth.tsv" "$d/truth.tsv"
    cp "$old/result/audit.tsv" "$d/a6_audit.tsv"
    cp "$old/score/summary.json" "$d/a6_summary.json"
    (cd "$d" && sha256sum truth.tsv > truth.tsv.sha256)
    run_regression_stage score --truth "$d/truth.tsv" --predictions "$d/result/audit.tsv" --out "$d/score"
    (cd "$d/score" && sha256sum --quiet -c SHA256SUMS.txt)
done
python -u cluster/rc_regress.py --runs "$root/runs" --out regression
