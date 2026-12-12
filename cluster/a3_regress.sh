#!/usr/bin/env bash
# Run inside the a3 snapshot after the test suite passes.
set -euo pipefail
: "${LSB_JOBID:?run from the submitted a3 LSF job}"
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
    run_regression_stage refine --scan "$src/scan" --project "$src/project" --out "$d/refined"
    run_regression_stage audit-evidence --scan "$d/refined" --project "$d/refined" \
        --sj "$src/sim/sj.tab" --full "$src/sim/full.bed12" --domains "$src/sim/domains.tsv" \
        --out "$d/evidence"
    run_regression_stage triage --evidence "$d/evidence" --out "$d/result"
done

for panel in "${panels[@]}"; do
    src="$root/runs/$panel"
    d="regression/$panel"
    old="$root/runs/p1.pS8QyJgQ"
    if [[ "$panel" != p1.pS8QyJgQ ]]; then
        old="$old/regression/$panel"
    fi
    for folder in "$src/sim" "$old/result" "$old/score" "$d/refined" "$d/evidence" "$d/result"; do
        (cd "$folder" && sha256sum --quiet -c SHA256SUMS.txt)
    done
    cp "$src/sim/truth.tsv" "$d/truth.tsv"
    cp "$old/result/audit.tsv" "$d/a2_audit.tsv"
    cp "$old/score/summary.json" "$d/a2_summary.json"
    (cd "$d" && sha256sum truth.tsv > truth.tsv.sha256)
    run_regression_stage score --truth "$d/truth.tsv" --predictions "$d/result/audit.tsv" --out "$d/score"
    (cd "$d/score" && sha256sum --quiet -c SHA256SUMS.txt)
done
python -u cluster/a3_regress.py --runs "$root/runs" --out regression
