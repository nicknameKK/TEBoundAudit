#!/usr/bin/env bash
set -euo pipefail
umask 027
root=/gss1/home/radishlab6014/workstation/TEBoundAudit
cd "$root"
submit() {
    local key="$1" lsf="$2" msg
    shift 2
    msg=$(bsub -J "tebound_a3_$key" "$@" < "$lsf")
    echo "$key $msg"
    [[ "$msg" =~ \<([0-9]+)\> ]]
    job=${BASH_REMATCH[1]}
    printf '%s\t%s\n' "$key" "$job" >> JOBS.tsv
}
if [[ $# -eq 0 ]]; then
    [[ -z "$(git status --porcelain)" ]]
    sha256sum --quiet -c config/PHASE1_FREEZE.sha256 config/A3_FREEZE.sha256
    run=$(mktemp -d "$root/runs/a3.XXXXXXXX")
    git archive HEAD | tar -x -C "$run"
    git rev-parse HEAD > "$run/REVISION"
    cd "$run"
    mkdir logs
    printf 'task\tjob_id\n' > JOBS.tsv
    echo "run_dir=$PWD"
    submit regression cluster/a3.lsf
else
    [[ "$1" =~ ^a3\.[A-Za-z0-9]+$ ]]
    cd "$root/runs/$1"
    [[ "$(cat logs/regression.*.exit)" == 0 && -f regression/summary.json && "$(wc -l < JOBS.tsv)" -eq 2 ]]
    submit probe cluster/a3_probe.lsf
    probe=$job
    submit refine cluster/a3.lsf
    refine=$job
    submit A cluster/a3.lsf -w "done($refine)"
    submit B cluster/a3.lsf -w "done($refine) && done($probe)"
fi
