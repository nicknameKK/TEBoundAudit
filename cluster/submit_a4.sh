#!/usr/bin/env bash
set -euo pipefail
umask 027
root=/gss1/home/radishlab6014/workstation/TEBoundAudit
cd "$root"
submit() {
    local key="$1" lsf="$2" msg
    shift 2
    msg=$(bsub -J "tebound_a4_$key" "$@" < "$lsf")
    echo "$key $msg"
    [[ "$msg" =~ \<([0-9]+)\> ]]
    job=${BASH_REMATCH[1]}
    printf '%s\t%s\n' "$key" "$job" >> JOBS.tsv
}
if [[ $# -eq 0 ]]; then
    [[ -z "$(git status --porcelain)" ]]
    sha256sum --quiet -c config/PHASE1_FREEZE.sha256 config/A3_FREEZE.sha256 config/A4_FREEZE.sha256
    run=$(mktemp -d "$root/runs/a4.XXXXXXXX")
    git archive HEAD | tar -x -C "$run"
    git rev-parse HEAD > "$run/REVISION"
    cd "$run"
    mkdir logs
    printf 'task\tjob_id\n' > JOBS.tsv
    echo "run_dir=$PWD"
    submit regression cluster/a4.lsf
else
    [[ "$1" =~ ^a4\.[A-Za-z0-9]+$ ]]
    cd "$root/runs/$1"
    [[ "$(cat logs/regression.*.exit)" == 0 && -f regression/summary.json && "$(wc -l < JOBS.tsv)" -eq 2 ]]
    if [[ $# == 2 ]]; then
        [[ "$2" =~ ^a4\.[A-Za-z0-9]+$ && "$1" != "$2" && -e "$root/runs/$2/SHA256SUMS.txt" ]]
        printf '%s\n' "$2" > REUSE_REFINED
    else
        [[ $# == 1 ]]
    fi
    submit refine cluster/a4.lsf
    refine=$job
    submit A cluster/a4.lsf -w "done($refine)"
    submit B cluster/a4.lsf -w "done($refine)"
fi
