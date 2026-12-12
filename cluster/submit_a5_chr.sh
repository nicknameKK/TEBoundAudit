#!/usr/bin/env bash
# Usage: bash cluster/submit_a5_chr.sh a5.XXXXXXXX Chr1 Chr2 ...
set -euo pipefail
umask 027
root=/gss1/home/radishlab6014/workstation/TEBoundAudit
cd "$root"
[[ "$1" =~ ^a5\.[A-Za-z0-9]+$ && $# -ge 2 && $# -le 6 ]]
run="$root/runs/$1"
shift
[[ -f "$run/GATE_PASS" && "$(cat "$run"/logs/regression.*.exit)" == 0 ]]
if [[ ! -e "$run/RUNNER.sha256" ]]; then
    git rev-parse HEAD > "$run/RUNNER_REVISION"
    git archive HEAD cluster/{a5_check.py,a5_chr.lsf,submit_a5_chr.sh} | tar -x -C "$run"
    (cd "$run"; sha256sum cluster/{a5_check.py,a5_chr.lsf,submit_a5_chr.sh} > RUNNER.sha256)
fi
cd "$run"
sha256sum --quiet -c FROZEN.sha256 RUNNER.sha256
for seq in "$@"; do
    [[ "$seq" =~ ^Chr[1-9]$ && ! -e "$seq/SUCCESS" ]]
    if grep -q "^$seq[[:space:]]" JOBS.tsv; then
        [[ -e "logs/$seq.$(awk -v key="$seq" '$1==key{job=$2} END{print job}' JOBS.tsv).exit" ]]
    fi
    msg=$(bsub -J "tebound_a5_$seq" < cluster/a5_chr.lsf)
    echo "$seq $msg"
    [[ "$msg" =~ \<([0-9]+)\> ]]
    printf '%s\t%s\n' "$seq" "${BASH_REMATCH[1]}" >> JOBS.tsv
done
