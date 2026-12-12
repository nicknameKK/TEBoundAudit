#!/usr/bin/env bash
set -euo pipefail
umask 027
root=/gss1/home/radishlab6014/workstation/TEBoundAudit
cd "$root"
[[ "$1" =~ ^a4\.[A-Za-z0-9]+$ && -f "runs/$1/JOBS.tsv" && -z "$(git status --porcelain)" ]]
run=$(mktemp -d "$root/runs/recount.XXXXXXXX")
git archive HEAD cluster/{a4_recount.lsf,a4_recount.py,submit_a4_recount.sh} | tar -x --strip-components=1 -C "$run"
git rev-parse HEAD > "$run/REVISION"
cd "$run"
echo "$root/runs/$1" > SOURCE
echo "$run"
while read -r stage id; do
    if [[ "$stage" == B ]]; then bjob="$id"; fi
done < "$root/runs/$1/JOBS.tsv"
[[ "$bjob" =~ ^[0-9]+$ ]]
if [[ -f "$root/runs/$1/logs/B.$bjob.exit" ]]; then
    [[ "$(cat "$root/runs/$1/logs/B.$bjob.exit")" == 0 ]]
    bsub < a4_recount.lsf
else
    bsub -w "done($bjob)" < a4_recount.lsf
fi
