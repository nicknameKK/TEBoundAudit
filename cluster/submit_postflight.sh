#!/usr/bin/env bash
# Attach the independent read-only reviewer and archive once the LSF ledger is complete.
set -euo pipefail
umask 027
root=/gss1/home/radishlab6014/workstation/TEBoundAudit
cd "$root"
[[ "$1" =~ ^p2\.[A-Za-z0-9]+$ && -f "runs/$1/JOBS.tsv" && -z "$(git status --porcelain)" ]]
run=$root/runs/$1
mkdir "$run/post"
git archive HEAD cluster/chr_direct_check.py cluster/qualify_assets.py cluster/chr_review.py cluster/finish_chr.py cluster/postflight.lsf |
    tar -x --strip-components=1 -C "$run/post"
git rev-parse HEAD > "$run/post/REVISION"
cd "$run"
deps=""
while read -r stage job; do
    [[ "$stage" == task ]] && continue
    [[ "$job" =~ ^[0-9]+$ ]]
    if [[ -e "logs/$stage.$job.exit" && -f "$job.out" ]]; then
        [[ "$(cat "logs/$stage.$job.exit")" == 0 ]]
    else
        deps="${deps:+$deps && }done($job)"
    fi
done < JOBS.tsv
if [[ -n "$deps" ]]; then
    bsub -w "$deps" < post/postflight.lsf
else
    bsub < post/postflight.lsf
fi
