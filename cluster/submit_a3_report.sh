#!/usr/bin/env bash
set -euo pipefail
umask 027
root=/gss1/home/radishlab6014/workstation/TEBoundAudit
cd "$root"
[[ "$1" =~ ^a3\.[A-Za-z0-9]+$ && -z "$(git status --porcelain)" ]]
run="$root/runs/$1"
[[ -d "$run" && ! -e "$run/SHA256SUMS.txt" && ! -e "$run/post" ]]
git diff --quiet "$(cat "$run/REVISION")" HEAD -- src config docs/AUDIT_SCHEMA.tsv
mkdir "$run/post"
git archive HEAD cluster/{a3_report.lsf,a3_resources.py,profile_domains.py,a3_compare.py,a3_cohorts.py,a3_ownership.py,a3.lsf,submit_a3_report.sh} | tar -x --strip-components=1 -C "$run/post"
git rev-parse HEAD > "$run/POST_REVISION"
cd "$run"
declare -A jobs
while read -r stage job; do
    if [[ "$stage" != task ]]; then jobs[$stage]="$job"; fi
done < JOBS.tsv
for stage in A B; do
    id=${jobs[$stage]}
    [[ "$id" =~ ^[0-9]+$ ]]
    if [[ -f logs/"$stage.$id.exit" ]]; then [[ "$(cat logs/"$stage.$id.exit")" == 0 ]]; fi
done
if [[ -f logs/A."${jobs[A]}".exit && -f logs/B."${jobs[B]}".exit ]]; then
    bsub < post/a3_report.lsf
else
    bsub -w "done(${jobs[A]}) && done(${jobs[B]})" < post/a3_report.lsf
fi
