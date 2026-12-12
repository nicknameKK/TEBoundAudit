#!/usr/bin/env bash
set -euo pipefail
umask 027
root=/gss1/home/radishlab6014/workstation/TEBoundAudit
cd "$root"
[[ "$1" =~ ^a3\.[A-Za-z0-9]+$ && -f "runs/$1/SHA256SUMS.txt" && -z "$(git status --porcelain)" ]]
run=$(mktemp -d "$root/runs/cases.XXXXXXXX")
git archive HEAD cluster/{a3_cases.lsf,a3_cases.py,submit_a3_cases.sh} | tar -x --strip-components=1 -C "$run"
git rev-parse HEAD > "$run/REVISION"
cd "$run"
echo "$root/runs/$1" > SOURCE
echo "$run"
bsub < a3_cases.lsf
