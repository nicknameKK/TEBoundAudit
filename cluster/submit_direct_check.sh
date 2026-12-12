#!/usr/bin/env bash
# Optional post hoc verification of a previously sealed pilot.
set -euo pipefail
umask 027
root=/gss1/home/radishlab6014/workstation/TEBoundAudit
cd "$root"
[[ "$1" =~ ^p2\.[A-Za-z0-9]+$ && -f "runs/$1/SHA256SUMS.txt" && -z "$(git status --porcelain)" ]]
run=$(mktemp -d "$root/runs/check.XXXXXXXX")
git archive HEAD cluster/direct_check.lsf cluster/chr_direct_check.py | tar -x --strip-components=1 -C "$run"
git rev-parse HEAD > "$run/REVISION"
printf '%s\n' "$1" > "$run/PILOT"
cd "$run"
echo "run_dir=$PWD"
bsub < direct_check.lsf
