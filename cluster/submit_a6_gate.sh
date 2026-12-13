#!/usr/bin/env bash
set -euo pipefail
umask 027
root=/gss1/home/radishlab6014/workstation/TEBoundAudit
cd "$root"
[[ -z "$(git status --porcelain)" ]]
run=$(mktemp -d "$root/runs/a6gate.XXXXXXXX")
git archive HEAD | tar -x -C "$run"
git rev-parse HEAD > "$run/REVISION"
cd "$run"
echo "run_dir=$PWD"
bsub < cluster/a6_gate.lsf
