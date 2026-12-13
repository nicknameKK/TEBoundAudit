#!/usr/bin/env bash
set -euo pipefail
umask 027
root=/gss1/home/radishlab6014/workstation/TEBoundAudit
cd "$root"
[[ -z "$(git status --porcelain)" ]]
run=$(mktemp -d "$root/runs/a6.XXXXXXXX")
git archive HEAD | tar -x -C "$run"
git rev-parse HEAD > "$run/REVISION"
cd "$run"
echo "run_dir=$PWD"
gate=${1:?validated gate snapshot required}
[[ "$gate" =~ ^a6gate\.[a-zA-Z0-9]+$ ]]
[[ -s "$root/runs/$gate/PASS.sha256" ]]
echo "$gate" > GATE
bsub < cluster/a6.lsf
