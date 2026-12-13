#!/usr/bin/env bash
set -euo pipefail
umask 027
root=/gss1/home/radishlab6014/workstation/TEBoundAudit
cd "$root"
[[ -z "$(git status --porcelain)" ]]
run=$(mktemp -d "$root/runs/a6seal.XXXXXXXX")
git archive HEAD | tar -x -C "$run"
git rev-parse HEAD > "$run/REVISION"
cd "$run"
echo "run_dir=$PWD"
[[ "$1" =~ ^a6\.[a-zA-Z0-9]+$ && "$2" =~ ^[0-9]+$ && "$3" =~ ^[0-9]+$ ]]
[[ -s "$root/runs/$1/PASS.sha256" ]]
printf '%s %s %s\n' "$1" "$2" "$3" > SOURCE
bsub < cluster/a6_seal.lsf
