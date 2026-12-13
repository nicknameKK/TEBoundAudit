#!/usr/bin/env bash
set -euo pipefail
umask 027
root=/gss1/home/radishlab6014/workstation/TEBoundAudit
cd "$root"
[[ -z "$(git status --porcelain)" ]]
git diff --exit-code 80bc660 -- src config benchmarks/tier1/prepare.py
sha256sum --quiet -c config/A6_FREEZE.sha256
run=$(mktemp -d "$root/runs/p3smoke.XXXXXXXX")
git archive HEAD | tar -x -C "$run"
git rev-parse HEAD > "$run/REVISION"
git rev-parse 80bc660 > "$run/INFERENCE_REVISION"
cd "$run"
sha256sum src/teboundaudit/*.py config/defaults.toml benchmarks/tier1/prepare.py cluster/chr_domains.py docs/AUDIT_SCHEMA.tsv > FROZEN.sha256
echo "run_dir=$PWD"
[[ "$1" =~ ^p3host\.[a-zA-Z0-9]+$ && "$2" =~ ^[0-9]+$ ]]
[[ -s "$root/runs/$1/PASS.sha256" ]]
printf '%s %s\n' "$1" "$2" > HOST
bsub < cluster/p3a_smoke.lsf
