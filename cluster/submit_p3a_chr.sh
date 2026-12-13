#!/usr/bin/env bash
set -euo pipefail
umask 027
root=/gss1/home/radishlab6014/workstation/TEBoundAudit
cd "$root"
[[ -z "$(git status --porcelain)" ]]
git diff --exit-code 80bc660 -- src config benchmarks/tier1/prepare.py
sha256sum --quiet -c config/A6_FREEZE.sha256
run=$(mktemp -d "$root/runs/p3chr.XXXXXXXX")
git archive HEAD | tar -x -C "$run"
git rev-parse HEAD > "$run/REVISION"
git rev-parse 80bc660 > "$run/INFERENCE_REVISION"
cd "$run"
sha256sum src/teboundaudit/*.py config/defaults.toml benchmarks/tier1/prepare.py cluster/chr_domains.py docs/AUDIT_SCHEMA.tsv > FROZEN.sha256
echo "run_dir=$PWD"
[[ "$1" =~ ^p3edta\.[A-Za-z0-9]+$ && "$2" =~ ^p3host\.[A-Za-z0-9]+$ ]]
[[ -s "$root/runs/$2/PASS.sha256" ]]
pilot=${3:-NONE}
after=${4:-}
if [[ "$pilot" != NONE ]]; then
    [[ "$pilot" =~ ^p3chr\.[A-Za-z0-9]+$ && -s "$root/runs/$pilot/SOURCES" ]]
    label=p3a_Chr4_all
else
    label=p3a_Chr4_trial
fi
printf '%s %s %s\n' "$1" "$2" "$pilot" > SOURCES
if [[ -n "$after" ]]; then
    [[ "$after" =~ ^[0-9]+$ ]]
    # ended releases reservations even on upstream failure. The compute job
    # checks signed-off stage outputs before starting any biological work.
    bsub -J "$label" -w "ended($after)" < cluster/p3a_chr.lsf
else
    [[ -s "$root/runs/$1/PASS.sha256" ]]
    [[ "$pilot" == NONE || -s "$root/runs/$pilot/PILOT_PASS.sha256" ]]
    bsub -J "$label" < cluster/p3a_chr.lsf
fi
