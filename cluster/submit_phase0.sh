#!/usr/bin/env bash
set -euo pipefail
umask 027
root=/gss1/home/radishlab6014/workstation/TEBoundAudit
cd -- "$root"
command -v bsub >/dev/null
run=$(mktemp -d "$root/runs/p0.XXXXXXXX")
cp -- cluster/{phase0.lsf,submit_phase0.sh,inventory.py} config/defaults.toml "$run/"
cd -- "$run"
printf 'run_dir=%s\n' "$run"
bsub < phase0.lsf
