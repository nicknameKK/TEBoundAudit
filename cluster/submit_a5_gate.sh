#!/usr/bin/env bash
set -euo pipefail
umask 027
root=/gss1/home/radishlab6014/workstation/TEBoundAudit
cd "$root"
[[ -z "$(git status --porcelain)" ]]
sha256sum --quiet -c config/PHASE1_FREEZE.sha256 config/A3_FREEZE.sha256 config/A4_FREEZE.sha256
run=$(mktemp -d "$root/runs/a5.XXXXXXXX")
git archive HEAD | tar -x -C "$run"
git rev-parse HEAD > "$run/REVISION"
cd "$run"
mkdir logs
printf 'task\tjob_id\n' > JOBS.tsv
echo "run_dir=$PWD"
sha256sum src/teboundaudit/*.py config/defaults.toml docs/AUDIT_SCHEMA.tsv tests/*.py cluster/{a5_env.sh,a5_regress.py,a5_regress.sh,chr_domains.py,a5_gate.lsf} pyproject.toml > FROZEN.sha256
msg=$(bsub < cluster/a5_gate.lsf)
echo "$msg"
[[ "$msg" =~ \<([0-9]+)\> ]]
printf 'regression\t%s\n' "${BASH_REMATCH[1]}" >> JOBS.tsv
