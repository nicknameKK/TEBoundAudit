#!/usr/bin/env bash
set -euo pipefail
umask 027
root=/gss1/home/radishlab6014/workstation/TEBoundAudit
cd "$root"
[[ -z "$(git status --porcelain)" ]]
sha256sum --quiet -c config/*FREEZE.sha256
stage="${1:?gate, nau, chr, summary or seal}"
shift
case "$stage" in
 gate|nau|chr|census|summary|review|seal) ;;
 *) exit 2 ;;
esac
run=$(mktemp -d "$root/runs/rc$stage.XXXXXXXX")
git archive HEAD | tar -x -C "$run"
git rev-parse HEAD > "$run/REVISION"
cd "$run"
sha256sum src/teboundaudit/*.py config/defaults.toml docs/AUDIT_SCHEMA.tsv tests/*.py pyproject.toml cluster/chr_domains.py > FROZEN.sha256
printf '%s\n' "$@" > RUN_IDS
echo "run_dir=$PWD"
bsub < "cluster/rc_$stage.lsf"
