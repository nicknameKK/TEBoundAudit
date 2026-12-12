#!/usr/bin/env bash
set -euo pipefail
umask 027
root=/gss1/home/radishlab6014/workstation/TEBoundAudit
cd -- "$root"
command -v bsub >/dev/null
sha256sum -c --quiet config/PHASE1_FREEZE.sha256
test -z "$(git status --porcelain)"
run=$(mktemp -d "$root/runs/p1.XXXXXXXX")
git archive HEAD | tar -x -C "$run"
git rev-parse HEAD > "$run/REVISION"
if [[ "${1:-}" == --divergence ]]; then
    printf 'additional_divergence\n' > "$run/PANEL"
elif [[ "${1:-}" == --holdout ]]; then
    printf 'phase15_holdout\n' > "$run/PANEL"
elif [[ $# -eq 1 ]]; then
    [[ "$1" =~ ^p1\.[A-Za-z0-9]+$ && "$(cat "$root/runs/$1/EXIT_CODE")" == 0 ]]
    printf '%s\n' "$1" > "$run/FIRST_RUN"
fi
cd "$run"
printf 'run_dir=%s\n' "$run"
bsub < cluster/phase1.lsf
