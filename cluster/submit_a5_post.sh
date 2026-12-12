#!/usr/bin/env bash
# Pass optional completed predecessor job ID(s) as trailing arguments.
set -euo pipefail
umask 027
root=/gss1/home/radishlab6014/workstation/TEBoundAudit
cd "$root"
[[ "$1" =~ ^a5\.[A-Za-z0-9]+$ && "$2" =~ ^(report|smoke|postcheck|recount|seal)$ ]]
run="$root/runs/$1"
key=$2
shift 2
[[ -f "$run/GATE_PASS" ]]
ver=$(git rev-parse --short=12 HEAD)
post="$run/post/$ver"
if [[ ! -f "$post/POST.sha256" ]]; then
    mkdir -p "$post"
    git archive HEAD -- cluster tests | tar -x -C "$post"
    git rev-parse HEAD > "$post/REVISION"
    (cd "$post" && sha256sum REVISION cluster/* tests/*.py > POST.sha256)
fi
cd "$run"
pred=""
for x in "$@"; do
    [[ "$x" =~ ^[0-9]+$ ]]
    pred="${pred:+$pred && }done($x)"
done
set --
if [[ -n "$pred" ]]; then set -- -w "$pred"; fi
printf '%s\n' "$ver" > "$key.target"
msg=$(bsub -J "tebound_a5_$key" "$@" < "$post/cluster/a5_post.lsf")
echo "$key $msg"
[[ "$msg" =~ \<([0-9]+)\> ]]
printf '%s\t%s\n' "$key" "${BASH_REMATCH[1]}" >> JOBS.tsv
