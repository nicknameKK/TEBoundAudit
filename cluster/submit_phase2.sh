#!/usr/bin/env bash
# Usage: bash cluster/submit_phase2.sh Chr1 8 [--with-assets]
set -euo pipefail
umask 027
root=/gss1/home/radishlab6014/workstation/TEBoundAudit
cd -- "$root"
seqid=${1:?specify one reference seqid}
n=${2:-8}
[[ "$seqid" =~ ^[[:alnum:]][[:alnum:]_.-]*$ && "$n" =~ ^[1-9][0-9]?$ ]]
[[ -z "$(git status --porcelain)" ]]
sha256sum -c --quiet config/PHASE1_FREEZE.sha256
run=$(mktemp -d "$root/runs/p2.XXXXXXXX")
git archive HEAD | tar -x -C "$run"
git rev-parse HEAD > "$run/REVISION"
cd "$run"
echo "run_dir=$PWD"
printf '%s\n' "$seqid" > SEQID
printf '%s\n' "$n" > SHARD_COUNT
mkdir project logs
printf '{"shards":[' > project/shards.json
for ((i=0;i<n;i++)); do
    if (( i )); then printf ','; fi
    printf '"part%03d"' "$i"
done >> project/shards.json
printf ']}\n' >> project/shards.json
printf 'task\tjob_id\n' > JOBS.tsv
submit() {
    local key="$1" lsf="$2" message
    shift 2
    message=$(bsub -J "tebound_p2_$key" "$@" < "$lsf")
    printf '%s %s\n' "$key" "$message"
    [[ "$message" =~ \<([0-9]+)\> ]]
    job=${BASH_REMATCH[1]}
    printf '%s\t%s\n' "$key" "$job" >> JOBS.tsv
}
submit scan cluster/phase2.lsf
scan="$job"
if [[ "${3:-}" == --with-assets ]]; then submit assets cluster/assets2b.lsf; fi
deps=""
for ((i=0;i<n;i++)); do
    printf -v key "part%03d" "$i"
    submit "$key" cluster/phase2.lsf -w "done($scan)"
    deps="${deps:+$deps && }done($job)"
done
submit merge cluster/phase2.lsf -w "$deps"
