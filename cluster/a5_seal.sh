#!/usr/bin/env bash
set -euo pipefail
umask 027
post=$1
run=${LS_SUBCWD:?}
cd "$run"
pilot="$(dirname "$run")/p2.Xh5vAWXU"
name="$(basename "$run").review.$LSB_JOBID"
bundle="$(dirname "$run")/$name"
mkdir "$bundle"
for folder in genome genome/topics genome/recount regression; do
    (cd "$folder" && sha256sum --quiet -c SHA256SUMS.txt)
done
python -u "$post/cluster/a5_bundle.py" "$run" "$post" "$pilot" "$bundle"
python -u "$post/cluster/a5_report.py" "$bundle"
(
  cd "$bundle"
  sha256sum --quiet -c FROZEN.sha256 POST.sha256
  (cd runner_v2 && sha256sum --quiet -c RUNNER_V2.sha256)
  if [[ -d runner_v1 ]]; then (cd runner_v1 && sha256sum --quiet -c RUNNER.sha256); fi
  find . -type f ! -path './SHA256SUMS.txt' -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > SHA256SUMS.txt
  python -u cluster/a5_replay.py .
  stat -c '%a %n' genome/B/proposed_fixes.gff3 genome/topics/*.tsv
)
(
  cd "$(dirname "$run")"
  tar -cf - "$name" | gzip -4 > "$name.tar.gz"
  gzip -t "$name.tar.gz"
  sha256sum "$name.tar.gz" > "$name.tar.gz.sha256"
  cat "$name.tar.gz.sha256"
  ls -lh "$name.tar.gz"
)
printf '%s\n' "$name" > REVIEW_BUNDLE
