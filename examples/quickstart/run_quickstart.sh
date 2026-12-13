#!/usr/bin/env bash
# SYNTHETIC_DEMO. No downloads, real genomic data or scheduler required.
set -euo pipefail
here=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
exec "${PYTHON:-python3}" -B "$here/run.py" "$@"
