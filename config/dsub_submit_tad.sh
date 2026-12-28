#!/usr/bin/env bash
# Submit one staged TAD job; the workflow's global tad_cpu quota bounds concurrency.
set -euo pipefail
tad_project_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)"
exec python3 "$tad_project_root/scripts/submit_tad_job.py" "$@"
