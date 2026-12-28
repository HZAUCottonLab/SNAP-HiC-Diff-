#!/usr/bin/env bash
# Reviewed N arm launcher. Invoke only inside its allocated compute job.
set -euo pipefail
tad_mode="${1:?missing verify/paired/cluster mode}"
tad_manifest="${2:?missing manifest}"
tad_output="${3:?missing output}"
[[ "$tad_mode" == verify || "$tad_mode" == paired || "$tad_mode" == cluster ]] || exit 2
tad_project="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd -P)"
export PATH="$tad_project/tmp/3dnetmod-staged/tools/bin:/opt/batch/cli/bin:/usr/bin:/bin"
export LD_LIBRARY_PATH="${TAD_RUNTIME_LD_LIBRARY_PATH:-/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.snakemake/conda/0f154afb31ac5d520a1306810f9ef08b_/lib}"
export PYTHONDONTWRITEBYTECODE=1 PYTHONNOUSERSITE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
cd -- "$tad_project"
exec "$tad_project/.snakemake/tad-staged-workflow-20261012/bin/python" -B \
    "$tad_project/scripts/tad_staged_cluster.py" launch \
    --mode "$tad_mode" --manifest "$tad_manifest" --output "$tad_output"
