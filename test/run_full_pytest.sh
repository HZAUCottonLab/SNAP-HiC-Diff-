#!/bin/bash
# run_full_pytest.sh LOGDIR: the whole test suite on one compute node, one pytest per folder side by side.
# The harness runs in the benchmark environment, the workflow in its own, and benchmark_p0 in both.
set -uo pipefail
case "$(hostname)" in cli-*) echo "compute nodes only" >&2; exit 2 ;; esac
cd "$(dirname "${BASH_SOURCE[0]}")/.."
LOGS=${1:?log folder}; mkdir -p "$LOGS"
CONDA=/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.snakemake/conda
SNAP=$CONDA/59271960b794774df1c934b1e7affef8_/bin
BENCH=/share/home/xhhuang24/biosoft/diff_tad_bench/py/bin
export MELTRON_RSCRIPT=$CONDA/fbf7b996f33d7151d65d8590bc24d1a0_/bin/Rscript CONDA_OFFLINE=true PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
declare -A jobs
run() {   # run NAME ENVBIN FOLDER
  PATH=$2:$PATH "$2/python" -m pytest -q -p no:cacheprovider -W ignore "$3" > "$LOGS/$1.log" 2>&1 & jobs[$1]=$!
}
run harness "$BENCH" test/benchmark_harness
run p0_bench "$BENCH" test/benchmark_p0
run p0_snap "$SNAP" test/benchmark_p0
for folder in cworld_is is_boundary is_change locus_heatmap multiscale tad; do run "$folder" "$SNAP" "test/$folder"; done
failed=0
for name in "${!jobs[@]}"; do
  wait "${jobs[$name]}"; code=$?; [ $code = 0 ] || failed=1
  echo "$name exit $code: $(tail -1 "$LOGS/$name.log")"
done
exit $failed
