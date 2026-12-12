#!/bin/bash
#DSUB -q arm
#DSUB -aa
#DSUB -n cworld-convert
#DSUB -e %J.err
#DSUB -o %J.out
#DSUB -R "cpu=10,mem=256GB"

set -euo pipefail

export OMP_NUM_THREADS=1
export MKL_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1

PROJECT_ROOT="/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff"
PERL5LIB="$PROJECT_ROOT/env/cworld-dekker/lib"

cd "$PROJECT_ROOT"

# Test 1: standalone python conversion on D03
echo "=== Test 1: Python conversion on D03 ==="
conda run -n snakemake-snaphic \
    python3 scripts/convert_cool_to_cworld.py \
    --cool results/balanced/H1394/H1394__HC04_D03_iced.cool \
    --chrom HC04_D03 \
    --out /tmp/H1394__HC04_D03.matrix.gz \
    --log /tmp/convert_d03.log

echo "Matrix size:"
ls -lh /tmp/H1394__HC04_D03.matrix.gz

echo "Header check:"
conda run -n snakemake-snaphic \
    python3 -c "
import gzip
with gzip.open('/tmp/H1394__HC04_D03.matrix.gz', 'rt') as f:
    h = f.readline()
    cols = h.strip().split('\t')
    print(f'Columns: {len(cols)} (should be {13722+1})')
    print(f'First bin: {cols[1][:50]}')
"

# Test 2: standalone perl cworld insulation
echo ""
echo "=== Test 2: cworld insulation on D03 (100kb) ==="
MATRIX="/tmp/H1394__HC04_D03.matrix.gz"
PREFIX="/tmp/H1394__HC04_D03"
PERL5LIB="$PROJECT_ROOT/env/cworld-dekker/lib" \
    perl -I "$PERL5LIB" \
    "$PROJECT_ROOT/env/cworld-dekker/scripts/perl/matrix2insulation.pl" \
    --is 100000 \
    --ids 50000 \
    -i "$MATRIX" \
    -o "$PREFIX" \
    2>&1 | tail -20

echo ""
echo "=== cworld output files ==="
ls -la /tmp/H1394__HC04_D03*.bedGraph 2>/dev/null || echo "No bedGraph files found"
ls -la /tmp/H1394__HC04_D03*.matrix.gz 2>/dev/null
