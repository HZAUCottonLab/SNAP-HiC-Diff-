#!/bin/bash
#DSUB -q arm
#DSUB -aa
#DSUB -n cworld-validate
#DSUB -e %J.err
#DSUB -o %J.out
#DSUB -R "cpu=10"

# Validate cworld IS pipeline: single sample, single chrom, single window
# Output goes to /tmp/cworld_validate/

OUTDIR="/tmp/cworld_validate_$(date +%Y%m%d_%H%M%S)"
SAMPLE="H1394"
CHROM="HC04_A01"
COOL="/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/results/balanced/${SAMPLE}/${SAMPLE}__${CHROM}_iced.cool"
COOLTOOLS_IS="/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/results/insulation/${SAMPLE}/${SAMPLE}__${CHROM}_insulation.tsv"
CWORLD_DIR="/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/env/cworld-dekker"

echo "=== cworld IS Validation ==="
echo "Sample: $SAMPLE, Chrom: $CHROM"
echo "OUTDIR: $OUTDIR"

python3 /share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/scripts/validate_cworld_is.py \
    --cool "$COOL" \
    --sample "$SAMPLE" \
    --chrom "$CHROM" \
    --is-distance 100000 \
    --cworld-dir "$CWORLD_DIR" \
    --outdir "$OUTDIR" \
    --cooltools-is "$COOLTOOLS_IS"
