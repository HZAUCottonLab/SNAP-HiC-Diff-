#!/usr/bin/env python3
"""TADCompare (R) on raw 20 kb matrices.

Candidates are the boundaries of the tool: bins with a TAD score above 1.5 in A or in B.
They are ranked by |Gap_Score| and called when it exceeds z_thresh. The classification column
of the tool is not used, because lead() leaves it missing at the last boundary of a chromosome.
A positive Gap_Score means enriched in matrix 1 (A), which is a boundary weakened in B.
"""
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2]))

import cooler
import numpy as np
import pandas as pd

from benchmark import schema
from benchmark.adapters import base
from benchmark.cis_depth import iter_cis_pixels
from benchmark.contract import load_contract
from benchmark.runner import ToolFailure, rscript

TOOL = "TADCompare"
TRACKS = ("unified_20kb",)
RESOLUTION = 20000
WINDOW_BP = 300_000  # package default of 15 bins at 20 kb
Z_THRESHOLD, GAP_THRESHOLD, BOUNDARY_SCORE = 2, 0.2, 1.5
SCRIPT = Path(__file__).with_name("tadcompare.R")


def classify(scores):
    """Boundary candidates of one or more chromosomes with their native direction."""
    in_a, in_b = scores["TAD_Score1"] > BOUNDARY_SCORE, scores["TAD_Score2"] > BOUNDARY_SCORE
    calls = scores[(in_a | in_b) & np.isfinite(scores["Gap_Score"])].copy()
    direction = np.select([calls["Gap_Score"] > 0, calls["Gap_Score"] < 0],
                          [schema.WEAKENED, schema.STRENGTHENED], schema.UNRESOLVED)
    return calls.assign(point_bp=calls["Boundary"].astype("int64"), score=calls["Gap_Score"].abs(),
                        direction=direction, change_class=base.change_class(direction, in_a[calls.index], in_b[calls.index]),
                        called_default=calls["Gap_Score"].abs() > Z_THRESHOLD, native_unit="boundary_point",
                        information_resolution=RESOLUTION)


def run(context):
    seed = load_contract()["ata"]["bootstrap"]["seed"]
    parts = []
    for chrom in context.chroms:
        paths = {}
        for label in base.SAMPLES:
            clr = cooler.Cooler(context.uri(label, RESOLUTION))
            first, last = clr.extent(chrom)
            paths[label] = context.scratch / f"{label}.{chrom}.sparse"
            with open(paths[label], "w") as handle:
                for bin1, bin2, count in iter_cis_pixels(clr, chrom):
                    np.savetxt(handle, np.column_stack([bin1 - first, bin2 - first, count]), fmt="%d")
        output = context.scratch / f"{chrom}.scores.tsv"
        context.run([rscript(), "--vanilla", SCRIPT, paths["A"], paths["B"], last - first, RESOLUTION,
                     WINDOW_BP // RESOLUTION, Z_THRESHOLD, GAP_THRESHOLD, seed, output])
        for path in paths.values():
            path.unlink()
        parts.append(pd.read_csv(output, sep="\t").assign(chrom=chrom))
    scores = pd.concat(parts, ignore_index=True)
    if not np.isfinite(scores["Gap_Score"]).any():
        raise ToolFailure("error", 1, "TADCompare returned no finite Gap_Score")
    scored = scores[np.isfinite(scores["Gap_Score"])]
    units = pd.DataFrame({"chrom": scored["chrom"], "start": scored["Boundary"].astype("int64")})
    version = context.log_path.read_text().rsplit("TADCompare ", 1)[-1].split()[0]
    parameters = {"resolution": RESOLUTION, "window_size": WINDOW_BP // RESOLUTION, "z_thresh": Z_THRESHOLD,
                  "gap_thresh": GAP_THRESHOLD, "boundary_score": BOUNDARY_SCORE, "counts": "raw", "seed": seed}
    return base.Result(version, {"unified_20kb": classify(scores)}, {"unified_20kb": units}, None, parameters)


def main():
    base.finish(base.context_from(base.parser(__doc__).parse_args()), sys.modules[__name__])


if __name__ == "__main__":
    main()
