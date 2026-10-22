#!/usr/bin/env python3
"""Convert a log2(O/E) .cool into the ln(O/E) .npz this pipeline expects.

The pipeline's own O/E step divides balanced counts by a distance-stratified
expected vector. For Akita maps that division has already happened inside the
model, so re-deriving it would compute ln(log2(O/E)) -- twice-transformed
nonsense. This module performs only the unit change log2 -> ln, which is what
``compute_oe_sparse`` would have produced had the input been ln(O/E) already.

Output format matches ``compute_oe_sparse``: a symmetric CSR matrix holding
only off-diagonal entries.
"""
import argparse
import sys
from pathlib import Path

import cooler
import numpy as np
import scipy.sparse as sp

LN2 = np.log(2.0)


def main(input_cool, output):
    clr = cooler.Cooler(input_cool)
    chrom = clr.chromnames[0]
    dense = clr.matrix(balance=False).fetch(chrom)
    dense = dense.toarray() if hasattr(dense, "toarray") else np.asarray(dense)

    n = dense.shape[0]
    iu = np.triu_indices(n, 1)
    vals = dense[iu]
    keep = np.isfinite(vals) & (vals != 0)

    rows = np.concatenate([iu[0][keep], iu[1][keep]])
    cols = np.concatenate([iu[1][keep], iu[0][keep]])
    data = LN2 * np.concatenate([vals[keep], vals[keep]])

    mat = sp.csr_matrix((data, (rows, cols)), shape=(n, n), dtype=np.float32)
    Path(output).parent.mkdir(parents=True, exist_ok=True)
    sp.save_npz(output, mat)
    print(f"[oe_passthrough] {chrom}: {n} bins, {mat.nnz} nnz -> {output}")
    return 0


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--input-cool", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--chrom", default=None)
    args = ap.parse_args()
    sys.exit(main(args.input_cool, args.output))
