#!/usr/bin/env python3
"""Write a dense symmetric log2(O/E) matrix to a float .cool file.

The receiving pipeline is count-based, so two things must be recorded on the
file rather than guessed downstream:

  * values are FLOATS (``hictk load --count-as-float`` / cooler float64),
  * values are already log2(O/E), so ICE balancing must be skipped.

A ``.cool`` attribute carries both facts.
"""
import numpy as np
import pandas as pd
import cooler


def write_cool(mat, chrom, chrom_offset, out_path, bin_size=4096):
    """Persist one chromosome's matrix.

    Parameters
    ----------
    mat : (n, n) float array
        Symmetric log2(O/E). Zeros on the diagonal band are expected.
    chrom : str
    chrom_offset : int
        Genomic coordinate of bin 0.
    """
    n = mat.shape[0]
    # A .cool is a complete, self-consistent genome: chromosomes are laid out
    # from 0 and every bin is present. Bins therefore MUST start at 0 -- a file
    # whose first bin sits at a genomic offset has a chromosome length that
    # disagrees with its bin count, and hictk rejects it with
    # "expected N offsets, found M". The genomic offset is carried in the file
    # attributes and in the simulation sidecar, and is reapplied when results
    # are mapped back to the genome.
    bins = pd.DataFrame({
        "chrom": chrom,
        "start": np.arange(n) * bin_size,
        "end":   (np.arange(n) + 1) * bin_size,
    })
    bins["start"] = bins["start"].astype(np.int64)
    bins["end"] = bins["end"].astype(np.int64)

    # cooler wants the upper triangle only
    iu = np.triu_indices(n, 0)
    vals = mat[iu].astype(np.float64)
    keep = np.isfinite(vals)
    pixels = pd.DataFrame({
        "bin1_id": iu[0][keep].astype(np.int64),
        "bin2_id": iu[1][keep].astype(np.int64),
        "count": vals[keep],
    })
    pixels = pixels[pixels["bin1_id"] != pixels["bin2_id"]]

    cooler.create_cooler(
        out_path,
        bins,
        pixels,
        dtypes={"count": np.float64},
        ordered=True,
        symmetric_upper=True,
        assembly=chrom,
    )
    # cooler.create_cooler does not persist arbitrary metadata reliably in
    # 0.10.x, so stamp the provenance directly. Downstream reads these to
    # decide that ICE must be skipped and that values are log2(O/E).
    import h5py
    with h5py.File(out_path, "r+") as h:
        h.attrs["generated-by"] = "akita_perturb"
        h.attrs["value_type"] = "log2_oe"
        h.attrs["balanced"] = "already_oe"
        h.attrs["genomic_offset"] = np.int64(chrom_offset)
    return out_path


def cool_attrs(path):
    import h5py
    c = cooler.Cooler(path)
    with h5py.File(path, "r") as h:
        attrs = {k: h.attrs[k] for k in h.attrs}
    return dict(c.info), attrs
