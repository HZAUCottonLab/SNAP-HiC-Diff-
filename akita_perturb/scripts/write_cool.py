#!/usr/bin/env python3
"""Write a dense symmetric matrix to a .cool file.

The receiving pipeline is count-based, so two things must be recorded on the
file rather than guessed downstream:

  * the storage type of the values (float64 log2(O/E) vs int64 counts),
  * whether the values are already O/E (ICE must be skipped) or raw counts
    that still need balancing.

A ``.cool`` attribute carries both facts. Akita predictions are stored as
float log2(O/E); reconstructed counts pass ``count_dtype=np.int64`` and
``value_type="counts"`` so that hictk accepts them.
"""
import numpy as np
import pandas as pd
import cooler


def write_cool(mat, chrom, chrom_offset, out_path, bin_size=4096, *,
               count_dtype=np.float64, value_type="log2_oe",
               balanced="already_oe"):
    """Persist one chromosome's matrix.

    Parameters
    ----------
    mat : (n, n) array
        Symmetric log2(O/E) by default. Integer contact counts are supported
        through ``count_dtype=np.int64`` so that reconstructed Akita maps and
        predicted O/E maps share one writer.
    chrom : str
    chrom_offset : int
        Genomic coordinate of bin 0.
    count_dtype : numpy dtype
        Storage type of the ``count`` column. hictk rejects float counts
        unless told otherwise, so reconstructed counts must be stored as
        int64.
    value_type : str
        Stamped as the file attribute of the same name. "log2_oe" means the
        values are O/E and ICE must be skipped; "counts" means the file is a
        raw integer matrix that still needs balancing.
    balanced : str
        Stamped as the ``balanced`` attribute.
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
    vals = mat[iu].astype(count_dtype)
    # Float predictions store the COMPLETE upper triangle, including exact
    # zeros and NaNs. Sparse absence otherwise conflates O/E=1 with no model
    # support. Count files retain the sparse, positive-only hictk contract.
    prediction = value_type == "log2_oe"
    if prediction and not np.issubdtype(np.dtype(count_dtype), np.floating):
        raise ValueError("log2_oe requires floating-point storage")
    if prediction:
        vals = np.where(np.isfinite(vals), vals, np.nan)
    keep = np.ones(vals.shape, dtype=bool) if prediction else np.isfinite(vals)
    pixels = pd.DataFrame({
        "bin1_id": iu[0][keep].astype(np.int64),
        "bin2_id": iu[1][keep].astype(np.int64),
        "count": vals[keep],
    })
    if not prediction:
        pixels = pixels[pixels["bin1_id"] != pixels["bin2_id"]]
    # A zero is not a contact, and hictk refuses one as an INPUT: ``hictk load``
    # aborts the whole job with "pixel validation failed: found a pixel of
    # value 0" (measured on every reconstructed benchmark matrix, whose last
    # bin carries a repaired single contact and whose other pixels in that row
    # round to zero at the reconstruction's 1/d baseline). Dropping them is
    # semantically identical -- cooler reads an absent cell as 0 -- and it is
    # the only form .cool has for "no contact".
    #
    if not prediction:
        pixels = pixels[pixels["count"] != 0]

    cooler.create_cooler(
        out_path,
        bins,
        pixels,
        dtypes={"count": count_dtype},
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
        h.attrs["value_type"] = value_type
        h.attrs["balanced"] = balanced
        h.attrs["genomic_offset"] = np.int64(chrom_offset)
        if prediction:
            h.attrs["prediction_support"] = "explicit_nan_complete_upper_v1"
    return out_path


def read_log2_cool(path):
    """Read a support-preserving prediction; refuse unaudited legacy maps."""
    import h5py
    with h5py.File(path, "r") as h:
        if (h.attrs.get("value_type") != "log2_oe" or
                h.attrs.get("prediction_support") != "explicit_nan_complete_upper_v1"):
            raise ValueError(f"{path}: prediction support missing; use audited legacy recovery")
    cool = cooler.Cooler(str(path))
    n = cool.shape[0]
    if cool.info["nnz"] != n * (n + 1) // 2:
        raise ValueError(f"{path}: incomplete prediction support storage")
    return cool.matrix(balance=False)[:]


def cool_attrs(path):
    import h5py
    c = cooler.Cooler(path)
    with h5py.File(path, "r") as h:
        attrs = {k: h.attrs[k] for k in h.attrs}
    return dict(c.info), attrs
