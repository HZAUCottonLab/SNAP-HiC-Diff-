"""Freeze and compare small scientific tables for the known comparison."""
from pathlib import Path
import shutil
import numpy as np
import pandas as pd


def compare_numeric_tables(reference, result):
    old, new = pd.read_csv(reference, sep="\t"), pd.read_csv(result, sep="\t")
    if list(old.columns) != list(new.columns) or len(old) != len(new):
        raise ValueError(f"regression table shape: {result}")
    for column in old.columns:
        if pd.api.types.is_numeric_dtype(old[column]) and pd.api.types.is_numeric_dtype(new[column]):
            if not np.allclose(old[column].to_numpy(float), new[column].to_numpy(float), rtol=1e-10, atol=1e-12, equal_nan=True):
                raise ValueError(f"regression numeric values: {result}: {column}")
        elif old[column].fillna("").astype(str).tolist() != new[column].fillna("").astype(str).tolist():
            raise ValueError(f"regression classification/identity: {result}: {column}")


def freeze_reference(run, root):
    destination = Path(run) / "regression/H1398_vs_L134/original"
    if destination.exists():
        return
    source = Path(root) / "multiscale/r4000/H1398_vs_L134/is_change"
    for suffix in ["_is_change_loci.tsv", "_is_change_loci.boundary_annotated.tsv", "_is_change_loci_preliminary.boundary_annotated.tsv"]:
        path = source / ("H1398_vs_L134" + suffix)
        if path.is_file():
            destination.mkdir(parents=True, exist_ok=True)
            shutil.copy2(path, destination / path.name)


def check_reference(run, root):
    destination = Path(run) / "regression/H1398_vs_L134/original"
    files = list(destination.glob("*.tsv"))
    if not files:
        raise ValueError("missing frozen H1398_vs_L134 regression reference")
    source = Path(root) / "multiscale/r4000/H1398_vs_L134/is_change"
    for path in files:
        compare_numeric_tables(path, source / path.name)
