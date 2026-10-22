#!/usr/bin/env python3
"""Add a constant weight column of 1.0 to a .cool file.

Purpose
-------
Akita-predicted maps are log2(O/E): already normalised, no library size to
remove. Downstream code in this pipeline reads ``matrix(balance=True)`` in
several places. Giving the file a weight of exactly 1.0 makes that call the
identity map, so no consumer needs to change and no ratio gets normalised
twice.
"""
import argparse
import shutil
import sys

import cooler
import numpy as np
import pandas as pd


def add_unit_weight(path, name="weight"):
    clr = cooler.Cooler(path)
    bins = clr.bins()[:]
    bins[name] = np.float64(1.0)
    cooler.create_cooler(
        path + ".tmp", bins, clr.pixels()[:],
        dtypes={"count": np.float64},
        ordered=True, symmetric_upper=True,
    )
    shutil.move(path + ".tmp", path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cool", required=True)
    ap.add_argument("--name", default="weight")
    args = ap.parse_args()
    add_unit_weight(args.cool, args.name)
    return 0


if __name__ == "__main__":
    sys.exit(main())
