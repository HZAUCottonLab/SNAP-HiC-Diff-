"""Test each domain on its own with the unmodified function of diffdomain_py3.

``dvsd multiple`` loses the results of all domains when one of them raises. In
``normDiffbyMeanSD`` (utils.py) np.max is taken over a diagonal without any finite value, which
happens when A has no contact at one distance of the domain. Only this error is caught here and
the domain is marked; any other error still ends the run. The test itself is unchanged.

Usage: diffdomain_isolate.py A.mcool B.mcool domains.bed output.tsv resolution hicnorm min_nbin f ncore
"""
from functools import partial
from multiprocessing import Pool
import sys
import traceback

import numpy as np
import pandas as pd

EMPTY_MESSAGE = "zero-size array to reduction operation maximum which has no identity"
EMPTY_STATUS = "empty_subdiagonal_error"


def run_one(domain, test, **options):
    """The seven upstream columns and a status."""
    chrom, start, end = domain
    try:
        row = test(chrn=chrom, start=start, end=end, **options)
    except ValueError as error:
        inside = any(frame.name == "normDiffbyMeanSD" for frame in traceback.extract_tb(error.__traceback__))
        if str(error) != EMPTY_MESSAGE or not inside:
            raise
        return [chrom, start, end, f"{chrom}:{start}-{end}", np.nan, np.nan, np.nan, EMPTY_STATUS]
    return [*row, "no_pvalue" if pd.isna(row[5]) else "ok"]


def main(a, b, bed, output, resolution, hicnorm, min_nbin, f, ncore):
    from diffdomain_py3.utils import comp2domins_by_twtest
    domains = list(pd.read_csv(bed, sep="\t", dtype={"chrom": str}).itertuples(index=False, name=None))
    job = partial(run_one, test=comp2domins_by_twtest, reso=int(resolution), hicnorm=hicnorm, fhic0=a, fhic1=b,
                  min_nbin=int(min_nbin), f=float(f))
    rows = [job(domains[0])]  # create the helper matrices before workers read them and keep this result
    if len(domains) > 1:
        with Pool(min(int(ncore), len(domains) - 1)) as pool:
            rows.extend(pool.map(job, domains[1:]))
    pd.DataFrame(rows).to_csv(output, sep="\t", index=False, header=False)


if __name__ == "__main__":
    main(*sys.argv[1:])
