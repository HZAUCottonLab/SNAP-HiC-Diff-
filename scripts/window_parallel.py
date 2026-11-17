"""Use one BLAS thread per window worker, including under Snakemake."""
from contextlib import contextmanager

from joblib import parallel_config
from threadpoolctl import threadpool_limits


@contextmanager
def window_workers():
    # Snakemake sets BLAS environment variables to the rule's thread count.
    # Limiting only the submitter's environment is therefore insufficient.
    with threadpool_limits(limits=1), parallel_config(backend='loky', inner_max_num_threads=1):
        yield
