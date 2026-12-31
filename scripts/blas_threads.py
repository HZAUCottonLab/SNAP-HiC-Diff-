"""Optional limit of one BLAS/OpenMP thread per process: `parallel.single_thread_blas`, off by default.

Snakemake sets these variables to the thread count of the rule, whatever the calling shell exported. A
prefix of the command itself runs after that, so it is the place where a limit takes effect.
"""
VARIABLES = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "GOTO_NUM_THREADS", "MKL_NUM_THREADS",
             "VECLIB_MAXIMUM_THREADS", "NUMEXPR_NUM_THREADS")


def command_prefix(config):
    """Text for `shell.prefix`, or None when the option is off."""
    value = config.get("parallel", {}).get("single_thread_blas", False)
    if not isinstance(value, bool):
        raise ValueError(f"parallel.single_thread_blas must be true or false; got {value!r}")
    # A prefix replaces the strict mode that Snakemake gives bash, so it has to repeat it.
    return f"set -euo pipefail; export {' '.join(f'{name}=1' for name in VARIABLES)}; " if value else None
