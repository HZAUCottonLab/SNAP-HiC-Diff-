"""Choice of the insulation-score backend, and protection against mixing the results of two backends.

`meltron.cworld_is.backend` is `reference` (CWorld's Perl, the default) or `banded`
(scripts/compute_is_banded.py). Contract: docs/perf-accel/contract_is_v1.md.
"""
from pathlib import Path

from cworld_is_config import ConfigError

BACKENDS = ("reference", "banded")
RECORD_SUFFIX = ".backend.json"
MANIFEST_SUFFIX = ".is_manifest.tsv"


class MixedBackendError(ConfigError):
    pass


def parse_backend(config):
    """A missing key means `reference`; every other unknown value is an error."""
    value = config["meltron"]["cworld_is"].get("backend", "reference")
    if not isinstance(value, str) or value not in BACKENDS:
        raise ConfigError(f"meltron.cworld_is.backend must be one of {', '.join(BACKENDS)}; got {value!r}")
    return value


def check_output_root(outdir, backend):
    """Refuse an output folder with insulation results of the other backend.

    Snakemake with `--rerun-triggers mtime` would keep those files without a word.
    """
    root = Path(outdir)
    folder = root / "cworld_insulation"
    records = {str(p)[:-len(RECORD_SUFFIX)] for p in folder.glob("*/*" + RECORD_SUFFIX)}
    if backend == "reference":
        found = sorted(prefix + RECORD_SUFFIX for prefix in records)
    else:
        found = sorted(str(p) for p in folder.glob("*/*" + MANIFEST_SUFFIX)
                       if str(p)[:-len(MANIFEST_SUFFIX)] not in records)
        recorded_samples = {Path(prefix).parent.name for prefix in records}
        found += sorted(str(p) for p in root.glob("IS/*/*_IS.tsv") if p.parent.name not in recorded_samples)
    if found:
        what = "results of the banded backend" if backend == "reference" else "results without a banded record"
        raise MixedBackendError(
            f"meltron.cworld_is.backend is {backend}, but {root} already holds {what} "
            f"({len(found)} files, first {found[0]}). Use a new output folder.")
