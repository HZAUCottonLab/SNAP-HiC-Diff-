"""The benchmark contract as data. No module of the harness keeps its own copy of a locked value."""
from functools import lru_cache
from pathlib import Path

import yaml

REPO = Path(__file__).resolve().parents[2]
CONTRACT_PATH = REPO / "docs" / "benchmark" / "benchmark_contract.yaml"
SAMPLE_UNITS_PATH = REPO / "config" / "benchmark_sample_units.tsv"
SUPPORTED_VERSION = "1.3.0"


@lru_cache(maxsize=1)
def load_contract():
    contract = yaml.safe_load(CONTRACT_PATH.read_text())
    version = contract["contract"]["version"]
    if version != SUPPORTED_VERSION:
        raise ValueError(f"harness implements contract {SUPPORTED_VERSION}, found {version}")
    return contract
