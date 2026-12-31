"""Small synthetic contact matrices with known domain borders; no real data is used."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import subprocess
import sys

import pandas as pd
import pytest

from synthetic_maps import BORDERS, LOST, SIZES, write_cool

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))


@pytest.fixture(scope="session")
def raw_pair(tmp_path_factory):
    """A 4 Mb chromosome at 4 kb; B lost the borders at 1.6 and 2.9 Mb."""
    folder = tmp_path_factory.mktemp("raw")
    kept = [border for border in BORDERS if border not in LOST]
    return (write_cool(folder / "a.cool", SIZES, {"chr1": BORDERS}, seed=1),
            write_cool(folder / "b.cool", SIZES, {"chr1": kept}, seed=2))


@pytest.fixture(scope="session")
def prepared(raw_pair, tmp_path_factory):
    """The matched and balanced .mcool pair every adapter starts from."""
    from benchmark.cis_depth import prepare_pair
    out = tmp_path_factory.mktemp("prepared")
    prepare_pair(*raw_pair, out)
    return out


@pytest.fixture(scope="session")
def null_prepared(tmp_path_factory):
    """Two replicates without any difference: the external null pair of the CHESS thresholds."""
    from benchmark.cis_depth import prepare_pair
    folder = tmp_path_factory.mktemp("null")
    pair = [write_cool(folder / f"{seed}.cool", SIZES, {"chr1": BORDERS}, seed=seed) for seed in (21, 22)]
    prepare_pair(*pair, folder / "matched", resolutions=(4000, 20000))
    return folder / "matched"


@pytest.fixture(scope="session")
def snap_result(prepared, tmp_path_factory):
    """A real loci table: scripts/call_is_change_loci.py on ten-scale insulation of the synthetic pair."""
    from benchmark.adapters.is_tracks import distances
    from benchmark.runner import tool_environment
    folder, scales = tmp_path_factory.mktemp("snap"), distances()

    def track(label):
        wide = folder / f"{label}.insulation.tsv"
        subprocess.run(["cooltools", "insulation", f"{prepared}/{label}.mcool::resolutions/4000", *map(str, scales),
                        "-o", str(wide)], check=True, capture_output=True, env=tool_environment())
        table = pd.read_csv(wide, sep="\t")
        parts = [pd.DataFrame({"chrom": table["chrom"], "viewpoint": table["start"], "IS_distance": scale,
                               "IS": table[f"log2_insulation_score_{scale}"]}) for scale in scales]
        path = folder / f"sample_{label}.tsv"
        pd.concat(parts).to_csv(path, sep="\t", index=False, na_rep="NA")
        return path

    with ThreadPoolExecutor(2) as pool:
        tracks = dict(zip("AB", pool.map(track, "AB")))
    regions = folder / "regions.tsv"
    pd.DataFrame({"region_id": [1, 2], "chrom": "chr1", "region_start": [1_400_000, 2_700_000],
                  "region_end": [1_800_000, 3_100_000]}).to_csv(regions, sep="\t", index=False)
    loci = folder / "a_vs_b_is_change_loci.tsv"
    subprocess.run([
        sys.executable, str(REPO / "scripts" / "call_is_change_loci.py"), "--candidate-regions", str(regions),
        "--is-a", str(tracks["A"]), "--is-b", str(tracks["B"]),
        "--cool-a", f"{prepared}/A.mcool::resolutions/4000", "--cool-b", f"{prepared}/B.mcool::resolutions/4000",
        "--config", str(REPO / "config" / "config.yaml"), "--out-primary", str(loci),
        "--out-preliminary", str(folder / "preliminary.tsv"), "--out-masked", str(folder / "masked.bed"),
        "--log", str(folder / "log")], check=True, capture_output=True, text=True)
    return {"snap_loci": str(loci), "snap_is_a": str(tracks["A"]), "snap_is_b": str(tracks["B"])}


@pytest.fixture(scope="session")
def snap_result_v3(snap_result, prepared, tmp_path_factory):
    """The same pair through caller v3, with a null of round numbers instead of one fitted on this pair."""
    from dataclasses import asdict
    import json
    import numpy as np
    import ebmg_gls_caller as ebmg
    from knn_background import SAMPLE_UNIT_COLUMNS, sha256
    folder, inputs = tmp_path_factory.mktemp("snap_v3"), Path(snap_result["snap_loci"]).parent
    distance = np.abs(np.subtract.outer(range(len(ebmg.SCALES)), range(len(ebmg.SCALES))))
    flat = (0.05,) * (ebmg.N_STRATA + 1)
    params = ebmg.NullParams((), flat, (flat,) * len(ebmg.SCALES), tuple(map(tuple, (0.8 ** distance).tolist())),
                             0.5, 0.0, "meltron", 5.0, 2.0)
    (folder / "null.json").write_text(json.dumps({
        "schema": ebmg.SCHEMA, "schema_version": ebmg.SCHEMA_VERSION, "pool_role": "tuning",
        "code_sha256": sha256(ebmg.__file__), "constants": ebmg.locked_constants(), "params": asdict(params),
        "exclusion_units": ["T"], "sample_ids": ["T_1", "T_2"], "warnings": []}))
    pd.DataFrame([(name, name[0], "x", "Hi-C", "1", "NA") for name in ("T_1", "T_2", "Q_a", "Q_b")],
                 columns=SAMPLE_UNIT_COLUMNS).to_csv(folder / "units.tsv", sep="\t", index=False)
    pd.DataFrame({"chrom": "chr1", "start": [1_400_000], "end": [1_800_000], "meltron_best_score": [20.0]}).to_csv(
        folder / "meltron.tsv", sep="\t", index=False)
    loci = folder / "a_vs_b_is_change_loci.tsv"
    subprocess.run([
        sys.executable, str(REPO / "scripts" / "call_is_change_loci.py"), "--candidate-regions", str(inputs / "regions.tsv"),
        "--is-a", snap_result["snap_is_a"], "--is-b", snap_result["snap_is_b"],
        "--cool-a", f"{prepared}/A.mcool::resolutions/4000", "--cool-b", f"{prepared}/B.mcool::resolutions/4000",
        "--config", str(REPO / "config" / "config.yaml"), "--out-primary", str(loci),
        "--out-preliminary", str(folder / "preliminary.tsv"), "--out-masked", str(folder / "masked.bed"),
        "--log", str(folder / "log"), "--caller-mode", ebmg.CALLER_V3, "--null-params-json", str(folder / "null.json"),
        "--meltron-tables", str(folder / "meltron.tsv"), "--samples", "Q_a", "Q_b",
        "--sample-units", str(folder / "units.tsv")], check=True, capture_output=True, text=True)
    return {**snap_result, "snap_loci": str(loci)}
