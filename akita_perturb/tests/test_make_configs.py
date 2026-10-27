"""The three artifacts a Snakemake run needs, generated from the sample index.

``batch_simulate`` (Task 2) returns one row per written count matrix; a locus
whose perturbation could not be applied appears NOT AT ALL, so the index -- not
the requested class list -- is the source of truth for which comparisons exist.
These tests pin the contract the later tasks consume:

* every pair names samples that are actually in the manifest (a pair pointing at
  a skipped locus would make Snakemake demand a file nothing can produce);
* a locus with a single arm produces no pair at all (half a comparison is not a
  comparison);
* the config passes the Snakefile's own parse-time validators -- the five KNN
  background presets at exactly the active resolution and nothing else, and a
  ``tad.resolutions`` trio the converter can actually produce;
* ``n_frac`` survives into the manifest so Task 7 can exclude centromeric loci
  without re-reading the FASTA.
"""
import os
import sys

import pandas as pd
import pytest
import yaml

from akita_perturb.scripts.make_bench_configs import write_bench_artifacts

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.join(REPO, "scripts"))

from cworld_is_config import parse_cworld_is_settings  # noqa: E402
from is_change_config import parse_is_change_settings  # noqa: E402
from tad_config import parse_tad_settings  # noqa: E402
from window_scale_config import build_window_scales  # noqa: E402


def _row(locus_id, perturbation, arm, n_frac=0.0):
    return {
        "locus_id": locus_id,
        "perturbation": perturbation,
        "arm": arm,
        "cool_uri": f"/x/{locus_id}__{perturbation}__{arm}.cool",
        "sample_id": f"{locus_id}__{perturbation}__{arm}",
        "n_frac": n_frac,
    }


def _index(*rows):
    return pd.DataFrame(list(rows))


def _pairs(out):
    with open(out["pairs"]) as f:
        return yaml.safe_load(f)["comparisons"]


def _manifest(out):
    return pd.read_csv(out["manifest"], sep="\t")


def _config(out):
    with open(out["config"]) as f:
        return yaml.safe_load(f)


def test_pair_names_match_manifest(tmp_path):
    """The brief's test: both arms of a pair must exist as manifest samples."""
    idx = _index(_row("L00000", "ctcf_insert", "ctrl"),
                 _row("L00000", "ctcf_insert", "pert"))
    out = write_bench_artifacts(idx, str(tmp_path))
    pairs = _pairs(out)
    samples = set(_manifest(out)["sample_id"])
    assert len(pairs) == 1
    assert pairs[0]["sample_a"] in samples and pairs[0]["sample_b"] in samples
    assert pairs[0]["sample_a"].endswith("_ctrl")


def test_index_without_sample_id_is_rejected(tmp_path):
    """Naming comes from the index; it is never re-derived here.

    A synthesised name would let the manifest and the pairs disagree the moment
    Task 2 changed its convention, and the disagreement only shows up as a
    missing input hours into a run.
    """
    idx = pd.DataFrame([
        {"locus_id": "L00000", "perturbation": "ctcf_insert", "arm": "ctrl",
         "cool_uri": "/x/a.cool", "n_frac": 0.0},
        {"locus_id": "L00000", "perturbation": "ctcf_insert", "arm": "pert",
         "cool_uri": "/x/b.cool", "n_frac": 0.0},
    ])
    with pytest.raises(ValueError, match="sample_id"):
        write_bench_artifacts(idx, str(tmp_path))


def test_pairs_use_the_index_sample_id_verbatim(tmp_path):
    """A non-canonical sample_id must reach the pair unchanged (I1)."""
    idx = pd.DataFrame([
        {"locus_id": "L00000", "perturbation": "ctcf_insert", "arm": "ctrl",
         "cool_uri": "/x/a.cool", "sample_id": "SAMPLE_A_CTRL", "n_frac": 0.0},
        {"locus_id": "L00000", "perturbation": "ctcf_insert", "arm": "pert",
         "cool_uri": "/x/b.cool", "sample_id": "SAMPLE_B_PERT", "n_frac": 0.0},
    ])
    out = write_bench_artifacts(idx, str(tmp_path))
    pairs = _pairs(out)
    samples = set(_manifest(out)["sample_id"])
    assert len(pairs) == 1
    assert pairs[0]["sample_a"] == "SAMPLE_A_CTRL"
    assert pairs[0]["sample_b"] == "SAMPLE_B_PERT"
    assert pairs[0]["sample_a"] in samples and pairs[0]["sample_b"] in samples


def test_null_n_frac_is_rejected(tmp_path):
    """A blank n_frac would silently reinstate the centromeric loci (I3)."""
    idx = _index(_row("L00000", "ctcf_insert", "ctrl", n_frac=0.0),
                 _row("L00000", "ctcf_insert", "pert", n_frac=float("nan")))
    with pytest.raises(ValueError, match="n_frac"):
        write_bench_artifacts(idx, str(tmp_path))


def test_missing_n_frac_column_is_rejected(tmp_path):
    """No column at all is the same failure as a null, and harder to notice."""
    idx = pd.DataFrame([
        {"locus_id": "L00000", "perturbation": "ctcf_insert", "arm": "ctrl",
         "cool_uri": "/x/a.cool", "sample_id": "L00000__ctcf_insert__ctrl"},
        {"locus_id": "L00000", "perturbation": "ctcf_insert", "arm": "pert",
         "cool_uri": "/x/b.cool", "sample_id": "L00000__ctcf_insert__pert"},
    ])
    with pytest.raises(ValueError, match="n_frac"):
        write_bench_artifacts(idx, str(tmp_path))


def test_single_arm_locus_produces_no_pair(tmp_path):
    """A class skipped for one locus leaves one arm; that is not a comparison.

    Nothing may reference it, because the missing sample would be an
    unproducible input in the DAG.
    """
    idx = _index(_row("L00000", "ctcf_insert", "ctrl"),
                 _row("L00000", "ctcf_insert", "pert"),
                 _row("L00001", "ctcf_delete", "ctrl"))
    out = write_bench_artifacts(idx, str(tmp_path))
    pairs = _pairs(out)
    assert [p["name"] for p in pairs] == ["L00000__ctcf_insert__ctrl_vs_pert"]
    assert all("L00001" not in p["sample_a"] for p in pairs)


def test_one_pair_per_locus_and_class(tmp_path):
    """Multiple classes over several loci must not cross-pair."""
    idx = _index(
        _row("L00000", "identity", "ctrl"), _row("L00000", "identity", "pert"),
        _row("L00000", "random_insert", "ctrl"),
        _row("L00000", "random_insert", "pert"),
        _row("L00001", "identity", "ctrl"), _row("L00001", "identity", "pert"),
    )
    out = write_bench_artifacts(idx, str(tmp_path))
    names = sorted(p["name"] for p in _pairs(out))
    assert names == [
        "L00000__identity__ctrl_vs_pert",
        "L00000__random_insert__ctrl_vs_pert",
        "L00001__identity__ctrl_vs_pert",
    ]


def test_identity_and_random_insert_pairs_are_emitted(tmp_path):
    """Both are deliberate: identity is the false-positive control and
    random_insert feeds the null-edit background. Neither may be filtered."""
    idx = _index(_row("L00000", "identity", "ctrl"),
                 _row("L00000", "identity", "pert"),
                 _row("L00000", "random_insert", "ctrl"),
                 _row("L00000", "random_insert", "pert"))
    out = write_bench_artifacts(idx, str(tmp_path))
    classes = {p["sample_a"].split("__")[1] for p in _pairs(out)}
    assert classes == {"identity", "random_insert"}


def test_n_frac_is_carried_into_the_manifest(tmp_path):
    """Task 7 excludes centromeric loci; the manifest has to carry the value."""
    idx = _index(_row("L00000", "ctcf_insert", "ctrl", n_frac=0.0),
                 _row("L00000", "ctcf_insert", "pert", n_frac=0.0),
                 _row("L00150", "ctcf_insert", "ctrl", n_frac=1.0),
                 _row("L00150", "ctcf_insert", "pert", n_frac=1.0))
    out = write_bench_artifacts(idx, str(tmp_path))
    manifest = _manifest(out)
    assert "n_frac" in manifest.columns
    by_sample = dict(zip(manifest["sample_id"], manifest["n_frac"]))
    assert by_sample["L00150__ctcf_insert__ctrl"] == pytest.approx(1.0)
    assert by_sample["L00000__ctcf_insert__ctrl"] == pytest.approx(0.0)


def test_manifest_declares_counts(tmp_path):
    """Task 2 wrote integer counts; ``log2_oe`` would switch ICE off."""
    idx = _index(_row("L00000", "ctcf_insert", "ctrl"),
                 _row("L00000", "ctcf_insert", "pert"))
    manifest = _manifest(write_bench_artifacts(idx, str(tmp_path)))
    assert set(manifest["value_type"]) == {"counts"}
    assert set(manifest["assembly"]) == {"hg38"}
    required = {"sample_id", "cool_uri", "n_frac", "arm", "perturbation"}
    assert required.issubset(manifest.columns)


def test_in_repo_cool_uri_is_portable(tmp_path):
    """A committed manifest must not name this worktree.

    Snakemake opens ``cool_uri`` from the repo root, so a repo-relative path
    resolves the same and keeps working after the branch merges and this
    worktree is deleted.
    """
    in_repo = os.path.join(REPO, "akita_perturb", "results", "bench", "a.cool")
    idx = pd.DataFrame([
        {"locus_id": "L00000", "perturbation": "ctcf_insert", "arm": "ctrl",
         "cool_uri": in_repo, "sample_id": "L00000__ctcf_insert__ctrl",
         "n_frac": 0.0},
        {"locus_id": "L00000", "perturbation": "ctcf_insert", "arm": "pert",
         "cool_uri": "/elsewhere/b.cool", "sample_id": "L00000__ctcf_insert__pert",
         "n_frac": 0.0},
    ])
    manifest = _manifest(write_bench_artifacts(idx, str(tmp_path)))
    by_sample = dict(zip(manifest["sample_id"], manifest["cool_uri"]))
    assert by_sample["L00000__ctcf_insert__ctrl"] == \
        "akita_perturb/results/bench/a.cool"
    assert by_sample["L00000__ctcf_insert__pert"] == "/elsewhere/b.cool"


def test_config_has_exactly_the_five_presets_at_4096(tmp_path):
    """``build_window_scales`` raises on a missing OR an unused preset.

    A preset left at 4000 is dropped silently (resolution mismatch), so this
    also guards against the base config's real-Hi-C pool leaking through.
    """
    idx = _index(_row("L00000", "ctcf_insert", "ctrl"),
                 _row("L00000", "ctcf_insert", "pert"))
    out = write_bench_artifacts(idx, str(tmp_path))
    config = _config(out)
    presets = config["knn_empirical_pvalue"]["background_presets"]
    assert len(presets) == 5
    assert [p["window_bins"] for p in presets] == [25, 50, 75, 100, 125]
    assert [p["step_bins"] for p in presets] == [5, 10, 15, 20, 25]
    assert {p["resolution_bp"] for p in presets} == {4096}
    # The real validator, not a reimplementation of it:
    scales = build_window_scales(config)
    assert sorted(scales) == ["w100", "w125", "w25", "w50", "w75"]


def test_presets_point_at_the_build_background_output_dir(tmp_path):
    """A wrong directory validates fine and only fails when the KNN rule runs.

    Task 6 writes ``background_w{NN}.tsv`` under
    ``akita_perturb/results/background`` (build_background.py's --out-dir
    default), so that is the only place the presets may point.
    """
    idx = _index(_row("L00000", "ctcf_insert", "ctrl"),
                 _row("L00000", "ctcf_insert", "pert"))
    config = _config(write_bench_artifacts(idx, str(tmp_path)))
    for preset in config["knn_empirical_pvalue"]["background_presets"]:
        expected = os.path.join(str(tmp_path), "results", "background",
                                f"background_w{preset['window_bins']}.tsv")
        assert preset["file"] == expected


def test_tad_resolutions_is_a_subset_of_convert_resolutions(tmp_path):
    """Parse-time contract: the TAD trio must be three distinct ints the
    converter produces, or ``parse_tad_settings`` raises TadConfigError."""
    idx = _index(_row("L00000", "ctcf_insert", "ctrl"),
                 _row("L00000", "ctcf_insert", "pert"))
    config = _config(write_bench_artifacts(idx, str(tmp_path)))
    assert config["tad"]["resolutions"] == [4096, 8192, 20480]
    assert set(config["tad"]["resolutions"]).issubset(config["convert"]["resolutions"])
    tad = parse_tad_settings(config)  # raises if the contract is broken
    assert tad.resolutions == (4096, 8192, 20480)
    assert 4096 in {int(k) for k in tad.d["resolution_overrides"]}


def test_meltron_and_is_change_rescaled_to_4096(tmp_path):
    """R17: the whole IS chain moves to 4096, and both validators accept it.

    At the 4000 bp defaults ``parse_cworld_is_settings`` raises: 32,000 % 4096
    is 3808, and the same divisibility applies to
    ``is_change.spatial_cluster_tolerance_bp``. Rescaling in BIN terms keeps
    the chain's shape (8/15/23/30/38/45/53/60/68/75 bins) and makes it legal.
    """
    idx = _index(_row("L00000", "ctcf_insert", "ctrl"),
                 _row("L00000", "ctcf_insert", "pert"))
    config = _config(write_bench_artifacts(idx, str(tmp_path)))

    assert config["meltron"]["cworld_is"]["source_resolution_bp"] == 4096
    assert config["meltron"]["cworld_is"]["is_distances_bp"] == [
        32768, 61440, 94208, 122880, 155648,
        184320, 217088, 245760, 278528, 307200]

    cworld = parse_cworld_is_settings(config)   # raises on any indivisible value
    is_change = parse_is_change_settings(config, cworld)
    assert is_change.resolution_bp == 4096
    assert is_change.scales_bp == tuple(config["meltron"]["cworld_is"]["is_distances_bp"])
    assert [v for band in is_change.scale_bands.values() for v in band] == \
        list(is_change.scales_bp)


def test_rescaled_is_distances_keep_their_bin_counts(tmp_path):
    """The rescale is a rename in bins, not a change of scale set.

    Each new distance is a whole number of 4096 bp bins and equals the original
    4000 bp distance rounded to the nearest bin.
    """
    idx = _index(_row("L00000", "ctcf_insert", "ctrl"),
                 _row("L00000", "ctcf_insert", "pert"))
    config = _config(write_bench_artifacts(idx, str(tmp_path)))
    distances = config["meltron"]["cworld_is"]["is_distances_bp"]
    original = [32000, 60000, 92000, 120000, 152000,
                180000, 212000, 240000, 272000, 300000]
    assert len(distances) == 10
    for new, old in zip(distances, original):
        assert new % 4096 == 0 and new % 2 == 0
        assert new // 4096 == round(old / 4000), (new, old)
        assert abs(new - old) / old < 0.03


def test_config_pilot_settings(tmp_path):
    """The knob values the brief fixes verbatim."""
    idx = _index(_row("L00000", "ctcf_insert", "ctrl"),
                 _row("L00000", "ctcf_insert", "pert"))
    config = _config(write_bench_artifacts(idx, str(tmp_path)))
    assert config["resolution"] == 4096
    assert config["parallel"]["threads_per_job"] == 4
    assert config["knn_empirical_pvalue"]["n_jobs"] == 1
    assert config["convert"]["resolutions"] == [4096, 8192, 20480, 102400]


def test_convert_resolutions_are_integer_multiples_of_the_base(tmp_path):
    """cooler zoomify coarsens the 4096 base and refuses an unreachable level.

    Measured failure at the 4000-era values:
    ``ValueError: Resolution 20000 cannot be derived from the base
    resolutions: {np.int64(4096)}`` -- the whole run died in its first job
    (convert_single_cool) before a single window was compared.
    """
    idx = _index(_row("L00000", "ctcf_insert", "ctrl"),
                 _row("L00000", "ctcf_insert", "pert"))
    config = _config(write_bench_artifacts(idx, str(tmp_path)))

    base = config["resolution"]
    for resolution in config["convert"]["resolutions"]:
        assert resolution % base == 0, (resolution, base)


def test_config_manifest_and_pairs_are_what_was_written(tmp_path):
    """The config must point back at the artifacts next to it."""
    idx = _index(_row("L00000", "ctcf_insert", "ctrl"),
                 _row("L00000", "ctcf_insert", "pert"))
    out = write_bench_artifacts(idx, str(tmp_path))
    config = _config(out)
    assert config["manifest"] == out["manifest"]
    assert config["window_compare"]["pairs_file"] == out["pairs"]
    # tmp_path is outside the repo, so the paths stay absolute there.
    assert config["outdir"] == os.path.join(str(tmp_path), "runs")


def test_in_repo_artifacts_are_spelled_repo_relative(tmp_path):
    """A config committed under ``akita_perturb/`` must not encode the checkout.

    Snakemake resolves relative paths from the repo root, and this branch was
    generated in a git worktree whose path disappears on merge -- an absolute
    path there is a config that breaks the next checkout.
    """
    from akita_perturb.scripts import make_bench_configs as M

    assert M._config_path(os.path.join(REPO, "akita_perturb", "manifest_bench.tsv")) \
        == "akita_perturb/manifest_bench.tsv"
    assert M._config_path(os.path.join(REPO, "akita_perturb", "runs")) \
        == "akita_perturb/runs"
    # Outside the repo there is nothing portable to fall back to.
    assert M._config_path(str(tmp_path / "x.tsv")) == str(tmp_path / "x.tsv")


def test_relative_input_paths_resolve_against_repo_root(tmp_path, monkeypatch):
    """A relative cool_uri means "from the repo root", not "from my shell".

    The generator may be run from anywhere; the config it writes is only ever
    read by Snakemake from the repo root. Resolving against the cwd makes the
    same call emit different output in different terminals.
    """
    from akita_perturb.scripts import make_bench_configs as M

    monkeypatch.chdir(tmp_path)          # a completely unrelated directory
    rel = "akita_perturb/results/bench/a.cool"
    assert M._config_path(rel) == rel    # resolved via REPO, so unchanged
    idx = pd.DataFrame([
        {"locus_id": "L00000", "perturbation": "ctcf_insert", "arm": "ctrl",
         "cool_uri": rel, "sample_id": "L00000__ctcf_insert__ctrl", "n_frac": 0.0},
        {"locus_id": "L00000", "perturbation": "ctcf_insert", "arm": "pert",
         "cool_uri": rel, "sample_id": "L00000__ctcf_insert__pert", "n_frac": 0.0},
    ])
    manifest = _manifest(write_bench_artifacts(idx, str(tmp_path / "out")))
    assert set(manifest["cool_uri"]) == {rel}


def test_artifacts_are_reproducible(tmp_path):
    """A rerun must not append to the pairs file or reorder anything."""
    idx = _index(_row("L00000", "ctcf_insert", "ctrl"),
                 _row("L00000", "ctcf_insert", "pert"),
                 _row("L00001", "identity", "ctrl"),
                 _row("L00001", "identity", "pert"))
    first = write_bench_artifacts(idx, str(tmp_path))
    second = write_bench_artifacts(idx, str(tmp_path))
    assert _pairs(first) == _pairs(second)
    assert _manifest(first).equals(_manifest(second))
