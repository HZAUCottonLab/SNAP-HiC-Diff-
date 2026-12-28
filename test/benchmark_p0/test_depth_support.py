"""Cis depth matching of one sample and the depth and support guardrails of the KNN background."""
import json
from pathlib import Path
import shutil
import sys

import cooler
import h5py
import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import knn_background as kb
import thin_cool
from benchmark.cis_depth import cis_contacts

SIZES = {"chr1": 240_000, "chr2": 160_000, "chr3": 80_000}
BIN = 4000


# ── synthetic matrices ───────────────────────────────────────────────────────

def genome_pixels(total=1_000_000, trans=True):
    """Every cis pixel of three small chromosomes, plus trans pixels when asked."""
    bins = cooler.binnify(pd.Series(SIZES), BIN)
    chrom = bins["chrom"].astype(str).to_numpy()
    i, j = np.triu_indices(len(bins))
    cis = chrom[i] == chrom[j]
    expected = np.where(cis, 1 / (1 + j - i), 0.0)
    count = np.random.default_rng(5).multinomial(total, expected / expected.sum())
    if trans:
        count = np.where(cis, count, 7)
    keep = count > 0
    return bins, pd.DataFrame({"bin1_id": i[keep], "bin2_id": j[keep], "count": count[keep]})


def write_genome(path, **options):
    bins, pixels = genome_pixels(**options)
    cooler.create_cooler(str(path), bins, pixels, dtypes={"count": "int32"}, ordered=True)
    return path


def split_by_chromosome(genome, folder):
    clr, paths = cooler.Cooler(str(genome)), []
    folder.mkdir()
    for chrom in clr.chromnames:
        first, last = clr.extent(chrom)
        pixels = clr.pixels()[:]
        pixels = pixels[(pixels["bin1_id"] >= first) & (pixels["bin2_id"] < last) & (pixels["bin1_id"] < last)]
        pixels = pixels.assign(bin1_id=pixels["bin1_id"] - first, bin2_id=pixels["bin2_id"] - first)
        bins = cooler.binnify(pd.Series({chrom: SIZES[chrom]}), BIN)
        paths.append(folder / f"S__{chrom}.raw.cool")
        cooler.create_cooler(str(paths[-1]), bins, pixels, dtypes={"count": "int32"}, ordered=True)
    return paths


def write_weights(path, missing=0, converged=True):
    with h5py.File(path, "r+") as handle:
        weights = np.ones(handle["bins/start"].shape[0])
        weights[:missing] = np.nan
        handle["bins"].create_dataset("weight", data=weights)
        handle["bins/weight"].attrs["converged"] = converged


def fake_balance(missing=0, converged=True):
    return lambda path, threads, tmpdir: write_weights(path, missing, converged)


def pixels_of(path):
    return cooler.Cooler(str(path)).pixels()[:]


def raw_output(out, sample, chrom):
    return out / "raw" / sample / f"{sample}__{chrom}.raw.cool"


def files_under(folder):
    return sorted(str(p.relative_to(folder)) for p in folder.rglob("*") if p.is_file()) if folder.exists() else []


@pytest.fixture
def genome(tmp_path):
    return write_genome(tmp_path / "genome.cool")


@pytest.fixture
def balanced(monkeypatch):
    monkeypatch.setattr(thin_cool, "run_balance", fake_balance())


def thin(genome, out, sample="S", target=300_000, seed=7, **options):
    inputs = genome if isinstance(genome, list) else [genome]
    return thin_cool.thin_sample(sample, inputs, target, seed, out, **options)


# ── S7: thinning ─────────────────────────────────────────────────────────────

def test_seed_is_the_documented_hash():
    import hashlib
    digest = hashlib.sha256(b"snap-thin-v1|L211_rep1|300000000|20261228|HC04_A01").digest()
    expected = [int.from_bytes(digest[i:i + 4], "little") for i in range(0, 32, 4)]
    assert thin_cool.chrom_seed("L211_rep1", 300_000_000, 20261228, "HC04_A01") == expected


def test_depth_counts_cis_pixels_only(genome):
    depth = thin_cool.genome_depth([genome])
    assert depth["cis"] == 1_000_000 == cis_contacts(genome)
    assert cooler.Cooler(str(genome)).info["sum"] > depth["cis"]
    pixels = pixels_of(genome)
    chrom = cooler.Cooler(str(genome)).bins()[:]["chrom"].astype(str).to_numpy()
    cis = chrom[pixels["bin1_id"]] == chrom[pixels["bin2_id"]]
    far = pixels["bin2_id"] - pixels["bin1_id"] >= 2
    assert depth["effective"] == pixels.loc[cis & far, "count"].sum()
    assert sum(entry["cis"] for entry in depth["by_chrom"].values()) == depth["cis"]


def test_thinned_depth_counts_and_record(genome, tmp_path, balanced):
    record = thin(genome, tmp_path / "out")
    assert record == json.loads((tmp_path / "out/depth/S.depth.json").read_text())
    assert record["probability"] == pytest.approx(0.3) and record["cis_before"] == 1_000_000
    assert abs(record["cis_contacts"] / 300_000 - 1) <= 0.01
    assert record["relative_error"] == pytest.approx(record["cis_contacts"] / 300_000 - 1)
    assert record["target_cis"] == 300_000 and record["seed"] == 7 and record["is_merged"] is False
    assert record["evaluable_mb"] == pytest.approx(0.48)
    assert record["cis_per_mb"] == pytest.approx(record["cis_contacts"] / 0.48)
    assert 0 < record["effective_fraction"] < 1
    assert record["effective_cis_contacts"] == thin_cool.genome_depth(
        [raw_output(tmp_path / "out", "S", c) for c in SIZES])["effective"]
    offset = 0
    before = pixels_of(genome).set_index(["bin1_id", "bin2_id"])["count"]
    for chrom, size in SIZES.items():
        after = pixels_of(raw_output(tmp_path / "out", "S", chrom))
        assert (after["count"] > 0).all() and after["count"].dtype == "int32"
        assert after["bin2_id"].max() < size // BIN          # own coordinates, not genome-wide ones
        original = before.loc[list(zip(after["bin1_id"] + offset, after["bin2_id"] + offset))]
        assert (after["count"].to_numpy() <= original.to_numpy()).all()
        assert (tmp_path / f"out/balanced/S/S__{chrom}_iced.cool").is_file()
        offset += size // BIN
    assert not list((tmp_path / "out").glob(".thin*"))


def test_genome_and_per_chromosome_inputs_give_identical_pixels(genome, tmp_path, balanced):
    files = split_by_chromosome(genome, tmp_path / "split")
    one = thin(genome, tmp_path / "one", expected_chroms=list(SIZES))
    many = thin(files[::-1], tmp_path / "many", expected_chroms=list(SIZES))
    assert one["probability"] == many["probability"]
    for chrom in SIZES:
        pd.testing.assert_frame_equal(*(pixels_of(raw_output(tmp_path / o, "S", chrom)) for o in ("one", "many")))


def test_the_stream_depends_on_seed_sample_and_target_but_not_on_chunks(genome):
    def draw(sample="S", target=300_000, seed=7, chunk=10_000_000):
        rng = np.random.default_rng(thin_cool.chrom_seed(sample, target, seed, "chr2"))
        return pd.concat(thin_cool.thin_pixels(genome, "chr2", 0.3, rng, chunk), ignore_index=True)
    first = draw()
    pd.testing.assert_frame_equal(first, draw())
    pd.testing.assert_frame_equal(first, draw(chunk=37))
    for other in (draw(sample="T"), draw(target=300_001), draw(seed=8)):
        assert not first.equals(other)


def test_equal_depth_is_copied_unchanged(genome, tmp_path, balanced):
    record = thin(genome, tmp_path / "out", target=1_000_000)
    assert record["probability"] == 1 and record["relative_error"] == 0


def test_unlisted_contigs_of_a_genome_file_are_left_out_and_recorded(genome, tmp_path, balanced):
    record = thin(genome, tmp_path / "out", target=200_000, expected_chroms=["chr1", "chr2"])
    outside = cis_contacts(genome, ["chr3"])
    assert record["ignored_chroms"] == {"chr3": outside} and record["cis_before"] == 1_000_000 - outside
    assert not raw_output(tmp_path / "out", "S", "chr3").exists()


@pytest.mark.parametrize("case, message", [
    ("shallow", r"ERROR\[DEPTH_BELOW_TARGET\]"), ("missing", "chr3"), ("extra", "chr3"), ("repeated", "chr1"),
    ("fraction", "integers"), ("not_converged", r"ERROR\[ICE_NOT_CONVERGED\]"),
    ("drift", r"ERROR\[DEPTH_MISMATCH\]"), ("balance_crash", "boom")])
def test_failures_leave_nothing_behind(genome, tmp_path, monkeypatch, balanced, case, message):
    files, options, inputs = split_by_chromosome(genome, tmp_path / "split"), {"expected_chroms": list(SIZES)}, None
    if case == "shallow":
        options["target"] = 1_000_001
    elif case == "missing":
        inputs = files[:2]
    elif case == "extra":
        inputs, options["expected_chroms"] = files, ["chr1", "chr2"]
    elif case == "repeated":
        inputs = [*files, files[0]]
    elif case == "fraction":
        bins, pixels = genome_pixels(1000)
        inputs = [tmp_path / "fraction.cool"]
        cooler.create_cooler(str(inputs[0]), bins, pixels.assign(count=pixels["count"] + 0.5),
                             dtypes={"count": "float64"}, ordered=True)
        options["target"] = 10
    elif case == "not_converged":
        monkeypatch.setattr(thin_cool, "run_balance", fake_balance(converged=False))
    elif case == "drift":
        monkeypatch.setattr(thin_cool, "thin_probability", lambda depth, target: 0.32)
    elif case == "balance_crash":
        def crash(*args):
            raise RuntimeError("boom")
        monkeypatch.setattr(thin_cool, "run_balance", crash)
    with pytest.raises((ValueError, RuntimeError), match=message):
        thin(inputs or genome, tmp_path / "out", **options)
    assert files_under(tmp_path / "out") == []


@pytest.mark.parametrize("existing", ["raw/S/S__chr2.raw.cool", "balanced/S/S__chr1_iced.cool", "depth/S.depth.json"])
def test_existing_outputs_are_never_overwritten(genome, tmp_path, monkeypatch, existing):
    target = tmp_path / "out" / existing
    target.parent.mkdir(parents=True)
    target.write_text("mine")
    monkeypatch.setattr(thin_cool, "cis_contacts", lambda *a: pytest.fail("inputs were read"))
    with pytest.raises(FileExistsError):
        thin(genome, tmp_path / "out")
    assert target.read_text() == "mine" and files_under(tmp_path / "out") == [existing]


def test_a_file_that_appears_during_the_run_is_kept(genome, tmp_path, monkeypatch):
    late = raw_output(tmp_path / "out", "S", "chr3")

    def balance(path, threads, tmpdir):
        write_weights(path)
        late.parent.mkdir(parents=True, exist_ok=True)
        late.write_text("other run")
    monkeypatch.setattr(thin_cool, "run_balance", balance)
    with pytest.raises(FileExistsError):
        thin(genome, tmp_path / "out")
    assert files_under(tmp_path / "out") == ["raw/S/S__chr3.raw.cool"] and late.read_text() == "other run"


@pytest.mark.parametrize("missing, status", [(1, "PASS"), (3, "CONDITIONAL"), (6, None)])
def test_growth_of_missing_weights_is_graded(genome, tmp_path, monkeypatch, missing, status):
    """chr1 has 60 bins, so 1, 3 and 6 lost bins are 1.7%, 5% and 10% of it."""
    before = tmp_path / "before"
    before.mkdir()
    for path in split_by_chromosome(genome, tmp_path / "split"):
        chrom = path.name.split("__")[1].split(".")[0]
        target = before / f"S__{chrom}_iced.cool"
        shutil.copy(path, target)
        write_weights(target)

    def balance(path, threads, tmpdir):
        write_weights(path, missing if "chr1" in Path(path).name else 0)
    monkeypatch.setattr(thin_cool, "run_balance", balance)
    if status is None:
        with pytest.raises(ValueError, match=r"ERROR\[NAN_WEIGHT_GROWTH\]"):
            thin(genome, tmp_path / "out", balanced_before=[before])
        assert files_under(tmp_path / "out") == []
        return
    record = thin(genome, tmp_path / "out", balanced_before=[before])
    entry = record["by_chrom"]["chr1"]
    assert entry["nan_weight_frac_before"] == 0 and entry["nan_weight_frac_after"] == pytest.approx(missing / 60)
    assert entry["nan_weight_frac_increase"] == pytest.approx(missing / 60)
    assert record["nan_weight_status"] == status


def test_without_earlier_weights_only_the_new_share_is_recorded(genome, tmp_path, monkeypatch):
    monkeypatch.setattr(thin_cool, "run_balance", fake_balance(missing=10))
    record = thin(genome, tmp_path / "out")
    entry = record["by_chrom"]["chr1"]
    assert entry["nan_weight_frac_before"] is None and entry["nan_weight_frac_increase"] is None
    assert entry["nan_weight_frac_after"] == pytest.approx(10 / 60) and record["nan_weight_status"] is None


def test_measure_and_table_commands(genome, tmp_path, balanced):
    iced = tmp_path / "genome_iced.cool"
    shutil.copy(genome, iced)
    write_weights(iced, missing=20)
    units = tmp_path / "units.tsv"
    pd.DataFrame([("M", "M", "x", "Hi-C", "merged", "NA"), ("S", "S", "x", "Hi-C", "1", "NA")],
                 columns=kb.SAMPLE_UNIT_COLUMNS).to_csv(units, sep="\t", index=False)
    argv = ["measure", "--sample-id", "M", "--input", str(genome), "--balanced", str(iced),
            "--sample-units", str(units), "--out", str(tmp_path / "M.depth.json")]
    thin_cool.main(argv)
    record = json.loads((tmp_path / "M.depth.json").read_text())
    assert record["target_cis"] is None and record["seed"] is None and record["probability"] == 1
    assert record["is_merged"] is True and record["cis_contacts"] == 1_000_000
    assert record["evaluable_mb"] == pytest.approx(100 * BIN / 1e6)
    with pytest.raises(FileExistsError):
        thin_cool.main(argv)
    thin_cool.main(["thin", "--sample-id", "S", "--input", str(genome), "--expected-chroms", ",".join(SIZES),
                    "--sample-units", str(units), "--target-cis", "300000", "--seed", "7",
                    "--out-dir", str(tmp_path / "out")])
    thin_cool.main(["table", "--depth-json", str(tmp_path / "M.depth.json"), str(tmp_path / "out/depth/S.depth.json"),
                    "--out", str(tmp_path / "depth.tsv")])
    table = pd.read_csv(tmp_path / "depth.tsv", sep="\t")
    assert table.columns.tolist() == ["sample_id", "cis_contacts", "evaluable_mb", "is_merged", "depth_json"]
    assert table["sample_id"].tolist() == ["M", "S"] and table["is_merged"].tolist() == [True, False]


def test_expected_chromosomes_from_yaml_or_list():
    assert thin_cool.read_expected_chroms("a,b") == ["a", "b"]
    assert len(thin_cool.read_expected_chroms(str(REPO / "config/chroms.yaml"))) == 26


def test_real_hictk_balancing_converges(genome, tmp_path):
    if shutil.which("hictk") is None:
        pytest.skip("hictk is not on PATH")
    record = thin(genome, tmp_path / "out", threads=2)
    for chrom, entry in record["by_chrom"].items():
        assert entry["converged"] is True and 0 <= entry["nan_weight_frac_after"] < 0.5
        path = tmp_path / f"out/balanced/S/S__{chrom}_iced.cool"
        weights = cooler.Cooler(str(path)).bins()[:]["weight"]
        assert np.isfinite(weights).any()
        with h5py.File(path) as handle:
            assert handle["bins/weight"].attrs["ignore_diags"] == 2
        pd.testing.assert_frame_equal(pixels_of(path), pixels_of(raw_output(tmp_path / "out", "S", chrom)))
    assert "--ignore-diags 2 --mad-max 5 --min-nnz 10 --min-count 0" in record["balance_command"]
    assert record["versions"]["hictk"]


def test_workflow_switches_the_extraction_rule(plan):
    import yaml
    config = yaml.safe_load((REPO / "config/config.yaml").read_text())
    assert config["depth_matching"] == {"enabled": False, "target_cis_contacts": None, "seed": 20261228}
    config["depth_matching"] = {"enabled": True, "target_cis_contacts": 300_000_000, "seed": 3}
    code, _, text = plan(config, f"{config['outdir']}/logs/extract_balance/H1398.done")
    assert code == 0, text
    assert "thin_cool.py" in text and "hictk dump" not in text
    assert "--target-cis 300000000" in text and "--seed 3" in text
    assert "--sample-units" in text and "depth/H1398.depth.json" in text
