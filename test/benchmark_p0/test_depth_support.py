"""Cis depth matching of one sample and the depth and support guardrails of the KNN background."""
import json
from pathlib import Path
import shutil
import subprocess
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


COMMIT = "0123456789abcdef0123456789abcdef01234567"


@pytest.fixture
def no_git(tmp_path, monkeypatch):
    """A compute node: git is not on PATH. The returned function names a provenance file."""
    (tmp_path / "empty").mkdir()
    monkeypatch.setenv("PATH", str(tmp_path / "empty"))
    monkeypatch.delenv("SNAP_CODE_PROVENANCE", raising=False)

    def use(text):
        (tmp_path / "provenance.json").write_text(text)
        monkeypatch.setenv("SNAP_CODE_PROVENANCE", str(tmp_path / "provenance.json"))
    return use


def test_thinning_without_git_records_an_unknown_state(genome, tmp_path, balanced, no_git):
    record = thin(genome, tmp_path / "out")
    assert record["commit"] is None and record["uncommitted_changes"] is None
    assert json.loads((tmp_path / "out/depth/S.depth.json").read_text())["commit"] is None


@pytest.mark.parametrize("changes", [False, True])
def test_thinning_without_git_reads_the_provenance_file(genome, tmp_path, balanced, no_git, changes):
    no_git(json.dumps({"commit": COMMIT, "uncommitted_changes": changes}))
    record = thin(genome, tmp_path / "out")
    assert record["commit"] == COMMIT and record["uncommitted_changes"] is changes


@pytest.mark.parametrize("text", [
    None, "", "not json", "[]", "{}", json.dumps({"commit": COMMIT}),
    json.dumps({"commit": "", "uncommitted_changes": False}),
    json.dumps({"commit": None, "uncommitted_changes": False}),
    json.dumps({"commit": COMMIT, "uncommitted_changes": 0}),
    json.dumps({"commit": COMMIT, "uncommitted_changes": "false"})])
def test_an_unusable_provenance_file_is_never_a_clean_state(tmp_path, monkeypatch, capsys, no_git, text):
    no_git(text or "")
    if text is None:
        (tmp_path / "provenance.json").unlink()
    assert thin_cool.git_state() == {"commit": None, "uncommitted_changes": None}
    assert "SNAP_CODE_PROVENANCE" in capsys.readouterr().err


def test_live_git_wins_over_the_provenance_file(tmp_path, monkeypatch):
    repo, other = tmp_path / "repo", tmp_path / "other"
    for folder in (repo, other):
        folder.mkdir()
    def git(*command):
        return subprocess.run(["git", "-C", str(repo), "-c", "user.name=t", "-c", "user.email=t@t", *command],
                              check=True, capture_output=True, text=True).stdout.strip()
    git("init", "-q")
    (repo / "file").write_text("one")
    git("add", "file")
    git("commit", "-qm", "one")
    (tmp_path / "provenance.json").write_text(json.dumps({"commit": COMMIT, "uncommitted_changes": False}))
    monkeypatch.setenv("SNAP_CODE_PROVENANCE", str(tmp_path / "provenance.json"))
    assert thin_cool.git_state(repo) == {"commit": git("rev-parse", "HEAD"), "uncommitted_changes": False}
    (repo / "file").write_text("two")
    assert thin_cool.git_state(repo)["uncommitted_changes"] is True
    # git runs, but this folder is no repository.
    monkeypatch.setenv("GIT_CEILING_DIRECTORIES", str(tmp_path))
    assert thin_cool.git_state(other) == {"commit": COMMIT, "uncommitted_changes": False}


def test_expected_chromosomes_from_yaml_or_list():
    assert thin_cool.read_expected_chroms("a,b") == ["a", "b"]
    assert len(thin_cool.read_expected_chroms(str(REPO / "config/chroms.yaml"))) == 26


def test_measure_rejects_different_bin_sizes(genome, tmp_path):
    paths = split_by_chromosome(genome, tmp_path / "split")
    bins = cooler.binnify(pd.Series({"chr3": SIZES["chr3"]}), BIN * 2)
    paths[-1] = tmp_path / "coarser.cool"
    cooler.create_cooler(str(paths[-1]), bins, pd.DataFrame({"bin1_id": [0], "bin2_id": [1], "count": [1]}))
    for path in paths:
        write_weights(path)
    with pytest.raises(ValueError, match="one fixed bin size"):
        thin_cool.measure_sample("S", paths, paths, expected_chroms=list(SIZES))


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


# ── S5-ext: depth table and tiers ────────────────────────────────────────────

@pytest.mark.parametrize("mode", ["off", "thin", "external"])
def test_knn_depth_workflow(plan, tmp_path, mode):
    import yaml
    config = yaml.safe_load((REPO / "config/config.yaml").read_text())
    knn = config["knn_empirical_pvalue"]
    if mode == "thin":
        config["depth_matching"].update(enabled=True, target_cis_contacts=300_000_000)
        knn["analysis_role"] = "confirmatory"
    if mode == "external":
        table = tmp_path / "depth input.tsv"
        table.touch()
        knn.update(depth_table=str(table), target_cis=300_000_000, analysis_role="exploratory",
                   calibration_diagnostics=True)
    pair = "H1398_vs_L134"
    target = f"results/window_scales/r4000/w25/knn_empirical_pvalue/{pair}/{pair}.background.json"
    code, rules, text = plan(config, target)
    assert code == 0, text
    assert "8kb" not in text and "knn_empirical_pvalue" in rules
    assert ("collect_depth_table" in rules) == (mode == "thin")
    assert ("--calibration-diagnostics" in text) == (mode == "external")
    if mode == "off":
        assert "--depth-table" not in text and "--analysis-role" not in text and "--target-cis" not in text
    else:
        command = text.split("compute_knn_empirical_pvalue.py \\", 1)[-1]
        assert "--depth-table" in command and "--target-cis 300000000" in command
        assert f"--analysis-role {knn['analysis_role']}" in command
        assert ("results/depth_table.tsv" if mode == "thin" else f"'{table}'") in command
        if mode == "thin":
            assert "depth/H1398.depth.json" in text and "depth/L134.depth.json" in text

BACKGROUND = [(f"b{i}_rep1", f"b{i}_rep2") for i in range(6)]


def depth_rows(query=(300, 300), background=300, merged=()):
    rows = {name: background for pair in BACKGROUND for name in pair}
    rows.update({"q_rep1": query[0], "q_rep2": query[1]})
    return [(name, int(cis * 1_000_000), 2000.0, name in merged) for name, cis in rows.items()]


def write_depths(folder, rows, target=300_000_000, **changes):
    """A depth table with one JSON record per sample; ``changes`` edits the record of q_rep1."""
    folder.mkdir(exist_ok=True)
    table = []
    for name, cis, evaluable, merged in rows:
        record = {"sample_id": name, "cis_contacts": cis, "evaluable_mb": evaluable, "is_merged": merged,
                  "target_cis": target, "relative_error": cis / target - 1 if target else None,
                  "effective_cis_contacts": cis // 2}
        if name == "q_rep1":
            record.update(changes)
        (folder / f"{name}.depth.json").write_text(json.dumps(record))
        table.append((name, cis, evaluable, merged, f"{name}.depth.json"))
    path = folder / "depth.tsv"
    pd.DataFrame(table, columns=kb.DEPTH_COLUMNS).to_csv(path, sep="\t", index=False)
    return path


@pytest.mark.parametrize("rho, tier", [
    (0.79, "FAIL"), (0.80, "CONDITIONAL"), (0.8999, "CONDITIONAL"), (0.90, "PASS"), (1.0, "PASS"), (1.10, "PASS"),
    (1.1001, "CONDITIONAL"), (1.25, "CONDITIONAL"), (1.26, "FAIL"), (1.1 + 1e-12, "PASS"), (0.8 - 1e-12, "CONDITIONAL")])
def test_depth_tier_limits(rho, tier):
    assert kb.depth_tier(rho) == tier


@pytest.mark.parametrize("rho", [0, -1, np.nan, np.inf, None])
def test_depth_tier_needs_a_positive_number(rho):
    with pytest.raises(ValueError, match="rho"):
        kb.depth_tier(rho)


def test_density_ratio_uses_contacts_per_evaluable_mb(tmp_path):
    path = write_depths(tmp_path, [("a", 400, 2.0, False), ("b", 100, 2.0, False), ("c", 100, 1.0, False),
                                   ("d", 100, 1.0, False), ("e", 10, 1.0, False), ("f", 10, 1.0, False)])
    depths = kb.read_depth_table(path)
    assert kb.pair_density(depths, "a", "b") == pytest.approx(100)
    pairs = [("c", "d"), ("d", "c"), ("c", "d"), ("e", "f")]       # each pair counts once
    assert kb.depth_ratio(depths, ("a", "b"), pairs) == pytest.approx(100 / 55)
    with pytest.raises(ValueError, match="stranger"):
        kb.pair_density(depths, "a", "stranger")


@pytest.mark.parametrize("column, value, message", [
    ("cis_contacts", 0, "cis_contacts"), ("cis_contacts", "x", "cis_contacts"), ("evaluable_mb", -1, "evaluable_mb"),
    ("evaluable_mb", "", "evaluable_mb"), ("is_merged", "maybe", "is_merged"), ("sample_id", "b0_rep1", "more than once")])
def test_a_bad_depth_table_is_an_error(tmp_path, column, value, message):
    path = write_depths(tmp_path, depth_rows())
    table = pd.read_csv(path, sep="\t", dtype=str)
    table.loc[3, column] = value
    table.to_csv(path, sep="\t", index=False)
    with pytest.raises(ValueError, match=message):
        kb.read_depth_table(path)
    table.drop(columns=column).to_csv(path, sep="\t", index=False)
    with pytest.raises(ValueError, match=column):
        kb.read_depth_table(path)


GOOD = {"background_tier": "CONDITIONAL", "n_pairs": 6, "rho": 1.0, "pair_ratio": 1.10,
        "support": {"in_box": {"EC": 0.95, "IB": 0.99, "SP": 1.0}, "joint_in_box": 0.90},
        "distance": {"R": 1.5, "R_95": 1.5}}


def shares(joint, **covariates):
    return {"in_box": {"EC": 0.99, "IB": 0.99, "SP": 0.99, **covariates}, "joint_in_box": joint}


@pytest.mark.parametrize("change, tier, reason", [
    ({}, "PASS", None),
    ({"background_tier": "FAIL"}, "FAIL", "background"),
    ({"n_pairs": 5}, "CONDITIONAL", "pairs"), ({"n_pairs": 2}, "FAIL", "pairs"),
    ({"rho": 0.85}, "CONDITIONAL", "rho"), ({"rho": 3.0}, "FAIL", "rho"), ({"rho": None}, "CONDITIONAL", "rho"),
    ({"pair_ratio": 1.11}, "CONDITIONAL", "pair_ratio"), ({"pair_ratio": 9.0}, "CONDITIONAL", "pair_ratio"),
    ({"support": shares(0.93, IB=0.949)}, "CONDITIONAL", "IB"),
    ({"support": shares(0.8788, EC=0.9596, IB=0.9596, SP=0.9596)}, "CONDITIONAL", "joint_in_box"),
    ({"support": shares(0.0, EC=0.0)}, "CONDITIONAL", "joint_in_box"),
    ({"support": {"in_box": {"EC": None, "IB": None, "SP": None}, "joint_in_box": None}}, "CONDITIONAL", "windows"),
    ({"distance": {"R": 1.51, "R_95": 1.0}}, "CONDITIONAL", "R="), ({"distance": {"R": 2.5, "R_95": 1.0}}, "CONDITIONAL", "R="),
    ({"distance": {"R": 2.51, "R_95": 1.0}}, "FAIL", "R="), ({"distance": {"R": 1.0, "R_95": 1.6}}, "CONDITIONAL", "R_95="),
    ({"distance": {"R": 1.0, "R_95": 2.6}}, "FAIL", "R_95="), ({"distance": None}, "PASS", None),
    ({"distance": {"R": None, "R_95": None}}, "CONDITIONAL", "R")])
def test_support_tier_takes_the_worst_part(change, tier, reason):
    result, reasons = kb.support_tier(**{**GOOD, **change})
    assert result == tier
    assert not reasons if reason is None else any(reason in text for text in reasons), reasons


def test_support_tier_returns_every_reason():
    tier, reasons = kb.support_tier(**{**GOOD, "rho": 3.0, "n_pairs": 4, "distance": {"R": 2.0, "R_95": 3.0}})
    assert tier == "FAIL" and len(reasons) == 4


def test_twelve_percent_far_windows_show_only_in_the_95th_percentile():
    background = np.random.default_rng(3).normal(size=(3000, 3))
    query = np.random.default_rng(4).normal(size=(500, 3))
    query[:60] += 6
    reference = kb.leave_one_out_medians(background, 60)
    distances = np.sort(np.linalg.norm(query[:, None] - background[None], axis=2), axis=1)[:, :60]
    ratios = kb.distance_ratios(np.median(distances, axis=1), reference)
    assert ratios["R"] < 1.5 < ratios["R_95"]
    tier, reasons = kb.support_tier(**{**GOOD, "distance": ratios})
    assert tier != "PASS" and all("R_95" in reason for reason in reasons)


# ── S5-ext: command line ─────────────────────────────────────────────────────

METRICS = ["MSE", "d_SSIM"]


@pytest.fixture
def score(tmp_path, monkeypatch):
    """Run the KNN command in this process on 6 small background pairs."""
    import yaml
    import compute_knn_empirical_pvalue as knn
    monkeypatch.setattr(kb, "MIN_WINDOWS", 3000)
    monkeypatch.setattr(kb, "MIN_WINDOWS_OVER_K", 1)
    names = ["EC", "IB", "SP", "MSE", "SSIM", "Spearman", "NCC", "tw_statistic", "tw_pvalue"]

    def windows(n, seed, pair):
        frame = pd.DataFrame(np.random.default_rng(seed).normal(0.5, 0.1, (n, 9)), columns=names)
        return frame.assign(chrom="chr1", window_id=np.arange(n), window_start=np.arange(n) * 20000,
                            window_end=np.arange(n) * 20000 + 100000, joint_valid_fraction=0.9,
                            comparison="q", sample_a=pair[0], sample_b=pair[1])
    background = pd.concat([windows(600, i, pair) for i, pair in enumerate(BACKGROUND)], ignore_index=True)
    # The query repeats background covariates, so no covariate can reveal a depth difference.
    query = windows(300, 77, ("q_rep1", "q_rep2"))
    query[["EC", "IB", "SP"]] = background[["EC", "IB", "SP"]].sample(300, random_state=1).to_numpy()
    background.to_csv(tmp_path / "background.tsv", sep="\t", index=False)
    query.to_csv(tmp_path / "query.tsv", sep="\t", index=False)
    settings = {"knn_k": 100, "n_jobs": 1, "score_columns": METRICS, "derive_scores": {"d_SSIM": "1 - SSIM"}}
    (tmp_path / "knn.yaml").write_text(yaml.safe_dump({"knn_empirical_pvalue": settings}))
    (tmp_path / "global.yaml").write_text(yaml.safe_dump(
        {"knn_empirical_pvalue": {**settings, "background_mode": "global_null"}}))

    def units(merged=()):
        rows = [(name, name.split("_")[0], "x", "Hi-C", "merged" if name in merged else "1", "NA")
                for pair in [*BACKGROUND, ("q_rep1", "q_rep2")] for name in pair]
        pd.DataFrame(rows, columns=kb.SAMPLE_UNIT_COLUMNS).to_csv(tmp_path / "units.tsv", sep="\t", index=False)
    units()

    def run(*extra, frame=None, config="knn.yaml"):
        out, audit = tmp_path / "out.tsv", tmp_path / "out.json"
        out.unlink(missing_ok=True)
        audit.unlink(missing_ok=True)
        if frame is not None:
            frame.to_csv(tmp_path / "query.tsv", sep="\t", index=False)
        monkeypatch.setattr(sys, "argv", [
            "knn", "--comparison", "q", "--input", str(tmp_path / "query.tsv"), "--config", str(tmp_path / config),
            "--background", str(tmp_path / "background.tsv"), "--sample-units", str(tmp_path / "units.tsv"),
            "--exclude-accessions", "q", "--background-json", str(audit), "--resolution-bp", "4000",
            "--window-bins", "25", "--step-bins", "5", "--out", str(out), "--log", str(tmp_path / "log"),
            *map(str, extra)])
        error = None
        try:
            knn.main()
        except ValueError as raised:
            error = str(raised)
        return error, out.read_bytes() if out.exists() else None, json.loads(audit.read_text()) if audit.exists() else None
    run.query, run.units, run.knn = query, units, knn
    return run


def test_without_a_depth_table_the_p_values_are_the_same_and_pass_is_out_of_reach(score, tmp_path):
    error, plain, audit = score()
    assert error is None and audit["depth"] is None and audit["pass_eligible"] is False
    assert audit["support_tier"] == "CONDITIONAL" and any("rho" in reason for reason in audit["support_reasons"])
    error, checked, audit = score("--depth-table", write_depths(tmp_path / "d", depth_rows()))
    assert error is None and checked == plain
    assert audit["support_tier"] == "PASS" and audit["pass_eligible"] is True and audit["support_reasons"] == []
    assert audit["depth"]["rho"] == pytest.approx(1) and audit["depth"]["tier"] == "PASS"
    assert audit["depth"]["query"]["q_rep1"]["cis_contacts"] == 300_000_000


def test_saturated_covariates_cannot_hide_a_threefold_depth_difference(score, tmp_path, monkeypatch):
    monkeypatch.setattr(score.knn, "BallTree", lambda *a, **k: pytest.fail("the tree was built"))
    error, table, audit = score("--depth-table", write_depths(tmp_path / "d", depth_rows((900, 900))))
    assert "ERROR[DEPTH_SUPPORT]" in error and table is None
    assert audit["support"]["meets_covariates"] is True and audit["support"]["meets_joint"] is True
    assert audit["depth"]["rho"] == pytest.approx(3) and audit["support_tier"] == "FAIL"
    assert audit["pass_eligible"] is False


def test_unequal_query_depth_caps_the_tier_and_warns(score, tmp_path, capsys):
    error, table, audit = score("--depth-table", write_depths(tmp_path / "d", depth_rows((330, 280))))
    assert error is None and table is not None and audit["support_tier"] == "CONDITIONAL"
    assert audit["depth"]["pair_ratio"] == pytest.approx(330 / 280)
    assert audit["depth"]["effective_ratio"] == pytest.approx(330 / 280)
    assert "effective cis depth" in capsys.readouterr().out


def test_distant_neighbours_stop_the_run_only_when_depth_is_checked(score, tmp_path):
    query = score.query.copy()
    query[["EC", "IB", "SP"]] += 1.5
    error, table, audit = score("--depth-table", write_depths(tmp_path / "d", depth_rows()), frame=query)
    assert "ERROR[KNN_DISTANCE]" in error and table is None
    assert audit["support_tier"] == "FAIL" and audit["knn_distance"]["R"] > 2.5
    error, table, audit = score()
    assert error is None and table is not None and audit["support_tier"] == "FAIL"


def test_global_null_and_empty_queries_have_no_distance(score, tmp_path):
    depth = write_depths(tmp_path / "d", depth_rows())
    error, _, audit = score("--depth-table", depth, config="global.yaml")
    assert error is None and audit["knn_distance"] is None and audit["pass_eligible"] is False
    error, table, audit = score("--depth-table", depth, frame=score.query.iloc[:0])
    assert error is None and table is not None and audit["support_tier"] == "CONDITIONAL"


CONFIRM = ("--analysis-role", "confirmatory", "--target-cis", "300000000")


def test_confirmatory_runs_need_matched_thinned_replicates(score, tmp_path):
    depth = write_depths(tmp_path / "d", depth_rows())
    error, table, audit = score("--depth-table", depth, *CONFIRM)
    assert error is None and table is not None and audit["analysis_role"] == "confirmatory"
    assert audit["depth"]["target_cis"] == 300_000_000
    assert "--depth-table" in score(*CONFIRM)[0]
    assert "--target-cis" in score("--depth-table", depth, *CONFIRM[:2])[0]


@pytest.mark.parametrize("changes, message", [
    ({"target_cis": None}, "target_cis"), ({"target_cis": 200_000_000}, "target_cis"),
    ({"relative_error": 0.011}, "relative_error"), ({"relative_error": None}, "relative_error"),
    ({"is_merged": True}, "disagrees"), ({"cis_contacts": 5}, "disagrees"), ({"sample_id": "other"}, "disagrees")])
def test_confirmatory_runs_check_every_depth_record(score, tmp_path, changes, message):
    error, table, audit = score("--depth-table", write_depths(tmp_path / "d", depth_rows(), **changes), *CONFIRM)
    assert "ERROR[DEPTH_SUPPORT] q_rep1" in error and message in error and table is None
    assert audit["support_tier"] == "FAIL"


def test_a_missing_sample_or_record_is_an_error(score, tmp_path):
    depth = write_depths(tmp_path / "d", depth_rows())
    (tmp_path / "d/b3_rep1.depth.json").unlink()
    assert "b3_rep1" in score("--depth-table", depth, *CONFIRM)[0]
    write_depths(tmp_path / "d", [row for row in depth_rows() if row[0] != "b2_rep2"])
    error, table, _ = score("--depth-table", depth)
    assert "b2_rep2" in error and table is None


@pytest.mark.parametrize("source", ["depth_table", "sample_units"])
def test_a_pooled_query_is_rejected_even_at_equal_depth(score, tmp_path, source):
    if source == "sample_units":
        score.units(merged=["q_rep1"])
    depth = write_depths(tmp_path / "d", depth_rows(merged=["q_rep1"] if source == "depth_table" else ()))
    for role in ((), CONFIRM, (*CONFIRM, "--allow-merged-query")):
        error, table, audit = score("--depth-table", depth, *role)
        assert "ERROR[DEPTH_SUPPORT]" in error and "pooled" in error and table is None
        assert audit["depth"]["rho"] == pytest.approx(1) and audit["support_tier"] == "FAIL"
    error, table, audit = score("--depth-table", depth, "--allow-merged-query")
    assert error is None and table is not None
    assert audit["depth"]["query"]["q_rep1"]["is_merged"] is True and audit["pass_eligible"] is False


def test_pilot_thins_the_same_pixels_as_the_genome(genome, tmp_path, balanced):
    split = split_by_chromosome(genome, tmp_path / "split")
    thin(genome, tmp_path / "whole")
    earlier = tmp_path / "baseline.cool"
    shutil.copy(split[0], earlier)
    write_weights(earlier)
    thin_cool.main(["thin", "--sample-id", "S", "--input", str(split[0]), "--balanced-before", str(earlier),
                    "--expected-chroms", "chr1", "--target-cis", "300000", "--genome-cis", "1000000",
                    "--seed", "7", "--out-dir", str(tmp_path / "pilot")])
    raw = raw_output(tmp_path / "pilot", "S", "chr1")
    pd.testing.assert_frame_equal(pixels_of(raw), pixels_of(raw_output(tmp_path / "whole", "S", "chr1")))
    path = tmp_path / "pilot/depth/S.depth.json"
    rec = json.loads(path.read_text())
    assert rec["genome_cis_before"] == 1_000_000 and rec["genome_target_cis"] == 300_000
    assert rec["target_cis"] is None and rec["probability"] == 0.3
    assert rec["cis_contacts"] == int(pixels_of(raw)["count"].sum())
    assert rec["expected_cis"] == pytest.approx(rec["cis_before"] * .3)
    assert rec["relative_error"] == pytest.approx(rec["cis_contacts"] / rec["expected_cis"] - 1)
    assert rec["by_chrom"]["chr1"]["nan_weight_frac_increase"] == 0
    with pytest.raises(ValueError, match="single chromosome"):
        thin(genome, tmp_path / "bad", genome_cis=1_000_000)


def test_small_pool_diagnostics_cannot_upgrade_or_enter_confirmatory_runs(score, tmp_path, monkeypatch):
    monkeypatch.setattr(kb, "MIN_WINDOWS", 50_000)  # restore the production floor in the small fixture
    depth = write_depths(tmp_path / "d", depth_rows())
    args = ["--depth-table", depth, "--target-cis", "300000000"]
    error, output, audit = score(*args)
    assert "BACKGROUND_FAIL" in error and output is None and audit["tier"] == "FAIL"
    error, output, audit = score(*args, "--calibration-diagnostics")
    assert error is None and output and audit["calibration_diagnostics"] is True
    assert audit["tier"] == audit["support_tier"] == "FAIL" and not audit["pass_eligible"]
    assert audit["knn_distance"]["R_95"] is not None and audit["depth"]["rho"] == 1
    error, output, _ = score(*args, "--calibration-diagnostics", "--analysis-role", "confirmatory")
    assert "exploratory" in error and output is None


def test_diagnostics_record_depth_mismatch_but_never_accept_pooled_queries(score, tmp_path):
    shallow = write_depths(tmp_path / "shallow", depth_rows(query=(600, 600)))
    error, output, _ = score("--depth-table", shallow)
    assert "DEPTH_SUPPORT" in error and output is None
    error, output, audit = score("--depth-table", shallow, "--calibration-diagnostics")
    assert error is None and output and audit["depth"]["tier"] == "FAIL" and audit["support_tier"] == "FAIL"
    assert not audit["pass_eligible"]
    pooled = write_depths(tmp_path / "pooled", depth_rows(merged=("q_rep1",)))
    error, output, _ = score("--depth-table", pooled, "--calibration-diagnostics")
    assert "pooled" in error and output is None


@pytest.mark.parametrize("genome_cis, message", [(1000, "no cis contacts"), (None, "DEPTH_BELOW_TARGET")])
def test_an_empty_chromosome_is_a_clear_error(tmp_path, balanced, genome_cis, message):
    empty = tmp_path / "empty.cool"
    pixels = pd.DataFrame({"bin1_id": [], "bin2_id": [], "count": []}, dtype="int64")
    cooler.create_cooler(str(empty), cooler.binnify(pd.Series({"chr1": SIZES["chr1"]}), BIN), pixels)
    with pytest.raises(ValueError, match=message):
        thin([empty], tmp_path / "out", target=100, genome_cis=genome_cis)
    assert files_under(tmp_path / "out") == []


def test_genome_cis_cannot_be_below_the_chromosome(genome, tmp_path, balanced):
    split = split_by_chromosome(genome, tmp_path / "split")
    with pytest.raises(ValueError, match="smaller"):
        thin(split[:1], tmp_path / "out", target=100, genome_cis=1000)
    assert files_under(tmp_path / "out") == []
