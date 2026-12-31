"""The banded insulation backend against the real CWorld Perl, and its behaviour on its own.

The parity tests need CWORLD_PREFIX (the Conda environment of env/cworld.yaml). With IS_PARITY_REQUIRED=1
a missing environment is an error instead of a skip.
"""
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys

import cooler
import numpy as np
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(REPO / "scripts"), str(Path(__file__).parent)]
import compute_is_banded as banded
import is_parity

CHROM, R = "HC04_A01", 4000
DISTANCES = (8000, 12000, 20000, 32000)                      # w = 2, 3, 5, 8
SCRIPT = REPO / "scripts/compute_is_banded.py"
READY = "CWORLD_PREFIX" in os.environ
if os.environ.get("IS_PARITY_REQUIRED") == "1" and not READY:
    raise RuntimeError("IS_PARITY_REQUIRED=1 needs CWORLD_PREFIX")
perl = pytest.mark.skipif(not READY, reason="needs CWORLD_PREFIX")


def upper(n):
    return np.triu_indices(n)


def contacts(n, seed=1, density=0.7):
    """Balanced-looking values that fall with distance, with zeros."""
    rng = np.random.default_rng(seed)
    i, j = upper(n)
    values = rng.gamma(2.0, 0.02, i.size) / (1 + j - i) * (1 + np.sin(i / 4) ** 2)
    return i, j, np.where(rng.random(i.size) < density, values, 0.0)


def case(name):
    """(rows, columns, values, weights, width of the last bin)"""
    n = 60
    i, j, v = contacts(n)
    weights, last = np.ones(n), R
    rng = np.random.default_rng(7)
    if name == "zero_rows":
        v[np.isin(i, [0, 20, 21, 59]) | np.isin(j, [0, 20, 21, 59])] = 0
    elif name == "zero_block":                               # longer than the box: raw score 0, printed NA
        v[(i >= 20) & (i < 40) | (j >= 20) & (j < 40)] = 0
    elif name == "masked_run":
        weights[10:17] = np.nan
    elif name == "masked_ends":
        weights[[0, 1, 58, 59]] = np.nan
    elif name == "integers":
        v = rng.integers(0, 12, i.size).astype(float)
    elif name == "large_integers":
        v = rng.choice([0, 1, 999999, 1000000, 1234567, 12345675], i.size).astype(float)
    elif name == "above_one":
        v = rng.uniform(0, 50, i.size)
    elif name == "tiny":
        v = rng.choice([0, 4.9e-9, 5.0e-9, 5.1e-9, 1.5e-8, 2.5e-8, 3.5e-8, 1e-7], i.size)
    elif name == "six_digit_midpoints":
        v = (rng.integers(10 ** 5, 10 ** 6, i.size) * 10 + 5) / 10.0 ** rng.integers(5, 10, i.size)
    elif name == "eight_decimal_midpoints":
        v = (rng.integers(0, 10 ** 4, i.size) * 10 + 5) / 1e9
    elif name == "negative_zero":
        v = np.where(v == 0, -0.0, v)
    elif name == "short_last_bin":
        last = 1322
    elif name == "weights":
        v, weights = rng.poisson(3, i.size).astype(float), rng.uniform(0.01, 0.4, n)
        weights[[5, 30, 31]] = np.nan
    elif name == "all_zero":
        v = np.zeros(i.size)
    elif name == "constant":                                 # every score 0, no boundary
        v = np.ones(i.size)
    elif name == "rising":                                   # one trend, no valley
        v = np.exp((i + j) / 40.0)
    elif name.startswith("bins_"):
        n = int(name[5:])
        i, j, v = contacts(n, seed=n)
        weights = np.ones(n)
    elif name.startswith("fuzz_"):
        seed = int(name[5:])
        n = 10 + seed % 23
        i, j, v = contacts(n, seed=100 + seed, density=[0.05, 0.2, 0.6][seed % 3])
        weights = np.where(np.random.default_rng(seed).random(n) < 0.1, np.nan, 1.0)
    else:
        assert name == "plain", name
    return i, j, v, weights, last


def write(name, folder):
    cool = folder / "m.cool"
    i, j, v, weights, last = case(name)
    is_parity.write_cool(cool, CHROM, i, j, v, weights, last)
    return cool


def scores(cool, distance):
    """The data rows of one distance, or None when the backend refuses."""
    try:
        _, results = banded.compute(cool, CHROM, [distance], 2, R)
    except banded.ReferenceWouldFail:
        return None
    return results[0]["rows"]


NAMED = ("plain", "zero_rows", "zero_block", "masked_run", "masked_ends", "integers", "large_integers", "above_one",
         "tiny", "six_digit_midpoints", "eight_decimal_midpoints", "negative_zero", "short_last_bin", "weights",
         "all_zero", "constant", "rising")
SIZES = tuple(f"bins_{n}" for n in (4, 5, 6, 7, 10, 11, 12, 13, 16, 17, 18, 19))
FUZZ = tuple(f"fuzz_{seed}" for seed in range(36))


@perl
@pytest.mark.parametrize("name", NAMED + SIZES + FUZZ)
def test_same_rows_and_same_failures_as_perl(name, tmp_path):
    cool = write(name, tmp_path)
    for distance, (code, path) in is_parity.reference(cool, CHROM, DISTANCES, tmp_path / "ref", "s").items():
        rows = scores(cool, distance)
        assert (rows is None) == (code != 0), f"distance {distance}: Perl exit {code}"
        if code == 0:
            track, _, data = path.read_bytes().partition(b"\n")
            assert rows.encode() == data
            stem = str(path)[:-len(".bedGraph")]
            assert banded.track_line(stem) == track.decode() + "\n"
            assert path.name == banded.bedgraph_name("s", distance, 2, R)


def test_the_cases_cover_success_and_failure(tmp_path):
    outcome = {}
    for name in NAMED + SIZES + FUZZ:
        folder = tmp_path / name
        folder.mkdir()
        cool = write(name, folder)
        outcome[name] = [scores(cool, d) is not None for d in DISTANCES]
    assert all(outcome["plain"]) and all(outcome["masked_run"]) and all(outcome["short_last_bin"])
    assert not any(outcome["all_zero"]) and not any(outcome["constant"])
    fuzz = [ok for name in FUZZ for ok in outcome[name]]
    assert 20 < sum(fuzz) < len(fuzz) - 20


def test_sums_are_sequential_over_ascending_values():
    rng = np.random.default_rng(3)
    band = np.zeros((40, 17))
    band[:] = 10.0 ** rng.uniform(-8, 0, band.shape)
    for w in (2, 5, 8):
        raw = banded.box_means(band, w)
        assert len(raw) == 40 - 2 * w
        for y in range(w, 40 - w):
            total = 0.0
            for value in sorted(band[y - a, a + b] for a in range(1, w + 1) for b in range(1, w + 1)):
                total += value
            assert raw[y - w] == total / (w * w)


@pytest.mark.parametrize("block", [1, 7, 1000])
def test_blocks_read_the_same_values_as_the_full_matrix(block, tmp_path):
    cool = write("weights", tmp_path)
    full = np.nan_to_num(cooler.Cooler(str(cool)).matrix(balance=True).fetch(CHROM), nan=0.0)
    band = banded.read_band(cooler.Cooler(str(cool)), CHROM, 16, block=block)
    for offset in range(17):
        assert np.array_equal(band[:60 - offset, offset], np.diagonal(full, offset))
        assert not band[60 - offset:, offset].any()


@pytest.mark.parametrize("bad", [-0.001, np.inf])
def test_refuses_negative_and_infinite_values(bad, tmp_path):
    i, j, v = contacts(60)
    v[(i == 20) & (j == 23)] = bad
    is_parity.write_cool(tmp_path / "m.cool", CHROM, i, j, v, np.ones(60))
    with pytest.raises(banded.InputError):
        banded.compute(tmp_path / "m.cool", CHROM, [20000], 2, R)


def command(cool, folder, distances=DISTANCES, python=sys.executable):
    out = folder / "cworld_insulation/s"
    return [python, "-B", str(SCRIPT), "--cool", str(cool), "--chrom", CHROM, "--distances", *map(str, distances),
            "--ids-divisor", "2", "--expected-bin-size", str(R), "--prefix", str(out / f"s__{CHROM}"),
            "--log", str(folder / "is.log")]


def test_command_writes_bedgraphs_record_and_manifest(tmp_path):
    cool = write("plain", tmp_path)
    env = {**os.environ, "SNAP_CODE_PROVENANCE": str(tmp_path / "none.json")}
    done = subprocess.run(command(cool, tmp_path), capture_output=True, text=True, env=env)
    assert done.returncode == 0, done.stderr
    folder = tmp_path / "cworld_insulation/s"
    manifest = (folder / f"s__{CHROM}.is_manifest.tsv").read_text()
    names = [banded.bedgraph_name(f"s__{CHROM}", d, 2, R) for d in DISTANCES]
    assert manifest == "".join(f"{d}\t{name}\n" for d, name in zip(DISTANCES, names))
    assert sorted(p.name for p in folder.iterdir()) == sorted(
        [*names, f"s__{CHROM}.is_manifest.tsv", f"s__{CHROM}.backend.json"])
    record = json.loads((folder / f"s__{CHROM}.backend.json").read_text())
    assert record["backend"] == "banded" and record["contract"] == "cworld-is-v1"
    assert [d["w"] for d in record["distances"]] == [2, 3, 5, 8]
    assert {"code", "script_sha256", "cool_sha256", "python", "numpy", "cooler", "machine"} <= record.keys()
    assert record["sample"] == "s" and [d["file"] for d in record["distances"]] == names
    assert all(hashlib.sha256((folder / d["file"]).read_bytes()).hexdigest() == d["sha256"] for d in record["distances"])
    # It can be repeated in place.
    assert subprocess.run(command(cool, tmp_path), capture_output=True, env=env).returncode == 0


@pytest.mark.parametrize("name, message", [("all_zero", "every score is NA"), ("constant", "no boundary"),
                                           ("bins_16", "no bin has a complete box"), ("bins_7", "wider than")])
def test_command_fails_like_the_reference_and_leaves_nothing(name, message, tmp_path):
    cool = write(name, tmp_path)
    done = subprocess.run(command(cool, tmp_path), capture_output=True, text=True)
    assert done.returncode == 1 and message in done.stderr
    assert not [p for p in (tmp_path / "cworld_insulation").rglob("*") if p.is_file()]


@pytest.mark.parametrize("left", [
    f"cworld_insulation/s/s__{CHROM}--is8001--nt0--ids8001--ss1--immean.insulation",
    f"cworld_insulation/s/s__{CHROM}--is8001--nt0--ids8001--ss1--immean.insulation.bedGraph",
    f"cworld_insulation/s/s__{CHROM}.is_manifest.tsv", "cworld_insulation/s/s__HC04_A02.is_manifest.tsv", "IS/s/s_IS.tsv"])
def test_command_refuses_a_sample_with_files_of_unknown_origin(tmp_path, left):
    cool = write("plain", tmp_path)
    left = tmp_path / left
    left.parent.mkdir(parents=True)
    left.write_text("reference\n")
    done = subprocess.run(command(cool, tmp_path), capture_output=True, text=True)
    assert done.returncode == 1 and "reference backend" in done.stderr and left.name in done.stderr
    assert [p for step in ("cworld_insulation", "IS") for p in (tmp_path / step).rglob("*") if p.is_file()] == [left]


def test_command_refuses_a_prefix_that_the_guard_could_not_check(tmp_path):
    cool = write("plain", tmp_path)
    arguments = command(cool, tmp_path)
    arguments[arguments.index("--prefix") + 1] = str(tmp_path / f"elsewhere/s__{CHROM}")
    done = subprocess.run(arguments, capture_output=True, text=True)
    assert done.returncode == 1 and "--prefix" in done.stderr and not (tmp_path / "elsewhere").exists()


def test_checksums_do_not_need_python_3_11(tmp_path, monkeypatch):
    monkeypatch.delattr(hashlib, "file_digest", raising=False)
    (tmp_path / "x").write_bytes(b"ab" * 2 ** 20 + b"c")
    assert banded.sha256(tmp_path / "x") == hashlib.sha256(b"ab" * 2 ** 20 + b"c").hexdigest()


@perl
def test_whole_chain_in_the_cworld_environment(tmp_path):
    """Both backends, the unchanged merge step, and the comparison program."""
    i, j, v = contacts(400, seed=11)
    is_parity.write_cool(tmp_path / "m.cool", CHROM, i, j, v, np.ones(400), 1322)
    distances = (8000, 12000, 16000, 20000, 24000, 28000, 32000, 36000, 40000, 44000)
    python = str(is_parity.prefix() / "bin/python")
    subprocess.run([sys.executable, "-B", str(Path(is_parity.__file__)), "reference", "--cool", str(tmp_path / "m.cool"),
                    "--chrom", CHROM, "--sample", "s", "--distances", *map(str, distances),
                    "--work", str(tmp_path / "work"), "--out", str(tmp_path / "ref")], check=True)
    subprocess.run(command(tmp_path / "m.cool", tmp_path / "new", distances, python), check=True)
    for root in ("ref", "new"):
        subprocess.run([python, "-B", str(REPO / "scripts/convert_cworld_IS_to_meltron_IS.py"), "--sample", "s",
                        "--chroms", CHROM, "--manifests", str(tmp_path / root / f"cworld_insulation/s/s__{CHROM}.is_manifest.tsv"),
                        "--outdir", str(tmp_path / root), "--is-distances", ",".join(map(str, distances)),
                        "--expected-bin-size", str(R)], check=True, capture_output=True)
    done = subprocess.run([sys.executable, "-B", str(REPO / "scripts/compare_is_backends.py"), "--reference",
                           str(tmp_path / "ref"), "--candidate", str(tmp_path / "new"), "--samples", "s",
                           "--chroms", CHROM, "--distances", *map(str, distances),
                           "--reference-moved-from", str(tmp_path / "work/d{distance}")],
                          capture_output=True, text=True)
    assert done.returncode == 0, done.stdout + done.stderr
    report = json.loads(done.stdout)
    assert report["files_compared"] == 12 and report["rows_compared"] == 400 * 10 + 10 + 399 * 10 + 1
