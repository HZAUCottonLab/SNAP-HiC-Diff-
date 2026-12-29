"""Behaviour of the vendored Meltron script, run through a real Rscript.

The R environment needs argparser, data.table, dplyr and DescTools. It is taken
from MELTRON_RSCRIPT, from PATH, or from the Snakemake conda directory of this
checkout or of the main checkout. The R tests are skipped when none has them.
"""

from functools import lru_cache
import glob
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import sys

import numpy as np
import pandas as pd
import pytest


REPO = Path(__file__).resolve().parents[2]
MELTRON_R = REPO / "scripts" / "vendor" / "meltron" / "Meltron.R"
RUNNER = REPO / "scripts" / "run_meltron.py"
RESOLUTION = 4000
N_BINS = 200
SCALES = (32000, 60000)
SCORE_COLUMN = {"decondensation": "melting_score", "condensation": "compaction_score"}


def r_environment(rscript):
    """Allow Meltron to set data.table threads independently of the BLAS thread pool."""
    env = {
        key: value for key, value in os.environ.items()
        if not key.startswith(("OMP_", "R_DATATABLE_"))
    }
    # Without OMP_NUM_THREADS, the R environment can start one OpenBLAS thread per host CPU.
    env["OPENBLAS_NUM_THREADS"] = "1"
    env["PATH"] = f"{Path(rscript).parent}{os.pathsep}{env['PATH']}"
    return env


@lru_cache(maxsize=1)
def find_rscript():
    candidates = [os.environ.get("MELTRON_RSCRIPT"), shutil.which("Rscript")]
    roots = [REPO]
    if shutil.which("git"):                 # compute nodes have none; MELTRON_RSCRIPT names the program there
        common = subprocess.run(
            ["git", "rev-parse", "--path-format=absolute", "--git-common-dir"],
            cwd=REPO, text=True, capture_output=True, check=False,
        )
        if common.returncode == 0:
            roots.append(Path(common.stdout.strip()).parent)
    for root in roots:
        candidates += sorted(
            glob.glob(str(root / ".snakemake" / "conda" / "*" / "bin" / "Rscript"))
        )
    check = (
        'p <- c("argparser","data.table","dplyr","DescTools");'
        "quit(status = as.integer(!all(p %in% rownames(installed.packages()))))"
    )
    for candidate in filter(None, candidates):
        found = subprocess.run(
            [candidate, "-e", check], capture_output=True, check=False,
            env=r_environment(candidate),
        )
        if found.returncode == 0:
            return candidate
    return None


@pytest.fixture(scope="session")
def rscript():
    found = find_rscript()
    if found is None:
        pytest.skip("no Rscript with argparser, data.table, dplyr and DescTools")
    return found


def is_tables(shift=0.0, n_bins=N_BINS, seed=11, chrom="chr1"):
    """Return reference and sample IS; a negative shift is decondensation."""
    rng = np.random.default_rng(seed)
    index = pd.MultiIndex.from_product(
        [[chrom], np.arange(n_bins) * RESOLUTION, SCALES],
        names=["chrom", "viewpoint", "IS_distance"],
    )
    reference = index.to_frame(index=False).assign(IS=rng.normal(size=len(index)))
    sample = index.to_frame(index=False).assign(IS=rng.normal(size=len(index)) + shift)
    return reference, sample


def meltron(
    rscript, tmp_path, reference, sample, intervals, *,
    direction="decondensation", n_tests=1000, cores=1, name="out.tsv",
    check=True, extra=(),
):
    paths = {key: tmp_path / f"{key}.tsv" for key in ("ref", "inp", "intervals")}
    reference.to_csv(paths["ref"], sep="\t", index=False, na_rep="NA")
    sample.to_csv(paths["inp"], sep="\t", index=False, na_rep="NA")
    pd.DataFrame(intervals, columns=["chrom", "start", "end", "ID"]).to_csv(
        paths["intervals"], sep="\t", index=False
    )
    output = tmp_path / name
    command = [
        rscript, str(MELTRON_R),
        "--referenceIS", str(paths["ref"]), "--inputIS", str(paths["inp"]),
        "--genomicIntervals", str(paths["intervals"]), "--outfile", str(output),
        "--comparison", direction, "--cores", str(cores), *extra,
    ]
    if n_tests is not None:
        command += ["--n-tests", str(n_tests)]
    result = subprocess.run(
        command, text=True, capture_output=True, check=False,
        env=r_environment(rscript),
    )
    if check:
        assert result.returncode == 0, result.stderr
    return result, output


def expected_rows(reference, sample, intervals, direction, n_tests):
    """Score every interval from a full scan, independently of the R code."""
    table = reference.merge(
        sample, on=["chrom", "viewpoint", "IS_distance"], how="outer",
        suffixes=("_ref", "_inp"),
    )
    rows = []
    for chrom, start, end, name in intervals:
        first = start // RESOLUTION * RESOLUTION
        last = -(-end // RESOLUTION) * RESOLUTION
        hit = table[
            table["chrom"].eq(chrom) & table["viewpoint"].ge(first)
            & table["viewpoint"].lt(last)
        ]
        expected = (last - first) // RESOLUTION * len(SCALES)
        missing = expected - len(hit)
        lost = [(missing + hit[c].isna().sum()) / expected for c in ("IS_ref", "IS_inp")]
        score = math.nan
        if max(lost) <= 0.5:
            x, y = (np.sort(hit[c].dropna()) for c in ("IS_ref", "IS_inp"))
            grid = np.concatenate([x, y])
            gap = (
                np.searchsorted(x, grid, side="right") / len(x)
                - np.searchsorted(y, grid, side="right") / len(y)
            )
            d = max(0.0, (gap if direction == "condensation" else -gap).max())
            log_p = 2 * len(x) * len(y) / (len(x) + len(y)) * d**2 / math.log(10)
            score = max(0.0, log_p - math.log10(n_tests))
        rows.append((chrom, first, last, name, score, *lost))
    return rows


def test_aligned_ends_are_half_open(rscript, tmp_path):
    intervals = [
        ("chr1", 0, 100000, "a"), ("chr1", 100000, 200000, "b"),
        ("chr1", 700000, 799000, "c"), ("chr1", 700000, 800000, "d"),
    ]
    _, output = meltron(rscript, tmp_path, *is_tables(), intervals)
    table = pd.read_csv(output, sep="\t")

    assert table["start"].tolist() == [0, 100000, 700000, 700000]
    assert table["end"].tolist() == [100000, 200000, 800000, 800000]
    assert (table["end"] - table["start"]).div(RESOLUTION).tolist() == [25] * 4
    # Bin 199 is the last one, so an extra bin would show up as missing values.
    assert table["perc_na_or_missing_ref"].eq(0).all()
    assert table["perc_na_or_missing_inp"].eq(0).all()


def test_coordinates_are_written_as_plain_integers(rscript, tmp_path):
    intervals = [
        ("chr1", 100000, 200000, "a"), ("chr1", 400000, 800000, "b"),
        ("chr1", 2147400000, 2147483647, "past_int32"),
    ]
    _, output = meltron(rscript, tmp_path, *is_tables(), intervals)
    rows = [line.split("\t") for line in output.read_text().splitlines()]

    assert "e+" not in output.read_text()
    assert [row[1:3] for row in rows[1:]] == [
        ["100000", "200000"], ["400000", "800000"], ["2147400000", "2147484000"],
    ]
    assert rows[3][4] == "NA"


def test_cores_argument_sets_threads_without_changing_the_output(rscript, tmp_path):
    intervals = [("chr1", i * 20000, i * 20000 + 100000, f"i{i}") for i in range(30)]
    outputs = {}
    for cores in (1, 4):
        result, output = meltron(
            rscript, tmp_path, *is_tables(-0.6), intervals, cores=cores,
            name=f"cores{cores}.tsv",
        )
        assert f"data.table threads: {cores}\n" in result.stdout + result.stderr
        outputs[cores] = output.read_bytes()

    assert outputs[1] == outputs[4]


@pytest.mark.parametrize("direction", ["decondensation", "condensation"])
def test_keyed_lookup_matches_a_full_scan(rscript, tmp_path, direction):
    reference, sample = is_tables(-0.4 if direction == "decondensation" else 0.4)
    other_reference, other_sample = is_tables(0.0, seed=5, chrom="chr2")
    reference = pd.concat([reference, other_reference], ignore_index=True)
    sample = pd.concat([sample, other_sample], ignore_index=True)
    reference.loc[reference["viewpoint"].between(200000, 260000), "IS"] = np.nan
    sample = sample.drop(sample.index[90:170])
    # Unsorted input rows must not matter.
    sample = sample.sample(frac=1, random_state=3)
    intervals = [
        (chrom, start, start + width, f"{chrom}_{start}_{width}")
        for chrom in ("chr1", "chr2", "chr3")
        for start in range(0, 700000, 37000)
        for width in (50000, 100000)
    ]
    _, output = meltron(
        rscript, tmp_path, reference, sample, intervals, direction=direction,
        n_tests=3,
    )
    table = pd.read_csv(output, sep="\t")
    expected = expected_rows(reference, sample, intervals, direction, 3)

    assert table.columns.tolist() == [
        "chrom", "start", "end", "ID", SCORE_COLUMN[direction],
        "perc_na_or_missing_ref", "perc_na_or_missing_inp",
    ]
    assert table.iloc[:, :4].values.tolist() == [list(row[:4]) for row in expected]
    values = np.array([row[4:] for row in expected], dtype=float)
    np.testing.assert_allclose(
        table.iloc[:, 4:].to_numpy(dtype=float), values, atol=0.00501, rtol=0
    )
    assert np.isnan(values[:, 0]).any() and (values[:, 0] > 1).any()


def test_score_matches_the_asymptotic_ks_test_of_r(rscript, tmp_path):
    reference, sample = is_tables(-0.5)
    intervals = [("chr1", 0, 400000, "a")]
    _, output = meltron(rscript, tmp_path, reference, sample, intervals, n_tests=1)
    code = (
        f'x <- read.delim("{tmp_path}/ref.tsv"); y <- read.delim("{tmp_path}/inp.tsv");'
        'p <- ks.test(x$IS[x$viewpoint < 4e5], y$IS[y$viewpoint < 4e5],'
        ' alternative = "less", exact = FALSE)$p.value; cat(-log10(p))'
    )
    reference_score = subprocess.run(
        [rscript, "-e", code], text=True, capture_output=True, check=True,
        env=r_environment(rscript),
    ).stdout

    score = pd.read_csv(output, sep="\t")["melting_score"].item()
    assert score > 1
    assert score == pytest.approx(float(reference_score), abs=0.00501)


def test_score_does_not_depend_on_the_other_intervals(rscript, tmp_path):
    tables = is_tables(-1.5)
    target = ("chr1", 100000, 200000, "target")
    others = [("chr1", i * 4000, i * 4000 + 100000, f"o{i}") for i in range(99)]
    _, alone = meltron(rscript, tmp_path, *tables, [target], name="alone.tsv")
    _, together = meltron(
        rscript, tmp_path, *tables, [*others[:50], target, *others[50:]],
        name="together.tsv",
    )
    alone = alone.read_text().splitlines()[1]

    assert float(alone.split("\t")[4]) > 0
    assert alone in together.read_text().splitlines()


def test_separated_distributions_score_finite_and_grow_with_size(rscript, tmp_path):
    intervals = [("chr1", 0, n * RESOLUTION, f"n{n}") for n in (25, 50, 100, 200)]
    _, output = meltron(rscript, tmp_path, *is_tables(-50.0), intervals, n_tests=90000)
    scores = pd.read_csv(output, sep="\t")["melting_score"]

    assert np.isfinite(scores).all()
    assert scores.is_monotonic_increasing and scores.is_unique
    # D = 1 with m = n = 400 values: 400 / ln(10) - log10(90000).
    assert scores.iloc[-1] == pytest.approx(400 / math.log(10) - math.log10(90000), abs=0.006)
    assert "Inf" not in output.read_text()


def test_no_difference_scores_zero_and_missing_data_scores_na(rscript, tmp_path):
    reference, _ = is_tables()
    intervals = [("chr1", 0, 100000, "same"), ("chr9", 0, 100000, "absent")]
    _, output = meltron(rscript, tmp_path, reference, reference, intervals)

    assert [line.split("\t")[4] for line in output.read_text().splitlines()[1:]] == [
        "0.00", "NA",
    ]


@pytest.mark.parametrize(
    ("start", "end"), [(0, 0), (100000, 100000), (1000, 1000), (-1, 4000), (8000, 4000)]
)
def test_invalid_intervals_are_rejected(rscript, tmp_path, start, end):
    result, _ = meltron(
        rscript, tmp_path, *is_tables(), [("chr1", 0, 4000, "ok"), ("chr1", start, end, "bad")],
        check=False,
    )
    assert result.returncode != 0
    assert "0 <= start < end" in result.stderr


@pytest.mark.parametrize(
    ("intervals", "n_tests"),
    [([], 1000), ([], 0), ([("chr1", 0, 100000, "a")], 0)],
)
@pytest.mark.parametrize("direction", ["decondensation", "condensation"])
def test_nothing_to_test_writes_a_header_only_table(
    rscript, tmp_path, intervals, n_tests, direction
):
    _, output = meltron(
        rscript, tmp_path, *is_tables(), intervals, n_tests=n_tests, direction=direction
    )
    assert output.read_text().splitlines() == [
        "\t".join([
            "chrom", "start", "end", "ID", SCORE_COLUMN[direction],
            "perc_na_or_missing_ref", "perc_na_or_missing_inp",
        ])
    ]


def test_n_tests_is_required(rscript, tmp_path):
    result, _ = meltron(
        rscript, tmp_path, *is_tables(), [("chr1", 0, 100000, "a")], n_tests=None,
        check=False,
    )
    assert result.returncode != 0
    assert "--n-tests" in result.stderr


def run_wrapper(rscript, tmp_path, *arguments):
    reference, sample = is_tables(-0.6)
    reference.to_csv(tmp_path / "a.tsv", sep="\t", index=False)
    sample.to_csv(tmp_path / "b.tsv", sep="\t", index=False)
    (tmp_path / "intervals.tsv").write_text(
        "chrom\tstart\tend\tID\nchr1\t0\t100000\ta\n"
    )
    env = r_environment(rscript) if rscript else dict(os.environ)
    return subprocess.run(
        [
            sys.executable, str(RUNNER), "--is-a", "a.tsv", "--is-b", "b.tsv",
            "--genomic-intervals", "intervals.tsv", "--outfile", "scores.tsv",
            "--comparison-direction", "decondensation", *arguments,
        ],
        cwd=tmp_path, env=env, text=True, capture_output=True, check=False,
    )


def test_wrapper_runs_from_any_directory_and_reads_the_screen_file(rscript, tmp_path):
    """tmp_path has no env/Meltron, like a checkout without the submodule."""
    (tmp_path / "screen.json").write_text(json.dumps({"n_tests": 1000}))
    from_file = run_wrapper(
        rscript, tmp_path, "--screen-json", "screen.json", "--cores", "2"
    )
    assert from_file.returncode == 0, from_file.stderr
    first = (tmp_path / "scores.tsv").read_bytes()
    from_value = run_wrapper(rscript, tmp_path, "--n-tests", "1000", "--cores", "1")
    assert from_value.returncode == 0, from_value.stderr

    assert first == (tmp_path / "scores.tsv").read_bytes()
    assert len(first.splitlines()) == 2


def test_wrapper_requires_the_number_of_tests(tmp_path):
    result = run_wrapper(None, tmp_path)
    assert result.returncode == 2
    assert "--n-tests" in result.stderr


def test_entry_points_use_the_vendored_script():
    vendored = "scripts/vendor/meltron/Meltron.R"
    rule = (REPO / "rules" / "meltron.smk").read_text()
    inputs = rule[rule.index("    input:"):rule.index("    output:")]
    assert vendored in inputs
    assert "--screen-json" in rule
    for path in ("rules/meltron.smk", "scripts/run_meltron.py", "run_snakemake.sh"):
        assert "env/Meltron/" not in (REPO / path).read_text(), path
