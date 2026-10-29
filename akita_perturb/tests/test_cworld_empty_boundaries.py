"""CWorld compatibility regressions; run with CWorld Perl dependencies on compute.

Set AKITA_CWORLD_REAL_DATA=1 to include existing benchmark matrices. Before the
launcher exists, run the same assertions against upstream to reproduce the bug.
"""
import csv
import os
from pathlib import Path
import subprocess

import pytest

REPO = Path(__file__).resolve().parents[2]
CWORLD = REPO / "env/cworld-dekker"
VENDOR = CWORLD / "scripts/perl/matrix2insulation.pl"
LAUNCHER = REPO / "akita_perturb/scripts/cworld_insulation_compat.pl"


def run_perl(script, *args, compat=True):
    command = ["perl", "-I", str(CWORLD / "lib")]
    if compat and LAUNCHER.exists():
        command.append(str(LAUNCHER))
    return subprocess.run(command + [str(script), *map(str, args)],
                          capture_output=True, text=True, timeout=180)


def fixture_script(tmp_path, body):
    script = tmp_path / "fixture.pl"
    script.write_text("use strict; use warnings; use cworld::dekker;\n" + body)
    return script


def test_empty_boundary_summary_is_na(tmp_path):
    script = fixture_script(tmp_path, '''
sub detectInsulationBoundaries {
    my @strength = (); my @directionality = ();
    my $strength = listStats(\\@strength);
    my $directionality = listStats(\\@directionality);
    print join("\\t", map { $strength->{$_} } qw(mean median variance stdev iqr iqrMean iqrStdev iqrVariance));
    print "\\t", $directionality->{mean}, "\\n";
}
detectInsulationBoundaries();
''')
    result = run_perl(script)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip().split("\t") == ["NA"] * 9


def test_empty_directionality_with_nonempty_strength_is_na(tmp_path):
    script = fixture_script(tmp_path, '''
sub detectInsulationBoundaries {
    my @strength = (1, 2, 3); my @directionality = ();
    print listStats(\\@strength)->{mean}, "\\t", listStats(\\@directionality)->{mean}, "\\n";
}
detectInsulationBoundaries();
''')
    result = run_perl(script)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "2\tNA"


@pytest.mark.parametrize("body", [
    'my @values = (); listStats(\\@values);',
    'sub other { my @v = (); listStats(\\@v); } sub detectInsulationBoundaries { other(); } detectInsulationBoundaries();',
    'sub detectInsulationBoundaries { my @v = ("NA"); listStats(\\@v); } detectInsulationBoundaries();',
])
def test_invalid_statistics_still_fail(tmp_path, body):
    result = run_perl(fixture_script(tmp_path, body))
    assert result.returncode != 0
    assert "EMPTY" in result.stderr or "found null" in result.stderr


def test_original_script_path_arguments_and_exit_are_preserved(tmp_path):
    script = fixture_script(tmp_path, 'print "$0\\n", join("\\n", @ARGV), "\\n"; exit 7;')
    result = run_perl(script, "a b", "--is", "278528")
    assert result.returncode == 7
    assert result.stdout.splitlines() == [str(script), "a b", "--is", "278528"]


def test_vendor_missing_input_still_fails(tmp_path):
    result = run_perl(VENDOR, "-i", tmp_path / "missing.matrix", "-o", tmp_path / "invalid")
    assert result.returncode != 0
    assert "does not exist" in result.stderr


REAL = pytest.mark.skipif(os.environ.get("AKITA_CWORLD_REAL_DATA") != "1",
                          reason="requires existing benchmark matrices and compute node")


def run_matrix(tmp_path, sample, distance, compat=True):
    matrix = REPO / "tmp/cworld_matrix" / sample / f"{sample}__chr1.matrix.gz"
    prefix = tmp_path / ("compat" if compat else "original")
    result = run_perl(VENDOR, "-i", matrix, "-o", prefix,
                      "--is", distance, "--ids", distance // 2, compat=compat)
    return result, prefix


def output(prefix, suffix):
    if suffix == ".log":
        return prefix.with_suffix(".log")
    matches = list(prefix.parent.glob(prefix.name + "--is*" + suffix))
    assert len(matches) == 1, matches
    return matches[0]


@REAL
@pytest.mark.parametrize("sample,distance", [
    ("L00131__ctcf_insert__ctrl", 278528),
    ("L00010__identity__pert", 307200),
])
def test_real_no_boundary_matrix_outputs_insulation(tmp_path, sample, distance):
    original, _ = run_matrix(tmp_path, sample, distance, compat=False)
    assert original.returncode != 0
    assert "the list is EMPTY!" in original.stderr
    assert "main::detectInsulationBoundaries" in original.stderr
    result, prefix = run_matrix(tmp_path, sample, distance)
    assert result.returncode == 0, result.stderr
    rows = output(prefix, ".insulation.bedGraph").read_text().splitlines()[1:]
    assert rows and any(row.split("\t")[-1] != "NA" for row in rows)
    with output(prefix, ".log").open() as handle:
        stats = list(csv.DictReader((line for line in handle if not line.startswith("#")), delimiter="\t"))
    assert len(stats) == 1
    assert stats[0]["numBoundaries"] == "0"
    assert set(value for key, value in stats[0].items()
               if key.startswith("boundary")) == {"NA"}
    table = [line for line in output(prefix, ".insulation").read_text().splitlines() if not line.startswith("#")]
    assert "delta\tdeltaSquare" in table[0]
    assert any(line.split("\t")[-2] != "NA" for line in table[1:])


@REAL
def test_real_nonempty_pilot_values_are_unchanged(tmp_path):
    original, old_prefix = run_matrix(tmp_path, "L00000__ctcf_insert__ctrl", 65536, compat=False)
    result, new_prefix = run_matrix(tmp_path, "L00000__ctcf_insert__ctrl", 65536)
    assert original.returncode == 0, original.stderr
    assert result.returncode == 0, result.stderr
    for suffix, skip in [(".insulation.bedGraph", 1), (".insulation", 1), (".log", 0)]:
        before = [line for line in output(old_prefix, suffix).read_text().splitlines()[skip:] if not line.startswith("#")]
        after = [line for line in output(new_prefix, suffix).read_text().splitlines()[skip:] if not line.startswith("#")]
        assert before == after
    with output(new_prefix, ".log").open() as handle:
        assert int(next(csv.DictReader((line for line in handle if not line.startswith("#")), delimiter="\t"))["numBoundaries"]) > 0


@REAL
def test_zero_signal_matrix_remains_a_failure(tmp_path):
    """No insulation signal is distinct from a valid zero-boundary result."""
    import gzip

    sample = "L00000__ctcf_insert__ctrl"
    source = REPO / "tmp/cworld_matrix" / sample / f"{sample}__chr1.matrix.gz"
    matrix = tmp_path / "zero.matrix.gz"
    with gzip.open(source, "rt") as incoming, gzip.open(matrix, "wt") as outgoing:
        outgoing.write(next(incoming))
        for line in incoming:
            columns = line.rstrip("\n").split("\t")
            outgoing.write("\t".join([columns[0], *(["0"] * (len(columns) - 1))]) + "\n")
    for compat in (False, True):
        prefix = tmp_path / ("invalid_compat" if compat else "invalid_original")
        result = run_perl(VENDOR, "-i", matrix, "-o", prefix,
                          "--is", 65536, "--ids", 32768, compat=compat)
        assert result.returncode != 0
        assert "the list is EMPTY!" in result.stderr or "no available data points" in result.stderr
        assert not list(tmp_path.glob(prefix.name + "*.insulation.bedGraph"))
