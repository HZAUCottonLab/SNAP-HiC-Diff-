"""Choosing the insulation backend, and refusing output folders that hold results of the other one."""
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import sys
from types import SimpleNamespace

import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
import compute_is_banded as banded
import cworld_is_backend
import merge_is_banded
from cworld_is_backend import InvalidRecord, MixedBackendError, check_output_root, covered_files, parse_backend
from cworld_is_config import ConfigError


def config(**extra):
    return {"meltron": {"cworld_is": extra}}


def test_missing_key_is_reference_and_other_values_are_errors():
    assert parse_backend(config()) == "reference"
    assert parse_backend(config(backend="reference")) == "reference"
    assert parse_backend(config(backend="banded")) == "banded"
    for wrong in ("Banded", "", None, True, 1, ["banded"]):
        with pytest.raises(ConfigError):
            parse_backend(config(backend=wrong))


DISTANCES = (32000, 60000)


@pytest.fixture(autouse=True)
def no_waiting(monkeypatch):
    monkeypatch.setattr(cworld_is_backend, "SECOND_LOOK_S", 0, raising=False)


def reference_results(root, sample="s", chrom="c", merged=True):
    """The files Perl leaves for one chromosome, and the merged table."""
    folder = root / "cworld_insulation" / sample
    folder.mkdir(parents=True, exist_ok=True)
    names = [banded.bedgraph_name(f"{sample}__{chrom}", d, 2, 4000) for d in DISTANCES]
    for name in names:
        for suffix in ("", ".boundaries", ".boundaries.bed", ".bedGraph"):
            (folder / name.replace(".bedGraph", suffix)).write_text("x\n")
    (folder / f"{sample}__{chrom}.is_manifest.tsv").write_text(
        "".join(f"{d}\t{name}\n" for d, name in zip(DISTANCES, names)))
    if merged:
        (root / "IS" / sample).mkdir(parents=True, exist_ok=True)
        (root / "IS" / sample / f"{sample}_IS.tsv").write_text("x\n")


def banded_results(root, sample="s", chroms=("c",), merged=True, value=""):
    """What compute_is_banded.py and merge_is_banded.py write, from short made-up rows."""
    root.mkdir(parents=True, exist_ok=True)
    cool = root / "input.cool"
    cool.write_text("x")
    for number, chrom in enumerate(chroms):
        prefix = root / "cworld_insulation" / sample / f"{sample}__{chrom}"
        found = [{"distance": d, "w": 1, "k": 2, "rows": f"{chrom}\t0\t4000\t0.{number}{value}\n{chrom}\t4000\t8000\tNA\n"}
                 for d in DISTANCES]
        args = SimpleNamespace(cool=cool, chrom=chrom, expected_bin_size=4000, ids_divisor=2)
        files = banded.render(prefix, found, 2, 4000)
        banded.write(prefix, files, banded.make_record(args, sample, 2, found, files))
    if merged:
        done = merge(root, sample, chroms)
        assert done.returncode == 0, done.stderr


def merge(root, sample="s", chroms=("c",)):
    return subprocess.run([sys.executable, "-B", str(REPO / "scripts/merge_is_banded.py"), "--sample", sample, "--chroms",
                           *chroms, "--outdir", str(root), "--is-distances", ",".join(map(str, DISTANCES)),
                           "--expected-bin-size", "4000"], capture_output=True, text=True)


def refused(root, backend, *words):
    with pytest.raises(MixedBackendError, match="new output folder") as error:
        check_output_root(root, backend)
    assert all(word in str(error.value) for word in words), error.value


def test_each_backend_accepts_an_empty_root_and_its_own_results(tmp_path):
    for backend in ("reference", "banded"):
        check_output_root(tmp_path / "none", backend)
    reference_results(tmp_path / "perl")
    check_output_root(tmp_path / "perl", "reference")
    banded_results(tmp_path / "new", chroms=("c", "d"))
    check_output_root(tmp_path / "new", "banded")


@pytest.mark.parametrize("merged", [False, True])
def test_each_backend_refuses_the_results_of_the_other(tmp_path, merged):
    reference_results(tmp_path / "perl", merged=merged)
    refused(tmp_path / "perl", "banded")
    banded_results(tmp_path / "new", merged=merged)
    refused(tmp_path / "new", "reference")


def test_reference_refuses_any_record_even_an_unreadable_one(tmp_path):
    for number, place in enumerate(("cworld_insulation/s/s__c.backend.json", "IS/s/s_IS.backend.json")):
        root = tmp_path / str(number)
        reference_results(root)
        (root / place).write_text("")
        refused(root, "reference", place)


def test_banded_refuses_a_single_output_of_unknown_origin(tmp_path):
    reference_results(tmp_path / "perl")
    for number, path in enumerate(sorted(p for p in (tmp_path / "perl").rglob("*") if p.is_file())):
        root = tmp_path / str(number)
        copy = root / path.relative_to(tmp_path / "perl")
        copy.parent.mkdir(parents=True)
        copy.write_bytes(path.read_bytes())
        refused(root, "banded", copy.name)


@pytest.mark.parametrize("text", ["", "{}", "[]", '{"backend": "banded"}', '{"backend": "reference"}', "not json"])
def test_a_record_without_valid_content_does_not_count(tmp_path, text):
    reference_results(tmp_path, merged=False)
    (tmp_path / "cworld_insulation/s/s__c.backend.json").write_text(text)
    refused(tmp_path, "banded")


@pytest.mark.parametrize("key, value", [
    ("backend", "reference"), ("contract", "cworld-is-v0"), ("sample", "t"), ("chrom", "d"), ("distances", []),
    ("distances", None), ("resolution", 5000), ("ids_divisor", 1), ("ids_divisor", 0)])
def test_every_part_of_a_record_is_checked(tmp_path, key, value):
    banded_results(tmp_path, merged=False)
    path = tmp_path / "cworld_insulation/s/s__c.backend.json"
    path.write_text(json.dumps({**json.loads(path.read_text()), key: value}))
    refused(tmp_path, "banded", path.name)


def test_a_record_has_to_match_its_files(tmp_path):
    def shorter(folder):
        path = folder / banded.bedgraph_name("s__c", DISTANCES[1], 2, 4000)
        path.write_text(path.read_text()[:-3])

    def missing(folder):
        (folder / banded.bedgraph_name("s__c", DISTANCES[0], 2, 4000)).unlink()

    def other_manifest(folder):
        path = folder / "s__c.is_manifest.tsv"
        path.write_text("".join(reversed(path.read_text().splitlines(keepends=True))))

    for damage in (shorter, missing, other_manifest):
        root = tmp_path / damage.__name__
        banded_results(root, merged=False)
        damage(root / "cworld_insulation/s")
        refused(root, "banded")


def test_one_chromosome_does_not_vouch_for_another_or_for_the_merged_table(tmp_path):
    banded_results(tmp_path / "a", merged=False)
    reference_results(tmp_path / "a", chrom="d", merged=False)
    refused(tmp_path / "a", "banded", "s__d")
    banded_results(tmp_path / "b", merged=False)
    (tmp_path / "b/IS/s").mkdir(parents=True)
    (tmp_path / "b/IS/s/s_IS.tsv").write_text("x\n")
    refused(tmp_path / "b", "banded", "s_IS.tsv")
    # Nor does the record of another table, or one sample for another.
    banded_results(tmp_path / "c")
    (tmp_path / "c/IS/s/s_IS.tsv").write_text("x\n")
    refused(tmp_path / "c", "banded", "s_IS.tsv")
    banded_results(tmp_path / "d")
    reference_results(tmp_path / "d", sample="t")
    refused(tmp_path / "d", "banded", "t")


def test_files_that_a_running_job_is_renaming_are_not_an_error(tmp_path, monkeypatch):
    banded_results(tmp_path, merged=False)
    record = tmp_path / "cworld_insulation/s/s__c.backend.json"
    text = record.read_text()
    record.unlink()
    monkeypatch.setattr(cworld_is_backend.time, "sleep", lambda _: record.write_text(text))
    check_output_root(tmp_path, "banded")
    (tmp_path / "cworld_insulation/s/.s__c.is_manifest.tsv.tmp.1").write_text("half")
    check_output_root(tmp_path, "banded")


def test_merge_writes_the_reference_table_and_its_record(tmp_path):
    banded_results(tmp_path, chroms=("c", "d"))
    folder = tmp_path / "IS/s"
    assert sorted(p.name for p in folder.iterdir()) == ["s_IS.backend.json", "s_IS.tsv"]
    done = subprocess.run([sys.executable, "-B", str(REPO / "scripts/convert_cworld_IS_to_meltron_IS.py"), "--sample", "s",
                           "--chroms", "c", "d", "--manifests",
                           *(str(tmp_path / f"cworld_insulation/s/s__{c}.is_manifest.tsv") for c in "cd"), "--outdir",
                           str(tmp_path / "plain"), "--is-distances", ",".join(map(str, DISTANCES)),
                           "--expected-bin-size", "4000"], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    table = (folder / "s_IS.tsv").read_bytes()
    assert table == (tmp_path / "plain/IS/s/s_IS.tsv").read_bytes()
    record = json.loads((folder / "s_IS.backend.json").read_text())
    assert record["sha256"] == hashlib.sha256(table).hexdigest() and list(record["chroms"]) == ["c", "d"]
    assert merge(tmp_path, chroms=("c", "d")).returncode == 0            # can be repeated


def test_merge_needs_a_valid_record_for_every_chromosome(tmp_path):
    def no_record(folder):
        for path in folder.glob("s__d*"):
            path.unlink()

    def same_size_other_value(folder):
        path = folder / banded.bedgraph_name("s__d", DISTANCES[0], 2, 4000)
        path.write_text(path.read_text().replace("0.1", "0.2"))

    def no_manifest(folder):
        (folder / "s__d.is_manifest.tsv").unlink()

    for damage in (no_record, same_size_other_value, no_manifest):
        root = tmp_path / damage.__name__
        banded_results(root, chroms=("c", "d"), merged=False)
        damage(root / "cworld_insulation/s")
        done = merge(root, chroms=("c", "d"))
        assert done.returncode == 1 and "s__d" in done.stderr
        assert not [p for p in root.glob("IS/s/*") if p.is_file()]


def killed_at(step, action):
    """Run `action` in a child that dies, without any clean-up, before its change number `step` to a visible file.

    True if it died, False if it finished first."""
    child = os.fork()
    if child:
        code = os.waitstatus_to_exitcode(os.waitpid(child, 0)[1])
        assert code in (0, 9), code
        return code == 9
    try:
        changes, replace, unlink = [], os.replace, os.unlink

        def counted(change, path, target):
            if not os.path.basename(target).startswith(".") and os.path.exists(path):
                changes.append(target)
                if len(changes) == step:
                    os._exit(9)
            return change()
        os.replace = lambda a, b: counted(lambda: replace(a, b), a, b)
        os.unlink = lambda path, **more: counted(lambda: unlink(path, **more), path, path)
        Path.unlink = lambda path, missing_ok=False: os.unlink(path) if path.exists() or not missing_ok else None
        action()
        os._exit(0)
    except BaseException as error:
        print(f"{type(error).__name__}: {error}", file=sys.stderr, flush=True)
        os._exit(1)


def contents(root):
    return {path.relative_to(root): path.read_bytes() for step in ("cworld_insulation", "IS")
            for path in (root / step).rglob("*") if path.is_file() and not path.name.startswith(".")}


@pytest.mark.parametrize("before", ["nothing", "same", "other"])
def test_a_run_killed_at_any_step_is_repeated_without_help(tmp_path, before):
    """`before`: what the folder held, nothing, the same results, or results of other sizes."""
    root, record = tmp_path / "root", Path("cworld_insulation/s/s__c.backend.json")
    if before != "nothing":
        banded_results(root, merged=False, value="77" if before == "other" else "")
    # The new files: record, bedGraphs, manifest. Old ones are removed first, except the record, which is replaced.
    changes = len(DISTANCES) + 2 + (0 if before == "nothing" else len(DISTANCES) + 1)
    for step in range(1, changes + 1):
        copy = tmp_path / str(step)
        subprocess.run(["cp", "-r", str(root), str(copy)] if root.exists() else ["mkdir", str(copy)], check=True)
        old = contents(copy)
        assert killed_at(step, lambda: banded_results(copy, merged=False))
        check_output_root(copy, "banded")
        if contents(copy) != old:
            with pytest.raises(InvalidRecord):
                covered_files(copy / record, contents=True)
            args = SimpleNamespace(outdir=copy, sample="s", chroms=["c"])
            with pytest.raises(InvalidRecord):
                merge_is_banded.merge(args)
            assert not (copy / "IS").exists()
        if contents(copy):
            refused(copy, "reference", record.name)
        # Something the banded backend did not write is still refused beside the unfinished files.
        for name in ("s__c.log", "s__d.is_manifest.tsv", banded.bedgraph_name("s__c", 92000, 2, 4000)):
            foreign = copy / "cworld_insulation/s" / name
            foreign.write_text("x\n")
            refused(copy, "banded", name)
            foreign.unlink()
        banded_results(copy, merged=False)
        fresh = tmp_path / f"{step}_fresh"
        banded_results(fresh, merged=False)
        assert {path.name for path in contents(copy)} == {path.name for path in contents(fresh)}
        assert covered_files(copy / record, contents=True) == {copy / path for path in contents(copy)}
    assert not killed_at(changes + 1, lambda: banded_results(root, merged=False))


def test_unfinished_files_need_the_recorded_size(tmp_path):
    assert killed_at(3, lambda: banded_results(tmp_path, merged=False))
    (path,) = (tmp_path / "cworld_insulation/s").glob("*.bedGraph")
    path.write_text("x\n")
    refused(tmp_path, "banded", path.name)


def test_a_merge_killed_at_any_step_is_repeated_without_help(tmp_path):
    banded_results(tmp_path, chroms=("c", "d"))
    # A table and record of other sizes, as an earlier merge of one chromosome leaves them.
    table = tmp_path / "IS/s/s_IS.tsv"
    args = SimpleNamespace(outdir=tmp_path, sample="s", chroms=["c", "d"], log=None, expected_bin_size=4000,
                           is_distances=",".join(map(str, DISTANCES)))
    for step in (1, 2, 3):
        assert merge(tmp_path, chroms=("c",)).returncode == 0
        assert killed_at(step, lambda: merge_is_banded.merge(args))
        check_output_root(tmp_path, "banded")
        assert step == 1 or not table.exists()
        assert merge(tmp_path, chroms=("c", "d")).returncode == 0
        covered_files(table.with_name("s_IS.backend.json"), contents=True)


def dry_run(tmp_path, backend):
    work = tmp_path / "work"
    (work / "data").mkdir(parents=True)
    (work / "config").mkdir()
    (work / "Snakefile").write_bytes((REPO / "Snakefile").read_bytes())
    (work / "config/benchmark_sample_units.tsv").symlink_to(REPO / "config/benchmark_sample_units.tsv")
    for name in ("scripts", "rules", "env"):
        (work / name).symlink_to(REPO / name)
    out = tmp_path / "out"
    settings = yaml.safe_load((REPO / "config/config.yaml").read_text())
    settings.update(outdir=str(out), tmpdir=str(tmp_path / "tmp"))
    settings["tad"]["enabled"] = settings["is_boundary_annotation"]["enabled"] = False
    settings["locus_heatmap"]["enabled"] = False
    if backend:
        settings["meltron"]["cworld_is"]["backend"] = backend
    (work / "config/config.yaml").write_text(yaml.safe_dump(settings))
    (work / "config/chroms.yaml").write_text("chroms: [HC04_A01, HC04_A02]\n")
    cool = work / "data/s.mcool"
    cool.touch()
    for table in ("manifest.tsv", "manifest_mcool.tsv"):
        (work / "data" / table).write_text(f"sample_id\tcool_uri\tassembly\ns\t{cool}\tHC04\n")
    (work / "data/window_compare_pairs.yaml").write_text("comparisons: []\n")
    marks = out / "logs/convert_to_mcool"
    marks.mkdir(parents=True, exist_ok=True)
    done = subprocess.run(["snakemake", "-n", "-p", "--rerun-triggers", "mtime", "--configfile", "config/config.yaml",
                           "--", str(out / "IS/s/s_IS.tsv")], cwd=work, capture_output=True, text=True)
    return done.returncode, done.stdout + done.stderr


@pytest.mark.parametrize("backend, script, other", [
    (None, "matrix2insulation.pl", "compute_is_banded.py"), ("reference", "matrix2insulation.pl", "compute_is_banded.py"),
    ("banded", "compute_is_banded.py", "matrix2insulation.pl")])
def test_each_backend_plans_its_own_program(tmp_path, backend, script, other):
    code, plan = dry_run(tmp_path, backend)
    assert code == 0, plan
    assert plan.count(script) == 2 and other not in plan
    rule = "compute_IS_chrom_banded" if backend == "banded" else "compute_IS_chrom"
    assert re.search(rf"^\s*{rule}\s+2\s*$", plan, re.M), plan
    merge_rule = "merge_IS_banded" if backend == "banded" else "merge_IS"
    assert re.search(rf"^\s*{merge_rule}\s+1\s*$", plan, re.M), plan


def test_workflow_stops_on_an_invalid_backend_and_on_a_mixed_folder(tmp_path):
    code, plan = dry_run(tmp_path / "a", "fast")
    assert code != 0 and "backend" in plan
    reference_results(tmp_path / "b/out")
    code, plan = dry_run(tmp_path / "b", "banded")
    assert code != 0 and "new output folder" in plan


def test_workflow_plans_an_interrupted_chromosome_again(tmp_path):
    """Killed while publishing, or while Snakemake removes the declared outputs, in their order, before a rerun."""
    out, chroms = tmp_path / "a/out", ("HC04_A01", "HC04_A02")
    assert killed_at(3, lambda: banded_results(out, chroms=chroms[:1], merged=False))
    assert len(contents(out)) == 2
    code, plan = dry_run(tmp_path / "a", "banded")
    assert code == 0, plan
    assert re.search(r"^\s*compute_IS_chrom_banded\s+2\s*$", plan, re.M), plan
    listed = re.search(rf"^\s*output: (.*/s__{chroms[0]}\.is_manifest\.tsv.*)$", plan, re.M)[1].split(", ")
    root = tmp_path / "b/out"
    banded_results(root, chroms=chroms[:1], merged=False)
    for name in listed:
        path = root / Path(name).relative_to(out)
        path.unlink(missing_ok=True)
        check_output_root(root, "banded")
    assert not contents(root)
