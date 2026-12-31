"""Checks of the window background from several species. No scheduler and no git.

The tests marked ``slow`` run the workflow and belong on a compute node; MULTISPECIES_SLOW=1 switches them on.
"""
from concurrent.futures import ThreadPoolExecutor
import gzip
import json
import os
from pathlib import Path
import shlex
import shutil
import subprocess
import sys
import tempfile

import cooler
import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
slow = pytest.mark.skipif(os.environ.get("MULTISPECIES_SLOW") != "1", reason="needs a compute node")
# Names that are numbers, another genome size, one chromosome that is counted but not analysed.
SIZES = {"1": 6_001_500, "2": 4_000_000, "Un": 600_000}
GAP = range(700, 745)       # bins of chromosome 1 without any contact


def row(pair_id, a, b, **changes):
    return {**dict(pair_id=pair_id, species="moss", assembly="moss1", chrom_sizes="config/chrom_sizes/hg38.sizes",
                   chroms="chr12", enzyme="DpnII", independence_group=pair_id, sample_a=a, input_a=f"/x/{a}",
                   format_a="mcool", sample_b=b, input_b=f"/x/{b}", format_b="mcool"), **changes}


def write_manifest(path, rows):
    pd.DataFrame(rows).to_csv(path, sep="\t", index=False)
    return path


# ── manifest ─────────────────────────────────────────────────────────────────

def test_the_first_scope_has_the_registered_pairs():
    import hc04_a01 as pilot
    import multispecies_background as ms
    run, groups = ms.load("first_scope")
    cotton, human = groups
    assert len(cotton.pairs) == 21 and "H1410" not in {p["unit"] for p in cotton.pairs}
    assert cotton.target == pilot.load_plan()[0]["target_cis"] == 300_000_000 and cotton.finished
    assert human.target == 403_312_127 and human.settings["backend"] == "fast"
    assert [p["unit"] for p in human.pairs] == ["HFFc6", "HCT116"]
    for group in groups:        # the same density
        assert group.target / sum(group.sizes.values()) == pytest.approx(3e8 / 2_297_180_987, rel=1e-8)
    assert len(ms.load("cotton_only")[1]) == 1


def test_the_second_scope_adds_pairs_of_the_same_density_and_length():
    import multispecies_background as ms
    run, groups = ms.load("second_scope")
    assert [(g.species, g.assembly, len(g.pairs)) for g in groups] == [
        ("cotton", "HC04", 21), ("human", "hg38", 3), ("arabidopsis", "TAIR10", 1), ("mouse", "mm10", 3)]
    everything = ms.read_manifest(REPO / run["manifest"])
    first = ms.read_manifest(REPO / "config/multispecies_pairs.tsv")
    assert len(everything) == len(first) + 6
    changed = [old["pair_id"] for old, new in zip(first, everything) if old != new]
    # Read from their pairs files, which hold the mapping quality.
    assert changed == ["HFFc6_bio1_vs_bio2", "HCT116_RAD21_UT_bio1_vs_bio2"]
    sizes = {entry["path"] for entry in ms.pilot.records(REPO / run["input_sizes"])}
    texts = [row[f"input_{side}"].split(",") for row in everything for side in "ab"
             if row[f"format_{side}"] in ms.TEXT_FORMATS]
    assert sizes == {path for files in texts for path in files}
    assert sorted(map(len, texts)) == [1] * 14 + [3, 4]
    assert set(run["leave_out"]) < {row["pair_id"] for row in everything}
    human, plant, mouse = groups[1:]
    assert plant.chroms == ["chr1", "chr2", "chr3", "chr4", "chr5"] and list(plant.source_sizes) == list("12345")
    assert (plant.target, mouse.target, human.target) == (15_559_899, 355_939_047, 403_312_127)
    for group in groups:
        assert group.target / sum(group.sizes.values()) == pytest.approx(3e8 / 2_297_180_987, rel=1e-7)
        assert 119e6 < sum(group.lengths.values()) < 134e6
    # Mouse stem cells and the progenitors made from them by the same laboratory are scored without each other.
    assert [p["unit"] for p in mouse.pairs] == ["mouse_ES_NPC_Bonev", "mouse_ES_NPC_Bonev", "mouse_P0_heart"]
    assert [g.assembly for g in ms.load("import_test")[1]] == ["TAIR10"]
    outdirs = [ms.load(name)[0]["outdir"] for name in ms.yaml.safe_load(ms.PLAN.read_text())["runs"]]
    assert len(set(outdirs)) == len(outdirs)            # so a replicate for a test is never in the folder of a full run


def test_short_chromosomes_give_windows_at_every_scale():
    import compute_gap_qc_fast as gap
    import multispecies_background as ms
    count = {}
    for group in ms.load("second_scope")[1][1:]:
        for size in (25, 125):
            found = {}
            for chrom, length in group.lengths.items():
                starts = np.arange(0, length, 4000)
                found[chrom] = gap.windows(starts, np.minimum(starts + 4000, length), 4000, size * 4000, size * 800)
                assert found[chrom][-1][1] == length        # the last windows are cut off at the chromosome end
            count[group.assembly, size] = [len(windows) for windows in found.values()]
    assert (sum(count["TAIR10", 25]), sum(count["TAIR10", 125])) == (5949, 1182) and min(count["TAIR10", 125]) == 184
    assert (count["mm10", 25], count["mm10", 125]) == ([6005], [1199])


@pytest.mark.parametrize("change, problem", [
    (dict(pair_id="p1"), "pair_id occurs twice"), (dict(sample_b="c"), "two replicates"),
    (dict(format_a="bam"), "unknown format"), (dict(chroms="chr1"), "must be the same"),
    (dict(sample_a="a"), "differently"), (dict(input_a="/x/a"), "input file occurs twice"),
    (dict(input_a="/x/8,/x/9"), "several files"), (dict(enzyme=""), "empty"),
    (dict(format_a="finished"), "must be the same")])
def test_a_faulty_manifest_is_refused(tmp_path, change, problem):
    import multispecies_background as ms
    rows = [row("p1", "a", "b"), {**row("p2", "c", "d"), **change}]
    with pytest.raises(ValueError, match=problem):
        ms.read_manifest(write_manifest(tmp_path / "pairs.tsv", rows))


def test_other_cotton_pairs_than_the_finished_run_are_refused(tmp_path):
    import multispecies_background as ms
    rows = ms.pilot.records(REPO / "config/multispecies_pairs.tsv")[1:21]
    run = {**ms.load("cotton_only")[0], "outdir": str(tmp_path)}
    with pytest.raises(ValueError, match="are not the pairs"):
        ms.make_groups(run, ms.read_manifest(write_manifest(tmp_path / "pairs.tsv", rows)))


def test_pairs_that_share_a_replicate_or_material_leave_together():
    import multispecies_background as ms
    from knn_background import exclude_units
    rows = [row("p1", "a", "b", independence_group="leaf"), row("p2", "a", "c", independence_group="leaf2"),
            row("p3", "d", "e", independence_group="root"), row("p4", "f", "g", independence_group="root"),
            row("p5", "h", "i", independence_group="stem"), row("p6", "j", "k", independence_group="ear")]
    units = ms.exclusion_units(rows, known={"i": "line7", "j": "line7"})     # known to the project as one material
    assert units["a"] == units["b"] == units["c"] == "leaf+leaf2"
    assert units["d"] == units["g"] == "root" and units["h"] == units["k"] == "ear+stem"
    pool = pd.DataFrame([{key: r[key] for key in ("pair_id", "sample_a", "sample_b")} for r in rows])
    assert list(exclude_units(pool, units, {units["a"]})[0]["pair_id"]) == ["p3", "p4", "p5", "p6"]
    assert list(exclude_units(pool, units, {units["d"]})[0]["pair_id"]) == ["p1", "p2", "p5", "p6"]


# ── balance ──────────────────────────────────────────────────────────────────

def windows(n, missing=0):
    from compute_knn_empirical_pvalue import BACKGROUND_COLUMNS
    frame = pd.DataFrame({column: np.arange(n, dtype=float) for column in BACKGROUND_COLUMNS})
    frame.loc[:missing - 1, BACKGROUND_COLUMNS[0]] = np.nan
    return frame.assign(window_id=np.arange(n))


def test_no_species_gets_more_windows_than_the_reference():
    import multispecies_background as ms

    def pair(species, name):
        return dict(species=species, pair_id=name, independence_group=name)
    tables = [(pair("cotton", f"c{i}"), windows(n, 10)) for i, n in enumerate((110, 210, 310))]
    tables += [(pair("human", f"h{i}"), windows(5000)) for i in range(2)]
    tables += [(pair("maize", f"m{i}"), windows(5000)) for i in range(6)] + [(pair("small", "s"), windows(50, 5))]
    pool, rows = ms.balanced_pool(tables, "cotton")
    used = rows.set_index("pair_id")["used"]
    # A typical cotton pair has 200 complete windows. Six maize pairs share the amount of three cotton pairs.
    assert list(used[["c0", "c1", "c2", "h0", "h1", "m0", "m5", "s"]]) == [100, 200, 300, 200, 200, 100, 100, 45]
    # Cotton enters with all rows in their order, also the incomplete ones.
    cotton = pd.concat([frame for _, frame in tables[:3]], ignore_index=True)
    pd.testing.assert_frame_equal(pool[pool["species"] == "cotton"][cotton.columns], cotton)
    taken = pool.loc[pool["pair_id"] == "h0", "window_id"].to_numpy()
    assert taken[0] == 0 and taken[-1] == 4999 and set(np.diff(taken)) <= {25, 26}      # along the whole genome
    with pytest.raises(ValueError, match="reference species"):
        ms.balanced_pool(tables[3:], "cotton")


def test_both_null_sets_of_the_locus_output_leave_the_own_unit_out(tmp_path):
    import multispecies_background as ms
    from locus_fdr import PairScores
    random = np.random.default_rng(1)

    def scored(name, unit, chrom):
        values = np.where(random.random((300, 2)) < 0.1, random.random((300, 2)), -np.inf)
        return dict(pair_id=name, unit=unit), PairScores(name, {chrom: np.ones(300, bool)}, {chrom: values})
    cotton = [scored(f"c{i}", unit, "A01") for i, unit in enumerate(("u1", "u1", "u2", "u3"))]
    table = ms.locus_outputs(cotton, [*cotton, scored("h", "u4", "chr12")], tmp_path).set_index(["null", "pair_id"])
    assert table.loc[("cotton_only", "c0"), "n_null_pairs"] == 2 and table.loc[("cotton_only", "c2"), "n_null_pairs"] == 3
    assert table.loc[("all_species", "c0"), "n_null_pairs"] == 3 and table.loc[("all_species", "c0"), "n_null_units"] == 1800
    assert len(list(tmp_path.glob("*/c?.tsv"))) == 8


# ── submission ───────────────────────────────────────────────────────────────

SUBMIT = "config/dsub_submit_multispecies_background.sh"
PROBE = """
import json, subprocess, sys
sys.path.insert(0, sys.argv[1])
from joblib import Parallel, delayed
import multispecies_background as ms
show, real = ["/usr/bin/env", "-0"], subprocess.run
seen = dict(version=ms.hictk("--version"))
ms.subprocess.run = lambda command, **options: real(show, **options)       # what hictk would get
seen["hictk"] = ms.hictk("dump")
ms.subprocess.run = real
seen["worker"] = Parallel(n_jobs=2)(delayed(subprocess.check_output)(show, text=True) for _ in range(2))[0]
print(json.dumps(seen))
"""


@slow
def test_the_time_limit_follows_the_size_of_the_pairs_files(tmp_path):
    import multispecies_background as ms
    (tmp_path / "sizes.tsv").write_text("path\tbytes\n/x/1\t20000000000\n/x/2\t10000000000\n/x/3\t1000000000\n")
    run = dict(input_sizes=str(tmp_path / "sizes.tsv"),
               sample_seconds=dict(cool=1, mcool=2, hic=3, text_per_gb=240, text_least=1800))
    limits = [ms.time_limit(run, dict(raw=raw, format=form)) for raw, form in (
        ("/x/a", "mcool"), ("/x/1,/x/2", "pairs"), ("/x/3", "validpairs"))]
    assert limits == [2, 7200, 1800]


def valid(first, second, quality=42, strands="++"):
    return "\t".join(["r", *first.split(":"), strands[0], *second.split(":"), strands[1], "300", "f", "f", str(quality),
                      "42"]) + "\n"


def text_import(ms, work, form, files):
    """The filter alone, with cat in place of hictk."""
    work.mkdir()
    done = subprocess.run(["bash", "-c", ms.TEXT_IMPORT, "import", form, "10", str(work), ms.TEXT_FILTER,
                           str(len(files)), *map(str, files), "cat"], capture_output=True, text=True)
    counts = [json.loads(path.read_text()) for path in sorted(work.glob("text_filter.*.json"))]
    return done.returncode, done.stdout, (work / "text_filter.err").read_text(), counts


def test_duplicates_need_not_be_neighbours(tmp_path):
    import multispecies_background as ms
    kept = [valid("1:50", "1:100"), valid("1:50", "1:200"), valid("1:50", "2:100"), valid("1:60", "1:100"),
            valid("2:50", "2:100")]
    lines = [kept[0], valid("1:50", "1:300", quality=9), kept[1], valid("1:50", "1:100", strands="-+"), kept[2],
             valid("1:50", "1:200"), kept[3], kept[4], valid("2:50", "2:100")]
    (tmp_path / "a").write_text("".join(lines))
    code, text, _, counts = text_import(ms, tmp_path / "work", "validpairs", [tmp_path / "a"])
    assert code == 0 and text == "".join(kept)
    assert counts == [dict(min_mapq=10, pairs_read=9, below_min_mapq=1, duplicates=3)]
    # Between two files nothing is removed, and the second may start again at the first chromosome.
    code, text, _, counts = text_import(ms, tmp_path / "work2", "validpairs", [tmp_path / "a"] * 2)
    assert code == 0 and text == "".join(kept * 2) and len(counts) == 2


def test_the_cause_of_a_refused_file_is_kept(tmp_path):
    import multispecies_background as ms
    header = "## pairs format v1.0\n#columns: readID chr1 pos1 chr2 pos2 strand1 strand2 mapq1 mapq2\n"
    good, bad, cut = (tmp_path / name for name in ("good.gz", "bad.gz", "cut.gz"))
    pair = ".\t1\t5\t1\t9\t+\t-\t10\t42\n"
    good.write_bytes(gzip.compress((header + pair).encode()))
    bad.write_bytes(gzip.compress(b"## pairs format v1.0\n" + pair.encode()))
    cut.write_bytes(good.read_bytes()[:-9])
    assert text_import(ms, tmp_path / "0", "pairs", [good, good])[:2] == (0, header + pair * 2)
    for number, (files, problem) in enumerate((([good, bad], f"{bad}: no mapping quality in line 2"),
                                               ([bad, good], f"{bad}: no mapping quality in line 2"),
                                               ([good, cut], f"{cut}: unexpected end of file"),
                                               ([cut, good], f"{cut}: unexpected end of file"),
                                               ([good, tmp_path / "none.gz"], "No such file"))):
        code, _, message, _ = text_import(ms, tmp_path / f"w{number}", "pairs", files)
        assert code != 0 and problem in message


def test_the_md5_check_names_every_file(tmp_path, capsys):
    import multispecies_background as ms
    files = {name: tmp_path / name for name in ("good", "changed", "short", "unknown")}
    for number, path in enumerate(files.values()):
        path.write_text(f"file {number}")
    value = {name: ms.hashlib.md5(path.read_bytes()).hexdigest() for name, path in files.items()}
    (tmp_path / "sizes").write_text("path\tbytes\n" + "".join(
        f"{path}\t{7 if name == 'short' else 6}\n" for name, path in files.items()))
    (tmp_path / "one").write_text("dest_path\texpected_md5\n" + "".join(
        f"{files[name]}\t{md5}\n" for name, md5 in (("good", value["good"]), ("changed", "0" * 32), ("unknown", "NONE"))))
    (tmp_path / "two").write_text(f"file_path\tnotes\n{files['short']}\tsome text; MD5 {value['short']}\n")
    run = dict(outdir=str(tmp_path), input_sizes=str(tmp_path / "sizes"),
               download_manifests=[str(tmp_path / "one"), str(tmp_path / "two")])
    group = type("Group", (), dict(samples={
        "a": dict(raw=f"{files['good']},{files['changed']}", format="pairs"),
        "b": dict(raw=f"{files['short']},{files['unknown']}", format="validpairs"), "c": dict(raw="/x", format="mcool")}))
    with pytest.raises(SystemExit):
        ms.check_md5(run, [group], 2)
    found = {Path(path).name: (state, note) for state, note, path in (
        line.split("\t") for line in (tmp_path / "md5.tsv").read_text().splitlines())}
    assert found == dict(good=("OK", value["good"]), changed=("FAILED", value["changed"]),
                         short=("FAILED", "6 of 7 bytes"), unknown=("NO_EXPECTED_MD5", value["unknown"]))
    assert "4 files: 2 FAILED, 1 NO_EXPECTED_MD5, 1 OK" in capsys.readouterr().out


def test_a_replicate_is_submitted_alone_only_once_and_only_for_a_test(tmp_path):
    shutil.copytree(REPO / "config", tmp_path / "repo/config")
    (tmp_path / "repo/scripts").symlink_to(REPO / "scripts", target_is_directory=True)
    plan = tmp_path / "repo/config/multispecies_background.yaml"
    plan.write_text(plan.read_text().replace("/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/outputs", str(tmp_path)))
    out, stub = tmp_path / "multispecies_bg_test_import", tmp_path / "stub"
    (out / "logs/dsub").mkdir(parents=True)
    (out / "logs/dsub/submitted.tsv").write_text("20000001\tsample_Arabidopsis_WT_bio1\t\n")
    stub.mkdir()
    (stub / "dsub").write_text(f"#!/bin/sh\ntouch {stub}/called\n")
    (stub / "dsub").chmod(0o755)
    for run, sample, problem in (("second_scope", "Arabidopsis_WT_bio1", "only for runs with test: true"),
                                 ("first_scope", "HFFc6_bio1", "only for runs with test: true"),
                                 ("import_test", "Arabidopsis_WT_bio1", "already submitted")):
        done = subprocess.run(["bash", str(tmp_path / "repo" / SUBMIT), "--sample", run, sample], capture_output=True,
                              text=True, env={"PATH": f"{stub}:/usr/bin:/bin", "HOME": str(tmp_path)})
        assert done.returncode == 2 and problem in done.stderr
    assert not (stub / "called").exists() and not (tmp_path / "multispecies_bg_second_scope").exists()


def test_the_submitting_shell_reaches_neither_hictk_nor_a_worker(tmp_path):
    """The command of a real job, with a probe in place of the program, started from a shell with wrong settings."""
    import multispecies_background as ms
    planned = subprocess.run(["bash", str(REPO / SUBMIT), "--dry-run", "first_scope"], check=True, capture_output=True,
                             text=True).stdout.splitlines()
    outdir = ms.load("first_scope")[0]["outdir"]
    commands = [shlex.split(line)[-1] for line in planned if line.startswith("dsub")]
    assert len(commands) == 8
    before, program, _ = commands[0].partition(f"{outdir}/code/scripts/multispecies_background.py")
    assert program and all(command.startswith(before) for command in commands)      # the same for all jobs
    (tmp_path / "tmp").mkdir()
    (tmp_path / "probe.py").write_text(PROBE)
    fake = tmp_path / "fake"
    fake.mkdir()
    (fake / "hictk").write_text("#!/bin/sh\necho fake\n")
    (fake / "hictk").chmod(0o755)
    (tmp_path / "bash_env").write_text(f"export FROM_BASH_ENV=1 PATH={fake}:$PATH\n")
    wrong = dict(PATH=f"{fake}:/usr/bin:/bin", BASH_ENV=str(tmp_path / "bash_env"), LD_LIBRARY_PATH=str(fake), LC_ALL="C",
                 NUMEXPR_NUM_THREADS="777", OMP_NUM_THREADS="3")
    done = subprocess.run(["bash", "-c", f"{before.replace(outdir, str(tmp_path))} {tmp_path}/probe.py {REPO}/scripts"],
                          env={"HOME": os.environ["HOME"], "USER": "me", "LOGNAME": "me", "CCS_JOB_ID": "77", **wrong},
                          capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    seen = json.loads(done.stdout)
    problems = [] if seen["version"].startswith("hictk") else ["version"]
    for name in ("hictk", "worker"):
        found = dict(entry.split("=", 1) for entry in seen[name].split("\0") if entry)
        expected = dict(PATH=f"{ms.load('first_scope')[0]['snaphic']}/bin:/usr/bin:/bin", LANG="en_US.UTF-8", USER="me",
                        CCS_JOB_ID="77", TMPDIR=f"{tmp_path}/tmp", OMP_NUM_THREADS="1")
        problems += [f"{name}: {key}={found.get(key)}" for key in expected if found.get(key) != expected[key]]
        problems += [f"{name}: {key}" for key in ("BASH_ENV", "FROM_BASH_ENV", "LD_LIBRARY_PATH", "LC_ALL") if key in found]
        # joblib gives its workers a value of its own, the cores divided by the workers.
        problems += [f"{name}: NUMEXPR_NUM_THREADS"] if found.get("NUMEXPR_NUM_THREADS") == "777" else []
    assert not problems


def test_a_failed_job_is_resubmitted_with_the_jobs_that_wait_for_it(tmp_path):
    shutil.copytree(REPO / "config", tmp_path / "repo/config")
    (tmp_path / "repo/scripts").symlink_to(REPO / "scripts", target_is_directory=True)
    plan, out = tmp_path / "repo/config/multispecies_background.yaml", tmp_path / "out"
    plan.write_text(plan.read_text().replace(
        "/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/outputs/multispecies_bg_first_scope", str(out)))
    (out / "logs/dsub").mkdir(parents=True)
    table = out / "logs/dsub/submitted.tsv"
    import multispecies_background as ms
    human = ms.load("first_scope")[1][1]
    names = [f"sample_{name}" for name in human.samples] + [f"pair_{p['pair_id']}" for p in human.pairs] + ["final", "report"]
    table.write_text("".join(f"{20_000_001 + i}\t{name}\t\n" for i, name in enumerate(names)))
    stub = tmp_path / "stub"
    stub.mkdir()
    (stub / "dsub").write_text(f"""#!/usr/bin/env bash
echo "$OMP_NUM_THREADS$OPENBLAS_NUM_THREADS$MKL_NUM_THREADS$NUMEXPR_NUM_THREADS" > {stub}/threads
printf '%s ' "$@" >> {stub}/calls; echo >> {stub}/calls
echo "Submit job <$((40000000 + $(wc -l < {stub}/calls)))> successfully."
""")
    (stub / "dsub").chmod(0o755)

    def resubmit(*arguments):
        return subprocess.run(["bash", str(tmp_path / "repo" / SUBMIT), "--resubmit", "first_scope", *arguments],
                              capture_output=True, text=True, env={"PATH": f"{stub}:/usr/bin:/bin", "HOME": str(tmp_path)})
    for wrong in (["5400", "sample_none"], ["soon", names[0]], ["5400"]):
        assert resubmit(*wrong).returncode == 2 and not (stub / "calls").exists()
    done = resubmit("5400", names[0])
    assert done.returncode == 0, done.stderr
    assert (stub / "threads").read_text() == "1111\n"      # what programs on the login node get
    rows = [line.split("\t") for line in table.read_text().splitlines()][len(names):]
    # The other replicate of the pair and the other pair keep their jobs.
    assert rows == [["40000001", names[0], ""],
                    ["40000002", names[4], "40000001=SUCCEEDED&&20000002=SUCCEEDED"],
                    ["40000003", "final", "40000002=SUCCEEDED&&20000006=SUCCEEDED"],
                    ["40000004", "report", "40000003=SUCCEEDED"]]
    calls = (stub / "calls").read_text().splitlines()
    assert [call.split("-T ")[1].split()[0] for call in calls] == ["5400", "900", "3600", "1800"]
    assert resubmit("7200", "report").returncode == 0       # the last job of a name counts
    assert table.read_text().splitlines()[-1] == "40000005\treport\t40000003=SUCCEEDED"


# ── synthetic second species ─────────────────────────────────────────────────

def contacts(seed, per_mb=170_000):
    """Contact positions with distance decay, domains, a gap and a few contacts between chromosomes."""
    random, parts = np.random.default_rng(seed), []
    for number, (chrom, size) in enumerate(SIZES.items()):
        n = -(-size // 4000)
        i, j = np.triu_indices(n)
        weight = 1 / (1 + j - i) * np.where(i // 60 == j // 60, 2.5, 1.0)
        bias = np.random.default_rng(100 + number).uniform(0.6, 1.4, n)     # the same in every replicate
        if number == 0:
            bias[list(GAP)] = 0
        weight *= bias[i] * bias[j]
        count = random.poisson(weight / weight.sum() * per_mb * size / 1e6)
        first, second = np.repeat(i, count), np.repeat(j, count)
        a, b = (np.minimum(x * 4000 + random.integers(0, 4000, len(x)), size - 1) for x in (first, second))
        parts.append(pd.DataFrame(dict(chrom1=chrom, pos1=np.minimum(a, b), chrom2=chrom, pos2=np.maximum(a, b))))
    trans = pd.DataFrame(dict(chrom1="1", pos1=random.integers(0, 6_000_000, 500), chrom2="2",
                              pos2=random.integers(0, 4_000_000, 500)))
    # One pair per position, sorted as HiC-Pro writes them.
    return pd.concat([*parts, trans]).drop_duplicates().sort_values(["chrom1", "chrom2", "pos1", "pos2"], ignore_index=True)


def write_cool(table, path, binsize, sizes=SIZES):
    bins = cooler.binnify(pd.Series(sizes), binsize)
    offset = bins.reset_index().groupby("chrom", sort=False, observed=True)["index"].min()
    pixels = pd.DataFrame({f"bin{k}_id": table[f"chrom{k}"].map(offset).astype(np.int64) + table[f"pos{k}"] // binsize
                           for k in (1, 2)})
    pixels = pixels.groupby(["bin1_id", "bin2_id"]).size().rename("count").reset_index()
    cooler.create_cooler(str(path), bins, pixels, ordered=True, mode="a")


def with_unwanted(table):
    """The same pairs and, as in public files, ones with a low mapping quality at either end."""
    low = table.iloc[::9]
    parts = [table.assign(q1=10, q2=42), low.assign(q1=9, q2=42), low.assign(q1=42, q2=0)]
    return pd.concat(parts).sort_values(["chrom1", "pos1", "chrom2", "pos2"], kind="stable")


def write_pairs(table, path):
    """Every third pair has its ends in the other order."""
    table = with_unwanted(table).reset_index(drop=True)
    turned = table.index % 3 == 0
    table.loc[turned, ["chrom1", "pos1", "chrom2", "pos2"]] = table.loc[
        turned, ["chrom2", "pos2", "chrom1", "pos1"]].to_numpy()
    with open(path, "w") as handle:
        handle.write("## pairs format v1.0\n#sorted: none\n" + "".join(f"#chromsize: {c} {s}\n" for c, s in SIZES.items())
                     + "#columns: readID chr1 pos1 chr2 pos2 strand1 strand2 mapq1 mapq2\n")
        table.assign(name=".", pos1=table["pos1"] + 1, pos2=table["pos2"] + 1, s1="+", s2="-")[
            ["name", "chrom1", "pos1", "chrom2", "pos2", "s1", "s2", "q1", "q2"]].to_csv(handle, sep="\t", index=False, header=False)
    subprocess.run(["gzip", "-1", str(path)], check=True)
    return f"{path}.gz"


def write_validpairs(table, path):
    """Every seventh pair occurs twice, as in a file that HiC-Pro wrote without removing duplicates."""
    table = with_unwanted(table).reset_index(drop=True)
    table = pd.concat([table, table.iloc[::7]]).sort_index(kind="stable")
    table.assign(name="r", pos1=table["pos1"] + 1, pos2=table["pos2"] + 1, s1="+", s2="-", size=300, f1="f", f2="f"
                 )[["name", "chrom1", "pos1", "s1", "chrom2", "pos2", "s2", "size", "f1", "f2", "q1", "q2"]
                               ].to_csv(path, sep="\t", index=False, header=False)
    return str(path)


def output_folder(ms, run, rows, out):
    """What prepare makes, but with a link to this code instead of a clone."""
    run = {**run, "outdir": str(out)}
    groups = ms.make_groups(run, rows)
    for name in ("logs/dsub", "tmp", "bin"):
        (out / name).mkdir(parents=True)
    (out / "code").symlink_to(REPO, target_is_directory=True)
    (out / ms.pilot.PROVENANCE).write_text(json.dumps({"commit": "0" * 40, "uncommitted_changes": False}))
    (out / "bin/Rscript").write_text(f'#!/bin/sh\nexec {run["meltron"]}/bin/Rscript "$@"\n')
    (out / "bin/Rscript").chmod(0o755)
    ms.build(run, groups)
    return run, groups


@pytest.fixture
def own_environment(monkeypatch):
    for name in ("PATH", "TMPDIR"):     # the import sets them; put back afterwards
        monkeypatch.setenv(name, os.environ.get(name, "/tmp"))
    monkeypatch.setenv("PATH", f"{Path(sys.executable).parent}:/usr/bin:/bin")


@slow
def test_all_formats_give_the_same_matrix_and_bad_input_is_refused(tmp_path, own_environment):
    import multispecies_background as ms
    table = contacts(1, 20_000)
    write_cool(table, tmp_path / "four.cool", 4000)
    for binsize in (2000, 5000, 1000):
        write_cool(table, f"{tmp_path}/many.mcool::resolutions/{binsize}", binsize)
        write_cool(table, tmp_path / f"{binsize}.cool", binsize)
    write_cool(table, f"{tmp_path}/five.mcool::resolutions/5000", 5000)
    for name in ("2000", "5000"):
        subprocess.run(["hictk", "convert", tmp_path / f"{name}.cool", tmp_path / f"{name}.hic"], check=True,
                       capture_output=True)
    for chrom in SIZES:
        own = table[table["chrom1"].eq(chrom) & table["chrom2"].eq(chrom)]
        write_cool(own, tmp_path / f"part_{chrom}.cool", 4000, {chrom: SIZES[chrom]})
    inputs = dict(cool=tmp_path / "four.cool", mcool=tmp_path / "many.mcool", hic=tmp_path / "2000.hic",
                  pairs=write_pairs(table, tmp_path / "t.pairs"), validpairs=write_validpairs(table, tmp_path / "t.allValidPairs"))
    wanted, seen = cooler.Cooler(str(tmp_path / "four.cool")), {}
    cases = [*inputs.items(), ("cool", tmp_path / "part_{chrom}.cool")]
    for number, (form, path) in enumerate(cases):
        work = tmp_path / f"work{number}"
        work.mkdir()
        uris = ms.open_source(dict(raw=str(path), format=form), SIZES, work, 2)
        assert list(uris) == list(SIZES)
        seen[form] = cooler.Cooler(uris["1"]).binsize
        if form in ms.TEXT_FORMATS:
            kept = json.loads((work / "text_filter.1.json").read_text())
            assert kept["min_mapq"] == 10 and kept["below_min_mapq"] >= 2 * len(table.iloc[::9])
            assert (kept["duplicates"] > 0) == (form == "validpairs")
            assert kept["pairs_read"] - kept["below_min_mapq"] - kept["duplicates"] == len(table)
        for chrom in ("1", "2"):
            found = cooler.Cooler(ms.extract(uris[chrom], chrom, work / f"{chrom}.raw.cool", f"chr{chrom}"))
            assert found.chromnames == [f"chr{chrom}"] and found.binsize == 4000
            np.testing.assert_array_equal(found.matrix(balance=False)[:], wanted.matrix(balance=False).fetch(chrom))
    assert seen == dict(cool=4000, mcool=2000, hic=2000, pairs=4000, validpairs=4000)
    for form, name in (("cool", "5000.cool"), ("mcool", "five.mcool"), ("hic", "5000.hic")):
        with pytest.raises(ValueError, match="RESOLUTION"):
            ms.open_source(dict(raw=str(tmp_path / name), format=form), SIZES, tmp_path, 2)
    good = Path(inputs["validpairs"]).read_text().splitlines(keepends=True)
    faulty = dict(unsorted=[*good[1000:], *good[:1000]], quality=[line.rsplit("\t", 2)[0] + "\n" for line in good[:9]])
    for (name, lines), problem in zip(faulty.items(), ("not sorted", "no mapping quality")):
        (tmp_path / name).write_text("".join(lines))
        (tmp_path / f"work_{name}").mkdir()
        with pytest.raises(RuntimeError, match=problem):       # nothing of a bad file is accepted, and the cause is told
            ms.open_source(dict(raw=str(tmp_path / name), format="validpairs"), SIZES, tmp_path / f"work_{name}", 2)
    with pytest.raises(ValueError, match="another assembly"):
        ms.open_source(dict(raw=str(inputs["cool"]), format="cool"), {**SIZES, "2": 4_000_001}, tmp_path, 2)
    with pytest.raises(ValueError, match="lacks chromosomes"):
        ms.open_source(dict(raw=str(inputs["cool"]), format="cool"), {**SIZES, "3": 5}, tmp_path, 2)


@slow
def test_two_pairs_files_give_the_matrix_of_their_concatenation(tmp_path, own_environment):
    import multispecies_background as ms
    whole = Path(write_pairs(contacts(1, 20_000), tmp_path / "whole.pairs"))
    lines = gzip.decompress(whole.read_bytes()).splitlines(keepends=True)
    header = [line for line in lines if line.startswith(b"#")]
    # Both files hold some pairs, as two libraries may.
    parts = [lines[len(header):60_000], lines[50_000:]]
    both, one, two = (tmp_path / f"{name}.pairs.gz" for name in ("both", "one", "two"))
    for path, text in ((both, header + parts[0] + parts[1]), (one, header + parts[0]), (two, header + parts[1])):
        path.write_bytes(gzip.compress(b"".join(text), 1))

    def load(*files):
        work = Path(tempfile.mkdtemp(dir=tmp_path))
        uris = ms.open_source(dict(raw=",".join(map(str, files)), format="pairs"), SIZES, work, 2)
        return cooler.Cooler(uris["1"]).pixels()[:]
    wanted, found = load(both), load(one, two)
    assert len(lines) > 70_000 and wanted["count"].sum() > 60_000
    pd.testing.assert_frame_equal(found, wanted)
    two.write_bytes(two.read_bytes()[:-2000])
    with pytest.raises(RuntimeError, match="two.pairs.gz: unexpected end of file"):
        load(one, two)


@slow
def test_an_incomplete_pairs_file_is_refused(tmp_path, own_environment):
    import multispecies_background as ms
    table = contacts(1, 2_000)
    whole = Path(write_pairs(table, tmp_path / "whole.pairs"))
    lines = gzip.decompress(whole.read_bytes()).splitlines(keepends=True)
    # Two gzip blocks; a file of 4DN has thousands.
    first, second = gzip.compress(b"".join(lines[:9000])), gzip.compress(b"".join(lines[9000:]))
    whole.write_bytes(first + second)
    sizes = tmp_path / "sizes.tsv"
    sizes.write_text(f"path\tbytes\n{whole}\t{whole.stat().st_size}\n")
    run, entry = dict(input_sizes=str(sizes)), dict(raw=str(whole), format="pairs")
    ms.check_size(run, entry)

    def load():
        work = Path(tempfile.mkdtemp(dir=tmp_path))
        return ms.open_source(entry, SIZES, work, 2)
    load()
    whole.write_bytes(first + second[:-2000])
    with pytest.raises(RuntimeError, match="unexpected end of file"):
        load()
    whole.write_bytes(first)
    load()                                      # gzip sees nothing wrong, hence the size
    with pytest.raises(ValueError, match="not complete"):
        ms.check_size(run, entry)
    sizes.write_text("path\tbytes\n/x/y\t1\n")
    with pytest.raises(ValueError, match="add its size"):
        ms.check_size(run, entry)
    ms.check_size(run, {**entry, "format": "mcool"})


def moss_rows(folder, inputs, pairs):
    (folder / "moss.sizes").write_text("".join(f"{c}\t{s}\n" for c, s in SIZES.items()))
    return [row(name, a, b, chrom_sizes=str(folder / "moss.sizes"), chroms="1,2", input_a=inputs[a][1],
                format_a=inputs[a][0], input_b=inputs[b][1], format_b=inputs[b][0]) for name, a, b in pairs]


@slow
def test_too_shallow_input_is_refused(tmp_path, own_environment):
    import multispecies_background as ms
    for name, seed in (("a", 1), ("b", 2)):
        write_cool(contacts(seed, 120_000), tmp_path / f"{name}.cool", 4000)
    rows = moss_rows(tmp_path, {s: ("cool", str(tmp_path / f"{s}.cool")) for s in "ab"}, [("p", "a", "b")])
    run, (group,) = output_folder(ms, ms.load("first_scope")[0],
                                  ms.read_manifest(write_manifest(tmp_path / "m.tsv", rows)), tmp_path / "out")
    with pytest.raises(ValueError, match="DEPTH_BELOW_TARGET"):
        ms.import_sample(group, "a", 2)
    assert not list(group.out.glob("raw/*/*"))


@slow
def test_a_synthetic_species_joins_the_real_cotton_pool(tmp_path, own_environment, capsys):
    """Three replicates in two pairs, all steps up to the report, scored together with one real cotton pair."""
    import multispecies_background as ms
    pilot = ms.pilot
    write_cool(contacts(1), f"{tmp_path}/a.mcool::resolutions/2000", 2000)
    write_cool(contacts(3), tmp_path / "c.cool", 4000)
    inputs = dict(a=("mcool", f"{tmp_path}/a.mcool"), b=("pairs", write_pairs(contacts(2), tmp_path / "b.pairs")),
                  c=("cool", str(tmp_path / "c.cool")))
    (tmp_path / "sizes.tsv").write_text(f"path\tbytes\n{inputs['b'][1]}\t{os.path.getsize(inputs['b'][1])}\n")
    rows = pilot.records(REPO / "config/multispecies_pairs.tsv")[:21] + moss_rows(
        tmp_path, inputs, [("ab", "a", "b"), ("ac", "a", "c")])
    run, groups = output_folder(ms, {**ms.load("first_scope")[0], "input_sizes": str(tmp_path / "sizes.tsv")},
                                ms.read_manifest(write_manifest(tmp_path / "m.tsv", rows)), tmp_path / "out")
    cotton, moss = groups
    assert moss.chroms == ["chr1", "chr2"] and moss.target == round(10_601_500 * 3e8 / 2_297_180_987)
    run["cpu"] = {**run["cpu"], "thin": 1}
    with ThreadPoolExecutor(3) as pool:
        list(pool.map(lambda sample: ms.run_sample(run, moss, sample), "abc"))
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(lambda pair: ms.run_pair(moss, pair), moss.pairs))
    for sample in "abc":
        record = json.loads((moss.out / f"import/{sample}.json").read_text())
        depth = json.loads((moss.out / f"depth/{sample}.depth.json").read_text())
        assert record["genome_bp"] == 10_601_500 and depth["genome_target_cis"] == moss.target
        assert depth["genome_cis_before"] == record["genome_cis"] and abs(depth["relative_error"]) < 0.01
        assert set(depth["by_chrom"]) == {"chr1", "chr2"}
    # No window lies in the gap, which is found in the matrix itself.
    metrics = ms.read_windows(moss, "w25", moss.pairs[0])
    inside = metrics[metrics["chrom"].eq("chr1") & metrics["window_start"].ge(GAP.start * 4000)
                     & metrics["window_end"].le(GAP.stop * 4000)]
    assert len(metrics) and inside.empty and set(metrics["chrom"]) == {"chr1", "chr2"}

    query = cotton.pairs[0]
    ms.final(run, groups, only={query["pair_id"], "ab"})
    pool = pd.read_csv(pilot.pool_file(run["outdir"], "w25"), sep="\t")
    before = pd.read_csv(pilot.pool_file(cotton.before, "w25"), sep="\t")
    pd.testing.assert_frame_equal(pool[pool["species"] == "cotton"][before.columns], before)
    assert set(pool.loc[pool["species"] == "moss", "pair_id"]) == {"ab", "ac"}
    path = pilot.pair_file(moss.out, "w25", moss.pairs[0], "knn_enriched", "knn_empirical_pvalue")
    audit = json.loads((path.parent / "ab.background.json").read_text())
    assert audit["remaining_pairs"] == 21 and list(audit["excluded_units"]) == ["ab+ac"]      # ac shares replicate a

    cotton.pairs, moss.pairs = [query], [moss.pairs[0]]     # the other pairs were not scored
    capsys.readouterr()
    ms.report(run, groups, 4)
    summary = tmp_path / "out/summary"
    found = pd.read_csv(summary / "neighbour_composition.tsv", sep="\t")
    assert set(found["species"]) == {"cotton", "moss"} and set(found["scale"]) == set(pilot.SCALES)
    np.testing.assert_allclose(found.groupby("scale")[["pool_share", "neighbour_share"]].sum(), 1)
    sizes = pd.read_csv(summary / "background_windows.tsv", sep="\t").set_index(["scale", "pair_id"])
    assert sizes.loc[("w25", query["pair_id"]), "n_background_pairs"] == 22
    assert sizes.loc[("w125", "ab"), "use"] == "diagnostic only"
    comparison = pd.read_csv(summary / "comparison.tsv", sep="\t")
    assert {"cotton_only", "multispecies"} < set(comparison) and {"coverage"} < set(comparison["readout"])
    assert len(pd.read_csv(summary / "moss1_shares.tsv", sep="\t")) == 2 * 5 * 2
    # Only one cotton pair was scored, so there is no null of cotton pairs; the other species gives one.
    loci = pd.read_csv(tmp_path / "out/locus/summary.tsv", sep="\t")
    assert list(loci["null"]) == ["all_species"] and list(loci["n_null_pairs"]) == [1]


# ── real matrices ────────────────────────────────────────────────────────────

@slow
def test_backends_agree_at_a_human_centromere(tmp_path, own_environment):
    """docs/perf-accel/usage.md asks for a new comparison on every other genome: 5.5 Mb of HFFc6, chr12."""
    import multispecies_background as ms
    start, size = 30_000_000, 5_500_000
    pair = next(r for r in ms.pilot.records(REPO / "config/multispecies_pairs.tsv") if r["pair_id"].startswith("HFFc6"))
    rows = [row("crop", "a", "b", chrom_sizes=str(tmp_path / "crop.sizes"), chroms="all",
                **{f"{key}_{side}": value for side in "ab" for key, value in (
                    ("input", str(tmp_path / f"{side}.cool")), ("format", "cool"))})]
    (tmp_path / "crop.sizes").write_text(f"crop\t{size}\n")
    for side in "ab":
        clr = cooler.Cooler(f"{pair[f'input_{side}']}::resolutions/4000")
        region = ("chr12", start, start + size)
        pixels = clr.matrix(balance=False, as_pixels=True).fetch(region)
        pixels[["bin1_id", "bin2_id"]] -= clr.offset(region)
        cooler.create_cooler(str(tmp_path / f"{side}.cool"), cooler.binnify(pd.Series({"crop": size}), 4000), pixels)
    rows = ms.read_manifest(write_manifest(tmp_path / "m.tsv", rows))
    runs = {}
    for backend in ("fast", "reference"):
        run, (group,) = output_folder(ms, {**ms.load("first_scope")[0], "backend": backend}, rows, tmp_path / backend)
        run["cpu"].update(thin=1)
        runs[backend] = run, group
    with ThreadPoolExecutor(4) as pool:
        list(pool.map(lambda job: ms.run_sample(*runs[job[0]], job[1]), [(b, s) for b in runs for s in "ab"]))
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(lambda job: ms.run_pair(job[1], rows[0]), runs.values()))
    fast, reference = (runs[backend][1].out for backend in ("fast", "reference"))
    lost = 0
    for scale in ms.pilot.SCALES:
        folder = f"window_scales/r4000/{scale}/windows"
        files = [f"{folder}/{s}/{s}__crop_{kind}.tsv" for s in "ab" for kind in ("gaps", "window_qc")]
        files.append(str(ms.pilot.pair_file("", scale, rows[0])))
        for name in files:
            assert (fast / name).read_bytes() == (reference / name).read_bytes(), name
        lost += len(pd.read_csv(fast / files[0], sep="\t"))
    assert lost         # the crop does contain gaps
    for sample in "ab":
        tables = [pd.read_csv(out / f"IS/{sample}/{sample}_IS.tsv", sep="\t") for out in (fast, reference)]
        pd.testing.assert_frame_equal(*tables, check_exact=False, rtol=1e-6, atol=1e-6)


def equal_shares(task):
    """Whether one pair gets the p-values of the finished run from the pool of the new one."""
    import multispecies_background as ms
    out, before, scale, pair = task
    scores, _ = ms.rerun.score(out, scale, pair, set())
    old = ms.rerun.read_enriched(before, scale, pair)
    columns = [c for c in old.columns if c.endswith(ms.rerun.SUFFIX)]
    np.testing.assert_allclose(scores[columns].to_numpy(dtype=float), old[columns].to_numpy(dtype=float), rtol=1e-13, atol=0)
    return len(columns)


@slow
def test_cotton_only_reproduces_drop10_h1410(tmp_path, own_environment):
    """Same pools, same p-values of all 21 pairs at w25 and w50, and one pair byte for byte through stage C."""
    from joblib import Parallel, delayed
    import multispecies_background as ms
    settings = ms.load("cotton_only")[0]
    rows = ms.read_manifest(REPO / settings["manifest"], settings["assemblies"])
    run, (cotton,) = output_folder(ms, settings, rows, tmp_path / "out")
    run["cpu"]["final"] = 8
    query = cotton.pairs[0]
    ms.final(run, [cotton], only={query["pair_id"]})
    added = ["species", "pair_id", "independence_group"]
    for scale in ms.pilot.SCALES:
        old, new = (pd.read_csv(ms.pilot.pool_file(folder, scale), sep="\t", dtype=str, keep_default_na=False)
                    for folder in (cotton.before, cotton.out))
        assert list(new.columns) == [*old.columns, *added] and new[old.columns].equals(old)
        paths = [ms.pilot.pair_file(folder, scale, query, "knn_enriched", "knn_empirical_pvalue")
                 for folder in (cotton.before, cotton.out)]
        assert paths[0].read_bytes() == paths[1].read_bytes()
    unions = [ms.pilot.union_file(folder, query).read_bytes() for folder in (cotton.before, cotton.out)]
    assert unions[0] == unions[1]
    tasks = [(cotton.out, cotton.before, scale, pair) for scale in ms.rerun.READOUT_SCALES for pair in cotton.pairs]
    assert Parallel(n_jobs=4)(delayed(equal_shares)(task) for task in tasks) == [5] * 42
