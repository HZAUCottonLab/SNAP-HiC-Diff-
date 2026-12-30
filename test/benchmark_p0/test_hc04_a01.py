"""Synthetic checks for the isolated, pre-locus cotton pilot. Never invoke a scheduler."""
from collections import Counter
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import subprocess
import sys

import h5py
import numpy as np
import pandas as pd
import pytest
import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
from hc04_a01_probe import SCRIPTS


def test_registered_plan_and_inputs(tmp_path):
    import hc04_a01 as pilot
    settings, pairs = pilot.load_plan()
    assert Counter(p["role"] for p in pairs) == {"tuning": 6, "calibration": 26}
    assert len({p["unit"] for p in pairs}) == 32
    inputs = pilot.read_inventory(settings, pairs)
    assert len(inputs) == 64
    for sample, row in inputs.items():
        assert row["raw"].endswith(f"/{sample}/{sample}__HC04_A01.raw.cool")
        assert row["balanced_before"].endswith(f"/{sample}/{sample}__HC04_A01_iced.cool")
        assert int(row["D_genome"]) >= 300_000_000
        assert float(row["p"]) == pytest.approx(300_000_000 / int(row["D_genome"]))
        argv = pilot.thin_command(settings, row)
        assert argv[argv.index("--genome-cis") + 1] == row["D_genome"]
        assert argv[argv.index("--balanced-before") + 1] == row["balanced_before"]
    assert not list(tmp_path.iterdir())


def test_workflow_config_changes_no_statistical_setting(tmp_path):
    import hc04_a01 as pilot
    settings, _ = pilot.load_plan()
    default = yaml.safe_load((REPO / "config/config.yaml").read_text())
    cfg = pilot.workflow_config(settings, tmp_path, "final")
    assert cfg["chroms"] == ["HC04_A01"] and cfg["resolution"] == 4000
    assert cfg["window_analysis"]["window_bins"] == [25, 50, 75, 100, 125]
    assert len(cfg["meltron"]["cworld_is"]["is_distances_bp"]) == 10
    assert cfg["candidate_screen"] == {"min_metrics": 1, "pvalue_threshold": 0.05}
    for section in ("window_analysis", "candidate_screen", "meltron", "is_change", "qc", "gap", "smoothing",
                    "tracy_widom", "nan_density_breakpoint"):
        assert cfg[section] == default[section]
    knn, usual = cfg["knn_empirical_pvalue"], default["knn_empirical_pvalue"]
    assert knn["depth_table"] == str(tmp_path / "depth_table.tsv")
    assert knn["analysis_role"] == "exploratory" and knn["target_cis"] == 300_000_000
    assert knn["calibration_diagnostics"] is True
    assert all(Path(p["file"]).is_relative_to(tmp_path) for p in knn["background_presets"])
    changed = {"depth_table", "analysis_role", "target_cis", "calibration_diagnostics", "background_presets", "n_jobs"}
    assert {k: v for k, v in knn.items() if k not in changed} == {k: v for k, v in usual.items() if k not in changed}


def test_pair_jobs_use_the_tested_settings_and_one_setting_restores_r2(tmp_path):
    import hc04_a01 as pilot
    settings, _ = pilot.load_plan()
    default = yaml.safe_load((REPO / "config/config.yaml").read_text())

    def pair_config(cores):
        return pilot.workflow_config({**settings, "cpu": {**settings["cpu"], "pair": cores}}, tmp_path, "pair")

    def threads(config):
        return [config["parallel"]["threads_per_job"], config["knn_empirical_pvalue"]["n_jobs"],
                *(config["window_compare"][step]["n_jobs"] for step in ("gaussian_metrics", "tw"))]
    new, old = pilot.workflow_config(settings, tmp_path, "pair"), pair_config(12)
    assert settings["cpu"]["pair"] == 4 and new == pair_config(4)
    assert threads(new) == [4] * 4 and threads(old) == [12] * 4
    assert new["hictk"]["threads"] == old["hictk"]["threads"] == 12
    assert new["parallel"]["single_thread_blas"] is True and "single_thread_blas" not in old["parallel"]
    # Nothing but threads differs, and the other stages have no BLAS limit.
    new["parallel"] = old["parallel"]
    new["knn_empirical_pvalue"]["n_jobs"] = 12
    for step in ("gaussian_metrics", "tw"):
        new["window_compare"][step]["n_jobs"] = 12
    assert new == old
    for stage in ("is", "final"):
        config = pilot.workflow_config(settings, tmp_path, stage)
        assert config["parallel"].keys() == default["parallel"].keys()


def test_twelve_cores_come_back_by_one_setting(tmp_path):
    copy = tmp_path / "copy"
    shutil.copytree(REPO / "config", copy / "config")
    plan = copy / "config/hc04_a01_d300m.yaml"
    plan.write_text(plan.read_text().replace("pair: 4,", "pair: 12,"))
    done = subprocess.run(["bash", str(copy / "config/dsub_submit_hc04_a01.sh"), "--dry-run"], check=True,
                          capture_output=True, text=True, env=without_scheduler(PATH="/usr/bin:/bin"))
    assert done.stdout.count("'cpu=12,mem=60000MB'") == 32 and "mem=20000MB" not in done.stdout


def without_scheduler(**extra):
    return {**os.environ, **extra}


def check_job_graph(jobs):
    """``jobs`` maps a job name to (job id, -D argument). Barriers keep every -D short but lose no job."""
    names = {number: name for name, (number, _) in jobs.items()}
    assert len(jobs) == len(names) == 64 + 8 + 1 + 64 + 32 + 12 + 1

    def needs(name):
        terms = [term.split("=") for term in jobs[name][1].split("&&") if term]
        assert all(state == "SUCCEEDED" for _, state in terms)
        return [names[number] for number, _ in terms]
    assert all(len(needs(name)) <= 12 and len(dependency) <= 260 for name, (_, dependency) in jobs.items())
    barriers = {stage: [f"{stage}_bar_{i}" for i in range(1, count + 1)] for stage, count in (("A", 8), ("B", 12))}
    thin = [n for n in jobs if n.startswith("A_") and n != "A_audit" and n not in barriers["A"]]
    stage_b = [n for n in jobs if n.startswith("B_") and n not in barriers["B"]]
    assert len(thin) == 64 and len(stage_b) == 96 and sum(n.startswith("B_IS_") for n in stage_b) == 64
    for last, stage, work in (("A_audit", "A", thin), ("C_final", "B", stage_b)):
        assert sorted(needs(last)) == sorted(barriers[stage])
        assert all(len(needs(barrier)) == 8 for barrier in barriers[stage])
        assert sorted(n for barrier in needs(last) for n in needs(barrier)) == sorted(work)
    assert all(needs(name) == [] for name in thin) and all(needs(name) == ["A_audit"] for name in stage_b)


def test_dry_run_lists_every_job_and_writes_nothing():
    import hc04_a01 as pilot
    settings, pairs = pilot.load_plan()
    existed = Path(settings["outdir"]).exists()
    done = subprocess.run(["bash", str(REPO / "config/dsub_submit_hc04_a01.sh"), "--dry-run"], check=True,
                          capture_output=True, text=True, env=without_scheduler(PATH="/usr/bin:/bin"))
    jobs = [shlex.split(line) for line in done.stdout.splitlines()]
    assert len(jobs) == 182 and all(job[0] == "dsub" for job in jobs)
    names = [job[job.index("-n") + 1].removeprefix("hc04a01_") for job in jobs]
    # The placeholder ids count up in submission order and are as long as real ones.
    check_job_graph({name: (str(10_000_000 + i), job[job.index("-D") + 1] if "-D" in job else "")
                     for i, (name, job) in enumerate(zip(names, jobs), 1)})
    cpus = {}
    for name, job in zip(names, jobs):
        assert job[job.index("-q") + 1] == "arm" and "-aa" in job
        assert job[job.index("-o") + 1].startswith(settings["outdir"] + "/logs/dsub/")
        kind = re.sub(r"_(H|L)\d.*|_\d+$", "", name)
        cpus.setdefault(kind, set()).add(job[job.index("-R") + 1])
        if "_bar_" in name:
            assert job[-1] == "true"
            continue
        words = job[-1].split()
        assert words[0] == "env" and f"{settings['outdir']}/code/scripts/hc04_a01.py" in words
        before = words[:words.index(f"{settings['snaphic']}/bin/python")]
        assert {"OMP_NUM_THREADS=1", "MKL_NUM_THREADS=1", "OPENBLAS_NUM_THREADS=1", "NUMEXPR_MAX_THREADS=256",
                "OMP_MAX_ACTIVE_LEVELS=1",
                f"SNAP_CODE_PROVENANCE={settings['outdir']}/code_provenance.json"} == set(before[1:])
        assert "call_is_change" not in job[-1] and "locus_fdr" not in job[-1]
    assert cpus == {"A": {"cpu=4"}, "A_bar": {"cpu=1"}, "A_audit": {"cpu=1"}, "B_IS": {"cpu=5"}, "B": {"cpu=4,mem=20000MB"},
                    "B_bar": {"cpu=1"}, "C_final": {"cpu=16"}}
    assert Path(settings["outdir"]).exists() == existed
    for arguments in ([], ["--dry-run", "--submit"], ["--sumbit"], ["--probe", "--submit"], ["--dry-run", "--probe"]):
        assert subprocess.run(["bash", str(REPO / "config/dsub_submit_hc04_a01.sh"), *arguments],
                              capture_output=True).returncode == 2


@pytest.fixture
def repository(tmp_path):
    """A committed copy of the files the pilot needs, whose plan writes below tmp_path. No job is submitted from it."""
    copy = tmp_path / "repository"
    copy.mkdir()
    for name in ("scripts", "rules", "config"):
        shutil.copytree(REPO / name, copy / name, ignore=shutil.ignore_patterns("__pycache__"))
    shutil.copytree(REPO / "env/cworld-dekker", copy / "env/cworld-dekker")
    shutil.copy(REPO / "Snakefile", copy)
    out = tmp_path / "hc04_a01_d300m_upstream_cal_r2"
    plan = copy / "config/hc04_a01_d300m.yaml"
    text = re.sub(r"(?m)^outdir: .*", f"outdir: {out}", plan.read_text())
    plan.write_text(re.sub(r"(?m)^min_free_gb: .*", "min_free_gb: 0", text))
    for command in (["init", "-q"], ["add", "-A"],
                    ["-c", "user.name=t", "-c", "user.email=t@t", "commit", "-qm", "copy"]):
        subprocess.run(["git", "-C", str(copy), *command], check=True)
    return copy, out


@pytest.fixture
def stub(tmp_path):
    """A stub takes the place of dsub, so nothing reaches a scheduler. It keeps the last command."""
    stub = tmp_path / "stub"
    stub.mkdir()
    (stub / "dsub").write_text(f"""#!/usr/bin/env bash
printf '%s\\n' "$@" > {stub}/last
n=$(( $(cat {stub}/count 2> /dev/null || echo 40000000) + 1 )); echo $n > {stub}/count
echo "Submit job <$n> successfully."
""")
    (stub / "dsub").chmod(0o755)
    return stub


def test_submission_chains_the_stages(repository, stub):
    copy, out = repository
    command = ["bash", str(copy / "config/dsub_submit_hc04_a01.sh"), "--submit"]
    environment = without_scheduler(PATH=f"{stub}:/usr/bin:/bin")
    (copy / "stray").touch()
    refused = subprocess.run(command, capture_output=True, text=True, env=environment)
    assert refused.returncode and "commit every change" in refused.stderr and not (stub / "count").exists()
    (copy / "stray").unlink()
    done = subprocess.run(command, capture_output=True, text=True, env=environment)
    assert done.returncode == 0, done.stderr
    rows = [line.split("\t") for line in (out / "logs/dsub/submitted.tsv").read_text().splitlines()]
    assert len(rows) == 182
    check_job_graph({name: (number, dependency) for number, name, dependency in rows})
    head = subprocess.run(["git", "-C", str(copy), "rev-parse", "HEAD"], check=True, capture_output=True,
                          text=True).stdout.strip()
    assert json.loads((out / "code_provenance.json").read_text()) == {"commit": head, "uncommitted_changes": False}
    assert (out / "code/scripts/hc04_a01.py").is_file() and len(list((out / "runs").iterdir())) == 64 + 32 + 1
    again = subprocess.run(command, capture_output=True, text=True, env=environment)
    assert again.returncode and "already exists" in again.stderr
    assert (stub / "count").read_text().strip() == "40000182"


def test_probe_dry_run_is_one_small_job():
    import hc04_a01 as pilot
    settings, _ = pilot.load_plan()
    before = set(Path(settings["outdir"]).parent.glob("hc04_a01*"))
    done = subprocess.run(["bash", str(REPO / "config/dsub_submit_hc04_a01.sh"), "--probe", "--dry-run"], check=True,
                          capture_output=True, text=True, env=without_scheduler(PATH="/usr/bin:/bin"))
    line, = done.stdout.splitlines()
    job = shlex.split(line)
    assert job[:2] == ["dsub", "-n"] and job[2] == "hc04a01_probe" and "-D" not in job
    assert job[job.index("-q") + 1] == "arm" and "-aa" in job and job[job.index("-R") + 1] == "cpu=1"
    folder = job[-1].split()[-1]
    assert re.fullmatch(re.escape(settings["outdir"]) + r"_probe_\d{8}_\d{6}", folder)
    assert job[job.index("-o") + 1] == f"{folder}/logs/dsub/probe_%J.log"
    assert f"SNAP_CODE_PROVENANCE={folder}/code_provenance.json" in job[-1].split()
    assert job[-1].endswith(f"{folder}/code/scripts/hc04_a01.py probe --output-dir {folder}")
    assert set(Path(settings["outdir"]).parent.glob("hc04_a01*")) == before


def test_submitted_probe_command_runs_here(repository, stub):
    """The real programs run on synthetic input; then one missing program must fail the probe."""
    copy, out = repository
    done = subprocess.run(["bash", str(copy / "config/dsub_submit_hc04_a01.sh"), "--probe"], capture_output=True,
                          text=True, env=without_scheduler(PATH=f"{stub}:/usr/bin:/bin"))
    assert done.returncode == 0, done.stderr
    folder, = out.parent.glob(f"{out.name}_probe_*")
    assert (stub / "count").read_text().strip() == "40000001" and not out.exists()
    assert not (folder / "runs").exists()
    job = (stub / "last").read_text().splitlines()[-1]
    done = subprocess.run(["bash", "-c", job], capture_output=True, text=True)
    lines = [line.split("\t") for line in done.stdout.splitlines() if line.startswith(("PASS", "FAIL"))]
    assert done.returncode == 0 and "PROBE PASSED" in done.stdout, done.stdout + done.stderr
    assert not [line for line in lines if line[0] == "FAIL"]
    names = " ".join(line[1] for line in lines)
    for part in ("hictk", "snakemake", "cooltools", "matrix2insulation.pl on a synthetic", "Meltron.R", "without git"):
        assert part in names
    shutil.rmtree(folder / "tmp/probe")
    (folder / "bin/Rscript").write_text("#!/bin/sh\nexit 127\n")
    done = subprocess.run(["bash", "-c", job], capture_output=True, text=True)
    assert done.returncode == 1 and "PROBE FAILED" in done.stdout
    assert {line.split("\t")[1] for line in done.stdout.splitlines() if line.startswith("FAIL")} == {
        "final: R packages of Meltron", "final: Meltron.R --help"}


def test_output_dir_cannot_name_the_failed_run():
    import hc04_a01 as pilot
    with pytest.raises(SystemExit):
        pilot.main(["probe", "--output-dir", "/x/hc04_a01_d300m_upstream_cal"])


def test_depth_records_must_carry_the_submitted_commit(tmp_path, monkeypatch):
    import hc04_a01 as pilot
    settings, pairs = pilot.load_plan()
    settings["outdir"] = str(tmp_path)
    sample, row = next(iter(pilot.read_inventory(settings, pairs).items()))
    entry = dict(converged=True, nan_weight_frac_before=0.0, nan_weight_frac_after=0.0, nan_weight_frac_increase=0.0,
                 nan_weight_status="PASS")
    monkeypatch.setattr(pilot, "balance_audit", lambda *args: entry)
    code = {"commit": "a" * 40, "uncommitted_changes": False}
    record = dict(sample_id=sample, seed=settings["seed"], genome_target_cis=settings["target_cis"], is_merged=False,
                  genome_cis_before=int(row["D_genome"]), probability=float(row["p"]), cis_before=int(row["cis_A01"]),
                  cis_contacts=1, relative_error=0.0, by_chrom={"HC04_A01": entry}, **code)
    (tmp_path / "code_provenance.json").write_text(json.dumps(code))
    (tmp_path / "depth").mkdir()
    path = tmp_path / f"depth/{sample}.depth.json"
    path.write_text(json.dumps(record))
    assert pilot.audit_row(settings, row)["converged"] is True
    path.write_text(json.dumps({**record, "commit": None}))
    with pytest.raises(ValueError, match="commit"):
        pilot.audit_row(settings, row)


@pytest.fixture
def prepared(tmp_path):
    """Work folders of one pair whose stage A outputs are empty placeholders."""
    import hc04_a01 as pilot
    settings, pairs = pilot.load_plan()
    rows, out = pilot.read_inventory(settings, pairs), tmp_path / "out"
    settings, pair = {**settings, "outdir": str(out)}, pairs[0]
    out.mkdir()
    (out / "code").symlink_to(REPO, target_is_directory=True)
    samples = (pair["sample_a"], pair["sample_b"])
    pilot.make_run_folders(settings, [pair], {s: rows[s] for s in samples}, out)
    for sample in samples:
        touch(out, f"raw/{sample}/{sample}__HC04_A01.raw.cool", f"balanced/{sample}/{sample}__HC04_A01_iced.cool",
              f"depth/{sample}.depth.json", f"logs/extract_balance/{sample}.done")
    touch(out, "depth_table.tsv")
    return pilot, settings, pair, out


def touch(out, *names):
    for name in names:
        (out / name).parent.mkdir(parents=True, exist_ok=True)
        (out / name).touch()


def stage_scripts(settings, stage, name, targets):
    """The Python programs in the commands that Snakemake would run; the probe must try all of them."""
    import hc04_a01 as pilot
    command, run, environment, _ = pilot.planned_rules(settings, stage, name, targets)
    text = subprocess.run([*command, "-n", "--", *map(str, targets)], cwd=run, env=environment, capture_output=True,
                          text=True, check=True).stdout
    return set(re.findall(r"scripts/(\w+\.py)", "\n".join(
        line for line in text.splitlines() if line.strip().startswith("python"))))


def test_stage_b_plans_only_its_own_rules(prepared):
    pilot, settings, pair, out = prepared
    targets = [pilot.pair_file(out, scale, pair) for scale in pilot.SCALES]
    rules = pilot.planned_rules(settings, "pair", f"pair_{pair['pair_id']}", targets)[3]
    assert {"extract_expected_tsv", "compute_oe_matrix", "compute_gap_qc", "merge_window_pair_metrics"} <= rules
    assert not rules & {"compute_IS_chrom", "knn_empirical_pvalue", "meltron_per_comparison"}
    assert stage_scripts(settings, "pair", f"pair_{pair['pair_id']}", targets) <= set(SCRIPTS["pair"])
    sample = pair["sample_a"]
    target = [out / f"IS/{sample}/{sample}_IS.tsv"]
    assert pilot.planned_rules(settings, "is", f"is_{sample}", target)[3] == {"compute_IS_chrom", "merge_IS"}
    assert stage_scripts(settings, "is", f"is_{sample}", target) == set(SCRIPTS["is"])
    # A missing stage A file must stop the job; the workflow must not make it again from the unthinned source.
    (out / f"balanced/{sample}/{sample}__HC04_A01_iced.cool").unlink()
    with pytest.raises(RuntimeError, match="extract_and_balance_sample"):
        pilot.planned_rules(settings, "is", f"is_{sample}", target)


def test_stage_c_scores_with_the_depth_table_and_stops_at_the_union(prepared):
    pilot, settings, pair, out = prepared
    name = pair["pair_id"]
    for sample in (pair["sample_a"], pair["sample_b"]):
        touch(out, f"logs/expected/{sample}_cooltools.done", f"logs/expected/{sample}_to_npz.done",
              f"logs/oe/{sample}.done", f"oe/{sample}/{sample}__HC04_A01_oe.npz",
              f"cworld_insulation/{sample}/{sample}__HC04_A01.is_manifest.tsv",
              f"IS/{sample}/{sample}_IS.tsv")
    for scale in pilot.SCALES:
        root = f"window_scales/r4000/{scale}"
        for sample in (pair["sample_a"], pair["sample_b"]):
            stem = f"{root}/windows/{sample}/{sample}__HC04_A01"
            touch(out, f"{stem}_gaps.tsv", f"{stem}_window_qc.tsv", f"{root}/logs/gap_qc/{sample}.done",
                  f"{root}/logs/windows/{sample}.done")
        touch(out, *(f"{root}/window_compare/{name}/{name}_{kind}.tsv" for kind in
                     ("covariates", "gaussian_metrics", "tw", "window_pair_metrics")),
              f"background/{scale}/HiC_window_background.tsv")
    command, run, environment, rules = pilot.planned_rules(settings, "final", "final", [pilot.union_file(out, pair)])
    assert rules == {"validate_knn_background", "knn_empirical_pvalue", "meltron_per_comparison",
                     "build_is_change_candidates"}
    text = subprocess.run([*command, "-n", "--", str(pilot.union_file(out, pair))], cwd=run, env=environment,
                          capture_output=True, text=True, check=True).stdout
    assert stage_scripts(settings, "final", "final", [pilot.union_file(out, pair)]) == set(SCRIPTS["final"])
    assert text.count("--depth-table") == 5 and text.count("--calibration-diagnostics") == 5
    assert text.count(f"--exclude-accessions \"{pair['unit']}\"") == 5
    with pytest.raises(RuntimeError, match="call_is_change_loci"):
        pilot.planned_rules(settings, "final", "final", [
            out / f"multiscale/r4000/{name}/is_change/{name}_is_change_loci.tsv"])


@pytest.mark.parametrize("converged, growth", [(False, 0.0), (True, None)])
def test_one_bad_replicate_closes_the_gate(tmp_path, monkeypatch, converged, growth):
    import hc04_a01 as pilot
    settings, pairs = pilot.load_plan()
    settings["outdir"] = str(tmp_path)
    bad = pairs[5]["sample_b"]
    monkeypatch.setattr(pilot, "audit_row", lambda settings, row: dict(
        sample_id=row["sample_id"], converged=converged or row["sample_id"] != bad,
        nan_weight_frac_increase=growth if row["sample_id"] == bad else 0.0))
    with pytest.raises(ValueError, match="of 64 replicates converged"):
        pilot.audit(settings, pilot.read_inventory(settings, pairs))
    assert (tmp_path / "summary/A_ice_convergence.tsv").is_file() and not (tmp_path / "depth_table.tsv").exists()


def test_inventory_only_accepts_exact_single_chromosome_files(tmp_path):
    import hc04_a01 as pilot
    raw = tmp_path / "chr1.raw.cool"
    with h5py.File(raw, "w") as handle:
        handle.attrs.update({"bin-size": 4000, "cis": 510, "sum": 510, "nbins": 10,
                             "storage-mode": "symmetric-upper"})
        handle["chroms/name"] = [b"chr1"]
        handle["chroms/length"] = [40_000]
        handle["pixels/count"] = [510]
    assert pilot.chrom_metadata(raw, "chr1") == (510, 40_000)
    with pytest.raises(ValueError):
        pilot.chrom_metadata(raw, "chr2")
    with pytest.raises(ValueError):
        pilot.chrom_metadata(raw, "chr1", balanced=True)
    with h5py.File(raw, "r+") as handle:
        handle.attrs["sum"] = 511
    with pytest.raises(ValueError):
        pilot.chrom_metadata(raw, "chr1")


def test_pool_rejects_pair_leakage_and_foreign_chromosomes(tmp_path):
    import hc04_a01 as pilot
    _, pairs = pilot.load_plan()
    pair = pairs[0]
    path = tmp_path / "one.tsv"
    row = dict(comparison=pair["pair_id"], sample_a=pair["sample_a"], sample_b=pair["sample_b"], chrom="HC04_A01")
    pd.DataFrame([row]).to_csv(path, sep="\t", index=False)
    assert len(pilot.read_pair(path, pair)) == 1
    for wrong in ({"chrom": "HC04_D01"}, {"sample_a": pairs[1]["sample_a"]}, {"comparison": "bad"}):
        pd.DataFrame([{**row, **wrong}]).to_csv(path, sep="\t", index=False)
        with pytest.raises(ValueError):
            pilot.read_pair(path, pair)


def test_summary_uses_finite_p_values_and_reports_pair_range():
    import summarize_hc04_a01 as summary
    rows = []
    for pair, values in (("one", [0.05, np.nan]), ("two", [0.051, 0.7, 0.01])):
        frame = pd.DataFrame({f"{m}_empirical_pvalue": values for m in range(5)})
        rows.extend(summary.pvalue_rows(frame, dict(scale="w25", pair_id=pair, role="tuning")))
    combined = summary.pvalue_summary(pd.DataFrame(rows))
    pooled = combined.loc[combined.role == "all"]
    assert len(pooled) == 5
    assert (pooled.n_finite == 4).all() and (pooled.pooled_rate == 0.5).all()
    np.testing.assert_allclose(pooled.pair_mean, 2 / 3)
    np.testing.assert_allclose(pooled.pair_min, 1 / 3)
    assert (pooled.pair_max == 1).all()


def test_summary_checks_loo_and_preserves_failure():
    import summarize_hc04_a01 as summary
    audit = dict(comparison="q", excluded_units={"u": 4}, query_units=["u"], remaining_pairs=2,
                 overlap_units=[], remaining_units=["v", "w"], allow_overlap=False,
                 depth={"rho": 1.01, "pair_ratio": 1.1, "target_cis": 300000000},
                 support={"in_box": {"EC": .96, "IB": .98, "SP": .97}, "joint_in_box": .9,
                          "quantile_box": {key: [0, 1] for key in ("EC", "IB", "SP")}},
                 knn_distance={"R": 1., "R_95": 1.2}, support_tier="FAIL", tier="FAIL",
                 k=1000, n_valid=30000, support_reasons=["background is too small"],
                 calibration_diagnostics=True, analysis_role="exploratory", pass_eligible=False,
                 window_bins=25, resolution_bp=4000, step_bins=5, background_mode="knn")
    pair = {"pair_id": "q", "unit": "u", "role": "tuning"}
    row = summary.support_row(audit, pair, {"u", "v", "w"}, "w25")
    assert row["support_tier"] == "FAIL" and row["IB_in_box"] == .98 and row["R_95"] == 1.2
    for change in (dict(overlap_units=["u"]), dict(remaining_pairs=1), dict(pass_eligible=True)):
        with pytest.raises(ValueError):
            summary.support_row({**audit, **change}, pair, {"u", "v", "w"}, "w25")


def test_meltron_and_union_diagnostics():
    import summarize_hc04_a01 as summary
    frame = pd.DataFrame({"meltron_melting_score": [np.inf, 0.], "meltron_compaction_score": [-np.inf, np.nan],
                          "meltron_passes_filter": [True, False]})
    row = summary.meltron_stats(frame)
    assert row["inf_count"] == 2 and row["pass_rate"] == 0.5
    union = pd.DataFrame({"chrom": ["HC04_A01"] * 2, "region_start": [0, 50], "region_end": [20, 80]})
    stats = summary.union_stats(union, 100)
    assert stats["coverage"] == 0.5 and stats["median_length_bp"] == 25
    assert summary.union_stats(union.iloc[:0], 100)["coverage"] == 0
    with pytest.raises(ValueError):
        summary.union_stats(union.assign(region_start=[0, 10]), 100)
