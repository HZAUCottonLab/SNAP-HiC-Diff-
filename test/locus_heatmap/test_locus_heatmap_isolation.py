"""Run the real checkpoint and worker Snakemake in disposable compute fixtures."""
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import subprocess
import sys

import cooler
import h5py
import numpy as np
import pandas as pd
import pytest
import scipy.sparse as sp
import yaml

REPO = Path(__file__).resolve().parents[2]
COMPARISON = "H1398_vs_L134"


def test_context_separates_source_and_output_and_uses_pairs_file(tmp_path):
    module_path = REPO / "scripts/locus_heatmap_workflow.py"
    assert module_path.is_file(), "shared heatmap context module is missing"
    spec = importlib.util.spec_from_file_location("heatmap_context_under_test", module_path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    pairs = tmp_path / "pairs.yaml"
    pairs.write_text("comparisons:\n- {name: custom, sample_a: actual_A, sample_b: actual_B}\n")
    cfg = {"outdir": "figures", "locus_heatmap_source_outdir": "upstream",
           "resolution": 4000, "chroms": ["chr1"],
           "window_compare": {"pairs_file": str(pairs)}}
    before = set(tmp_path.rglob("*"))
    context = module.heatmap_context(cfg, REPO)
    assert context["OUTDIR"] == "figures"
    assert context["SOURCE_OUTDIR"] == "upstream"
    assert context["MULTISCALE_ROOT"] == "figures/multiscale/r4000"
    assert context["SCALE_ROOT"] == "upstream/window_scales/r4000"
    assert context["CHROMS"] == ["chr1"]
    assert context["COMPARISON_SAMPLES"]["custom"] == ("actual_A", "actual_B")
    assert before == set(tmp_path.rglob("*")), "context construction must not write files"


def test_context_prefers_explicit_pairs_override(tmp_path):
    spec = importlib.util.spec_from_file_location("heatmap_pairs_context", REPO / "scripts/locus_heatmap_workflow.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    default_pairs = tmp_path / "default.yaml"
    default_pairs.write_text("comparisons:\n- {name: old, sample_a: wrong_A, sample_b: wrong_B}\n")
    override_pairs = tmp_path / "override.yaml"
    override_pairs.write_text("comparisons:\n- {name: custom, sample_a: actual_A, sample_b: actual_B}\n")
    context = module.heatmap_context({"outdir": "output", "resolution": 4000,
        "window_compare": {"pairs_file": str(default_pairs)},
        "locus_heatmap_pairs_file": str(override_pairs)}, REPO)
    assert context["COMPARISON_SAMPLES"] == {"custom": ("actual_A", "actual_B")}


def _fixture(tmp_path, chrom_sizes=None):
    root = tmp_path / "fixture"
    root.mkdir()
    for name in ("rules", "scripts", "env"):
        (root / name).symlink_to(REPO / name, target_is_directory=True)
    (root / "config").mkdir()
    cfg = yaml.safe_load((REPO / "config/config.yaml").read_text())
    cfg.update(outdir=str(root / "output"), locus_heatmap_source_outdir=str(root / "source"), chroms=["chr1"])
    cfg["locus_heatmap"].update(context_bp=8000, formats=["png", "pdf"], dpi=30)
    pairs = root / "config/pairs.yaml"
    pairs.write_text("comparisons:\n- {name: H1398_vs_L134, sample_a: H1398, sample_b: L134}\n")
    cfg["window_compare"]["pairs_file"] = str(pairs)
    config_path = root / "config/config.yaml"
    config_path.write_text(yaml.safe_dump(cfg))
    (root / "config/chroms.yaml").write_text("chroms: [chr1]\n")
    source = root / "source"
    loci = source / f"multiscale/r4000/{COMPARISON}/is_change/{COMPARISON}_is_change_loci.boundary_annotated.tsv"
    loci.parent.mkdir(parents=True)
    row = dict(comparison=COMPARISON, region_id=1, chrom="chr1", event_start=8000,
               event_end=12000, summit=8000, is_change_type="transition", confidence_tier="primary",
               rank_within_region=1, point_state="gained_in_B", point_source="summit", point_bp=8000,
               evidence_tier="high", discovery_mode="synthetic", insulation_direction="stronger_in_B",
               refinement_direction="valley", bs_a=0.0, bs_b=0.5, delta_bs=0.5,
               direction_evaluable=True, boundary_state="gained_in_B")
    pd.DataFrame([row]).to_csv(loci, sep="\t", index=False)
    chrom_sizes = chrom_sizes or {"H1398": 32000, "L134": 32000}
    for sample in ("H1398", "L134"):
        size = chrom_sizes[sample]
        starts = np.arange(0, size, 4000)
        n_bins = len(starts)
        bins = pd.DataFrame({"chrom": "chr1", "start": starts, "end": np.minimum(starts + 4000, size)})
        pixels = pd.DataFrame([(i, j, (i + j) % 7 + 1) for i in range(n_bins) for j in range(i, n_bins)],
                              columns=["bin1_id", "bin2_id", "count"])
        for folder, suffix in (("raw", ".raw.cool"), ("balanced", "_iced.cool")):
            path = source / folder / sample / f"{sample}__chr1{suffix}"
            path.parent.mkdir(parents=True)
            cooler.create_cooler(str(path), bins, pixels)
            if folder == "balanced":
                with h5py.File(path, "r+") as handle:
                    handle["bins"].create_dataset("weight", data=np.ones(n_bins))
        oe = source / f"oe/{sample}/{sample}__chr1_oe.npz"
        oe.parent.mkdir(parents=True)
        sp.save_npz(str(oe), sp.csr_matrix(np.ones((n_bins, n_bins)) * 0.25))
        gaps = source / f"window_scales/r4000/w100/windows/{sample}/{sample}__chr1_gaps.tsv"
        gaps.parent.mkdir(parents=True)
        gaps.write_text("chrom\tbin_start\tbin_end\n")
    events = source / f"tad_boundary_events/{COMPARISON}.boundary_events.tsv"
    events.parent.mkdir()
    events.write_text("event_id\tchrom\tevent_start\tevent_end\n")
    _fixture_provenance(root, config_path, loci)
    from track_fixture import seed_tracks
    seed_tracks(source)
    sentinel = root / "UPSTREAM_SENTINEL"
    # The normal external workflow would offer an 80-thread producer for missing inputs.
    (root / "Snakefile").write_text(
        f'rule compute_gap_qc:\n    output: "{source}/oe/H1398/H1398__chr1_oe.npz"\n'
        '    threads: 80\n'
        f'    shell: "touch {sentinel}; exit 91"\n'
        'rule unify_tad_boundaries:\n    output: "unused.boundaries"\n'
        f'    shell: "touch {sentinel}; exit 92"\n'
    )
    heatmaps = root / f"output/multiscale/r4000/{COMPARISON}/is_change/locus_heatmaps"
    return root, config_path, loci, heatmaps


def _fixture_provenance(root, config_path, loci):
    """Publish a complete, internally verified synthetic scientific baseline.

    Real sample names select manifest rows only; all matrices/tables are local
    synthetic inputs. The renderer never opens or hashes those real mcools.
    """
    sys.path.insert(0, str(REPO / "scripts"))
    import verify_locus_heatmap_provenance as provenance
    from is_boundary_io import UNIFIED_BOUNDARY_COLUMNS, BOUNDARY_EVENT_COLUMNS
    from is_boundary_point_state import attach_point_state
    source = root / "source"
    boundary_root = source / "tad_boundaries"
    boundary_root.mkdir(exist_ok=True)
    boundaries, unified = {}, {}
    for side, sample, start, end in (("a", "H1398", 0, 4000), ("b", "L134", 8000, 16000)):
        frame = pd.DataFrame([( "chr1", start, end, "U1", (start + end) // 2, "raw_only",
            "raw", "R1", "", "4000", 1, 1, "")], columns=UNIFIED_BOUNDARY_COLUMNS)
        path = boundary_root / f"{sample}.multires.unified.boundaries.tsv"
        frame.to_csv(path, sep="\t", index=False)
        boundaries[side], unified[side] = frame, str(path)
    frame = pd.read_csv(loci, sep="\t")
    annotated, mapping = attach_point_state(frame.reset_index(drop=True), boundaries["a"], boundaries["b"],
        "H1398", "L134", COMPARISON, 4000, 12000)
    annotated.drop(columns="locus_key", errors="ignore").to_csv(loci, sep="\t", index=False)
    paths = provenance.source_paths(source, COMPARISON, 4000)
    annotated.iloc[:0].drop(columns="locus_key", errors="ignore").to_csv(paths["preliminary"], sep="\t", index=False)
    mapping.to_csv(paths["point_map"], sep="\t", index=False)
    pd.DataFrame(columns=BOUNDARY_EVENT_COLUMNS).to_csv(paths["events"], sep="\t", index=False)
    pd.DataFrame({"metric": ["jitter_threshold_bp"], "value": [12000]}).to_csv(paths["matching_qc"], sep="\t", index=False)
    assert provenance.verify_compatibility(paths, boundaries, COMPARISON, ("H1398", "L134"), 4000, 12000) == []
    relevant, _, _, _ = provenance.scientific_configuration(config_path, paths["matching_qc"], ("H1398", "L134"))
    report = {"schema_version": 2, "comparison": COMPARISON, "sample_a": "H1398", "sample_b": "L134",
        "compatible": True, "point_state_equal": True, "point_map_equal": True, "event_members_equal": True,
        "source_paths": paths, "source_hashes": {k: provenance.sha256(v) for k, v in paths.items()},
        "unified_paths": unified, "unified_sha256": {k: provenance.sha256(v) for k, v in unified.items()},
        "scientific_config_sha256": provenance._json_hash(relevant)}
    (source / "tad_boundary_events" / f"{COMPARISON}.locus_heatmap_provenance.json").write_text(json.dumps(report))


def _cluster_commands(root):
    """Execute real generated workers synchronously inside the allocated node."""
    submit = root / "submit.py"
    submit.write_text('''import hashlib, json, pathlib, re, subprocess, sys
root = pathlib.Path(__file__).parent
script = pathlib.Path(sys.argv[-1])
text = script.read_text()
properties = json.loads(next(line.split("=", 1)[1] for line in text.splitlines() if line.startswith("# properties =")))
def stamp():
    result = {}
    for name in ("batches.tsv", "effective_config.json"):
        path = next(root.glob("output/multiscale/r4000/*/is_change/locus_heatmaps/" + name), None)
        result[name] = None if path is None else [path.stat().st_mtime_ns, hashlib.sha256(path.read_bytes()).hexdigest()]
    return result
before = stamp()
executed = re.sub(r" --allowed-rules .*?(?= --|$)", "", text)
worker = root / ("worker_" + str(properties["jobid"]) + ".sh")
worker.write_text(executed)
result = subprocess.run(["bash", str(worker)], text=True, capture_output=True)
record = {"rule": properties["rule"], "threads": properties["threads"], "jobscript": text,
          "executed_jobscript": executed,
          "before": before, "after": stamp(), "returncode": result.returncode,
          "output": result.stdout + result.stderr}
with (root / "workers.jsonl").open("a") as handle:
    handle.write(json.dumps(record) + "\\n")
if result.returncode:
    print(record["output"], file=sys.stderr)
    sys.exit(result.returncode)
print("fixture" + str(properties["jobid"]))
''')
    status = root / "status.sh"
    status.write_text("#!/bin/bash\nprintf 'success\\n'\n")
    return ["--executor", "cluster-generic", "--jobs", "2", "--cluster-generic-submit-cmd",
            f"{sys.executable} {submit}", "--cluster-generic-status-cmd", f"bash {status}",
            "--max-status-checks-per-second", "10", "--seconds-between-status-checks", "1"]


def _run(root, config, heatmaps, name, extra=(), cluster=True, configfiles=()):
    entry = REPO / "Snakefile.locus_heatmap"
    assert entry.is_file(), "dedicated entry is missing"
    argv = ["snakemake", "--snakefile", str(entry), "--cores", "1", "--local-cores", "1",
            "--configfile", str(config), *map(str, configfiles), "--printshellcmds", "--latency-wait", "2"]
    # Verify the exact existing environment before allowing Snakemake to use
    # conda. A missing hash fails here, before any environment creation attempt.
    prefix = next(parent / ".snakemake/conda" for parent in (REPO, *REPO.parents)
                  if (parent / ".snakemake/conda/59271960b794774df1c934b1e7affef8_/bin/python").is_file())
    digest = hashlib.md5(str(prefix.resolve()).encode() + (REPO / "env/SNAP-HiC-Diff.yaml").read_bytes()).hexdigest()
    environment = prefix / (digest + "_")
    assert (environment / "bin/python").is_file(), f"unbuilt environment: {environment}; YAML=env/SNAP-HiC-Diff.yaml"
    assert Path(str(environment) + ".env_setup_done").is_file(), f"incomplete environment: {environment}"
    (root / "environment.txt").write_text(str(environment) + "\n")
    argv += ["--use-conda", "--conda-prefix", str(prefix)]
    if cluster:
        argv += _cluster_commands(root)
    argv += list(extra) + [str(heatmaps / "prune_report.tsv")]
    (root / f"{name}.argv.json").write_text(json.dumps(argv))
    result = subprocess.run(argv, cwd=root, env={**os.environ, "PYTHONDONTWRITEBYTECODE": "1", "CONDA_OFFLINE": "true"},
                            text=True, capture_output=True, timeout=240)
    (root / f"{name}.log").write_text(result.stdout + result.stderr)
    return result, result.stdout + result.stderr


def _assert_isolated(root, text):
    assert not (root / "UPSTREAM_SENTINEL").exists()
    assert "compute_gap_qc" not in text and "unify_tad_boundaries" not in text
    assert "threads: 80" not in text
    workers = [json.loads(line) for line in (root / "workers.jsonl").read_text().splitlines()]
    assert workers
    assert {r["rule"] for r in workers} <= {"filter_locus_heatmap", "scan_locus_heatmap", "plot_locus_heatmap_batch", "summarize_locus_states", "aggregate_loci"}
    for worker in workers:
        assert worker["returncode"] == 0, worker["output"]
        assert worker["threads"] == 1
        # Reproduce the worst case independently of whether this Snakemake
        # version naturally omitted the flag for this particular worker.
        assert "--allowed-rules" not in worker["executed_jobscript"]
        assert "Snakefile.locus_heatmap" in worker["jobscript"]
        assert "compute_gap_qc" not in worker["output"]
        assert "unify_tad_boundaries" not in worker["output"]
        if worker["rule"] == "plot_locus_heatmap_batch":
            assert "localcheckpoint scan_locus_heatmap:" not in worker["output"]
            assert "localrule effective_locus_heatmap_config:" not in worker["output"]
            assert worker["after"] == worker["before"], "worker rewrote frozen checkpoint batches"
            assert worker["after"]["effective_config.json"] is not None
    return workers


def test_preview_never_writes_snapshot_or_batches(tmp_path):
    root, cfg, _, heatmaps = _fixture(tmp_path)
    result, text = _run(root, cfg, heatmaps, "preview", extra=["-n"], cluster=False)
    assert result.returncode == 0, text
    assert not (heatmaps / "effective_config.json").exists()
    assert not (heatmaps / "batches.tsv").exists()


def test_merged_configurations_reach_actual_render_and_revert(tmp_path):
    from PIL import Image
    root, cfg, _, heatmaps = _fixture(tmp_path)
    default = yaml.safe_load(cfg.read_text())
    default["smoothing"]["sigma"] = 1.25
    cfg.write_text(yaml.safe_dump(default))
    override = root / "config/extra.yaml"
    override.write_text(yaml.safe_dump({"locus_heatmap": {"dpi": 36, "context_bp": 16000,
                                                       "formats": ["png"]}, "smoothing": {"sigma": 2.5}}))
    cli = ["--config", "locus_heatmap=" + json.dumps({"dpi": 42, "context_bp": 12000, "formats": ["png"]}),
           "smoothing=" + json.dumps({"sigma": 3.5}), "--"]
    phases = [("default", (), (), 30, 8000, ["png", "pdf"], 1.25),
              ("extra", (), (override,), 36, 16000, ["png"], 2.5),
              ("cli", cli, (override,), 42, 12000, ["png"], 3.5),
              ("reverted", (), (), 30, 8000, ["png", "pdf"], 1.25)]
    hashes, stamps, widths = [], [], []
    for name, extra, configfiles, dpi, context, formats, sigma in phases:
        result, text = _run(root, cfg, heatmaps, name, extra=extra, configfiles=configfiles, cluster=name == "cli")
        assert result.returncode == 0, text
        if name == "cli":
            _assert_isolated(root, text)
        snapshot = heatmaps / "effective_config.json"
        merged = json.loads(snapshot.read_text())
        assert merged["locus_heatmap"]["dpi"] == dpi
        assert merged["locus_heatmap"]["context_bp"] == context
        assert merged["locus_heatmap"]["formats"] == formats
        assert merged["smoothing"]["sigma"] == sigma
        table = pd.read_csv(heatmaps / "batch_b0000.manifest.tsv", sep="\t", keep_default_na=False)
        assert table["status"].tolist() == ["ok"]
        assert table["plot_end"].tolist() == [12000 + context]
        assert table["config_sha256"].tolist() == [hashlib.sha256(snapshot.read_bytes()).hexdigest()]
        assert table["status_detail"].tolist() == [""]
        for key, path_key in (("boundaries_a_sha256", "boundaries_a"), ("boundaries_b_sha256", "boundaries_b"),
                              ("provenance_sha256", "provenance_report")):
            assert table[key].tolist() == [hashlib.sha256(Path(merged[path_key]).read_bytes()).hexdigest()]
        if formats == ["png"]:
            assert table["pdf"].tolist() == [""]
            assert not list(heatmaps.rglob("*.pdf")), "prune must remove the old PDF"
        assert not list(root.rglob("nan"))
        png = Path(table.iloc[0]["png"])
        with Image.open(png) as image:
            widths.append(image.width)
            image_size = list(image.size)
        evidence = root / "phase-evidence" / name
        evidence.mkdir(parents=True)
        (evidence / "effective_config.json").write_bytes(snapshot.read_bytes())
        (evidence / "manifest.tsv").write_bytes((heatmaps / "batch_b0000.manifest.tsv").read_bytes())
        for fmt in formats:
            (evidence / ("figure." + fmt)).write_bytes(Path(table.iloc[0][fmt]).read_bytes())
        (evidence / "render-proof.json").write_text(json.dumps({"dpi": dpi, "context_bp": context,
            "formats": formats, "sigma": sigma, "image_size": image_size,
            "image_sha256": hashlib.sha256(png.read_bytes()).hexdigest(),
            "config_sha256": table.iloc[0]["config_sha256"], "plot_end": int(table.iloc[0]["plot_end"])}))
        hashes.append(table.iloc[0]["config_sha256"])
        stamps.append(png.stat().st_mtime_ns)
    assert hashes[0] == hashes[3] and len(set(hashes)) == 3
    assert len(set(stamps)) == 4, "every configuration transition must redraw"
    assert widths[1] > widths[0] and widths[2] > widths[1] and widths[3] == widths[0]


@pytest.mark.parametrize("scenario", ["cold", "force_batch", "updated_scan"])
def test_real_cluster_workers_are_isolated_and_do_not_rewrite_batches(tmp_path, scenario):
    root, cfg, loci, heatmaps = _fixture(tmp_path)
    if scenario == "cold":
        config = yaml.safe_load(cfg.read_text())
        config["locus_heatmap"]["loci_per_batch"] = 1
        cfg.write_text(yaml.safe_dump(config))
        frame = pd.read_csv(loci, sep="\t")
        second = frame.iloc[0].copy()
        second["region_id"] = 2
        second["summit"] = second["point_bp"] = 12000
        pd.concat([frame, second.to_frame().T]).to_csv(loci, sep="\t", index=False)
        _fixture_provenance(root, cfg, loci)
    result, text = _run(root, cfg, heatmaps, "cold")
    assert result.returncode == 0, text
    workers = _assert_isolated(root, text)
    if scenario == "cold":
        assert sum(worker["rule"] == "plot_locus_heatmap_batch" for worker in workers) == 2
    manifest = heatmaps / "batch_b0000.manifest.tsv"
    table = pd.read_csv(manifest, sep="\t")
    assert table["status"].tolist() == ["ok"]
    images = [Path(table.iloc[0][fmt]) for fmt in ("png", "pdf")]
    assert all(p.is_file() and p.stat().st_size for p in images)
    batches = heatmaps / "batches.tsv"
    before = (batches.stat().st_mtime_ns, hashlib.sha256(batches.read_bytes()).hexdigest())
    snapshot = heatmaps / "effective_config.json"
    snapshot_before = (snapshot.stat().st_mtime_ns, hashlib.sha256(snapshot.read_bytes()).hexdigest())
    image_times = [p.stat().st_mtime_ns for p in images]
    if scenario == "cold":
        worker_count = len((root / "workers.jsonl").read_text().splitlines())
        result, text = _run(root, cfg, heatmaps, "unchanged")
        assert result.returncode == 0, text
        assert "Nothing to be done" in text
        assert len((root / "workers.jsonl").read_text().splitlines()) == worker_count
        assert [p.stat().st_mtime_ns for p in images] == image_times
        assert before == (batches.stat().st_mtime_ns, hashlib.sha256(batches.read_bytes()).hexdigest())
    elif scenario == "force_batch":
        result, text = _run(root, cfg, heatmaps, "forced", ["--forcerun", "plot_locus_heatmap_batch", "--"])
        assert result.returncode == 0, text
        assert before == (batches.stat().st_mtime_ns, hashlib.sha256(batches.read_bytes()).hexdigest())
        assert [p.stat().st_mtime_ns for p in images] != image_times
    else:
        frame = pd.read_csv(loci, sep="\t")
        frame["point_bp"] = 12000
        frame["summit"] = 12000
        frame.to_csv(loci, sep="\t", index=False)
        _fixture_provenance(root, cfg, loci)
        result, text = _run(root, cfg, heatmaps, "updated")
        assert result.returncode == 0, text
        assert pd.read_csv(batches, sep="\t")["point_bp"].tolist() == [12000]
        assert batches.stat().st_mtime_ns != before[0]
    _assert_isolated(root, text)
    assert snapshot_before == (snapshot.stat().st_mtime_ns, hashlib.sha256(snapshot.read_bytes()).hexdigest())


def test_missing_source_input_fails_without_loading_external_producer(tmp_path):
    root, cfg, _, heatmaps = _fixture(tmp_path)
    missing = root / "source/oe/H1398/H1398__chr1_oe.npz"
    missing.unlink()
    result, text = _run(root, cfg, heatmaps, "missing", cluster=False)
    assert result.returncode != 0
    assert "MissingInputException" in text, text
    assert str(missing) in text
    assert not (root / "UPSTREAM_SENTINEL").exists()
    assert "compute_gap_qc" not in text and "unify_tad_boundaries" not in text


@pytest.mark.parametrize("size_a,size_b", [(18000, 20000), (20000, 18000)])
def test_provenance_backed_workflow_renders_shared_terminal_grid(tmp_path, size_a, size_b):
    root, cfg, _, heatmaps = _fixture(tmp_path, {"H1398": size_a, "L134": size_b})
    result, text = _run(root, cfg, heatmaps, "terminal", cluster=False)
    assert result.returncode == 0, text
    table = pd.read_csv(heatmaps / "batch_b0000.manifest.tsv", sep="\t", keep_default_na=False)
    assert table["status"].tolist() == ["ok"]
    assert table["status_detail"].tolist() == [""]
    assert table["plot_start"].tolist() == [0]
    assert table["plot_end"].tolist() == [16000]
    for fmt in ("png", "pdf"):
        image = Path(table.iloc[0][fmt])
        assert image.is_file() and image.stat().st_size
    assert not (root / "UPSTREAM_SENTINEL").exists()
