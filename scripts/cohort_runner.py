#!/usr/bin/env python3
"""One compute-node controller for audited, resumable cohort phases."""
import argparse
from collections import Counter
from copy import deepcopy
import fcntl
import hashlib
import json
import os
from pathlib import Path
import shlex
import subprocess
import sys
import time

import pandas as pd
import yaml

from audit_cohort import audit_samples, audit_comparisons
from cohort_catalog import write_stable, validate_cohort
from cohort_targets import stage_targets

REPO = Path(__file__).resolve().parents[1]


def pending_comparisons(pairs, ready_names):
    return [p["name"] for p in pairs if p["name"] not in ready_names]


def immutable_config(path, config):
    path = Path(path)
    text = yaml.safe_dump(config, sort_keys=False)
    if path.exists() and path.read_text() != text:
        raise ValueError(f"immutable configuration changed: {path}")
    write_stable(path, text)


def resource_jobs(cpu_budget, ceiling):
    if cpu_budget < 80 or ceiling < 1:
        raise ValueError("CPU budget must permit one 80-core job")
    return min(ceiling, cpu_budget // 80)



def is_concurrency(policy, extraction_threads):
    return max(1, min(int(policy['is_jobs']), int(policy['cpu_budget']) // max(4, extraction_threads)))


class CapacityError(ValueError):
    pass


def capacity_gate(report, policy, remaining, free_bytes, free_files, used_bytes=0, used_files=0):
    need_bytes = 2 * report['max_pair_bytes'] * remaining
    need_files = 2 * report['max_pair_files'] * remaining
    if free_bytes < need_bytes:
        raise CapacityError('current filesystem byte capacity is insufficient')
    if free_files is not None and free_files < need_files:
        raise CapacityError('current filesystem inode/file capacity is insufficient')
    for key, unlimited, need, used in [('storage_budget_bytes', 'no_user_storage_quota', need_bytes, used_bytes),
                                       ('storage_budget_files', 'no_user_file_quota', need_files, used_files)]:
        if key not in policy and not policy.get(unlimited, False):
            raise CapacityError(f'account capacity unconfirmed: set {key} or verified {unlimited}')
        if key in policy and int(policy[key]) - used < need:
            raise CapacityError(f'account remaining capacity is insufficient: {key}')
    return dict(required_bytes=need_bytes, required_files=need_files, free_bytes=free_bytes, free_files=free_files)


COMPARISON_RULES = ['compute_window_pair_covariates', 'compare_gaussian_smoothed_windows',
    'compare_iced_windows_tw', 'merge_window_pair_metrics', 'knn_empirical_pvalue',
    'meltron_per_comparison', 'build_is_change_candidates', 'call_is_change_loci',
    'call_tad_boundary_events', 'annotate_is_change_boundaries', 'plot_is_change_loci',
    'effective_locus_heatmap_config', 'filter_locus_heatmap', 'scan_locus_heatmap',
    'verify_locus_heatmap_provenance', 'plot_locus_heatmap_batch', 'prune_locus_heatmaps']

def load_pairs(path):
    return (yaml.safe_load(Path(path).read_text()) or {}).get("comparisons", [])


class Controller:
    def __init__(self, run, dry=False):
        self.run = Path(run).resolve()
        self.dry = dry
        self.config = yaml.safe_load((self.run / "config/base.yaml").read_text())
        self.samples = pd.read_csv(self.run / "manifest.tsv", sep="\t", dtype=str).sample_id.tolist()
        self.reload_policy()

    def reload_policy(self):
        self.policy = dict(cpu_budget=640, jobs=8, is_jobs=64, submit_rate=2, status_rate=5)
        policy = self.run / 'resource_policy.json'
        if policy.exists():
            self.policy.update(json.loads(policy.read_text()))
        self.jobs = resource_jobs(int(self.policy['cpu_budget']), int(self.policy['jobs']))

    def event(self, stage, state, **details):
        record = dict(time=time.strftime("%Y-%m-%dT%H:%M:%S%z"), stage=stage, state=state,
                      job_id=os.environ.get("BATCH_JOB_ID", os.environ.get("CCS_JOB_ID", "")), **details)
        self.run.joinpath("status").mkdir(exist_ok=True)
        with (self.run / "status/events.jsonl").open("a") as handle:
            handle.write(json.dumps(record) + "\n")
        print(json.dumps(record), flush=True)

    def snapshot(self, label, pairs):
        cfg = deepcopy(self.config)
        cfg["window_compare"]["pairs_file"] = str(Path(pairs).resolve())
        cfg["cohort_sample_baselines"] = str(self.run / "provenance/samples")
        cfg["cohort_code_provenance"] = str(self.run / "provenance/code")
        # Existing benchmarks peak at ~12 GB RSS; four ARM cores reserve 16-20 GB.
        cfg["meltron"]["cworld_is"]["chrom_job_threads"] = 4
        cfg["meltron"]["cworld_is"]["merge_job_threads"] = 2
        path = self.run / f"config/{label}.yaml"
        science_path = self.run / 'config/science.yaml'
        cfg['effective_config_path'] = str(science_path)
        science = deepcopy(cfg)
        science['window_compare']['pairs_file'] = str(self.run / 'pairs/all.yaml')
        immutable_config(science_path, science)
        immutable_config(path, cfg)
        return path, cfg

    def snakemake(self, label, phase, samples, pairs, jobs=None, force_rules=(), comparisons_override=None):
        snapshot, cfg = self.snapshot(label, pairs)
        comparisons = [p["name"] for p in load_pairs(pairs)] if comparisons_override is None else comparisons_override
        targets = stage_targets(phase, samples, comparisons, cfg)
        target_file = self.run / f"targets/{label}.txt"
        write_stable(target_file, "\n".join(targets) + "\n")
        if not targets:
            return
        prefix = os.environ.get("CONDA_PREFIX_DIR", "/share/home/xhhuang24/project/PanTE/SNAP-HiC-Diff/.snakemake/conda")
        cmd = ["snakemake", "--snakefile", str(REPO / "Snakefile"), "--directory", str(REPO),
               "--executor", "cluster-generic", "--use-conda", "--conda-prefix", prefix,
               "--jobs", str(jobs or self.jobs), "--local-cores", "2",
               "--configfile", str(snapshot), "--rerun-incomplete", "--keep-going", "--latency-wait", "180",
               "--max-jobs-per-second", str(self.policy["submit_rate"]),
               "--max-status-checks-per-second", str(self.policy["status_rate"]),
               "--cluster-generic-submit-cmd", f"bash {shlex.quote(str(REPO / 'config/dsub_submit.sh'))} {{threads}} {{rulename}}",
               "--cluster-generic-status-cmd", f"bash {shlex.quote(str(REPO / 'config/dsub_status.sh'))}",
               "--cluster-generic-cancel-cmd", "dkill", "--cluster-generic-cancel-nargs", "1"]
        if self.dry:
            cmd += ["--dry-run"]
        if force_rules:
            cmd += ["--forcerun", *force_rules]
        cmd += ["--", *targets]
        write_stable(self.run / f"targets/{label}.argv.json", json.dumps(cmd, indent=2) + "\n")
        self.event(label, "dry-run" if self.dry else "running", targets=len(targets), arguments=str(self.run / f"targets/{label}.argv.json"))
        log = self.run / f"logs/{label}.log"
        log.parent.mkdir(exist_ok=True)
        env = {**os.environ, "COHORT_RUN_DIR": str(self.run), "COHORT_MEM_MB_PER_CPU": str(self.policy.get('mem_mb_per_cpu', 4000)), "CONDA_OFFLINE": "true", "XDG_CACHE_HOME": str(self.run / "cache"),
               "MPLCONFIGDIR": str(self.run / "matplotlib"), "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
        with log.open("a") as handle:
            result = subprocess.run(cmd, cwd=REPO, env=env, stdout=handle, stderr=subprocess.STDOUT)
        self.event(label, "finished" if result.returncode == 0 else "failed", returncode=result.returncode, log=str(log))
        if result.returncode:
            raise RuntimeError(f"{label} failed; see {log}")

    def audit_samples(self, phase, deep=False):
        frame = audit_samples(self.run / "manifest.tsv", Path(self.config["outdir"]), phase, self.config, deep)
        write_stable(self.run / f"status/samples-{phase}.tsv", frame.to_csv(sep="\t", index=False))
        return frame

    def is_phase(self):
        from cohort_repair import is_repairs
        self.reload_policy()
        state = self.audit_samples("is", True)
        missing = state.loc[state.status.ne("ready"), "sample_id"].tolist()
        ceiling = is_concurrency(self.policy, int(self.config.get('hictk', {}).get('threads', 10)))
        if missing:
            force = [target for sample in missing for target in is_repairs(sample, self.config)]
            # One shared DAG exposes all missing materials at once. Each
            # material independently unlocks chromosome jobs after extraction.
            self.snakemake("is-bulk", "is", missing, self.run / "pairs/none.yaml", jobs=ceiling, force_rules=force)
        if not self.dry and not self.audit_samples("is", True).status.eq("ready").all():
            raise ValueError("IS stage failed data audit")

    def prepare_phase(self):
        if not self.dry and not self.audit_samples("is").status.eq("ready").all():
            raise ValueError("IS phase must finish first")
        from cohort_repair import prepare_repairs
        force = [] if self.dry else [target for sample in self.samples for target in prepare_repairs(sample, self.config)]
        self.snakemake("prepare", "prepare", self.samples, self.run / "pairs/none.yaml", force_rules=force)
        if not self.dry and not self.audit_samples("prepare", True).status.eq("ready").all():
            raise ValueError("prepare stage failed data audit")
        if not self.dry:
            from cohort_provenance import freeze_samples
            freeze_samples(self.run, self.config)

    def freeze_pilot_reference(self):
        from cohort_acceptance import freeze_reference
        destination = self.run / 'regression/H1398_vs_L134/original'
        if self.config.get('cohort_reference_mode') == 'bootstrap_current' and not destination.exists():
            pairs = [p for p in load_pairs(self.run / 'pairs/pilot.yaml') if p['name'] == 'H1398_vs_L134']
            if len(pairs) != 1:
                raise ValueError('known pair missing from source-weight pilot')
            selected = self.run / 'pairs/reference.yaml'
            write_stable(selected, yaml.safe_dump(dict(comparisons=pairs), sort_keys=False))
            self.event('pilot-reference', 'new-normalization-baseline',
                       normalization=self.config.get('normalization'))
            self.snakemake('pilot-reference', 'compare', [], selected, force_rules=COMPARISON_RULES)
        freeze_reference(self.run, Path(self.config['outdir']))

    def compare_phase(self, pilot=False):
        self.reload_policy()
        if not self.dry:
            for phase in ("is", "prepare"):
                if not self.audit_samples(phase).status.eq("ready").all():
                    raise ValueError(f"{phase} phase must finish first")
        batches = [self.run / "pairs/pilot.yaml"] if pilot else sorted((self.run / "pairs/batches").glob("b*.yaml"))
        if not pilot and not self.dry and not (self.run / "pilot_report.json").is_file():
            raise ValueError("a successful pilot report is required")
        if not self.dry:
            from cohort_provenance import bind_sources, validate_sample_baselines
            bind_sources(self.run, self.config)
            validate_sample_baselines(self.run, self.config)
        if not pilot and not self.dry:
            report = json.loads((self.run / 'pilot_report.json').read_text())
            if not report.get('complete'):
                raise ValueError('pilot is not complete')
            stats = os.statvfs(self.config['outdir'])
            capacity_gate(report, self.policy, len(load_pairs(self.run / 'pairs/all.yaml')) - 3,
                stats.f_bavail * stats.f_frsize, stats.f_favail if stats.f_files else None)
        failures = []
        if pilot and not self.dry:
            self.freeze_pilot_reference()
        accepted = set()
        if not pilot and not self.dry:
            pilot_state = audit_comparisons(self.run / 'pairs/pilot.yaml', Path(self.config['outdir']), self.config)
            accepted.update(pilot_state.loc[pilot_state.status.eq('ready') & pilot_state.figures_status.eq('ready'), 'comparison'])
        for batch in batches:
            self.reload_policy()
            label = "pilot" if pilot else "compare-" + batch.stem
            if not self.dry:
                bind_sources(self.run, self.config)
            try:
                force = COMPARISON_RULES if pilot else []
                selected = batch
                if not self.dry:
                    before = audit_comparisons(batch, Path(self.config['outdir']), self.config)
                    ready = set(before.loc[before.status.eq('ready') & before.figures_status.eq('ready'), 'comparison'])
                    accepted.update(ready)
                    pending = pending_comparisons(load_pairs(batch), ready)
                    if not pilot and not pending:
                        self.event(label, 'audited-cache-ready', pairs=len(ready))
                        continue
                    if not pilot:
                        stats = os.statvfs(self.config['outdir'])
                        self.event(label, 'capacity-checked', **capacity_gate(report, self.policy,
                            len(load_pairs(self.run / 'pairs/all.yaml')) - len(accepted),
                            stats.f_bavail * stats.f_frsize, stats.f_favail if stats.f_files else None,
                            used_bytes=report['max_pair_bytes'] * max(0, len(accepted)-3),
                            used_files=report['max_pair_files'] * max(0, len(accepted)-3)))
                        # Missing and invalid final products are rebuilt from comparison
                        # producers, including undeclared image side effects.
                        force = COMPARISON_RULES
                self.snakemake(label, "compare", [], selected, force_rules=force,
                    comparisons_override=None if pilot or self.dry else pending)
                if not self.dry:
                    frame = audit_comparisons(batch, Path(self.config["outdir"]), self.config)
                    write_stable(self.run / f"status/{label}.tsv", frame.to_csv(sep="\t", index=False))
                    if not frame.status.eq("ready").all() or not frame.figures_status.eq("ready").all():
                        raise ValueError(f"incomplete products: {label}")
                    accepted.update(frame.comparison)
                if pilot and not self.dry:
                    from cohort_acceptance import check_reference
                    check_reference(self.run, Path(self.config["outdir"]))
                    self.write_pilot_policy()
            except (RuntimeError, ValueError) as error:
                self.event(label, "failed", error=str(error)); failures.append(label)
                if pilot or isinstance(error, CapacityError):
                    raise
        if failures:
            raise RuntimeError(f"failed batches: {failures}")

    def write_pilot_policy(self):
        # Keep numerical and plot footprints separate and use a conservative 2x bound.
        from cohort_catalog import read_catalog
        cfg = dict(self.config)
        cfg["window_compare"] = {**cfg["window_compare"], "pairs_file": str(self.run / "pairs/pilot.yaml")}
        _, pairs, _ = read_catalog(cfg)
        root = Path(cfg["outdir"])
        sizes = []
        counts = []
        for pair in pairs:
            c = pair["name"]
            paths = [root / f"multiscale/r{cfg['resolution']}/{c}"]
            for bins in cfg["window_analysis"]["window_bins"]:
                scale = root / f"window_scales/r{cfg['resolution']}/w{bins}"
                paths += [scale / kind / c for kind in ("window_compare", "knn_empirical_pvalue", "meltron")]
            files = [p for directory in paths for p in directory.rglob("*") if p.is_file()]
            files += [p for p in (root / 'tad_boundary_events').glob(c + '.*') if p.is_file()]
            sizes.append(sum(p.stat().st_size for p in files)); counts.append(len(files))
        remaining = len(load_pairs(self.run / "pairs/all.yaml")) - len(pairs)
        required = 2 * max(sizes, default=0) * remaining
        stats = os.statvfs(root)
        report = dict(complete=True, pairs=[p["name"] for p in pairs], max_pair_bytes=max(sizes, default=0),
                      max_pair_files=max(counts, default=0), required_free_bytes=required,
                      filesystem_free_bytes=stats.f_bavail * stats.f_frsize,
                      required_free_files=2 * max(counts, default=0) * remaining,
                      filesystem_free_files=stats.f_favail if stats.f_files else None)
        if stats.f_bavail * stats.f_frsize < required:
            raise ValueError("filesystem capacity cannot cover full comparison outputs")
        write_stable(self.run / "pilot_report.json", json.dumps(report, indent=2) + "\n")



def verify_execution(run, repo):
    """Verify submission-time code bytes on workers where Git is absent."""
    from verify_locus_heatmap_provenance import sha256
    run, repo = Path(run), Path(repo)
    record = json.loads((run / 'execution.json').read_text())
    if record['base_config_sha256'] != sha256(run / 'config/base.yaml'):
        raise ValueError('frozen execution configuration changed')
    if not record.get('code_hashes'):
        raise ValueError('missing frozen source hashes')
    for name, expected in record['code_hashes'].items():
        if not (repo / name).is_file() or sha256(repo / name) != expected:
            raise ValueError(f'frozen execution source changed: {name}')
    return record

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir", type=Path)
    parser.add_argument("stage", choices=["init", "preflight", "is", "prepare", "pilot", "compare", "audit", "all", "after-is", "is-and-prepare"])
    parser.add_argument("--dry-run", action="store_true")
    args = parser.parse_args()
    controller = Controller(args.run_dir, args.dry_run or os.environ.get("DRY_RUN") == "1")
    execution = controller.run / "execution.json"
    validate_cohort(controller.run)
    if args.stage == 'init':
        from verify_locus_heatmap_provenance import sha256, CODE_FILES
        code = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=REPO, text=True).strip()
        if subprocess.run(['git', 'diff', '--quiet', 'HEAD'], cwd=REPO).returncode:
            raise SystemExit('commit reviewed source before freezing execution')
        tracked = subprocess.check_output(['git', 'ls-files', '-z'], cwd=REPO).decode().split('\0')
        files = [REPO / name for name in tracked if name and
                 (name == 'Snakefile' or name.startswith(('scripts/', 'rules/', 'config/', 'env/'))) and (REPO / name).is_file()]
        for directory in ['env/cworld-dekker', 'env/Meltron']:
            files += [p for p in (REPO / directory).rglob('*') if p.suffix in {'.py', '.pl', '.pm', '.R'} and p.is_file()]
        record = dict(code_commit=code, base_config_sha256=sha256(controller.run / 'config/base.yaml'),
                      repo=str(REPO), run_dir=str(controller.run), sample_count=len(controller.samples),
                      pair_count=len(load_pairs(controller.run / 'pairs/all.yaml')),
                      code_hashes={str(p.relative_to(REPO)): sha256(p) for p in sorted(set(files))})
        if execution.exists() and any(json.loads(execution.read_text()).get(k) != v for k,v in record.items()):
            raise SystemExit('existing execution receipt differs; preserve it')
        if not execution.exists():
            write_stable(execution, json.dumps(record, indent=2) + '\n')
        snapshot = controller.run / 'provenance/code'
        write_stable(snapshot / 'code_commit.txt', code + '\n')
        write_stable(snapshot / 'dirty.diff', '')
        write_stable(snapshot / 'code_hashes.sha256', ''.join(f'{sha256(REPO / "scripts" / name)}  scripts/{name}\n' for name in CODE_FILES))
        print(json.dumps(dict(code_commit=code, source_files=len(record['code_hashes']))), flush=True)
        return
    if execution.exists():
        code = verify_execution(controller.run, REPO)['code_commit']
    elif controller.dry:
        code = subprocess.check_output(['git', 'rev-parse', 'HEAD'], cwd=REPO, text=True).strip()
    else:
        raise SystemExit('missing frozen execution receipt; initialize before submission')
    lock_path = Path(controller.config["outdir"]) / ".cohort301.lock"
    lock_path.parent.mkdir(parents=True, exist_ok=True)
    with lock_path.open("a") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise SystemExit("another cohort controller owns the shared results")
        if not controller.dry:
            from cohort_provenance import bind_sources
            bind_sources(controller.run, controller.config)
            subprocess.run(["bash", str(REPO / "scripts/conda_envs.sh"), "verify"], cwd=REPO, check=True)
        controller.event(args.stage, "started", code_commit=code)
        if args.stage == 'preflight':
            import shutil, platform
            from verify_locus_heatmap_provenance import code_metadata
            tools = {name: shutil.which(name) for name in ['snakemake', 'dsub', 'djob', 'dkill', 'conda']}
            if not all(tools.values()):
                raise ValueError(f'missing controller tools: {tools}')
            metadata = code_metadata(controller.run / 'provenance/code')
            report = dict(complete=True, code_commit=metadata['code_commit'], architecture=platform.machine(), tools=tools)
            write_stable(controller.run / 'status/compute_preflight.json', json.dumps(report, indent=2) + '\n')
            controller.event('preflight', 'complete', **report)
            return
        stages = (["is", "prepare", "pilot", "compare", "audit"] if args.stage == "all" else
                  ["prepare", "pilot", "compare", "audit"] if args.stage == "after-is" else
                  ["is", "prepare"] if args.stage == "is-and-prepare" else [args.stage])
        try:
            for stage in stages:
                if stage == "is": controller.is_phase()
                elif stage == "prepare": controller.prepare_phase()
                elif stage in {"pilot", "compare"}: controller.compare_phase(stage == "pilot")
                else:
                    subprocess.run([sys.executable, str(REPO / "scripts/audit_cohort.py"), "--run-dir", str(controller.run), "--stage", "final", "--deep"], check=True)
            controller.event(args.stage, "dry-run-complete" if controller.dry else "complete")
        except Exception as error:
            controller.event(args.stage, "stopped", error=f"{type(error).__name__}: {error}")
            raise


if __name__ == "__main__":
    main()
