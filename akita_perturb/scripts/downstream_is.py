#!/usr/bin/env python3
"""Run the production CWorld insulation stage without upstream checkpoints."""

import argparse
import os
from pathlib import Path
import subprocess
import sys
import tempfile

import yaml

REPO = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(REPO / "scripts"))
from cworld_is_config import parse_cworld_is_settings


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("config", "sample", "chrom", "cool", "manifest", "log"):
        parser.add_argument(f"--{name}", required=True)
    args = parser.parse_args()
    with open(args.config) as handle:
        config = yaml.safe_load(handle)
    settings = parse_cworld_is_settings(config)
    manifest = Path(args.manifest)
    manifest.parent.mkdir(parents=True, exist_ok=True)
    log = Path(args.log)
    log.parent.mkdir(parents=True, exist_ok=True)
    matrix = Path(config["tmpdir"]) / "cworld_matrix" / args.sample / f"{args.sample}__{args.chrom}.matrix.gz"
    matrix.parent.mkdir(parents=True, exist_ok=True)
    cworld = REPO / "env/cworld-dekker"
    prefix = manifest.parent / f"{args.sample}__{args.chrom}"
    env = dict(os.environ, PERL5LIB=str(cworld / "lib"))
    rows = []
    with log.open("a") as stream:
        subprocess.run([
            sys.executable, str(REPO / "scripts/convert_cool_to_cworld.py"),
            "--cool", args.cool, "--chrom", args.chrom, "--out", str(matrix),
            "--expected-bin-size", str(settings.source_resolution_bp), "--log", str(log),
        ], check=True, stdout=stream, stderr=subprocess.STDOUT)
        for distance in settings.is_distances_bp:
            descriptor, marker_path = tempfile.mkstemp(dir=manifest.parent, prefix=".is_marker.")
            os.close(descriptor)
            marker = Path(marker_path)
            try:
                subprocess.run([
                    "perl", "-I", str(cworld / "lib"),
                    str(Path(__file__).with_name("cworld_insulation_compat.pl")),
                    str(cworld / "scripts/perl/matrix2insulation.pl"),
                    "--is", str(distance), "--ids", str(distance // settings.ids_divisor),
                    "-i", str(matrix), "-o", str(prefix),
                ], check=True, env=env, stdout=stream, stderr=subprocess.STDOUT)
                produced = [
                    path for path in manifest.parent.glob(f"{prefix.name}--is*--*.insulation.bedGraph")
                    if path.stat().st_mtime_ns > marker.stat().st_mtime_ns
                ]
                if len(produced) != 1:
                    raise RuntimeError(f"{args.sample} {distance}: expected one new bedGraph, found {len(produced)}")
                rows.append(f"{distance}\t{produced[0].name}\n")
            finally:
                marker.unlink(missing_ok=True)
    descriptor, temporary = tempfile.mkstemp(dir=manifest.parent, prefix=".is_manifest.")
    try:
        with os.fdopen(descriptor, "w") as handle:
            handle.writelines(rows)
        os.replace(temporary, manifest)
    finally:
        Path(temporary).unlink(missing_ok=True)


if __name__ == "__main__":
    main()
