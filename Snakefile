# 项目脚本说明
# 作者: xianhuihuang
# 创建时间: 2026-06-02（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 读取配置、样本和比较关系，组织矩阵处理、多尺度差异分析、绝缘变化定位及TAD分支。

# SNAP-HiC-Diff Window Comparison Pipeline
# Main Snakefile entry point

import json
import os
import pandas as pd
import yaml

# Load config
configfile: "config/config.yaml"
configfile: "config/chroms.yaml"

# Snakefile directory (resolved at parse time)
SCRIPT_DIR = os.path.dirname(os.path.abspath(workflow.snakefile))
import sys

sys.path.insert(0, os.path.join(SCRIPT_DIR, "scripts"))
from cworld_is_config import parse_cworld_is_settings
from tad_config import parse_tad_settings
from window_scale_config import build_window_scales

CWORLD_IS = parse_cworld_is_settings(config)
TAD = parse_tad_settings(config)
TAD_RESOLUTIONS = TAD.resolutions
TAD_SIGNALS = TAD.signals
TAD_LABELS = {resolution: "{}kb".format(resolution // 1000) for resolution in TAD_RESOLUTIONS}
TAD_RESOLUTION_BY_LABEL = {label: resolution for resolution, label in TAD_LABELS.items()}
TAD_RESOLUTION_MAP = ",".join(
    "{}={}".format(label, resolution)
    for label, resolution in sorted(TAD_RESOLUTION_BY_LABEL.items())
)
TAD_D_CONFIG_JSON = json.dumps(TAD.d, sort_keys=True)


# Derived paths
OUTDIR = config["outdir"]
RESOLUTION = config["resolution"]
TMP = config["tmpdir"]
WINDOW_SCALES = build_window_scales(config)
SCALE_LABELS = tuple(WINDOW_SCALES)
SCALE_ROOT = "{}/window_scales/r{}".format(config["outdir"], config["resolution"])
MULTISCALE_ROOT = "{}/multiscale/r{}".format(config["outdir"], config["resolution"])


def get_scale_value(wildcards, key):
    return WINDOW_SCALES[wildcards.scale][key]


def get_scale_outdir(wildcards):
    return "{}/{}".format(SCALE_ROOT, wildcards.scale)


wildcard_constraints:
    scale="w25|w50|w75|w100|w125"

def tad_run_dir(sample, resolution, signal):
    return "{}/{}/{}/{}/D".format(TAD.run_root, sample, signal, TAD_LABELS[resolution])


def tad_ready_path(sample, resolution, signal):
    return "{}/tad_prepare/{}.{}.{}.ready".format(OUTDIR, sample, TAD_LABELS[resolution], signal)


def tad_bed_path(sample, resolution, signal):
    return "{}/tads/{}.{}.{}.3dnetmod.bed".format(OUTDIR, sample, TAD_LABELS[resolution], signal)


def tad_bedpe_path(sample, resolution, signal):
    return "{}/tads/{}.{}.{}.3dnetmod.bedpe".format(OUTDIR, sample, TAD_LABELS[resolution], signal)


def tad_boundary_path(sample, resolution, signal):
    return "{}/tad_boundaries/{}.{}.{}.boundaries.bed".format(OUTDIR, sample, TAD_LABELS[resolution], signal)


def tad_merged_boundary_path(sample, signal):
    return "{}/tad_boundaries/{}.multires.{}.boundaries.bed".format(OUTDIR, sample, signal)

# ==============================================================================
# Helper Functions
# ==============================================================================

def get_chroms():
    """Get chromosome list."""
    return CHROMS


def _active_manifest():
    """The manifest currently driving the DAG."""
    return pd.read_csv(config["manifest"], sep="\t")


def get_sample_mcool(sample):
    """Get mcool path for a sample.

    ``data/manifest_mcool.tsv`` is the output of convert_to_mcool for the run
    that produced it. It is consulted only when it actually CONTAINS the sample;
    a stale file from a previous dataset must not shadow the configured
    manifest. Falls back to ``config["manifest"]`` otherwise.
    """
    if os.path.exists("data/manifest_mcool.tsv"):
        converted = pd.read_csv("data/manifest_mcool.tsv", sep="\t")
        hit = converted[converted["sample_id"] == sample]
        if not hit.empty:
            return hit.iloc[0]["cool_uri"]
    manifest = pd.read_csv(config["manifest"], sep="\t")
    row = manifest[manifest["sample_id"] == sample]
    if row.empty:
        raise KeyError(f"sample {sample!r} not found in {config['manifest']}")
    return row.iloc[0]["cool_uri"]


def get_sample_value_type(sample):
    """Value semantics of a sample's matrix: ``counts`` or ``log2_oe``.

    Real Hi-C is always ``counts``. Akita-predicted maps declare ``log2_oe`` in
    the manifest, which switches off ICE balancing and O/E re-derivation --
    both are mathematically meaningless on an already-normalised log ratio.
    Samples without the column keep the historical behaviour.
    """
    manifest = _active_manifest()
    if "value_type" not in manifest.columns:
        return "counts"
    row = manifest[manifest["sample_id"] == sample].iloc[0]
    val = row.get("value_type", "counts")
    return "counts" if pd.isna(val) else str(val)



def get_sample_pairs():
    """Get all sample pairs to compare."""
    pairs = []
    for a in SAMPLES:
        for b in SAMPLES:
            if a < b:
                pairs.append((a, b))
    return pairs


# Chromosome list (loaded from config/chroms.yaml)
CHROMS = config.get("chroms", [])

# Samples loaded dynamically from manifest.tsv (avoid redundant config)
MANIFEST_PATH = config.get("manifest", "data/manifest.tsv")
if os.path.exists(MANIFEST_PATH):
    SAMPLES = pd.read_csv(MANIFEST_PATH, sep="\t")["sample_id"].tolist()
else:
    SAMPLES = config.get("samples", [])


# ==============================================================================
# Window Compare Helper Functions
# ==============================================================================

def get_comparison_pairs():
    """Load comparison pairs from config."""
    pairs_file = config.get("window_compare", {}).get("pairs_file", "data/window_compare_pairs.yaml")
    if os.path.exists(pairs_file):
        with open(pairs_file, "r") as f:
            data = yaml.safe_load(f)
            return data.get("comparisons", [])
    return []


def get_window_compare_pairs():
    """Get list of comparison names for window_compare."""
    return [p["name"] for p in get_comparison_pairs()]


def get_pair_samples(comparison):
    """Get sample_a and sample_b for a given comparison name."""
    pairs = get_comparison_pairs()
    for p in pairs:
        if p["name"] == comparison:
            return p["sample_a"], p["sample_b"]
    return None, None


def get_comparison_is_file(comparison, member_index):
    sample = get_pair_samples(comparison)[member_index]
    return OUTDIR + "/IS/{0}/{0}_IS.tsv".format(sample)


# ==============================================================================
# Include Rule Files
# ==============================================================================

include: "rules/convert_to_mcool.smk"
include: "rules/validate_inputs.smk"
include: "rules/extract_chrom.smk"
include: "rules/extract_expected.smk"
include: "rules/compute_oe_matrix.smk"
include: "rules/compute_gap_qc.smk"
include: "rules/sliding_window.smk"
include: "rules/window_compare.smk"
include: "rules/knn_empirical_pvalue.smk"
include: "rules/knn_significant_heatmap.smk"
include: "rules/compute_IS.smk"
include: "rules/meltron.smk"
include: "rules/is_change.smk"
include: "rules/tad.smk"

# ==============================================================================
# Default Rules
# ==============================================================================

COMMON_ALL_OUTPUTS = [
    "data/manifest_mcool.tsv",
    OUTDIR + "/validated/manifest.validated.tsv",
] + expand(
    OUTDIR + "/logs/extract_balance/{sample}.done", sample=SAMPLES
) + expand(
    OUTDIR + "/logs/expected/{sample}_{stage}.done",
    sample=SAMPLES, stage=["cooltools", "to_npz"],
) + expand(
    OUTDIR + "/logs/oe/{sample}.done", sample=SAMPLES
) + expand(
    OUTDIR + "/IS/{sample}/{sample}_IS.tsv", sample=SAMPLES
)

SCALE_ALL_OUTPUTS = (
    expand(
        SCALE_ROOT + "/{scale}/audits/knn_background.json",
        scale=SCALE_LABELS,
    )
    + expand(
        SCALE_ROOT + "/{scale}/logs/{stage}/{sample}.done",
        scale=SCALE_LABELS,
        stage=["gap_qc", "windows"],
        sample=SAMPLES,
    )
    + expand(
        SCALE_ROOT + "/{scale}/window_compare/{comparison}/{comparison}_covariates.tsv",
        scale=SCALE_LABELS,
        comparison=get_window_compare_pairs(),
    )
    + expand(
        SCALE_ROOT + "/{scale}/window_compare/{comparison}/{comparison}_gaussian_metrics.tsv",
        scale=SCALE_LABELS,
        comparison=get_window_compare_pairs(),
    )
    + expand(
        SCALE_ROOT + "/{scale}/window_compare/{comparison}/{comparison}_tw.tsv",
        scale=SCALE_LABELS,
        comparison=get_window_compare_pairs(),
    )
    + expand(
        SCALE_ROOT + "/{scale}/window_compare/{comparison}/{comparison}_window_pair_metrics.tsv",
        scale=SCALE_LABELS,
        comparison=get_window_compare_pairs(),
    )
    + expand(
        SCALE_ROOT + "/{scale}/knn_empirical_pvalue/{comparison}/{comparison}_knn_enriched.tsv",
        scale=SCALE_LABELS,
        comparison=get_window_compare_pairs(),
    )
    + expand(
        SCALE_ROOT + "/{scale}/logs/knn_significant_heatmap/{comparison}/{chrom}.done",
        scale=SCALE_LABELS,
        comparison=get_window_compare_pairs(),
        chrom=get_chroms(),
    )
    + expand(
        SCALE_ROOT + "/{scale}/meltron/{comparison}/{comparison}_meltron_merged.tsv",
        scale=SCALE_LABELS,
        comparison=get_window_compare_pairs(),
    )
)

MULTISCALE_ALL_OUTPUTS = (
    expand(
        MULTISCALE_ROOT + "/{comparison}/all_scale_candidates.tsv",
        comparison=get_window_compare_pairs(),
    )
    + expand(
        MULTISCALE_ROOT + "/{comparison}/candidate_union.tsv",
        comparison=get_window_compare_pairs(),
    )
    + expand(
        MULTISCALE_ROOT + "/{comparison}/candidate_union.bed",
        comparison=get_window_compare_pairs(),
    )
    + expand(
        MULTISCALE_ROOT + "/{comparison}/is_change/{comparison}_is_change_loci.tsv",
        comparison=get_window_compare_pairs(),
    )
    + expand(
        MULTISCALE_ROOT + "/{comparison}/is_change/figures/manifest.tsv",
        comparison=get_window_compare_pairs(),
    )
)

TAD_ALL_OUTPUTS = [
    output
    for sample in SAMPLES
    for resolution in TAD_RESOLUTIONS
    for signal in TAD_SIGNALS
    for output in (
        tad_bed_path(sample, resolution, signal),
        tad_bedpe_path(sample, resolution, signal),
        tad_boundary_path(sample, resolution, signal),
    )
] + [
    tad_merged_boundary_path(sample, signal)
    for sample in SAMPLES
    for signal in TAD_SIGNALS
]

rule tads_all:
    input:
        TAD_ALL_OUTPUTS


rule all:
    input:
        COMMON_ALL_OUTPUTS,
        SCALE_ALL_OUTPUTS,
        MULTISCALE_ALL_OUTPUTS,
        TAD_ALL_OUTPUTS,
    default_target: True


rule clean:
    """Remove all output files."""
    shell:
        "rm -rf {OUTDIR}/* logs/*"
