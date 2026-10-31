"""Stage-specific targets for existing Snakemake rules."""
def stage_targets(stage, samples, comparisons, config):
    root = config["outdir"].rstrip("/")
    if stage == "is":
        return [f"{root}/IS/{s}/{s}_IS.tsv" for s in samples]
    if stage == "prepare":
        paths = []
        for s in samples:
            paths += [f"{root}/logs/oe/{s}.done", f"{root}/tad_boundaries/{s}.multires.unified.boundaries.tsv",
                      f"{root}/tad_boundaries/{s}.boundary_jitter_offsets.tsv",
                      f"{root}/tad_boundaries/{s}.annotation_views.tsv", f"{root}/tad_boundaries/{s}.tad_unevaluable.tsv"]
            for bins in config["window_analysis"]["window_bins"]:
                scale = f"{root}/window_scales/r{config['resolution']}/w{bins}"
                paths += [f"{scale}/logs/gap_qc/{s}.done", f"{scale}/logs/windows/{s}.done"]
        return paths
    if stage == "compare":
        paths = []
        for c in comparisons:
            mult = f"{root}/multiscale/r{config['resolution']}/{c}/is_change"
            paths += [f"{mult}/{c}_is_change_loci.boundary_annotated.tsv",
                      f"{mult}/{c}_is_change_loci_preliminary.boundary_annotated.tsv",
                      f"{root}/tad_boundary_events/{c}.annotation_summary.tsv",
                      f"{root}/tad_boundary_events/{c}.boundary_point_map.tsv",
                      f"{mult}/figures/manifest.tsv", f"{mult}/locus_heatmaps/prune_report.tsv"]
        return paths
    raise ValueError(f"unknown stage: {stage}")
