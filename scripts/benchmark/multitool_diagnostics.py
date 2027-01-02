"""Post hoc descriptions of exposed data only. No calling, gates or causal tests."""
import numpy as np
import pandas as pd

from benchmark import schema
from benchmark.resampling import bootstrap_ratio

IS_TOOLS = ("cooltools_delta_IS", "cooltools_delta_IS_4kb")
OTHER = {"call_rep1": "call_rep2", "call_rep2": "call_rep1", "null": "null"}


def equal_k(truth, scores, blocks):
    """Conditional precision. Give each member of the cutoff tie the same inclusion probability."""
    k = min(np.isfinite(s).sum() for s in scores.values())
    if k < 2:
        raise ValueError("too few finite scores for half K")
    rows = []
    for tool, score in scores.items():
        finite = np.isfinite(score)
        for n in (k, k // 2):
            cutoff = np.partition(score[finite], -n)[-n]
            above, tied = finite & (score > cutoff), score == cutoff
            slots = n - above.sum()
            weight = above.astype(float) + tied * (slots / tied.sum())
            ci = bootstrap_ratio(truth * weight, weight, blocks)
            ci.pop("n")  # all baseline rows, including zero-weight rows
            rows.append(dict(analysis="post hoc", tool=tool, reference="absolute", K=n, full_K=k,
                             cutoff=cutoff, tied=tied.sum(), tie_slots=slots, **ci))
    return rows


def gap_flags(sites, tiers):
    """Use the same centred 20 kb query at zero flank as E4."""
    from benchmark.gap_evaluator import near_gap
    frame = sites.reset_index(drop=True).copy()
    for tier, flags in tiers.items():
        hits = np.zeros(len(frame), dtype=bool)
        for chrom, group in frame.groupby("chrom"):
            hits[group.index] = near_gap(flags[chrom], group.point_bp, 20000, 0)
        frame[tier] = hits
    return frame


def tad_counts(sites, tiers):
    """Side means the held-out matrix with missing BC, independent of the gap mask split."""
    a, b = sites.bc_a.isna(), sites.bc_b.isna()
    rows = []
    for tier, mask in [("all", a | ~a), ("outside_union", ~sites.G1_4_union.astype(bool)),
                       *((tier, sites[tier].astype(bool)) for tier in tiers)]:
        rows.append(dict(tier=tier, n=mask.sum(), neither=(mask & ~a & ~b).sum(),
                         A_only=(mask & a & ~b).sum(), B_only=(mask & ~a & b).sum(),
                         both=(mask & a & b).sum()))
    return rows


def window_stats(weights, centre, expected, ignore=2, radius=10):
    """20 kb ATA square. Count each upper-triangle pair once. Never pad chromosome edges."""
    row = dict(weight=weights[centre], full_window=centre >= radius and centre + radius < len(weights),
               valid_pairs=0, expected_counts=np.nan, balanced_expected=np.nan)
    if row["full_window"]:
        win = weights[centre-radius:centre+radius+1]
        i, j = np.triu_indices(len(win), k=ignore)
        raw, balanced = expected[j-i].T
        valid = np.isfinite(win[i]) & np.isfinite(win[j]) & np.isfinite(raw) & (balanced > 0) & np.isfinite(balanced)
        if valid.any():
            row.update(valid_pairs=valid.sum(), expected_counts=raw[valid].sum(),
                       balanced_expected=balanced[valid].sum())
    return row


def ice_and_expected(frame, oe, uri4, side):
    import cooler
    for res, clr in ((4000, cooler.Cooler(uri4)), (20000, oe.clr)):
        prefix = f"{side}_{res}_"
        weights = clr.bins()["weight"][:].to_numpy()
        low, high = np.quantile(weights[np.isfinite(weights)], [.01, .99])
        parts = []
        for chrom, group in frame.groupby("chrom"):
            first, last = clr.extent(chrom)
            w = weights[first:last]
            centres = group.point_bp.to_numpy() // res
            if res == 20000:
                expected = oe.expected[oe.expected.region1 == chrom].set_index("dist").reindex(range(21))
                # cooltools 0.7.1 divides count.avg by n_total even after masking.
                raw = expected["count.sum"] / expected["n_valid"]
                values = np.column_stack([raw, expected["balanced.avg"]])
                parts.append(pd.DataFrame([window_stats(w, c, values, oe.ignore) for c in centres], index=group.index))
            else:
                parts.append(pd.DataFrame({"weight": w[centres]}, index=group.index))
        info = pd.concat(parts).add_prefix(prefix)
        frame[info.columns] = info
        value = frame[prefix + "weight"]
        frame[prefix + "nan"] = value.isna()
        frame[prefix + "p01"], frame[prefix + "p99"] = low, high
        frame[prefix + "low"], frame[prefix + "high"] = value < low, value > high


def is_summary(frame, tiers):
    rows = []
    for (split, tool, pair, role), group in frame.groupby(["split", "tool", "matrix_split", "role"]):
        for direction, part in [("all", group), *group.groupby("direction")]:
            for chrom, sites in [("all", part), *part.groupby("chrom")]:
                row = dict(split=split, tool=tool, matrix_split=pair, role=role, direction=direction,
                           chrom=chrom, n=len(sites), fraction=len(sites)/len(part))
                for col in sites:
                    if col in tiers or col.endswith(("_nan", "_low", "_high", "_full_window")):
                        row[col] = int(sites[col].sum())
                    if col.endswith(("_expected_counts", "_balanced_expected", "_valid_pairs")):
                        row[col + "_mean"] = sites[col].mean()
                        row[col + "_n"] = sites[col].count()
                rows.append(row)
    return pd.DataFrame(rows)


def rad21(selected, human, external, sizes):
    """Read each matched pair once. Tag both calling and ATA scoring contexts."""
    import cooler
    from benchmark import gap_evaluator as gap
    from benchmark.ata_evaluator import ObservedExpected
    sequence = pd.concat([pd.read_csv(human / "evaluation_gn/fasta_N_runs.tsv", sep="\t"),
                          gap.ucsc_gap(external / "gap.txt.gz"), gap.ucsc_centromeres(external / "cytoBand.txt.gz")])
    mask = schema.read_bed(external / "hg38-blacklist.v2.bed.gz")
    tad, frames = [], []
    for pair in OTHER:
        folder = human / "runs" / pair / "main/matched"
        uri = {(s, r): f"{folder}/{s}.mcool::resolutions/{r}" for s in "AB" for r in (4000, 20000)}
        if any(set(cooler.Cooler(path).chromnames) != set(sizes) for path in uri.values()):
            raise ValueError(f"unexpected RAD21 chromosomes: {folder}")
        tiers = gap.gap_tiers(sizes, "unified_20kb", sequence=sequence[sequence.chrom.isin(sizes)],
                              mappability=mask[mask.chrom.isin(sizes)], uri_a=uri["A", 4000], uri_b=uri["B", 4000])
        parts = []
        for split in dict.fromkeys([pair, OTHER[pair]]):
            role = "same_pair" if pair == "null" else "calling" if pair == split else "scoring"
            if split != "null":
                sites = gap_flags(selected[split]["TADCompare"], tiers)
                for direction, group in [("all", sites), *sites.groupby("direction")]:
                    tad.extend(dict(split=split, scoring_split=OTHER[split], mask_split=pair, role=role,
                                    source=sites.source.iloc[0], matched_folder=folder,
                                    direction=direction, **r) for r in tad_counts(group, tiers))
            for tool in IS_TOOLS:
                sites = selected[split][tool]
                parts.append(sites[["chrom", "point_bp", "direction", "rank", "score", "source"]].assign(
                    split=split, tool=tool, role=role, matrix_split=pair, matched_folder=folder))
        frame = gap_flags(pd.concat(parts, ignore_index=True), tiers)
        for side in "AB":
            ice_and_expected(frame, ObservedExpected(uri[side, 20000]), uri[side, 4000], side)
        frames.append(frame)
    data = pd.concat(frames, ignore_index=True)
    summary = is_summary(data, tiers)
    return {name: table.assign(analysis="post hoc") for name, table in
            (("IS_sites", data), ("IS_summary", summary), ("TADCompare", pd.DataFrame(tad)))}
