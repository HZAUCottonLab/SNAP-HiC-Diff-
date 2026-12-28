# 项目脚本说明
# 作者: xianhuihuang
# 创建时间: 2026-08-15（本仓库最早Git记录，非原始创建日期证明）
# 修改时间: 2026-10-06（本次补充文件头注释）
# 脚本目的: 以完整窗口身份关联统计证据和区域评分，筛选窗口并合并重叠或相接候选区。
# 使用说明: 最终筛选使用原始经验概率和Meltron评分；候选区相接可合并，区别于TAD边界。

"""Select and merge final IS-change candidate windows."""

import pandas as pd

from knn_screen import screen_mask


SCALE_COLUMNS = [
    "resolution_bp", "window_bins", "window_size_bp", "step_bins", "step_size_bp",
]
IDENTITY_KEYS = [
    "resolution_bp", "window_bins", "chrom", "window_start", "window_end",
]
KNN_COORDS = ["chrom", "window_start", "window_end", "window_bins"]


def _require_columns(frame, required, label):
    missing = set(required).difference(frame.columns)
    if missing:
        raise ValueError(f"{label} missing columns: {', '.join(sorted(missing))}")


def _require_unique_identity(frame, label):
    if frame[IDENTITY_KEYS].isna().any().any():
        raise ValueError(f"{label} has missing full source identity keys")
    if frame.duplicated(IDENTITY_KEYS).any():
        raise ValueError(f"{label} has duplicate full source identity keys")


def select_final_windows(knn, meltron, settings, screen, return_audit=False):
    """Return threshold-passing windows, optionally with matching audit data.

    The Meltron table must hold exactly the windows that pass the KNN screen.
    """
    _require_columns(
        knn,
        [*SCALE_COLUMNS, "chrom", "window_id", "window_start", "window_end"],
        "KNN",
    )
    _require_columns(
        meltron,
        [
            *SCALE_COLUMNS,
            "chrom",
            "window_id",
            "window_start",
            "window_end",
            "start",
            "end",
            "ID",
            "meltron_best_score",
        ],
        "Meltron",
    )
    _require_unique_identity(knn, "KNN")
    _require_unique_identity(meltron, "Meltron")

    screened = knn[screen_mask(knn, screen.pvalue_threshold, screen.min_metrics)]
    scored_keys = set(meltron[IDENTITY_KEYS].itertuples(index=False, name=None))
    if scored_keys - set(knn[IDENTITY_KEYS].itertuples(index=False, name=None)):
        raise ValueError("Meltron windows missing KNN full source identity keys")
    screened_keys = set(screened[IDENTITY_KEYS].itertuples(index=False, name=None))
    if screened_keys != scored_keys:
        raise ValueError(
            "screened KNN windows and Meltron windows differ: "
            f"{len(screened_keys - scored_keys)} screened windows have no Meltron row, "
            f"{len(scored_keys - screened_keys)} Meltron windows do not pass the screen"
        )
    if meltron.empty:
        # A header-only table has object columns, which cannot be merged with integers.
        meltron = meltron.astype({key: knn[key].dtype for key in IDENTITY_KEYS})

    merged = screened.merge(
        meltron,
        on=IDENTITY_KEYS,
        how="inner",
        validate="one_to_one",
        suffixes=("", "_meltron"),
    )
    if not merged["window_start"].eq(merged["start"]).all():
        raise ValueError("KNN and Meltron start coordinates disagree for matched windows")
    # Meltron rounds an end up to a full bin, which only the last window of a
    # chromosome may need.
    end_delta = merged["end"] - merged["window_end"]
    chromosome_end = merged["chrom"].map(knn.groupby("chrom")["window_end"].max())
    partial_last_bin = (
        end_delta.between(0, merged["resolution_bp"], inclusive="neither")
        & merged["window_end"].eq(chromosome_end)
    )
    if not (end_delta.eq(0) | partial_last_bin).all():
        raise ValueError("KNN and Meltron end coordinates disagree for matched windows")

    audit = {
        "matched_windows": len(merged),
        "meltron_end_delta_bp": {
            int(delta): int(count)
            for delta, count in (
                end_delta
                .value_counts()
                .sort_index()
                .items()
            )
        },
    }
    selected = merged.loc[
        merged["meltron_best_score"] >= settings.meltron_score_threshold
    ].sort_values(KNN_COORDS, kind="stable").reset_index(drop=True)
    audit["selected_windows"] = len(selected)
    if return_audit:
        return selected, audit
    return selected


def merge_candidate_windows(selected, settings):
    """Merge overlapping or BED-adjacent selected windows within chromosomes."""
    p_columns = sorted(c for c in selected.columns if c.endswith("_empirical_pvalue"))
    columns = [
        "region_id", "chrom", "region_start", "region_end",
        "support_window_bins", "support_scale_count", "source_window_count",
        "member_window_ids", "member_ids", "best_meltron_score",
        *[f"min_{column}" for column in p_columns],
    ]
    regions = []
    region_id = 1

    for chrom, windows in selected.sort_values(KNN_COORDS, kind="stable").groupby(
        "chrom", sort=False
    ):
        current = None
        for _, window in windows.iterrows():
            if current is None or window["window_start"] > current["region_end"]:
                if current is not None:
                    regions.append(current)
                    region_id += 1
                current = {
                    "region_id": region_id,
                    "chrom": chrom,
                    "region_start": window["window_start"],
                    "region_end": window["window_end"],
                    "_window_bins": set(),
                    "member_window_ids": [],
                    "member_ids": [],
                    "source_window_count": 0,
                    "best_meltron_score": window["meltron_best_score"],
                    **{f"min_{column}": window[column] for column in p_columns},
                }
            else:
                current["region_end"] = max(current["region_end"], window["window_end"])
                current["best_meltron_score"] = max(
                    current["best_meltron_score"], window["meltron_best_score"]
                )
                for column in p_columns:
                    current[f"min_{column}"] = min(
                        current[f"min_{column}"], window[column]
                    )
            member_window_id = (
                f"r{int(window['resolution_bp'])}_w{int(window['window_bins'])}:"
                f"{window['chrom']}:{window['window_id']}"
            )
            current["_window_bins"].add(int(window["window_bins"]))
            current["member_window_ids"].append(member_window_id)
            current["member_ids"].append(str(window["ID"]))
            current["source_window_count"] += 1
        if current is not None:
            regions.append(current)
            region_id += 1

    for region in regions:
        region["support_window_bins"] = ",".join(
            str(value) for value in sorted(region.pop("_window_bins"))
        )
        region["support_scale_count"] = len(region["support_window_bins"].split(","))
        region["member_window_ids"] = ",".join(region["member_window_ids"])
        region["member_ids"] = ",".join(region["member_ids"])
    return pd.DataFrame(regions, columns=columns)
