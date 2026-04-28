from __future__ import annotations

import pandas as pd


def build_clonotype_table(dataset: str, tcr_path: str) -> pd.DataFrame:
    if dataset == "GSE123813":
        tcr = pd.read_csv(tcr_path, sep="\t", index_col=0)
        tcr.index.name = "cell_id"
        tcr["clone_id"] = tcr["cdr3s_nt"].fillna("NA")
        return tcr.reset_index()[["cell_id", "clone_id", "cdr3s_nt", "cdr3s_aa"]]
    if dataset == "GSE179994":
        tcr = pd.read_csv(tcr_path, sep="\t")
        tcr = tcr.rename(columns={"CellName": "cell_id", "clone.id": "clone_id"})
        return tcr[["cell_id", "clone_id", "sample"]].copy()
    raise ValueError(f"Unsupported dataset for TCR parsing: {dataset}")


def compute_clone_transition_support(
    obs: pd.DataFrame,
    clone_table: pd.DataFrame,
    state_column: str = "state",
    condition_column: str = "condition",
) -> pd.DataFrame:
    merged = obs.reset_index().rename(columns={"index": "cell_id"}).merge(clone_table, on="cell_id", how="inner")
    if merged.empty:
        return pd.DataFrame(columns=["clone_id", "n_cells", "n_states", "has_pre", "has_post"])
    summary = (
        merged.groupby("clone_id")
        .agg(
            n_cells=("cell_id", "nunique"),
            n_states=(state_column, "nunique"),
            has_pre=(condition_column, lambda s: (s == "pre").any()),
            has_post=(condition_column, lambda s: (s == "post").any()),
        )
        .reset_index()
    )
    summary["supports_longitudinal_tracking"] = summary["has_pre"] & summary["has_post"]
    return summary.sort_values(["supports_longitudinal_tracking", "n_cells"], ascending=[False, False])


def compute_clone_reversal_support(
    obs: pd.DataFrame,
    transition: pd.DataFrame,
    clone_table: pd.DataFrame,
    state_column: str,
    condition_column: str,
    forward_edge: tuple[str, str],
    reverse_edge: tuple[str, str],
) -> pd.DataFrame:
    merged = (
        obs.reset_index()
        .rename(columns={"index": "cell_id"})
        .merge(transition.reset_index().rename(columns={"index": "cell_id"}), on="cell_id", how="inner")
        .merge(clone_table[["cell_id", "clone_id"]].drop_duplicates(), on="cell_id", how="inner")
    )
    if merged.empty:
        return pd.DataFrame(
            columns=[
                "clone_id",
                "n_cells",
                "has_pre",
                "has_post",
                "forward_pre",
                "forward_post",
                "reverse_pre",
                "reverse_post",
                "clone_tri",
                "supports_reversal",
            ]
        )

    rows = []
    for clone_id, group in merged.groupby("clone_id", dropna=False):
        has_pre = bool((group[condition_column] == "pre").any())
        has_post = bool((group[condition_column] == "post").any())
        forward_pre = float(group.loc[group[condition_column] == "pre", forward_edge[1]].mean()) if has_pre else 0.0
        forward_post = float(group.loc[group[condition_column] == "post", forward_edge[1]].mean()) if has_post else 0.0
        reverse_pre = float(group.loc[group[condition_column] == "pre", reverse_edge[1]].mean()) if has_pre else 0.0
        reverse_post = float(group.loc[group[condition_column] == "post", reverse_edge[1]].mean()) if has_post else 0.0
        clone_tri = (forward_post - forward_pre) - (reverse_post - reverse_pre)
        rows.append(
            {
                "clone_id": clone_id,
                "n_cells": int(group["cell_id"].nunique()),
                "n_states": int(group[state_column].nunique()),
                "has_pre": has_pre,
                "has_post": has_post,
                "forward_pre": forward_pre,
                "forward_post": forward_post,
                "reverse_pre": reverse_pre,
                "reverse_post": reverse_post,
                "clone_tri": float(clone_tri),
                "supports_reversal": bool(has_pre and has_post and clone_tri < 0),
            }
        )
    return pd.DataFrame(rows).sort_values(["supports_reversal", "n_cells"], ascending=[False, False])
