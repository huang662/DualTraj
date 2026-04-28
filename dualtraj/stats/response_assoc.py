from __future__ import annotations

import numpy as np
import pandas as pd


def summarize_patient_tri_by_response(
    patient_tri: pd.DataFrame,
    patient_response: pd.DataFrame,
    response_column: str = "best_response",
) -> pd.DataFrame:
    merged = patient_tri.merge(patient_response[["patient_id", response_column]].drop_duplicates(), on="patient_id", how="left")
    merged = merged.dropna(subset=[response_column])
    return (
        merged.groupby(response_column)
        .agg(
            mean_tri=("tri", "mean"),
            median_tri=("tri", "median"),
            n_patients=("patient_id", "nunique"),
        )
        .reset_index()
        .rename(columns={response_column: "response_group"})
    )


def mann_whitney_like_delta(
    patient_tri: pd.DataFrame,
    patient_response: pd.DataFrame,
    response_column: str = "best_response",
) -> dict:
    merged = patient_tri.merge(patient_response[["patient_id", response_column]].drop_duplicates(), on="patient_id", how="left")
    responders = merged.loc[merged[response_column] == "Responder", "tri"].to_numpy(dtype=float)
    nonresponders = merged.loc[merged[response_column] == "NonResponder", "tri"].to_numpy(dtype=float)
    if len(responders) == 0 or len(nonresponders) == 0:
        return {"delta_mean": np.nan, "n_responders": len(responders), "n_nonresponders": len(nonresponders)}
    return {
        "delta_mean": float(np.mean(responders) - np.mean(nonresponders)),
        "n_responders": int(len(responders)),
        "n_nonresponders": int(len(nonresponders)),
    }


def compare_response_groups(
    tri_table: pd.DataFrame,
    response_table: pd.DataFrame,
    entity_column: str,
    response_column: str,
    group_a: str,
    group_b: str,
    n_permutations: int = 2000,
    random_state: int = 42,
) -> dict:
    merged = tri_table.merge(
        response_table[[entity_column, response_column]].drop_duplicates(),
        on=entity_column,
        how="left",
    ).dropna(subset=[response_column])
    a = merged.loc[merged[response_column] == group_a, "tri"].to_numpy(dtype=float)
    b = merged.loc[merged[response_column] == group_b, "tri"].to_numpy(dtype=float)
    if len(a) == 0 or len(b) == 0:
        return {
            "group_a": group_a,
            "group_b": group_b,
            "delta_mean": np.nan,
            "p_value": np.nan,
            "n_group_a": int(len(a)),
            "n_group_b": int(len(b)),
        }

    observed = float(np.mean(a) - np.mean(b))
    combined = np.concatenate([a, b])
    rng = np.random.default_rng(random_state)
    permuted = np.zeros(n_permutations, dtype=float)
    for idx in range(n_permutations):
        shuffled = combined.copy()
        rng.shuffle(shuffled)
        permuted[idx] = float(np.mean(shuffled[: len(a)]) - np.mean(shuffled[len(a) :]))
    p_value = float(np.mean(np.abs(permuted) >= abs(observed)))
    return {
        "group_a": group_a,
        "group_b": group_b,
        "delta_mean": observed,
        "p_value": p_value,
        "n_group_a": int(len(a)),
        "n_group_b": int(len(b)),
    }
