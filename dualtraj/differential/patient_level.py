from __future__ import annotations

import numpy as np
import pandas as pd

from dualtraj.core.trajectory_reversal import trajectory_reversal_index


def compute_entity_level_tri(
    transition_probabilities: pd.DataFrame,
    state_labels,
    conditions,
    entity_ids,
    forward_path: tuple[str, str],
    reverse_path: tuple[str, str],
    entity_label: str = "patient_id",
) -> pd.DataFrame:
    labels = np.asarray(state_labels, dtype=object)
    condition_array = np.asarray(conditions, dtype=object)
    entity_array = np.asarray(entity_ids, dtype=object)
    rows = []

    for entity_id in pd.Index(entity_array).astype(str).unique():
        entity_mask = entity_array == entity_id
        pre_mask = entity_mask & (condition_array == "pre")
        post_mask = entity_mask & (condition_array == "post")
        if not np.any(pre_mask) or not np.any(post_mask):
            continue

        edges = {}
        for source, target in [forward_path, reverse_path]:
            source_pre = pre_mask & (labels == source)
            source_post = post_mask & (labels == source)
            pre_value = float(transition_probabilities.loc[source_pre, target].mean()) if np.any(source_pre) else 0.0
            post_value = float(transition_probabilities.loc[source_post, target].mean()) if np.any(source_post) else 0.0
            edges[(source, target)] = {
                "delta": post_value - pre_value,
                "w_pre": pre_value,
                "w_post": post_value,
            }

        tri = trajectory_reversal_index(edges, forward_path, reverse_path)
        rows.append(
            {
                entity_label: entity_id,
                "tri": tri,
                "forward_delta": edges[forward_path]["delta"],
                "reverse_delta": edges[reverse_path]["delta"],
                "n_cells": int(entity_mask.sum()),
            }
        )

    return pd.DataFrame(rows)


def compute_patient_level_tri(
    transition_probabilities: pd.DataFrame,
    state_labels,
    conditions,
    patient_ids,
    forward_path: tuple[str, str],
    reverse_path: tuple[str, str],
) -> pd.DataFrame:
    return compute_entity_level_tri(
        transition_probabilities=transition_probabilities,
        state_labels=state_labels,
        conditions=conditions,
        entity_ids=patient_ids,
        forward_path=forward_path,
        reverse_path=reverse_path,
        entity_label="patient_id",
    )


def summarize_response_association(
    patient_tri: pd.DataFrame,
    response_labels,
    patient_ids,
) -> pd.DataFrame:
    response_df = pd.DataFrame({"patient_id": patient_ids, "response": response_labels}).drop_duplicates()
    merged = patient_tri.merge(response_df, on="patient_id", how="left")
    return (
        merged.groupby("response", dropna=False)
        .agg(mean_tri=("tri", "mean"), median_tri=("tri", "median"), n_patients=("patient_id", "nunique"))
        .reset_index()
    )
