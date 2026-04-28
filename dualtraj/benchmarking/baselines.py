from __future__ import annotations

import numpy as np
import pandas as pd


def run_distance_baseline(latent, state_labels) -> pd.DataFrame:
    latent = np.asarray(latent, dtype=float)
    labels = np.asarray(state_labels, dtype=object)
    states = sorted(pd.Index(labels).astype(str).unique().tolist())
    centroids = {state: latent[labels == state].mean(axis=0) for state in states}
    scores = np.zeros((len(latent), len(states)), dtype=float)
    for idx, state in enumerate(states):
        dist = np.linalg.norm(latent - centroids[state], axis=1)
        scores[:, idx] = 1.0 / (dist + 1e-6)
    scores = scores / scores.sum(axis=1, keepdims=True)
    return pd.DataFrame(scores, columns=states)


def run_marker_baseline(rna, marker_sets: dict[str, list[str]]) -> pd.DataFrame:
    frame = pd.DataFrame(rna)
    states = list(marker_sets.keys())
    scores = np.zeros((len(frame), len(states)), dtype=float)
    for idx, state in enumerate(states):
        markers = [gene for gene in marker_sets[state] if gene in frame.columns]
        if markers:
            scores[:, idx] = frame[markers].mean(axis=1).to_numpy()
    shifted = scores - scores.max(axis=1, keepdims=True)
    exp_scores = np.exp(shifted)
    exp_scores = exp_scores / exp_scores.sum(axis=1, keepdims=True)
    return pd.DataFrame(exp_scores, columns=states)


def compare_to_baselines(
    integrated_transition: pd.DataFrame,
    baseline_results: dict[str, pd.DataFrame],
    forward_edge: tuple[str, str],
    reverse_edge: tuple[str, str],
) -> pd.DataFrame:
    rows = []
    rows.append(
        {
            "method": "DualTraj",
            "forward_mean": float(integrated_transition[forward_edge[1]].mean()),
            "reverse_mean": float(integrated_transition[reverse_edge[1]].mean()),
        }
    )
    for name, table in baseline_results.items():
        rows.append(
            {
                "method": name,
                "forward_mean": float(table[forward_edge[1]].mean()),
                "reverse_mean": float(table[reverse_edge[1]].mean()),
            }
        )
    return pd.DataFrame(rows)
