from __future__ import annotations

from typing import Mapping, Sequence

import numpy as np
import pandas as pd
from sklearn.neighbors import NearestNeighbors


def _state_order(state_labels) -> list[str]:
    return sorted(pd.Index(np.asarray(state_labels, dtype=object)).astype(str).unique().tolist())


def _row_normalize(values: np.ndarray) -> np.ndarray:
    values = np.clip(values, a_min=0.0, a_max=None)
    row_sums = values.sum(axis=1, keepdims=True)
    row_sums[row_sums == 0] = 1.0
    return values / row_sums


def compute_neighbor_transition_probabilities(
    latent,
    state_labels,
    n_neighbors: int = 15,
    distance_weighted: bool = True,
) -> pd.DataFrame:
    """
    Estimate transition preferences from local neighbor composition.
    """
    row_index = latent.index if isinstance(latent, pd.DataFrame) else None
    latent = np.asarray(latent, dtype=float)
    labels = np.asarray(state_labels, dtype=object)
    states = _state_order(labels)

    nn = NearestNeighbors(n_neighbors=min(n_neighbors + 1, len(latent)), metric="euclidean")
    nn.fit(latent)
    distances, indices = nn.kneighbors(latent)

    probs = np.zeros((latent.shape[0], len(states)), dtype=float)
    for i in range(latent.shape[0]):
        neighbor_ids = indices[i][1:]
        neighbor_dist = distances[i][1:]
        if distance_weighted:
            weights = 1.0 / (neighbor_dist + 1e-6)
        else:
            weights = np.ones_like(neighbor_dist)
        for state_idx, state in enumerate(states):
            mask = labels[neighbor_ids] == state
            probs[i, state_idx] = weights[mask].sum()

    normalized = _row_normalize(probs)
    return pd.DataFrame(normalized, index=row_index, columns=states)


def compute_program_transition_probabilities(
    program_matrix,
    state_programs: Mapping[str, Sequence[str]],
) -> pd.DataFrame:
    """
    Convert motif/program activity into state transition propensities.
    """
    if not isinstance(program_matrix, pd.DataFrame):
        program_matrix = pd.DataFrame(program_matrix)

    scores = []
    states = list(state_programs.keys())
    for state in states:
        features = [feature for feature in state_programs[state] if feature in program_matrix.columns]
        if features:
            scores.append(program_matrix[features].mean(axis=1).to_numpy())
        else:
            scores.append(np.zeros(program_matrix.shape[0], dtype=float))

    stacked = np.vstack(scores).T
    shifted = stacked - stacked.max(axis=1, keepdims=True)
    probs = np.exp(shifted)
    probs = _row_normalize(probs)
    return pd.DataFrame(probs, index=program_matrix.index, columns=states)


def compute_directional_score_transition_probabilities(
    directional_scores,
    state_directions: Mapping[str, float],
    scale: float = 1.0,
    center: bool = True,
) -> pd.DataFrame:
    """
    Convert a continuous directional score into state probabilities.

    Positive state directions are favored when the score is high, negative
    directions are favored when the score is low, and zero-direction states are
    treated as neutral.
    """
    if isinstance(directional_scores, pd.Series):
        score_series = directional_scores.astype(float)
    else:
        score_series = pd.Series(np.asarray(directional_scores, dtype=float))

    values = score_series.to_numpy(dtype=float)
    if center:
        values = values - np.nanmean(values)
    std = np.nanstd(values)
    if np.isfinite(std) and std > 0:
        values = values / std
    values = np.nan_to_num(values, nan=0.0)

    states = list(state_directions.keys())
    if not states:
        raise ValueError("state_directions must contain at least one state.")

    direction_vector = np.array([float(state_directions[state]) for state in states], dtype=float)
    logits = np.outer(values * float(scale), direction_vector)
    shifted = logits - logits.max(axis=1, keepdims=True)
    probs = np.exp(shifted)
    probs = _row_normalize(probs)
    return pd.DataFrame(probs, index=score_series.index, columns=states)
