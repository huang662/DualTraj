from __future__ import annotations

from typing import Mapping, Sequence

import numpy as np
import pandas as pd


def annotate_states(
    expression,
    marker_sets: Mapping[str, Sequence[str]],
    default_label: str = "Unknown",
    min_score: float = -np.inf,
) -> tuple[np.ndarray, pd.DataFrame]:
    """
    Score cells against marker programs and assign the highest-scoring state.
    """
    if not isinstance(expression, pd.DataFrame):
        expression = pd.DataFrame(expression)

    scores = {}
    for state, markers in marker_sets.items():
        present = [gene for gene in markers if gene in expression.columns]
        if present:
            scores[state] = expression[present].mean(axis=1)
        else:
            scores[state] = pd.Series(np.full(expression.shape[0], -np.inf), index=expression.index)

    score_frame = pd.DataFrame(scores)
    labels = score_frame.idxmax(axis=1).to_numpy(dtype=object)
    max_scores = score_frame.max(axis=1).to_numpy()
    labels[max_scores < min_score] = default_label
    return labels, score_frame

