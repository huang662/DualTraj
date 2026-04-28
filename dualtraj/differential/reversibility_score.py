from __future__ import annotations

import numpy as np
import pandas as pd


def compute_reversibility_scores(
    transition_probabilities: pd.DataFrame,
    state_labels,
    forward_state: str,
    reverse_state: str,
) -> np.ndarray:
    labels = np.asarray(state_labels, dtype=object)
    forward = transition_probabilities.get(forward_state, pd.Series(0.0, index=transition_probabilities.index))
    reverse = transition_probabilities.get(reverse_state, pd.Series(0.0, index=transition_probabilities.index))
    scores = reverse.to_numpy() - forward.to_numpy()
    scores[labels == reverse_state] = reverse.to_numpy()[labels == reverse_state]
    return scores

