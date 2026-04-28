from __future__ import annotations

import numpy as np


def permutation_p_value(
    observed_delta: float,
    values_a,
    values_b,
    n_permutations: int = 1000,
    random_state: int = 42,
) -> float:
    rng = np.random.default_rng(random_state)
    values_a = np.asarray(values_a, dtype=float)
    values_b = np.asarray(values_b, dtype=float)
    combined = np.concatenate([values_a, values_b])
    n_a = len(values_a)
    null = np.empty(n_permutations, dtype=float)

    for i in range(n_permutations):
        permuted = rng.permutation(combined)
        null[i] = permuted[:n_a].mean() - permuted[n_a:].mean()

    return float((np.abs(null) >= abs(observed_delta)).mean())

