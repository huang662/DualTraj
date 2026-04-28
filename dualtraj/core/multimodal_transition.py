from __future__ import annotations

from typing import Mapping

import pandas as pd


def integrate_transition_probabilities(
    modality_probabilities: Mapping[str, pd.DataFrame],
    weights: Mapping[str, float] | None = None,
    multiplicative_priors: Mapping[str, pd.DataFrame] | None = None,
    prior_weights: Mapping[str, float] | None = None,
) -> pd.DataFrame:
    if not modality_probabilities:
        raise ValueError("At least one probability table is required.")

    names = list(modality_probabilities.keys())
    base = None
    if weights is None:
        weights = {name: 1.0 for name in names}

    total_weight = 0.0
    for name, table in modality_probabilities.items():
        frame = table.copy()
        if base is None:
            base = frame * float(weights.get(name, 1.0))
        else:
            base = base.add(frame * float(weights.get(name, 1.0)), fill_value=0.0)
        total_weight += float(weights.get(name, 1.0))

    if total_weight <= 0:
        raise ValueError("Total weight must be positive.")
    base = base / total_weight

    if multiplicative_priors:
        if prior_weights is None:
            prior_weights = {name: 1.0 for name in multiplicative_priors}
        for name, table in multiplicative_priors.items():
            aligned = table.reindex(index=base.index, columns=base.columns)
            aligned = aligned.fillna(1.0 / max(len(base.columns), 1))
            aligned = aligned.div(aligned.sum(axis=1).replace(0, 1), axis=0)
            strength = float(prior_weights.get(name, 1.0))
            if strength <= 0:
                continue
            aligned = aligned.clip(lower=1e-6)
            base = base.mul(aligned.pow(strength), fill_value=0.0)

    base = base.div(base.sum(axis=1).replace(0, 1), axis=0)
    return base
