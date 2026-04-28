from __future__ import annotations

import numpy as np
import pandas as pd


def harmonize_state_labels(cluster_series) -> np.ndarray:
    labels = pd.Series(cluster_series).fillna("Unknown").astype(str)
    out = []
    for label in labels:
        lower = label.lower()
        if "tex" in lower or "ex" in lower:
            out.append("Exhausted")
        elif "act" in lower or "eff" in lower or "non-exhausted" in lower or "xcl1" in lower:
            out.append("Activated")
        elif "naive" in lower or "mem" in lower or "tcm" in lower:
            out.append("Memory")
        elif "treg" in lower or "tfh" in lower or "th1" in lower or "th17" in lower or "tem" in lower or "prolif" in lower:
            out.append("Intermediate")
        else:
            out.append("Intermediate")
    return np.asarray(out, dtype=object)


def stratified_downsample(obs: pd.DataFrame, max_cells: int, random_state: int = 42) -> np.ndarray:
    if len(obs) <= max_cells:
        return np.arange(len(obs))
    rng = np.random.default_rng(random_state)
    group_keys = obs[["condition", "harmonized_state"]].fillna("NA").astype(str).agg("|".join, axis=1)
    allocations = group_keys.value_counts(normalize=True)
    chosen = []
    for key, frac in allocations.items():
        group_idx = np.where(group_keys.to_numpy() == key)[0]
        n_take = max(10, int(round(frac * max_cells)))
        n_take = min(n_take, len(group_idx))
        chosen.extend(rng.choice(group_idx, size=n_take, replace=False).tolist())
    chosen = np.unique(chosen)
    if len(chosen) > max_cells:
        chosen = rng.choice(chosen, size=max_cells, replace=False)
    return np.sort(chosen)
