from __future__ import annotations

from typing import Mapping

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler


def _to_frame(matrix) -> pd.DataFrame:
    if isinstance(matrix, pd.DataFrame):
        return matrix.copy()
    arr = np.asarray(matrix)
    return pd.DataFrame(arr, columns=[f"feature_{i}" for i in range(arr.shape[1])])


def integrate_modalities(
    modalities: Mapping[str, object],
    method: str = "weighted_concat",
    n_components: int = 20,
    modality_weights: Mapping[str, float] | None = None,
    scale: bool = True,
) -> np.ndarray:
    """
    Build a shared latent space from multiple modality matrices.

    This function intentionally keeps the encoder simple so the package can run
    without heavy deep-learning dependencies. It is designed to be swapped with
    MultiVI or another stronger encoder later.
    """
    if method != "weighted_concat":
        raise ValueError("Currently supported method: 'weighted_concat'.")
    if not modalities:
        raise ValueError("At least one modality matrix is required.")

    frames = {name: _to_frame(value) for name, value in modalities.items()}
    n_cells = {frame.shape[0] for frame in frames.values()}
    if len(n_cells) != 1:
        raise ValueError("All modality matrices must have the same number of rows.")

    if modality_weights is None:
        modality_weights = {name: 1.0 for name in frames}

    blocks = []
    for name, frame in frames.items():
        values = frame.to_numpy(dtype=float)
        if scale:
            values = StandardScaler().fit_transform(values)
        weight = float(modality_weights.get(name, 1.0))
        blocks.append(values * weight)

    merged = np.concatenate(blocks, axis=1)
    n_components = min(n_components, merged.shape[0], merged.shape[1])
    if n_components < 1:
        raise ValueError("Unable to derive latent space with the provided inputs.")
    return PCA(n_components=n_components, random_state=42).fit_transform(merged)

