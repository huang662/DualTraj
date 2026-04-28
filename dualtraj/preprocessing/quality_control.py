from __future__ import annotations

import numpy as np
import pandas as pd


def filter_low_variance_features(matrix, min_variance: float = 1e-8):
    if isinstance(matrix, pd.DataFrame):
        variances = matrix.var(axis=0)
        return matrix.loc[:, variances > min_variance]
    arr = np.asarray(matrix)
    mask = np.var(arr, axis=0) > min_variance
    return arr[:, mask]

