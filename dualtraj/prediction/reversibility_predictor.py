from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from sklearn.linear_model import LogisticRegression


@dataclass
class ReversibilityPredictor:
    random_state: int = 42
    model: LogisticRegression = field(init=False)

    def __post_init__(self) -> None:
        self.model = LogisticRegression(random_state=self.random_state, max_iter=2000)

    def fit(self, features, labels) -> "ReversibilityPredictor":
        self.model.fit(np.asarray(features), np.asarray(labels))
        return self

    def predict_proba(self, features) -> np.ndarray:
        return self.model.predict_proba(np.asarray(features))[:, 1]

