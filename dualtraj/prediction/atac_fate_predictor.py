from __future__ import annotations

from dataclasses import dataclass, field
from typing import Sequence

import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedKFold, cross_val_predict


@dataclass
class ATACFatePredictor:
    target_state: str
    feature_names: Sequence[str] | None = None
    n_estimators: int = 300
    random_state: int = 42
    model: RandomForestClassifier = field(init=False)
    selected_features_: list[str] = field(default_factory=list, init=False)
    cv_auc_: float | None = field(default=None, init=False)

    def __post_init__(self) -> None:
        self.model = RandomForestClassifier(
            n_estimators=self.n_estimators,
            random_state=self.random_state,
            class_weight="balanced",
        )

    def _prepare_X(self, X) -> pd.DataFrame:
        if isinstance(X, pd.DataFrame):
            frame = X.copy()
        else:
            arr = np.asarray(X)
            columns = self.feature_names or [f"feature_{i}" for i in range(arr.shape[1])]
            frame = pd.DataFrame(arr, columns=columns)
        if self.selected_features_:
            missing = [col for col in self.selected_features_ if col not in frame.columns]
            if missing:
                raise ValueError(f"Missing required features: {missing}")
            frame = frame[self.selected_features_]
        return frame

    def fit(
        self,
        X,
        future_state_labels,
        candidate_features: Sequence[str] | None = None,
    ) -> "ATACFatePredictor":
        frame = self._prepare_X(X)
        if candidate_features is None:
            candidate_features = frame.columns.tolist()
        self.selected_features_ = [feature for feature in candidate_features if feature in frame.columns]
        train_X = frame[self.selected_features_]
        y = (np.asarray(future_state_labels, dtype=object) == self.target_state).astype(int)

        if len(np.unique(y)) > 1 and len(y) >= 10:
            splitter = StratifiedKFold(n_splits=min(5, np.bincount(y).min()), shuffle=True, random_state=self.random_state)
            pred = cross_val_predict(self.model, train_X, y, cv=splitter, method="predict_proba")[:, 1]
            self.cv_auc_ = roc_auc_score(y, pred)

        self.model.fit(train_X, y)
        return self

    def predict_proba(self, X) -> np.ndarray:
        frame = self._prepare_X(X)
        return self.model.predict_proba(frame[self.selected_features_])[:, 1]

    def predict(self, X, threshold: float = 0.5) -> np.ndarray:
        return (self.predict_proba(X) >= threshold).astype(int)

