from __future__ import annotations

import numpy as np
import pandas as pd

from dualtraj.core.trajectory_reversal import trajectory_reversal_index


def _compute_tri_from_arrays(
    transition_probabilities: pd.DataFrame,
    labels: np.ndarray,
    condition_array: np.ndarray,
    forward_path: tuple[str, str],
    reverse_path: tuple[str, str],
) -> float:
    edges = {}
    for source, target in [forward_path, reverse_path]:
        pre_mask = (labels == source) & (condition_array == "pre")
        post_mask = (labels == source) & (condition_array == "post")
        w_pre = float(transition_probabilities.loc[pre_mask, target].mean()) if np.any(pre_mask) else 0.0
        w_post = float(transition_probabilities.loc[post_mask, target].mean()) if np.any(post_mask) else 0.0
        edges[(source, target)] = {"delta": w_post - w_pre}
    return trajectory_reversal_index(edges, forward_path, reverse_path)


def effective_paired_patients(conditions, patient_ids) -> int:
    condition_array = np.asarray(conditions, dtype=object)
    patient_array = np.asarray(patient_ids, dtype=object)
    n = 0
    for patient_id in pd.Index(patient_array).astype(str).unique():
        mask = patient_array == patient_id
        patient_conditions = set(condition_array[mask].tolist())
        if {"pre", "post"}.issubset(patient_conditions):
            n += 1
    return int(n)


def bootstrap_tri(
    transition_probabilities: pd.DataFrame,
    state_labels,
    conditions,
    forward_path: tuple[str, str],
    reverse_path: tuple[str, str],
    n_bootstrap: int = 200,
    random_state: int = 42,
) -> pd.DataFrame:
    labels = np.asarray(state_labels, dtype=object)
    condition_array = np.asarray(conditions, dtype=object)
    rng = np.random.default_rng(random_state)
    values = []
    n = len(labels)
    for _ in range(n_bootstrap):
        sample_idx = rng.integers(0, n, size=n)
        sample_labels = labels[sample_idx]
        sample_conditions = condition_array[sample_idx]
        sample_transition = transition_probabilities.iloc[sample_idx].reset_index(drop=True)
        values.append(_compute_tri_from_arrays(sample_transition, sample_labels, sample_conditions, forward_path, reverse_path))
    frame = pd.DataFrame({"tri": values})
    ci = frame["tri"].quantile([0.025, 0.5, 0.975]).to_dict()
    frame.attrs["ci_lower"] = float(ci[0.025])
    frame.attrs["median"] = float(ci[0.5])
    frame.attrs["ci_upper"] = float(ci[0.975])
    return frame


def bootstrap_tri_by_patient(
    transition_probabilities: pd.DataFrame,
    state_labels,
    conditions,
    patient_ids,
    forward_path: tuple[str, str],
    reverse_path: tuple[str, str],
    n_bootstrap: int = 200,
    random_state: int = 42,
) -> pd.DataFrame:
    labels = np.asarray(state_labels, dtype=object)
    condition_array = np.asarray(conditions, dtype=object)
    patient_array = np.asarray(patient_ids, dtype=object)
    rng = np.random.default_rng(random_state)

    paired_patients = [
        patient_id
        for patient_id in pd.Index(patient_array).astype(str).unique()
        if {"pre", "post"}.issubset(set(condition_array[patient_array == patient_id].tolist()))
    ]
    if not paired_patients:
        frame = pd.DataFrame({"tri": []})
        frame.attrs["ci_lower"] = np.nan
        frame.attrs["median"] = np.nan
        frame.attrs["ci_upper"] = np.nan
        return frame

    patient_index = {patient_id: np.where(patient_array == patient_id)[0] for patient_id in paired_patients}
    values = []
    for _ in range(n_bootstrap):
        sampled_patients = rng.choice(paired_patients, size=len(paired_patients), replace=True)
        sample_idx = np.concatenate([patient_index[patient_id] for patient_id in sampled_patients])
        sample_transition = transition_probabilities.iloc[sample_idx].reset_index(drop=True)
        sample_labels = labels[sample_idx]
        sample_conditions = condition_array[sample_idx]
        values.append(_compute_tri_from_arrays(sample_transition, sample_labels, sample_conditions, forward_path, reverse_path))

    frame = pd.DataFrame({"tri": values})
    ci = frame["tri"].quantile([0.025, 0.5, 0.975]).to_dict()
    frame.attrs["ci_lower"] = float(ci[0.025])
    frame.attrs["median"] = float(ci[0.5])
    frame.attrs["ci_upper"] = float(ci[0.975])
    frame.attrs["effective_patients"] = int(len(paired_patients))
    return frame


def patient_block_permutation_null(
    transition_probabilities: pd.DataFrame,
    state_labels,
    conditions,
    patient_ids,
    forward_path: tuple[str, str],
    reverse_path: tuple[str, str],
    n_permutations: int = 1000,
    random_state: int = 42,
) -> pd.DataFrame:
    labels = np.asarray(state_labels, dtype=object)
    condition_array = np.asarray(conditions, dtype=object)
    patient_array = np.asarray(patient_ids, dtype=object)
    rng = np.random.default_rng(random_state)

    paired_patients = [
        patient_id
        for patient_id in pd.Index(patient_array).astype(str).unique()
        if {"pre", "post"}.issubset(set(condition_array[patient_array == patient_id].tolist()))
    ]
    patient_index = {patient_id: np.where(patient_array == patient_id)[0] for patient_id in paired_patients}
    values = []
    observed = _compute_tri_from_arrays(
        transition_probabilities.reset_index(drop=True),
        labels,
        condition_array,
        forward_path,
        reverse_path,
    )
    for _ in range(n_permutations):
        permuted_conditions = condition_array.copy()
        for patient_id in paired_patients:
            if rng.random() < 0.5:
                idx = patient_index[patient_id]
                swapped = permuted_conditions[idx].copy()
                swapped[swapped == "pre"] = "__tmp__"
                swapped[swapped == "post"] = "pre"
                swapped[swapped == "__tmp__"] = "post"
                permuted_conditions[idx] = swapped
        values.append(
            _compute_tri_from_arrays(
                transition_probabilities.reset_index(drop=True),
                labels,
                permuted_conditions,
                forward_path,
                reverse_path,
            )
        )
    frame = pd.DataFrame({"tri": values})
    frame.attrs["observed_tri"] = float(observed)
    frame.attrs["effective_patients"] = int(len(paired_patients))
    frame.attrs["p_value"] = float(np.mean(np.abs(frame["tri"].to_numpy(dtype=float)) >= abs(observed)))
    return frame
