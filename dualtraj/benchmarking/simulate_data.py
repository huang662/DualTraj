from __future__ import annotations

import numpy as np
import pandas as pd


def simulate_bidirectional_dataset(
    n_cells: int = 240,
    reverse_fraction: float = 0.3,
    random_state: int = 42,
) -> dict:
    rng = np.random.default_rng(random_state)
    n_pre = n_cells // 2
    n_post = n_cells - n_pre
    n_pairs = max(6, min(n_pre, n_post, 24))
    pre_patient_ids = np.array([f"P{idx:03d}" for idx in (np.arange(n_pre) % n_pairs)], dtype=object)
    post_patient_ids = np.array([f"P{idx:03d}" for idx in (np.arange(n_post) % n_pairs)], dtype=object)
    patient_ids = np.concatenate([pre_patient_ids, post_patient_ids])
    patient_response_map = {
        f"P{idx:03d}": ("Responder" if idx % 2 == 0 else "NonResponder")
        for idx in range(n_pairs)
    }
    response = np.array([patient_response_map[patient_id] for patient_id in patient_ids], dtype=object)

    pre_states = rng.choice(["Activated", "Intermediate", "Exhausted"], size=n_pre, p=[0.45, 0.30, 0.25])
    post_probs = np.array([0.45 - reverse_fraction * 0.25, 0.25, 0.30 + reverse_fraction * 0.25])
    post_states = rng.choice(["Activated", "Intermediate", "Exhausted"], size=n_post, p=post_probs)
    states = np.concatenate([pre_states, post_states])
    conditions = np.array(["pre"] * n_pre + ["post"] * n_post)

    centers = {
        "Activated": np.array([2.0, 0.5, -1.0]),
        "Intermediate": np.array([0.0, 0.0, 0.0]),
        "Exhausted": np.array([-2.0, -0.5, 1.2]),
    }
    latent = np.vstack([rng.normal(centers[state], 0.7, size=3) for state in states])

    rna = pd.DataFrame(
        {
            "IFNG": latent[:, 0] + rng.normal(0, 0.5, size=n_cells),
            "TNF": latent[:, 0] + rng.normal(0, 0.5, size=n_cells),
            "PDCD1": -latent[:, 0] + rng.normal(0, 0.5, size=n_cells),
            "HAVCR2": -latent[:, 0] + rng.normal(0, 0.5, size=n_cells),
            "TCF7": latent[:, 1] + rng.normal(0, 0.5, size=n_cells),
            "CCR7": latent[:, 1] + rng.normal(0, 0.5, size=n_cells),
        }
    )
    atac = pd.DataFrame(
        {
            "BATF": latent[:, 0] + rng.normal(0, 0.4, size=n_cells),
            "IRF4": latent[:, 0] + rng.normal(0, 0.4, size=n_cells),
            "TOX": -latent[:, 0] + rng.normal(0, 0.4, size=n_cells),
            "NR4A1": -latent[:, 0] + rng.normal(0, 0.4, size=n_cells),
        }
    )
    return {
        "latent": latent,
        "rna": rna,
        "atac": atac,
        "states": states,
        "conditions": conditions,
        "patient_ids": patient_ids,
        "response": response,
    }


def simulate_tri_benchmark_dataset(
    scenario: str = "reversal",
    n_cells: int = 240,
    random_state: int = 42,
    noise_scale: float = 0.5,
    batch_shift: float = 0.0,
    state_imbalance: float = 0.0,
    effect_scale: float = 1.0,
) -> dict:
    """
    Scenario generator with explicit condition-specific directional ground truth.

    Scenarios:
    - monotonic: pre and post share the same forward-biased mixture
    - symmetric: pre and post are approximately balanced around the intermediate state
    - reversal: post shifts toward Activated and away from Exhausted
    - acceleration: post shifts toward Exhausted and away from Activated
    """
    rng = np.random.default_rng(random_state)
    n_pre = n_cells // 2
    n_post = n_cells - n_pre

    scenario = str(scenario).lower()
    if scenario not in {"monotonic", "symmetric", "reversal", "acceleration"}:
        raise ValueError(f"Unsupported scenario: {scenario}")

    base = np.array([0.40, 0.25, 0.35], dtype=float)  # Activated, Intermediate, Exhausted
    effect_scale = float(effect_scale)

    if scenario == "monotonic":
        pre_probs = base.copy()
        post_probs = base.copy()
        expected_tri_sign = 0
    elif scenario == "symmetric":
        pre_probs = np.array([0.33, 0.34, 0.33], dtype=float)
        post_probs = np.array([0.33, 0.34, 0.33], dtype=float)
        expected_tri_sign = 0
    elif scenario == "reversal":
        pre_probs = np.array([0.28, 0.24, 0.48], dtype=float)
        post_probs = np.array([0.52, 0.22, 0.26], dtype=float)
        expected_tri_sign = -1
    else:  # acceleration
        pre_probs = np.array([0.46, 0.24, 0.30], dtype=float)
        post_probs = np.array([0.24, 0.22, 0.54], dtype=float)
        expected_tri_sign = 1

    imbalance = float(state_imbalance)
    if imbalance != 0:
        adjust = np.array([imbalance, 0.0, -imbalance], dtype=float)
        pre_probs = np.clip(pre_probs + adjust, 0.05, None)
        post_probs = np.clip(post_probs + adjust, 0.05, None)
        pre_probs = pre_probs / pre_probs.sum()
        post_probs = post_probs / post_probs.sum()

    state_names = np.array(["Activated", "Intermediate", "Exhausted"], dtype=object)
    pre_states = rng.choice(state_names, size=n_pre, p=pre_probs)
    post_states = rng.choice(state_names, size=n_post, p=post_probs)
    states = np.concatenate([pre_states, post_states])
    conditions = np.array(["pre"] * n_pre + ["post"] * n_post, dtype=object)

    n_pairs = max(8, min(24, n_pre, n_post))
    patient_ids = np.concatenate(
        [
            np.array([f"P{idx:03d}" for idx in (np.arange(n_pre) % n_pairs)], dtype=object),
            np.array([f"P{idx:03d}" for idx in (np.arange(n_post) % n_pairs)], dtype=object),
        ]
    )
    response = np.array(["Responder" if i % 2 == 0 else "NonResponder" for i in np.arange(n_cells) % 2], dtype=object)

    centers = {
        "Activated": np.array([2.0, 0.6, -1.2]),
        "Intermediate": np.array([0.0, 0.0, 0.0]),
        "Exhausted": np.array([-2.0, -0.5, 1.3]),
    }
    latent = np.vstack([rng.normal(centers[state], 0.8 + noise_scale * 0.25, size=3) for state in states])

    condition_offsets = np.zeros_like(latent)
    for idx, (state, cond) in enumerate(zip(states, conditions)):
        if scenario == "reversal":
            if cond == "pre" and state == "Activated":
                condition_offsets[idx] = effect_scale * np.array([-0.9, 0.0, 0.3])
            elif cond == "pre" and state == "Exhausted":
                condition_offsets[idx] = effect_scale * np.array([0.7, 0.0, -0.2])
            elif cond == "post" and state == "Activated":
                condition_offsets[idx] = effect_scale * np.array([1.0, 0.0, -0.3])
            elif cond == "post" and state == "Exhausted":
                condition_offsets[idx] = effect_scale * np.array([-0.9, 0.0, 0.3])
        elif scenario == "acceleration":
            if cond == "pre" and state == "Activated":
                condition_offsets[idx] = effect_scale * np.array([0.9, 0.0, -0.2])
            elif cond == "pre" and state == "Exhausted":
                condition_offsets[idx] = effect_scale * np.array([-0.7, 0.0, 0.2])
            elif cond == "post" and state == "Activated":
                condition_offsets[idx] = effect_scale * np.array([-1.0, 0.0, 0.3])
            elif cond == "post" and state == "Exhausted":
                condition_offsets[idx] = effect_scale * np.array([0.9, 0.0, -0.3])
        elif scenario == "symmetric":
            if state == "Activated":
                condition_offsets[idx] = effect_scale * np.array([0.2 if cond == "pre" else -0.2, 0.0, 0.0])
            elif state == "Exhausted":
                condition_offsets[idx] = effect_scale * np.array([-0.2 if cond == "pre" else 0.2, 0.0, 0.0])
    latent = latent + condition_offsets

    batch = np.array(["batch_a"] * (n_cells // 2) + ["batch_b"] * (n_cells - n_cells // 2), dtype=object)
    latent[batch == "batch_b", 2] += float(batch_shift)

    rna = pd.DataFrame(
        {
            "IFNG": latent[:, 0] + rng.normal(0, noise_scale, size=n_cells),
            "TNF": latent[:, 0] + rng.normal(0, noise_scale, size=n_cells),
            "PDCD1": -latent[:, 0] + rng.normal(0, noise_scale, size=n_cells),
            "HAVCR2": -latent[:, 0] + rng.normal(0, noise_scale, size=n_cells),
            "TCF7": latent[:, 1] + rng.normal(0, noise_scale, size=n_cells),
            "CCR7": latent[:, 1] + rng.normal(0, noise_scale, size=n_cells),
        }
    )
    atac = pd.DataFrame(
        {
            "BATF": latent[:, 0] + rng.normal(0, noise_scale * 0.8, size=n_cells),
            "IRF4": latent[:, 0] + rng.normal(0, noise_scale * 0.8, size=n_cells),
            "TOX": -latent[:, 0] + rng.normal(0, noise_scale * 0.8, size=n_cells),
            "NR4A1": -latent[:, 0] + rng.normal(0, noise_scale * 0.8, size=n_cells),
        }
    )

    return {
        "latent": latent,
        "rna": rna,
        "atac": atac,
        "states": states,
        "conditions": conditions,
        "patient_ids": patient_ids,
        "response": response,
        "batch": batch,
        "scenario": scenario,
        "expected_tri_sign": expected_tri_sign,
        "pre_probs": pre_probs,
        "post_probs": post_probs,
    }
