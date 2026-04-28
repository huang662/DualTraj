from __future__ import annotations

import json
from pathlib import Path


DEFAULT_CONFIG = {
    "input": {
        "type": "simulated",
        "simulated": {
            "n_cells": 240,
            "reverse_fraction": 0.3,
            "random_state": 42,
        },
    },
    "analysis": {
        "condition1": "pre",
        "condition2": "post",
        "latent_components": 8,
        "graph_threshold": 0.05,
        "n_neighbors": 15,
        "n_permutations": 300,
        "transition_weights": {"rna": 0.5, "atac": 0.5},
        "atac_directional_state_map": {},
        "atac_directional_weight": 1.0,
        "atac_directional_scale": 1.0,
        "forward_path": ["Activated", "Exhausted"],
        "reverse_path": ["Exhausted", "Activated"],
    },
    "markers": {
        "Activated": ["IFNG", "TNF"],
        "Exhausted": ["PDCD1", "HAVCR2"],
        "Memory": ["TCF7", "CCR7"],
    },
    "programs": {
        "Activated": ["BATF", "IRF4"],
        "Exhausted": ["TOX", "NR4A1"],
        "Memory": [],
    },
    "output": {
        "directory": "outputs/default_run",
        "save_plots": True,
        "save_baselines": True,
    },
}


def _deep_merge(base: dict, override: dict) -> dict:
    merged = dict(base)
    for key, value in override.items():
        if isinstance(value, dict) and isinstance(merged.get(key), dict):
            merged[key] = _deep_merge(merged[key], value)
        else:
            merged[key] = value
    return merged


def load_analysis_config(config_path: str | Path | None = None) -> dict:
    if config_path is None:
        return DEFAULT_CONFIG.copy()
    with open(config_path, "r", encoding="utf-8") as handle:
        user_config = json.load(handle)
    return _deep_merge(DEFAULT_CONFIG, user_config)
