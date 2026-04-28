from __future__ import annotations

import networkx as nx
import numpy as np
import pandas as pd

from .statistical_testing import permutation_p_value


def _graph_weight(graph: nx.DiGraph, source: str, target: str) -> float:
    if graph.has_edge(source, target):
        return float(graph[source][target].get("weight", 0.0))
    return 0.0


def compare_conditions_from_graphs(
    graphs: dict[str, nx.DiGraph],
    condition1: str,
    condition2: str,
) -> dict:
    graph_a = graphs[condition1]
    graph_b = graphs[condition2]
    states = sorted(set(graph_a.nodes) | set(graph_b.nodes))

    results = {}
    for source in states:
        for target in states:
            if source == target:
                continue
            w_a = _graph_weight(graph_a, source, target)
            w_b = _graph_weight(graph_b, source, target)
            results[(source, target)] = {
                "condition1": condition1,
                "condition2": condition2,
                "w_pre": w_a,
                "w_post": w_b,
                "delta": w_b - w_a,
                "p_value": np.nan,
            }
    return results


def compare_conditions(
    transition_probabilities: pd.DataFrame,
    state_labels,
    conditions,
    condition1: str,
    condition2: str,
    n_permutations: int = 1000,
) -> dict:
    labels = np.asarray(state_labels, dtype=object)
    condition_array = np.asarray(conditions, dtype=object)
    states = transition_probabilities.columns.tolist()
    results = {}

    for source in sorted(pd.Index(labels).astype(str).unique().tolist()):
        source_mask = labels == source
        if not np.any(source_mask):
            continue
        for target in states:
            if source == target:
                continue
            mask_a = source_mask & (condition_array == condition1)
            mask_b = source_mask & (condition_array == condition2)
            values_a = transition_probabilities.loc[mask_a, target].to_numpy()
            values_b = transition_probabilities.loc[mask_b, target].to_numpy()
            mean_a = float(values_a.mean()) if len(values_a) else 0.0
            mean_b = float(values_b.mean()) if len(values_b) else 0.0
            delta = mean_b - mean_a
            p_value = np.nan
            if len(values_a) and len(values_b):
                p_value = permutation_p_value(
                    delta,
                    values_a,
                    values_b,
                    n_permutations=n_permutations,
                )
            results[(source, target)] = {
                "condition1": condition1,
                "condition2": condition2,
                "w_pre": mean_a,
                "w_post": mean_b,
                "delta": delta,
                "p_value": p_value,
            }
    return results

