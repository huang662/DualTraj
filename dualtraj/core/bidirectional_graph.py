from __future__ import annotations

from collections.abc import Iterable

import networkx as nx
import numpy as np
import pandas as pd


def _build_single_graph(
    labels: np.ndarray,
    transition_probabilities: pd.DataFrame,
    threshold: float,
) -> nx.DiGraph:
    states = transition_probabilities.columns.tolist()
    graph = nx.DiGraph()
    observed_states = sorted(set(pd.Index(labels).astype(str).unique().tolist()) | set(states))
    for state in observed_states:
        graph.add_node(state, cell_count=int(np.sum(labels == state)))

    for state_from in list(graph.nodes):
        mask = labels == state_from
        if not np.any(mask):
            continue
        means = transition_probabilities.loc[mask].mean(axis=0)
        for state_to, value in means.items():
            if state_to == state_from:
                continue
            if value >= threshold:
                graph.add_edge(state_from, state_to, weight=float(value))
    return graph


def build_bidirectional_state_graph(
    state_labels: Iterable[str],
    transition_probabilities: pd.DataFrame,
    conditions: Iterable[str] | None = None,
    threshold: float = 0.05,
):
    """
    Build a directed graph for each condition or a single graph if conditions is absent.
    """
    labels = np.asarray(list(state_labels), dtype=object)
    if len(labels) != len(transition_probabilities):
        raise ValueError("State labels and transition probabilities must align by cell.")

    if conditions is None:
        return _build_single_graph(labels, transition_probabilities, threshold)

    condition_array = np.asarray(list(conditions), dtype=object)
    if len(condition_array) != len(labels):
        raise ValueError("Conditions and state labels must have the same length.")

    graphs = {}
    for condition in pd.Index(condition_array).astype(str).unique():
        mask = condition_array == condition
        graphs[condition] = _build_single_graph(
            labels[mask],
            transition_probabilities.loc[mask].reset_index(drop=True),
            threshold,
        )
    return graphs
