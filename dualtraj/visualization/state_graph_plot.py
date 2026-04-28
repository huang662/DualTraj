from __future__ import annotations

import matplotlib.pyplot as plt
import networkx as nx


def plot_state_graph(graph: nx.DiGraph, ax=None, title: str | None = None):
    if ax is None:
        _, ax = plt.subplots(figsize=(6, 5))
    pos = nx.spring_layout(graph, seed=42)
    weights = [graph[u][v].get("weight", 0.1) * 6 for u, v in graph.edges]
    nx.draw_networkx_nodes(graph, pos, node_size=1400, node_color="#dbeafe", ax=ax)
    nx.draw_networkx_labels(graph, pos, font_size=10, ax=ax)
    nx.draw_networkx_edges(
        graph,
        pos,
        width=weights,
        edge_color="#2563eb",
        arrows=True,
        arrowstyle="-|>",
        ax=ax,
    )
    edge_labels = {(u, v): f"{d['weight']:.2f}" for u, v, d in graph.edges(data=True)}
    nx.draw_networkx_edge_labels(graph, pos, edge_labels=edge_labels, font_size=8, ax=ax)
    ax.set_axis_off()
    if title:
        ax.set_title(title)
    return ax

