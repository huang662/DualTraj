from __future__ import annotations

import numpy as np
import pandas as pd
import scanpy as sc


def _state_probabilities_from_embedding(adata, state_labels, embedding_key: str) -> pd.DataFrame:
    from sklearn.neighbors import NearestNeighbors

    latent = np.asarray(adata.obsm[embedding_key], dtype=float)
    labels = np.asarray(state_labels, dtype=object)
    states = sorted(pd.Index(labels).astype(str).unique().tolist())
    nn = NearestNeighbors(n_neighbors=min(16, len(latent)))
    nn.fit(latent)
    _, indices = nn.kneighbors(latent)
    probs = np.zeros((len(latent), len(states)), dtype=float)
    for i, neigh in enumerate(indices):
        neigh = neigh[1:]
        for j, state in enumerate(states):
            probs[i, j] = np.mean(labels[neigh] == state)
    probs = probs / probs.sum(axis=1, keepdims=True)
    return pd.DataFrame(probs, columns=states, index=adata.obs_names)


def _state_probabilities_from_transition_matrix(transition_matrix, state_labels, obs_names) -> pd.DataFrame:
    labels = np.asarray(state_labels, dtype=object)
    states = sorted(pd.Index(labels).astype(str).unique().tolist())
    matrix = transition_matrix.tocsr() if hasattr(transition_matrix, "tocsr") else np.asarray(transition_matrix, dtype=float)
    probs = np.zeros((len(labels), len(states)), dtype=float)
    for idx, state in enumerate(states):
        state_mask = labels == state
        if hasattr(matrix, "sum"):
            state_mass = np.asarray(matrix[:, state_mask].sum(axis=1)).ravel()
        else:
            state_mass = matrix[:, state_mask].sum(axis=1)
        probs[:, idx] = state_mass
    row_sums = probs.sum(axis=1, keepdims=True)
    row_sums[row_sums == 0] = 1.0
    probs = probs / row_sums
    return pd.DataFrame(probs, columns=states, index=obs_names)


def run_palantir_baseline(adata, state_labels, n_pcs: int = 30) -> pd.DataFrame:
    import palantir

    palantir.preprocess.log_transform(adata)
    sc.pp.pca(adata, n_comps=min(n_pcs, adata.n_vars - 1))
    dm_res = palantir.utils.run_diffusion_maps(pd.DataFrame(adata.obsm["X_pca"], index=adata.obs_names))
    ms_data = palantir.utils.determine_multiscale_space(dm_res)
    adata.obsm["X_palantir"] = np.asarray(ms_data.loc[adata.obs_names])
    return _state_probabilities_from_embedding(adata, state_labels, "X_palantir")


def run_scvelo_baseline(adata, state_labels, n_pcs: int = 30) -> pd.DataFrame:
    import scvelo as scv

    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=min(2000, adata.n_vars))
    sc.pp.pca(adata, n_comps=min(n_pcs, adata.n_vars - 1))
    sc.pp.neighbors(adata)
    sc.tl.umap(adata)
    adata.obsm["X_scvelo_proxy"] = adata.obsm["X_umap"]
    return _state_probabilities_from_embedding(adata, state_labels, "X_scvelo_proxy")


def run_cellrank_baseline(adata, state_labels, n_pcs: int = 30) -> pd.DataFrame:
    import cellrank as cr

    sc.pp.normalize_total(adata)
    sc.pp.log1p(adata)
    sc.pp.pca(adata, n_comps=min(n_pcs, adata.n_vars - 1))
    sc.pp.neighbors(adata)
    kernel = cr.kernels.ConnectivityKernel(adata).compute_transition_matrix()
    return _state_probabilities_from_transition_matrix(kernel.transition_matrix, state_labels, adata.obs_names)


def monocle3_not_available() -> str:
    return "Monocle3 requires an R runtime in this environment and could not be executed automatically."
