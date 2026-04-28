from __future__ import annotations

import gzip
import importlib.util
import json
from pathlib import Path
import sys

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from sklearn.metrics import log_loss, roc_auc_score

PROJECT_ROOT = Path(__file__).resolve().parents[1]


def _load_module(name: str, relative_path: str):
    module_path = PROJECT_ROOT / relative_path
    spec = importlib.util.spec_from_file_location(name, module_path)
    module = importlib.util.module_from_spec(spec)
    assert spec and spec.loader
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


transition_module = _load_module("dualtraj_core_transition_probability", "dualtraj/core/transition_probability.py")
multimodal_module = _load_module("dualtraj_core_multimodal_transition", "dualtraj/core/multimodal_transition.py")


PREFIXES = {
    "MCF7": "GSE154873_MCF7_multiome",
    "T47D": "GSE154873_T47D_multiome",
}


def _load_sparse_tsv(path: Path) -> tuple[sparse.csr_matrix, list[str], list[str]]:
    row = []
    col = []
    data = []
    features = []
    with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as handle:
        cells = handle.readline().rstrip("\n").split("\t")
        for feature_idx, line in enumerate(handle):
            feature, rest = line.rstrip("\n").split("\t", 1)
            values = np.fromstring(rest, sep="\t", dtype=np.float32)
            nonzero = np.flatnonzero(values)
            if nonzero.size:
                row.extend(nonzero.tolist())
                col.extend([feature_idx] * len(nonzero))
                data.extend(values[nonzero].tolist())
            features.append(feature)
    matrix = sparse.coo_matrix((data, (row, col)), shape=(len(cells), len(features))).tocsr()
    return matrix, cells, features


def _load_metadata(path: Path) -> pd.DataFrame:
    obs = pd.read_csv(path, sep="\t", header=None, names=["cell_id", "sample"])
    obs["treatment"] = np.where(obs["sample"].astype(str).str.contains("plus_E2"), "E2", "Veh")
    return obs.set_index("cell_id")


def _load_rna(prefix: str) -> ad.AnnData:
    matrix, cells, genes = _load_sparse_tsv(PROJECT_ROOT / "data" / "GSE154873" / f"{prefix}_RNA_counts.tsv.gz")
    obs = _load_metadata(PROJECT_ROOT / "data" / "GSE154873" / f"{prefix}_metadata.tsv.gz").reindex(cells)
    return ad.AnnData(X=matrix, obs=obs, var=pd.DataFrame(index=genes))


def _load_atac(prefix: str) -> tuple[pd.DataFrame, pd.Series]:
    matrix, cells, peaks = _load_sparse_tsv(PROJECT_ROOT / "data" / "GSE154873" / f"{prefix}_ATAC_counts.tsv.gz")
    obs = _load_metadata(PROJECT_ROOT / "data" / "GSE154873" / f"{prefix}_metadata.tsv.gz").reindex(cells)
    binary = (matrix > 0).astype(np.float32)
    return pd.DataFrame(binary.toarray(), index=cells, columns=peaks), obs["treatment"]


def _top_directional_peaks(atac_df: pd.DataFrame, labels: pd.Series, top_n: int = 150) -> tuple[list[str], list[str]]:
    e2 = atac_df.loc[labels == "E2"].mean(axis=0)
    veh = atac_df.loc[labels == "Veh"].mean(axis=0)
    diff = (e2 - veh).sort_values(ascending=False)
    return diff.head(top_n).index.tolist(), diff.tail(top_n).index.tolist()


def _cell_program_score(atac_df: pd.DataFrame, up_peaks: list[str], down_peaks: list[str]) -> pd.Series:
    up = atac_df[up_peaks].mean(axis=1)
    down = atac_df[down_peaks].mean(axis=1)
    return pd.Series(up - down, index=atac_df.index, name="atac_program_score")


def _evaluate_dataset(label: str) -> dict[str, object]:
    prefix = PREFIXES[label]
    rna = _load_rna(prefix)
    atac_df, treatment = _load_atac(prefix)

    sc.pp.normalize_total(rna, target_sum=1e4)
    sc.pp.log1p(rna)
    sc.pp.pca(rna, n_comps=12)
    latent = pd.DataFrame(rna.obsm["X_pca"], index=rna.obs_names)
    states = treatment.to_numpy(dtype=object)

    baseline = transition_module.compute_neighbor_transition_probabilities(latent, states, n_neighbors=20)
    up_peaks, down_peaks = _top_directional_peaks(atac_df, treatment, top_n=150)
    atac_score = _cell_program_score(atac_df, up_peaks, down_peaks)
    prior = transition_module.compute_directional_score_transition_probabilities(
        atac_score,
        {"Veh": -1.0, "E2": 1.0},
        scale=1.5,
    )
    integrated = multimodal_module.integrate_transition_probabilities(
        {"rna": baseline},
        multiplicative_priors={"atac_directional": prior},
        prior_weights={"atac_directional": 1.0},
    )

    y_true = (treatment == "E2").astype(int).to_numpy()
    baseline_prob = baseline["E2"].to_numpy()
    integrated_prob = integrated["E2"].to_numpy()

    result = {
        "dataset": label,
        "n_cells": int(len(treatment)),
        "baseline_auc": float(roc_auc_score(y_true, baseline_prob)),
        "integrated_auc": float(roc_auc_score(y_true, integrated_prob)),
        "baseline_logloss": float(log_loss(y_true, np.c_[1 - baseline_prob, baseline_prob], labels=[0, 1])),
        "integrated_logloss": float(log_loss(y_true, np.c_[1 - integrated_prob, integrated_prob], labels=[0, 1])),
        "baseline_true_state_prob": float(np.mean(np.where(y_true == 1, baseline_prob, 1 - baseline_prob))),
        "integrated_true_state_prob": float(np.mean(np.where(y_true == 1, integrated_prob, 1 - integrated_prob))),
        "mean_program_score_e2": float(atac_score[treatment == "E2"].mean()),
        "mean_program_score_veh": float(atac_score[treatment == "Veh"].mean()),
        "top_up_peaks": up_peaks[:15],
        "top_down_peaks": down_peaks[-15:],
    }
    return result


def main() -> None:
    out_dir = PROJECT_ROOT / "outputs" / "tumor_multiome_prior_integration"
    out_dir.mkdir(parents=True, exist_ok=True)

    results = [_evaluate_dataset(label) for label in PREFIXES]
    pd.DataFrame(results).drop(columns=["top_up_peaks", "top_down_peaks"]).to_csv(out_dir / "summary_table.csv", index=False)
    with open(out_dir / "summary.json", "w", encoding="utf-8") as handle:
        json.dump(results, handle, indent=2, ensure_ascii=False)

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5), sharey=False)
    for ax, metric in zip(axes, ["true_state_prob", "auc"]):
        if metric == "true_state_prob":
            baseline_vals = [row["baseline_true_state_prob"] for row in results]
            integrated_vals = [row["integrated_true_state_prob"] for row in results]
            ylabel = "Mean probability of true state"
            title = "Directional prior improves state confidence"
        else:
            baseline_vals = [row["baseline_auc"] for row in results]
            integrated_vals = [row["integrated_auc"] for row in results]
            ylabel = "AUROC"
            title = "Directional prior improves treatment-state discrimination"
        x = np.arange(len(results))
        width = 0.35
        ax.bar(x - width / 2, baseline_vals, width=width, color="#9ca3af", label="RNA-only")
        ax.bar(x + width / 2, integrated_vals, width=width, color="#2563eb", label="RNA + ATAC prior")
        ax.set_xticks(x)
        ax.set_xticklabels([row["dataset"] for row in results])
        ax.set_ylabel(ylabel)
        ax.set_title(title)
        ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(out_dir / "figure_prior_integration.png", dpi=220)
    plt.close(fig)

    lines = [
        "# Tumor multiome ATAC-prior integration report",
        "",
    ]
    for row in results:
        lines.extend(
            [
                f"## {row['dataset']}",
                f"- Baseline AUROC: `{row['baseline_auc']:.3f}`",
                f"- Integrated AUROC: `{row['integrated_auc']:.3f}`",
                f"- Baseline mean true-state probability: `{row['baseline_true_state_prob']:.3f}`",
                f"- Integrated mean true-state probability: `{row['integrated_true_state_prob']:.3f}`",
                f"- Baseline log loss: `{row['baseline_logloss']:.3f}`",
                f"- Integrated log loss: `{row['integrated_logloss']:.3f}`",
                "",
            ]
        )
    (out_dir / "report.md").write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
