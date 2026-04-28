from __future__ import annotations

import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import roc_auc_score

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import dualtraj as dt


DATASETS = {
    "pbmc_unsorted_3k": "pbmc_unsorted_3k_filtered_feature_bc_matrix.h5",
    "pbmc_granulocyte_sorted_3k": "pbmc_granulocyte_sorted_3k_filtered_feature_bc_matrix.h5",
}

T_NK_MARKERS = ["CD3D", "CD3E", "TRAC", "NKG7", "GNLY"]
NON_T_MARKERS = ["LYZ", "LST1", "MS4A1", "CD79A", "FCER1A"]
EFFECTOR_MARKERS = ["NKG7", "GNLY", "FGFBP2", "CTSW", "PRF1", "GZMB", "CCL5"]
MEMORY_MARKERS = ["IL7R", "LTB", "TCF7"]


def _parse_intervals(values: pd.Series) -> pd.DataFrame:
    chrom = []
    start = []
    end = []
    for value in values.astype(str):
        chrom_part, coord_part = value.split(":")
        start_part, end_part = coord_part.split("-")
        chrom.append(chrom_part)
        start.append(int(start_part))
        end.append(int(end_part))
    return pd.DataFrame({"chrom": chrom, "start": start, "end": end}, index=values.index)


def _load_multiome(dataset_name: str) -> tuple[sc.AnnData, sc.AnnData]:
    path = PROJECT_ROOT / "data" / "10x_multiome_pbmc" / DATASETS[dataset_name]
    adata = sc.read_10x_h5(path, gex_only=False)
    adata.var_names_make_unique()
    rna = adata[:, adata.var["feature_types"] == "Gene Expression"].copy()
    atac = adata[:, adata.var["feature_types"] == "Peaks"].copy()
    return rna, atac


def _score_columns(frame: pd.DataFrame, genes: list[str]) -> pd.Series:
    present = [gene for gene in genes if gene in frame.columns]
    if not present:
        return pd.Series(0.0, index=frame.index)
    return frame[present].mean(axis=1)


def _prepare_t_nk_state_data(dataset_name: str) -> dict[str, object]:
    rna, atac = _load_multiome(dataset_name)
    sc.pp.normalize_total(rna, target_sum=1e4)
    sc.pp.log1p(rna)
    frame = rna.to_df()

    t_nk_score = _score_columns(frame, T_NK_MARKERS)
    non_t_score = _score_columns(frame, NON_T_MARKERS)
    keep = (t_nk_score > non_t_score).to_numpy()
    rna = rna[keep].copy()
    atac = atac[keep].copy()

    sc.pp.highly_variable_genes(rna, n_top_genes=2000, subset=True)
    sc.pp.pca(rna)
    sc.pp.neighbors(rna)
    sc.tl.leiden(rna, resolution=0.4)

    expr = rna.to_df()
    effector_score = _score_columns(expr, EFFECTOR_MARKERS)
    memory_score = _score_columns(expr, MEMORY_MARKERS)
    cluster_scores = (
        pd.DataFrame(
            {
                "cluster": rna.obs["leiden"].to_numpy(),
                "effector_score": effector_score.to_numpy(),
                "memory_score": memory_score.to_numpy(),
            }
        )
        .groupby("cluster", observed=False)
        .mean()
    )
    effector_clusters = cluster_scores.index[cluster_scores["effector_score"] > cluster_scores["memory_score"]].tolist()
    labels = np.where(rna.obs["leiden"].isin(effector_clusters), "EffectorLike", "MemoryLike")

    return {
        "rna": rna,
        "atac": atac,
        "labels": labels,
        "cluster_scores": cluster_scores,
        "effector_clusters": effector_clusters,
    }


def _select_marker_genes(rna: sc.AnnData, labels, top_n: int = 80) -> list[str]:
    frame = rna.to_df()
    label_series = pd.Series(labels, index=frame.index)
    effector_mean = frame.loc[label_series == "EffectorLike"].mean(axis=0)
    memory_mean = frame.loc[label_series == "MemoryLike"].mean(axis=0)
    diff = (effector_mean - memory_mean).abs().sort_values(ascending=False)
    return [gene for gene in diff.index if pd.notna(rna.var.loc[gene, "interval"])][:top_n]


def _compute_gene_accessibility(atac: sc.AnnData, rna_var: pd.DataFrame, genes: list[str], flank: int = 2000) -> pd.DataFrame:
    peak_info = _parse_intervals(atac.var_names.to_series())
    gene_info = _parse_intervals(rna_var.loc[genes, "interval"])
    matrix = atac.X.tocsr()
    accessibility = np.zeros((atac.n_obs, len(genes)), dtype=np.float32)

    for col_idx, gene in enumerate(genes):
        gene_row = gene_info.loc[gene]
        overlaps = (
            (peak_info["chrom"] == gene_row["chrom"])
            & (peak_info["end"] >= gene_row["start"] - flank)
            & (peak_info["start"] <= gene_row["end"] + flank)
        )
        peak_idx = np.flatnonzero(overlaps.to_numpy())
        if len(peak_idx):
            accessibility[:, col_idx] = np.asarray(matrix[:, peak_idx].sum(axis=1)).ravel()

    return pd.DataFrame(accessibility, index=atac.obs_names, columns=genes)


def _run_direction(train_name: str, test_name: str) -> dict[str, object]:
    train = _prepare_t_nk_state_data(train_name)
    test = _prepare_t_nk_state_data(test_name)
    candidate_genes = _select_marker_genes(train["rna"], train["labels"], top_n=80)
    candidate_genes = [gene for gene in candidate_genes if gene in test["rna"].var_names]

    train_access = _compute_gene_accessibility(train["atac"], train["rna"].var, candidate_genes)
    test_access = _compute_gene_accessibility(test["atac"], test["rna"].var, candidate_genes)

    predictor = dt.prediction.ATACFatePredictor(
        target_state="EffectorLike",
        feature_names=candidate_genes,
        n_estimators=300,
    )
    predictor.fit(train_access, train["labels"], candidate_features=candidate_genes)
    external_auc = roc_auc_score((np.asarray(test["labels"]) == "EffectorLike").astype(int), predictor.predict_proba(test_access))

    return {
        "train_dataset": train_name,
        "test_dataset": test_name,
        "train_tnk_cells": int(train["rna"].n_obs),
        "test_tnk_cells": int(test["rna"].n_obs),
        "train_effector_cells": int(np.sum(np.asarray(train["labels"]) == "EffectorLike")),
        "test_effector_cells": int(np.sum(np.asarray(test["labels"]) == "EffectorLike")),
        "internal_cv_auc": float(predictor.cv_auc_) if predictor.cv_auc_ is not None else None,
        "external_auc": float(external_auc),
        "candidate_genes": candidate_genes,
        "n_candidate_genes": int(len(candidate_genes)),
    }


def main() -> None:
    out_dir = PROJECT_ROOT / "outputs" / "multiome_validation"
    out_dir.mkdir(parents=True, exist_ok=True)

    directions = [
        _run_direction("pbmc_unsorted_3k", "pbmc_granulocyte_sorted_3k"),
        _run_direction("pbmc_granulocyte_sorted_3k", "pbmc_unsorted_3k"),
    ]
    summary = {
        "directions": directions,
        "mean_internal_cv_auc": float(np.mean([item["internal_cv_auc"] for item in directions if item["internal_cv_auc"] is not None])),
        "mean_external_auc": float(np.mean([item["external_auc"] for item in directions])),
    }

    pd.DataFrame(directions).to_csv(out_dir / "multiome_external_validation.csv", index=False)
    with open(out_dir / "summary.json", "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2, ensure_ascii=False)

    fig, ax = plt.subplots(figsize=(7, 4))
    labels = [f"{item['train_dataset']} -> {item['test_dataset']}" for item in directions]
    x = np.arange(len(labels))
    width = 0.35
    internal = [item["internal_cv_auc"] for item in directions]
    external = [item["external_auc"] for item in directions]
    ax.bar(x - width / 2, internal, width=width, color="#1d4ed8", label="Internal CV AUC")
    ax.bar(x + width / 2, external, width=width, color="#059669", label="External AUC")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=15, ha="right")
    ax.set_ylabel("AUROC")
    ax.set_ylim(0.5, 1.02)
    ax.set_title("ATAC-derived gene accessibility predicts RNA-defined T/NK states")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(out_dir / "figure_multiome_external_auc.png", dpi=220)
    plt.close(fig)

    report_lines = [
        "# Multiome Validation Report",
        "",
        "## Summary",
        "",
        f"- Mean internal cross-validated AUROC: `{summary['mean_internal_cv_auc']:.3f}`",
        f"- Mean external AUROC across the two PBMC multiome datasets: `{summary['mean_external_auc']:.3f}`",
        "- Validation design: RNA-defined T/NK effector-like versus memory-like states, with ATAC aggregated into gene-level accessibility around candidate marker loci.",
        "",
        "## Directional Results",
        "",
    ]
    for item in directions:
        report_lines.extend(
            [
                f"### {item['train_dataset']} -> {item['test_dataset']}",
                "",
                f"- Internal CV AUROC: `{item['internal_cv_auc']:.3f}`",
                f"- External AUROC: `{item['external_auc']:.3f}`",
                f"- Training T/NK cells: `{item['train_tnk_cells']}` with `{item['train_effector_cells']}` effector-like cells",
                f"- Test T/NK cells: `{item['test_tnk_cells']}` with `{item['test_effector_cells']}` effector-like cells",
                f"- Candidate genes: `{', '.join(item['candidate_genes'][:15])}`",
                "",
            ]
        )
    (out_dir / "report.md").write_text("\n".join(report_lines), encoding="utf-8")


if __name__ == "__main__":
    main()
