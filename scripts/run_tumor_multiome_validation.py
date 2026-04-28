from __future__ import annotations

import gzip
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
from sklearn.metrics import roc_auc_score

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import dualtraj as dt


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


def _load_atac(prefix: str) -> tuple[sparse.csr_matrix, list[str], list[str], pd.DataFrame]:
    matrix, cells, peaks = _load_sparse_tsv(PROJECT_ROOT / "data" / "GSE154873" / f"{prefix}_ATAC_counts.tsv.gz")
    obs = _load_metadata(PROJECT_ROOT / "data" / "GSE154873" / f"{prefix}_metadata.tsv.gz").reindex(cells)
    return matrix, cells, peaks, obs


def _top_rna_markers(adata: ad.AnnData, top_n: int = 20) -> list[dict[str, object]]:
    work = adata.copy()
    sc.pp.normalize_total(work, target_sum=1e4)
    sc.pp.log1p(work)
    expr = pd.DataFrame.sparse.from_spmatrix(work.X, index=work.obs_names, columns=work.var_names)
    e2 = expr.loc[work.obs["treatment"] == "E2"].mean(axis=0)
    veh = expr.loc[work.obs["treatment"] == "Veh"].mean(axis=0)
    diff = (e2 - veh).sort_values(ascending=False).head(top_n)
    return [{"gene": gene, "delta_log_expr": float(value)} for gene, value in diff.items()]


def _run_direction(train_label: str, test_label: str, n_features: int = 2000) -> dict[str, object]:
    train_prefix = PREFIXES[train_label]
    test_prefix = PREFIXES[test_label]
    train_matrix, train_cells, train_peaks, train_obs = _load_atac(train_prefix)
    test_matrix, test_cells, test_peaks, test_obs = _load_atac(test_prefix)
    if train_peaks != test_peaks:
        raise ValueError("Peak sets differ between tumor multiome cohorts; direct external validation is not supported.")

    train_binary = (train_matrix > 0).astype(np.float32)
    diff = np.abs(
        np.asarray(train_binary[train_obs["treatment"] == "E2"].mean(axis=0)).ravel()
        - np.asarray(train_binary[train_obs["treatment"] == "Veh"].mean(axis=0)).ravel()
    )
    feature_idx = np.argsort(diff)[-n_features:]
    feature_names = [train_peaks[idx] for idx in feature_idx]

    train_frame = pd.DataFrame(train_binary[:, feature_idx].toarray(), index=train_cells, columns=feature_names)
    test_frame = pd.DataFrame((test_matrix[:, feature_idx] > 0).astype(np.float32).toarray(), index=test_cells, columns=feature_names)
    predictor = dt.prediction.ATACFatePredictor(target_state="E2", feature_names=feature_names, n_estimators=300)
    predictor.fit(train_frame, train_obs["treatment"].to_numpy(), candidate_features=feature_names)
    external_auc = roc_auc_score((test_obs["treatment"].to_numpy() == "E2").astype(int), predictor.predict_proba(test_frame))

    top_peaks = pd.Series(diff, index=train_peaks).sort_values(ascending=False).head(20)
    return {
        "train_dataset": train_label,
        "test_dataset": test_label,
        "train_cells": int(len(train_cells)),
        "test_cells": int(len(test_cells)),
        "train_e2_cells": int((train_obs["treatment"] == "E2").sum()),
        "train_veh_cells": int((train_obs["treatment"] == "Veh").sum()),
        "test_e2_cells": int((test_obs["treatment"] == "E2").sum()),
        "test_veh_cells": int((test_obs["treatment"] == "Veh").sum()),
        "internal_cv_auc": float(predictor.cv_auc_) if predictor.cv_auc_ is not None else None,
        "external_auc": float(external_auc),
        "n_features": int(len(feature_names)),
        "top_accessibility_peaks": [{"peak": peak, "delta_accessibility": float(value)} for peak, value in top_peaks.items()],
    }


def main() -> None:
    out_dir = PROJECT_ROOT / "outputs" / "tumor_multiome_validation"
    out_dir.mkdir(parents=True, exist_ok=True)

    directions = [
        _run_direction("MCF7", "T47D"),
        _run_direction("T47D", "MCF7"),
    ]
    marker_rows = []
    for label, prefix in PREFIXES.items():
        markers = _top_rna_markers(_load_rna(prefix), top_n=20)
        for row in markers:
            row["dataset"] = label
            marker_rows.append(row)

    summary = {
        "directions": directions,
        "mean_internal_cv_auc": float(np.mean([item["internal_cv_auc"] for item in directions if item["internal_cv_auc"] is not None])),
        "mean_external_auc": float(np.mean([item["external_auc"] for item in directions])),
        "rna_marker_summary": marker_rows[:10],
    }

    pd.DataFrame(directions).drop(columns=["top_accessibility_peaks"]).to_csv(out_dir / "tumor_multiome_external_validation.csv", index=False)
    pd.DataFrame(marker_rows).to_csv(out_dir / "tumor_multiome_rna_markers.csv", index=False)
    with open(out_dir / "summary.json", "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2, ensure_ascii=False)

    fig, ax = plt.subplots(figsize=(7, 4))
    labels = [f"{item['train_dataset']} -> {item['test_dataset']}" for item in directions]
    x = np.arange(len(labels))
    width = 0.35
    internal = [item["internal_cv_auc"] for item in directions]
    external = [item["external_auc"] for item in directions]
    ax.bar(x - width / 2, internal, width=width, color="#7c3aed", label="Internal CV AUC")
    ax.bar(x + width / 2, external, width=width, color="#ea580c", label="External AUC")
    ax.set_xticks(x)
    ax.set_xticklabels(labels, rotation=15, ha="right")
    ax.set_ylabel("AUROC")
    ax.set_ylim(0.5, 1.02)
    ax.set_title("Tumor-derived same-cell multiome validation")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(out_dir / "figure_tumor_multiome_auc.png", dpi=220)
    plt.close(fig)

    report_lines = [
        "# Tumor Multiome Validation Report",
        "",
        "## Summary",
        "",
        f"- Mean internal cross-validated AUROC: `{summary['mean_internal_cv_auc']:.3f}`",
        f"- Mean external AUROC across breast cancer cell-line directions: `{summary['mean_external_auc']:.3f}`",
        "- Validation design: same-cell RNA+ATAC multiome in MCF7 and T47D breast cancer cells under estrogen versus vehicle treatment.",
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
                f"- Training cells: `{item['train_cells']}` (`E2={item['train_e2_cells']}`, `Veh={item['train_veh_cells']}`)",
                f"- Test cells: `{item['test_cells']}` (`E2={item['test_e2_cells']}`, `Veh={item['test_veh_cells']}`)",
                f"- Top differential peaks: `{', '.join([peak['peak'] for peak in item['top_accessibility_peaks'][:10]])}`",
                "",
            ]
        )
    report_lines.extend(
        [
            "## RNA Marker Highlights",
            "",
            pd.DataFrame(marker_rows).head(20).to_markdown(index=False),
            "",
        ]
    )
    (out_dir / "report.md").write_text("\n".join(report_lines), encoding="utf-8")


if __name__ == "__main__":
    main()
