from __future__ import annotations

import json
import time
from pathlib import Path
import sys

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import dualtraj as dt
from dualtraj.realdata.cohorts import _stream_tab_counts_subset


FORWARD = ("Activated", "Exhausted")
REVERSE = ("Exhausted", "Activated")


def _load_cohort(name: str):
    if name == "GSE123813_BCC":
        adata = dt.realdata.load_gse123813_bcc_tcells(PROJECT_ROOT / "data" / "GSE123813")
        return adata
    if name == "GSE123813_SCC":
        meta = pd.read_csv(PROJECT_ROOT / "data" / "GSE123813" / "GSE123813_scc_metadata.txt.gz", sep="\t")
        meta = meta.rename(columns={"cell.id": "cell_id", "treatment": "condition", "cluster": "state"})
        meta["patient_id"] = meta["patient"].astype(str)
        meta["condition"] = meta["condition"].astype(str).str.lower()
        meta = meta.set_index("cell_id")
        matrix, genes, ordered_cells = _stream_tab_counts_subset(
            PROJECT_ROOT / "data" / "GSE123813" / "GSE123813_scc_scRNA_counts.txt.gz",
            meta.index.astype(str).tolist(),
        )
        adata = ad.AnnData(X=matrix, obs=meta.loc[ordered_cells].copy(), var=pd.DataFrame(index=genes))
        adata.obs_names = pd.Index(ordered_cells)
        return adata
    if name == "GSE179994":
        return dt.realdata.load_gse179994_tcells(PROJECT_ROOT / "data" / "GSE179994")
    raise ValueError(name)


def _prepare_adata(name: str, max_cells: int) -> ad.AnnData:
    adata = _load_cohort(name)
    state_source = adata.obs["cluster"] if "cluster" in adata.obs.columns else adata.obs["state"]
    adata.obs["harmonized_state"] = dt.realdata.harmonize_state_labels(state_source)
    adata = adata[adata.obs["condition"].isin(["pre", "post"]).to_numpy()].copy()
    subset_idx = dt.realdata.stratified_downsample(adata.obs, max_cells=max_cells)
    adata = adata[subset_idx].copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=min(3000, adata.n_vars), subset=True)
    return adata


def _tri_from_table(table: pd.DataFrame, states, conditions) -> float:
    comparison = dt.differential.compare_conditions(
        table,
        states,
        conditions,
        "pre",
        "post",
        n_permutations=100,
    )
    return float(dt.TRI(comparison, FORWARD, REVERSE))


def main() -> None:
    out_dir = PROJECT_ROOT / "outputs" / "cellrank_v2_scope"
    out_dir.mkdir(parents=True, exist_ok=True)

    cohorts = ["GSE123813_BCC", "GSE123813_SCC", "GSE179994"]
    sizes = [500, 2000]
    rows = []

    for cohort in cohorts:
        for max_cells in sizes:
            adata = _prepare_adata(cohort, max_cells=max_cells)
            expr = adata.to_df()
            states = adata.obs["harmonized_state"].to_numpy()
            conditions = adata.obs["condition"].to_numpy()

            dual_start = time.perf_counter()
            latent = dt.pp.integrate_modalities({"rna": expr}, n_components=min(20, expr.shape[1]))
            dual_table = dt.core.compute_neighbor_transition_probabilities(latent, states, n_neighbors=15)
            dual_time = time.perf_counter() - dual_start
            dual_tri = _tri_from_table(dual_table, states, conditions)

            cellrank_time = np.nan
            cellrank_tri = np.nan
            same_sign = False
            status = "ok"
            try:
                cr_start = time.perf_counter()
                cellrank_table = dt.benchmarking.run_cellrank_baseline(adata.copy(), states)
                cellrank_time = time.perf_counter() - cr_start
                cellrank_tri = _tri_from_table(cellrank_table, states, conditions)
                same_sign = bool(np.sign(cellrank_tri) == np.sign(dual_tri)) if dual_tri != 0 and cellrank_tri != 0 else False
            except Exception as exc:
                status = f"error: {exc}"

            rows.append(
                {
                    "cohort": cohort,
                    "n_cells": int(adata.n_obs),
                    "dualtraj_tri": dual_tri,
                    "cellrank_tri": cellrank_tri,
                    "tri_delta": np.nan if pd.isna(cellrank_tri) else float(dual_tri - cellrank_tri),
                    "same_sign": same_sign,
                    "dualtraj_runtime_seconds": dual_time,
                    "cellrank_runtime_seconds": cellrank_time,
                    "status": status,
                }
            )

    summary_df = pd.DataFrame(rows)
    summary_df.to_csv(out_dir / "summary_table.csv", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.5))
    plot_tri = summary_df.dropna(subset=["cellrank_tri"]).copy()
    x = np.arange(len(plot_tri))
    width = 0.35
    axes[0].bar(x - width / 2, plot_tri["dualtraj_tri"], width=width, color="#2563eb", label="DualTraj")
    axes[0].bar(x + width / 2, plot_tri["cellrank_tri"], width=width, color="#94a3b8", label="CellRank")
    axes[0].axhline(0, color="black", linewidth=1)
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(plot_tri["cohort"] + "\n" + plot_tri["n_cells"].astype(str), rotation=25, ha="right")
    axes[0].set_title("TRI wrapper comparison")
    axes[0].set_ylabel("Condition-differential TRI")
    axes[0].legend(frameon=False)

    axes[1].bar(x - width / 2, plot_tri["dualtraj_runtime_seconds"], width=width, color="#2563eb", label="DualTraj")
    axes[1].bar(x + width / 2, plot_tri["cellrank_runtime_seconds"], width=width, color="#94a3b8", label="CellRank")
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(plot_tri["cohort"] + "\n" + plot_tri["n_cells"].astype(str), rotation=25, ha="right")
    axes[1].set_title("Runtime scope")
    axes[1].set_ylabel("Seconds")
    axes[1].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(out_dir / "figure_cellrank_scope.png", dpi=220)
    plt.close(fig)

    scope_notes = [
        "# CellRank v2 Scope Notes",
        "",
        "This comparison operationalizes CellRank as a condition-differential baseline by applying the same TRI wrapper to state probabilities derived from its ConnectivityKernel transition matrix.",
        "It is therefore deeper than the earlier reverse-probability mean comparison, but it is still not a full perturbation-kernel or RealTimeKernel analysis because the public cohorts do not provide the splicing, perturbation design or temporal metadata required for those modes.",
        "",
        "## Summary",
        "",
        summary_df.to_csv(index=False),
    ]
    (out_dir / "report.md").write_text("\n".join(scope_notes), encoding="utf-8")

    with open(out_dir / "summary.json", "w", encoding="utf-8") as handle:
        json.dump(
            {
                "cohorts": cohorts,
                "sizes": sizes,
                "n_successful_runs": int((summary_df["status"] == "ok").sum()),
                "same_sign_rate": float(summary_df["same_sign"].mean()),
            },
            handle,
            indent=2,
            ensure_ascii=False,
        )


if __name__ == "__main__":
    main()
