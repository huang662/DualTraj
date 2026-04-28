from __future__ import annotations

import argparse
import json
from pathlib import Path
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import dualtraj as dt
from dualtraj.realdata.cohorts import _stream_tab_counts_subset


MARKERS = {
    "Activated": ["IFNG", "TNF", "GZMB", "PRF1", "NKG7", "XCL1"],
    "Exhausted": ["PDCD1", "HAVCR2", "LAG3", "TIGIT", "TOX", "CXCL13"],
    "Memory": ["TCF7", "IL7R", "CCR7", "LTB", "MALAT1"],
    "Intermediate": ["CXCR3", "HLA-DRA", "RPLP0", "STAT1"],
}


def _load_cohort(name: str):
    if name == "GSE120575":
        adata = dt.realdata.load_gse120575_tcells(PROJECT_ROOT / "data" / "GSE120575")
        empty_tcr = pd.DataFrame(columns=["cell_id", "clone_id"])
        return adata, empty_tcr
    if name == "GSE120575_antiPD1":
        adata = dt.realdata.load_gse120575_tcells(PROJECT_ROOT / "data" / "GSE120575")
        adata = adata[adata.obs["therapy"].astype(str) == "anti-PD1"].copy()
        empty_tcr = pd.DataFrame(columns=["cell_id", "clone_id"])
        return adata, empty_tcr
    if name == "GSE123813_BCC":
        adata = dt.realdata.load_gse123813_bcc_tcells(PROJECT_ROOT / "data" / "GSE123813")
        adata.obs = dt.realdata.annotate_gse123813_bcc_response(adata.obs)
        tcr = dt.realdata.build_clonotype_table("GSE123813", str(PROJECT_ROOT / "data" / "GSE123813" / "GSE123813_bcc_tcr.txt.gz"))
        return adata, tcr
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
        tcr = dt.realdata.build_clonotype_table("GSE123813", str(PROJECT_ROOT / "data" / "GSE123813" / "GSE123813_scc_tcr.txt.gz"))
        return adata, tcr
    if name == "GSE179994":
        adata = dt.realdata.load_gse179994_tcells(PROJECT_ROOT / "data" / "GSE179994")
        response_table = dt.realdata.load_gse179994_response_table(
            str(PROJECT_ROOT / "external_sources" / "GSE179994_NatCancer_SuppTables.xlsx")
        )
        adata.obs = dt.realdata.annotate_gse179994_response(adata.obs, response_table)
        tcr = dt.realdata.build_clonotype_table("GSE179994", str(PROJECT_ROOT / "data" / "GSE179994" / "GSE179994_all.scTCR.tsv.gz"))
        return adata, tcr
    raise ValueError(name)


def _normalize_for_analysis(adata):
    adata = adata.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=min(3000, adata.n_vars), subset=True)
    return adata


def _run_dualtraj(adata: ad.AnnData) -> tuple[pd.DataFrame, dict]:
    expr = adata.to_df()
    states = adata.obs["harmonized_state"].to_numpy()
    latent = dt.pp.integrate_modalities({"rna": expr}, n_components=min(20, expr.shape[1]))
    transition = dt.core.compute_neighbor_transition_probabilities(latent, states, n_neighbors=15)
    comparison = dt.differential.compare_conditions(
        transition,
        states,
        adata.obs["condition"].to_numpy(),
        "pre",
        "post",
        n_permutations=200,
    )
    tri = dt.TRI(comparison, ("Activated", "Exhausted"), ("Exhausted", "Activated"))
    return transition, {"tri": float(tri), "comparison": comparison}


def _run_benchmarks(adata: ad.AnnData, benchmark_max_cells: int = 500) -> tuple[pd.DataFrame, int]:
    bench = adata.copy()
    if benchmark_max_cells and bench.n_obs > benchmark_max_cells:
        subset_idx = dt.realdata.stratified_downsample(bench.obs, max_cells=benchmark_max_cells)
        bench = bench[subset_idx].copy()
    states = bench.obs["harmonized_state"].to_numpy()
    results = {}
    for name, runner in [
        ("CellRank", dt.benchmarking.run_cellrank_baseline),
        ("scVelo", dt.benchmarking.run_scvelo_baseline),
        ("Palantir", dt.benchmarking.run_palantir_baseline),
        ("Monocle2", dt.benchmarking.run_monocle2_baseline),
    ]:
        try:
            results[name] = runner(bench.copy(), states)
        except Exception as exc:
            results[name] = pd.DataFrame({"error": [str(exc)]})
    baseline = dt.benchmarking.compare_to_baselines(
        dt.core.compute_neighbor_transition_probabilities(bench.obsm["X_pca"], states, n_neighbors=15),
        {k: v for k, v in results.items() if set(["Activated", "Exhausted"]).issubset(v.columns)},
        ("Activated", "Exhausted"),
        ("Exhausted", "Activated"),
    )
    return baseline, int(bench.n_obs)


def _benchmark_delta_summary(baseline: pd.DataFrame) -> pd.DataFrame:
    dualtraj_row = baseline.loc[baseline["method"] == "DualTraj"].iloc[0]
    rows = []
    for row in baseline.itertuples(index=False):
        rows.append(
            {
                "method": row.method,
                "forward_mean": row.forward_mean,
                "reverse_mean": row.reverse_mean,
                "reverse_minus_dualtraj": float(row.reverse_mean - dualtraj_row.reverse_mean),
                "forward_minus_dualtraj": float(row.forward_mean - dualtraj_row.forward_mean),
            }
        )
    out = pd.DataFrame(rows)
    out["reverse_rank"] = out["reverse_mean"].rank(ascending=False, method="min").astype(int)
    return out.sort_values(["reverse_rank", "method"])


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--cohorts", nargs="*", default=["GSE123813_BCC", "GSE123813_SCC", "GSE179994"])
    parser.add_argument("--max-cells", type=int, default=15000)
    parser.add_argument("--benchmark-max-cells", type=int, default=500)
    args = parser.parse_args()

    outputs_root = PROJECT_ROOT / "outputs" / "real_cohorts"
    outputs_root.mkdir(parents=True, exist_ok=True)

    for cohort in args.cohorts:
        adata, tcr = _load_cohort(cohort)
        keep = adata.obs["condition"].isin(["pre", "post"]).to_numpy()
        adata = adata[keep].copy()
        obs_for_downsample = adata.obs.copy()
        if "harmonized_state" not in obs_for_downsample.columns:
            if "cluster" in obs_for_downsample.columns or "state" in obs_for_downsample.columns:
                state_source = obs_for_downsample["cluster"] if "cluster" in obs_for_downsample.columns else obs_for_downsample["state"]
                obs_for_downsample["harmonized_state"] = dt.realdata.harmonize_state_labels(state_source)
            else:
                obs_for_downsample["harmonized_state"] = "Unknown"
        subset_idx = dt.realdata.stratified_downsample(obs_for_downsample, max_cells=args.max_cells)
        adata = adata[subset_idx].copy()
        adata = _normalize_for_analysis(adata)
        if "cluster" in adata.obs.columns or "state" in adata.obs.columns:
            state_source = adata.obs["cluster"] if "cluster" in adata.obs.columns else adata.obs["state"]
            adata.obs["harmonized_state"] = dt.realdata.harmonize_state_labels(state_source)
        else:
            marker_labels, _ = dt.pp.annotate_states(adata.to_df(), MARKERS)
            adata.obs["harmonized_state"] = marker_labels
        sc.pp.pca(adata, n_comps=min(30, adata.n_vars - 1))

        transition, dualtraj_result = _run_dualtraj(adata)
        transition_df = transition.copy()
        transition_df.index = adata.obs_names
        baseline, benchmark_n_cells = _run_benchmarks(adata, benchmark_max_cells=args.benchmark_max_cells)
        baseline_delta = _benchmark_delta_summary(baseline)
        clone_support = dt.realdata.compute_clone_transition_support(adata.obs, tcr)
        clone_reversal = dt.realdata.compute_clone_reversal_support(
            adata.obs,
            transition_df,
            tcr,
            state_column="harmonized_state",
            condition_column="condition",
            forward_edge=("Activated", "Exhausted"),
            reverse_edge=("Exhausted", "Activated"),
        )
        patient_tri = dt.differential.compute_patient_level_tri(
            transition,
            adata.obs["harmonized_state"].to_numpy(),
            adata.obs["condition"].to_numpy(),
            adata.obs["patient_id"].to_numpy(),
            ("Activated", "Exhausted"),
            ("Exhausted", "Activated"),
        )
        sample_tri = pd.DataFrame()
        if "sample_id" in adata.obs.columns:
            sample_tri = dt.differential.compute_entity_level_tri(
                transition,
                adata.obs["harmonized_state"].to_numpy(),
                adata.obs["condition"].to_numpy(),
                adata.obs["sample_id"].to_numpy(),
                ("Activated", "Exhausted"),
                ("Exhausted", "Activated"),
                entity_label="sample_id",
            )
        tri_boot = dt.stats.bootstrap_tri(
            transition,
            adata.obs["harmonized_state"].to_numpy(),
            adata.obs["condition"].to_numpy(),
            ("Activated", "Exhausted"),
            ("Exhausted", "Activated"),
            n_bootstrap=200,
        )
        patient_boot = dt.stats.bootstrap_tri_by_patient(
            transition,
            adata.obs["harmonized_state"].to_numpy(),
            adata.obs["condition"].to_numpy(),
            adata.obs["patient_id"].to_numpy(),
            ("Activated", "Exhausted"),
            ("Exhausted", "Activated"),
            n_bootstrap=200,
        )
        patient_null = dt.stats.patient_block_permutation_null(
            transition,
            adata.obs["harmonized_state"].to_numpy(),
            adata.obs["condition"].to_numpy(),
            adata.obs["patient_id"].to_numpy(),
            ("Activated", "Exhausted"),
            ("Exhausted", "Activated"),
            n_permutations=1000,
        )
        effective_patients = dt.stats.effective_paired_patients(
            adata.obs["condition"].to_numpy(),
            adata.obs["patient_id"].to_numpy(),
        )
        response_summary = None
        response_delta = None
        response_comparison = None
        sample_response_summary = None
        sample_response_comparison = None
        response_col = None
        for candidate in ["strict_response", "best_response"]:
            if candidate in adata.obs.columns and adata.obs[candidate].notna().any():
                response_col = candidate
                break
        if response_col is not None and not patient_tri.empty:
            patient_response = adata.obs[["patient_id", response_col]].drop_duplicates()
            response_summary = dt.stats.summarize_patient_tri_by_response(patient_tri, patient_response, response_col)
            response_delta = dt.stats.mann_whitney_like_delta(patient_tri, patient_response, response_col)
            if {"Responder", "NonResponder"}.issubset(set(response_summary["response_group"])):
                response_comparison = dt.stats.compare_response_groups(
                    patient_tri,
                    patient_response,
                    entity_column="patient_id",
                    response_column=response_col,
                    group_a="Responder",
                    group_b="NonResponder",
                )
            elif {"Responder", "Mixed"}.issubset(set(response_summary["response_group"])):
                response_comparison = dt.stats.compare_response_groups(
                    patient_tri,
                    patient_response,
                    entity_column="patient_id",
                    response_column=response_col,
                    group_a="Responder",
                    group_b="Mixed",
                )
        if "sample_response" in adata.obs.columns and not sample_tri.empty:
            sample_response = adata.obs[["sample_id", "sample_response"]].drop_duplicates()
            sample_response_summary = dt.stats.summarize_patient_tri_by_response(
                sample_tri.rename(columns={"sample_id": "patient_id"}),
                sample_response.rename(columns={"sample_id": "patient_id"}),
                "sample_response",
            )
            groups = set(sample_response_summary["response_group"]) if not sample_response_summary.empty else set()
            if {"Responder", "NonResponder"}.issubset(groups):
                sample_response_comparison = dt.stats.compare_response_groups(
                    sample_tri,
                    sample_response,
                    entity_column="sample_id",
                    response_column="sample_response",
                    group_a="Responder",
                    group_b="NonResponder",
                )

        out_dir = outputs_root / cohort
        out_dir.mkdir(parents=True, exist_ok=True)
        adata.obs.to_csv(out_dir / "obs.csv")
        baseline.to_csv(out_dir / "baseline_summary.csv", index=False)
        baseline_delta.to_csv(out_dir / "baseline_delta_summary.csv", index=False)
        clone_support.to_csv(out_dir / "clone_support.csv", index=False)
        clone_reversal.to_csv(out_dir / "clone_reversal.csv", index=False)
        patient_tri.to_csv(out_dir / "patient_tri.csv", index=False)
        if not sample_tri.empty:
            sample_tri.to_csv(out_dir / "sample_tri.csv", index=False)
        tri_boot.to_csv(out_dir / "tri_bootstrap.csv", index=False)
        patient_boot.to_csv(out_dir / "patient_block_bootstrap.csv", index=False)
        patient_null.to_csv(out_dir / "patient_block_null.csv", index=False)
        if response_summary is not None and not response_summary.empty:
            response_summary.to_csv(out_dir / "response_summary.csv", index=False)
        if response_comparison is not None:
            pd.DataFrame([response_comparison]).to_csv(out_dir / "response_comparison.csv", index=False)
        if sample_response_summary is not None and not sample_response_summary.empty:
            sample_response_summary.to_csv(out_dir / "sample_response_summary.csv", index=False)
        if sample_response_comparison is not None:
            pd.DataFrame([sample_response_comparison]).to_csv(out_dir / "sample_response_comparison.csv", index=False)
        transition_df.to_csv(out_dir / "transition.csv")
        with open(out_dir / "summary.json", "w", encoding="utf-8") as handle:
            json.dump(
                {
                    "cohort": cohort,
                    "n_cells": int(adata.n_obs),
                    "n_genes": int(adata.n_vars),
                    "benchmark_n_cells": benchmark_n_cells,
                    "tri": dualtraj_result["tri"],
                    "tri_ci_lower": tri_boot.attrs["ci_lower"],
                    "tri_ci_median": tri_boot.attrs["median"],
                    "tri_ci_upper": tri_boot.attrs["ci_upper"],
                    "patient_block_ci_lower": patient_boot.attrs["ci_lower"],
                    "patient_block_ci_median": patient_boot.attrs["median"],
                    "patient_block_ci_upper": patient_boot.attrs["ci_upper"],
                    "patient_block_null_p_value": patient_null.attrs["p_value"],
                    "effective_paired_patients": effective_patients,
                    "n_clones": int(clone_support["clone_id"].nunique()) if not clone_support.empty else 0,
                    "n_longitudinal_clones": int(clone_support["supports_longitudinal_tracking"].sum()) if "supports_longitudinal_tracking" in clone_support.columns else 0,
                    "n_reversal_supported_clones": int(clone_reversal["supports_reversal"].sum()) if "supports_reversal" in clone_reversal.columns else 0,
                    "response_column": response_col,
                    "response_delta_mean": None if response_delta is None else response_delta["delta_mean"],
                    "response_comparison": response_comparison,
                    "sample_response_comparison": sample_response_comparison,
                    "baseline_methods": baseline["method"].tolist(),
                    "monocle3_status": dt.benchmarking.monocle3_not_available(),
                },
                handle,
                indent=2,
                ensure_ascii=False,
            )
        print(cohort, dualtraj_result["tri"], adata.n_obs, adata.n_vars)


if __name__ == "__main__":
    main()
