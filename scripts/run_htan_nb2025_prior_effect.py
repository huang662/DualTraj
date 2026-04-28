from __future__ import annotations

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

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import dualtraj as dt


FORWARD = ("IL18+Macro", "CCL4+Macro")
REVERSE = ("CCL4+Macro", "IL18+Macro")


def main() -> None:
    out_dir = PROJECT_ROOT / "outputs" / "htan_nb2025_prior_effect"
    out_dir.mkdir(parents=True, exist_ok=True)

    adata = sc.read_h5ad(PROJECT_ROOT / "data" / "HTAN_NB_2025" / "HTAN_NB_2025_macrophages.h5ad")
    annotated = pd.read_csv(PROJECT_ROOT / "data" / "HTAN_NB_2025" / "HTAN_NB_2025_macrophage_obs_annotated.csv.gz")
    atac_scores = pd.read_csv(PROJECT_ROOT / "outputs" / "htan_nb2025_atac_regulatory" / "patient_atac_scores_all.csv")
    state_delta = pd.read_csv(PROJECT_ROOT / "outputs" / "htan_nb2025_anchor" / "state_delta_summary.csv")

    annotated = annotated.rename(columns={"Patient_No": "patient_id"})
    atac_scores = atac_scores[atac_scores["cell_type"] == "Macrophage"].rename(columns={"Patient_No": "patient_id"})

    obs = annotated.copy()
    obs["obs_index"] = adata.obs_names.to_numpy()
    obs = obs.set_index("obs_index")
    adata = adata[obs.index].copy()
    adata.obs = obs.loc[adata.obs_names].copy()

    keep_states = ["IL18+Macro", "CCL4+Macro", "HS3ST2+Macro", "VCAN+Macro", "F13A1+Macro"]
    keep = adata.obs["cell_state"].isin(keep_states).to_numpy() & adata.obs["Time_Point"].isin(["DX", "PTX"]).to_numpy()
    adata = adata[keep].copy()
    adata.obs["condition"] = adata.obs["Time_Point"].replace({"DX": "pre", "PTX": "post"}).to_numpy()

    adata.obs = adata.obs.merge(atac_scores[["patient_id", "atac_program_score"]], on="patient_id", how="left")
    adata.obs.index = adata.obs_names
    adata.obs["atac_program_score"] = adata.obs["atac_program_score"].fillna(0.0)

    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    sc.pp.highly_variable_genes(adata, n_top_genes=min(3000, adata.n_vars), subset=True)
    expr = adata.to_df()
    latent = dt.pp.integrate_modalities({"rna": expr}, n_components=min(20, expr.shape[1]))
    latent = pd.DataFrame(latent, index=adata.obs_names)
    base_transition = dt.core.compute_neighbor_transition_probabilities(latent, adata.obs["cell_state"].to_numpy(), n_neighbors=15)

    delta_map = {
        row.cell_state: (1.0 if row.mean_delta_fraction > 0.05 else (-1.0 if row.mean_delta_fraction < -0.05 else 0.0))
        for row in state_delta.itertuples(index=False)
        if row.cell_state in keep_states
    }
    prior = dt.core.compute_directional_score_transition_probabilities(
        adata.obs["atac_program_score"],
        delta_map,
        scale=1.5,
    )
    integrated = dt.core.integrate_transition_probabilities(
        {"rna": base_transition},
        multiplicative_priors={"htan_atac": prior},
        prior_weights={"htan_atac": 1.0},
    )

    baseline_comp = dt.differential.compare_conditions(
        base_transition,
        adata.obs["cell_state"].to_numpy(),
        adata.obs["condition"].to_numpy(),
        "pre",
        "post",
        n_permutations=100,
    )
    integrated_comp = dt.differential.compare_conditions(
        integrated,
        adata.obs["cell_state"].to_numpy(),
        adata.obs["condition"].to_numpy(),
        "pre",
        "post",
        n_permutations=100,
    )
    baseline_tri = float(dt.TRI(baseline_comp, FORWARD, REVERSE))
    integrated_tri = float(dt.TRI(integrated_comp, FORWARD, REVERSE))
    baseline_forward_delta = float(baseline_comp[FORWARD]["delta"])
    baseline_reverse_delta = float(baseline_comp[REVERSE]["delta"])
    integrated_forward_delta = float(integrated_comp[FORWARD]["delta"])
    integrated_reverse_delta = float(integrated_comp[REVERSE]["delta"])

    supportive_states = [state for state, direction in delta_map.items() if direction > 0]
    suppressive_states = [state for state, direction in delta_map.items() if direction < 0]
    summary = {
        "n_cells": int(adata.n_obs),
        "n_patients": int(adata.obs["patient_id"].nunique()),
        "states": keep_states,
        "supportive_states": supportive_states,
        "suppressive_states": suppressive_states,
        "baseline_tri": baseline_tri,
        "integrated_tri": integrated_tri,
        "tri_shift": float(integrated_tri - baseline_tri),
        "baseline_forward_delta": baseline_forward_delta,
        "baseline_reverse_delta": baseline_reverse_delta,
        "integrated_forward_delta": integrated_forward_delta,
        "integrated_reverse_delta": integrated_reverse_delta,
        "baseline_mean_supportive_prob": float(base_transition[supportive_states].sum(axis=1).mean()),
        "integrated_mean_supportive_prob": float(integrated[supportive_states].sum(axis=1).mean()),
        "baseline_mean_suppressive_prob": float(base_transition[suppressive_states].sum(axis=1).mean()),
        "integrated_mean_suppressive_prob": float(integrated[suppressive_states].sum(axis=1).mean()),
        "baseline_mean_ccl4_prob": float(base_transition["CCL4+Macro"].mean()),
        "integrated_mean_ccl4_prob": float(integrated["CCL4+Macro"].mean()),
        "baseline_mean_il18_prob": float(base_transition["IL18+Macro"].mean()),
        "integrated_mean_il18_prob": float(integrated["IL18+Macro"].mean()),
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")

    edge_rows = []
    for label, comp in [("baseline", baseline_comp), ("integrated", integrated_comp)]:
        for (source, target), stats in comp.items():
            if source in keep_states and target in keep_states:
                edge_rows.append({"model": label, "source": source, "target": target, **stats})
    pd.DataFrame(edge_rows).to_csv(out_dir / "edge_comparison.csv", index=False)

    state_prob_df = pd.DataFrame(
        {
            "baseline_supportive_prob": base_transition[supportive_states].sum(axis=1),
            "integrated_supportive_prob": integrated[supportive_states].sum(axis=1),
            "baseline_suppressive_prob": base_transition[suppressive_states].sum(axis=1),
            "integrated_suppressive_prob": integrated[suppressive_states].sum(axis=1),
            "condition": adata.obs["condition"].to_numpy(),
            "patient_id": adata.obs["patient_id"].to_numpy(),
            "cell_state": adata.obs["cell_state"].to_numpy(),
            "atac_program_score": adata.obs["atac_program_score"].to_numpy(),
        }
    )
    state_prob_df.to_csv(out_dir / "cell_probability_shift.csv", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(10, 4.5))
    axes[0].bar(["Baseline", "ATAC prior"], [baseline_tri, integrated_tri], color=["#94a3b8", "#2f6f57"])
    axes[0].axhline(0, color="black", linewidth=1)
    axes[0].set_title("HTAN macrophage TRI")
    axes[0].set_ylabel("TRI (IL18+Macro -> CCL4+Macro)")

    supportive_means = [
        summary["baseline_mean_supportive_prob"],
        summary["integrated_mean_supportive_prob"],
    ]
    suppressive_means = [
        summary["baseline_mean_suppressive_prob"],
        summary["integrated_mean_suppressive_prob"],
    ]
    x = np.arange(2)
    width = 0.35
    axes[1].bar(x - width / 2, supportive_means, width=width, color="#2f6f57", label="Supportive states")
    axes[1].bar(x + width / 2, suppressive_means, width=width, color="#a33a3a", label="Suppressive states")
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(["Baseline", "ATAC prior"])
    axes[1].set_title("Mean transition mass")
    axes[1].set_ylabel("Probability")
    axes[1].legend(frameon=False)
    fig.tight_layout()
    fig.savefig(out_dir / "figure_htan_prior_effect.png", dpi=220)
    plt.close(fig)

    report = [
        "# HTAN ATAC Prior Effect",
        "",
        "This analysis maps donor-level macrophage ATAC program scores back onto the public HTAN macrophage RNA layer and compares RNA-only transition summaries against ATAC-prior-adjusted summaries.",
        "",
        f"- Baseline TRI: `{baseline_tri:.4f}`",
        f"- ATAC-prior TRI: `{integrated_tri:.4f}`",
        f"- TRI shift: `{summary['tri_shift']:.4f}`",
        f"- Baseline forward delta IL18+Macro->CCL4+Macro: `{baseline_forward_delta:.4f}`",
        f"- ATAC-prior forward delta IL18+Macro->CCL4+Macro: `{integrated_forward_delta:.4f}`",
        f"- Baseline reverse delta CCL4+Macro->IL18+Macro: `{baseline_reverse_delta:.4f}`",
        f"- ATAC-prior reverse delta CCL4+Macro->IL18+Macro: `{integrated_reverse_delta:.4f}`",
    ]
    (out_dir / "report.md").write_text("\n".join(report), encoding="utf-8")


if __name__ == "__main__":
    main()
