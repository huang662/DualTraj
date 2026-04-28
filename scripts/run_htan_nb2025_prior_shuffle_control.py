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

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import dualtraj as dt


FORWARD = ("IL18+Macro", "CCL4+Macro")
REVERSE = ("CCL4+Macro", "IL18+Macro")
KEEP_STATES = ["IL18+Macro", "CCL4+Macro", "HS3ST2+Macro", "VCAN+Macro", "F13A1+Macro"]


def _tri_from_prior(
    base_transition: pd.DataFrame,
    score_series: pd.Series,
    delta_map: dict[str, float],
    states: np.ndarray,
    conditions: np.ndarray,
) -> tuple[float, dict]:
    prior = dt.core.compute_directional_score_transition_probabilities(score_series, delta_map, scale=1.5)
    integrated = dt.core.integrate_transition_probabilities(
        {"rna": base_transition},
        multiplicative_priors={"htan_atac": prior},
        prior_weights={"htan_atac": 1.0},
    )
    comp = dt.differential.compare_conditions(
        integrated,
        states,
        conditions,
        "pre",
        "post",
        n_permutations=100,
    )
    tri = float(dt.TRI(comp, FORWARD, REVERSE))
    return tri, comp


def main() -> None:
    out_dir = PROJECT_ROOT / "outputs" / "htan_nb2025_prior_shuffle_control"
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

    keep = adata.obs["cell_state"].isin(KEEP_STATES).to_numpy() & adata.obs["Time_Point"].isin(["DX", "PTX"]).to_numpy()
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
        if row.cell_state in KEEP_STATES
    }

    baseline_comp = dt.differential.compare_conditions(
        base_transition,
        adata.obs["cell_state"].to_numpy(),
        adata.obs["condition"].to_numpy(),
        "pre",
        "post",
        n_permutations=100,
    )
    baseline_tri = float(dt.TRI(baseline_comp, FORWARD, REVERSE))
    true_tri, true_comp = _tri_from_prior(
        base_transition,
        adata.obs["atac_program_score"],
        delta_map,
        adata.obs["cell_state"].to_numpy(),
        adata.obs["condition"].to_numpy(),
    )

    unique_patient_scores = (
        adata.obs[["patient_id", "atac_program_score"]]
        .drop_duplicates()
        .sort_values("patient_id")
        .reset_index(drop=True)
    )
    rng = np.random.default_rng(20260429)
    shuffled_rows = []
    for shuffle_idx in range(200):
        permuted = unique_patient_scores.copy()
        permuted["atac_program_score"] = rng.permutation(permuted["atac_program_score"].to_numpy())
        score_map = permuted.set_index("patient_id")["atac_program_score"]
        shuffled_scores = adata.obs["patient_id"].map(score_map).astype(float)
        shuffled_tri, _ = _tri_from_prior(
            base_transition,
            shuffled_scores,
            delta_map,
            adata.obs["cell_state"].to_numpy(),
            adata.obs["condition"].to_numpy(),
        )
        shuffled_rows.append({"shuffle_idx": shuffle_idx, "tri": shuffled_tri, "tri_shift": float(shuffled_tri - baseline_tri)})

    shuffled_df = pd.DataFrame(shuffled_rows)
    shuffled_df.to_csv(out_dir / "shuffled_prior_tri.csv", index=False)

    true_shift = float(true_tri - baseline_tri)
    empirical_p = float((np.abs(shuffled_df["tri_shift"]) >= abs(true_shift)).mean())
    percentile = float((shuffled_df["tri_shift"] <= true_shift).mean())

    summary = {
        "baseline_tri": baseline_tri,
        "true_prior_tri": true_tri,
        "true_tri_shift": true_shift,
        "shuffle_mean_tri_shift": float(shuffled_df["tri_shift"].mean()),
        "shuffle_sd_tri_shift": float(shuffled_df["tri_shift"].std(ddof=1)),
        "shuffle_q025_tri_shift": float(shuffled_df["tri_shift"].quantile(0.025)),
        "shuffle_q975_tri_shift": float(shuffled_df["tri_shift"].quantile(0.975)),
        "empirical_two_sided_p": empirical_p,
        "true_shift_percentile": percentile,
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5))
    axes[0].hist(shuffled_df["tri_shift"], bins=24, color="#94a3b8", edgecolor="white")
    axes[0].axvline(true_shift, color="#b91c1c", linewidth=2, label="Observed ATAC prior shift")
    axes[0].set_title("Shuffled-prior null")
    axes[0].set_xlabel("TRI shift vs baseline")
    axes[0].set_ylabel("Count")
    axes[0].legend(frameon=False)

    axes[1].bar(["Baseline", "Observed prior"], [baseline_tri, true_tri], color=["#94a3b8", "#2f6f57"])
    axes[1].axhline(0, color="black", linewidth=1)
    axes[1].set_title("HTAN macrophage TRI")
    axes[1].set_ylabel("TRI")
    fig.tight_layout()
    fig.savefig(out_dir / "figure_shuffled_prior_control.png", dpi=220)
    plt.close(fig)

    report = [
        "# HTAN shuffled prior control",
        "",
        "This analysis tests whether the observed HTAN ATAC-prior TRI shift can be reproduced after shuffling donor-level ATAC program scores across patients while keeping the RNA-derived directional map fixed.",
        "",
        f"- Baseline TRI: `{baseline_tri:.4f}`",
        f"- Observed prior TRI: `{true_tri:.4f}`",
        f"- Observed TRI shift: `{true_shift:.4f}`",
        f"- Shuffled mean TRI shift: `{summary['shuffle_mean_tri_shift']:.4f}`",
        f"- Shuffled 95% interval: `{summary['shuffle_q025_tri_shift']:.4f}` to `{summary['shuffle_q975_tri_shift']:.4f}`",
        f"- Empirical two-sided P: `{empirical_p:.4f}`",
    ]
    (out_dir / "report.md").write_text("\n".join(report), encoding="utf-8")


if __name__ == "__main__":
    main()
