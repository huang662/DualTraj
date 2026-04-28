from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from scipy.stats import pearsonr, spearmanr


def main() -> None:
    root = Path(r"D:\文档分析\轨迹分析")
    output_dir = root / "outputs" / "htan_nb2025_crossmodality"
    output_dir.mkdir(parents=True, exist_ok=True)

    atac_scores = pd.read_csv(root / "outputs" / "htan_nb2025_atac_regulatory" / "patient_atac_scores_all.csv")
    rna_scores = pd.read_csv(root / "outputs" / "htan_nb2025_anchor" / "patient_scores_wide.csv")

    rna_scores["rna_macrophage_shift_score"] = (
        (rna_scores["CCL4+Macro_fraction_PTX"] - rna_scores["CCL4+Macro_fraction_DX"])
        - (rna_scores["IL18+Macro_fraction_PTX"] - rna_scores["IL18+Macro_fraction_DX"])
    )
    rna_scores["rna_supportive_shift_score"] = (
        (rna_scores["CCL4+Macro_fraction_PTX"] - rna_scores["CCL4+Macro_fraction_DX"])
        + (rna_scores["HS3ST2+Macro_fraction_PTX"] - rna_scores["HS3ST2+Macro_fraction_DX"])
        + (rna_scores["VCAN+Macro_fraction_PTX"] - rna_scores["VCAN+Macro_fraction_DX"])
        - (rna_scores["IL18+Macro_fraction_PTX"] - rna_scores["IL18+Macro_fraction_DX"])
    )

    macrophage_atac = atac_scores[atac_scores["cell_type"] == "Macrophage"].copy()
    merged = macrophage_atac.merge(
        rna_scores,
        left_on="Patient_No",
        right_on="donor_id",
        how="inner",
    )
    merged.to_csv(output_dir / "macrophage_atac_rna_patient_merge.csv", index=False)

    pearson = pearsonr(merged["atac_program_score"], merged["rna_macrophage_shift_score"])
    spearman = spearmanr(merged["atac_program_score"], merged["rna_macrophage_shift_score"])
    pearson_supportive = pearsonr(merged["atac_program_score"], merged["rna_supportive_shift_score"])
    spearman_supportive = spearmanr(merged["atac_program_score"], merged["rna_supportive_shift_score"])

    summary = {
        "n_overlapping_patients": int(len(merged)),
        "pearson_r_macrophage_shift": float(pearson.statistic),
        "pearson_p_macrophage_shift": float(pearson.pvalue),
        "spearman_r_macrophage_shift": float(spearman.statistic),
        "spearman_p_macrophage_shift": float(spearman.pvalue),
        "pearson_r_supportive_shift": float(pearson_supportive.statistic),
        "pearson_p_supportive_shift": float(pearson_supportive.pvalue),
        "spearman_r_supportive_shift": float(spearman_supportive.statistic),
        "spearman_p_supportive_shift": float(spearman_supportive.pvalue),
    }
    (output_dir / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    fig, ax = plt.subplots(figsize=(6.5, 5.2))
    ax.scatter(merged["atac_program_score"], merged["rna_macrophage_shift_score"], color="#2f6f57", s=55)
    for _, row in merged.iterrows():
        ax.text(row["atac_program_score"], row["rna_macrophage_shift_score"], row["Patient_No"], fontsize=8, alpha=0.8)
    ax.set_xlabel("Macrophage ATAC program score")
    ax.set_ylabel("RNA macrophage shift score")
    ax.set_title("HTAN cross-modality macrophage remodeling")
    ax.text(
        0.03,
        0.97,
        f"Pearson r = {summary['pearson_r_macrophage_shift']:.2f}\nSpearman r = {summary['spearman_r_macrophage_shift']:.2f}",
        transform=ax.transAxes,
        va="top",
        ha="left",
        fontsize=9,
        bbox={"facecolor": "white", "alpha": 0.7, "edgecolor": "none"},
    )
    fig.tight_layout()
    fig.savefig(output_dir / "figure_macrophage_atac_rna_correlation.png", dpi=220)
    plt.close(fig)

    peak_tables = []
    for cell_type, filename in [("Macrophage", "macrophage_peak_shifts.csv"), ("T_Cell", "t_cell_peak_shifts.csv")]:
        peaks = pd.read_csv(root / "outputs" / "htan_nb2025_atac_regulatory" / filename)
        top = pd.concat([peaks.head(8), peaks.tail(8)]).copy()
        top["cell_type"] = cell_type
        peak_tables.append(top)
    top_peaks = pd.concat(peak_tables, ignore_index=True)
    top_peaks.to_csv(output_dir / "top_peak_examples.csv", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(11, 5), sharex=False)
    for ax, (cell_type, filename) in zip(axes, [("Macrophage", "macrophage_peak_shifts.csv"), ("T_Cell", "t_cell_peak_shifts.csv")]):
        peaks = pd.read_csv(root / "outputs" / "htan_nb2025_atac_regulatory" / filename)
        plot_df = pd.concat([peaks.head(6), peaks.tail(6)]).copy()
        plot_df = plot_df.sort_values("mean_delta")
        colors = ["#a33a3a" if value < 0 else "#2f6f57" for value in plot_df["mean_delta"]]
        ax.barh(plot_df["peak"], plot_df["mean_delta"], color=colors)
        ax.set_title(cell_type)
        ax.set_xlabel("Mean PTX - DX logCPM")
    fig.tight_layout()
    fig.savefig(output_dir / "figure_top_peak_shifts.png", dpi=220)
    plt.close(fig)

    lines = [
        "# HTAN NB2025 cross-modality summary",
        "",
        f"- Overlapping macrophage RNA/ATAC patients: `{summary['n_overlapping_patients']}`",
        f"- Pearson correlation with RNA macrophage shift score: `{summary['pearson_r_macrophage_shift']:.3f}` (`P = {summary['pearson_p_macrophage_shift']:.3g}`)",
        f"- Spearman correlation with RNA macrophage shift score: `{summary['spearman_r_macrophage_shift']:.3f}` (`P = {summary['spearman_p_macrophage_shift']:.3g}`)",
        f"- Pearson correlation with supportive RNA shift score: `{summary['pearson_r_supportive_shift']:.3f}` (`P = {summary['pearson_p_supportive_shift']:.3g}`)",
        f"- Spearman correlation with supportive RNA shift score: `{summary['spearman_r_supportive_shift']:.3f}` (`P = {summary['spearman_p_supportive_shift']:.3g}`)",
    ]
    (output_dir / "report.md").write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
