from __future__ import annotations

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def _short_term(term: str, width: int = 36) -> str:
    term = str(term)
    return term if len(term) <= width else term[: width - 3] + "..."


def main() -> None:
    root = Path(r"D:\文档分析\轨迹分析")
    out_dir = root / "outputs" / "htan_main_figure"
    out_dir.mkdir(parents=True, exist_ok=True)

    state_delta = pd.read_csv(root / "outputs" / "htan_nb2025_anchor" / "state_delta_summary.csv").sort_values("mean_delta_fraction")
    level4_summary = pd.read_csv(root / "outputs" / "htan_nb2025_level4" / "level4_summary.csv")
    atac_summary = pd.read_csv(root / "outputs" / "htan_nb2025_atac_regulatory" / "summary_table.csv")
    cross = pd.read_csv(root / "outputs" / "htan_nb2025_crossmodality" / "macrophage_atac_rna_patient_merge.csv")
    hallmark = pd.read_csv(root / "outputs" / "htan_nb2025_gene_sets" / "hallmark_top_terms.csv")
    tf_terms = pd.read_csv(root / "outputs" / "htan_nb2025_tf_activity" / "top_tf_terms.csv")
    patient_scores = pd.read_csv(root / "outputs" / "htan_nb2025_atac_regulatory" / "patient_atac_scores_all.csv")
    motif_summary_path = root / "outputs" / "htan_nb2025_motif_deviation" / "summary_table.csv"
    motif_mac_path = root / "outputs" / "htan_nb2025_motif_deviation" / "macrophage_motif_shifts.csv"
    motif_t_path = root / "outputs" / "htan_nb2025_motif_deviation" / "t_cell_motif_shifts.csv"
    motif_available = motif_summary_path.exists() and motif_mac_path.exists() and motif_t_path.exists()

    fig = plt.figure(figsize=(15, 11), constrained_layout=True)
    gs = fig.add_gridspec(3, 2, height_ratios=[1.0, 1.0, 1.1], hspace=0.28, wspace=0.18)

    ax1 = fig.add_subplot(gs[0, 0])
    colors = ["#a33a3a" if x < 0 else "#2f6f57" for x in state_delta["mean_delta_fraction"]]
    ax1.barh(state_delta["cell_state"], state_delta["mean_delta_fraction"], color=colors)
    ax1.set_title("A. RNA macrophage state shifts")
    ax1.set_xlabel("Mean PTX - DX fraction")

    ax2 = fig.add_subplot(gs[0, 1])
    plot2 = level4_summary.sort_values("matched_dx_ptx_patients")
    ax2.barh(plot2["object_name"], plot2["matched_dx_ptx_patients"], color="#2563eb", label="Paired DX/PTX patients")
    ax2.barh(plot2["object_name"], plot2["matched_biospecimens"], color="#bfdbfe", label="Matched biospecimens")
    ax2.set_title("B. Integrated HTAN scATAC coverage")
    ax2.set_xlabel("Count")
    ax2.legend(frameon=False, fontsize=8)

    ax3 = fig.add_subplot(gs[1, 0])
    plot3 = atac_summary.copy()
    x = np.arange(len(plot3))
    width = 0.35
    ax3.bar(x - width / 2, plot3["n_nominal_p_lt_0_05"], width=width, color="#2f6f57", label="Nominal P < 0.05 peaks")
    ax3.bar(x + width / 2, plot3["n_paired_patients"], width=width, color="#94a3b8", label="Paired patients")
    ax3.set_xticks(x)
    ax3.set_xticklabels(plot3["cell_type"])
    ax3.set_title("C. ATAC remodeling burden")
    ax3.set_ylabel("Count")
    ax3.legend(frameon=False, fontsize=8)
    for idx, row in plot3.iterrows():
        ax3.text(idx - width / 2, row["n_nominal_p_lt_0_05"] + 8, f"{int(row['n_nominal_p_lt_0_05'])}", ha="center", fontsize=8)

    ax4 = fig.add_subplot(gs[1, 1])
    ax4.scatter(cross["atac_program_score"], cross["rna_macrophage_shift_score"], color="#2f6f57", s=45)
    for _, row in cross.iterrows():
        ax4.text(row["atac_program_score"], row["rna_macrophage_shift_score"], row["Patient_No"], fontsize=7, alpha=0.8)
    coeff = np.polyfit(cross["atac_program_score"], cross["rna_macrophage_shift_score"], 1)
    xs = np.linspace(cross["atac_program_score"].min(), cross["atac_program_score"].max(), 100)
    ax4.plot(xs, coeff[0] * xs + coeff[1], color="#1f2937", linewidth=1.5)
    ax4.set_title("D. Cross-modality patient concordance")
    ax4.set_xlabel("Macrophage ATAC program score")
    ax4.set_ylabel("RNA macrophage shift score")

    ax5 = fig.add_subplot(gs[2, 0])
    if motif_available:
        mac = pd.read_csv(motif_mac_path)
        tcell = pd.read_csv(motif_t_path)
        motif_rows = []
        for label, frame in [("Macrophage", mac), ("T_Cell", tcell)]:
            top_up = frame.head(3).copy()
            top_up["direction"] = "PTX_up"
            top_down = frame.tail(3).copy()
            top_down["direction"] = "DX_up"
            keep = pd.concat([top_up, top_down], ignore_index=True)
            keep["cell_type"] = label
            motif_rows.append(keep)
        plot5 = pd.concat(motif_rows, ignore_index=True)
        plot5["label"] = plot5["cell_type"] + " " + plot5["direction"] + " | " + plot5["motif"].map(_short_term)
        plot5["score"] = plot5["mean_delta"].abs()
        plot5 = plot5.sort_values("score")
        colors5 = ["#2f6f57" if "PTX_up" in lbl else "#a33a3a" for lbl in plot5["label"]]
        ax5.barh(plot5["label"], plot5["score"], color=colors5)
        ax5.set_title("E. Direct chromVAR motif deviations")
        ax5.set_xlabel("|Mean PTX - DX deviation|")
    else:
        top_terms = (
            tf_terms[tf_terms["library"].isin(["ChEA_2022", "TRRUST_Transcription_Factors_2019"])]
            .sort_values(["cell_type", "direction", "adjusted_p_value"])
            .groupby(["cell_type", "direction"], as_index=False)
            .head(2)
            .copy()
        )
        top_terms["label"] = top_terms["cell_type"] + " " + top_terms["direction"] + " | " + top_terms["term"].map(_short_term)
        top_terms["score"] = -np.log10(top_terms["adjusted_p_value"].clip(lower=1e-12))
        plot5 = top_terms.sort_values("score")
        colors5 = ["#2f6f57" if "PTX_up" in lbl else "#a33a3a" for lbl in plot5["label"]]
        ax5.barh(plot5["label"], plot5["score"], color=colors5)
        ax5.set_title("E. TF-regulator enrichment from peak-linked genes")
        ax5.set_xlabel("-log10 adjusted P")

    ax6 = fig.add_subplot(gs[2, 1])
    pivot = patient_scores.pivot(index="Patient_No", columns="cell_type", values="atac_program_score").sort_index()
    im = ax6.imshow(pivot.to_numpy(), aspect="auto", cmap="YlGnBu")
    ax6.set_xticks(np.arange(pivot.shape[1]))
    ax6.set_xticklabels(pivot.columns)
    ax6.set_yticks(np.arange(pivot.shape[0]))
    ax6.set_yticklabels(pivot.index, fontsize=8)
    ax6.set_title("F. Patient-level ATAC program scores")
    cbar = fig.colorbar(im, ax=ax6, fraction=0.046, pad=0.04)
    cbar.set_label("Program score")

    fig.suptitle("HTAN clinical longitudinal multimodal validation", fontsize=16, y=0.98)
    fig.savefig(out_dir / "figure_htan_main_panel.png", dpi=240)
    plt.close(fig)

    summary = {
        "panels": [
            "RNA macrophage state shifts",
            "Integrated HTAN scATAC coverage",
            "ATAC remodeling burden",
            "Cross-modality patient concordance",
            "Direct motif-deviation or TF-regulator interpretation",
            "Patient-level ATAC program scores",
        ],
        "panel_e_mode": "motif_deviation" if motif_available else "tf_regulator_proxy",
        "n_patients_in_heatmap": int(pivot.shape[0]),
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    (out_dir / "report.md").write_text(
        "\n".join(
            [
                "# HTAN main figure panel",
                "",
                "- Panel A: paired RNA macrophage state shifts",
                "- Panel B: downloaded integrated scATAC object coverage",
                "- Panel C: paired ATAC remodeling burden by cell type",
                "- Panel D: RNA-ATAC patient-level concordance",
                f"- Panel E: {'direct chromVAR motif deviations' if motif_available else 'TF-regulator enrichment from top annotated peaks'}",
                "- Panel F: patient-level ATAC program-score heatmap",
            ]
        ),
        encoding="utf-8",
    )


if __name__ == "__main__":
    main()
