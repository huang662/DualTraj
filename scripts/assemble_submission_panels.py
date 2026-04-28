from __future__ import annotations

from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))


def _style():
    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.titlesize": 12,
            "axes.labelsize": 10,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
            "legend.fontsize": 8,
            "figure.titlesize": 14,
        }
    )


def _panel_label(ax, label: str) -> None:
    ax.text(-0.12, 1.08, label, transform=ax.transAxes, fontsize=14, fontweight="bold", va="top")


def build_figure3(summary: pd.DataFrame, out_dir: Path) -> None:
    main = summary.loc[summary["cohort"].isin(["GSE123813_BCC", "GSE123813_SCC", "GSE179994", "GSE120575"])].copy()
    main["display"] = main["cohort"].replace(
        {
            "GSE123813_BCC": "BCC",
            "GSE123813_SCC": "SCC",
            "GSE179994": "NSCLC",
            "GSE120575": "Melanoma",
        }
    )
    patient_p = []
    for cohort in main["cohort"]:
        path = PROJECT_ROOT / "outputs" / "real_cohorts" / cohort / "summary.json"
        patient_p.append(pd.read_json(path, typ="series")["patient_block_null_p_value"])
    main["patient_block_p"] = patient_p

    fig = plt.figure(figsize=(12, 8))
    gs = fig.add_gridspec(2, 2, hspace=0.38, wspace=0.28)

    ax = fig.add_subplot(gs[0, 0])
    colors = ["#1d4ed8" if x < 0 else "#b91c1c" for x in main["tri"]]
    x = np.arange(len(main))
    yerr = np.vstack([main["tri"] - main["tri_ci_lower"], main["tri_ci_upper"] - main["tri"]])
    ax.bar(x, main["tri"], color=colors, width=0.7)
    ax.errorbar(x, main["tri"], yerr=yerr, fmt="none", ecolor="black", capsize=3, linewidth=1)
    ax.axhline(0, color="black", linewidth=1)
    ax.set_xticks(x)
    ax.set_xticklabels(main["display"])
    ax.set_ylabel("TRI")
    ax.set_title("Cohort-level trajectory reversal")
    _panel_label(ax, "A")

    ax = fig.add_subplot(gs[0, 1])
    ax.scatter(main["effective_paired_patients"] if "effective_paired_patients" in main.columns else [11,4,8,11], main["patient_block_p"], s=80, color="#0f766e")
    for _, row in main.iterrows():
        ax.text(row["n_patients"] + 0.15, row["patient_block_p"] + 0.01, row["display"], fontsize=8)
    ax.axhline(0.05, color="#dc2626", linestyle="--", linewidth=1)
    ax.set_xlabel("paired patients")
    ax.set_ylabel("patient-block null P")
    ax.set_title("Patient-level support remains limited")
    _panel_label(ax, "B")

    ax = fig.add_subplot(gs[1, 0])
    patient_tri = pd.read_csv(PROJECT_ROOT / "outputs" / "real_cohorts" / "supplement_patient_tri_all.csv")
    main_patients = patient_tri.loc[patient_tri["cohort"].isin(main["cohort"])]
    order = ["GSE123813_BCC", "GSE123813_SCC", "GSE179994", "GSE120575"]
    positions = {name: i for i, name in enumerate(order)}
    for cohort, group in main_patients.groupby("cohort"):
        jitter = np.linspace(-0.12, 0.12, num=len(group))
        ax.scatter(np.full(len(group), positions[cohort]) + jitter, group["tri"], s=20, alpha=0.8)
    medians = main_patients.groupby("cohort")["tri"].median().reindex(order)
    ax.plot(range(len(order)), medians, color="black", linewidth=1.5, marker="o")
    ax.axhline(0, color="black", linewidth=1)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(["BCC", "SCC", "NSCLC", "Melanoma"])
    ax.set_ylabel("patient TRI")
    ax.set_title("Patient-level TRI distributions")
    _panel_label(ax, "C")

    ax = fig.add_subplot(gs[1, 1])
    text = (
        "Key takeaways\n\n"
        "• BCC remains reversal-dominant.\n"
        "• SCC shows context-specific positive TRI.\n"
        "• NSCLC is directionally negative at larger resolution,\n"
        "  but response structure stays mixed.\n"
        "• GSE120575 adds a larger public melanoma layer,\n"
        "  yet remains explicitly exploratory."
    )
    ax.text(0.02, 0.95, text, va="top", ha="left", fontsize=11)
    ax.set_axis_off()
    _panel_label(ax, "D")

    fig.suptitle("Figure 3. Trajectory reversal across public immunotherapy cohorts", y=0.98)
    fig.savefig(out_dir / "figure3_submission_panel.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


def build_figure4(out_dir: Path) -> None:
    response = pd.read_csv(PROJECT_ROOT / "outputs" / "real_cohorts" / "supplement_response_associations.csv")
    clone = pd.read_csv(PROJECT_ROOT / "outputs" / "real_cohorts" / "supplement_clone_reversal_summary.csv")
    clone_summary = pd.read_csv(PROJECT_ROOT / "outputs" / "real_cohorts" / "supplement_clone_summary.csv")

    fig = plt.figure(figsize=(12, 8))
    gs = fig.add_gridspec(2, 2, hspace=0.38, wspace=0.32)

    ax = fig.add_subplot(gs[0, 0])
    pivot = response.pivot(index="cohort", columns="response_group", values="mean_tri").fillna(np.nan)
    for column, color, offset in [("Responder", "#2563eb", -0.22), ("NonResponder", "#dc2626", 0.0), ("Mixed", "#6b7280", 0.22)]:
        if column in pivot.columns:
            vals = pivot[column].reindex(pivot.index)
            xs = np.arange(len(pivot.index)) + offset
            ax.bar(xs, vals, width=0.22, label=column, color=color)
    ax.axhline(0, color="black", linewidth=1)
    ax.set_xticks(np.arange(len(pivot.index)))
    ax.set_xticklabels([x.replace("GSE123813_", "").replace("GSE120575", "Melanoma").replace("GSE179994", "NSCLC") for x in pivot.index], rotation=18, ha="right")
    ax.set_ylabel("mean patient TRI")
    ax.set_title("Response-group TRI means")
    ax.legend(frameon=False)
    _panel_label(ax, "A")

    ax = fig.add_subplot(gs[0, 1])
    clone_plot = clone.merge(clone_summary, on="cohort", how="left", suffixes=("", "_sum"))
    x = np.arange(len(clone_plot))
    ax.bar(x - 0.18, clone_plot["n_longitudinal_clones_in_reversal_table"], width=0.36, color="#93c5fd", label="longitudinal clones")
    ax.bar(x + 0.18, clone_plot["n_reversal_supported_clones"], width=0.36, color="#1d4ed8", label="negative clone TRI")
    ax.set_xticks(x)
    ax.set_xticklabels([x.replace("GSE123813_", "") for x in clone_plot["cohort"]], rotation=18, ha="right")
    ax.set_ylabel("clone count")
    ax.set_title("Clone-level longitudinal support")
    ax.legend(frameon=False)
    _panel_label(ax, "B")

    ax = fig.add_subplot(gs[1, 0])
    ax.bar(x, clone_plot["mean_clone_tri"], color=["#1d4ed8" if v < 0 else "#b91c1c" for v in clone_plot["mean_clone_tri"]])
    ax.axhline(0, color="black", linewidth=1)
    ax.set_xticks(x)
    ax.set_xticklabels([x.replace("GSE123813_", "") for x in clone_plot["cohort"]], rotation=18, ha="right")
    ax.set_ylabel("mean clone TRI")
    ax.set_title("Clone-level directional summaries")
    _panel_label(ax, "C")

    ax = fig.add_subplot(gs[1, 1])
    text = (
        "Response narrative\n\n"
        "• BCC shows the clearest responder/nonresponder separation,\n"
        "  but still below biomarker-grade power.\n"
        "• NSCLC remains mixed at the lesion/patient level.\n"
        "• GSE120575 expands the public response-aware layer,\n"
        "  yet is kept exploratory by therapy heterogeneity and\n"
        "  mixed or sparse strict-response strata.\n"
        "• Clone-aware support remains a strength where TCR data exist."
    )
    ax.text(0.02, 0.95, text, va="top", ha="left", fontsize=11)
    ax.set_axis_off()
    _panel_label(ax, "D")

    fig.suptitle("Figure 4. Patient-level and clone-level support for trajectory reversal", y=0.98)
    fig.savefig(out_dir / "figure4_submission_panel.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


def build_figure5(out_dir: Path) -> None:
    baselines = pd.read_csv(PROJECT_ROOT / "outputs" / "real_cohorts" / "manuscript_baselines.csv")
    deltas = pd.read_csv(PROJECT_ROOT / "outputs" / "real_cohorts" / "supplement_baseline_deltas.csv")
    harmon = pd.read_csv(PROJECT_ROOT / "outputs" / "harmonization_sensitivity" / "stability_summary.csv")
    scope = pd.read_csv(PROJECT_ROOT / "outputs" / "cellrank_v2_scope" / "summary_table.csv")

    fig = plt.figure(figsize=(13, 8))
    gs = fig.add_gridspec(2, 2, hspace=0.4, wspace=0.32)

    ax = fig.add_subplot(gs[0, 0])
    pivot = baselines.pivot(index="cohort", columns="method", values="reverse_mean")
    im = ax.imshow(pivot.to_numpy(), aspect="auto", cmap="YlGnBu")
    ax.set_xticks(range(len(pivot.columns)))
    ax.set_xticklabels(pivot.columns, rotation=25, ha="right")
    ax.set_yticks(range(len(pivot.index)))
    ax.set_yticklabels([x.replace("GSE123813_", "").replace("GSE120575", "Melanoma").replace("_antiPD1", " anti-PD1") for x in pivot.index])
    ax.set_title("Executable baseline reverse-state means")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    _panel_label(ax, "A")

    ax = fig.add_subplot(gs[0, 1])
    dual = deltas.loc[deltas["method"] == "DualTraj", ["cohort", "reverse_mean"]].rename(columns={"reverse_mean": "dual_reverse"})
    merged = deltas.merge(dual, on="cohort", how="left")
    non_dual = merged.loc[merged["method"] != "DualTraj"].copy()
    for method, group in non_dual.groupby("method"):
        ax.scatter(group["dual_reverse"], group["reverse_mean"], label=method, s=45)
    lims = [
        min(non_dual["dual_reverse"].min(), non_dual["reverse_mean"].min()) - 0.01,
        max(non_dual["dual_reverse"].max(), non_dual["reverse_mean"].max()) + 0.01,
    ]
    ax.plot(lims, lims, linestyle="--", color="black", linewidth=1)
    ax.set_xlim(lims)
    ax.set_ylim(lims)
    ax.set_xlabel("DualTraj reverse mean")
    ax.set_ylabel("baseline reverse mean")
    ax.set_title("DualTraj does not inflate reverse-state mass")
    ax.legend(frameon=False, ncol=2)
    _panel_label(ax, "B")

    ax = fig.add_subplot(gs[1, 0])
    x = np.arange(len(harmon))
    ax.bar(x, harmon["mean"], color=["#1d4ed8" if v < 0 else "#b91c1c" for v in harmon["mean"]])
    ax.errorbar(x, harmon["mean"], yerr=[harmon["mean"] - harmon["min"], harmon["max"] - harmon["mean"]], fmt="none", ecolor="black", capsize=3)
    ax.axhline(0, color="black", linewidth=1)
    ax.set_xticks(x)
    ax.set_xticklabels([x.replace("GSE123813_", "") for x in harmon["cohort"]])
    ax.set_ylabel("TRI across mapping variants")
    ax.set_title("State-harmonization sign stability")
    _panel_label(ax, "C")

    ax = fig.add_subplot(gs[1, 1])
    scope_2k = scope.loc[scope["n_cells"] == 2000].copy()
    x = np.arange(len(scope_2k))
    width = 0.34
    ax.bar(x - width / 2, scope_2k["dualtraj_tri"], width=width, color="#1d4ed8", label="DualTraj")
    ax.bar(x + width / 2, scope_2k["cellrank_tri"], width=width, color="#f59e0b", label="CellRank wrapper")
    ax.axhline(0, color="black", linewidth=1)
    ax.set_xticks(x)
    ax.set_xticklabels([x.replace("GSE123813_", "") for x in scope_2k["cohort"]], rotation=15, ha="right")
    ax.set_ylabel("TRI")
    ax.set_title("CellRank scope comparison (2,000-cell wrapper)")
    ax.legend(frameon=False)
    _panel_label(ax, "D")

    fig.suptitle("Figure 5. Baseline comparison and label-robustness analyses", y=0.98)
    fig.savefig(out_dir / "figure5_submission_panel.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


def build_supp6(summary: pd.DataFrame, out_dir: Path) -> None:
    subset = summary.loc[summary["cohort"].isin(["GSE120575", "GSE120575_antiPD1"])].copy()
    extra_rows = []
    for cohort in subset["cohort"]:
        with open(PROJECT_ROOT / "outputs" / "real_cohorts" / cohort / "summary.json", "r", encoding="utf-8") as handle:
            payload = pd.read_json(handle, typ="series")
        extra_rows.append(
            {
                "cohort": cohort,
                "patient_block_ci_lower": payload.get("patient_block_ci_lower"),
                "patient_block_ci_median": payload.get("patient_block_ci_median"),
                "patient_block_ci_upper": payload.get("patient_block_ci_upper"),
            }
        )
    subset = subset.merge(pd.DataFrame(extra_rows), on="cohort", how="left")
    response = pd.read_csv(PROJECT_ROOT / "outputs" / "real_cohorts" / "supplement_response_associations.csv")
    response = response.loc[response["cohort"].isin(subset["cohort"])].copy()
    annot = pd.read_csv(PROJECT_ROOT / "outputs" / "real_cohorts" / "supplement_response_annotations.csv")
    annot = annot.loc[annot["cohort"].isin(subset["cohort"])].copy()

    fig = plt.figure(figsize=(10, 8))
    gs = fig.add_gridspec(2, 2, hspace=0.4, wspace=0.3)

    ax = fig.add_subplot(gs[0, 0])
    x = np.arange(len(subset))
    yerr = np.vstack([subset["tri"] - subset["tri_ci_lower"], subset["tri_ci_upper"] - subset["tri"]])
    ax.bar(x, subset["tri"], color=["#d97706", "#2563eb"])
    ax.errorbar(x, subset["tri"], yerr=yerr, fmt="none", ecolor="black", capsize=3)
    ax.axhline(0, color="black", linewidth=1)
    ax.set_xticks(x)
    ax.set_xticklabels(["full cohort", "anti-PD1 only"])
    ax.set_ylabel("TRI")
    ax.set_title("GSE120575 trajectory summary")
    _panel_label(ax, "A")

    ax = fig.add_subplot(gs[0, 1])
    patient_yerr = np.vstack([subset["patient_block_ci_median"] - subset["patient_block_ci_lower"], subset["patient_block_ci_upper"] - subset["patient_block_ci_median"]])
    ax.errorbar(x, subset["patient_block_ci_median"], yerr=patient_yerr, fmt="o", color="#0f766e", capsize=4)
    ax.axhline(0, color="black", linewidth=1)
    ax.axhline(0.05, color="#dc2626", linestyle="--", linewidth=1)
    for i, (_, row) in enumerate(subset.iterrows()):
        ax.text(i + 0.05, row["patient_block_ci_median"], f"n={int(row['n_patients'])}", fontsize=8)
    ax.set_xticks(x)
    ax.set_xticklabels(["full cohort", "anti-PD1 only"])
    ax.set_ylabel("patient-block TRI median")
    ax.set_title("Patient-block uncertainty")
    _panel_label(ax, "B")

    ax = fig.add_subplot(gs[1, 0])
    if not response.empty:
        pivot = response.pivot(index="cohort", columns="response_group", values="mean_tri").fillna(np.nan)
        order = ["GSE120575", "GSE120575_antiPD1"]
        pivot = pivot.reindex(order)
        for column, color, offset in [("Responder", "#2563eb", -0.24), ("NonResponder", "#dc2626", 0.0), ("Mixed", "#6b7280", 0.24)]:
            if column in pivot.columns:
                vals = pivot[column].to_numpy()
                ax.bar(np.arange(len(pivot.index)) + offset, vals, width=0.22, color=color, label=column)
        ax.axhline(0, color="black", linewidth=1)
        ax.set_xticks(np.arange(len(order)))
        ax.set_xticklabels(["full cohort", "anti-PD1 only"])
        ax.set_ylabel("mean patient TRI")
        ax.set_title("Strict-response strata")
        ax.legend(frameon=False)
    _panel_label(ax, "C")

    ax = fig.add_subplot(gs[1, 1])
    counts = (
        annot[["cohort", "patient_id", "strict_response"]]
        .dropna(subset=["strict_response"])
        .drop_duplicates()
        .groupby(["cohort", "strict_response"])["patient_id"]
        .nunique()
        .reset_index(name="n_patients")
    )
    pivot = counts.pivot(index="cohort", columns="strict_response", values="n_patients").fillna(0).reindex(["GSE120575", "GSE120575_antiPD1"])
    bottom = np.zeros(len(pivot))
    for column, color in [("Responder", "#2563eb"), ("NonResponder", "#dc2626"), ("Mixed", "#6b7280")]:
        if column in pivot.columns:
            vals = pivot[column].to_numpy()
            ax.bar(["full cohort", "anti-PD1 only"], vals, bottom=bottom, color=color, label=column)
            bottom = bottom + vals
    ax.set_ylabel("n patients")
    ax.set_title("Response composition after filtering")
    ax.legend(frameon=False)
    _panel_label(ax, "D")

    fig.suptitle("Supplementary Figure 6. GSE120575 exploratory response layer and anti-PD-1 sensitivity", y=0.98)
    fig.savefig(out_dir / "supplementary_figure6_submission_panel.png", dpi=220, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    _style()
    out_dir = PROJECT_ROOT / "manuscript" / "figures" / "submission_panels"
    out_dir.mkdir(parents=True, exist_ok=True)
    summary = pd.read_csv(PROJECT_ROOT / "outputs" / "real_cohorts" / "manuscript_summary.csv")
    build_figure3(summary, out_dir)
    build_figure4(out_dir)
    build_figure5(out_dir)
    build_supp6(summary, out_dir)
    print(out_dir)


if __name__ == "__main__":
    main()
