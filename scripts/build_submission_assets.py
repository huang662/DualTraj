from __future__ import annotations

import shutil
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[1]
FIG_ROOT = PROJECT_ROOT / "manuscript" / "投稿图"
PNG_DIR = FIG_ROOT / "PNG文件夹"
PDF_DIR = FIG_ROOT / "PDF文件夹"
SUPP_DIR = PROJECT_ROOT / "补充表格"

CM = 1 / 2.54
FIGSIZE = (6 * CM, 6 * CM)


def _style() -> None:
    plt.rcParams.update(
        {
            "font.family": "Arial",
            "font.size": 12,
            "axes.titlesize": 12,
            "axes.labelsize": 12,
            "xtick.labelsize": 10,
            "ytick.labelsize": 10,
            "legend.fontsize": 9,
            "pdf.fonttype": 42,
            "ps.fonttype": 42,
        }
    )


def _ensure_dirs() -> None:
    for path in [PNG_DIR, PDF_DIR, SUPP_DIR]:
        path.mkdir(parents=True, exist_ok=True)


def _panel(ax, label: str) -> None:
    ax.text(-0.18, 1.08, label, transform=ax.transAxes, fontweight="bold", fontsize=12, va="top")


def _save(fig: plt.Figure, name: str) -> None:
    fig.savefig(PNG_DIR / f"{name}.png", dpi=300, bbox_inches="tight")
    fig.savefig(PDF_DIR / f"{name}.pdf", bbox_inches="tight")
    plt.close(fig)


def fig1_overview() -> None:
    fig, ax = plt.subplots(figsize=FIGSIZE)
    ax.set_axis_off()
    boxes = [
        (0.08, 0.78, 0.84, 0.12, "Input\nscRNA / scATAC / protein / metadata"),
        (0.08, 0.58, 0.84, 0.12, "Latent representation + state harmonization"),
        (0.08, 0.38, 0.84, 0.12, "Bidirectional transition graph"),
        (0.08, 0.18, 0.84, 0.12, "TRI + patient / clone / multimodal reports"),
    ]
    colors = ["#dbeafe", "#dcfce7", "#fee2e2", "#fef3c7"]
    for (x, y, w, h, text), color in zip(boxes, colors):
        ax.add_patch(plt.Rectangle((x, y), w, h, facecolor=color, edgecolor="#334155", linewidth=1.1))
        ax.text(x + w / 2, y + h / 2, text, ha="center", va="center")
    for y0, y1 in [(0.70, 0.58), (0.50, 0.38), (0.30, 0.18)]:
        ax.annotate("", xy=(0.5, y1 + 0.12), xytext=(0.5, y0), arrowprops=dict(arrowstyle="->", lw=1.2, color="#0f172a"))
    ax.set_title("Figure 1", loc="left", pad=6)
    _save(fig, "Figure1")


def fig2_simulation() -> None:
    scenario = pd.read_csv(PROJECT_ROOT / "outputs" / "simulation_validation" / "scenario_runs.csv")
    null_df = pd.read_csv(PROJECT_ROOT / "outputs" / "simulation_validation" / "null_distribution.csv")
    effect = pd.read_csv(PROJECT_ROOT / "outputs" / "simulation_validation" / "effect_size_curve.csv")
    bench = pd.read_csv(PROJECT_ROOT / "outputs" / "simulation_validation" / "fair_benchmark.csv")

    fig, axes = plt.subplots(2, 2, figsize=FIGSIZE)
    order = ["monotonic", "symmetric", "reversal", "acceleration"]
    tri_means = scenario.groupby("scenario")["tri"].mean().reindex(order)
    axes[0, 0].bar(range(len(order)), tri_means, color=["#94a3b8", "#94a3b8", "#2563eb", "#b91c1c"])
    axes[0, 0].axhline(0, color="black", lw=1)
    axes[0, 0].set_xticks(range(len(order)))
    axes[0, 0].set_xticklabels(["Mono", "Sym", "Rev", "Acc"], rotation=20)
    axes[0, 0].set_title("TRI by scenario")
    _panel(axes[0, 0], "A")

    axes[0, 1].hist(null_df["tri"], bins=16, color="#cbd5e1", edgecolor="white")
    axes[0, 1].axvline(0, color="black", lw=1)
    axes[0, 1].set_title("Null TRI")
    _panel(axes[0, 1], "B")

    effect_mean = effect.groupby("effect_scale", as_index=False)["tri"].mean()
    axes[1, 0].plot(effect_mean["effect_scale"], effect_mean["tri"], marker="o", color="#2563eb")
    axes[1, 0].axhline(0, color="black", lw=1)
    axes[1, 0].set_title("Effect scale")
    axes[1, 0].set_xlabel("Scale")
    _panel(axes[1, 0], "C")

    bench_mean = bench.groupby("method", as_index=False)["correct_direction"].mean()
    axes[1, 1].bar(bench_mean["method"], bench_mean["correct_direction"], color=["#2563eb", "#94a3b8", "#f59e0b"])
    axes[1, 1].set_ylim(0, 1.05)
    axes[1, 1].tick_params(axis="x", rotation=20)
    axes[1, 1].set_title("Benchmark")
    _panel(axes[1, 1], "D")
    fig.tight_layout()
    _save(fig, "Figure2")


def fig3_cohorts() -> None:
    summary = pd.read_csv(PROJECT_ROOT / "outputs" / "real_cohorts" / "manuscript_summary.csv")
    patients = pd.read_csv(PROJECT_ROOT / "outputs" / "real_cohorts" / "supplement_patient_tri_all.csv")
    cohorts = ["GSE123813_BCC", "GSE123813_SCC", "GSE179994"]
    labels = ["BCC", "SCC", "NSCLC"]
    main = summary[summary["cohort"].isin(cohorts)].copy().set_index("cohort").loc[cohorts].reset_index()

    fig, axes = plt.subplots(2, 2, figsize=FIGSIZE)
    x = np.arange(len(main))
    yerr = np.vstack([main["tri"] - main["tri_ci_lower"], main["tri_ci_upper"] - main["tri"]])
    axes[0, 0].bar(x, main["tri"], color=["#2563eb" if v < 0 else "#b91c1c" for v in main["tri"]])
    axes[0, 0].errorbar(x, main["tri"], yerr=yerr, fmt="none", ecolor="black", capsize=2)
    axes[0, 0].axhline(0, color="black", lw=1)
    axes[0, 0].set_xticks(x)
    axes[0, 0].set_xticklabels(labels)
    axes[0, 0].set_title("Cohort TRI")
    _panel(axes[0, 0], "A")

    axes[0, 1].bar(x, main["n_patients"], color="#94a3b8")
    axes[0, 1].set_xticks(x)
    axes[0, 1].set_xticklabels(labels)
    axes[0, 1].set_title("Paired patients")
    _panel(axes[0, 1], "B")

    for idx, cohort in enumerate(cohorts):
        vals = patients.loc[patients["cohort"] == cohort, "tri"].to_numpy()
        jitter = np.linspace(-0.1, 0.1, len(vals))
        axes[1, 0].scatter(np.full(len(vals), idx) + jitter, vals, s=12, color="#334155")
    axes[1, 0].axhline(0, color="black", lw=1)
    axes[1, 0].set_xticks(x)
    axes[1, 0].set_xticklabels(labels)
    axes[1, 0].set_title("Patient TRI")
    _panel(axes[1, 0], "C")

    text = "BCC negative\nSCC positive\nNSCLC negative\nat larger scale"
    axes[1, 1].text(0.05, 0.9, text, va="top")
    axes[1, 1].set_axis_off()
    axes[1, 1].set_title("Direction summary")
    _panel(axes[1, 1], "D")
    fig.tight_layout()
    _save(fig, "Figure3")


def fig4_clone_response() -> None:
    resp = pd.read_csv(PROJECT_ROOT / "outputs" / "real_cohorts" / "supplement_response_associations.csv")
    clone = pd.read_csv(PROJECT_ROOT / "outputs" / "real_cohorts" / "supplement_clone_reversal_summary.csv")
    clone = clone.set_index("cohort")
    fig, axes = plt.subplots(2, 2, figsize=FIGSIZE)

    bcc = resp[resp["cohort"] == "GSE123813_BCC"]
    axes[0, 0].bar(bcc["response_group"], bcc["mean_tri"], color=["#2563eb", "#b91c1c"][: len(bcc)])
    axes[0, 0].axhline(0, color="black", lw=1)
    axes[0, 0].set_title("BCC response")
    _panel(axes[0, 0], "A")

    order = ["GSE123813_BCC", "GSE123813_SCC", "GSE179994"]
    labels = ["BCC", "SCC", "NSCLC"]
    axes[0, 1].bar(np.arange(3) - 0.15, clone.loc[order, "n_longitudinal_clones_in_reversal_table"], width=0.3, color="#93c5fd")
    axes[0, 1].bar(np.arange(3) + 0.15, clone.loc[order, "n_reversal_supported_clones"], width=0.3, color="#1d4ed8")
    axes[0, 1].set_xticks(np.arange(3))
    axes[0, 1].set_xticklabels(labels)
    axes[0, 1].set_title("Longitudinal clones")
    _panel(axes[0, 1], "B")

    axes[1, 0].bar(labels, clone.loc[order, "mean_clone_tri"], color=["#2563eb", "#b91c1c", "#2563eb"])
    axes[1, 0].axhline(0, color="black", lw=1)
    axes[1, 0].set_title("Mean clone TRI")
    _panel(axes[1, 0], "C")

    axes[1, 1].text(0.05, 0.92, "Response analyses\nremain exploratory", va="top")
    axes[1, 1].set_axis_off()
    axes[1, 1].set_title("Interpretation")
    _panel(axes[1, 1], "D")
    fig.tight_layout()
    _save(fig, "Figure4")


def fig5_benchmark() -> None:
    baselines = pd.read_csv(PROJECT_ROOT / "outputs" / "real_cohorts" / "manuscript_baselines.csv")
    scope = pd.read_csv(PROJECT_ROOT / "outputs" / "cellrank_v2_scope" / "summary_table.csv")
    harmon = pd.read_csv(PROJECT_ROOT / "outputs" / "harmonization_sensitivity" / "stability_summary.csv")
    pivot = baselines.pivot(index="cohort", columns="method", values="reverse_mean").fillna(0)

    fig, axes = plt.subplots(2, 2, figsize=FIGSIZE)
    im = axes[0, 0].imshow(pivot.to_numpy(), aspect="auto", cmap="Blues")
    axes[0, 0].set_xticks(range(len(pivot.columns)))
    axes[0, 0].set_xticklabels(pivot.columns, rotation=45, ha="right")
    axes[0, 0].set_yticks(range(len(pivot.index)))
    axes[0, 0].set_yticklabels(["Mel", "Mel PD1", "BCC", "SCC", "NSCLC"])
    axes[0, 0].set_title("Reverse means")
    _panel(axes[0, 0], "A")
    fig.colorbar(im, ax=axes[0, 0], fraction=0.046, pad=0.02)

    s2k = scope[scope["n_cells"] == 2000]
    x = np.arange(len(s2k))
    axes[0, 1].bar(x - 0.15, s2k["dualtraj_tri"], width=0.3, color="#2563eb")
    axes[0, 1].bar(x + 0.15, s2k["cellrank_tri"], width=0.3, color="#f59e0b")
    axes[0, 1].axhline(0, color="black", lw=1)
    axes[0, 1].set_xticks(x)
    axes[0, 1].set_xticklabels(["BCC", "SCC", "NSCLC"], rotation=20)
    axes[0, 1].set_title("CellRank scope")
    _panel(axes[0, 1], "B")

    axes[1, 0].bar(harmon["cohort"], harmon["mean"], color=["#2563eb" if v < 0 else "#b91c1c" for v in harmon["mean"]])
    axes[1, 0].axhline(0, color="black", lw=1)
    axes[1, 0].tick_params(axis="x", rotation=20)
    axes[1, 0].set_title("Harmonization")
    _panel(axes[1, 0], "C")

    axes[1, 1].text(0.02, 0.92, "Novelty is\nworkflow-level:\npatient-block,\nclones,\nATAC priors", va="top")
    axes[1, 1].set_axis_off()
    axes[1, 1].set_title("Capability contrast")
    _panel(axes[1, 1], "D")
    fig.tight_layout()
    _save(fig, "Figure5")


def fig6_multiome() -> None:
    tumor = pd.read_csv(PROJECT_ROOT / "outputs" / "tumor_multiome_validation" / "tumor_multiome_external_validation.csv")
    pbmc = pd.read_csv(PROJECT_ROOT / "outputs" / "multiome_validation" / "multiome_external_validation.csv")
    prior = pd.read_csv(PROJECT_ROOT / "outputs" / "tumor_multiome_prior_integration" / "summary_table.csv")

    fig, axes = plt.subplots(2, 2, figsize=FIGSIZE)
    axes[0, 0].bar(tumor["train_dataset"] + "→" + tumor["test_dataset"], tumor["external_auc"], color="#2563eb")
    axes[0, 0].set_ylim(0.9, 1.01)
    axes[0, 0].tick_params(axis="x", rotation=45)
    axes[0, 0].set_title("Tumor multiome")
    _panel(axes[0, 0], "A")

    axes[0, 1].bar(pbmc["train_dataset"] + "→" + pbmc["test_dataset"], pbmc["external_auc"], color="#0f766e")
    axes[0, 1].set_ylim(0.8, 1.01)
    axes[0, 1].tick_params(axis="x", rotation=45)
    axes[0, 1].set_title("PBMC multiome")
    _panel(axes[0, 1], "B")

    axes[1, 0].bar(prior["dataset"], prior["integrated_auc"] - prior["baseline_auc"], color="#b45309")
    axes[1, 0].axhline(0, color="black", lw=1)
    axes[1, 0].tick_params(axis="x", rotation=20)
    axes[1, 0].set_title("ATAC prior ΔAUROC")
    _panel(axes[1, 0], "C")

    axes[1, 1].text(0.05, 0.92, "ATAC is an active\ntransition component,\nnot only parallel\nvalidation", va="top")
    axes[1, 1].set_axis_off()
    axes[1, 1].set_title("Interpretation")
    _panel(axes[1, 1], "D")
    fig.tight_layout()
    _save(fig, "Figure6")


def fig7_htan() -> None:
    state_delta = pd.read_csv(PROJECT_ROOT / "outputs" / "htan_nb2025_anchor" / "state_delta_summary.csv").sort_values("mean_delta_fraction")
    atac = pd.read_csv(PROJECT_ROOT / "outputs" / "htan_nb2025_atac_regulatory" / "summary_table.csv")
    cross = pd.read_csv(PROJECT_ROOT / "outputs" / "htan_nb2025_crossmodality" / "macrophage_atac_rna_patient_merge.csv")
    motif = pd.read_csv(PROJECT_ROOT / "outputs" / "htan_nb2025_motif_deviation" / "summary_table.csv")

    fig, axes = plt.subplots(2, 2, figsize=FIGSIZE)
    plot = state_delta.tail(4)
    axes[0, 0].barh(plot["cell_state"], plot["mean_delta_fraction"], color="#0f766e")
    axes[0, 0].set_title("RNA state shifts")
    _panel(axes[0, 0], "A")

    axes[0, 1].bar(atac["cell_type"], atac["n_nominal_p_lt_0_05"], color="#2563eb")
    axes[0, 1].set_title("ATAC peaks")
    _panel(axes[0, 1], "B")

    axes[1, 0].scatter(cross["atac_program_score"], cross["rna_macrophage_shift_score"], s=12, color="#334155")
    axes[1, 0].set_title("RNA-ATAC concordance")
    _panel(axes[1, 0], "C")

    axes[1, 1].bar(motif["cell_type"], motif["n_nominal_p_lt_0_05"], color="#b91c1c")
    axes[1, 1].set_title("Nominal motifs")
    _panel(axes[1, 1], "D")
    fig.tight_layout()
    _save(fig, "Figure7")


def supp1_pbmc() -> None:
    pbmc = pd.read_csv(PROJECT_ROOT / "outputs" / "multiome_validation" / "multiome_external_validation.csv")
    fig, axes = plt.subplots(1, 2, figsize=FIGSIZE)
    axes[0].bar(pbmc["train_dataset"], pbmc["internal_cv_auc"], color="#93c5fd")
    axes[0].set_ylim(0.8, 1.01)
    axes[0].tick_params(axis="x", rotation=45)
    axes[0].set_title("CV AUROC")
    _panel(axes[0], "A")
    axes[1].bar(pbmc["train_dataset"] + "→" + pbmc["test_dataset"], pbmc["external_auc"], color="#2563eb")
    axes[1].set_ylim(0.8, 1.01)
    axes[1].tick_params(axis="x", rotation=45)
    axes[1].set_title("External AUROC")
    _panel(axes[1], "B")
    fig.tight_layout()
    _save(fig, "SupplementaryFigure1")


def supp2_prior() -> None:
    prior = pd.read_csv(PROJECT_ROOT / "outputs" / "tumor_multiome_prior_integration" / "summary_table.csv")
    fig, axes = plt.subplots(1, 2, figsize=FIGSIZE)
    axes[0].bar(prior["dataset"], prior["integrated_true_state_prob"] - prior["baseline_true_state_prob"], color="#0f766e")
    axes[0].axhline(0, color="black", lw=1)
    axes[0].tick_params(axis="x", rotation=20)
    axes[0].set_title("Δ true-state prob")
    _panel(axes[0], "A")
    axes[1].bar(prior["dataset"], prior["integrated_auc"] - prior["baseline_auc"], color="#b45309")
    axes[1].axhline(0, color="black", lw=1)
    axes[1].tick_params(axis="x", rotation=20)
    axes[1].set_title("Δ AUROC")
    _panel(axes[1], "B")
    fig.tight_layout()
    _save(fig, "SupplementaryFigure2")


def supp3_runtime() -> None:
    summary = pd.read_csv(PROJECT_ROOT / "outputs" / "runtime_scaling" / "summary_table.csv")
    fig, axes = plt.subplots(1, 2, figsize=FIGSIZE)
    axes[0].plot(summary["n_cells"], summary["runtime_mean_seconds"], marker="o", color="#2563eb")
    axes[0].set_xscale("log")
    axes[0].set_yscale("log")
    axes[0].set_title("Runtime")
    _panel(axes[0], "A")
    axes[1].plot(summary["n_cells"], summary["peak_delta_mean_mb"], marker="o", color="#b45309")
    axes[1].set_xscale("log")
    axes[1].set_yscale("log")
    axes[1].set_title("Memory")
    _panel(axes[1], "B")
    fig.tight_layout()
    _save(fig, "SupplementaryFigure3")


def supp4_cellrank() -> None:
    scope = pd.read_csv(PROJECT_ROOT / "outputs" / "cellrank_v2_scope" / "summary_table.csv")
    fig, axes = plt.subplots(1, 2, figsize=FIGSIZE)
    ok = scope.dropna(subset=["cellrank_tri"])
    x = np.arange(len(ok))
    axes[0].bar(x - 0.15, ok["dualtraj_tri"], width=0.3, color="#2563eb")
    axes[0].bar(x + 0.15, ok["cellrank_tri"], width=0.3, color="#f59e0b")
    axes[0].axhline(0, color="black", lw=1)
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(ok["cohort"].str.replace("GSE123813_", "", regex=False), rotation=45)
    axes[0].set_title("TRI wrapper")
    _panel(axes[0], "A")
    axes[1].bar(x - 0.15, ok["dualtraj_runtime_seconds"], width=0.3, color="#2563eb")
    axes[1].bar(x + 0.15, ok["cellrank_runtime_seconds"], width=0.3, color="#f59e0b")
    axes[1].set_xticks(x)
    axes[1].set_xticklabels(ok["n_cells"].astype(str), rotation=45)
    axes[1].set_title("Runtime")
    _panel(axes[1], "B")
    fig.tight_layout()
    _save(fig, "SupplementaryFigure4")


def supp5_htan_prior() -> None:
    summary = pd.read_json(PROJECT_ROOT / "outputs" / "htan_nb2025_prior_effect" / "summary.json", typ="series")
    fig, axes = plt.subplots(1, 2, figsize=FIGSIZE)
    axes[0].bar(["Baseline", "ATAC prior"], [summary["baseline_tri"], summary["integrated_tri"]], color=["#94a3b8", "#2f6f57"])
    axes[0].axhline(0, color="black", lw=1)
    axes[0].set_title("TRI")
    _panel(axes[0], "A")
    axes[1].bar(["Forward", "Reverse"], [summary["integrated_forward_delta"] - summary["baseline_forward_delta"], summary["integrated_reverse_delta"] - summary["baseline_reverse_delta"]], color=["#2563eb", "#b91c1c"])
    axes[1].axhline(0, color="black", lw=1)
    axes[1].set_title("Δ edge shift")
    _panel(axes[1], "B")
    fig.tight_layout()
    _save(fig, "SupplementaryFigure5")


def supp6_gse120575() -> None:
    summary = pd.read_csv(PROJECT_ROOT / "outputs" / "real_cohorts" / "manuscript_summary.csv")
    subset = summary[summary["cohort"].isin(["GSE120575", "GSE120575_antiPD1"])].copy()
    subset["label"] = ["Full", "anti-PD1"]
    resp = pd.read_csv(PROJECT_ROOT / "outputs" / "real_cohorts" / "supplement_response_associations.csv")
    resp = resp[resp["cohort"] == "GSE120575"]
    fig, axes = plt.subplots(2, 2, figsize=FIGSIZE)
    x = np.arange(len(subset))
    yerr = np.vstack([subset["tri"] - subset["tri_ci_lower"], subset["tri_ci_upper"] - subset["tri"]])
    axes[0, 0].bar(x, subset["tri"], color="#2563eb")
    axes[0, 0].errorbar(x, subset["tri"], yerr=yerr, fmt="none", ecolor="black", capsize=2)
    axes[0, 0].axhline(0, color="black", lw=1)
    axes[0, 0].set_xticks(x)
    axes[0, 0].set_xticklabels(subset["label"])
    axes[0, 0].set_title("TRI")
    _panel(axes[0, 0], "A")
    axes[0, 1].bar(subset["label"], subset["n_patients"], color="#94a3b8")
    axes[0, 1].set_title("Paired patients")
    _panel(axes[0, 1], "B")
    if not resp.empty:
        axes[1, 0].bar(resp["response_group"], resp["mean_tri"], color=["#2563eb", "#b91c1c", "#6b7280"][: len(resp)])
    axes[1, 0].axhline(0, color="black", lw=1)
    axes[1, 0].set_title("Response means")
    _panel(axes[1, 0], "C")
    axes[1, 1].text(0.05, 0.92, "Exploratory only\nheterogeneous therapy\nsparse responders", va="top")
    axes[1, 1].set_axis_off()
    axes[1, 1].set_title("Interpretation")
    _panel(axes[1, 1], "D")
    fig.tight_layout()
    _save(fig, "SupplementaryFigure6")


def supp7_power() -> None:
    power = pd.read_csv(PROJECT_ROOT / "outputs" / "patient_power_analysis" / "summary_table.csv")
    fig, axes = plt.subplots(1, 2, figsize=FIGSIZE)
    axes[0].bar(power["cohort"], power["required_n_per_group_80pct"], color="#2563eb")
    axes[0].tick_params(axis="x", rotation=45)
    axes[0].set_title("Required n/group")
    _panel(axes[0], "A")
    axes[1].scatter(power["observed_total_n"], power["observed_power_estimate"], color="#b45309", s=24)
    axes[1].set_ylim(0, 1)
    axes[1].set_title("Observed power")
    _panel(axes[1], "B")
    fig.tight_layout()
    _save(fig, "SupplementaryFigure7")


def collect_tables() -> None:
    mapping = {
        "Table_S1_manuscript_summary.csv": PROJECT_ROOT / "outputs" / "real_cohorts" / "manuscript_summary.csv",
        "Table_S2_baseline_summary.csv": PROJECT_ROOT / "outputs" / "real_cohorts" / "manuscript_baselines.csv",
        "Table_S3_response_associations.csv": PROJECT_ROOT / "outputs" / "real_cohorts" / "supplement_response_associations.csv",
        "Table_S4_response_comparisons.csv": PROJECT_ROOT / "outputs" / "real_cohorts" / "supplement_response_comparisons.csv",
        "Table_S5_patient_tri.csv": PROJECT_ROOT / "outputs" / "real_cohorts" / "supplement_patient_tri_all.csv",
        "Table_S6_clone_summary.csv": PROJECT_ROOT / "outputs" / "real_cohorts" / "supplement_clone_summary.csv",
        "Table_S7_clone_reversal_summary.csv": PROJECT_ROOT / "outputs" / "real_cohorts" / "supplement_clone_reversal_summary.csv",
        "Table_S8_response_annotations.csv": PROJECT_ROOT / "outputs" / "real_cohorts" / "supplement_response_annotations.csv",
        "Table_S9_patient_power_analysis.csv": PROJECT_ROOT / "outputs" / "patient_power_analysis" / "summary_table.csv",
        "Table_S10_cellrank_capability_contrast.csv": PROJECT_ROOT / "outputs" / "cellrank_capability_contrast" / "capability_table.csv",
        "Table_S11_simulation_benchmark.csv": PROJECT_ROOT / "outputs" / "simulation_validation" / "fair_benchmark.csv",
        "Table_S12_runtime_scaling.csv": PROJECT_ROOT / "outputs" / "runtime_scaling" / "summary_table.csv",
        "Table_S13_htan_motif_summary.csv": PROJECT_ROOT / "outputs" / "htan_nb2025_motif_deviation" / "summary_table.csv",
        "Table_S14_htan_prior_shuffle.csv": PROJECT_ROOT / "outputs" / "htan_nb2025_prior_shuffle_control" / "shuffled_prior_tri.csv",
    }
    for target, src in mapping.items():
        shutil.copy2(src, SUPP_DIR / target)


def main() -> None:
    _style()
    _ensure_dirs()
    fig1_overview()
    fig2_simulation()
    fig3_cohorts()
    fig4_clone_response()
    fig5_benchmark()
    fig6_multiome()
    fig7_htan()
    supp1_pbmc()
    supp2_prior()
    supp3_runtime()
    supp4_cellrank()
    supp5_htan_prior()
    supp6_gse120575()
    supp7_power()
    collect_tables()


if __name__ == "__main__":
    main()
