from __future__ import annotations

import json
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))


def _markdown_table(frame: pd.DataFrame) -> str:
    header = "| " + " | ".join(frame.columns.astype(str)) + " |"
    sep = "| " + " | ".join(["---"] * len(frame.columns)) + " |"
    rows = [
        "| " + " | ".join(str(value) for value in row) + " |"
        for row in frame.itertuples(index=False, name=None)
    ]
    return "\n".join([header, sep] + rows)


def main() -> None:
    root = PROJECT_ROOT / "outputs" / "real_cohorts"
    cohorts = sorted(
        cohort_dir.name
        for cohort_dir in root.iterdir()
        if cohort_dir.is_dir() and (cohort_dir / "summary.json").exists()
    )
    rows = []
    baseline_rows = []
    baseline_delta_rows = []
    response_rows = []
    response_comparison_rows = []
    sample_response_rows = []
    sample_response_comparison_rows = []
    patient_tri_rows = []
    sample_tri_rows = []
    clone_rows = []
    clone_reversal_rows = []
    obs_rows = []

    for cohort in cohorts:
        with open(root / cohort / "summary.json", "r", encoding="utf-8") as handle:
            summary = json.load(handle)
        clone = pd.read_csv(root / cohort / "clone_support.csv")
        patient = pd.read_csv(root / cohort / "patient_tri.csv")
        obs = pd.read_csv(root / cohort / "obs.csv")
        response_path = root / cohort / "response_summary.csv"
        rows.append(
            {
                "cohort": cohort,
                "tri": summary["tri"],
                "tri_ci_lower": summary.get("tri_ci_lower"),
                "tri_ci_upper": summary.get("tri_ci_upper"),
                "n_cells": summary["n_cells"],
                "benchmark_n_cells": summary.get("benchmark_n_cells"),
                "n_clones": summary["n_clones"],
                "longitudinal_clones": int(clone["supports_longitudinal_tracking"].sum()) if "supports_longitudinal_tracking" in clone.columns else 0,
                "mean_patient_tri": float(patient["tri"].mean()) if not patient.empty else float("nan"),
                "median_patient_tri": float(patient["tri"].median()) if not patient.empty else float("nan"),
                "n_patients": int(len(patient)),
                "response_column": summary.get("response_column"),
                "response_delta_mean": summary.get("response_delta_mean"),
            }
        )
        base = pd.read_csv(root / cohort / "baseline_summary.csv")
        base["cohort"] = cohort
        baseline_rows.append(base)
        base_delta = pd.read_csv(root / cohort / "baseline_delta_summary.csv")
        base_delta["cohort"] = cohort
        baseline_delta_rows.append(base_delta)
        patient["cohort"] = cohort
        patient_tri_rows.append(patient)
        sample_tri_path = root / cohort / "sample_tri.csv"
        if sample_tri_path.exists():
            sample_tri = pd.read_csv(sample_tri_path)
            sample_tri["cohort"] = cohort
            sample_tri_rows.append(sample_tri)
        clone_summary = pd.DataFrame(
            [
                {
                    "cohort": cohort,
                    "n_clones": int(clone["clone_id"].nunique()) if "clone_id" in clone.columns else 0,
                    "n_longitudinal_clones": int(clone["supports_longitudinal_tracking"].sum()) if "supports_longitudinal_tracking" in clone.columns else 0,
                    "median_clone_cells": float(clone["n_cells"].median()) if "n_cells" in clone.columns and not clone.empty else float("nan"),
                }
            ]
        )
        clone_rows.append(clone_summary)
        clone_reversal_path = root / cohort / "clone_reversal.csv"
        if clone_reversal_path.exists():
            clone_reversal = pd.read_csv(clone_reversal_path)
            if not clone_reversal.empty:
                clone_reversal_rows.append(
                    pd.DataFrame(
                        [
                            {
                                "cohort": cohort,
                                "n_reversal_supported_clones": int(clone_reversal["supports_reversal"].sum()),
                                "n_longitudinal_clones_in_reversal_table": int(
                                    ((clone_reversal["has_pre"]) & (clone_reversal["has_post"])).sum()
                                ),
                                "mean_clone_tri": float(clone_reversal["clone_tri"].mean()),
                                "median_clone_tri": float(clone_reversal["clone_tri"].median()),
                            }
                        ]
                    )
                )
        if "best_response" in obs.columns or "strict_response" in obs.columns:
            cols = [c for c in ["patient_id", "sample_id", "condition", "best_response", "strict_response", "response_source"] if c in obs.columns]
            obs_rows.append(obs[cols].drop_duplicates().assign(cohort=cohort))
        if response_path.exists():
            resp = pd.read_csv(response_path)
            resp["cohort"] = cohort
            response_rows.append(resp)
        response_comparison_path = root / cohort / "response_comparison.csv"
        if response_comparison_path.exists():
            resp_cmp = pd.read_csv(response_comparison_path)
            resp_cmp["cohort"] = cohort
            response_comparison_rows.append(resp_cmp)
        sample_response_path = root / cohort / "sample_response_summary.csv"
        if sample_response_path.exists():
            sample_resp = pd.read_csv(sample_response_path)
            sample_resp["cohort"] = cohort
            sample_response_rows.append(sample_resp)
        sample_response_comparison_path = root / cohort / "sample_response_comparison.csv"
        if sample_response_comparison_path.exists():
            sample_resp_cmp = pd.read_csv(sample_response_comparison_path)
            sample_resp_cmp["cohort"] = cohort
            sample_response_comparison_rows.append(sample_resp_cmp)

    summary_df = pd.DataFrame(rows)
    baseline_df = pd.concat(baseline_rows, ignore_index=True)
    baseline_delta_df = pd.concat(baseline_delta_rows, ignore_index=True) if baseline_delta_rows else pd.DataFrame()
    response_df = pd.concat(response_rows, ignore_index=True) if response_rows else pd.DataFrame()
    response_comparison_df = pd.concat(response_comparison_rows, ignore_index=True) if response_comparison_rows else pd.DataFrame()
    sample_response_df = pd.concat(sample_response_rows, ignore_index=True) if sample_response_rows else pd.DataFrame()
    sample_response_comparison_df = (
        pd.concat(sample_response_comparison_rows, ignore_index=True) if sample_response_comparison_rows else pd.DataFrame()
    )
    patient_tri_df = pd.concat(patient_tri_rows, ignore_index=True) if patient_tri_rows else pd.DataFrame()
    sample_tri_df = pd.concat(sample_tri_rows, ignore_index=True) if sample_tri_rows else pd.DataFrame()
    clone_df = pd.concat(clone_rows, ignore_index=True) if clone_rows else pd.DataFrame()
    clone_reversal_df = pd.concat(clone_reversal_rows, ignore_index=True) if clone_reversal_rows else pd.DataFrame()
    response_annot_df = pd.concat(obs_rows, ignore_index=True) if obs_rows else pd.DataFrame()
    summary_df.to_csv(root / "manuscript_summary.csv", index=False)
    baseline_df.to_csv(root / "manuscript_baselines.csv", index=False)
    if not baseline_delta_df.empty:
        baseline_delta_df.to_csv(root / "supplement_baseline_deltas.csv", index=False)
    if not response_df.empty:
        response_df.to_csv(root / "supplement_response_associations.csv", index=False)
    if not response_comparison_df.empty:
        response_comparison_df.to_csv(root / "supplement_response_comparisons.csv", index=False)
    if not sample_response_df.empty:
        sample_response_df.to_csv(root / "supplement_sample_response_associations.csv", index=False)
    if not sample_response_comparison_df.empty:
        sample_response_comparison_df.to_csv(root / "supplement_sample_response_comparisons.csv", index=False)
    if not patient_tri_df.empty:
        patient_tri_df.to_csv(root / "supplement_patient_tri_all.csv", index=False)
    if not sample_tri_df.empty:
        sample_tri_df.to_csv(root / "supplement_sample_tri_all.csv", index=False)
    if not clone_df.empty:
        clone_df.to_csv(root / "supplement_clone_summary.csv", index=False)
    if not clone_reversal_df.empty:
        clone_reversal_df.to_csv(root / "supplement_clone_reversal_summary.csv", index=False)
    if not response_annot_df.empty:
        response_annot_df.to_csv(root / "supplement_response_annotations.csv", index=False)

    fig, ax = plt.subplots(figsize=(8, 4))
    palette = ["#2563eb", "#dc2626", "#059669", "#d97706", "#7c3aed"]
    colors = [palette[i % len(palette)] for i in range(len(summary_df))]
    ax.bar(summary_df["cohort"], summary_df["tri"], color=colors)
    ax.axhline(0, color="black", linewidth=1)
    ax.set_ylabel("TRI")
    ax.set_title("Trajectory reversal across real cohorts")
    fig.tight_layout()
    fig.savefig(root / "figure_tri_across_cohorts.png", dpi=200)
    plt.close(fig)

    if not response_df.empty:
        fig, ax = plt.subplots(figsize=(7, 4))
        pivot_resp = response_df.pivot(index="cohort", columns="response_group", values="mean_tri")
        width = 0.35
        x = range(len(pivot_resp.index))
        resp_vals = pivot_resp["Responder"] if "Responder" in pivot_resp.columns else [float("nan")] * len(pivot_resp.index)
        non_vals = pivot_resp["NonResponder"] if "NonResponder" in pivot_resp.columns else [float("nan")] * len(pivot_resp.index)
        ax.bar([i - width / 2 for i in x], resp_vals, width=width, label="Responder", color="#2563eb")
        ax.bar([i + width / 2 for i in x], non_vals, width=width, label="NonResponder", color="#dc2626")
        ax.axhline(0, color="black", linewidth=1)
        ax.set_xticks(list(x))
        ax.set_xticklabels(pivot_resp.index, rotation=20, ha="right")
        ax.set_ylabel("Mean patient TRI")
        ax.set_title("Patient-level TRI by response group")
        ax.legend(frameon=False)
        fig.tight_layout()
        fig.savefig(root / "figure_response_tri.png", dpi=200)
        plt.close(fig)

    pivot = baseline_df.pivot(index="cohort", columns="method", values="reverse_mean")
    fig, ax = plt.subplots(figsize=(7, 4))
    im = ax.imshow(pivot.to_numpy(), aspect="auto", cmap="Blues")
    ax.set_xticks(range(len(pivot.columns)))
    ax.set_xticklabels(pivot.columns, rotation=30, ha="right")
    ax.set_yticks(range(len(pivot.index)))
    ax.set_yticklabels(pivot.index)
    ax.set_title("Mean reverse-state probability across methods")
    fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    fig.tight_layout()
    fig.savefig(root / "figure_reverse_probability_heatmap.png", dpi=200)
    plt.close(fig)

    gse120575_like = summary_df.loc[summary_df["cohort"].isin(["GSE120575", "GSE120575_antiPD1"])].copy()
    if not gse120575_like.empty:
        fig, axes = plt.subplots(1, 2, figsize=(10, 4))
        ax = axes[0]
        x = range(len(gse120575_like))
        errors = [
            [
                row["tri"] - row["tri_ci_lower"] if pd.notna(row["tri_ci_lower"]) else 0.0
                for _, row in gse120575_like.iterrows()
            ],
            [
                row["tri_ci_upper"] - row["tri"] if pd.notna(row["tri_ci_upper"]) else 0.0
                for _, row in gse120575_like.iterrows()
            ],
        ]
        ax.bar(list(x), gse120575_like["tri"], color=["#d97706", "#2563eb"][: len(gse120575_like)])
        ax.errorbar(list(x), gse120575_like["tri"], yerr=errors, fmt="none", ecolor="black", capsize=3, linewidth=1)
        ax.axhline(0, color="black", linewidth=1)
        ax.set_xticks(list(x))
        ax.set_xticklabels(gse120575_like["cohort"], rotation=15, ha="right")
        ax.set_ylabel("TRI")
        ax.set_title("GSE120575 cohort and anti-PD-1-only sensitivity")

        ax = axes[1]
        response_annot = response_annot_df.loc[response_annot_df["cohort"].isin(["GSE120575", "GSE120575_antiPD1"])].copy()
        if not response_annot.empty and "strict_response" in response_annot.columns:
            counts = (
                response_annot[["cohort", "patient_id", "strict_response"]]
                .dropna(subset=["strict_response"])
                .drop_duplicates()
                .groupby(["cohort", "strict_response"])["patient_id"]
                .nunique()
                .reset_index(name="n_patients")
            )
            pivot = counts.pivot(index="cohort", columns="strict_response", values="n_patients").fillna(0)
            pivot = pivot.reindex(gse120575_like["cohort"]).fillna(0)
            bottom = None
            palette = {"Responder": "#2563eb", "NonResponder": "#dc2626", "Mixed": "#6b7280"}
            for column in [c for c in ["Responder", "NonResponder", "Mixed"] if c in pivot.columns]:
                vals = pivot[column].to_numpy()
                ax.bar(pivot.index, vals, bottom=bottom, label=column, color=palette.get(column, "#9ca3af"))
                bottom = vals if bottom is None else bottom + vals
            ax.set_ylabel("n patients")
            ax.set_title("Strict-response composition")
            ax.legend(frameon=False, fontsize=8)
            ax.tick_params(axis="x", rotation=15)
        else:
            ax.text(0.5, 0.5, "No response composition available", ha="center", va="center")
            ax.set_axis_off()
        fig.tight_layout()
        fig.savefig(root / "supplementary_figure_gse120575_exploratory.png", dpi=200)
        plt.close(fig)

    report_lines = [
        "# Real Cohort DualTraj Report",
        "",
        "## Summary Table",
        "",
        _markdown_table(summary_df),
        "",
        "## Interpretation",
        "",
        "- Negative TRI suggests stronger reverse-state shift after treatment than forward exhaustion pressure.",
        "- BCC and SCC branches from GSE123813 show contrasting trajectory behavior, supporting disease-context heterogeneity.",
        "- GSE179994 is close to neutral at this subsampled resolution, which is consistent with mixed longitudinal behavior.",
        "- GSE120575 adds a larger public melanoma immunotherapy cohort, but its therapy heterogeneity and mixed patient-level response labels keep it in the exploratory clinical layer.",
        "- The anti-PD-1-only `GSE120575` sensitivity analysis reduces therapy heterogeneity but leaves only five effective paired patients, so it improves interpretability more than statistical power.",
        "- Classical trajectory baselines, including Monocle2, were summarized on stratified benchmark subsets to keep cross-method comparisons computationally fair while preserving the larger main-cohort TRI estimates used in the primary analyses.",
        "",
        "## Baseline Comparison",
        "",
        _markdown_table(baseline_df),
    ]
    if not baseline_delta_df.empty:
        report_lines.extend(
            [
                "",
                "## Baseline Delta Summary",
                "",
                _markdown_table(baseline_delta_df),
            ]
        )
    if not response_df.empty:
        report_lines.extend(
            [
                "",
                "## Response Association",
                "",
                _markdown_table(response_df),
            ]
        )
    if not response_comparison_df.empty:
        report_lines.extend(
            [
                "",
                "## Response Comparison Tests",
                "",
                _markdown_table(response_comparison_df),
            ]
        )
    if not sample_response_df.empty:
        report_lines.extend(
            [
                "",
                "## Sample-Level Response Association",
                "",
                _markdown_table(sample_response_df),
            ]
        )
    if not clone_reversal_df.empty:
        report_lines.extend(
            [
                "",
                "## Clone-Level Reversal Support",
                "",
                _markdown_table(clone_reversal_df),
            ]
        )
    (root / "manuscript_report.md").write_text("\n".join(report_lines) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
