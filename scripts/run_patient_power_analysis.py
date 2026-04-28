from __future__ import annotations

import json
import math
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from statsmodels.stats.power import TTestIndPower

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))


def _cohen_d(values_a: np.ndarray, values_b: np.ndarray) -> float:
    if len(values_a) < 2 or len(values_b) < 2:
        return float("nan")
    mean_diff = float(np.mean(values_a) - np.mean(values_b))
    var_a = float(np.var(values_a, ddof=1))
    var_b = float(np.var(values_b, ddof=1))
    pooled_var = ((len(values_a) - 1) * var_a + (len(values_b) - 1) * var_b) / (len(values_a) + len(values_b) - 2)
    if pooled_var <= 0:
        return float("nan")
    return mean_diff / math.sqrt(pooled_var)


def _solve_required_n(effect_size: float, alpha: float = 0.05, power: float = 0.8) -> float:
    if not np.isfinite(effect_size) or abs(effect_size) < 1e-8:
        return float("inf")
    analysis = TTestIndPower()
    return float(analysis.solve_power(effect_size=abs(effect_size), alpha=alpha, power=power, ratio=1.0, alternative="two-sided"))


def main() -> None:
    out_dir = PROJECT_ROOT / "outputs" / "patient_power_analysis"
    out_dir.mkdir(parents=True, exist_ok=True)

    patient_tri = pd.read_csv(PROJECT_ROOT / "outputs" / "real_cohorts" / "supplement_patient_tri_all.csv")
    response_annotations = pd.read_csv(PROJECT_ROOT / "outputs" / "real_cohorts" / "supplement_response_annotations.csv")
    response_comparisons = pd.read_csv(PROJECT_ROOT / "outputs" / "real_cohorts" / "supplement_response_comparisons.csv")

    response_annotations = response_annotations.drop_duplicates(subset=["cohort", "patient_id"])
    merged = patient_tri.merge(
        response_annotations[["cohort", "patient_id", "strict_response", "best_response"]],
        on=["cohort", "patient_id"],
        how="left",
    )

    rows = []
    for comparison in response_comparisons.itertuples(index=False):
        cohort_frame = merged[merged["cohort"] == comparison.cohort].copy()
        response_column = "strict_response"
        values_a = cohort_frame.loc[cohort_frame[response_column] == comparison.group_a, "tri"].dropna().to_numpy(dtype=float)
        values_b = cohort_frame.loc[cohort_frame[response_column] == comparison.group_b, "tri"].dropna().to_numpy(dtype=float)

        if (len(values_a) < 2 or len(values_b) < 2) and "best_response" in cohort_frame.columns:
            fallback_a = cohort_frame.loc[cohort_frame["best_response"] == comparison.group_a, "tri"].dropna().to_numpy(dtype=float)
            fallback_b = cohort_frame.loc[cohort_frame["best_response"] == comparison.group_b, "tri"].dropna().to_numpy(dtype=float)
            if len(fallback_a) >= len(values_a) and len(fallback_b) >= len(values_b):
                values_a = fallback_a
                values_b = fallback_b
                response_column = "best_response"

        effect_size = _cohen_d(values_a, values_b)
        required_n = _solve_required_n(effect_size)
        total_required = float("inf") if not np.isfinite(required_n) else float(math.ceil(required_n) * 2)

        observed_power = float("nan")
        if np.isfinite(effect_size) and abs(effect_size) > 1e-8 and len(values_a) >= 2 and len(values_b) >= 2:
            observed_power = float(
                TTestIndPower().power(
                    effect_size=abs(effect_size),
                    nobs1=len(values_a),
                    alpha=0.05,
                    ratio=(len(values_b) / len(values_a)),
                    alternative="two-sided",
                )
            )

        rows.append(
            {
                "cohort": comparison.cohort,
                "response_column_used": response_column,
                "group_a": comparison.group_a,
                "group_b": comparison.group_b,
                "n_group_a": int(len(values_a)),
                "n_group_b": int(len(values_b)),
                "observed_total_n": int(len(values_a) + len(values_b)),
                "observed_delta_mean": float(comparison.delta_mean),
                "observed_permutation_p": float(comparison.p_value),
                "cohens_d": effect_size,
                "observed_power_estimate": observed_power,
                "required_n_per_group_80pct": required_n,
                "required_total_n_80pct": total_required,
            }
        )

    summary_df = pd.DataFrame(rows).sort_values("cohort").reset_index(drop=True)
    summary_df.to_csv(out_dir / "summary_table.csv", index=False)

    finite_df = summary_df[np.isfinite(summary_df["required_n_per_group_80pct"])].copy()
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))

    axes[0].bar(
        finite_df["cohort"],
        finite_df["required_n_per_group_80pct"],
        color=["#2563eb" if "GSE120575" not in c else "#b45309" for c in finite_df["cohort"]],
    )
    axes[0].set_ylabel("Required n/group for 80% power")
    axes[0].set_title("Patient-level power requirement")
    axes[0].tick_params(axis="x", rotation=25)

    axes[1].scatter(summary_df["observed_total_n"], summary_df["observed_power_estimate"], s=80, color="#2563eb")
    for row in summary_df.itertuples(index=False):
        axes[1].annotate(row.cohort, (row.observed_total_n, row.observed_power_estimate), textcoords="offset points", xytext=(4, 5), fontsize=8)
    axes[1].set_ylim(-0.02, 1.02)
    axes[1].set_xlabel("Observed patient count in comparison")
    axes[1].set_ylabel("Estimated power")
    axes[1].set_title("Current response analyses remain underpowered")

    fig.tight_layout()
    fig.savefig(out_dir / "figure_patient_power_analysis.png", dpi=220)
    plt.close(fig)

    report_lines = [
        "# Patient-level power analysis",
        "",
        "This analysis quantifies how far the current response-aware TRI comparisons are from conventional patient-level power targets.",
        "Effect sizes are estimated from patient-level TRI distributions using Cohen's d. Required sample sizes correspond to balanced two-group designs targeting 80% power at alpha = 0.05.",
        "",
        "## Key interpretation",
        "",
        "- Current response-aware contrasts remain underpowered even when cohort-level TRI estimates are directionally informative.",
        "- `GSE120575` broadens public-cohort deployment but does not resolve the patient-level power bottleneck because only a small strict-response paired subset remains.",
        "- These calculations support the current manuscript framing of response analyses as exploratory rather than biomarker-level claims.",
        "",
        "## Summary table",
        "",
        summary_df.to_csv(index=False),
    ]
    (out_dir / "report.md").write_text("\n".join(report_lines), encoding="utf-8")

    with open(out_dir / "summary.json", "w", encoding="utf-8") as handle:
        json.dump(
            {
                "n_comparisons": int(len(summary_df)),
                "max_required_n_per_group": None if finite_df.empty else float(np.nanmax(finite_df["required_n_per_group_80pct"])),
                "min_observed_power": None if summary_df["observed_power_estimate"].dropna().empty else float(summary_df["observed_power_estimate"].dropna().min()),
                "max_observed_power": None if summary_df["observed_power_estimate"].dropna().empty else float(summary_df["observed_power_estimate"].dropna().max()),
            },
            handle,
            indent=2,
            ensure_ascii=False,
        )


if __name__ == "__main__":
    main()
