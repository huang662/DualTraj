from __future__ import annotations

from pathlib import Path

import pandas as pd


def write_markdown_report(
    summary: dict,
    comparison_frame: pd.DataFrame,
    output_dir: str | Path,
    patient_summary: pd.DataFrame | None = None,
    baseline_summary: pd.DataFrame | None = None,
) -> Path:
    output_dir = Path(output_dir)
    top_edges = comparison_frame.reindex(
        comparison_frame["delta"].abs().sort_values(ascending=False).index
    ).head(8)

    lines = [
        "# DualTraj Analysis Report",
        "",
        "## Summary",
        "",
        f"- Cells analyzed: {summary['n_cells']}",
        f"- Modalities: {', '.join(summary['modalities'])}",
        f"- Conditions compared: {summary['condition1']} vs {summary['condition2']}",
        f"- TRI: {summary['tri']:.6f}",
        f"- ATAC fate predictor CV AUC: {summary['predictor_cv_auc'] if summary['predictor_cv_auc'] is not None else 'NA'}",
        "",
        "## Interpretation",
        "",
        "Negative TRI indicates stronger post-treatment reverse flow relative to forward exhaustion pressure.",
        "",
        "## Top Differential Edges",
        "",
        "| Source | Target | Delta | P-value |",
        "|---|---|---:|---:|",
    ]

    for _, row in top_edges.iterrows():
        p_value = row["p_value"]
        p_text = "NA" if pd.isna(p_value) else f"{p_value:.4f}"
        lines.append(f"| {row['source']} | {row['target']} | {row['delta']:.6f} | {p_text} |")

    if patient_summary is not None and not patient_summary.empty:
        lines.extend(
            [
                "",
                "## Patient-Level TRI",
                "",
                "| Response | Mean TRI | Median TRI | Patients |",
                "|---|---:|---:|---:|",
            ]
        )
        for _, row in patient_summary.iterrows():
            lines.append(
                f"| {row['response']} | {row['mean_tri']:.6f} | {row['median_tri']:.6f} | {int(row['n_patients'])} |"
            )

    if baseline_summary is not None and not baseline_summary.empty:
        lines.extend(
            [
                "",
                "## Baseline Snapshot",
                "",
                "| Method | Mean forward | Mean reverse |",
                "|---|---:|---:|",
            ]
        )
        for _, row in baseline_summary.iterrows():
            lines.append(f"| {row['method']} | {row['forward_mean']:.6f} | {row['reverse_mean']:.6f} |")

    report_path = output_dir / "report.md"
    report_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return report_path
