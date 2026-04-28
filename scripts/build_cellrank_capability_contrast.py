from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    out_dir = PROJECT_ROOT / "outputs" / "cellrank_capability_contrast"
    out_dir.mkdir(parents=True, exist_ok=True)

    scope_table = pd.read_csv(PROJECT_ROOT / "outputs" / "cellrank_v2_scope" / "summary_table.csv")
    same_sign_rate = float(scope_table["same_sign"].mean())

    rows = [
        {
            "capability": "Condition-differential TRI as a primary output",
            "dualtraj": "Native",
            "cellrank_connectivity_wrapper": "Added by external wrapper",
            "dualtraj_specific_value": "Core statistic with bootstrap, patient summaries and manuscript exports",
            "notes": "CellRank can be summarized this way, but not as a native study-level output in the current executable baseline.",
        },
        {
            "capability": "Patient-block bootstrap and patient-level label-flip null",
            "dualtraj": "Native",
            "cellrank_connectivity_wrapper": "Absent in current executable baseline",
            "dualtraj_specific_value": "Independent-patient uncertainty is part of the reporting spine",
            "notes": "This is one of the clearest practical differences for matched clinical studies.",
        },
        {
            "capability": "Public TPM-only cohort ingestion without splicing",
            "dualtraj": "Native",
            "cellrank_connectivity_wrapper": "Partially executable",
            "dualtraj_specific_value": "Runs directly on cohorts such as GSE120575 without velocity layers",
            "notes": "This does not mean CellRank cannot be adapted, but its stronger velocity-oriented modes are unavailable in these cohorts.",
        },
        {
            "capability": "Clonotype-aware longitudinal summaries",
            "dualtraj": "Native",
            "cellrank_connectivity_wrapper": "Absent in current executable baseline",
            "dualtraj_specific_value": "Clone-level TRI and reverse-support counts are generated automatically",
            "notes": "Useful for immunotherapy settings where state dynamics and clonal persistence must be summarized together.",
        },
        {
            "capability": "ATAC directional priors that change TRI directly",
            "dualtraj": "Native",
            "cellrank_connectivity_wrapper": "Absent in current executable baseline",
            "dualtraj_specific_value": "HTAN and GSE154873 analyses show regulatory priors can alter transition summaries",
            "notes": "This is the strongest current multimodal differentiation in the manuscript.",
        },
        {
            "capability": "Therapy-restricted sensitivity cohorts as first-class outputs",
            "dualtraj": "Native",
            "cellrank_connectivity_wrapper": "Manual downstream scripting required",
            "dualtraj_specific_value": "GSE120575 anti-PD1 sensitivity cohort is generated and reported with the same pipeline",
            "notes": "A practical matched-study feature rather than a claim that CellRank cannot be scripted to do this.",
        },
        {
            "capability": "Observed sign agreement in executable scope comparison",
            "dualtraj": "Reference method",
            "cellrank_connectivity_wrapper": f"same_sign_rate = {same_sign_rate:.3f}",
            "dualtraj_specific_value": "Agreement is substantial at 2,000-cell scope, so novelty should center on study design and reporting rather than on opposite-sign behavior alone",
            "notes": "This explicitly prevents over-claiming against CellRank.",
        },
    ]

    table = pd.DataFrame(rows)
    table.to_csv(out_dir / "capability_table.csv", index=False)

    report_lines = [
        "# DualTraj versus CellRank executable capability contrast",
        "",
        "This document complements the TRI-wrapper benchmark by clarifying what the current manuscript is and is not claiming about CellRank.",
        "",
        "The key point is not that CellRank fails on every public cohort. In the current executable scope comparison, the ConnectivityKernel wrapper often agrees with DualTraj on TRI sign.",
        "The practical differentiation instead lies in the study-level workflow: patient-block inference, clonotype-aware summaries, therapy-restricted sensitivity runs, and multimodal directional priors are all first-class outputs in DualTraj.",
        "",
        "## Capability table",
        "",
        table.to_csv(index=False),
    ]
    (out_dir / "report.md").write_text("\n".join(report_lines), encoding="utf-8")

    with open(out_dir / "summary.json", "w", encoding="utf-8") as handle:
        json.dump(
            {
                "same_sign_rate": same_sign_rate,
                "n_capabilities_listed": int(len(table)),
            },
            handle,
            indent=2,
            ensure_ascii=False,
        )


if __name__ == "__main__":
    main()
