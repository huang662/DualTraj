from __future__ import annotations

import json
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from dualtraj.realdata import (
    HTANNB2025Resources,
    annotate_htan_nb2025_macrophages,
    load_htan_nb2025_supplementary_tables,
    summarize_htan_nb2025_clinical_anchor,
)
DATA_DIR = ROOT / "data" / "HTAN_NB_2025"
SUPP_DIR = ROOT / "external_sources" / "HTAN_NB_2025_supp"
OUTPUT_DIR = ROOT / "outputs" / "htan_nb2025_anchor"


def ensure_download(url: str, path: Path) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        return path
    response = requests.get(url, stream=True, timeout=120)
    response.raise_for_status()
    with open(path, "wb") as handle:
        for chunk in response.iter_content(chunk_size=1024 * 1024):
            if chunk:
                handle.write(chunk)
    return path


def save_json(path: Path, payload: dict) -> None:
    path.write_text(json.dumps(payload, indent=2), encoding="utf-8")


def build_figure(patient_scores_wide: pd.DataFrame, state_summary: pd.DataFrame, output_path: Path) -> None:
    fig, axes = plt.subplots(1, 2, figsize=(12, 5))

    paired = patient_scores_wide[["donor_id", "delta_immunosuppressive", "delta_angiogenesis"]].copy()
    x_positions = [0, 1]
    for _, row in paired.iterrows():
        axes[0].plot(
            x_positions,
            [row["delta_immunosuppressive"], row["delta_angiogenesis"]],
            color="#b7c0c7",
            alpha=0.8,
            linewidth=1,
        )
    axes[0].scatter([0] * len(paired), paired["delta_immunosuppressive"], color="#355070", s=28, label="Immunosuppressive")
    axes[0].scatter([1] * len(paired), paired["delta_angiogenesis"], color="#b56576", s=28, label="Angiogenesis")
    axes[0].axhline(0, color="#666666", linewidth=1, linestyle="--")
    axes[0].set_xticks(x_positions, ["Delta immunosuppressive", "Delta angiogenesis"])
    axes[0].set_ylabel("PTX - DX mean score")
    axes[0].set_title("Paired donor score shifts")

    state_plot = state_summary.head(6).copy()
    axes[1].barh(
        state_plot["cell_state"],
        state_plot["mean_delta_fraction"],
        color=["#6d597a" if value < 0 else "#e56b6f" for value in state_plot["mean_delta_fraction"]],
    )
    axes[1].axvline(0, color="#666666", linewidth=1, linestyle="--")
    axes[1].set_xlabel("Mean PTX - DX fraction")
    axes[1].set_title("Largest macrophage state shifts")

    fig.tight_layout()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_path, dpi=200, bbox_inches="tight")
    plt.close(fig)


def build_report(summary: dict, state_summary: pd.DataFrame, response_summary: pd.DataFrame) -> str:
    top_rows = state_summary.head(4)
    lines = [
        "# HTAN NB2025 Clinical Longitudinal RNA Anchor",
        "",
        f"- Cells analyzed: `{summary['n_cells']}` macrophages",
        f"- Donors represented: `{summary['n_donors']}`",
        f"- Paired DX/PTX donors in accessible RNA subset: `{summary['n_paired_donors']}`",
        f"- Published design from the paper: `22` paired snRNA-seq, `13` paired snATAC-seq and `7` unpaired snATAC-seq samples",
        "",
        "## Key findings",
        "",
    ]
    for _, row in top_rows.iterrows():
        lines.append(
            f"- `{row['cell_state']}` mean delta fraction = `{row['mean_delta_fraction']:.3f}` with Wilcoxon `P = {row['wilcoxon_p_value']:.3g}`"
        )
    lines.extend(
        [
            "",
            "## Response-group comparisons",
            "",
        ]
    )
    for _, row in response_summary.iterrows():
        lines.append(
            f"- `{row['metric']}` complete mean `{row['complete_mean']:.3f}` versus non-complete mean `{row['non_complete_mean']:.3f}`, Mann-Whitney `P = {row['mannwhitney_p_value']:.3g}`"
        )
    lines.extend(
        [
            "",
            "## Interpretation",
            "",
            "This analysis does not yet expose matched snATAC cell matrices through the current scripted loader, but it closes most of the metadata gap around the HTAN neuroblastoma atlas. The public Cellxgene RNA asset can be linked to diagnosis/post-therapy timepoints and patient response labels through the published supplementary tables, making this a credible clinical longitudinal anchor from a multiomic study rather than a speculative future dataset.",
        ]
    )
    return "\n".join(lines) + "\n"


def main() -> None:
    resources = HTANNB2025Resources()
    h5ad_path = ensure_download(resources.macrophage_h5ad, DATA_DIR / "HTAN_NB_2025_macrophages.h5ad")
    supp_path = ensure_download(
        resources.supplementary_tables,
        SUPP_DIR / "41588_2025_2158_MOESM3_ESM.xlsx",
    )

    clinical, biospecimens = load_htan_nb2025_supplementary_tables(supp_path)
    clinical.to_csv(DATA_DIR / "HTAN_NB_2025_patient_clinical.csv", index=False)
    biospecimens.to_csv(DATA_DIR / "HTAN_NB_2025_biospecimens.csv", index=False)

    annotated = annotate_htan_nb2025_macrophages(h5ad_path, supp_path)
    summary, state_summary, patient_scores, response_summary = summarize_htan_nb2025_clinical_anchor(annotated)

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    annotated.to_csv(DATA_DIR / "HTAN_NB_2025_macrophage_obs_annotated.csv.gz", index=False)
    patient_scores.to_csv(OUTPUT_DIR / "patient_scores_long.csv", index=False)
    state_summary.to_csv(OUTPUT_DIR / "state_delta_summary.csv", index=False)
    response_summary.to_csv(OUTPUT_DIR / "response_group_summary.csv", index=False)

    patient_wide = patient_scores.pivot(index="donor_id", columns="Time_Point").reset_index()
    patient_wide.columns = ["_".join(col).strip("_") for col in patient_wide.columns.to_flat_index()]
    patient_wide = patient_wide.dropna(subset=["immunosuppressive_mean_DX", "immunosuppressive_mean_PTX"]).copy()
    patient_wide["delta_immunosuppressive"] = (
        patient_wide["immunosuppressive_mean_PTX"] - patient_wide["immunosuppressive_mean_DX"]
    )
    patient_wide["delta_angiogenesis"] = (
        patient_wide["angiogenesis_mean_PTX"] - patient_wide["angiogenesis_mean_DX"]
    )
    patient_wide.to_csv(OUTPUT_DIR / "patient_scores_wide.csv", index=False)

    build_figure(
        patient_wide,
        state_summary,
        OUTPUT_DIR / "figure_htan_macrophage_anchor.png",
    )
    save_json(OUTPUT_DIR / "summary.json", summary)
    (OUTPUT_DIR / "report.md").write_text(
        build_report(summary, state_summary, response_summary),
        encoding="utf-8",
    )

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
