from __future__ import annotations

import json
import shutil
from pathlib import Path


PROJECT_ROOT = Path(__file__).resolve().parents[1]


def _copy_if_exists(src: Path, dst: Path) -> bool:
    if not src.exists():
        return False
    dst.parent.mkdir(parents=True, exist_ok=True)
    if src.is_dir():
        if dst.exists():
            shutil.rmtree(dst)
        shutil.copytree(src, dst)
    else:
        shutil.copy2(src, dst)
    return True


def main() -> None:
    out_dir = PROJECT_ROOT / "outputs" / "external_validation_bundle"
    out_dir.mkdir(parents=True, exist_ok=True)

    assets = {
        "tumor_multiome": PROJECT_ROOT / "outputs" / "tumor_multiome_validation",
        "pbmc_multiome": PROJECT_ROOT / "outputs" / "multiome_validation",
        "tumor_prior_integration": PROJECT_ROOT / "outputs" / "tumor_multiome_prior_integration",
        "htan_anchor": PROJECT_ROOT / "outputs" / "htan_nb2025_anchor",
        "htan_atac_regulatory": PROJECT_ROOT / "outputs" / "htan_nb2025_atac_regulatory",
        "htan_motif_deviation": PROJECT_ROOT / "outputs" / "htan_nb2025_motif_deviation",
        "htan_main_figure": PROJECT_ROOT / "outputs" / "htan_main_figure",
        "experimental_plan": PROJECT_ROOT / "docs" / "experimental_validation_plan.md",
    }

    copied = {}
    for key, src in assets.items():
        dst = out_dir / src.name
        copied[key] = _copy_if_exists(src, dst)

    manifest = {
        "tumor_same_cell_multiome": {
            "source": "GSE154873",
            "purpose": "Orthogonal tumor-derived same-cell validation of ATAC predictive signal.",
            "key_outputs": [
                "summary.json",
                "report.md",
                "figure_tumor_multiome_auc.png",
            ],
        },
        "pbmc_same_cell_multiome": {
            "source": "10x PBMC public multiome datasets",
            "purpose": "Orthogonal immune-cell same-cell validation.",
            "key_outputs": [
                "summary.json",
                "report.md",
                "figure_multiome_external_auc.png",
            ],
        },
        "htan_clinical_multiome": {
            "source": "HTAN_NB_2025",
            "purpose": "Clinical longitudinal RNA anchor plus matched scATAC regulatory and direct motif validation.",
            "key_outputs": [
                "summary.json",
                "patient_atac_scores_all.csv",
                "summary_table.csv",
                "patient_motif_scores_all.csv",
            ],
        },
        "external_experimental_plan": {
            "source": "Project documentation",
            "purpose": "Wet-lab and orthogonal follow-up plan for submission strengthening.",
            "key_outputs": [
                "experimental_validation_plan.md",
            ],
        },
    }

    with open(out_dir / "bundle_manifest.json", "w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, ensure_ascii=False)

    report_lines = [
        "# External Validation Bundle",
        "",
        "This bundle gathers the currently executable orthogonal validation layers that can be run or inspected without new wet-lab work.",
        "",
        "## Included modules",
        "",
        "- `GSE154873`: tumor-derived same-cell RNA+ATAC validation and ATAC-prior integration.",
        "- Public 10x PBMC multiome: immune-cell orthogonal validation.",
        "- `HTAN_NB_2025`: clinical longitudinal RNA anchor, paired ATAC regulatory summary and direct motif deviation layer.",
        "- Experimental follow-up plan for revision-stage orthogonal validation.",
        "",
        "## Suggested manuscript use",
        "",
        "1. Use tumor multiome and PBMC multiome as orthogonal same-cell validation.",
        "2. Use HTAN anchor, regulatory summary and motif deviation as the clinical longitudinal external validation layer.",
        "3. Use the experimental validation plan to define the first non-computational follow-up package for revision or collaboration.",
    ]
    (out_dir / "README.md").write_text("\n".join(report_lines), encoding="utf-8")


if __name__ == "__main__":
    main()
