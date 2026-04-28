from __future__ import annotations

import json
from pathlib import Path
import sys

import pandas as pd

if str(Path(__file__).resolve().parents[1]) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from dualtraj.realdata import (  # noqa: E402
    build_htan_nb2025_matched_multimodal_manifest,
    build_htan_nb2025_scrna_manifest,
    HTANNB2025Resources,
)


ROOT = Path(__file__).resolve().parents[1]
SUPP_XLSX = ROOT / "external_sources" / "HTAN_NB_2025_supp" / "41588_2025_2158_MOESM3_ESM.xlsx"
OUTPUT_DIR = ROOT / "outputs" / "htan_nb2025_multimodal"
DATA_DIR = ROOT / "data" / "HTAN_NB_2025"


def main() -> None:
    resources = HTANNB2025Resources()
    scrna = build_htan_nb2025_scrna_manifest(SUPP_XLSX, resources=resources)
    matched = build_htan_nb2025_matched_multimodal_manifest(SUPP_XLSX, resources=resources)

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    DATA_DIR.mkdir(parents=True, exist_ok=True)

    scrna.to_csv(DATA_DIR / "HTAN_NB_2025_scRNA_manifest.csv", index=False)
    matched.to_csv(DATA_DIR / "HTAN_NB_2025_multimodal_matched_manifest.csv", index=False)
    scrna.to_csv(OUTPUT_DIR / "scrna_level3_manifest.csv", index=False)
    matched.to_csv(OUTPUT_DIR / "matched_manifest.csv", index=False)

    donor_time = pd.crosstab(matched["Patient_No"], matched["Time_Point"])
    paired_dx_ptx = int(((donor_time.get("DX", 0) > 0) & (donor_time.get("PTX", 0) > 0)).sum())

    summary = {
        "dataset": "HTAN_NB_2025_multimodal_pairing",
        "n_scrna_level3_rows": int(len(scrna)),
        "n_scrna_unique_biospecimens": int(scrna["HTAN_Biospecimen_Id"].dropna().nunique()),
        "n_matched_rows": int(len(matched)),
        "n_matched_unique_biospecimens": int(matched["HTAN_Biospecimen_Id"].dropna().nunique()),
        "n_matched_donors": int(matched["Patient_No"].dropna().nunique()),
        "n_donors_with_dx_ptx_in_matched_layer": paired_dx_ptx,
        "timepoint_counts": {
            key: int(value) for key, value in matched["Time_Point"].value_counts(dropna=False).to_dict().items()
        },
    }
    (OUTPUT_DIR / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    report = [
        "# HTAN NB2025 Matched-Modal Pairing",
        "",
        f"- scRNA Level 3 rows standardized: `{summary['n_scrna_level3_rows']}`",
        f"- scRNA unique biospecimens: `{summary['n_scrna_unique_biospecimens']}`",
        f"- Matched scRNA-scATAC rows: `{summary['n_matched_rows']}`",
        f"- Matched unique biospecimens: `{summary['n_matched_unique_biospecimens']}`",
        f"- Matched donors: `{summary['n_matched_donors']}`",
        f"- Donors with both DX and PTX in matched layer: `{summary['n_donors_with_dx_ptx_in_matched_layer']}`",
        "",
        "## Interpretation",
        "",
        "The HTAN neuroblastoma cohort is now standardized at the sample-pairing level for both modalities. Even before authenticated Synapse download of the integrated scATAC objects, the repository can already enumerate which biospecimens and donors have matched processed scRNA and scATAC assets and which of those span diagnosis and post-therapy timepoints.",
    ]
    (OUTPUT_DIR / "report.md").write_text("\n".join(report) + "\n", encoding="utf-8")

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
