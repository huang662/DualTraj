from __future__ import annotations

import json
from pathlib import Path
import sys

import pandas as pd

if str(Path(__file__).resolve().parents[1]) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from dualtraj.realdata import (  # noqa: E402
    annotate_scatac_manifest_with_synapse_access,
    build_htan_nb2025_scatac_manifest,
    HTANNB2025Resources,
)


ROOT = Path(__file__).resolve().parents[1]
SUPP_XLSX = ROOT / "external_sources" / "HTAN_NB_2025_supp" / "41588_2025_2158_MOESM3_ESM.xlsx"
OUTPUT_DIR = ROOT / "outputs" / "htan_nb2025_scatac"
DATA_DIR = ROOT / "data" / "HTAN_NB_2025"


def main() -> None:
    resources = HTANNB2025Resources()
    manifest = build_htan_nb2025_scatac_manifest(SUPP_XLSX, resources=resources)
    level4_base = manifest[manifest["level"] == "Level 4"].copy()
    level3 = manifest[manifest["level"] == "Level 3"].copy()
    level4 = annotate_scatac_manifest_with_synapse_access(level4_base)
    manifest = pd.concat([level3, level4], ignore_index=True, sort=False)

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    DATA_DIR.mkdir(parents=True, exist_ok=True)

    manifest.to_csv(DATA_DIR / "HTAN_NB_2025_scATAC_manifest.csv", index=False)
    manifest.to_csv(OUTPUT_DIR / "manifest.csv", index=False)

    level4.to_csv(OUTPUT_DIR / "level4_integrated_objects.csv", index=False)
    level3.to_csv(OUTPUT_DIR / "level3_sample_matrices.csv", index=False)

    summary = {
        "dataset": "HTAN_NB_2025_scATAC",
        "n_rows": int(len(manifest)),
        "n_level3_rows": int((manifest["level"] == "Level 3").sum()),
        "n_level4_rows": int((manifest["level"] == "Level 4").sum()),
        "n_unique_samples": int(manifest["Biospecimen"].dropna().nunique()),
        "n_unique_donors": int(manifest["Patient_No"].dropna().nunique()),
        "timepoint_counts": {
            key: int(value) for key, value in manifest["Time_Point"].value_counts(dropna=False).to_dict().items()
        },
        "synapse_downloadable_rows": int(manifest["synapse_can_download"].fillna(False).sum()),
        "synapse_cert_required_rows": int(manifest["synapse_certification_required"].fillna(False).sum()),
        "level4_objects": sorted(level4["Filename"].dropna().unique().tolist()),
    }
    (OUTPUT_DIR / "summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")

    report = [
        "# HTAN NB2025 scATAC Manifest",
        "",
        f"- Total standardized rows: `{summary['n_rows']}`",
        f"- Level 3 sample-level matrices: `{summary['n_level3_rows']}`",
        f"- Level 4 integrated objects: `{summary['n_level4_rows']}`",
        f"- Unique linked biospecimens: `{summary['n_unique_samples']}`",
        f"- Unique linked donors: `{summary['n_unique_donors']}`",
        "",
        "## Level 4 integrated objects",
        "",
    ]
    for name in summary["level4_objects"]:
        subset = level4[level4["Filename"] == name]
        syn_id = subset["synapseId"].iloc[0]
        can_download = subset["synapse_can_download"].iloc[0]
        cert_required = subset["synapse_certification_required"].iloc[0]
        report.append(
            f"- `{name}` via `{syn_id}`; anonymous download = `{can_download}`; Synapse certification required = `{cert_required}`"
        )
    report.extend(
        [
            "",
            "## Interpretation",
            "",
            "The snATAC side is now standardized at the metadata level and linked to HTAN biospecimen, patient and timepoint annotations. The remaining block is not discovery but access control: the key Synapse entities are publicly visible and can be resolved programmatically, but anonymous download is disabled and Synapse certified-user access is required to fetch the RData objects.",
        ]
    )
    (OUTPUT_DIR / "report.md").write_text("\n".join(report) + "\n", encoding="utf-8")

    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
