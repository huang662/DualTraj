from __future__ import annotations

import argparse
import gzip
from pathlib import Path
import sys

import pandas as pd
import requests

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from dualtraj.data.registry import DATASET_REGISTRY


def _download_text(url: str) -> list[str]:
    response = requests.get(url, timeout=120)
    response.raise_for_status()
    return gzip.decompress(response.content).decode("utf-8", errors="replace").splitlines()


def _download_file(url: str, target: Path, chunk_size: int = 1024 * 1024) -> None:
    target.parent.mkdir(parents=True, exist_ok=True)
    with requests.get(url, stream=True, timeout=(30, 300)) as response:
        response.raise_for_status()
        with open(target, "wb") as handle:
            for chunk in response.iter_content(chunk_size=chunk_size):
                if chunk:
                    handle.write(chunk)


def _parse_geo_sample_sheet(lines: list[str]) -> pd.DataFrame:
    header = None
    rows: list[list[str]] = []
    for line in lines:
        if line.startswith("Sample name\t"):
            header = line.split("\t")
            continue
        if header is None:
            continue
        if line.startswith("Sample "):
            rows.append(line.split("\t")[: len(header)])

    if header is None or not rows:
        raise ValueError("Could not locate the SAMPLES section in the GEO metadata template.")

    df = pd.DataFrame(rows)
    trimmed_cols = [
        "sample_name",
        "cell_id",
        "source_name",
        "organism",
        "patient_timepoint",
        "response",
        "therapy",
        "molecule",
        "description",
        "processed_data_file",
        "raw_file",
    ]
    df = df.iloc[:, : len(trimmed_cols)].copy()
    df.columns = trimmed_cols

    patient_parts = df["patient_timepoint"].astype(str).str.extract(r"(?P<condition>Pre|Post)_(?P<patient_id>P\d+)")
    df["condition"] = patient_parts["condition"].str.lower()
    df["patient_id"] = patient_parts["patient_id"]
    df["sample_id"] = df["patient_timepoint"].astype(str)
    df["response"] = df["response"].replace(
        {
            "Responder": "Responder",
            "Non-responder": "NonResponder",
            "NonResponder": "NonResponder",
        }
    )
    df["sample_response"] = df["response"]
    df["response_source"] = "GSE120575 GEO cell metadata"
    return df[
        [
            "cell_id",
            "sample_id",
            "patient_id",
            "condition",
            "response",
            "sample_response",
            "therapy",
            "response_source",
        ]
    ].copy()


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--download-supplements",
        action="store_true",
        help="Also download the public GEO supplement files into data/GSE120575.",
    )
    args = parser.parse_args()

    out_dir = PROJECT_ROOT / "data" / "GSE120575"
    out_dir.mkdir(parents=True, exist_ok=True)
    response_dir = PROJECT_ROOT / "data" / "response_annotations"
    response_dir.mkdir(parents=True, exist_ok=True)

    dataset = DATASET_REGISTRY["GSE120575"]
    if args.download_supplements:
        for filename, url in {
            "GSE120575_patient_ID_single_cells.txt.gz": dataset["supplements"]["cell_metadata"],
            "GSE120575_Sade_Feldman_melanoma_single_cells_TPM_GEO.txt.gz": dataset["supplements"]["tpm"],
        }.items():
            target = out_dir / filename
            if not target.exists() or target.stat().st_size == 0:
                _download_file(url, target)

    lines = _download_text(dataset["supplements"]["cell_metadata"])
    metadata = _parse_geo_sample_sheet(lines)

    sample_summary = (
        metadata[["sample_id", "patient_id", "condition", "response", "therapy"]]
        .drop_duplicates()
        .sort_values(["patient_id", "condition", "sample_id"])
    )
    sample_summary.to_csv(out_dir / "GSE120575_sample_summary.csv", index=False)

    patient_rows = []
    for patient_id, group in sample_summary.groupby("patient_id", dropna=False):
        vals = set(group["response"].dropna().astype(str))
        if "Responder" in vals:
            best_response = "Responder"
        elif "NonResponder" in vals:
            best_response = "NonResponder"
        else:
            best_response = pd.NA

        if vals == {"Responder"}:
            strict_response = "Responder"
        elif vals == {"NonResponder"}:
            strict_response = "NonResponder"
        elif len(vals) > 1:
            strict_response = "Mixed"
        else:
            strict_response = pd.NA

        patient_rows.append(
            {
                "patient_id": patient_id,
                "best_response": best_response,
                "strict_response": strict_response,
                "n_response_labels": len(vals),
                "source": "GSE120575 GEO cell metadata",
            }
        )

    response_table = pd.DataFrame(patient_rows).sort_values("patient_id")
    metadata = metadata.merge(
        response_table[["patient_id", "best_response", "strict_response", "n_response_labels"]],
        on="patient_id",
        how="left",
    )
    metadata.to_csv(out_dir / "GSE120575_cell_metadata.csv.gz", index=False)
    response_table.to_csv(response_dir / "GSE120575_patient_response.csv", index=False)
    sample_summary.to_csv(response_dir / "GSE120575_sample_response.csv", index=False)

    paired_patients = sorted(
        set(metadata.loc[metadata["condition"] == "pre", "patient_id"])
        & set(metadata.loc[metadata["condition"] == "post", "patient_id"])
    )
    therapy_summary = (
        sample_summary.groupby(["therapy", "response", "condition"])["patient_id"]
        .nunique()
        .reset_index(name="n_patients")
    )
    therapy_summary.to_csv(out_dir / "GSE120575_therapy_condition_response_summary.csv", index=False)

    summary = pd.DataFrame(
        [
            {"metric": "n_cells", "value": int(metadata.shape[0])},
            {"metric": "n_patients", "value": int(metadata["patient_id"].nunique())},
            {"metric": "n_paired_patients", "value": int(len(paired_patients))},
            {
                "metric": "paired_patients",
                "value": ",".join(paired_patients),
            },
        ]
    )
    summary.to_csv(out_dir / "GSE120575_metadata_summary.csv", index=False)
    print(f"saved {out_dir}")


if __name__ == "__main__":
    main()
