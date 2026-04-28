from __future__ import annotations

from pathlib import Path
import sys

import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from dualtraj.data import download_geo_supplement


def main() -> None:
    data_dir = Path("data/GSE179994")
    raw_path = download_geo_supplement("GSE179994", "metadata", data_dir)
    meta = pd.read_csv(raw_path, sep="\t")

    rename_map = {}
    lower_map = {column.lower(): column for column in meta.columns}
    if "patient" in lower_map:
        rename_map[lower_map["patient"]] = "patient_id"
    if "celltype" in lower_map:
        rename_map[lower_map["celltype"]] = "state"
    if "sample" in lower_map:
        rename_map[lower_map["sample"]] = "sample_id"
    meta = meta.rename(columns=rename_map)

    if "sample_id" in meta.columns:
        sample_series = meta["sample_id"].astype(str).str.lower()
        meta["condition"] = "other"
        meta.loc[sample_series.str.contains(r"\.pre\b"), "condition"] = "pre"
        meta.loc[sample_series.str.contains(r"\.post"), "condition"] = "post"

    derived = pd.DataFrame(index=meta.index)
    for required in ["patient_id", "sample_id", "condition", "state"]:
        if required in meta.columns:
            derived[required] = meta[required]
    if "cellid" in meta.columns:
        derived.index = meta["cellid"].astype(str)
        derived.index.name = "cell_id"

    derived_path = data_dir / "GSE179994_dualtraj_metadata.csv"
    derived.to_csv(derived_path)

    print(f"raw_metadata={raw_path}")
    print(f"derived_metadata={derived_path}")
    print("columns=", ",".join(meta.columns.astype(str)))
    print("derived_columns=", ",".join(derived.columns.astype(str)))


if __name__ == "__main__":
    main()
