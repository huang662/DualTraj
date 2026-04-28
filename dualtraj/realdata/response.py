from __future__ import annotations

import pandas as pd


BCC_BEST_RESPONSE = {
    "su001": "Responder",
    "su002": "Responder",
    "su003": "Responder",
    "su004": "Responder",
    "su009": "Responder",
    "su012": "Responder",
    "su005": "NonResponder",
    "su006": "NonResponder",
    "su007": "NonResponder",
    "su008": "NonResponder",
    "su010": "NonResponder",
}


def annotate_gse123813_bcc_response(obs: pd.DataFrame) -> pd.DataFrame:
    obs = obs.copy()
    obs["best_response"] = obs["patient_id"].astype(str).map(BCC_BEST_RESPONSE)
    obs["response_source"] = "PMC8023241 secondary analysis of GSE123813"
    return obs


def load_gse179994_response_table(xlsx_path: str) -> pd.DataFrame:
    df = pd.read_excel(xlsx_path, sheet_name="Supplementary Table 1", header=2)
    df.columns = [
        "sample_name",
        "patient_id",
        "age",
        "gender",
        "tumor_type",
        "treatment",
        "sample_response",
        "treatment_history",
        "biopsy_site",
    ]
    df = df.iloc[1:].copy()
    df["patient_id"] = df["patient_id"].ffill()
    df["sample_response"] = df["sample_response"].replace({"Yes": "Responder", "No": "NonResponder", "-": pd.NA})
    df["sample_id"] = df["sample_name"].astype(str)
    df["patient_id_short"] = df["patient_id"].astype(str).str.replace(r"^P0*", "P", regex=True)
    df["sample_id_short"] = (
        df["sample_id"]
        .str.replace(r"^P0*", "P", regex=True)
        .str.replace(".01", "", regex=False)
        .str.replace(".02", ".2", regex=False)
        .str.replace(".03", ".3", regex=False)
    )
    return df


def annotate_gse179994_response(obs: pd.DataFrame, response_table: pd.DataFrame) -> pd.DataFrame:
    obs = obs.copy()
    sample_map = response_table.set_index("sample_id_short")["sample_response"].to_dict()
    best_map = {}
    strict_map = {}
    for patient_id, group in response_table.groupby("patient_id_short", dropna=False):
        vals = set(group["sample_response"].dropna().astype(str))
        if "Responder" in vals:
            best_map[patient_id] = "Responder"
        elif "NonResponder" in vals:
            best_map[patient_id] = "NonResponder"
        else:
            best_map[patient_id] = pd.NA

        if vals == {"Responder"}:
            strict_map[patient_id] = "Responder"
        elif vals == {"NonResponder"}:
            strict_map[patient_id] = "NonResponder"
        elif len(vals) > 1:
            strict_map[patient_id] = "Mixed"
        else:
            strict_map[patient_id] = pd.NA

    obs["sample_response"] = obs["sample_id"].astype(str).map(sample_map)
    obs["best_response"] = obs["patient_id"].astype(str).map(best_map)
    obs["strict_response"] = obs["patient_id"].astype(str).map(strict_map)
    obs["response_source"] = "Nature Cancer 2022 Supplementary Table 1"
    return obs
