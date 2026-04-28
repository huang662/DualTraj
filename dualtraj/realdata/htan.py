from __future__ import annotations

from dataclasses import dataclass
from io import StringIO
from pathlib import Path

import pandas as pd
import requests
import scanpy as sc
from scipy.stats import mannwhitneyu, wilcoxon


@dataclass(frozen=True)
class HTANNB2025Resources:
    clickhouse_url: str = "https://dl96orhu96.us-east-1.aws.clickhouse.cloud:8443"
    clickhouse_database: str = "htan_2026_03_17_1826"
    clickhouse_user: str = "htanwebuser"
    clickhouse_password: str = "HT4N_P0RT4L_isDaBest"
    collection_api: str = "https://api.cellxgene.cziscience.com/curation/v1/collections/cee845e3-ec04-4781-9e2a-28734bb4f7ba"
    macrophage_h5ad: str = "https://datasets.cellxgene.cziscience.com/97773b0e-f11a-41db-9121-a984d65a03d7.h5ad"
    supplementary_tables: str = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41588-025-02158-6/MediaObjects/41588_2025_2158_MOESM3_ESM.xlsx"


def load_htan_nb2025_supplementary_tables(
    xlsx_path: str | Path,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    path = Path(xlsx_path)
    clinical = pd.read_excel(path, sheet_name="Supplementary Table 1")
    biospecimens = pd.read_excel(path, sheet_name="Supplementary Table 2")
    clinical = clinical[clinical["Patient_No"].astype(str).str.startswith("CH_")].copy()
    biospecimens = biospecimens[biospecimens["Patient_No"].astype(str).str.startswith("CH_")].copy()
    biospecimens["Biospecimen"] = biospecimens["Biospecimen"].astype(str)
    return clinical, biospecimens


def load_htan_nb2025_macrophage_obs(h5ad_path: str | Path) -> pd.DataFrame:
    adata = sc.read_h5ad(Path(h5ad_path))
    columns = [
        "donor_id",
        "biospecimen_id",
        "sample_name",
        "Response",
        "cell_state",
        "cell_type",
        "immunosuppr_score1",
        "agiogenesis_score1",
    ]
    obs = adata.obs[columns].copy()
    obs["region"] = obs["sample_name"].astype(str).str.extract(r"(REG\d+)")[0]
    obs["biospecimen_key"] = obs["biospecimen_id"].astype(str) + "_" + obs["region"]
    return obs


def query_htan_clickhouse(
    query: str,
    resources: HTANNB2025Resources | None = None,
) -> pd.DataFrame:
    resources = resources or HTANNB2025Resources()
    response = requests.post(
        f"{resources.clickhouse_url}/?database={resources.clickhouse_database}",
        data=f"{query} FORMAT TabSeparatedWithNames".encode("utf-8"),
        auth=(resources.clickhouse_user, resources.clickhouse_password),
        timeout=120,
        headers={"User-Agent": "Mozilla/5.0"},
    )
    response.raise_for_status()
    if not response.text.strip():
        return pd.DataFrame()
    return pd.read_csv(StringIO(response.text), sep="\t")


def build_htan_nb2025_scatac_manifest(
    supplementary_xlsx: str | Path,
    resources: HTANNB2025Resources | None = None,
) -> pd.DataFrame:
    _, biospecimens = load_htan_nb2025_supplementary_tables(supplementary_xlsx)
    clickhouse_query = """
    SELECT
        synapseId,
        DataFileID,
        ParentDataFileID,
        Filename,
        FileFormat,
        Component,
        level,
        biospecimenIds,
        publicationIds,
        WorkflowVersion,
        WorkflowLink,
        downloadSource,
        atlas_name
    FROM files
    WHERE atlasid = 'HTA4'
      AND has(publicationIds, 'hta4_2025_nature-genetics_wenbao-yu')
      AND assayName = 'scATAC-seq'
      AND Filename LIKE 'single_cell_ATACseq_level_%_NBL/%'
    ORDER BY level, FileFormat, Filename
    """
    manifest = query_htan_clickhouse(clickhouse_query, resources=resources)
    if manifest.empty:
        return manifest

    manifest["biospecimen_list"] = (
        manifest["biospecimenIds"]
        .astype(str)
        .str.replace(r"[\[\]']", "", regex=True)
        .str.split(",")
    )
    manifest = manifest.explode("biospecimen_list").rename(columns={"biospecimen_list": "HTAN_Biospecimen_Id"})
    manifest["HTAN_Biospecimen_Id"] = manifest["HTAN_Biospecimen_Id"].astype(str).str.strip()
    merged = manifest.merge(
        biospecimens,
        on="HTAN_Biospecimen_Id",
        how="left",
    )
    merged["sample_label"] = merged["Biospecimen"].fillna(merged["Filename"].astype(str))
    return merged


def build_htan_nb2025_scrna_manifest(
    supplementary_xlsx: str | Path,
    resources: HTANNB2025Resources | None = None,
) -> pd.DataFrame:
    _, biospecimens = load_htan_nb2025_supplementary_tables(supplementary_xlsx)
    clickhouse_query = """
    SELECT
        synapseId,
        DataFileID,
        ParentDataFileID,
        Filename,
        FileFormat,
        Component,
        level,
        biospecimenIds,
        publicationIds,
        WorkflowVersion,
        WorkflowLink,
        downloadSource,
        atlas_name
    FROM files
    WHERE atlasid = 'HTA4'
      AND has(publicationIds, 'hta4_2025_nature-genetics_wenbao-yu')
      AND assayName = 'scRNA-seq'
      AND level = 'Level 3'
      AND Filename LIKE 'single_cell_RNAseq_level_3_NBL/%'
      AND FileFormat = 'mtx'
    ORDER BY Filename
    """
    manifest = query_htan_clickhouse(clickhouse_query, resources=resources)
    if manifest.empty:
        return manifest

    manifest["biospecimen_list"] = (
        manifest["biospecimenIds"]
        .astype(str)
        .str.replace(r"[\[\]']", "", regex=True)
        .str.split(",")
    )
    manifest = manifest.explode("biospecimen_list").rename(columns={"biospecimen_list": "HTAN_Biospecimen_Id"})
    manifest["HTAN_Biospecimen_Id"] = manifest["HTAN_Biospecimen_Id"].astype(str).str.strip()
    merged = manifest.merge(
        biospecimens,
        on="HTAN_Biospecimen_Id",
        how="left",
    )
    merged["sample_label"] = merged["Biospecimen"].fillna(merged["Filename"].astype(str))
    return merged


def build_htan_nb2025_matched_multimodal_manifest(
    supplementary_xlsx: str | Path,
    resources: HTANNB2025Resources | None = None,
) -> pd.DataFrame:
    scrna = build_htan_nb2025_scrna_manifest(supplementary_xlsx, resources=resources)
    scatac = build_htan_nb2025_scatac_manifest(supplementary_xlsx, resources=resources)
    if scrna.empty or scatac.empty:
        return pd.DataFrame()
    scatac = scatac[scatac["level"] == "Level 3"].copy()

    scrna = scrna.rename(
        columns={
            "synapseId": "synapseId_rna",
            "Filename": "Filename_rna",
            "DataFileID": "DataFileID_rna",
            "ParentDataFileID": "ParentDataFileID_rna",
            "FileFormat": "FileFormat_rna",
        }
    )
    scatac = scatac.rename(
        columns={
            "synapseId": "synapseId_atac",
            "Filename": "Filename_atac",
            "DataFileID": "DataFileID_atac",
            "ParentDataFileID": "ParentDataFileID_atac",
            "FileFormat": "FileFormat_atac",
        }
    )
    columns = ["HTAN_Biospecimen_Id", "Patient_No", "HTAN_Participant", "Biospecimen", "Time_Point", "Tissue"]
    merged = scrna[columns + ["synapseId_rna", "Filename_rna", "DataFileID_rna", "ParentDataFileID_rna", "FileFormat_rna"]].merge(
        scatac[["HTAN_Biospecimen_Id", "synapseId_atac", "Filename_atac", "DataFileID_atac", "ParentDataFileID_atac", "FileFormat_atac"]],
        on="HTAN_Biospecimen_Id",
        how="inner",
    )
    merged = merged.drop_duplicates(subset=["HTAN_Biospecimen_Id", "Filename_rna", "Filename_atac"]).copy()
    return merged


def fetch_synapse_entity_bundle(entity_id: str) -> dict:
    try:
        response = requests.post(
            f"https://repo-prod.prod.sagebase.org/repo/v1/entity/{entity_id}/bundle2",
            json={
                "entityIds": [entity_id],
                "includeEntity": True,
                "includeFileHandles": True,
                "includeAccessControlList": True,
                "includePermissions": True,
                "includeRestrictionInformation": True,
            },
            timeout=120,
            headers={"User-Agent": "Mozilla/5.0"},
        )
    except requests.RequestException as exc:
        return {
            "entity": {"id": entity_id},
            "permissions": {},
            "restrictionInformation": {},
            "error_status_code": -1,
            "error_text": str(exc)[:500],
        }
    if response.status_code >= 400:
        return {
            "entity": {"id": entity_id},
            "permissions": {},
            "restrictionInformation": {},
            "error_status_code": response.status_code,
            "error_text": response.text[:500],
        }
    return response.json()


def annotate_scatac_manifest_with_synapse_access(manifest: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for synapse_id in manifest["synapseId"].dropna().astype(str).unique():
        bundle = fetch_synapse_entity_bundle(synapse_id)
        permissions = bundle.get("permissions", {})
        restriction = bundle.get("restrictionInformation", {})
        entity = bundle.get("entity", {})
        rows.append(
            {
                "synapseId": synapse_id,
                "synapse_entity_name": entity.get("name"),
                "synapse_parent_id": entity.get("parentId"),
                "synapse_file_handle_id": entity.get("dataFileHandleId"),
                "synapse_error_status_code": bundle.get("error_status_code"),
                "synapse_can_view": permissions.get("canView"),
                "synapse_can_download": permissions.get("canDownload"),
                "synapse_can_public_read": permissions.get("canPublicRead"),
                "synapse_certification_required": permissions.get("isCertificationRequired"),
                "synapse_restriction_level": restriction.get("restrictionLevel"),
                "synapse_has_unmet_access_requirement": restriction.get("hasUnmetAccessRequirement"),
            }
        )
    synapse_meta = pd.DataFrame(rows)
    return manifest.merge(synapse_meta, on="synapseId", how="left")


def annotate_htan_nb2025_macrophages(
    h5ad_path: str | Path,
    supplementary_xlsx: str | Path,
) -> pd.DataFrame:
    obs = load_htan_nb2025_macrophage_obs(h5ad_path)
    clinical, biospecimens = load_htan_nb2025_supplementary_tables(supplementary_xlsx)
    annotated = obs.merge(
        biospecimens[["Patient_No", "Biospecimen", "Time_Point", "Tissue"]],
        left_on="biospecimen_key",
        right_on="Biospecimen",
        how="left",
    )
    annotated = annotated.merge(
        clinical[["Patient_No", "Response", "Outcome", "Treatment prior to surgery"]],
        left_on="donor_id",
        right_on="Patient_No",
        how="left",
        suffixes=("", "_clinical"),
    )
    annotated["clinical_response"] = annotated["Response_clinical"].fillna(annotated["Response"])
    annotated["response_group"] = annotated["clinical_response"].replace(
        {
            "Complete": "Complete",
            "Partial": "Non-complete",
            "Stable Disease": "Non-complete",
            "Progressive": "Non-complete",
        }
    )
    return annotated


def compute_htan_nb2025_paired_state_fractions(
    annotated_obs: pd.DataFrame,
) -> pd.DataFrame:
    state_fraction = (
        annotated_obs.groupby(["donor_id", "Time_Point", "cell_state"], observed=False)
        .size()
        .rename("n_cells")
        .reset_index()
    )
    state_fraction["total_cells"] = state_fraction.groupby(
        ["donor_id", "Time_Point"], observed=False
    )["n_cells"].transform("sum")
    state_fraction["fraction"] = state_fraction["n_cells"] / state_fraction["total_cells"]

    wide = state_fraction.pivot(
        index=["donor_id", "cell_state"],
        columns="Time_Point",
        values="fraction",
    ).reset_index()
    wide = wide.dropna(subset=["DX", "PTX"]).copy()
    wide["delta_fraction"] = wide["PTX"] - wide["DX"]
    return wide


def compute_htan_nb2025_patient_scores(
    annotated_obs: pd.DataFrame,
) -> pd.DataFrame:
    patient_scores = (
        annotated_obs.groupby(["donor_id", "Time_Point"], observed=False)
        .agg(
            n_cells=("donor_id", "size"),
            immunosuppressive_mean=("immunosuppr_score1", "mean"),
            angiogenesis_mean=("agiogenesis_score1", "mean"),
            response=("clinical_response", "first"),
            response_group=("response_group", "first"),
            outcome=("Outcome", "first"),
        )
        .reset_index()
    )

    state_fraction = (
        annotated_obs.groupby(["donor_id", "Time_Point", "cell_state"], observed=False)
        .size()
        .rename("n_cells")
        .reset_index()
    )
    state_fraction["total_cells"] = state_fraction.groupby(
        ["donor_id", "Time_Point"], observed=False
    )["n_cells"].transform("sum")
    state_fraction["fraction"] = state_fraction["n_cells"] / state_fraction["total_cells"]
    for state in ["IL18+Macro", "CCL4+Macro", "HS3ST2+Macro", "VCAN+Macro"]:
        sub = state_fraction[state_fraction["cell_state"] == state][
            ["donor_id", "Time_Point", "fraction"]
        ].rename(columns={"fraction": f"{state}_fraction"})
        patient_scores = patient_scores.merge(sub, on=["donor_id", "Time_Point"], how="left")

    return patient_scores


def summarize_htan_nb2025_clinical_anchor(
    annotated_obs: pd.DataFrame,
) -> tuple[dict, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    state_deltas = compute_htan_nb2025_paired_state_fractions(annotated_obs)
    patient_scores = compute_htan_nb2025_patient_scores(annotated_obs)

    wide = patient_scores.pivot(index="donor_id", columns="Time_Point").reset_index()
    wide.columns = ["_".join(col).strip("_") for col in wide.columns.to_flat_index()]
    wide = wide.dropna(subset=["immunosuppressive_mean_DX", "immunosuppressive_mean_PTX"]).copy()
    wide["delta_immunosuppressive"] = (
        wide["immunosuppressive_mean_PTX"] - wide["immunosuppressive_mean_DX"]
    )
    wide["delta_angiogenesis"] = wide["angiogenesis_mean_PTX"] - wide["angiogenesis_mean_DX"]

    for state in ["IL18+Macro", "CCL4+Macro", "HS3ST2+Macro", "VCAN+Macro"]:
        name = f"{state}_fraction"
        wide[f"delta_{state}"] = wide.get(f"{name}_PTX", 0).fillna(0) - wide.get(
            f"{name}_DX", 0
        ).fillna(0)

    state_summary_rows = []
    for state, sub in state_deltas.groupby("cell_state", observed=False):
        deltas = sub["delta_fraction"]
        _, p_value = wilcoxon(deltas)
        state_summary_rows.append(
            {
                "cell_state": state,
                "n_paired_donors": int(len(sub)),
                "mean_delta_fraction": float(deltas.mean()),
                "median_delta_fraction": float(deltas.median()),
                "wilcoxon_p_value": float(p_value),
            }
        )
    state_summary = pd.DataFrame(state_summary_rows).sort_values("wilcoxon_p_value")

    response_ready = wide[wide["response_DX"].isin(["Complete", "Partial", "Stable Disease", "Progressive"])].copy()
    response_ready["response_group"] = response_ready["response_DX"].replace(
        {
            "Complete": "Complete",
            "Partial": "Non-complete",
            "Stable Disease": "Non-complete",
            "Progressive": "Non-complete",
        }
    )

    response_rows = []
    for metric in ["delta_immunosuppressive", "delta_angiogenesis", "delta_IL18+Macro", "delta_CCL4+Macro"]:
        complete = response_ready.loc[response_ready["response_group"] == "Complete", metric]
        non_complete = response_ready.loc[response_ready["response_group"] == "Non-complete", metric]
        if len(complete) >= 2 and len(non_complete) >= 2:
            _, p_value = mannwhitneyu(complete, non_complete, alternative="two-sided")
        else:
            p_value = float("nan")
        response_rows.append(
            {
                "metric": metric,
                "complete_n": int(len(complete)),
                "non_complete_n": int(len(non_complete)),
                "complete_mean": float(complete.mean()),
                "non_complete_mean": float(non_complete.mean()),
                "mannwhitney_p_value": float(p_value),
            }
        )
    response_summary = pd.DataFrame(response_rows)

    summary = {
        "dataset": "HTAN_NB_2025_macrophages",
        "n_cells": int(len(annotated_obs)),
        "n_donors": int(annotated_obs["donor_id"].nunique()),
        "n_paired_donors": int(len(wide)),
        "timepoint_counts": {
            key: int(value)
            for key, value in annotated_obs["Time_Point"].value_counts(dropna=False).to_dict().items()
        },
        "published_snRNA_pairs": 22,
        "published_snATAC_pairs": 13,
        "published_snATAC_unpaired": 7,
        "top_state_shift": state_summary.iloc[0].to_dict() if not state_summary.empty else {},
    }
    return summary, state_summary, patient_scores, response_summary


def summarize_htan_nb2025_level4_objects(
    object_summary_json: str | Path,
    metadata_dir: str | Path,
    matched_manifest_csv: str | Path,
) -> tuple[dict, pd.DataFrame, pd.DataFrame]:
    object_summary = pd.read_json(Path(object_summary_json))
    matched = pd.read_csv(Path(matched_manifest_csv))
    matched = matched.rename(columns={"Time_Point": "timepoint"})

    rows = []
    for meta_path in sorted(Path(metadata_dir).glob("*_metadata.csv.gz")):
        meta = pd.read_csv(meta_path)
        source_name = meta["source_rds"].iloc[0]
        merged = meta.merge(
            matched[["HTAN_Biospecimen_Id", "Biospecimen", "Patient_No", "timepoint", "Tissue"]],
            left_on=["biospecimenName", "Patient_No"],
            right_on=["Biospecimen", "Patient_No"],
            how="left",
        )
        object_name = source_name.replace("_metadata.csv.gz", "").replace(".rds", "")
        summary_row = object_summary[object_summary["path"].astype(str).str.endswith(source_name)]
        cell_type_col = None
        for candidate in ["cell_type0", "predicted.id", "cell_state", "cell_type"]:
            if candidate in merged.columns:
                cell_type_col = candidate
                break
        rows.append(
            {
                "source_rds": source_name,
                "object_name": object_name,
                "n_cells": int(len(meta)),
                "n_biospecimens": int(meta["biospecimenName"].dropna().nunique()) if "biospecimenName" in meta else 0,
                "n_patients": int(meta["Patient_No"].dropna().nunique()) if "Patient_No" in meta else 0,
                "matched_cells": int(merged["HTAN_Biospecimen_Id"].notna().sum()),
                "matched_biospecimens": int(merged["HTAN_Biospecimen_Id"].dropna().nunique()),
                "matched_patients": int(merged.loc[merged["HTAN_Biospecimen_Id"].notna(), "Patient_No"].nunique()),
                "matched_dx_biospecimens": int(
                    merged.loc[merged["timepoint"] == "DX", "HTAN_Biospecimen_Id"].dropna().nunique()
                ),
                "matched_ptx_biospecimens": int(
                    merged.loc[merged["timepoint"] == "PTX", "HTAN_Biospecimen_Id"].dropna().nunique()
                ),
                "matched_dx_ptx_patients": int(
                    merged.loc[merged["HTAN_Biospecimen_Id"].notna()]
                    .drop_duplicates(["Patient_No", "timepoint"])["Patient_No"]
                    .value_counts()
                    .pipe(lambda s: int((s >= 2).sum()))
                ),
                "cell_annotation_column": cell_type_col,
                "top_annotations": (
                    merged[cell_type_col].fillna("NA").value_counts().head(8).to_dict()
                    if cell_type_col
                    else {}
                ),
            }
        )

    level4_summary = pd.DataFrame(rows).sort_values("matched_dx_ptx_patients", ascending=False)

    coverage = []
    for meta_path in sorted(Path(metadata_dir).glob("*_metadata.csv.gz")):
        meta = pd.read_csv(meta_path)
        source_name = meta["source_rds"].iloc[0]
        merged = meta.merge(
            matched[["HTAN_Biospecimen_Id", "Biospecimen", "Patient_No", "timepoint", "Tissue"]],
            left_on=["biospecimenName", "Patient_No"],
            right_on=["Biospecimen", "Patient_No"],
            how="inner",
        )
        coverage_rows = (
            merged.groupby(["Patient_No", "timepoint"], observed=False)
            .agg(
                n_cells=("cell_barcode", "size"),
                n_biospecimens=("HTAN_Biospecimen_Id", "nunique"),
            )
            .reset_index()
        )
        coverage_rows["source_rds"] = source_name
        coverage.append(coverage_rows)
    coverage_df = pd.concat(coverage, ignore_index=True) if coverage else pd.DataFrame()

    summary = {
        "n_level4_objects": int(len(level4_summary)),
        "best_matched_object": (
            level4_summary.iloc[0][["source_rds", "matched_dx_ptx_patients", "matched_biospecimens"]].to_dict()
            if not level4_summary.empty
            else {}
        ),
        "total_matched_patients_across_objects": int(
            coverage_df["Patient_No"].nunique() if not coverage_df.empty else 0
        ),
        "objects_with_annotations": int(level4_summary["cell_annotation_column"].notna().sum())
        if not level4_summary.empty
        else 0,
    }
    return summary, level4_summary, coverage_df
