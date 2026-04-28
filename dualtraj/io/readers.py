from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

from dualtraj.benchmarking.simulate_data import simulate_bidirectional_dataset


def load_tables(
    rna_path: str | None = None,
    atac_path: str | None = None,
    protein_path: str | None = None,
    metadata_path: str | None = None,
) -> dict:
    dataset = {}
    if rna_path:
        dataset["rna"] = pd.read_csv(rna_path, index_col=0)
    if atac_path:
        dataset["atac"] = pd.read_csv(atac_path, index_col=0)
    if protein_path:
        dataset["protein"] = pd.read_csv(protein_path, index_col=0)
    if metadata_path:
        metadata = pd.read_csv(metadata_path, index_col=0)
        dataset["metadata"] = metadata
        if "condition" in metadata.columns:
            dataset["conditions"] = metadata["condition"].to_numpy(dtype=object)
        if "state" in metadata.columns:
            dataset["states"] = metadata["state"].to_numpy(dtype=object)
        if "patient_id" in metadata.columns:
            dataset["patient_ids"] = metadata["patient_id"].to_numpy(dtype=object)
        if "response" in metadata.columns:
            dataset["response"] = metadata["response"].to_numpy(dtype=object)
        if "atac_program_score" in metadata.columns:
            dataset["atac_program_score"] = metadata["atac_program_score"].astype(float)
    return dataset


def _load_anndata(config: dict) -> dict:
    try:
        import scanpy as sc
    except ImportError as exc:
        raise ImportError("scanpy is required for loading AnnData inputs.") from exc

    adata = sc.read(config["path"])
    dataset = {"rna": adata.to_df()}
    obs = adata.obs.copy()
    dataset["metadata"] = obs
    if "condition_key" in config:
        dataset["conditions"] = obs[config["condition_key"]].to_numpy(dtype=object)
    if "state_key" in config:
        dataset["states"] = obs[config["state_key"]].to_numpy(dtype=object)
    if "patient_key" in config:
        dataset["patient_ids"] = obs[config["patient_key"]].to_numpy(dtype=object)
    if "response_key" in config:
        dataset["response"] = obs[config["response_key"]].to_numpy(dtype=object)
    if "atac_program_score_key" in config:
        dataset["atac_program_score"] = obs[config["atac_program_score_key"]].astype(float)
    return dataset


def load_dataset_from_config(config: dict | str | Path) -> dict:
    if isinstance(config, (str, Path)):
        with open(config, "r", encoding="utf-8") as handle:
            config = json.load(handle)

    input_cfg = config.get("input", {})
    input_type = input_cfg.get("type", "simulated")

    if input_type == "simulated":
        sim_cfg = input_cfg.get("simulated", {})
        return simulate_bidirectional_dataset(
            n_cells=int(sim_cfg.get("n_cells", 240)),
            reverse_fraction=float(sim_cfg.get("reverse_fraction", 0.3)),
            random_state=int(sim_cfg.get("random_state", 42)),
        )
    if input_type == "csv":
        return load_tables(
            rna_path=input_cfg.get("rna_path"),
            atac_path=input_cfg.get("atac_path"),
            protein_path=input_cfg.get("protein_path"),
            metadata_path=input_cfg.get("metadata_path"),
        )
    if input_type == "anndata":
        return _load_anndata(input_cfg)

    raise ValueError(f"Unsupported input type: {input_type}")
