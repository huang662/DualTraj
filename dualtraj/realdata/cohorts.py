from __future__ import annotations

import gzip
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import rdata
from scipy import sparse
from scipy.io import mmread


def _to_anndata(matrix, obs: pd.DataFrame, var_names) -> ad.AnnData:
    adata = ad.AnnData(X=matrix, obs=obs.copy(), var=pd.DataFrame(index=pd.Index(var_names, name="gene")))
    adata.obs_names = obs.index.astype(str)
    return adata


def _stream_tab_counts_subset(path: Path, selected_cells: list[str]) -> tuple[sparse.csr_matrix, np.ndarray]:
    selected_set = set(selected_cells)
    row_idx = []
    col_idx = []
    values = []
    genes = []

    with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        keep_positions = []
        ordered_cells = []
        for pos, cell_id in enumerate(header[1:], start=1):
            if cell_id in selected_set:
                keep_positions.append(pos)
                ordered_cells.append(cell_id)
        if not keep_positions:
            raise ValueError("None of the selected cells were found in the count matrix header.")

        for gene_idx, line in enumerate(handle):
            parts = line.rstrip("\n").split("\t")
            genes.append(parts[0])
            for col_pos, matrix_col in zip(keep_positions, range(len(ordered_cells))):
                value = parts[col_pos]
                if value != "0" and value != "0.0" and value != "":
                    row_idx.append(matrix_col)
                    col_idx.append(gene_idx)
                    values.append(float(value))

    matrix = sparse.coo_matrix(
        (np.asarray(values, dtype=np.float32), (np.asarray(row_idx), np.asarray(col_idx))),
        shape=(len(ordered_cells), len(genes)),
    ).tocsr()
    return matrix, np.asarray(genes, dtype=object), ordered_cells


def _stream_gse120575_tpm_subset(path: Path, selected_cells: list[str]) -> tuple[sparse.csr_matrix, np.ndarray, list[str]]:
    selected_set = set(selected_cells)
    row_idx = []
    col_idx = []
    values = []
    genes = []

    with gzip.open(path, "rt", encoding="utf-8", errors="ignore") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        cell_ids = header[1:]
        keep_positions = []
        ordered_cells = []
        for pos, cell_id in enumerate(cell_ids, start=1):
            if cell_id in selected_set:
                keep_positions.append(pos)
                ordered_cells.append(cell_id)
        if not keep_positions:
            raise ValueError("None of the selected cells were found in the GSE120575 TPM matrix header.")

        # The second row stores sample-level timepoint labels such as Pre_P1 / Post_P1.
        handle.readline()

        for gene_idx, line in enumerate(handle):
            parts = line.rstrip("\n").split("\t")
            if not parts or not parts[0]:
                continue
            genes.append(parts[0])
            for col_pos, matrix_col in zip(keep_positions, range(len(ordered_cells))):
                value = parts[col_pos] if col_pos < len(parts) else ""
                if value not in {"0", "0.0", "0.00", ""}:
                    row_idx.append(matrix_col)
                    col_idx.append(gene_idx)
                    values.append(float(value))

    matrix = sparse.coo_matrix(
        (np.asarray(values, dtype=np.float32), (np.asarray(row_idx), np.asarray(col_idx))),
        shape=(len(ordered_cells), len(genes)),
    ).tocsr()
    return matrix, np.asarray(genes, dtype=object), ordered_cells


def load_gse123813_bcc_tcells(data_dir: str | Path) -> ad.AnnData:
    data_dir = Path(data_dir)
    meta = pd.read_csv(data_dir / "GSE123813_bcc_tcell_metadata.txt.gz", sep="\t")
    meta = meta.rename(columns={"cell.id": "cell_id", "treatment": "condition", "cluster": "state"})
    meta["patient_id"] = meta["patient"].astype(str)
    meta["condition"] = meta["condition"].astype(str).str.lower()
    meta = meta.set_index("cell_id")
    wanted_cells = meta.index.astype(str).tolist()
    matrix, genes, ordered_cells = _stream_tab_counts_subset(
        data_dir / "GSE123813_bcc_scRNA_counts.txt.gz",
        wanted_cells,
    )
    obs = meta.loc[ordered_cells].copy()
    return _to_anndata(matrix, obs, genes)


def load_gse120575_tcells(data_dir: str | Path) -> ad.AnnData:
    data_dir = Path(data_dir)
    candidate_paths = [
        data_dir / "GSE120575_Sade_Feldman_melanoma_single_cells_TPM_GEO.full.txt.gz",
        data_dir / "GSE120575_Sade_Feldman_melanoma_single_cells_TPM_GEO.txt.gz",
    ]
    min_expected_bytes = 110_000_000
    matrix_path = next((path for path in candidate_paths if path.exists() and path.stat().st_size >= min_expected_bytes), None)
    if matrix_path is None:
        raise FileNotFoundError(
            "GSE120575 TPM matrix is missing or appears incomplete. Re-run "
            "`python scripts/prepare_gse120575_metadata.py --download-supplements` "
            "and verify that the GEO TPM file finishes downloading."
        )
    meta = pd.read_csv(data_dir / "GSE120575_cell_metadata.csv.gz")
    meta["condition"] = meta["condition"].astype(str).str.lower()
    meta = meta.set_index("cell_id")
    wanted_cells = meta.index.astype(str).tolist()
    matrix, genes, ordered_cells = _stream_gse120575_tpm_subset(
        matrix_path,
        wanted_cells,
    )
    obs = meta.loc[ordered_cells].copy()
    return _to_anndata(matrix, obs, genes)


def _dgc_to_csc(obj) -> sparse.csc_matrix:
    return sparse.csc_matrix((obj.x, obj.i, obj.p), shape=tuple(obj.Dim))


def load_gse179994_tcells(data_dir: str | Path) -> ad.AnnData:
    data_dir = Path(data_dir)
    meta = pd.read_csv(data_dir / "GSE179994_Tcell.metadata.tsv.gz", sep="\t")
    meta = meta.rename(columns={"cellid": "cell_id", "patient": "patient_id", "sample": "sample_id", "celltype": "state"})
    meta["condition"] = "other"
    meta.loc[meta["sample_id"].astype(str).str.contains(r"\.pre$", regex=True), "condition"] = "pre"
    meta.loc[meta["sample_id"].astype(str).str.contains(r"\.post", regex=True), "condition"] = "post"
    meta = meta.set_index("cell_id")

    with gzip.open(data_dir / "GSE179994_all.Tcell.rawCounts.rds.gz", "rb") as handle:
        payload = handle.read()
    parsed = rdata.parser.parse_data(payload)
    matrix_obj = rdata.conversion.convert(parsed)
    matrix = _dgc_to_csc(matrix_obj).T.tocsr().astype(np.float32)
    var_names = matrix_obj.Dimnames[0]
    obs_names = matrix_obj.Dimnames[1]
    obs = meta.reindex(obs_names).copy()
    obs.index = pd.Index(obs_names, name="cell_id")
    return _to_anndata(matrix, obs, var_names)


def load_gse200218_matrix_market(data_dir: str | Path) -> ad.AnnData:
    data_dir = Path(data_dir)
    metadata = pd.read_csv(data_dir / "GSE200218_sc_sn_metadata.csv.gz")
    genes = pd.read_csv(data_dir / "GSE200218_sc_sn_gene_names.csv.gz", header=None)[0].astype(str).to_numpy()
    matrix = mmread(data_dir / "GSE200218_sc_sn_counts.mtx.gz").T.tocsr().astype(np.float32)
    obs = metadata.copy()
    if "cell_id" in obs.columns:
        obs = obs.set_index("cell_id")
    else:
        obs.index = pd.Index(obs.index.astype(str), name="cell_id")
    return _to_anndata(matrix, obs, genes)
