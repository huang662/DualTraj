from __future__ import annotations

import shutil
import subprocess
import tempfile
from pathlib import Path

import anndata as ad
import pandas as pd

from .trajectory_baselines import _state_probabilities_from_embedding


DEFAULT_RSCRIPT = Path(r"C:\Program Files\R\R-4.2.3\bin\Rscript.exe")
DEFAULT_SCRIPT = Path(__file__).resolve().parents[2] / "scripts" / "run_monocle2_baseline.R"


def run_monocle2_baseline(
    adata: ad.AnnData,
    state_labels,
    rscript_path: str | Path | None = None,
    script_path: str | Path | None = None,
) -> pd.DataFrame:
    rscript = Path(rscript_path) if rscript_path is not None else DEFAULT_RSCRIPT
    script = Path(script_path) if script_path is not None else DEFAULT_SCRIPT
    if not rscript.exists():
        raise FileNotFoundError(f"Rscript not found: {rscript}")
    if not script.exists():
        raise FileNotFoundError(f"Monocle2 bridge script not found: {script}")

    with tempfile.TemporaryDirectory(prefix="dualtraj_monocle2_") as tmpdir:
        tmp = Path(tmpdir)
        expr_path = tmp / "expr.csv"
        meta_path = tmp / "meta.csv"
        out_path = tmp / "embedding.csv"

        adata.to_df().to_csv(expr_path)
        adata.obs.copy().to_csv(meta_path)

        result = subprocess.run(
            [str(rscript), str(script), str(expr_path), str(meta_path), str(out_path)],
            capture_output=True,
            text=True,
            check=False,
        )
        if result.returncode != 0:
            raise RuntimeError(f"Monocle2 failed.\nSTDOUT:\n{result.stdout}\nSTDERR:\n{result.stderr}")
        if not out_path.exists():
            raise RuntimeError("Monocle2 completed without producing an embedding output.")

        embedding = pd.read_csv(out_path)
        embedding = embedding.set_index("cell_id").loc[adata.obs_names]
        adata_copy = adata.copy()
        adata_copy.obsm["X_monocle2"] = embedding[["monocle2_x", "monocle2_y"]].to_numpy()
        return _state_probabilities_from_embedding(adata_copy, state_labels, "X_monocle2")
