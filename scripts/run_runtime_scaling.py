from __future__ import annotations

import json
import math
import shutil
import sys
import threading
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import psutil

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from dualtraj.pipeline.analysis import run_analysis

CELL_COUNTS = [250, 500, 1000, 2000, 4000, 8000]
REPEATS = 3


class MemorySampler:
    def __init__(self, interval_seconds: float = 0.02) -> None:
        self.interval_seconds = float(interval_seconds)
        self._process = psutil.Process()
        self._stop = threading.Event()
        self._thread = threading.Thread(target=self._sample_loop, daemon=True)
        self.peak_rss_bytes = 0

    def _sample_loop(self) -> None:
        while not self._stop.is_set():
            rss = self._process.memory_info().rss
            if rss > self.peak_rss_bytes:
                self.peak_rss_bytes = rss
            time.sleep(self.interval_seconds)

    def start(self) -> None:
        self.peak_rss_bytes = self._process.memory_info().rss
        self._thread.start()

    def stop(self) -> int:
        self._stop.set()
        self._thread.join(timeout=2.0)
        rss = self._process.memory_info().rss
        if rss > self.peak_rss_bytes:
            self.peak_rss_bytes = rss
        return self.peak_rss_bytes


def _build_config(n_cells: int, repeat: int, output_dir: Path) -> dict:
    return {
        "input": {
            "type": "simulated",
            "simulated": {
                "n_cells": int(n_cells),
                "reverse_fraction": 0.35,
                "random_state": 1200 + repeat,
            },
        },
        "analysis": {
            "condition1": "pre",
            "condition2": "post",
            "latent_components": 8,
            "graph_threshold": 0.06,
            "n_neighbors": 15,
            "n_permutations": 100,
            "transition_weights": {
                "rna": 0.5,
                "atac": 0.5,
            },
            "forward_path": ["Activated", "Exhausted"],
            "reverse_path": ["Exhausted", "Activated"],
        },
        "output": {
            "directory": str(output_dir),
            "save_plots": False,
            "save_baselines": False,
        },
        "markers": {
            "Activated": ["IFNG", "TNF"],
            "Exhausted": ["PDCD1", "HAVCR2"],
            "Memory": ["TCF7", "CCR7"],
        },
        "programs": {
            "Activated": ["BATF", "IRF4"],
            "Exhausted": ["TOX", "NR4A1"],
            "Memory": [],
        },
    }


def _run_single(n_cells: int, repeat: int, run_dir: Path) -> dict:
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True, exist_ok=True)
    config = _build_config(n_cells, repeat, run_dir)

    sampler = MemorySampler()
    process = psutil.Process()
    rss_before = process.memory_info().rss
    sampler.start()
    start = time.perf_counter()
    result = run_analysis(config)
    elapsed = time.perf_counter() - start
    peak_rss = sampler.stop()
    rss_after = process.memory_info().rss

    patient_tri = result["patient_tri"]
    return {
        "n_cells": int(n_cells),
        "repeat": int(repeat),
        "runtime_seconds": float(elapsed),
        "peak_rss_mb": float(peak_rss / (1024 ** 2)),
        "peak_delta_mb": float((peak_rss - rss_before) / (1024 ** 2)),
        "rss_before_mb": float(rss_before / (1024 ** 2)),
        "rss_after_mb": float(rss_after / (1024 ** 2)),
        "tri": float(result["summary"]["tri"]),
        "n_patients": 0 if patient_tri is None else int(patient_tri["patient_id"].nunique()),
    }


def _fit_log_slope(summary_frame: pd.DataFrame, x_col: str, y_col: str) -> float:
    x = np.log10(summary_frame[x_col].to_numpy(dtype=float))
    y = np.log10(summary_frame[y_col].to_numpy(dtype=float))
    slope, _ = np.polyfit(x, y, deg=1)
    return float(slope)


def main() -> None:
    out_dir = PROJECT_ROOT / "outputs" / "runtime_scaling"
    run_root = out_dir / "runs"
    out_dir.mkdir(parents=True, exist_ok=True)
    run_root.mkdir(parents=True, exist_ok=True)

    rows = []
    for n_cells in CELL_COUNTS:
        for repeat in range(REPEATS):
            rows.append(_run_single(n_cells, repeat, run_root / f"n{n_cells}_r{repeat}"))

    run_df = pd.DataFrame(rows).sort_values(["n_cells", "repeat"]).reset_index(drop=True)
    summary_df = (
        run_df.groupby("n_cells")
        .agg(
            runtime_mean_seconds=("runtime_seconds", "mean"),
            runtime_sd_seconds=("runtime_seconds", "std"),
            peak_rss_mean_mb=("peak_rss_mb", "mean"),
            peak_rss_sd_mb=("peak_rss_mb", "std"),
            peak_delta_mean_mb=("peak_delta_mb", "mean"),
            peak_delta_sd_mb=("peak_delta_mb", "std"),
            tri_mean=("tri", "mean"),
            tri_sd=("tri", "std"),
        )
        .reset_index()
    )
    summary_df["runtime_sd_seconds"] = summary_df["runtime_sd_seconds"].fillna(0.0)
    summary_df["peak_rss_sd_mb"] = summary_df["peak_rss_sd_mb"].fillna(0.0)
    summary_df["peak_delta_sd_mb"] = summary_df["peak_delta_sd_mb"].fillna(0.0)
    summary_df["tri_sd"] = summary_df["tri_sd"].fillna(0.0)

    runtime_slope = _fit_log_slope(summary_df, "n_cells", "runtime_mean_seconds")
    memory_slope = _fit_log_slope(summary_df, "n_cells", "peak_delta_mean_mb")

    run_df.to_csv(out_dir / "run_table.csv", index=False)
    summary_df.to_csv(out_dir / "summary_table.csv", index=False)

    fig, axes = plt.subplots(1, 3, figsize=(15, 4.8))

    axes[0].errorbar(
        summary_df["n_cells"],
        summary_df["runtime_mean_seconds"],
        yerr=summary_df["runtime_sd_seconds"],
        marker="o",
        color="#2563eb",
    )
    axes[0].set_xscale("log")
    axes[0].set_yscale("log")
    axes[0].set_title("Runtime scaling")
    axes[0].set_xlabel("Cells")
    axes[0].set_ylabel("Wall time (s)")

    axes[1].errorbar(
        summary_df["n_cells"],
        summary_df["peak_rss_mean_mb"],
        yerr=summary_df["peak_rss_sd_mb"],
        marker="o",
        color="#b45309",
    )
    axes[1].set_xscale("log")
    axes[1].set_yscale("log")
    axes[1].set_title("Memory scaling")
    axes[1].set_xlabel("Cells")
    axes[1].set_ylabel("Peak RSS (MB)")

    axes[2].errorbar(
        summary_df["n_cells"],
        summary_df["tri_mean"],
        yerr=summary_df["tri_sd"],
        marker="o",
        color="#2f6f57",
    )
    axes[2].axhline(0, color="black", linewidth=1)
    axes[2].set_xscale("log")
    axes[2].set_title("TRI stability across sizes")
    axes[2].set_xlabel("Cells")
    axes[2].set_ylabel("Mean TRI")

    fig.tight_layout()
    fig.savefig(out_dir / "figure_runtime_scaling.png", dpi=220)
    plt.close(fig)

    summary = {
        "cell_counts": CELL_COUNTS,
        "repeats": REPEATS,
        "runtime_loglog_slope": runtime_slope,
        "incremental_memory_loglog_slope": memory_slope,
        "max_cells": int(summary_df["n_cells"].max()),
        "max_runtime_seconds": float(summary_df["runtime_mean_seconds"].max()),
        "max_peak_rss_mb": float(summary_df["peak_rss_mean_mb"].max()),
        "max_peak_delta_mb": float(summary_df["peak_delta_mean_mb"].max()),
        "min_runtime_seconds": float(summary_df["runtime_mean_seconds"].min()),
        "min_peak_rss_mb": float(summary_df["peak_rss_mean_mb"].min()),
    }
    with open(out_dir / "summary.json", "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2, ensure_ascii=False)

    report_lines = [
        "# Runtime and Memory Scaling",
        "",
        "Scaling was measured on the local desktop environment using the simulated DualTraj pipeline with RNA and ATAC inputs,",
        "100 permutations, plotting disabled and baseline wrappers disabled so that the benchmark isolates the main DualTraj workflow.",
        "",
        f"- Tested cell counts: `{', '.join(str(v) for v in CELL_COUNTS)}`",
        f"- Repeats per cell count: `{REPEATS}`",
        f"- Log-log runtime slope: `{runtime_slope:.3f}`",
        f"- Log-log incremental memory slope: `{memory_slope:.3f}`",
        f"- Mean runtime at {summary['max_cells']} cells: `{summary['max_runtime_seconds']:.2f}` seconds",
        f"- Mean peak RSS at {summary['max_cells']} cells: `{summary['max_peak_rss_mb']:.1f}` MB",
        f"- Mean peak RSS increase at {summary['max_cells']} cells: `{summary['max_peak_delta_mb']:.1f}` MB",
        "",
        "## Summary Table",
        "",
        summary_df.to_csv(index=False),
    ]
    (out_dir / "report.md").write_text("\n".join(report_lines), encoding="utf-8")


if __name__ == "__main__":
    main()
