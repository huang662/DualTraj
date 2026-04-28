from __future__ import annotations

import json
from pathlib import Path
import sys

import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(r"D:\文档分析\轨迹分析")
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import dualtraj as dt
MARKERS = {
    "Activated": ["IFNG", "TNF"],
    "Exhausted": ["PDCD1", "HAVCR2"],
    "Memory": ["TCF7", "CCR7"],
}
PROGRAMS = {
    "Activated": ["BATF", "IRF4"],
    "Exhausted": ["TOX", "NR4A1"],
    "Memory": [],
}
FORWARD = ("Activated", "Exhausted")
REVERSE = ("Exhausted", "Activated")


def _wrap_tri(probabilities: pd.DataFrame, labels, conditions, n_permutations: int = 100) -> float:
    comparison = dt.differential.compare_conditions(
        probabilities,
        labels,
        conditions,
        "pre",
        "post",
        n_permutations=n_permutations,
    )
    return dt.TRI(comparison, FORWARD, REVERSE)


def _dualtraj_transition(dataset: dict) -> pd.DataFrame:
    latent = dt.pp.integrate_modalities({"rna": dataset["rna"], "atac": dataset["atac"]}, n_components=5)
    rna_prob = dt.core.compute_neighbor_transition_probabilities(latent, dataset["states"], n_neighbors=12)
    atac_prob = dt.core.compute_program_transition_probabilities(dataset["atac"], PROGRAMS)
    return dt.core.integrate_transition_probabilities({"rna": rna_prob, "atac": atac_prob})


def _optional_baselines(dataset: dict) -> dict[str, pd.DataFrame]:
    out = {
        "DistanceBaseline": dt.benchmarking.run_distance_baseline(dataset["latent"], dataset["states"]),
        "MarkerBaseline": dt.benchmarking.run_marker_baseline(dataset["rna"], MARKERS),
    }
    adata = ad.AnnData(X=dataset["rna"].to_numpy())
    adata.obs_names = pd.Index([f"cell_{idx:05d}" for idx in range(len(dataset["states"]))])
    adata.var_names = dataset["rna"].columns.astype(str)
    for name, runner in [
        ("CellRank", dt.benchmarking.run_cellrank_baseline),
        ("scVelo", dt.benchmarking.run_scvelo_baseline),
        ("Palantir", dt.benchmarking.run_palantir_baseline),
    ]:
        try:
            out[name] = runner(adata.copy(), dataset["states"])
        except Exception:
            continue
    return out


def _scenario_runs() -> pd.DataFrame:
    rows = []
    settings = [
        ("monotonic", 240, 0.4, 0.0, 0.0),
        ("symmetric", 240, 0.4, 0.0, 0.0),
        ("reversal", 240, 0.4, 0.0, 0.0),
        ("acceleration", 240, 0.4, 0.0, 0.0),
        ("reversal", 120, 0.7, 0.0, 0.0),
        ("reversal", 480, 0.4, 0.6, 0.0),
        ("reversal", 240, 0.4, 0.0, 0.12),
    ]
    for seed in range(10):
        for scenario, n_cells, noise, batch_shift, imbalance in settings:
            dataset = dt.benchmarking.simulate_tri_benchmark_dataset(
                scenario=scenario,
                n_cells=n_cells,
                random_state=1000 + seed,
                noise_scale=noise,
                batch_shift=batch_shift,
                state_imbalance=imbalance,
            )
            transition = _dualtraj_transition(dataset)
            tri = _wrap_tri(transition, dataset["states"], dataset["conditions"], n_permutations=100)
            rows.append(
                {
                    "seed": seed,
                    "scenario": scenario,
                    "n_cells": n_cells,
                    "noise_scale": noise,
                    "batch_shift": batch_shift,
                    "state_imbalance": imbalance,
                    "tri": tri,
                    "expected_tri_sign": dataset["expected_tri_sign"],
                    "correct_sign": int(np.sign(tri) == dataset["expected_tri_sign"]) if dataset["expected_tri_sign"] != 0 else int(abs(tri) < 0.05),
                }
            )
    return pd.DataFrame(rows)


def _null_distribution() -> pd.DataFrame:
    rows = []
    for scenario in ["monotonic", "symmetric"]:
        for seed in range(100):
            dataset = dt.benchmarking.simulate_tri_benchmark_dataset(
                scenario=scenario,
                n_cells=240,
                random_state=4000 + seed,
                noise_scale=0.5,
            )
            transition = _dualtraj_transition(dataset)
            tri = _wrap_tri(transition, dataset["states"], dataset["conditions"], n_permutations=100)
            rows.append({"scenario": scenario, "seed": seed, "tri": tri, "abs_tri": abs(tri)})
    return pd.DataFrame(rows)


def _fair_benchmark() -> pd.DataFrame:
    rows = []
    for scenario in ["reversal", "acceleration", "monotonic", "symmetric"]:
        for seed in range(12):
            dataset = dt.benchmarking.simulate_tri_benchmark_dataset(
                scenario=scenario,
                n_cells=240,
                random_state=7000 + seed,
                noise_scale=0.55,
            )
            method_tables = {"DualTraj": _dualtraj_transition(dataset)}
            method_tables.update(_optional_baselines(dataset))
            for method, table in method_tables.items():
                tri = _wrap_tri(table, dataset["states"], dataset["conditions"], n_permutations=50)
                expected = dataset["expected_tri_sign"]
                if expected == 0:
                    correct = int(abs(tri) < 0.05)
                else:
                    correct = int(np.sign(tri) == expected)
                rows.append(
                    {
                        "method": method,
                        "scenario": scenario,
                        "seed": seed,
                        "tri": tri,
                        "expected_tri_sign": expected,
                        "correct_direction": correct,
                    }
                )
    return pd.DataFrame(rows)


def _effect_size_curve() -> pd.DataFrame:
    rows = []
    for effect_scale in [0.2, 0.4, 0.6, 0.8, 1.0, 1.2]:
        for seed in range(20):
            dataset = dt.benchmarking.simulate_tri_benchmark_dataset(
                scenario="reversal",
                n_cells=240,
                random_state=9000 + seed,
                noise_scale=0.5,
                effect_scale=effect_scale,
            )
            transition = _dualtraj_transition(dataset)
            tri = _wrap_tri(transition, dataset["states"], dataset["conditions"], n_permutations=50)
            rows.append({"effect_scale": effect_scale, "seed": seed, "tri": tri})
    return pd.DataFrame(rows)


def main() -> None:
    out_dir = PROJECT_ROOT / "outputs" / "simulation_validation"
    out_dir.mkdir(parents=True, exist_ok=True)

    scenario_df = _scenario_runs()
    null_df = _null_distribution()
    fair_df = _fair_benchmark()
    effect_df = _effect_size_curve()

    scenario_df.to_csv(out_dir / "scenario_runs.csv", index=False)
    null_df.to_csv(out_dir / "null_distribution.csv", index=False)
    fair_df.to_csv(out_dir / "fair_benchmark.csv", index=False)
    effect_df.to_csv(out_dir / "effect_size_curve.csv", index=False)

    summary = {
        "scenario_accuracy": scenario_df.groupby("scenario")["correct_sign"].mean().to_dict(),
        "null_abs_tri_p95": float(null_df["abs_tri"].quantile(0.95)),
        "null_abs_tri_mean": float(null_df["abs_tri"].mean()),
        "fair_benchmark_accuracy": fair_df.groupby("method")["correct_direction"].mean().sort_values(ascending=False).to_dict(),
        "effect_curve_mean": effect_df.groupby("effect_scale")["tri"].mean().to_dict(),
    }
    with open(out_dir / "summary.json", "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2, ensure_ascii=False)

    fig, axes = plt.subplots(2, 2, figsize=(12, 9))

    plot1 = scenario_df.groupby("scenario")["tri"].agg(["mean", "std"]).reset_index()
    axes[0, 0].bar(plot1["scenario"], plot1["mean"], yerr=plot1["std"], color=["#94a3b8", "#cbd5e1", "#2f6f57", "#a33a3a"])
    axes[0, 0].axhline(0, color="black", linewidth=1)
    axes[0, 0].set_title("Scenario-specific TRI recovery")
    axes[0, 0].set_ylabel("Mean TRI")

    axes[0, 1].hist(null_df["tri"], bins=24, color="#64748b", edgecolor="white")
    axes[0, 1].axvline(0, color="black", linewidth=1)
    axes[0, 1].set_title("Permutation-null compatible TRI distribution")
    axes[0, 1].set_xlabel("TRI under null scenarios")

    plot3 = fair_df.groupby("method")["correct_direction"].mean().sort_values(ascending=False)
    axes[1, 0].bar(plot3.index, plot3.values, color="#2563eb")
    axes[1, 0].set_ylim(0, 1.02)
    axes[1, 0].tick_params(axis="x", rotation=20)
    axes[1, 0].set_title("Fair directional-change benchmark")
    axes[1, 0].set_ylabel("Correct directional detection rate")

    plot4 = effect_df.groupby("effect_scale")["tri"].agg(["mean", "std"]).reset_index()
    axes[1, 1].errorbar(plot4["effect_scale"], plot4["mean"], yerr=plot4["std"], marker="o", color="#2f6f57")
    axes[1, 1].axhline(0, color="black", linewidth=1)
    axes[1, 1].set_title("TRI tracks reversal effect size")
    axes[1, 1].set_xlabel("Simulated reversal effect scale")
    axes[1, 1].set_ylabel("Mean TRI")

    fig.tight_layout()
    fig.savefig(out_dir / "figure_simulation_validation.png", dpi=220)
    plt.close(fig)

    report_lines = [
        "# Simulation Validation Report",
        "",
        f"- 95th percentile of |TRI| under null scenarios: `{summary['null_abs_tri_p95']:.3f}`",
        f"- Mean |TRI| under null scenarios: `{summary['null_abs_tri_mean']:.3f}`",
        "",
        "## Scenario Sign Accuracy",
        "",
        scenario_df.groupby('scenario')["correct_sign"].mean().to_frame("correct_sign_rate").to_csv(),
        "",
        "## Fair Benchmark",
        "",
        fair_df.groupby("method")["correct_direction"].mean().sort_values(ascending=False).to_frame("correct_direction_rate").to_csv(),
    ]
    (out_dir / "report.md").write_text("\n".join(report_lines), encoding="utf-8")


if __name__ == "__main__":
    main()
