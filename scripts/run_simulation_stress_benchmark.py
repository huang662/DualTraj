from __future__ import annotations

import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import dualtraj as dt


PROGRAMS = {
    "Activated": ["BATF", "IRF4"],
    "Exhausted": ["TOX", "NR4A1"],
    "Memory": [],
}
FORWARD = ("Activated", "Exhausted")
REVERSE = ("Exhausted", "Activated")


def _tri_from_table(table: pd.DataFrame, states, conditions) -> float:
    comparison = dt.differential.compare_conditions(
        table,
        states,
        conditions,
        "pre",
        "post",
        n_permutations=50,
    )
    return float(dt.TRI(comparison, FORWARD, REVERSE))


def main() -> None:
    out_dir = PROJECT_ROOT / "outputs" / "simulation_stress_benchmark"
    out_dir.mkdir(parents=True, exist_ok=True)

    settings = [
        {"label": "moderate_reversal", "scenario": "reversal", "n_cells": 240, "noise_scale": 0.7, "batch_shift": 0.5, "state_imbalance": 0.10, "effect_scale": 0.8},
        {"label": "hard_reversal", "scenario": "reversal", "n_cells": 240, "noise_scale": 1.0, "batch_shift": 0.9, "state_imbalance": 0.20, "effect_scale": 0.6},
        {"label": "small_hard_reversal", "scenario": "reversal", "n_cells": 120, "noise_scale": 1.1, "batch_shift": 1.0, "state_imbalance": 0.20, "effect_scale": 0.5},
        {"label": "hard_acceleration", "scenario": "acceleration", "n_cells": 240, "noise_scale": 0.9, "batch_shift": 0.8, "state_imbalance": 0.15, "effect_scale": 0.6},
    ]

    rows = []
    for setting in settings:
        for seed in range(30):
            dataset = dt.benchmarking.simulate_tri_benchmark_dataset(
                scenario=setting["scenario"],
                n_cells=setting["n_cells"],
                random_state=5000 + seed,
                noise_scale=setting["noise_scale"],
                batch_shift=setting["batch_shift"],
                state_imbalance=setting["state_imbalance"],
                effect_scale=setting["effect_scale"],
            )
            latent = dt.pp.integrate_modalities({"rna": dataset["rna"], "atac": dataset["atac"]}, n_components=5)
            dual = dt.core.integrate_transition_probabilities(
                {
                    "rna": dt.core.compute_neighbor_transition_probabilities(latent, dataset["states"], n_neighbors=12),
                    "atac": dt.core.compute_program_transition_probabilities(dataset["atac"], PROGRAMS),
                }
            )
            dist = dt.benchmarking.run_distance_baseline(dataset["latent"], dataset["states"])
            for method, table in [("DualTraj", dual), ("DistanceBaseline", dist)]:
                tri = _tri_from_table(table, dataset["states"], dataset["conditions"])
                expected = dataset["expected_tri_sign"]
                correct = (abs(tri) < 0.05) if expected == 0 else (np.sign(tri) == expected)
                rows.append(
                    {
                        "label": setting["label"],
                        "method": method,
                        "tri": tri,
                        "correct_direction": int(correct),
                        "scenario": setting["scenario"],
                        "n_cells": setting["n_cells"],
                        "noise_scale": setting["noise_scale"],
                        "batch_shift": setting["batch_shift"],
                        "state_imbalance": setting["state_imbalance"],
                        "effect_scale": setting["effect_scale"],
                    }
                )

    result_df = pd.DataFrame(rows)
    summary_df = (
        result_df.groupby(["label", "method"], as_index=False)
        .agg(
            correct_direction_rate=("correct_direction", "mean"),
            mean_abs_tri=("tri", lambda s: float(np.mean(np.abs(s)))),
            mean_tri=("tri", "mean"),
        )
    )
    result_df.to_csv(out_dir / "stress_runs.csv", index=False)
    summary_df.to_csv(out_dir / "summary_table.csv", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))
    pivot_acc = summary_df.pivot(index="label", columns="method", values="correct_direction_rate")
    pivot_acc.plot(kind="bar", ax=axes[0], color=["#2563eb", "#94a3b8"])
    axes[0].set_ylim(0, 1.02)
    axes[0].set_title("Directional recovery under stress")
    axes[0].set_ylabel("Correct-direction rate")
    axes[0].tick_params(axis="x", rotation=25)

    pivot_tri = summary_df.pivot(index="label", columns="method", values="mean_abs_tri")
    pivot_tri.plot(kind="bar", ax=axes[1], color=["#2563eb", "#94a3b8"])
    axes[1].set_title("Mean |TRI| under stress")
    axes[1].set_ylabel("Mean absolute TRI")
    axes[1].tick_params(axis="x", rotation=25)
    fig.tight_layout()
    fig.savefig(out_dir / "figure_stress_benchmark.png", dpi=220)
    plt.close(fig)

    with open(out_dir / "summary.json", "w", encoding="utf-8") as handle:
        json.dump(
            {
                "settings": settings,
                "best_correct_direction_rate": float(summary_df["correct_direction_rate"].max()),
                "distance_worst_case": float(summary_df.loc[summary_df["method"] == "DistanceBaseline", "correct_direction_rate"].min()),
                "dualtraj_worst_case": float(summary_df.loc[summary_df["method"] == "DualTraj", "correct_direction_rate"].min()),
            },
            handle,
            indent=2,
            ensure_ascii=False,
        )

    report_lines = [
        "# Stress Simulation Benchmark",
        "",
        "These simulations were designed to test whether the perfect performance of the centroid-distance comparator in the default synthetic geometry persists once noise, batch shift and state imbalance are increased.",
        "",
        "## Summary",
        "",
        summary_df.to_csv(index=False),
    ]
    (out_dir / "report.md").write_text("\n".join(report_lines), encoding="utf-8")


if __name__ == "__main__":
    main()
