from __future__ import annotations

from pathlib import Path

import pandas as pd

from dualtraj.pipeline import load_analysis_config, run_analysis


def run_simulation_grid(
    reverse_fractions=(0.1, 0.3, 0.5),
    n_repeats: int = 3,
    output_dir: str | Path = "outputs/benchmark_grid",
) -> pd.DataFrame:
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    rows = []

    for reverse_fraction in reverse_fractions:
        for repeat in range(n_repeats):
            config = load_analysis_config()
            config["input"]["simulated"]["reverse_fraction"] = float(reverse_fraction)
            config["input"]["simulated"]["random_state"] = 42 + repeat
            config["output"]["directory"] = str(output_dir / f"rf_{reverse_fraction}_rep_{repeat}")
            result = run_analysis(config)
            rows.append(
                {
                    "reverse_fraction": reverse_fraction,
                    "repeat": repeat,
                    "tri": result["summary"]["tri"],
                    "predictor_cv_auc": result["summary"]["predictor_cv_auc"],
                }
            )

    frame = pd.DataFrame(rows)
    frame.to_csv(output_dir / "benchmark_summary.csv", index=False)
    return frame
