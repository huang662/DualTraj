from __future__ import annotations

import json
from pathlib import Path
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PROJECT_ROOT = Path(r"D:\文档分析\轨迹分析")
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from dualtraj.differential import compare_conditions, compute_patient_level_tri
from dualtraj.core.trajectory_reversal import trajectory_reversal_index
FORWARD = ("Activated", "Exhausted")
REVERSE = ("Exhausted", "Activated")


def _load_cohort(cohort: str) -> tuple[pd.DataFrame, pd.DataFrame]:
    base = PROJECT_ROOT / "outputs" / "real_cohorts" / cohort
    obs = pd.read_csv(base / "obs.csv")
    transition = pd.read_csv(base / "transition.csv", index_col=0)
    transition = transition.apply(pd.to_numeric, errors="coerce")
    return obs, transition


def _apply_mapping(obs: pd.DataFrame, variant: str) -> np.ndarray:
    state = obs["state"].fillna("Unknown").astype(str)
    lower = state.str.lower()
    if variant == "default":
        mapping = obs["harmonized_state"].astype(str).to_numpy(dtype=object)
        return mapping
    if variant == "treg_memory":
        out = obs["harmonized_state"].astype(str).copy()
        out[lower.str.contains("treg")] = "Memory"
        return out.to_numpy(dtype=object)
    if variant == "th17_activated":
        out = obs["harmonized_state"].astype(str).copy()
        out[lower.str.contains("th17")] = "Activated"
        return out.to_numpy(dtype=object)
    if variant == "prolif_activated":
        out = obs["harmonized_state"].astype(str).copy()
        out[lower.str.contains("prolif")] = "Activated"
        return out.to_numpy(dtype=object)
    if variant == "tem_memory":
        out = obs["harmonized_state"].astype(str).copy()
        out[lower.str.contains("tem")] = "Memory"
        return out.to_numpy(dtype=object)
    raise ValueError(variant)


def _evaluate_variant(cohort: str, variant: str) -> dict:
    obs, transition = _load_cohort(cohort)
    labels = _apply_mapping(obs, variant)
    comparison = compare_conditions(
        transition,
        labels,
        obs["condition"].to_numpy(dtype=object),
        "pre",
        "post",
        n_permutations=200,
    )
    tri = trajectory_reversal_index(comparison, FORWARD, REVERSE)
    patient_tri = compute_patient_level_tri(
        transition,
        labels,
        obs["condition"].to_numpy(dtype=object),
        obs["patient_id"].to_numpy(dtype=object),
        FORWARD,
        REVERSE,
    )
    return {
        "cohort": cohort,
        "variant": variant,
        "tri": float(tri),
        "n_states": int(pd.Index(labels).nunique()),
        "patient_tri_mean": float(patient_tri["tri"].mean()) if not patient_tri.empty else np.nan,
        "activated_fraction": float(np.mean(labels == "Activated")),
        "exhausted_fraction": float(np.mean(labels == "Exhausted")),
        "memory_fraction": float(np.mean(labels == "Memory")),
        "intermediate_fraction": float(np.mean(labels == "Intermediate")),
    }


def main() -> None:
    out_dir = PROJECT_ROOT / "outputs" / "harmonization_sensitivity"
    out_dir.mkdir(parents=True, exist_ok=True)

    cohorts = ["GSE123813_BCC", "GSE123813_SCC", "GSE179994"]
    variants = ["default", "treg_memory", "th17_activated", "prolif_activated", "tem_memory"]

    rows = []
    for cohort in cohorts:
        for variant in variants:
            rows.append(_evaluate_variant(cohort, variant))
    result = pd.DataFrame(rows)
    result.to_csv(out_dir / "state_mapping_sensitivity.csv", index=False)

    stability = (
        result.groupby("cohort")["tri"]
        .agg(["mean", "std", "min", "max"])
        .reset_index()
    )
    stability["sign_stable"] = result.groupby("cohort")["tri"].apply(lambda s: int(np.all(np.sign(s) == np.sign(s.iloc[0])))).values
    stability.to_csv(out_dir / "stability_summary.csv", index=False)

    fig, ax = plt.subplots(figsize=(9, 5))
    pivot = result.pivot(index="variant", columns="cohort", values="tri")
    pivot.plot(kind="bar", ax=ax)
    ax.axhline(0, color="black", linewidth=1)
    ax.set_ylabel("TRI")
    ax.set_title("State harmonization sensitivity")
    fig.tight_layout()
    fig.savefig(out_dir / "figure_harmonization_sensitivity.png", dpi=220)
    plt.close(fig)

    summary = {
        "tri_range_by_cohort": {
            cohort: {
                "min": float(group["tri"].min()),
                "max": float(group["tri"].max()),
                "default_tri": float(group.loc[group["variant"] == "default", "tri"].iloc[0]),
            }
            for cohort, group in result.groupby("cohort")
        }
    }
    with open(out_dir / "summary.json", "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2, ensure_ascii=False)

    report_lines = [
        "# State Harmonization Sensitivity",
        "",
        "## Cohort TRI stability across mapping variants",
        "",
        stability.to_csv(index=False),
    ]
    (out_dir / "report.md").write_text("\n".join(report_lines), encoding="utf-8")


if __name__ == "__main__":
    main()
