from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from dualtraj.benchmarking.baselines import compare_to_baselines, run_distance_baseline, run_marker_baseline
from dualtraj.core import (
    build_bidirectional_state_graph,
    compute_directional_score_transition_probabilities,
    compute_neighbor_transition_probabilities,
    compute_program_transition_probabilities,
    integrate_transition_probabilities,
)
from dualtraj.core.trajectory_reversal import trajectory_reversal_index
from dualtraj.differential import (
    compare_conditions,
    compute_patient_level_tri,
    compute_reversibility_scores,
    summarize_response_association,
)
from dualtraj.io import load_dataset_from_config
from dualtraj.prediction import ATACFatePredictor
from dualtraj.preprocessing import annotate_states, integrate_modalities
from dualtraj.pipeline.report import write_markdown_report
from dualtraj.visualization import plot_condition_differences, plot_state_graph


def _ensure_dir(path: str | Path) -> Path:
    out = Path(path)
    out.mkdir(parents=True, exist_ok=True)
    return out


def _results_to_frame(results: dict) -> pd.DataFrame:
    return pd.DataFrame(
        [
            {
                "source": source,
                "target": target,
                **stats,
            }
            for (source, target), stats in results.items()
        ]
    )


def _train_fate_predictor(dataset: dict, state_labels, programs: dict) -> tuple[ATACFatePredictor | None, pd.Series | None]:
    if "atac" not in dataset:
        return None, None
    predictor = ATACFatePredictor(target_state="Exhausted")
    candidate_features = [feature for features in programs.values() for feature in features]
    predictor.fit(dataset["atac"], state_labels, candidate_features=candidate_features)
    risk = pd.Series(predictor.predict_proba(dataset["atac"]), name="exhaustion_risk")
    return predictor, risk


def run_analysis(config: dict) -> dict:
    dataset = load_dataset_from_config(config)
    analysis_cfg = config["analysis"]
    markers = config["markers"]
    programs = config["programs"]
    output_cfg = config["output"]
    out_dir = _ensure_dir(output_cfg["directory"])

    modalities = {name: dataset[name] for name in ("rna", "atac", "protein") if name in dataset}
    latent = integrate_modalities(
        modalities,
        n_components=int(analysis_cfg["latent_components"]),
    )

    if "states" in dataset:
        state_labels = dataset["states"]
        score_frame = None
    else:
        state_labels, score_frame = annotate_states(dataset["rna"], markers)

    rna_prob = compute_neighbor_transition_probabilities(
        latent,
        state_labels,
        n_neighbors=int(analysis_cfg["n_neighbors"]),
    )
    modality_probs = {"rna": rna_prob}
    if "atac" in dataset:
        modality_probs["atac"] = compute_program_transition_probabilities(dataset["atac"], programs)
    if "protein" in dataset:
        modality_probs["protein"] = compute_program_transition_probabilities(dataset["protein"], markers)

    directional_priors = {}
    state_map = analysis_cfg.get("atac_directional_state_map", {})
    if "atac_program_score" in dataset and state_map:
        directional_priors["atac_directional"] = compute_directional_score_transition_probabilities(
            dataset["atac_program_score"],
            state_map,
            scale=float(analysis_cfg.get("atac_directional_scale", 1.0)),
        )

    transition = integrate_transition_probabilities(
        modality_probs,
        weights=analysis_cfg["transition_weights"],
        multiplicative_priors=directional_priors or None,
        prior_weights={"atac_directional": float(analysis_cfg.get("atac_directional_weight", 1.0))}
        if directional_priors
        else None,
    )

    conditions = dataset.get("conditions")
    graphs = build_bidirectional_state_graph(
        state_labels,
        transition,
        conditions=conditions,
        threshold=float(analysis_cfg["graph_threshold"]),
    )
    comparison = compare_conditions(
        transition,
        state_labels,
        conditions,
        analysis_cfg["condition1"],
        analysis_cfg["condition2"],
        n_permutations=int(analysis_cfg["n_permutations"]),
    )
    tri = trajectory_reversal_index(
        comparison,
        tuple(analysis_cfg["forward_path"]),
        tuple(analysis_cfg["reverse_path"]),
    )
    reversibility = compute_reversibility_scores(
        transition,
        state_labels,
        forward_state=analysis_cfg["forward_path"][1],
        reverse_state=analysis_cfg["reverse_path"][1],
    )

    predictor, exhaustion_risk = _train_fate_predictor(dataset, state_labels, programs)
    patient_tri = None
    patient_summary = None
    if "patient_ids" in dataset and conditions is not None:
        patient_tri = compute_patient_level_tri(
            transition,
            state_labels,
            conditions,
            dataset["patient_ids"],
            tuple(analysis_cfg["forward_path"]),
            tuple(analysis_cfg["reverse_path"]),
        )
        if "response" in dataset and not patient_tri.empty:
            patient_summary = summarize_response_association(
                patient_tri,
                dataset["response"],
                dataset["patient_ids"],
            )

    baseline_summary = None
    if output_cfg.get("save_baselines", True):
        baseline_results = {
            "DistanceBaseline": run_distance_baseline(latent, state_labels),
            "MarkerBaseline": run_marker_baseline(dataset["rna"], markers),
        }
        baseline_summary = compare_to_baselines(
            transition,
            baseline_results,
            tuple(analysis_cfg["forward_path"]),
            tuple(analysis_cfg["reverse_path"]),
        )

    transition.to_csv(out_dir / "cell_transition_probabilities.csv", index=False)
    pd.DataFrame({"state": state_labels, "reversibility_score": reversibility}).to_csv(
        out_dir / "cell_states.csv",
        index=False,
    )
    comparison_frame = _results_to_frame(comparison)
    comparison_frame.to_csv(out_dir / "condition_differential_edges.csv", index=False)
    pd.DataFrame(latent).to_csv(out_dir / "latent_embedding.csv", index=False)
    if score_frame is not None:
        score_frame.to_csv(out_dir / "state_annotation_scores.csv", index=False)
    if exhaustion_risk is not None:
        exhaustion_risk.to_csv(out_dir / "exhaustion_risk.csv", index=False)
    if patient_tri is not None and not patient_tri.empty:
        patient_tri.to_csv(out_dir / "patient_level_tri.csv", index=False)
    if patient_summary is not None and not patient_summary.empty:
        patient_summary.to_csv(out_dir / "response_association.csv", index=False)
    if baseline_summary is not None and not baseline_summary.empty:
        baseline_summary.to_csv(out_dir / "baseline_comparison.csv", index=False)

    summary = {
        "n_cells": int(len(state_labels)),
        "modalities": sorted(modalities.keys()),
        "states": sorted(pd.Index(state_labels).astype(str).unique().tolist()),
        "condition1": analysis_cfg["condition1"],
        "condition2": analysis_cfg["condition2"],
        "tri": float(tri),
        "used_atac_directional_prior": bool(directional_priors),
        "n_patients": None if "patient_ids" not in dataset else int(pd.Index(dataset["patient_ids"]).nunique()),
        "predictor_cv_auc": None if predictor is None else predictor.cv_auc_,
        "output_directory": str(out_dir.resolve()),
    }
    with open(out_dir / "summary.json", "w", encoding="utf-8") as handle:
        json.dump(summary, handle, indent=2, ensure_ascii=False)
    write_markdown_report(summary, comparison_frame, out_dir, patient_summary, baseline_summary)

    if output_cfg.get("save_plots", True):
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        if isinstance(graphs, dict):
            for condition, graph in graphs.items():
                fig, ax = plt.subplots(figsize=(6, 5))
                plot_state_graph(graph, ax=ax, title=f"State graph: {condition}")
                fig.tight_layout()
                fig.savefig(out_dir / f"state_graph_{condition}.png", dpi=180)
                plt.close(fig)
        else:
            fig, ax = plt.subplots(figsize=(6, 5))
            plot_state_graph(graphs, ax=ax, title="State graph")
            fig.tight_layout()
            fig.savefig(out_dir / "state_graph.png", dpi=180)
            plt.close(fig)

        fig, ax = plt.subplots(figsize=(8, 5))
        plot_condition_differences(comparison, ax=ax)
        fig.tight_layout()
        fig.savefig(out_dir / "condition_differences.png", dpi=180)
        plt.close(fig)

    return {
        "summary": summary,
        "latent": latent,
        "state_labels": state_labels,
        "transition": transition,
        "comparison": comparison,
        "graphs": graphs,
        "reversibility": reversibility,
        "exhaustion_risk": exhaustion_risk,
        "patient_tri": patient_tri,
        "patient_summary": patient_summary,
        "baseline_summary": baseline_summary,
    }
