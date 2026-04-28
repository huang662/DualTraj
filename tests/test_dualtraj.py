import numpy as np
from pathlib import Path

import dualtraj as dt


def test_end_to_end_pipeline():
    dataset = dt.benchmarking.simulate_bidirectional_dataset(n_cells=120, reverse_fraction=0.4)
    latent = dt.pp.integrate_modalities({"rna": dataset["rna"], "atac": dataset["atac"]}, n_components=5)
    assert latent.shape == (120, 5)

    labels, _ = dt.pp.annotate_states(
        dataset["rna"],
        {
            "Activated": ["IFNG", "TNF"],
            "Exhausted": ["PDCD1", "HAVCR2"],
            "Memory": ["TCF7", "CCR7"],
        },
    )
    assert len(labels) == 120

    rna_prob = dt.core.compute_neighbor_transition_probabilities(latent, labels, n_neighbors=10)
    atac_prob = dt.core.compute_program_transition_probabilities(
        dataset["atac"],
        {
            "Activated": ["BATF", "IRF4"],
            "Exhausted": ["TOX", "NR4A1"],
            "Memory": [],
        },
    )
    transition = dt.core.integrate_transition_probabilities({"rna": rna_prob, "atac": atac_prob})
    np.testing.assert_allclose(transition.sum(axis=1).to_numpy(), np.ones(120))

    graphs = dt.core.build_bidirectional_state_graph(labels, transition, dataset["conditions"])
    assert set(graphs.keys()) == {"pre", "post"}

    comparison = dt.differential.compare_conditions(
        transition,
        labels,
        dataset["conditions"],
        "pre",
        "post",
        n_permutations=50,
    )
    tri = dt.TRI(comparison, ("Activated", "Exhausted"), ("Exhausted", "Activated"))
    assert np.isfinite(tri)

    directional_prior = dt.core.compute_directional_score_transition_probabilities(
        np.linspace(-2, 2, 120),
        {"Activated": -1.0, "Exhausted": 1.0, "Memory": 0.0},
    )
    adjusted = dt.core.integrate_transition_probabilities(
        {"rna": rna_prob, "atac": atac_prob},
        multiplicative_priors={"directional": directional_prior},
    )
    np.testing.assert_allclose(adjusted.sum(axis=1).to_numpy(), np.ones(120))
    assert adjusted.iloc[-1]["Exhausted"] > adjusted.iloc[0]["Exhausted"]


def test_index_aligned_directional_prior_changes_probabilities():
    import pandas as pd

    latent = pd.DataFrame([[0.0], [1.0], [2.0], [3.0]], index=["c1", "c2", "c3", "c4"])
    labels = np.array(["Veh", "Veh", "E2", "E2"], dtype=object)
    base = dt.core.compute_neighbor_transition_probabilities(latent, labels, n_neighbors=2, distance_weighted=False)
    prior = dt.core.compute_directional_score_transition_probabilities(
        pd.Series([-1.0, -0.5, 0.5, 1.0], index=latent.index),
        {"Veh": -1.0, "E2": 1.0},
        scale=2.0,
    )
    integrated = dt.core.integrate_transition_probabilities(
        {"rna": base},
        multiplicative_priors={"atac_directional": prior},
        prior_weights={"atac_directional": 1.0},
    )
    assert integrated.loc["c1", "Veh"] > base.loc["c1", "Veh"]
    assert integrated.loc["c4", "E2"] > base.loc["c4", "E2"]


def test_atac_fate_predictor():
    dataset = dt.benchmarking.simulate_bidirectional_dataset(n_cells=150)
    predictor = dt.prediction.ATACFatePredictor(target_state="Exhausted")
    predictor.fit(dataset["atac"], dataset["states"], candidate_features=["TOX", "NR4A1", "BATF", "IRF4"])
    risk = predictor.predict_proba(dataset["atac"])
    assert risk.shape == (150,)
    assert np.all((risk >= 0.0) & (risk <= 1.0))


def test_pipeline_run(tmp_path: Path):
    config = dt.pipeline.load_analysis_config()
    config["input"]["simulated"]["n_cells"] = 120
    config["analysis"]["n_permutations"] = 50
    config["output"]["directory"] = str(tmp_path / "run")
    result = dt.pipeline.run_analysis(config)
    assert np.isfinite(result["summary"]["tri"])
    assert (tmp_path / "run" / "summary.json").exists()
    assert (tmp_path / "run" / "report.md").exists()
    assert (tmp_path / "run" / "condition_differential_edges.csv").exists()
    assert (tmp_path / "run" / "patient_level_tri.csv").exists()
    assert (tmp_path / "run" / "baseline_comparison.csv").exists()


def test_dataset_registry_and_patient_level_metrics():
    registry = dt.data.list_datasets()
    assert any(item["accession"] == "GSE179994" for item in registry)
    assert any(item["accession"] == "GSE120575" for item in registry)
    dataset = dt.benchmarking.simulate_bidirectional_dataset(n_cells=120)
    latent = dt.pp.integrate_modalities({"rna": dataset["rna"], "atac": dataset["atac"]}, n_components=5)
    labels = dataset["states"]
    rna_prob = dt.core.compute_neighbor_transition_probabilities(latent, labels, n_neighbors=10)
    atac_prob = dt.core.compute_program_transition_probabilities(
        dataset["atac"],
        {"Activated": ["BATF", "IRF4"], "Exhausted": ["TOX", "NR4A1"], "Intermediate": []},
    )
    transition = dt.core.integrate_transition_probabilities({"rna": rna_prob, "atac": atac_prob})
    patient_tri = dt.differential.compute_patient_level_tri(
        transition,
        labels,
        dataset["conditions"],
        dataset["patient_ids"],
        ("Activated", "Exhausted"),
        ("Exhausted", "Activated"),
    )
    assert not patient_tri.empty
    patient_boot = dt.stats.bootstrap_tri_by_patient(
        transition,
        labels,
        dataset["conditions"],
        dataset["patient_ids"],
        ("Activated", "Exhausted"),
        ("Exhausted", "Activated"),
        n_bootstrap=40,
        random_state=0,
    )
    assert not patient_boot.empty
    assert np.isfinite(patient_boot.attrs["ci_lower"])
    patient_null = dt.stats.patient_block_permutation_null(
        transition,
        labels,
        dataset["conditions"],
        dataset["patient_ids"],
        ("Activated", "Exhausted"),
        ("Exhausted", "Activated"),
        n_permutations=80,
        random_state=0,
    )
    assert not patient_null.empty
    assert 0.0 <= patient_null.attrs["p_value"] <= 1.0
    assert dt.stats.effective_paired_patients(dataset["conditions"], dataset["patient_ids"]) > 0


def test_realdata_helpers():
    labels = dt.realdata.harmonize_state_labels(["Tex", "CD8_act", "Naive", "Treg"])
    assert labels.tolist() == ["Exhausted", "Activated", "Memory", "Intermediate"]

    obs = np.array(
        [
            ["cell1", "pre", "Activated"],
            ["cell2", "post", "Exhausted"],
            ["cell3", "pre", "Activated"],
        ],
        dtype=object,
    )
    import pandas as pd

    obs_df = pd.DataFrame(obs, columns=["cell_id", "condition", "state"]).set_index("cell_id")
    clone_table = pd.DataFrame({"cell_id": ["cell1", "cell2", "cell3"], "clone_id": ["c1", "c1", "c2"]})
    summary = dt.realdata.compute_clone_transition_support(obs_df, clone_table)
    assert "supports_longitudinal_tracking" in summary.columns


def test_clone_reversal_and_response_comparison_helpers():
    import pandas as pd

    obs_df = pd.DataFrame(
        {
            "cell_id": ["cell1", "cell2", "cell3", "cell4"],
            "condition": ["pre", "post", "pre", "post"],
            "harmonized_state": ["Activated", "Activated", "Exhausted", "Exhausted"],
        }
    ).set_index("cell_id")
    transition = pd.DataFrame(
        {
            "Activated": [0.2, 0.1, 0.7, 0.6],
            "Exhausted": [0.6, 0.3, 0.2, 0.4],
        },
        index=obs_df.index,
    )
    clone_table = pd.DataFrame({"cell_id": ["cell1", "cell2", "cell3", "cell4"], "clone_id": ["c1", "c1", "c2", "c2"]})
    reversal = dt.realdata.compute_clone_reversal_support(
        obs_df,
        transition,
        clone_table,
        state_column="harmonized_state",
        condition_column="condition",
        forward_edge=("Activated", "Exhausted"),
        reverse_edge=("Exhausted", "Activated"),
    )
    assert "clone_tri" in reversal.columns
    assert reversal["supports_reversal"].dtype == bool

    tri_table = pd.DataFrame({"patient_id": ["p1", "p2", "p3", "p4"], "tri": [0.2, 0.1, -0.2, -0.1]})
    response_table = pd.DataFrame(
        {"patient_id": ["p1", "p2", "p3", "p4"], "best_response": ["Responder", "Responder", "NonResponder", "NonResponder"]}
    )
    comparison = dt.stats.compare_response_groups(
        tri_table,
        response_table,
        entity_column="patient_id",
        response_column="best_response",
        group_a="Responder",
        group_b="NonResponder",
        n_permutations=200,
        random_state=0,
    )
    assert comparison["delta_mean"] > 0
    assert 0.0 <= comparison["p_value"] <= 1.0


def test_htan_anchor_helpers():
    import pandas as pd

    annotated = pd.DataFrame(
        {
            "donor_id": ["d1", "d1", "d1", "d1", "d2", "d2", "d2", "d2"],
            "Time_Point": ["DX", "DX", "PTX", "PTX", "DX", "DX", "PTX", "PTX"],
            "cell_state": [
                "IL18+Macro",
                "CCL4+Macro",
                "CCL4+Macro",
                "CCL4+Macro",
                "IL18+Macro",
                "VCAN+Macro",
                "VCAN+Macro",
                "VCAN+Macro",
            ],
            "immunosuppr_score1": [0.1, 0.2, 0.4, 0.5, 0.1, 0.2, 0.4, 0.5],
            "agiogenesis_score1": [0.1, 0.2, 0.3, 0.3, 0.0, 0.1, 0.2, 0.2],
            "clinical_response": ["Complete", "Complete", "Complete", "Complete", "Partial", "Partial", "Partial", "Partial"],
            "Outcome": ["Alive"] * 8,
            "response_group": ["Complete"] * 4 + ["Non-complete"] * 4,
        }
    )
    summary, state_summary, patient_scores, response_summary = dt.realdata.summarize_htan_nb2025_clinical_anchor(annotated)
    assert summary["n_cells"] == 8
    assert summary["n_paired_donors"] == 2
    assert not state_summary.empty
    assert not patient_scores.empty
    assert set(response_summary["metric"]) >= {
        "delta_immunosuppressive",
        "delta_angiogenesis",
        "delta_IL18+Macro",
        "delta_CCL4+Macro",
    }


def test_htan_scatac_manifest_access_annotation(monkeypatch):
    import pandas as pd

    manifest = pd.DataFrame(
        {
            "synapseId": ["syn1", "syn2"],
            "Filename": ["file1.rds", "file2.rds"],
        }
    )

    def fake_bundle(entity_id):
        return {
            "entity": {"name": f"{entity_id}.rds", "parentId": "parent", "dataFileHandleId": f"fh-{entity_id}"},
            "permissions": {
                "canView": True,
                "canDownload": False,
                "canPublicRead": True,
                "isCertificationRequired": True,
            },
            "restrictionInformation": {
                "restrictionLevel": "OPEN",
                "hasUnmetAccessRequirement": False,
            },
        }

    monkeypatch.setattr(dt.realdata.htan, "fetch_synapse_entity_bundle", fake_bundle)
    annotated = dt.realdata.annotate_scatac_manifest_with_synapse_access(manifest)
    assert "synapse_file_handle_id" in annotated.columns
    assert annotated["synapse_can_view"].all()
    assert not annotated["synapse_can_download"].any()


def test_peak_to_gene_annotation_helper():
    import pandas as pd

    refflat = pd.DataFrame(
        {
            "gene_name": ["GENE1", "GENE2"],
            "transcript_id": ["tx1", "tx2"],
            "chrom": ["chr1", "chr1"],
            "strand": ["+", "-"],
            "tx_start": [1000, 5000],
            "tx_end": [2000, 6500],
            "cds_start": [1100, 5100],
            "cds_end": [1900, 6400],
            "exon_count": [1, 1],
            "exon_starts": ["1000,", "5000,"],
            "exon_ends": ["2000,", "6500,"],
        }
    )
    annotated = dt.stats.annotate_peaks_to_nearest_gene(["chr1-900-1100", "chr1-6200-6300"], refflat)
    assert annotated.loc[0, "nearest_gene"] == "GENE1"
    assert annotated.loc[0, "context"] == "promoter"
    assert annotated.loc[1, "nearest_gene"] == "GENE2"
