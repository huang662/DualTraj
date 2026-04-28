from pathlib import Path
import sys

PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import dualtraj as dt


def main():
    dataset = dt.benchmarking.simulate_bidirectional_dataset()

    latent = dt.pp.integrate_modalities({"rna": dataset["rna"], "atac": dataset["atac"]})
    states, _ = dt.pp.annotate_states(
        dataset["rna"],
        {
            "Activated": ["IFNG", "TNF"],
            "Exhausted": ["PDCD1", "HAVCR2"],
            "Memory": ["TCF7", "CCR7"],
        },
    )
    rna_prob = dt.core.compute_neighbor_transition_probabilities(latent, states)
    atac_prob = dt.core.compute_program_transition_probabilities(
        dataset["atac"],
        {
            "Activated": ["BATF", "IRF4"],
            "Exhausted": ["TOX", "NR4A1"],
            "Memory": [],
        },
    )
    transition = dt.core.integrate_transition_probabilities(
        {"rna": rna_prob, "atac": atac_prob},
        {"rna": 0.5, "atac": 0.5},
    )
    graphs = dt.core.build_bidirectional_state_graph(states, transition, dataset["conditions"])
    comparison = dt.differential.compare_conditions(transition, states, dataset["conditions"], "pre", "post", 200)
    tri = dt.TRI(comparison, ("Activated", "Exhausted"), ("Exhausted", "Activated"))
    benchmark = dt.benchmarking.evaluate_transition_recovery(
        comparison,
        ("Activated", "Exhausted"),
        ("Exhausted", "Activated"),
    )

    print("Conditions:", list(graphs))
    print("TRI:", round(tri, 4))
    print("Benchmark:", benchmark)


if __name__ == "__main__":
    main()
