# DualTraj

`DualTraj` is a practical prototype for modeling bidirectional and reversible cell-state transitions from single-cell multi-omic data.

This first implementation focuses on:

- modality integration into a shared latent space
- marker-based state annotation
- bidirectional state graph construction
- multimodal transition probability integration
- condition-differential trajectory analysis
- trajectory reversal index (TRI)
- ATAC-driven fate prediction
- executable end-to-end pipeline with exported reports

## Install

```bash
pip install -e .
```

## Quick start

```python
import numpy as np
import pandas as pd
import dualtraj as dt

rna = pd.DataFrame(
    np.random.randn(120, 6),
    columns=["PDCD1", "HAVCR2", "IFNG", "TNF", "TCF7", "CCR7"],
)
atac = pd.DataFrame(
    np.random.randn(120, 4),
    columns=["TOX", "NR4A1", "BATF", "IRF4"],
)
conditions = np.array(["pre"] * 60 + ["post"] * 60)

latent = dt.pp.integrate_modalities({"rna": rna, "atac": atac})
states, _ = dt.pp.annotate_states(
    rna,
    {
        "Activated": ["IFNG", "TNF"],
        "Exhausted": ["PDCD1", "HAVCR2"],
        "Memory": ["TCF7", "CCR7"],
    },
)
rna_prob = dt.core.compute_neighbor_transition_probabilities(latent, states)
atac_prob = dt.core.compute_program_transition_probabilities(
    atac,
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
graphs = dt.core.build_bidirectional_state_graph(
    states,
    transition,
    conditions=conditions,
)
results = dt.differential.compare_conditions_from_graphs(graphs, "pre", "post")
tri = dt.TRI(results, ("Activated", "Exhausted"), ("Exhausted", "Activated"))
print(tri)
```

## Run the full workflow

```bash
python -m dualtraj.pipeline.cli --config configs/simulated_pipeline.json
```

This writes analysis outputs to `outputs/simulated_pipeline/`:

- `summary.json`
- `report.md`
- `cell_transition_probabilities.csv`
- `cell_states.csv`
- `condition_differential_edges.csv`
- `latent_embedding.csv`
- `state_graph_pre.png`
- `state_graph_post.png`
- `condition_differences.png`

## Input modes

- `simulated`: built-in bidirectional benchmark generator
- `csv`: RNA, ATAC, protein, and metadata tables
- `anndata`: RNA matrix plus `.obs` metadata via `scanpy`

If metadata includes `patient_id` and `response`, the pipeline also exports patient-level TRI and response-stratified summaries.

## Tutorial notebook

An end-to-end public-cohort example is available in:

- `tutorials/01_gse123813_bcc_end_to_end.ipynb`

This notebook runs the `GSE123813_BCC` workflow and inspects exported TRI and baseline outputs.

## Reproducibility and release assets

Submission-facing reproducibility files are included in the repository:

- `environment.yml`
- `CITATION.cff`
- `docs/reproducibility_release_checklist.md`
- `docs/github_zenodo_release_guide.md`
- `docs/zenodo_release_metadata.json`

The current package is ready for GitHub release preparation and Zenodo archiving, but placeholder repository metadata should be replaced before public deposition.

## Batch benchmark

```python
import dualtraj as dt

frame = dt.benchmarking.run_simulation_grid(
    reverse_fractions=(0.1, 0.3, 0.5),
    n_repeats=3,
)
print(frame)
```

## Current scope

This repository is a research-ready prototype rather than a finalized journal package. It gives you a clean software spine for:

- rapid method iteration
- benchmarking on simulated data
- plugging in stronger encoders such as scVI, MultiVI, MOFA+, or WNN
- adding patient-level and clone-aware analysis later

## Verified public cohort registry

The package now includes a small registry of verified GEO cohorts, including:

- `GSE123813` for paired BCC immunotherapy scRNA + TCR
- `GSE179994` for temporal NSCLC anti-PD-1 scRNA + TCR
- `GSE200218` for melanoma metastasis single-cell atlas generalization
