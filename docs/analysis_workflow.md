# Analysis Workflow

## Purpose

This workflow turns the current `DualTraj` prototype into a reproducible analysis process instead of a collection of loose functions.

## End-to-end steps

1. Prepare input data.
   Supported modes:
   - simulated benchmark data
   - CSV matrices for RNA, ATAC, protein, and metadata
   - AnnData RNA input with condition labels in `.obs`

2. Define the analysis config.
   The main knobs are:
   - `markers`: state annotation programs
   - `programs`: ATAC or protein feature programs
   - `transition_weights`: modality integration weights
   - `forward_path` and `reverse_path`: TRI definition

3. Run the pipeline.

```bash
python -m dualtraj.pipeline.cli --config configs/simulated_pipeline.json
```

4. Inspect outputs.
   Generated files include:
   - `summary.json`
   - `cell_transition_probabilities.csv`
   - `cell_states.csv`
   - `condition_differential_edges.csv`
   - `latent_embedding.csv`
   - `state_graph_*.png`
   - `condition_differences.png`

## Recommended next research upgrades

- replace the lightweight integrator with `MultiVI` or `scVI`
- add clone-aware analysis for paired TCR data
- add patient-level TRI statistics
- add fair wrappers for CellRank, Monocle3, Palantir, and scVelo
- add real GEO download and preprocessing scripts
