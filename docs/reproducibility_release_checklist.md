# Reproducibility Release Checklist

This checklist is intended for the public repository and submission package stage.

## Code release

1. Push the `dualtraj/`, `scripts/`, `configs/`, `examples/`, `docs/` and `tests/` directories to the public repository.
2. Tag the release used for manuscript submission.
3. Archive the tagged release on Zenodo and mint a DOI.

## Environment

1. Export the Python environment using `environment.yml`.
2. Record the R runtime and package versions used for Monocle2 and HTAN motif analysis.
3. Add any cohort-specific external dependencies or access requirements, including Synapse certification for HTAN `Level 4` ATAC objects.

## Data provenance

1. Document the accession, file names and parsing entry points for `GSE123813`, `GSE179994`, `GSE154873`, the two public 10x PBMC multiome datasets and `HTAN_NB_2025`.
2. Preserve all response-annotation source tables and curation notes.
3. Distinguish clearly between public raw resources and locally generated manuscript-ready derivatives.

## Workflow

1. Provide one end-to-end tutorial from public input files to TRI output.
2. Document the benchmark commands used for real cohorts, simulation validation, HTAN ATAC summaries and motif deviation analysis.
3. Record which outputs are computationally expensive and which can be regenerated quickly.

## Submission package

1. Finalize figure panels and legends.
2. Finalize author metadata and contribution statements.
3. Add a public code-availability URL and Zenodo DOI to the manuscript.
