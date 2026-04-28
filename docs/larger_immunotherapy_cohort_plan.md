# Larger Public Immunotherapy Cohort Plan

This document tracks the next cohort upgrade intended to move DualTraj's response layer beyond a purely exploratory footing.

## Selected cohort

- Cohort: `GSE120575`
- Source: `Sade-Feldman et al.` melanoma immune checkpoint therapy scRNA-seq
- GEO: <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE120575>

## Why this cohort

- Larger than the current paired-response cohorts already in the project.
- Public GEO supplements expose per-cell `patient`, `response`, and `therapy` fields.
- Includes both baseline and on-treatment biopsies across immune checkpoint-treated melanoma patients.
- Has already been reused repeatedly in responder versus non-responder melanoma literature, which lowers curation risk.

## Current public structure

- `48` tumor samples
- `32` patients
- `16,291` immune cells
- `11` patients with both `Pre` and `Post` sampling
- `28` patients have a single patient-level response label after GEO parsing, while `4` patients are `Mixed`
- Therapies include `anti-PD1`, `anti-CTLA4`, and `anti-CTLA4+PD1`
- Paired therapy subsets currently visible in GEO metadata:
  - `anti-PD1`: `5` paired patients
  - `anti-CTLA4+PD1`: `4` paired patients

## Immediate integration scope

1. Register the cohort in `dualtraj.data.registry`.
2. Parse GEO cell metadata into a DualTraj-ready metadata table.
3. Add a loader for the public TPM matrix plus parsed metadata.
4. Create a config template for future cohort-specific analyses.
5. Keep response analyses exploratory unless a cleaner therapy-restricted or larger paired subset is assembled.

## Current local status

- Registered in `dualtraj.data.registry`
- Metadata parser implemented in `scripts/prepare_gse120575_metadata.py`
- Loader scaffold added as `dualtraj.realdata.load_gse120575_tcells`
- Parsed local outputs now include:
  - `GSE120575_cell_metadata.csv.gz`
  - `GSE120575_sample_summary.csv`
  - `GSE120575_patient_response.csv`
  - `GSE120575_sample_response.csv`
- Full public TPM matrix is now downloaded locally and the reader has been verified on the full cohort
- First exploratory benchmark run completed on a `12,000`-cell stratified subset
  - `TRI = 0.0206`
  - patient-block null `P = 0.38`
  - strict-response comparison used `2` responder and `6` non-responder patients after mixed-label exclusion

## Recommended analysis strategy

- Primary scope:
  - Use the full cohort as a large public melanoma response resource.
  - Treat condition as `pre` versus `post`.
  - Treat response as a patient-level exploratory outcome.
- Preferred sensitivity analysis:
  - Repeat on the `anti-PD1` subset only.
  - Compare with the `anti-CTLA4+PD1` subset where paired patients exist.
- Narrative constraint:
  - Avoid claiming definitive biomarker performance from this cohort alone.
  - Use it to strengthen generalizability and response-aware trend assessment.

## Remaining challenges

- The cohort is only partially paired.
- Therapy is heterogeneous.
- GEO provides TPM rather than raw UMI counts.
- The cell metadata sheet does not include ready-made TCR matching.

## Exit criteria for “integrated”

- Metadata parsed and saved locally.
- Loader tested on the public TPM matrix.
- Template config prepared.
- A cohort-specific prep note documents therapy and pairing structure.
