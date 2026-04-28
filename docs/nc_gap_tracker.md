# DualTraj Nature Communications Gap Tracker

This document translates the latest external review into an execution tracker for the current project. Items are split into tasks that are feasible inside the current workspace and tasks that require new data, wet-lab support or external collaboration.

## P0: Submission-critical

| Item | Current status | Actionability | Current owner path |
|------|----------------|---------------|--------------------|
| Orthogonal biological validation | Package staged, no wet-lab execution yet | Mixed | Public orthogonal validation bundle prepared; wet-lab remains external |
| Patient-level statistical inference | Completed for current cohorts | Local | Patient-block bootstrap, patient-block permutation null and effective patient counts now exported |
| CellRank v2 depth comparison | Improved but not exhaustive | Local | TRI-wrapper comparison now uses CellRank ConnectivityKernel state mass and scope notes |
| Clinical biomarker framing | Needs tightening | Local | Recast response analyses as exploratory unless a larger cohort is added |
| Patient-level power analysis | Newly addressed | Local | Required-sample-size estimates now quantify why current response analyses remain exploratory |

## P1: High-value manuscript upgrades

| Item | Current status | Actionability | Current owner path |
|------|----------------|---------------|--------------------|
| Reproducibility package | Improved | Local | Environment export, workflow notes, release checklist and end-to-end public notebook added |
| Public release metadata | Newly addressed | Local | `CITATION.cff`, Zenodo metadata placeholder and GitHub/Zenodo release guide added |
| Hand-crafted state harmonization concern | Partially addressed | Local | Keep current sensitivity analysis and add clearer continuous-state future framing |
| Multiome integration depth | Improved but still lightweight | Local | HTAN donor-level ATAC-prior effect now demonstrated on the public RNA anchor; joint latent modeling still absent |
| Scalability beyond 8k cells | Partial | Local | Add convergence/subsampling rationale and, if feasible, extend profiling |

## P2: Strategic but optional before first submission

| Item | Current status | Actionability | Current owner path |
|------|----------------|---------------|--------------------|
| RNA velocity relationship | Not addressed | Local | Add discussion or exploratory concordance analysis in one cohort |
| Additional immunotherapy cohort | Improved | Mixed | `GSE120575` is now registered, metadata parsing is scripted, the TPM loader is functional, and a first large-cohort exploratory run has been completed |
| Spatial or interactive layer | Not started | Optional | Post-submission or revision-stage upgrade |

## External dependencies

- Wet-lab validation of TRI or clone-level reversal.
- Access to larger, response-annotated immunotherapy cohorts if a stronger biomarker claim is desired.
- Optional collaboration for orthogonal protein-level or functional validation.

## Local next actions

1. Fold the deeper CellRank scope comparison and capability contrast into manuscript benchmarking language.
2. Keep response sections explicitly exploratory and cite the new patient-level power analysis.
3. Decide whether to extend the CellRank comparison to larger cohorts or retain the current scope note.
4. Use the external validation bundle as the non-wet-lab orthogonal package for submission and revision planning.
5. Replace placeholder GitHub and Zenodo metadata before public release.
