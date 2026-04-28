# Clinical Longitudinal Multiome Candidates

## Why this file exists

The current DualTraj manuscript now includes:

- real immunotherapy RNA/TCR cohorts with patient-level TRI
- tumor-derived same-cell RNA+ATAC multiome validation
- orthogonal immune same-cell RNA+ATAC multiome validation

The main remaining multiome gap is narrower:

> a patient tumor cohort with longitudinal or therapy-linked design and multimodal RNA+ATAC profiling that can be ingested reproducibly.

This document records the best current candidates and the exact reason each one is or is not already integrated.

## Candidate 1: HTAN high-risk neuroblastoma longitudinal atlas

- Identifier: `HTAN_NB_2025`
- Primary paper: Nature Genetics 2025
- Title: `Longitudinal single-cell multiomic atlas of high-risk neuroblastoma reveals chemotherapy-induced tumor microenvironment rewiring`
- Link: `https://www.nature.com/articles/s41588-025-02158-6`
- HTAN portal: `https://humantumoratlas.org/publications/hta4_2025_nature-genetics_wenbao-yu`
- CELLxGENE collection: `https://cellxgene.cziscience.com/collections/cee845e3-ec04-4781-9e2a-28734bb4f7ba`

### Why it matters

- patient-matched diagnosis and post-therapy design
- tumor-derived clinical material
- transcriptomic and epigenomic profiling in the same study
- directly aligned with the “therapy-linked longitudinal multiome” gap in DualTraj

### What is now integrated

- the public CELLxGENE collection API was resolved programmatically
- the macrophage `h5ad` asset was downloaded and parsed locally
- supplementary tables from the Nature Genetics paper were downloaded and linked to the CELLxGENE sample identifiers
- `biospecimen -> DX/PTX` and `patient -> response` mappings were standardized into local CSV files
- a clinical longitudinal RNA anchor analysis now runs reproducibly on `14,344` macrophages from `22` donors with `20` paired DX/PTX donors
- the HTAN data portal's backing ClickHouse catalog was queried directly to standardize the `scATAC-seq` manifest for the same publication
- `42` sample-level `Level 3` `matrix.rds` objects and `3` integrated `Level 4` `Seurat/Signac` objects were linked to biospecimen and patient metadata
- the corresponding `scRNA-seq` `Level 3` processed inventory was standardized and matched against the `scATAC-seq` manifest
- `40` unique biospecimens from `20` donors now have matched processed `scRNA` and `scATAC` assets, including `13` donors with both `DX` and `PTX` coverage in the matched layer
- the three key `Level 4` objects were resolved to public Synapse entity pages, authenticated through Synapse Certified User access and downloaded locally
- standardized metadata export from the downloaded `Level 4` objects confirms overlap with `35` matched biospecimens from `20` patients, including `12` patients with direct `DX/PTX` coverage inside the integrated ATAC objects
- two downloaded integrated objects already carry explicit cell annotation columns, including broad TME labels such as `Macrophage`, `T_Cell`, `Fibroblast`, `Endothelial` and `B_Cell`
- a first paired peak-level ATAC summary now runs reproducibly in the annotated integrated object, covering `6,598` matched macrophage cells and `1,823` matched T cells from `12` paired patients
- this ATAC summary yields `379` nominally changing macrophage peaks and `122` nominally changing T-cell peaks in paired `PTX - DX` analysis, plus patient-level ATAC remodeling scores

### What is still missing

- the current repository now supports a clinical longitudinal RNA anchor, a fully standardized `snATAC-seq` manifest and downloaded integrated `Level 4` `scATAC-seq` objects from the same study
- the strongest remaining gap is no longer access or basic peak-level summarization, but regulatory interpretation from the downloaded ATAC objects into the DualTraj transition model
- we have not yet propagated motif-level or peak-to-gene linked ATAC features from these objects into the full condition-differential trajectory analysis

### Recommended next step

1. Extend the current HTAN loader so it accepts the downloaded paired `snRNA` and integrated `snATAC` objects linked by patient and treatment timepoint.
2. Upgrade the current peak-level ATAC summary into a more interpretable “matched-modality longitudinal validation” analysis:
   - RNA-derived state shifts
   - ATAC-derived regulatory shifts
   - motif or peak-to-gene interpretation
   - patient-level condition differential summary
3. Decide whether the manuscript should present the HTAN matched-modality layer as a main Results figure or as a late-stage external validation panel.

## Candidate 2: current tumor-derived same-cell multiome validation

- Identifier: `GSE154873`
- Link: `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE154873`

### Why it is already integrated

- public processed RNA and ATAC matrices are directly downloadable
- same-cell multiome design
- treatment versus control labels are explicit
- cross-cell-line external validation is easy to reproduce

### Why it does not fully close the clinical gap

- cell-line system rather than patient tumors
- treatment-linked but not longitudinal patient tissue
- ideal as mechanistic multimodal support, not final clinical longitudinal proof

## Candidate 3: current PBMC same-cell multiome validation

- Source: public 10x PBMC multiome datasets

### Role in the manuscript

- orthogonal immune-state validation of the ATAC component
- strengthens transferability of the multimodal predictor

### Limitation

- not tumor-derived
- not clinical
- not longitudinal

## Practical manuscript position after current work

The project has moved from:

- no multimodal evidence

to:

- tumor-derived same-cell multimodal evidence
- immune same-cell multimodal orthogonal evidence
- clear identification of the strongest currently known clinical longitudinal multiomic extension cohort

## Honest status

The strongest next dataset is no longer a hypothetical target. `HTAN_NB_2025` is now integrated at four levels: a runnable clinical longitudinal RNA anchor, a standardized `scATAC-seq` manifest covering `42` sample-level matrices plus `3` integrated objects, downloaded `Level 4` integrated ATAC objects with `35` matched biospecimens and `12` paired `DX/PTX` patients already confirmed, and a first paired peak-level regulatory summary in macrophage and T-cell compartments. The remaining gap is no longer discovery, metadata mapping, data access or basic differential accessibility. It is biologically interpretable multimodal integration of the downloaded ATAC programs.
