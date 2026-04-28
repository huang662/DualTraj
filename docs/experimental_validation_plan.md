# DualTraj Experimental Validation Plan

This document scopes the minimum external validation package that would most effectively strengthen a Nature Communications submission.

## Goal

Provide one orthogonal validation that tests whether a computationally inferred reversal signal corresponds to measurable biological state remodeling.

## Preferred route: focused immunotherapy validation

### Candidate system

- Basal cell carcinoma branch of `GSE123813`, where cohort-level TRI is negative and clonotype support is strongest.

### Minimal validation experiment

1. Select a small set of clonotypes or phenotypic bins linked to negative clone-level TRI.
2. Define a compact marker panel spanning activation, memory and exhaustion.
3. Validate post-treatment enrichment of activation/memory-like markers and depletion of exhaustion-like markers by flow cytometry, CyTOF or CITE-seq in an independent cohort.

### Minimum readouts

- Frequency shift in activated-like and exhausted-like bins pre versus post treatment.
- If clonotype tracking is possible, enrichment of reversal-supportive clones inside the activated/memory-like post-treatment compartment.

## Secondary route: controlled in vitro reversal model

### Candidate system

- T-cell exhaustion and checkpoint-reversal culture with `anti-CD3/CD28` stimulation followed by rescue perturbation.

### Minimum experiment

1. Generate pre-rescue and post-rescue single-cell RNA or multiome profiles.
2. Treat the pre/post intervention labels as known ground truth.
3. Confirm that DualTraj returns a negative TRI and that inferred reverse-supportive cells recover effector-associated signatures.

## Lowest-cost orthogonal fallback

- Use external bulk ATAC-seq, ChIP-seq or public motif activity resources to validate the HTAN AP-1-centered remodeling axis recovered by direct `chromVAR` motif deviations.

## Why this matters most

- It addresses the single most likely NC reviewer objection: that all current conclusions are computational.
- It converts TRI from a plausible summary statistic into a biologically anchored readout.
