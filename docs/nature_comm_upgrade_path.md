# Toward Nature Communications Level

## Already implemented

- executable package with tested end-to-end pipeline
- bidirectional graph and TRI statistics
- patient-level TRI export
- baseline comparison framework
- dataset registry with verified GEO accessions
- automated figures, tables, and markdown report

## Remaining high-priority upgrades

1. Replace lightweight integration with `scvi-tools` backends when multiome data are available.
2. Add true trajectory baselines:
   - CellRank
   - scVelo
   - Palantir
   - Monocle3
3. Add clone-aware validation for `GSE123813` and `GSE179994`.
4. Add patient-level response modeling:
   - logistic regression on TRI
   - bootstrap confidence intervals
   - AUROC for response prediction
5. Add at least three public real-cohort reproductions.
6. Add manuscript-grade figures and supplementary notebooks.

## Practical interpretation

The current codebase is now strong enough for method development, ablation work, and the first real-data analyses. It is not yet a finished Nature Communications submission package, but it has crossed the line from concept prototype to reproducible research framework.
