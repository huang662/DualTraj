# Real Data Push Plan

## First cohort to operationalize

`GSE179994` is the cleanest first target for a real DualTraj analysis because it has:

- therapy-linked longitudinal design
- paired tumor biopsies
- public T-cell metadata
- paired scTCR files for later clonal validation

## Implemented support

- verified registry entry in `dualtraj.data`
- downloader for GEO supplementary files
- metadata preparation script:

```bash
python scripts/prepare_gse179994_metadata.py
```

- analysis template config:

`configs/real_cohort_templates/gse179994_template.json`

## Next real-data steps

1. Download metadata and TCR files.
2. Convert count matrices into CSV or AnnData format accepted by the pipeline.
3. Harmonize condition labels into `pre` and `post`.
4. Restrict to T cells or CD8/Tex-focused subsets.
5. Run patient-level TRI and compare responders vs non-responders.
6. Add clonotype revival validation from paired TCR data.
