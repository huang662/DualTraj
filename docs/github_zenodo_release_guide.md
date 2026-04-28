# GitHub and Zenodo release guide

## Goal

Prepare a public software release that satisfies the practical reproducibility expectations of a methods-oriented journal submission.

## Minimal release package

1. Push the repository to a public GitHub repository.
2. Confirm that `README.md`, `environment.yml`, `CITATION.cff`, and the tutorial notebook are present.
3. Tag a submission-facing release such as `v0.2.0`.
4. Link GitHub to Zenodo and archive the release.
5. Replace placeholder repository URLs and creator metadata in:
   - `CITATION.cff`
   - `docs/zenodo_release_metadata.json`
6. Add the resulting Zenodo DOI to the manuscript `Code availability` section.

## Recommended public artifacts

- The full `dualtraj/` source tree.
- `tutorials/01_gse123813_bcc_end_to_end.ipynb`
- `configs/real_cohort_templates/`
- `outputs/external_validation_bundle/README.md`
- `docs/reproducibility_release_checklist.md`

## Submission note

The current manuscript should not claim that a DOI already exists until the repository has actually been pushed and archived.
