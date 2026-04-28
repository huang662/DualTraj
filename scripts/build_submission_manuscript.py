from __future__ import annotations

from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    source = (PROJECT_ROOT / "manuscript" / "dualtraj_nc_draft.md").read_text(encoding="utf-8")
    legends = (PROJECT_ROOT / "manuscript" / "figures" / "figure_legends.md").read_text(encoding="utf-8")

    replacements = {
        "### DualTraj models reversible state transitions with a bidirectional trajectory framework (Fig. 1)": "### DualTraj models reversible state transitions with a bidirectional trajectory framework (Fig. 1A-D)",
        "### Simulation establishes TRI null calibration, directional sensitivity and effect-size tracking (Fig. 2)": "### Simulation establishes TRI null calibration, directional sensitivity and effect-size tracking (Fig. 2A-D)",
        "### Basal cell carcinoma data reveal trajectory reversal consistent with post-treatment immune-state recovery (Figs. 3, 4 and 5)": "### Basal cell carcinoma data reveal trajectory reversal consistent with post-treatment immune-state recovery (Fig. 3A-C, Fig. 4A-C and Fig. 5A-D)",
        "### A matched SCC branch from the same accession demonstrates disease-context heterogeneity (Figs. 3 and 5)": "### A matched SCC branch from the same accession demonstrates disease-context heterogeneity (Fig. 3A-C and Fig. 5A-D)",
        "### Longitudinal NSCLC data reveal mixed lesion-level response dynamics (Figs. 3 and 4)": "### Longitudinal NSCLC data reveal mixed lesion-level response dynamics (Fig. 3A-C and Fig. 4B-C)",
        "### A clinical longitudinal multimodal validation in the HTAN neuroblastoma atlas extends DualTraj beyond RNA-only cohorts (Fig. 7)": "### A clinical longitudinal multimodal validation in the HTAN neuroblastoma atlas extends DualTraj beyond RNA-only cohorts (Fig. 7A-D, Supplementary Fig. 5)",
        "### DualTraj produces competitive reverse-state summaries relative to reference trajectory baselines (Fig. 5; Supplementary Fig. 4)": "### DualTraj produces competitive reverse-state summaries relative to reference trajectory baselines (Fig. 5A-D; Supplementary Fig. 4)",
        "### Runtime and memory profiling indicate practical scalability for cohort-scale analyses (Supplementary Fig. 3)": "### Runtime and memory profiling indicate practical scalability for cohort-scale analyses (Supplementary Fig. 3A-B)",
    }
    for old, new in replacements.items():
        source = source.replace(old, new)

    insertions = [
        (
            "DualTraj fills a methodological gap between classical pseudotime methods and therapy-aware immune-state analysis. The current study establishes a reproducible analytical foundation for reversible-state trajectory modeling and provides a method-centered resource for future biological and translational follow-up.",
            "DualTraj fills a methodological gap between classical pseudotime methods and therapy-aware immune-state analysis. The current study establishes a reproducible analytical foundation for reversible-state trajectory modeling and provides a method-centered resource for future biological and translational follow-up. (Fig. 1A-D)",
        ),
        (
            "We therefore interpret current real-cohort TRI estimates as directionally informative but not yet definitive patient-level clinical effects.",
            "We therefore interpret current real-cohort TRI estimates as directionally informative but not yet definitive patient-level clinical effects. (Fig. 3B-C; Supplementary Fig. 7A-B)",
        ),
        (
            "The anti-PD-1 restriction therefore reduced treatment heterogeneity without rescuing response-stratified power, reinforcing our interpretation of `GSE120575` as a generalizability and deployment cohort rather than a biomarker-discovery cohort.",
            "The anti-PD-1 restriction therefore reduced treatment heterogeneity without rescuing response-stratified power, reinforcing our interpretation of `GSE120575` as a generalizability and deployment cohort rather than a biomarker-discovery cohort. (Supplementary Fig. 6A-D)",
        ),
        (
            "The practical difference is therefore not that CellRank fails wherever DualTraj succeeds. Rather, DualTraj packages a matched-condition study workflow around the trajectory estimate itself: patient-block bootstrap and label-flip null testing, clonotype-aware longitudinal summaries, therapy-restricted sensitivity cohorts such as `GSE120575_antiPD1`, and multimodal directional priors that can directly alter TRI. These features are the main reason we regard DualTraj as a condition-differential framework rather than only a new trajectory score.",
            "The practical difference is therefore not that CellRank fails wherever DualTraj succeeds. Rather, DualTraj packages a matched-condition study workflow around the trajectory estimate itself: patient-block bootstrap and label-flip null testing, clonotype-aware longitudinal summaries, therapy-restricted sensitivity cohorts such as `GSE120575_antiPD1`, and multimodal directional priors that can directly alter TRI. These features are the main reason we regard DualTraj as a condition-differential framework rather than only a new trajectory score. (Fig. 5A-D; Supplementary Fig. 4)",
        ),
    ]
    for old, new in insertions:
        source = source.replace(old, new)

    output = source + "\n\n## Figure Legends\n\n" + legends + "\n"
    (PROJECT_ROOT / "manuscript" / "dualtraj_nc_submission_ready.md").write_text(output, encoding="utf-8")


if __name__ == "__main__":
    main()
