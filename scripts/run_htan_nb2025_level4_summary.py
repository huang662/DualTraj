from __future__ import annotations

import json
import importlib.util
import sys
from pathlib import Path

import matplotlib.pyplot as plt


def main() -> None:
    project_root = Path(r"D:\文档分析\轨迹分析")
    module_path = project_root / "dualtraj" / "realdata" / "htan.py"
    spec = importlib.util.spec_from_file_location("dualtraj_realdata_htan", module_path)
    module = importlib.util.module_from_spec(spec)
    assert spec and spec.loader
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)

    output_dir = project_root / "outputs" / "htan_nb2025_level4"
    output_dir.mkdir(parents=True, exist_ok=True)

    summary, level4_summary, coverage_df = module.summarize_htan_nb2025_level4_objects(
        project_root / "outputs" / "htan_nb2025_scatac" / "level4_object_summary.json",
        project_root / "outputs" / "htan_nb2025_scatac" / "level4_metadata",
        project_root / "data" / "HTAN_NB_2025" / "HTAN_NB_2025_multimodal_matched_manifest.csv",
    )

    level4_summary.to_csv(output_dir / "level4_summary.csv", index=False)
    coverage_df.to_csv(output_dir / "coverage_by_patient_timepoint.csv", index=False)
    with (output_dir / "summary.json").open("w", encoding="utf-8") as handle:
        json.dump(summary, handle, ensure_ascii=False, indent=2)

    fig, ax = plt.subplots(figsize=(9, 5))
    plot_df = level4_summary.copy()
    ax.barh(plot_df["object_name"], plot_df["matched_dx_ptx_patients"], color="#2f6f57", label="DX/PTX paired donors")
    ax.barh(plot_df["object_name"], plot_df["matched_biospecimens"], color="#d8e7df", label="Matched biospecimens")
    ax.set_xlabel("Count")
    ax.set_ylabel("Level 4 scATAC object")
    ax.set_title("HTAN NB2025 Level 4 scATAC coverage")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(output_dir / "figure_level4_coverage.png", dpi=220)
    plt.close(fig)

    lines = [
        "# HTAN NB2025 Level 4 scATAC integration summary",
        "",
        f"- Level 4 objects inspected: `{summary['n_level4_objects']}`",
        f"- Objects with explicit cell annotation columns: `{summary['objects_with_annotations']}`",
        f"- Total matched patients across objects: `{summary['total_matched_patients_across_objects']}`",
    ]
    best = summary.get("best_matched_object") or {}
    if best:
        lines.extend(
            [
                f"- Best matched object: `{best.get('source_rds')}`",
                f"- Best object paired DX/PTX donors: `{best.get('matched_dx_ptx_patients')}`",
                f"- Best object matched biospecimens: `{best.get('matched_biospecimens')}`",
            ]
        )
    lines.extend(
        [
            "",
            "## Object table",
            "",
            level4_summary.to_csv(index=False),
        ]
    )
    (output_dir / "report.md").write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
