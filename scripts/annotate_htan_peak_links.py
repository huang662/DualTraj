from __future__ import annotations

import importlib.util
import json
import sys
from pathlib import Path

import pandas as pd


def annotate_peak_table(peak_table: pd.DataFrame, refflat: pd.DataFrame, annotate_fn, top_n: int = 30) -> pd.DataFrame:
    selected = pd.concat([peak_table.head(top_n), peak_table.tail(top_n)]).drop_duplicates(subset=["peak"]).copy()
    annotations = annotate_fn(selected["peak"], refflat)
    annotated = selected.merge(annotations, on="peak", how="left")
    return annotated


def main() -> None:
    root = Path(r"D:\文档分析\轨迹分析")
    module_path = root / "dualtraj" / "stats" / "peak_annotation.py"
    spec = importlib.util.spec_from_file_location("dualtraj_stats_peak_annotation", module_path)
    module = importlib.util.module_from_spec(spec)
    assert spec and spec.loader
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)

    output_dir = root / "outputs" / "htan_nb2025_peak_annotation"
    output_dir.mkdir(parents=True, exist_ok=True)

    refflat_path = module.download_ucsc_refflat(root / "external_sources" / "ucsc")
    refflat = module.load_ucsc_refflat(refflat_path)

    summaries = []
    for cell_type, filename in [("Macrophage", "macrophage_peak_shifts.csv"), ("T_Cell", "t_cell_peak_shifts.csv")]:
        peak_table = pd.read_csv(root / "outputs" / "htan_nb2025_atac_regulatory" / filename)
        annotated = annotate_peak_table(peak_table, refflat, module.annotate_peaks_to_nearest_gene, top_n=30)
        annotated["cell_type"] = cell_type
        annotated.to_csv(output_dir / f"{cell_type.lower()}_annotated_top_peaks.csv", index=False)

        summaries.append(
            {
                "cell_type": cell_type,
                "n_annotated_top_peaks": int(len(annotated)),
                "top_up_peak": annotated.sort_values("mean_delta", ascending=False).iloc[0]["peak"],
                "top_up_gene": annotated.sort_values("mean_delta", ascending=False).iloc[0]["nearest_gene"],
                "top_down_peak": annotated.sort_values("mean_delta", ascending=True).iloc[0]["peak"],
                "top_down_gene": annotated.sort_values("mean_delta", ascending=True).iloc[0]["nearest_gene"],
                "promoter_fraction": float((annotated["context"] == "promoter").mean()),
            }
        )

    summary_df = pd.DataFrame(summaries)
    summary_df.to_csv(output_dir / "summary_table.csv", index=False)
    (output_dir / "summary.json").write_text(json.dumps(summary_df.to_dict(orient="records"), indent=2), encoding="utf-8")

    lines = ["# HTAN peak-to-gene annotation summary", ""]
    for row in summaries:
        lines.extend(
            [
                f"## {row['cell_type']}",
                f"- Annotated top peaks: `{row['n_annotated_top_peaks']}`",
                f"- Top PTX-up peak/gene: `{row['top_up_peak']}` -> `{row['top_up_gene']}`",
                f"- Top DX-up peak/gene: `{row['top_down_peak']}` -> `{row['top_down_gene']}`",
                f"- Promoter-linked fraction among top peaks: `{row['promoter_fraction']:.3f}`",
                "",
            ]
        )
    (output_dir / "report.md").write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
