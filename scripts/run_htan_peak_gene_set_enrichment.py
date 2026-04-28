from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import requests


ENRICHR_ADD = "https://maayanlab.cloud/Enrichr/addList"
ENRICHR_ENRICH = "https://maayanlab.cloud/Enrichr/enrich"
LIBRARIES = [
    "MSigDB_Hallmark_2020",
    "GO_Biological_Process_2023",
    "Reactome_2022",
]


def _clean_gene_list(series: pd.Series, max_n: int = 25) -> list[str]:
    genes = []
    for gene in series.dropna().astype(str):
        gene = gene.strip()
        if not gene or gene == "None":
            continue
        if gene not in genes:
            genes.append(gene)
        if len(genes) >= max_n:
            break
    return genes


def enrich_gene_list(genes: list[str], description: str, libraries: list[str]) -> dict[str, list[dict[str, object]]]:
    if not genes:
        return {library: [] for library in libraries}
    payload = {
        "list": (None, "\n".join(genes)),
        "description": (None, description),
    }
    add_response = requests.post(ENRICHR_ADD, files=payload, timeout=120)
    add_response.raise_for_status()
    user_list_id = add_response.json()["userListId"]

    results = {}
    for library in libraries:
        enrich_response = requests.get(
            ENRICHR_ENRICH,
            params={"userListId": user_list_id, "backgroundType": library},
            timeout=120,
        )
        enrich_response.raise_for_status()
        raw = enrich_response.json().get(library, [])
        parsed = []
        for row in raw[:15]:
            parsed.append(
                {
                    "rank": row[0],
                    "term": row[1],
                    "p_value": row[2],
                    "combined_score": row[4],
                    "genes": row[5],
                    "adjusted_p_value": row[6],
                }
            )
        results[library] = parsed
    return results


def main() -> None:
    root = Path(r"D:\文档分析\轨迹分析")
    input_dir = root / "outputs" / "htan_nb2025_peak_annotation"
    output_dir = root / "outputs" / "htan_nb2025_gene_sets"
    output_dir.mkdir(parents=True, exist_ok=True)

    summary_rows = []
    hallmark_rows = []

    for cell_type, filename in [("Macrophage", "macrophage_annotated_top_peaks.csv"), ("T_Cell", "t_cell_annotated_top_peaks.csv")]:
        table = pd.read_csv(input_dir / filename)
        up_genes = _clean_gene_list(table.sort_values("mean_delta", ascending=False)["nearest_gene"], max_n=25)
        down_genes = _clean_gene_list(table.sort_values("mean_delta", ascending=True)["nearest_gene"], max_n=25)

        for direction, genes in [("PTX_up", up_genes), ("DX_up", down_genes)]:
            results = enrich_gene_list(genes, f"{cell_type}_{direction}", LIBRARIES)
            with open(output_dir / f"{cell_type.lower()}_{direction.lower()}_enrichr.json", "w", encoding="utf-8") as handle:
                json.dump(results, handle, indent=2, ensure_ascii=False)

            top_hallmark = results["MSigDB_Hallmark_2020"][:5]
            for row in top_hallmark:
                hallmark_rows.append(
                    {
                        "cell_type": cell_type,
                        "direction": direction,
                        **row,
                    }
                )

            summary_rows.append(
                {
                    "cell_type": cell_type,
                    "direction": direction,
                    "n_genes": len(genes),
                    "gene_list": ", ".join(genes),
                    "top_hallmark_term": top_hallmark[0]["term"] if top_hallmark else None,
                    "top_hallmark_adjusted_p": top_hallmark[0]["adjusted_p_value"] if top_hallmark else None,
                    "top_reactome_term": results["Reactome_2022"][0]["term"] if results["Reactome_2022"] else None,
                    "top_go_bp_term": results["GO_Biological_Process_2023"][0]["term"] if results["GO_Biological_Process_2023"] else None,
                }
            )

    summary_df = pd.DataFrame(summary_rows)
    hallmark_df = pd.DataFrame(hallmark_rows)
    summary_df.to_csv(output_dir / "summary_table.csv", index=False)
    hallmark_df.to_csv(output_dir / "hallmark_top_terms.csv", index=False)

    lines = ["# HTAN peak-to-gene-set enrichment summary", ""]
    for row in summary_rows:
        lines.extend(
            [
                f"## {row['cell_type']} {row['direction']}",
                f"- Genes: `{row['gene_list']}`",
                f"- Top Hallmark: `{row['top_hallmark_term']}`",
                f"- Top GO BP: `{row['top_go_bp_term']}`",
                f"- Top Reactome: `{row['top_reactome_term']}`",
                "",
            ]
        )
    (output_dir / "report.md").write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
