from __future__ import annotations

import json
from pathlib import Path

import pandas as pd
import requests


ENRICHR_ADD = "https://maayanlab.cloud/Enrichr/addList"
ENRICHR_ENRICH = "https://maayanlab.cloud/Enrichr/enrich"
LIBRARIES = [
    "ChEA_2022",
    "ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X",
    "TRRUST_Transcription_Factors_2019",
]


def _clean_gene_list(series: pd.Series, max_n: int = 30) -> list[str]:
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
    output_dir = root / "outputs" / "htan_nb2025_tf_activity"
    output_dir.mkdir(parents=True, exist_ok=True)

    summary_rows = []
    top_term_rows = []

    for cell_type, filename in [("Macrophage", "macrophage_annotated_top_peaks.csv"), ("T_Cell", "t_cell_annotated_top_peaks.csv")]:
        table = pd.read_csv(input_dir / filename)
        up_genes = _clean_gene_list(table.sort_values("mean_delta", ascending=False)["nearest_gene"], max_n=30)
        down_genes = _clean_gene_list(table.sort_values("mean_delta", ascending=True)["nearest_gene"], max_n=30)

        for direction, genes in [("PTX_up", up_genes), ("DX_up", down_genes)]:
            results = enrich_gene_list(genes, f"{cell_type}_{direction}_tf", LIBRARIES)
            with open(output_dir / f"{cell_type.lower()}_{direction.lower()}_tf_enrichr.json", "w", encoding="utf-8") as handle:
                json.dump(results, handle, indent=2, ensure_ascii=False)

            top_chea = results["ChEA_2022"][:5]
            top_encode = results["ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X"][:5]
            top_trrust = results["TRRUST_Transcription_Factors_2019"][:5]

            for source, rows in [
                ("ChEA_2022", top_chea),
                ("ENCODE_and_ChEA_Consensus_TFs_from_ChIP-X", top_encode),
                ("TRRUST_Transcription_Factors_2019", top_trrust),
            ]:
                for row in rows:
                    top_term_rows.append(
                        {
                            "cell_type": cell_type,
                            "direction": direction,
                            "library": source,
                            **row,
                        }
                    )

            summary_rows.append(
                {
                    "cell_type": cell_type,
                    "direction": direction,
                    "n_genes": len(genes),
                    "top_chea_term": top_chea[0]["term"] if top_chea else None,
                    "top_chea_adjusted_p": top_chea[0]["adjusted_p_value"] if top_chea else None,
                    "top_encode_term": top_encode[0]["term"] if top_encode else None,
                    "top_trrust_term": top_trrust[0]["term"] if top_trrust else None,
                }
            )

    summary_df = pd.DataFrame(summary_rows)
    top_terms_df = pd.DataFrame(top_term_rows)
    summary_df.to_csv(output_dir / "summary_table.csv", index=False)
    top_terms_df.to_csv(output_dir / "top_tf_terms.csv", index=False)

    lines = ["# HTAN TF activity enrichment summary", ""]
    for row in summary_rows:
        lines.extend(
            [
                f"## {row['cell_type']} {row['direction']}",
                f"- Top ChEA term: `{row['top_chea_term']}`",
                f"- Top ENCODE/ChEA consensus term: `{row['top_encode_term']}`",
                f"- Top TRRUST term: `{row['top_trrust_term']}`",
                "",
            ]
        )
    (output_dir / "report.md").write_text("\n".join(lines), encoding="utf-8")


if __name__ == "__main__":
    main()
