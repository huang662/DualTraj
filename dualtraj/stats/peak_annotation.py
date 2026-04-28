from __future__ import annotations

import gzip
import re
from pathlib import Path

import pandas as pd
import requests


PEAK_PATTERN = re.compile(r"^(chr[^-]+)-(\d+)-(\d+)$")


def download_ucsc_refflat(cache_dir: str | Path, genome: str = "hg38") -> Path:
    cache_dir = Path(cache_dir)
    cache_dir.mkdir(parents=True, exist_ok=True)
    out_path = cache_dir / f"{genome}_refFlat.txt.gz"
    if out_path.exists():
        return out_path
    url = f"https://hgdownload.soe.ucsc.edu/goldenPath/{genome}/database/refFlat.txt.gz"
    response = requests.get(url, timeout=120)
    response.raise_for_status()
    out_path.write_bytes(response.content)
    return out_path


def load_ucsc_refflat(path: str | Path) -> pd.DataFrame:
    columns = [
        "gene_name",
        "transcript_id",
        "chrom",
        "strand",
        "tx_start",
        "tx_end",
        "cds_start",
        "cds_end",
        "exon_count",
        "exon_starts",
        "exon_ends",
    ]
    return pd.read_csv(path, sep="\t", header=None, names=columns, compression="gzip")


def parse_peak_name(peak_name: str) -> dict:
    match = PEAK_PATTERN.match(str(peak_name))
    if not match:
        raise ValueError(f"Unsupported peak format: {peak_name}")
    chrom, start, end = match.groups()
    start_i = int(start)
    end_i = int(end)
    return {
        "peak": peak_name,
        "chrom": chrom,
        "start": start_i,
        "end": end_i,
        "midpoint": (start_i + end_i) // 2,
    }


def annotate_peaks_to_nearest_gene(
    peaks,
    refflat: pd.DataFrame,
    promoter_window: int = 2000,
) -> pd.DataFrame:
    if isinstance(peaks, pd.Series):
        peak_values = peaks.astype(str).tolist()
    else:
        peak_values = pd.Index(peaks).astype(str).tolist()

    annotations = []
    by_chrom = {chrom: df.copy() for chrom, df in refflat.groupby("chrom", observed=False)}
    for peak_name in peak_values:
        parsed = parse_peak_name(peak_name)
        chrom_df = by_chrom.get(parsed["chrom"])
        if chrom_df is None or chrom_df.empty:
            annotations.append(
                {
                    **parsed,
                    "nearest_gene": None,
                    "nearest_transcript": None,
                    "distance_to_tss": None,
                    "context": "unmapped",
                }
            )
            continue

        gene_df = chrom_df.copy()
        gene_df["tss"] = gene_df.apply(
            lambda row: row["tx_start"] if row["strand"] == "+" else row["tx_end"],
            axis=1,
        )
        gene_df["distance_to_tss"] = (gene_df["tss"] - parsed["midpoint"]).abs()
        gene_df["overlaps_gene_body"] = (gene_df["tx_start"] <= parsed["midpoint"]) & (gene_df["tx_end"] >= parsed["midpoint"])
        gene_df["overlaps_promoter"] = (gene_df["tss"] - promoter_window <= parsed["midpoint"]) & (
            gene_df["tss"] + promoter_window >= parsed["midpoint"]
        )
        hit = gene_df.sort_values(["distance_to_tss", "gene_name", "transcript_id"]).iloc[0]

        if bool(hit["overlaps_promoter"]):
            context = "promoter"
        elif bool(hit["overlaps_gene_body"]):
            context = "gene_body"
        else:
            context = "distal"

        annotations.append(
            {
                **parsed,
                "nearest_gene": hit["gene_name"],
                "nearest_transcript": hit["transcript_id"],
                "distance_to_tss": int(hit["distance_to_tss"]),
                "context": context,
                "gene_strand": hit["strand"],
            }
        )
    return pd.DataFrame(annotations)
