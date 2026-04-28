suppressPackageStartupMessages({
  library(SeuratObject)
  library(Signac)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript export_htan_scatac_level4_metadata.R <output_dir> <rds1> [<rds2> ...]")
}

output_dir <- args[[1]]
paths <- args[-1]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

keep_cols <- c(
  "orig.ident", "nCount_ATAC", "nFeature_ATAC", "total.unique.frags",
  "frac.mito", "frac.peak", "frac.promoter", "frac.tss", "frac.enhancer",
  "tss_enrich_score", "biospecimenName", "sampleID", "region", "Stage_Code",
  "Patient_No", "seurat_clusters", "predicted.id", "prediction.score.max",
  "cell_state", "cell_type0", "cell_type", "ATAC_snn_res.0.2"
)

for (path in paths) {
  obj <- readRDS(path)
  md <- obj@meta.data
  cols <- intersect(keep_cols, colnames(md))
  export_df <- md[, cols, drop = FALSE]
  export_df$cell_barcode <- rownames(md)
  export_df$source_rds <- basename(path)
  export_path <- file.path(
    output_dir,
    paste0(sub("\\.rds$", "", basename(path)), "_metadata.csv.gz")
  )
  write.csv(export_df, gzfile(export_path), row.names = FALSE)
}
