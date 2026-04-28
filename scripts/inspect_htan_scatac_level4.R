suppressPackageStartupMessages({
  library(SeuratObject)
  library(Signac)
  library(jsonlite)
})

summarize_object <- function(path) {
  obj <- readRDS(path)
  md <- obj@meta.data
  assays <- names(obj@assays)
  default_assay <- DefaultAssay(obj)
  feature_count <- tryCatch(nrow(obj[[default_assay]]), error = function(e) NA_integer_)

  out <- list(
    path = path,
    class = class(obj),
    assays = assays,
    default_assay = default_assay,
    cells = ncol(obj),
    features = feature_count,
    meta_ncol = ncol(md),
    meta_cols = colnames(md)[seq_len(min(40, ncol(md)))]
  )

  keys <- c(
    "biospecimenName", "sampleID", "Patient_No", "region", "Stage_Code",
    "cell_type0", "cell_type1", "cellType", "transfer_celltype",
    "transferLabel", "predicted.id", "Diagnosis"
  )
  present_keys <- intersect(keys, colnames(md))
  out$present_annotation_keys <- present_keys

  if ("sampleID" %in% colnames(md)) {
    out$sampleID_n <- length(unique(md$sampleID))
  }
  if ("biospecimenName" %in% colnames(md)) {
    out$biospecimen_n <- length(unique(md$biospecimenName))
  }
  if ("Patient_No" %in% colnames(md)) {
    out$patient_n <- length(unique(md$Patient_No))
  }
  if ("cell_type0" %in% colnames(md)) {
    out$cell_type0_top <- as.list(head(sort(table(md$cell_type0), decreasing = TRUE), 10))
  }
  if ("cell_type1" %in% colnames(md)) {
    out$cell_type1_top <- as.list(head(sort(table(md$cell_type1), decreasing = TRUE), 10))
  }

  out
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) {
  stop("Usage: Rscript inspect_htan_scatac_level4.R <output_json> <rds1> [<rds2> ...]")
}

output_json <- args[[1]]
paths <- args[-1]

results <- lapply(paths, summarize_object)
write_json(results, output_json, auto_unbox = TRUE, pretty = TRUE)
