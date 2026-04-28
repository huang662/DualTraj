suppressPackageStartupMessages({
  library(SeuratObject)
  library(Signac)
  library(Matrix)
  library(jsonlite)
  library(SummarizedExperiment)
  library(chromVAR)
  library(motifmatchr)
  library(JASPAR2020)
  library(TFBSTools)
  library(BSgenome.Hsapiens.UCSC.hg38)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop(
    "Usage: Rscript run_htan_nb2025_motif_deviation.R ",
    "<seurat_rds> <matched_manifest_csv> <output_dir>"
  )
}

object_path <- args[[1]]
manifest_path <- args[[2]]
output_dir <- args[[3]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(object_path)
matched <- read.csv(manifest_path, stringsAsFactors = FALSE)
matched$timepoint <- matched$Time_Point

md <- obj@meta.data
md$cell_barcode <- rownames(md)
md2 <- merge(
  md,
  matched[, c("Biospecimen", "Patient_No", "timepoint", "Tissue")],
  by.x = c("biospecimenName", "Patient_No"),
  by.y = c("Biospecimen", "Patient_No"),
  all.x = FALSE,
  all.y = FALSE
)

counts <- GetAssayData(obj, assay = "ATAC", layer = "counts")

peak_names_to_granges <- function(peaks) {
  parts <- do.call(rbind, strsplit(peaks, "-", fixed = TRUE))
  GenomicRanges::GRanges(
    seqnames = parts[, 1],
    ranges = IRanges::IRanges(
      start = as.integer(parts[, 2]),
      end = as.integer(parts[, 3])
    )
  )
}

peak_ranges <- peak_names_to_granges(rownames(counts))
motifs <- getMatrixSet(
  JASPAR2020,
  opts = list(species = 9606, collection = "CORE", all_versions = FALSE)
)

target_cell_types <- c("Macrophage", "T_Cell")
summary_rows <- list()
all_patient_scores <- list()
heatmap_rows <- list()

make_pseudobulk_mean <- function(matrix_like, groups) {
  uniq <- unique(groups)
  bulk <- vapply(
    uniq,
    function(group_name) {
      idx <- which(groups == group_name)
      Matrix::rowMeans(matrix_like[, idx, drop = FALSE])
    },
    numeric(nrow(matrix_like))
  )
  rownames(bulk) <- rownames(matrix_like)
  colnames(bulk) <- uniq
  bulk
}

for (cell_type in target_cell_types) {
  sub_md <- md2[md2$cell_type0 == cell_type, , drop = FALSE]
  if (nrow(sub_md) == 0) {
    next
  }

  patient_time_table <- table(sub_md$Patient_No, sub_md$timepoint)
  if (!all(c("DX", "PTX") %in% colnames(patient_time_table))) {
    next
  }
  paired_patients <- rownames(patient_time_table)[patient_time_table[, "DX"] > 0 & patient_time_table[, "PTX"] > 0]
  paired_md <- sub_md[sub_md$Patient_No %in% paired_patients, , drop = FALSE]
  if (nrow(paired_md) == 0) {
    next
  }

  cell_indices <- match(paired_md$cell_barcode, colnames(counts))
  counts_sub <- counts[, cell_indices, drop = FALSE]
  totals <- Matrix::rowSums(counts_sub)
  top_n <- min(30000, length(totals))
  keep_features <- order(totals, decreasing = TRUE)[seq_len(top_n)]
  counts_sub <- counts_sub[keep_features, , drop = FALSE]
  ranges_sub <- peak_ranges[keep_features]

  se <- SummarizedExperiment(
    assays = list(counts = counts_sub),
    rowRanges = ranges_sub,
    colData = DataFrame(
      cell_barcode = paired_md$cell_barcode,
      Patient_No = paired_md$Patient_No,
      timepoint = paired_md$timepoint,
      cell_type = cell_type
    )
  )
  se <- addGCBias(se, genome = BSgenome.Hsapiens.UCSC.hg38)
  motif_ix <- matchMotifs(motifs, se, genome = BSgenome.Hsapiens.UCSC.hg38)
  dev <- computeDeviations(object = se, annotations = motif_ix)
  dev_scores <- deviationScores(dev)

  motif_names <- rowData(dev)$name
  if (is.null(motif_names)) {
    motif_names <- rownames(dev_scores)
  }
  rownames(dev_scores) <- make.unique(as.character(motif_names))

  group_name <- paste(paired_md$Patient_No, paired_md$timepoint, sep = "__")
  group_mean <- make_pseudobulk_mean(dev_scores, group_name)
  patient_ids <- unique(paired_md$Patient_No)
  dx_cols <- paste(patient_ids, "DX", sep = "__")
  ptx_cols <- paste(patient_ids, "PTX", sep = "__")
  keep_patients <- patient_ids[dx_cols %in% colnames(group_mean) & ptx_cols %in% colnames(group_mean)]
  dx_cols <- paste(keep_patients, "DX", sep = "__")
  ptx_cols <- paste(keep_patients, "PTX", sep = "__")
  deltas <- group_mean[, ptx_cols, drop = FALSE] - group_mean[, dx_cols, drop = FALSE]
  colnames(deltas) <- keep_patients

  feature_table <- data.frame(
    motif = rownames(deltas),
    mean_delta = Matrix::rowMeans(deltas),
    median_delta = apply(deltas, 1, median),
    stringsAsFactors = FALSE
  )
  feature_table$wilcoxon_p_value <- apply(
    deltas,
    1,
    function(x) {
      if (length(x) < 4 || all(is.na(x)) || length(unique(round(x, 8))) <= 1) {
        return(NA_real_)
      }
      suppressWarnings(wilcox.test(x, mu = 0, exact = FALSE)$p.value)
    }
  )
  feature_table$fdr_bh <- p.adjust(feature_table$wilcoxon_p_value, method = "BH")
  feature_table <- feature_table[order(feature_table$mean_delta, decreasing = TRUE), ]
  write.csv(
    feature_table,
    file.path(output_dir, paste0(tolower(cell_type), "_motif_shifts.csv")),
    row.names = FALSE
  )

  up_motifs <- head(feature_table$motif, 25)
  down_motifs <- tail(feature_table$motif, 25)
  patient_scores <- data.frame(
    Patient_No = keep_patients,
    cell_type = cell_type,
    motif_program_score = colMeans(deltas[up_motifs, , drop = FALSE]) -
      colMeans(deltas[down_motifs, , drop = FALSE]),
    stringsAsFactors = FALSE
  )
  write.csv(
    patient_scores,
    file.path(output_dir, paste0(tolower(cell_type), "_patient_motif_scores.csv")),
    row.names = FALSE
  )
  all_patient_scores[[cell_type]] <- patient_scores

  top_heat <- rbind(
    head(feature_table[, c("motif", "mean_delta")], 10),
    tail(feature_table[, c("motif", "mean_delta")], 10)
  )
  top_heat$cell_type <- cell_type
  heatmap_rows[[cell_type]] <- top_heat

  summary_rows[[cell_type]] <- data.frame(
    cell_type = cell_type,
    n_cells = nrow(sub_md),
    n_matched_cells = nrow(paired_md),
    n_paired_patients = length(keep_patients),
    n_motifs_tested = nrow(feature_table),
    n_nominal_p_lt_0_05 = sum(feature_table$wilcoxon_p_value < 0.05, na.rm = TRUE),
    n_fdr_lt_0_1 = sum(feature_table$fdr_bh < 0.1, na.rm = TRUE),
    top_ptx_up_motif = feature_table$motif[[1]],
    top_ptx_up_delta = feature_table$mean_delta[[1]],
    top_dx_up_motif = feature_table$motif[[nrow(feature_table)]],
    top_dx_up_delta = feature_table$mean_delta[[nrow(feature_table)]],
    stringsAsFactors = FALSE
  )
}

summary_df <- do.call(rbind, summary_rows)
write.csv(summary_df, file.path(output_dir, "summary_table.csv"), row.names = FALSE)

if (length(all_patient_scores) > 0) {
  patient_score_df <- do.call(rbind, all_patient_scores)
  write.csv(patient_score_df, file.path(output_dir, "patient_motif_scores_all.csv"), row.names = FALSE)
}

if (length(heatmap_rows) > 0) {
  heatmap_df <- do.call(rbind, heatmap_rows)
  write.csv(heatmap_df, file.path(output_dir, "top_motif_heatmap_table.csv"), row.names = FALSE)
}

summary <- list(
  source_object = basename(object_path),
  matched_cells = nrow(md2),
  matched_patients = length(unique(md2$Patient_No)),
  n_jaspar_motifs = length(motifs),
  cell_types_summarized = unname(summary_df$cell_type),
  summary_table = summary_df
)
write_json(summary, file.path(output_dir, "summary.json"), auto_unbox = TRUE, pretty = TRUE)
