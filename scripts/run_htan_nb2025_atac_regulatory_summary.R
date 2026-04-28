suppressPackageStartupMessages({
  library(SeuratObject)
  library(Signac)
  library(Matrix)
  library(jsonlite)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop(
    "Usage: Rscript run_htan_nb2025_atac_regulatory_summary.R ",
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

write.csv(md2, gzfile(file.path(output_dir, "matched_cell_metadata.csv.gz")), row.names = FALSE)

counts <- GetAssayData(obj, assay = "ATAC", layer = "counts")
target_cell_types <- c("Macrophage", "T_Cell")

make_pseudobulk <- function(cell_indices, groups) {
  uniq <- unique(groups)
  bulk <- do.call(
    cbind,
    lapply(uniq, function(group_name) {
      idx <- cell_indices[groups == group_name]
      Matrix::rowSums(counts[, idx, drop = FALSE])
    })
  )
  colnames(bulk) <- uniq
  bulk
}

summary_rows <- list()
all_patient_scores <- list()

for (cell_type in target_cell_types) {
  sub_md <- md2[md2$cell_type0 == cell_type, , drop = FALSE]
  if (nrow(sub_md) == 0) {
    next
  }

  present <- unique(sub_md$Patient_No)
  paired_patients <- names(which(table(sub_md$Patient_No, sub_md$timepoint)[, "DX"] > 0 &
                                 table(sub_md$Patient_No, sub_md$timepoint)[, "PTX"] > 0))
  paired_md <- sub_md[sub_md$Patient_No %in% paired_patients, , drop = FALSE]
  if (nrow(paired_md) == 0) {
    next
  }

  group_name <- paste(paired_md$Patient_No, paired_md$timepoint, sep = "__")
  cell_indices <- match(paired_md$cell_barcode, colnames(obj))
  bulk <- make_pseudobulk(cell_indices, group_name)

  totals <- Matrix::rowSums(bulk)
  top_n <- min(3000, length(totals))
  top_features <- order(totals, decreasing = TRUE)[seq_len(top_n)]
  bulk_top <- bulk[top_features, , drop = FALSE]
  cpm <- t(t(bulk_top) / colSums(bulk_top)) * 1e5
  log_cpm <- log1p(cpm)

  patient_ids <- unique(paired_md$Patient_No)
  dx_cols <- paste(patient_ids, "DX", sep = "__")
  ptx_cols <- paste(patient_ids, "PTX", sep = "__")
  keep_patients <- patient_ids[dx_cols %in% colnames(log_cpm) & ptx_cols %in% colnames(log_cpm)]
  dx_cols <- paste(keep_patients, "DX", sep = "__")
  ptx_cols <- paste(keep_patients, "PTX", sep = "__")
  deltas <- log_cpm[, ptx_cols, drop = FALSE] - log_cpm[, dx_cols, drop = FALSE]
  rownames(deltas) <- rownames(log_cpm)
  colnames(deltas) <- keep_patients

  feature_table <- data.frame(
    peak = rownames(deltas),
    mean_delta = Matrix::rowMeans(deltas),
    median_delta = apply(deltas, 1, median),
    stringsAsFactors = FALSE
  )
  feature_table$wilcoxon_p_value <- apply(
    deltas,
    1,
    function(x) {
      if (length(x) < 4 || all(is.na(x)) || length(unique(x)) <= 1) {
        return(NA_real_)
      }
      suppressWarnings(wilcox.test(x, mu = 0, exact = FALSE)$p.value)
    }
  )
  feature_table$fdr_bh <- p.adjust(feature_table$wilcoxon_p_value, method = "BH")
  feature_table <- feature_table[order(feature_table$mean_delta, decreasing = TRUE), ]
  write.csv(
    feature_table,
    file.path(output_dir, paste0(tolower(cell_type), "_peak_shifts.csv")),
    row.names = FALSE
  )

  up_peaks <- head(feature_table$peak, 150)
  down_peaks <- tail(feature_table$peak, 150)
  patient_scores <- data.frame(
    Patient_No = keep_patients,
    cell_type = cell_type,
    atac_program_score = colMeans(deltas[up_peaks, , drop = FALSE]) -
      colMeans(deltas[down_peaks, , drop = FALSE]),
    stringsAsFactors = FALSE
  )
  write.csv(
    patient_scores,
    file.path(output_dir, paste0(tolower(cell_type), "_patient_atac_scores.csv")),
    row.names = FALSE
  )
  all_patient_scores[[cell_type]] <- patient_scores

  summary_rows[[cell_type]] <- data.frame(
    cell_type = cell_type,
    n_cells = nrow(sub_md),
    n_matched_cells = nrow(paired_md),
    n_paired_patients = length(keep_patients),
    n_up_peaks = length(up_peaks),
    n_down_peaks = length(down_peaks),
    n_nominal_p_lt_0_05 = sum(feature_table$wilcoxon_p_value < 0.05, na.rm = TRUE),
    n_fdr_lt_0_1 = sum(feature_table$fdr_bh < 0.1, na.rm = TRUE),
    top_up_peak = feature_table$peak[[1]],
    top_up_mean_delta = feature_table$mean_delta[[1]],
    top_down_peak = feature_table$peak[[nrow(feature_table)]],
    top_down_mean_delta = feature_table$mean_delta[[nrow(feature_table)]],
    stringsAsFactors = FALSE
  )
}

summary_df <- do.call(rbind, summary_rows)
write.csv(summary_df, file.path(output_dir, "summary_table.csv"), row.names = FALSE)

if (length(all_patient_scores) > 0) {
  patient_score_df <- do.call(rbind, all_patient_scores)
  write.csv(patient_score_df, file.path(output_dir, "patient_atac_scores_all.csv"), row.names = FALSE)
}

summary <- list(
  source_object = basename(object_path),
  matched_cells = nrow(md2),
  matched_patients = length(unique(md2$Patient_No)),
  cell_types_summarized = unname(summary_df$cell_type),
  summary_table = summary_df
)
write_json(summary, file.path(output_dir, "summary.json"), auto_unbox = TRUE, pretty = TRUE)
