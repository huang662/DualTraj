args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) {
  stop("Usage: Rscript run_monocle2_baseline.R <expr_csv> <meta_csv> <out_csv>")
}

expr_csv <- args[[1]]
meta_csv <- args[[2]]
out_csv <- args[[3]]

suppressPackageStartupMessages({
  library(monocle)
  library(Biobase)
  library(Matrix)
})

expr <- read.csv(expr_csv, row.names = 1, check.names = FALSE)
meta <- read.csv(meta_csv, row.names = 1, check.names = FALSE)

expr_mat <- as.matrix(t(expr))
expr_mat <- round(expr_mat)
expr_mat[is.na(expr_mat)] <- 0
storage.mode(expr_mat) <- "integer"
expr_mat <- Matrix(expr_mat, sparse = TRUE)

pd <- new("AnnotatedDataFrame", data = meta)
fd <- new(
  "AnnotatedDataFrame",
  data = data.frame(
    gene_short_name = rownames(expr_mat),
    row.names = rownames(expr_mat),
    check.names = FALSE
  )
)

cds <- newCellDataSet(
  expr_mat,
  phenoData = pd,
  featureData = fd,
  expressionFamily = negbinomial.size()
)

cds <- estimateSizeFactors(cds)
cds <- estimateDispersions(cds)

ordering_genes <- rownames(expr_mat)
cds <- setOrderingFilter(cds, ordering_genes)
cds <- reduceDimension(cds, max_components = 2, method = "DDRTree")

embedding <- t(reducedDimS(cds))
embedding_df <- data.frame(
  cell_id = rownames(meta),
  monocle2_x = embedding[, 1],
  monocle2_y = embedding[, 2],
  pseudotime = seq_len(nrow(meta))
)
write.csv(embedding_df, out_csv, row.names = FALSE)
