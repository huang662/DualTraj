options(repos = c(CRAN='https://cloud.r-project.org'))
if (!requireNamespace('BiocManager', quietly = TRUE)) install.packages('BiocManager')
BiocManager::install('monocle3', ask = FALSE, update = FALSE)
