options(repos = c(CRAN='https://cloud.r-project.org'))
if (!requireNamespace('remotes', quietly = TRUE)) install.packages('remotes')
remotes::install_github('cole-trapnell-lab/monocle3', upgrade='never', dependencies=TRUE)
