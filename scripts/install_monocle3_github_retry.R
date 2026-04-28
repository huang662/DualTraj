options(repos = c(CRAN='https://cloud.r-project.org'))
install.packages('grr')
remotes::install_github('cole-trapnell-lab/monocle3', upgrade='never', dependencies=TRUE)
