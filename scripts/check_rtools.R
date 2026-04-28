options(repos = c(CRAN='https://cloud.r-project.org'))
library(pkgbuild)
print(pkgbuild::check_build_tools(debug = TRUE))
