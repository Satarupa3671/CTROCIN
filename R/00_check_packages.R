## 00_check_packages.R -- check the software needed by the county analysis.
##
## The county pipeline uses base R (stats, graphics, parallel) and one contributed
## package, xgboost, for the conditional mean of the exposure density. This script
## only checks; it installs nothing. Install xgboost once with
##   Rscript -e 'install.packages("xgboost", repos = "https://cloud.r-project.org")'
## The archived full run used R 4.4.2 and xgboost 1.7.8.1.
## Run from the repository root: Rscript R/00_check_packages.R
lib <- Sys.getenv("R_LIBS_USER")
if (nzchar(lib) && dir.exists(lib)) .libPaths(c(lib, .libPaths()))
if (!requireNamespace("xgboost", quietly = TRUE))
  stop("Package 'xgboost' is not installed. Install it with:\n",
       "  Rscript -e 'install.packages(\"xgboost\", repos = \"https://cloud.r-project.org\")'")
cat("R", as.character(getRversion()), "| xgboost", as.character(packageVersion("xgboost")), "\n")
