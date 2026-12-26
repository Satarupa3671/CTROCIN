## 07_tables.R -- LaTeX rows for the supplement tables, from results/<mode>/county/*.rds
## Usage: Rscript R/07_tables.R [smoke|full]. Writes results/<mode>/county/paper/tables.tex:
## the diagnostics table (n, bandwidth, doses, ESS, norm-test p-values per analysis;
## Supplementary Table tab:county-diagnostics) and the sensitivity table (5th - 95th
## contrast at six quantile levels and its p-value; Supplementary Table tab:county-sensitivity).
args <- commandArgs(trailingOnly = TRUE); mode <- if (length(args)) args[1] else "full"
indir <- file.path("results", mode, "county"); rd <- function(nm) readRDS(file.path(indir, paste0(nm, ".rds")))
f2 <- function(x) formatC(x, format = "f", digits = 2); f1 <- function(x) formatC(x, format = "f", digits = 1)
fp <- function(p) ifelse(p < 0.001, "$<0.001$", formatC(p, format = "f", digits = 3))
grp <- c(All_counties = "All counties", High_income_high_Black_ = "High inc., high \\% Black",
         High_income_low_Black_ = "High inc., low \\% Black", Low_income_high_Black_ = "Low inc., high \\% Black",
         Low_income_low_Black_ = "Low inc., low \\% Black")
tab1 <- sapply(names(grp), function(g) { r <- rd(paste0("main_", g))
  sprintf("%s & %d & %s & %s & %s & %s & %s & %s \\\\", grp[g], r$n, f2(r$h),
          paste(f2(r$doses[c(1, 11, 21)]), collapse = ", "), paste(f1(r$fit$ess[c(1, 11, 21)]), collapse = ", "),
          fp(r$inference[[1]]$norm_p), fp(r$inference[[2]]$norm_p), fp(r$inference[[3]]$norm_p)) })
sens <- c(main_All_counties = "Main analysis", sens_impute_rate = "Expected counts capped at 9",
          sens_impute_zero = "Missing classes set to 0", sens_impute_nine = "Missing classes set to 9",
          sens_top_uniform_100 = "Open class uniform on $[85,100]$", sens_smooth_2yr = "Gaussian smoothing, sd 2 years",
          sens_min_deaths_100 = "Counties with $\\geq100$ deaths", sens_exposure_2012 = "Exposure in 2012",
          sens_exposure_2000_16 = "Exposure averaged over 2000--2016", sens_bandwidth_rule = "Bandwidth $\\hat\\sigma_Tn^{-1/4}$", sens_bandwidth_2 = "Bandwidth $2\\hat\\sigma_Tn^{-1/4}$",
          sens_bandwidth_4 = "Bandwidth $4\\hat\\sigma_Tn^{-1/4}$", sens_folds_5 = "Five folds",
          sens_region_adjusted = "Census-region indicators added", sens_density_hard_02 = "Hard floor 0.02, unnormalized weights",
          sens_density_soft_02 = "Soft floor 0.02", sens_density_none = "No density floor", sens_density_insample = "Density from in-sample residuals", sens_previous_main = "Specification of the earlier analysis", sens_covariates_archived = "13 adjustment variables",
          sens_legacy_bins = "Equal-width bins on $[1,110]$")
uu <- c(.05, .1, .25, .5, .75, .9)
tab2 <- sapply(names(sens), function(nm) { r <- rd(nm); inf <- r$inference[[3]]
  sprintf("%s & %d & %s & %s \\\\", sens[nm], r$n,
          paste(f2(approx(r$fit$u, inf$est, xout = uu)$y), collapse = " & "), fp(inf$norm_p)) })
writeLines(c("% Table: diagnostics", tab1, "", "% Table: sensitivity", tab2), file.path(indir, "paper", "tables.tex"))
cat(tab1, sep = "\n"); cat("\n"); cat(tab2, sep = "\n")
