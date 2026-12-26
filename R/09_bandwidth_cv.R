## 09_bandwidth_cv.R -- local-linear and Nadaraya-Watson LOOCV risk curves for the bandwidth,
## with 10 folds, soft density floor 0.02, inner out-of-fold residual density, truncated-Poisson imputation; all counties and the
## four groups, both exposure windows. Usage: Rscript R/09_bandwidth_cv.R [smoke|full]
## Supplementary Figure fig:data:mort:tuning (left panel). Output:
## results/<mode>/county/tuning/bandwidth_cv_ll.csv.
args <- commandArgs(trailingOnly = TRUE); mode <- if (length(args)) args[1] else "full"
source("R/01_preprocess.R"); source("R/02_estimator.R"); suppressPackageStartupMessages(library(parallel))
ncores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))
outdir <- file.path("results", mode, "county", "tuning"); dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
xgb_par <- list(nrounds = if (mode == "smoke") 50 else 200, params = list(eta = 0.05, max_depth = 3,
                subsample = 0.8, colsample_bytree = 0.8, min_child_weight = 5))
cgrid <- c(0.35, 0.5, 0.7, 1, 1.4, 2, 2.8, 4, 5.6, 8)
R <- if (mode == "smoke") 1 else 5
wopt <- list(floor = 0, soft = 0.02, trim_q = 1, hajek = TRUE, inner = 5)
groups <- c("All counties", "High income, high Black %", "High income, low Black %",
            "Low income, high Black %", "Low income, low Black %")
jobs <- expand.grid(window = c("2000_2012", "2000_2016"), group = groups, r = seq_len(R), stringsAsFactors = FALSE)
cache <- lapply(setNames(nm = c("2000_2012", "2000_2016")), function(w)
  preprocess("data", list(exposure = w, impute = "tpois", top = "gompertz", gompertz_b = 0.1, min_deaths = 10,
                          m = 200, reconstruction = "fixed", strata_cut = "q3", covariates = "main", smooth_sd = 0)))
res <- mclapply(seq_len(nrow(jobs)), function(k) {
  jb <- jobs[k, ]; d <- cache[[jb$window]]
  sel <- if (jb$group == "All counties") seq_along(d$T) else which(d$stratum == jb$group)
  dat <- list(Q = d$Q[sel, ], u = d$u, T = d$T[sel], X = d$X[sel, ]); n <- length(dat$T)
  set.seed(7000 + 100 * k); folds <- sample(rep(1:10, length.out = n))
  nu <- crossfit_nuisances(dat, folds, function(dd) scale(dd$X), wopt, xgb_par)
  h0 <- sd(dat$T) * n^(-1/4)
  ll <- cv_bandwidth(nu, dat$T, cgrid * h0, TRUE); nw <- cv_bandwidth(nu, dat$T, cgrid * h0, FALSE)
  data.frame(window = jb$window, group = jb$group, r = jb$r, n = n, c = cgrid, h = cgrid * h0,
             risk_ll = ll$risk, cov_ll = ll$covered, risk_nw = nw$risk)
}, mc.cores = ncores, mc.preschedule = FALSE)
cv <- do.call(rbind, res); write.csv(cv, file.path(outdir, "bandwidth_cv_ll.csv"), row.names = FALSE)
a <- aggregate(cbind(risk_ll, risk_nw, cov_ll, h) ~ window + group + c, cv, mean)
for (w in unique(a$window)) for (g in groups) { z <- a[a$window == w & a$group == g, ]
  cat(sprintf("%s | %-26s | LL min c=%.2f (h=%.3f) | ratios LL: %s\n", w, g, z$c[which.min(z$risk_ll)], z$h[which.min(z$risk_ll)],
      paste(sprintf("%.3f", z$risk_ll / min(z$risk_ll)), collapse = " "))) }
