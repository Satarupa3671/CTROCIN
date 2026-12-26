## 04_run.R  --  usage (from the repository root): Rscript R/04_run.R [smoke|full]
## Estimation driver of the county analysis: main Section "County age-at-death
## distributions" and Supplementary Sections S3.5-S3.6 (real-data implementation,
## analysis of all counties, sensitivity analyses).
## Input: data/ (see data/README.md). Output: results/<mode>/county/<task>.rds, one
## file per task (29 tasks), and sessionInfo.txt.
## Phase 1: point estimates, Wald/simultaneous bands and norm tests for the main analysis
##          (all counties and four strata) and the sensitivity analyses, one task per core.
## Phase 2: adaptive HulC intervals for the five main tasks, each using all cores.
## Every random draw is seeded per fit, so results do not depend on the core count.

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "smoke"
stopifnot(mode %in% c("smoke", "full"))
source("R/01_preprocess.R"); source("R/02_estimator.R"); source("R/03_hulc.R")
suppressPackageStartupMessages(library(parallel))
ncores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))
outdir <- file.path("results", mode, "county"); dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

## Main specification, from R/08_tuning.R, R/09_bandwidth_cv.R, R/12_spread_search.R and the
## density calibration check, none of which uses the estimated contrasts or their p-values:
##   exposure 2000-2012 (ends in the year of the deaths, better overlap); 10 folds (held-out loss);
##   exposure density with residual scale and shape from inner out-of-fold residuals (higher
##   held-out log-likelihood in all five analyses); bandwidth 3 x sd(T) n^(-1/4) (cross-validation
##   risk within 0.2% of its minimum; largest multiple in 1-4 at which the windows at the 50th
##   and 95th percentiles do not overlap); soft density floor 0.01 (smallest floor keeping every
##   county below 10% of the weight at multiple 3) with Hajek-normalized
##   weights; truncated-Poisson imputation (missing class = 0 or 1-9 deaths).
base_cfg <- list(exposure = "2000_2012", impute = "tpois", top = "gompertz", gompertz_b = 0.1,
                 min_deaths = 10, m = 500, reconstruction = "fixed",
                 hmult = 3, wopt = list(floor = 0, soft = 0.01, trim_q = 1, hajek = TRUE, inner = 5),
                 region = FALSE, R = 100, L = 10,
                 hulc = TRUE, nsub = 1000, strata_cut = "q3", covariates = "main", smooth_sd = 0)
xgb_par <- list(nrounds = 200, params = list(eta = 0.05, max_depth = 3, subsample = 0.8,
                                             colsample_bytree = 0.8, min_child_weight = 5))
if (mode == "smoke") { base_cfg$R <- 2; base_cfg$nsub <- 6; base_cfg$m <- 200; xgb_par$nrounds <- 50 }

## sensitivity analyses: each modifies the base configuration (all counties, no HulC)
sens <- list(
  legacy_bins      = list(reconstruction = "legacy", impute = "legacy10"),
  impute_zero      = list(impute = "zero"),
  impute_nine      = list(impute = "nine"),
  impute_rate      = list(impute = "rate"),
  top_uniform_100  = list(top = "uniform100"),
  min_deaths_100   = list(min_deaths = 100),
  smooth_2yr       = list(smooth_sd = 2),
  covariates_archived = list(covariates = "archived"),
  exposure_2012    = list(exposure = "2012"),
  exposure_2000_16 = list(exposure = "2000_2016"),
  bandwidth_rule   = list(hmult = 1),
  bandwidth_2      = list(hmult = 2),
  bandwidth_4      = list(hmult = 4),
  folds_5          = list(L = 5),
  region_adjusted  = list(region = TRUE),
  density_hard_02  = list(wopt = list(floor = 0.02, soft = 0, trim_q = 1, hajek = FALSE, inner = 5)),
  density_soft_02  = list(wopt = list(floor = 0, soft = 0.02, trim_q = 1, hajek = TRUE, inner = 5)),
  density_none     = list(wopt = list(floor = 0, soft = 0, trim_q = 1, hajek = TRUE, inner = 5)),
  density_insample = list(wopt = list(floor = 0, soft = 0.01, trim_q = 1, hajek = TRUE, inner = 1)),
  previous_main    = list(impute = "rate", hmult = 1, L = 5,
                          wopt = list(floor = 0.02, soft = 0, trim_q = 1, hajek = FALSE, inner = 1)))

## Task list: 5 main analyses (all counties and four groups, with HulC), 20
## sensitivity analyses (all counties) and 4 groups cut at the medians.
tasks <- list()
strata <- c("All counties", "High income, high Black %", "High income, low Black %",
            "Low income, high Black %", "Low income, low Black %")
for (s in strata) tasks[[length(tasks) + 1]] <- list(name = paste0("main: ", s), cfg = base_cfg, stratum = s)
for (nm in names(sens)) {
  cfg <- base_cfg; for (k in names(sens[[nm]])) cfg[[k]] <- sens[[nm]][[k]]; cfg$hulc <- FALSE; cfg$R <- if (mode == "smoke") 2 else 25
  tasks[[length(tasks) + 1]] <- list(name = paste0("sens: ", nm), cfg = cfg, stratum = "All counties")
}
## strata defined by medians instead of upper quartiles (no HulC)
for (s in strata[-1]) {
  cfg <- modifyList(base_cfg, list(strata_cut = "median", hulc = FALSE, R = if (mode == "smoke") 2 else 25))
  tasks[[length(tasks) + 1]] <- list(name = paste0("median strata: ", s), cfg = cfg, stratum = s)
}

out_file <- function(name) file.path(outdir, paste0(gsub("[^A-Za-z0-9]+", "_", name), ".rds"))

## One task: build the data, set h = hmult * sd(T) * n^(-1/4), the 21 doses at the
## 5th-95th exposure percentiles and the three contrasts, estimate, and run the
## pointwise Wald, sup-t and norm-test inference for each contrast.

run_task <- function(task) {
  t0 <- Sys.time(); cfg <- task$cfg
  d <- preprocess("data", cfg)
  sel <- if (task$stratum == "All counties") seq_along(d$T) else which(d$stratum == task$stratum)
  dat <- list(Q = d$Q[sel, ], u = d$u, T = d$T[sel], X = d$X[sel, ], region = d$region[sel])
  design <- function(dd) {
    Z <- scale(dd$X)
    if (cfg$region) Z <- cbind(Z, model.matrix(~ factor(dd$region, levels = c("NE", "MW", "S", "W")))[, -1])
    Z
  }
  n <- length(dat$T)
  h <- cfg$hmult * sd(dat$T) * n^(-1/4)
  qlev <- seq(0.05, 0.95, length.out = 21)
  doses <- as.numeric(quantile(dat$T, qlev))
  cidx <- c(1, 11, 21)                                   # 5th, 50th, 95th percentiles
  contrasts <- rbind(c(1, 11), c(11, 21), c(1, 21))      # lower minus higher
  fit <- estimate_ferf(dat, doses, contrasts, h, R = cfg$R, L = cfg$L, wopt = cfg$wopt,
                       design = design, xgb_par = xgb_par, seed = 2026)
  inf <- lapply(seq_len(nrow(contrasts)), function(k)
    contrast_inference(fit$delta[k, ], fit$delta_cov[[k]], dat$u))
  res <- list(task = task$name, stratum = task$stratum, cfg = cfg, n = n, h = h,
              dose_levels = qlev, doses = doses, contrast_doses = doses[cidx],
              fit = fit, inference = inf, hulc = NULL,
              recon = list(tail = d$tail, rate = d$rate, share65 = d$share65,
                           deaths_median = median(d$total_reported[sel]),
                           deaths_min = min(d$total_reported[sel]),
                           imputed_classes_median = median(d$n_imputed_classes[sel]),
                           imputed_share_median = median(rowSums(d$deaths[sel, ]) / d$total_reported[sel] - 1),
                           cut_blk = d$cut_blk, cut_income = d$cut_income),
              seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")),
              memory_mb = sum(gc()[, 2]))
  saveRDS(res, out_file(task$name))
  cat(sprintf("[%s] %s: n=%d h=%.3f  %.1fs\n", format(Sys.time()), task$name, n, h, res$seconds))
  res
}

t_start <- Sys.time()
results <- mclapply(tasks, function(t) tryCatch(run_task(t), error = function(e) {
  cat("ERROR in", t$name, ":", conditionMessage(e), "\n"); NULL }),
  mc.cores = min(ncores, length(tasks)), mc.preschedule = FALSE)
cat(sprintf("Phase 1 done: %.1f min\n", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))

## Phase 2: HulC for the main tasks (data and design are rebuilt from the configuration)
for (task in tasks[vapply(tasks, function(t) isTRUE(t$cfg$hulc), logical(1))]) {
  t0 <- Sys.time(); f <- out_file(task$name)
  if (!file.exists(f)) next
  res <- readRDS(f); cfg <- task$cfg
  d <- preprocess("data", cfg)
  sel <- if (task$stratum == "All counties") seq_along(d$T) else which(d$stratum == task$stratum)
  dat <- list(Q = d$Q[sel, ], u = d$u, T = d$T[sel], X = d$X[sel, ], region = d$region[sel])
  design <- function(dd) scale(dd$X)
  res$hulc <- adaptive_hulc_contrasts(dat, res$doses, res$fit$contrasts, res$h, design, xgb_par,
                                      cfg$wopt, nsub = cfg$nsub, L = cfg$L, cores = ncores)
  res$hulc_seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  saveRDS(res, f)
  cat(sprintf("[%s] HulC %s: %.1fs\n", format(Sys.time()), task$name, res$hulc_seconds))
}
cat(sprintf("Total wall time: %.1f min on %d cores\n",
            as.numeric(difftime(Sys.time(), t_start, units = "mins")), ncores))
writeLines(capture.output(sessionInfo()), file.path(outdir, "sessionInfo.txt"))
