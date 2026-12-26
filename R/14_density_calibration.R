## 14_density_calibration.R -- held-out log-likelihood of the exposure density with residual scale and
## shape from in-sample (inner = 1) or inner five-fold out-of-fold (inner = 5) boosting residuals, and
## weight diagnostics for several caps (bandwidth multiple 2, 10 folds, 3 partitions).
## Supplementary Section S3.5 (out-of-fold residual density). Usage: Rscript R/14_density_calibration.R [smoke|full].
## Output: results/<mode>/county/tuning/density_calibration.csv. Smoke mode uses 50 boosting rounds.
args <- commandArgs(trailingOnly = TRUE); mode <- if (length(args)) args[1] else "full"
outdir <- file.path("results", mode, "county", "tuning"); dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
source("R/01_preprocess.R"); source("R/02_estimator.R"); suppressPackageStartupMessages(library(parallel))
xgb_par <- list(nrounds = 200, params = list(eta = 0.05, max_depth = 3, subsample = 0.8, colsample_bytree = 0.8, min_child_weight = 5))
if (mode == "smoke") xgb_par$nrounds <- 50
d <- preprocess("data", list(exposure = "2000_2012", impute = "tpois", top = "gompertz", gompertz_b = 0.1, min_deaths = 10,
                m = 200, reconstruction = "fixed", strata_cut = "q3", covariates = "main", smooth_sd = 0))
groups <- c("All counties", "High income, high Black %", "High income, low Black %", "Low income, high Black %", "Low income, low Black %")
caps <- list(none = list(floor = 0), soft_01 = list(soft = 0.01), soft_02 = list(soft = 0.02), hard_02 = list(floor = 0.02))
jobs <- expand.grid(group = groups, inner = c(1, 5), r = 1:3, stringsAsFactors = FALSE)
out <- mclapply(seq_len(nrow(jobs)), function(k) { jb <- jobs[k, ]
  sel <- if (jb$group == "All counties") seq_along(d$T) else which(d$stratum == jb$group)
  dat <- list(Q = d$Q[sel, ], u = d$u, T = d$T[sel], X = d$X[sel, ]); n <- length(dat$T)
  h <- 2 * sd(dat$T) * n^(-1/4); doses <- quantile(dat$T, seq(.05, .95, length.out = 21))
  set.seed(500 + k); folds <- sample(rep(1:10, length.out = n))
  nu <- crossfit_nuisances(dat, folds, function(dd) scale(dd$X), list(floor = 0, inner = jb$inner), xgb_par)
  do.call(rbind, lapply(names(caps), function(cn) { wo <- modifyList(list(floor = 0, soft = 0, trim_q = 1, hajek = FALSE), caps[[cn]])
    nu$wopt <- wo; nu$fT <- effective_density(nu$fraw, wo)
    st <- sapply(doses, function(t) { w <- weights_at(nu, dat$T, t, h); c(mean(w), sum(w)^2 / sum(w^2), max(w) / sum(w)) })
    data.frame(group = jb$group, inner = jb$inner, r = jb$r, cap = cn, loglik = mean(log(nu$fraw)),
               mw5 = st[1, 1], mw50 = st[1, 11], mw95 = st[1, 21], mw_mean = mean(st[1, ]),
               ess_min = min(st[2, ]), ess50 = st[2, 11], maxshare = max(st[3, ])) })) },
  mc.cores = as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "8")), mc.preschedule = FALSE)
a <- aggregate(cbind(loglik, mw5, mw50, mw95, mw_mean, ess_min, ess50, maxshare) ~ group + inner + cap, do.call(rbind, out), mean)
print(a[order(a$group, a$cap, a$inner), ], digits = 3, row.names = FALSE)
write.csv(a, file.path(outdir, "density_calibration.csv"), row.names = FALSE)
