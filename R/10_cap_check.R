## 10_cap_check.R -- largest weight share and ESS at the 21 doses for candidate density caps,
## at the cross-validated bandwidth multiplier (2), 10 folds; all counties and the four groups.
## Supplementary Section S3.5 (density floor). Usage: Rscript R/10_cap_check.R [smoke|full].
## Output: results/<mode>/county/tuning/density_cap_cvh.csv. Smoke mode uses 50 boosting rounds.
args <- commandArgs(trailingOnly = TRUE); mode <- if (length(args)) args[1] else "full"
outdir <- file.path("results", mode, "county", "tuning"); dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
source("R/01_preprocess.R"); source("R/02_estimator.R"); suppressPackageStartupMessages(library(parallel))
xgb_par <- list(nrounds = 200, params = list(eta = 0.05, max_depth = 3, subsample = 0.8, colsample_bytree = 0.8, min_child_weight = 5))
if (mode == "smoke") xgb_par$nrounds <- 50
d <- preprocess("data", list(exposure = "2000_2012", impute = "tpois", top = "gompertz", gompertz_b = 0.1, min_deaths = 10,
                m = 200, reconstruction = "fixed", strata_cut = "q3", covariates = "main", smooth_sd = 0))
groups <- c("All counties", "High income, high Black %", "High income, low Black %", "Low income, high Black %", "Low income, low Black %")
schemes <- list(none = list(), hard_02 = list(floor = 0.02), soft_01 = list(soft = 0.01), soft_02 = list(soft = 0.02),
                soft_05 = list(soft = 0.05), hard_05 = list(floor = 0.05))
out <- mclapply(groups, function(g) {
  sel <- if (g == "All counties") seq_along(d$T) else which(d$stratum == g)
  dat <- list(Q = d$Q[sel, ], u = d$u, T = d$T[sel], X = d$X[sel, ]); n <- length(dat$T)
  h <- 2 * sd(dat$T) * n^(-1/4); doses <- quantile(dat$T, seq(.05, .95, length.out = 21))
  do.call(rbind, lapply(1:3, function(r) { set.seed(90 + r); folds <- sample(rep(1:10, length.out = n))
    nu <- crossfit_nuisances(dat, folds, function(dd) scale(dd$X), list(floor = 0), xgb_par)
    do.call(rbind, lapply(names(schemes), function(sn) { wo <- modifyList(list(floor = 0, soft = 0, trim_q = 1, hajek = TRUE), schemes[[sn]])
      nu$wopt <- wo; nu$fT <- effective_density(nu$fraw, wo)
      st <- sapply(doses, function(t) { w <- weights_at(nu, dat$T, t, h); c(sum(w)^2 / sum(w^2), max(w) / sum(w)) })
      data.frame(group = g, r = r, scheme = sn, h = h, ess5 = st[1, 1], ess50 = st[1, 11], ess95 = st[1, 21],
                 ess_min = min(st[1, ]), maxshare = max(st[2, ])) })) }))
}, mc.cores = 5)
a <- aggregate(cbind(h, ess5, ess50, ess95, ess_min, maxshare) ~ group + scheme, do.call(rbind, out), mean)
a <- a[order(a$group, a$scheme), ]; print(a, digits = 3, row.names = FALSE)
write.csv(a, file.path(outdir, "density_cap_cvh.csv"), row.names = FALSE)
