## 12_spread_search.R -- how far the estimated distributions move across the 21 exposure levels
## under bandwidth x density cap x suppressed-count imputation, with the order of the curves in
## exposure and the stability of the weights. 10 folds, 3 partitions, 200-point grid.
## Supplementary Section S3.5 (choice of bandwidth multiple 3 and soft floor 0.01).
## Usage: Rscript R/12_spread_search.R [smoke|full]. Output:
## results/<mode>/county/tuning/spread_search.csv. Smoke mode uses 50 boosting rounds
## and one partition.
args <- commandArgs(trailingOnly = TRUE); mode <- if (length(args)) args[1] else "full"
source("R/01_preprocess.R"); source("R/02_estimator.R"); suppressPackageStartupMessages(library(parallel))
ncores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "8"))
outdir <- file.path("results", mode, "county", "tuning"); dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
xgb_par <- list(nrounds = 200, params = list(eta = 0.05, max_depth = 3, subsample = 0.8, colsample_bytree = 0.8, min_child_weight = 5))
imps <- c("tpois", "tpois1", "rate", "five", "zero", "nine")
groups <- c("All counties", "High income, high Black %", "High income, low Black %", "Low income, high Black %", "Low income, low Black %")
hm <- c(0.5, 1, 2, 3, 4)
caps <- list(none = list(floor = 0, soft = 0), soft_005 = list(floor = 0, soft = 0.005), soft_01 = list(floor = 0, soft = 0.01),
             soft_02 = list(floor = 0, soft = 0.02), soft_05 = list(floor = 0, soft = 0.05))
R <- 3
if (mode == "smoke") { xgb_par$nrounds <- 50; R <- 1 }
qf_dens <- function(q, u, ages = seq(40, 105, by = 0.5), bw = 2.5) {
  q <- cummax(q); Fa <- approx(q, u, xout = ages, rule = 2, ties = "ordered")$y
  f <- c(0, diff(Fa)) / 0.5; W <- outer(ages, ages, function(a, b) dnorm(a - b, sd = bw)); as.numeric(W %*% f) / rowSums(W) }
cache <- lapply(setNames(nm = imps), function(im) preprocess("data", list(exposure = "2000_2012", impute = im, top = "gompertz",
  gompertz_b = 0.1, min_deaths = 10, m = 200, reconstruction = "fixed", strata_cut = "q3", covariates = "main", smooth_sd = 0)))
jobs <- expand.grid(imp = imps, group = groups, stringsAsFactors = FALSE)
res <- mclapply(seq_len(nrow(jobs)), function(k) {
  jb <- jobs[k, ]; d <- cache[[jb$imp]]
  sel <- if (jb$group == "All counties") seq_along(d$T) else which(d$stratum == jb$group)
  dat <- list(Q = d$Q[sel, ], u = d$u, T = d$T[sel], X = d$X[sel, ]); n <- length(dat$T)
  doses <- as.numeric(quantile(dat$T, seq(.05, .95, length.out = 21))); h0 <- sd(dat$T) * n^(-1/4)
  nus <- lapply(seq_len(R), function(r) { set.seed(2026 + 1000 * r); folds <- sample(rep(1:10, length.out = n))
    crossfit_nuisances(dat, folds, function(dd) scale(dd$X), list(floor = 0, inner = 5), xgb_par) })
  out <- list()
  for (c in hm) for (cn in names(caps)) {
    wo <- c(caps[[cn]], list(trim_q = 1, hajek = TRUE)); h <- c * h0
    th <- array(0, c(R, 21, ncol(dat$Q))); ms <- ess <- 0
    for (r in seq_len(R)) { nu <- nus[[r]]; nu$wopt <- wo; nu$fT <- effective_density(nu$fraw, wo)
      for (j in 1:21) { w <- weights_at(nu, dat$T, doses[j], h); th[r, j, ] <- colMeans((nu$B0 + doses[j] * nu$B1) + w * nu$resid)
        if (r == 1) { ms <- max(ms, max(w) / sum(w)); ess <- c(ess, sum(w)^2 / sum(w^2)) } } }
    theta <- apply(th, c(2, 3), mean); u <- dat$u; iu <- u >= 0.05 & u <= 0.99
    mage <- rowMeans(theta[, iu]); mage_r <- apply(th[, , iu], c(1, 2), mean)      # R x 21
    D <- t(apply(theta, 1, qf_dens, u = u))                                           # 21 x ages
    out[[length(out) + 1]] <- data.frame(imp = jb$imp, group = jb$group, n = n, hmult = c, h = h, cap = cn,
      q_spread = mean(apply(theta[, iu], 2, sd)),                       # mean over u of sd across doses (years)
      mage_range = diff(range(mage)), mage_5_95 = mage[1] - mage[21],
      dens_spread = max(apply(D, 2, function(z) diff(range(z)))) / max(D), # largest relative gap between curves
      rho = suppressWarnings(cor(doses, mage, method = "spearman")),
      part_sd = sd(mage_r[, 1] - mage_r[, 21]),                         # spread of the 5-95 contrast across partitions
      maxshare = ms, ess_min = min(ess[-1]))
  }
  do.call(rbind, out)
}, mc.cores = ncores, mc.preschedule = FALSE)
bad <- sapply(res, inherits, "try-error"); if (any(bad)) print(res[bad])
S <- do.call(rbind, res[!bad]); write.csv(S, file.path(outdir, "spread_search.csv"), row.names = FALSE)
cat("done", nrow(S), "rows\n")
