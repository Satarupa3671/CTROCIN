## 08_tuning.R -- usage: Rscript R/08_tuning.R [smoke|full]
## Tuning diagnostics that do not use the estimated exposure contrasts:
##   (a) number of folds: out-of-fold loss of the outcome regression and the exposure density;
##   (b) bandwidth: leave-one-out cross-validation of the doubly robust pseudo-outcome;
##   (c) density cap: effective sample sizes and largest weight shares at the 21 doses;
## each for the two exposure windows, all counties, truncated-Poisson imputation.
## Supplementary Section S3.5 ("How the specification was chosen"). Outputs in
## results/<mode>/county/tuning/: tuning.rds, folds.csv, bandwidth_cv.csv, density_cap.csv.
args <- commandArgs(trailingOnly = TRUE); mode <- if (length(args)) args[1] else "full"
source("R/01_preprocess.R"); source("R/02_estimator.R")
suppressPackageStartupMessages(library(parallel))
ncores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "4"))
outdir <- file.path("results", mode, "county", "tuning"); dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
xgb_par <- list(nrounds = 200, params = list(eta = 0.05, max_depth = 3, subsample = 0.8,
                                             colsample_bytree = 0.8, min_child_weight = 5))
R <- if (mode == "smoke") 2 else 10
Lgrid <- c(2, 5, 10, 20); cgrid <- c(0.25, 0.35, 0.5, 0.7, 1, 1.4, 2, 2.8, 4)
if (mode == "smoke") { xgb_par$nrounds <- 50; Lgrid <- c(2, 5) }
base <- list(impute = "tpois", top = "gompertz", gompertz_b = 0.1, min_deaths = 10, m = 200,
             reconstruction = "fixed", strata_cut = "q3", covariates = "main", smooth_sd = 0)
design <- function(dd) scale(dd$X)
nowopt <- list(floor = 0, soft = 0, trim_q = 1, hajek = FALSE)

jobs <- expand.grid(window = c("2000_2012", "2000_2016"), L = Lgrid, r = seq_len(R), stringsAsFactors = FALSE)
data_cache <- list()
for (w in unique(jobs$window)) {
  d <- preprocess("data", modifyList(base, list(exposure = w)))
  data_cache[[w]] <- list(Q = d$Q, u = d$u, T = d$T, X = d$X)
}

run_job <- function(k) {
  jb <- jobs[k, ]; dat <- data_cache[[jb$window]]; n <- length(dat$T)
  set.seed(2026 + 1000 * jb$r + jb$L)
  folds <- sample(rep(seq_len(jb$L), length.out = n))
  t0 <- Sys.time()
  nu <- crossfit_nuisances(dat, folds, design, nowopt, xgb_par)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  h0 <- sd(dat$T) * n^(-1/4)
  cv <- cv_bandwidth(nu, dat$T, cgrid * h0)
  ## density-cap diagnostics at the rule bandwidth and the 21 doses
  doses <- as.numeric(quantile(dat$T, seq(0.05, 0.95, length.out = 21)))
  schemes <- list(none = nowopt,
                  floor_005 = list(floor = 0.005), floor_01 = list(floor = 0.01),
                  floor_02 = list(floor = 0.02), floor_05 = list(floor = 0.05),
                  soft_01 = list(soft = 0.01), soft_02 = list(soft = 0.02), soft_05 = list(soft = 0.05),
                  trim_99 = list(trim_q = 0.99), trim_95 = list(trim_q = 0.95),
                  hajek_soft_02 = list(soft = 0.02, hajek = TRUE))
  capdiag <- do.call(rbind, lapply(names(schemes), function(sn) {
    wo <- modifyList(nowopt, schemes[[sn]]); nu2 <- nu; nu2$wopt <- wo
    nu2$fT <- effective_density(nu$fraw, wo)
    st <- sapply(doses, function(t) { w <- weights_at(nu2, dat$T, t, h0)
      c(ess = sum(w)^2 / sum(w^2), maxshare = max(w) / sum(w), mean_w = mean(w)) })
    data.frame(scheme = sn, ess5 = st["ess", 1], ess50 = st["ess", 11], ess95 = st["ess", 21],
               ess_min = min(st["ess", ]), maxshare_max = max(st["maxshare", ]),
               mean_w_range = diff(range(st["mean_w", ])), share_modified = mean(nu2$fT > nu$fraw * (1 + 1e-9)))
  }))
  list(window = jb$window, L = jb$L, r = jb$r, secs = secs, n = n, h0 = h0,
       reg_loss = mean(rowMeans(nu$resid^2)), dens_loglik = mean(log(nu$fraw)),
       min_f = min(nu$fraw), q01_f = quantile(nu$fraw, 0.01),
       cv = cv, capdiag = capdiag)
}

t0 <- Sys.time()
res <- mclapply(seq_len(nrow(jobs)), function(k) tryCatch(run_job(k), error = function(e) {
  cat("ERROR job", k, conditionMessage(e), "\n"); NULL }), mc.cores = ncores, mc.preschedule = FALSE)
saveRDS(res, file.path(outdir, "tuning.rds"))
cat(sprintf("Tuning done in %.1f min\n", as.numeric(difftime(Sys.time(), t0, units = "mins"))))

## summaries
res <- Filter(Negate(is.null), res)
nl <- do.call(rbind, lapply(res, function(x) data.frame(window = x$window, L = x$L, r = x$r,
        reg_loss = x$reg_loss, dens_loglik = x$dens_loglik, secs = x$secs, min_f = x$min_f, q01_f = x$q01_f)))
s1 <- aggregate(cbind(reg_loss, dens_loglik, secs, min_f, q01_f) ~ window + L, nl, mean)
s1sd <- aggregate(cbind(reg_loss, dens_loglik) ~ window + L, nl, sd)
names(s1sd)[3:4] <- c("reg_loss_sd", "dens_loglik_sd")
s1 <- merge(s1, s1sd); write.csv(s1, file.path(outdir, "folds.csv"), row.names = FALSE); print(s1)
cvt <- do.call(rbind, lapply(res, function(x) cbind(window = x$window, L = x$L, r = x$r, c = cgrid, x$cv)))
s2 <- aggregate(cbind(risk, covered, h) ~ window + L + c, cvt, mean)
write.csv(s2, file.path(outdir, "bandwidth_cv.csv"), row.names = FALSE)
for (w in unique(s2$window)) for (L in unique(s2$L)) {
  z <- s2[s2$window == w & s2$L == L, ]; cat(w, "L =", L, " CV-optimal c =", z$c[which.min(z$risk)],
     " h =", round(z$h[which.min(z$risk)], 3), " risk ratio to c=1:", round(min(z$risk) / z$risk[z$c == 1], 4), "\n") }
cd <- do.call(rbind, lapply(res, function(x) cbind(window = x$window, L = x$L, x$capdiag)))
s3 <- aggregate(cbind(ess5, ess50, ess95, ess_min, maxshare_max, share_modified) ~ window + scheme, cd[cd$L == 5, ], mean)
write.csv(s3, file.path(outdir, "density_cap.csv"), row.names = FALSE); print(s3, digits = 3)
