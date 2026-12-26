## 13_compare_settings.R -- all-county curves under two settings: the rule bandwidth without a
## density cap (largest spread across exposure levels) and the chosen bandwidth multiple 3 with soft
## floor 0.01; six fold partitions, 10 folds, 200-point grid. Supplementary Section S3.5.
## Usage: Rscript R/13_compare_settings.R [smoke|full]. Output:
## results/<mode>/county/tuning/compare_settings_all_counties.pdf. Smoke mode uses 50 boosting rounds.
args <- commandArgs(trailingOnly = TRUE); mode <- if (length(args)) args[1] else "full"
outdir <- file.path("results", mode, "county", "tuning"); dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
source("R/01_preprocess.R"); source("R/02_estimator.R"); suppressPackageStartupMessages(library(parallel))
xgb_par <- list(nrounds = 200, params = list(eta = 0.05, max_depth = 3, subsample = 0.8, colsample_bytree = 0.8, min_child_weight = 5))
if (mode == "smoke") xgb_par$nrounds <- 50
d <- preprocess("data", list(exposure = "2000_2012", impute = "tpois", top = "gompertz", gompertz_b = 0.1, min_deaths = 10,
                m = 200, reconstruction = "fixed", strata_cut = "q3", covariates = "main", smooth_sd = 0))
dat <- list(Q = d$Q, u = d$u, T = d$T, X = d$X); n <- length(d$T); h0 <- sd(d$T) * n^(-1/4)
doses <- as.numeric(quantile(d$T, seq(.05, .95, length.out = 21)))
nus <- mclapply(1:6, function(r) { set.seed(2026 + 1000 * r); crossfit_nuisances(dat, sample(rep(1:10, length.out = n)), function(dd) scale(dd$X), list(floor = 0, inner = 5), xgb_par) }, mc.cores = 6)
est <- function(c, wo) { wo <- c(wo, list(trim_q = 1, hajek = TRUE)); Reduce(`+`, lapply(nus, function(nu) { nu$wopt <- wo; nu$fT <- effective_density(nu$fraw, wo)
  t(sapply(doses, function(t) colMeans((nu$B0 + t * nu$B1) + weights_at(nu, dat$T, t, c * h0) * nu$resid))) })) / length(nus) }
cfgs <- list("Rule bandwidth, no cap (largest spread)" = est(1, list(floor = 0, soft = 0)),
             "Bandwidth x3, soft cap 0.01 (ordered, stable)" = est(3, list(floor = 0, soft = 0.01)))
pal <- colorRampPalette(c("#053061", "#2166AC", "#4393C3", "#92C5DE", "#F4A582", "#D6604D", "#B2182B", "#67001F")); pc <- pal(21)
qf <- function(q, u, ages = seq(0, 110, by = 0.5), bw = 2.5) { q <- cummax(q); Fa <- approx(q, u, xout = ages, rule = 2, ties = "ordered")$y
  f <- c(0, diff(Fa)) / 0.5; W <- outer(ages, ages, function(a, b) dnorm(a - b, sd = bw)); f <- as.numeric(W %*% f) / rowSums(W); f / sum(f * 0.5) }
ord <- order(abs(1:21 - 11))
pdf(file.path(outdir, "compare_settings_all_counties.pdf"), width = 11, height = 7.5); par(mfrow = c(2, 3), mar = c(4, 4.6, 2.5, 0.8))
for (nm in names(cfgs)) { th <- cfgs[[nm]]; age <- seq(0, 110, by = 0.5); D <- t(apply(th, 1, qf, u = dat$u)); inw <- age >= 65 & age <= 100
  plot(NA, xlim = c(65, 100), ylim = range(D[, inw]), las = 1, xlab = "Age at death (years)", ylab = "Density", main = nm, cex.main = 0.9)
  for (j in ord) lines(age, D[j, ], col = pc[j], lwd = 1.5)
  C <- 1000 * sweep(D, 2, colMeans(D)); plot(NA, xlim = c(30, 105), ylim = range(C[, age >= 30]), las = 1, xlab = "Age at death (years)", ylab = expression("Density minus average over levels" ~ (10^{-3})), main = "Density difference", cex.main = 0.9)
  abline(h = 0, col = "grey70"); for (j in ord) lines(age, C[j, ], col = pc[j], lwd = 1.5)
  iu <- dat$u >= 0.05 & dat$u <= 0.99; S <- sweep(th, 2, colMeans(th))
  plot(NA, xlim = c(0.05, 0.99), ylim = range(S[, iu]), las = 1, xlab = "Quantile level", ylab = "Quantile minus average over levels (years)", main = "Quantile shift", cex.main = 0.9)
  abline(h = 0, col = "grey70"); for (j in ord) lines(dat$u[iu], S[j, iu], col = pc[j], lwd = 1.5) }
dev.off()
