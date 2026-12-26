## 05_figures.R  --  usage: Rscript R/05_figures.R [smoke|full]
## Figures and tables from results/<mode>/county/*.rds. Light; can be run locally on returned output.
## Working figures for every task (ferf_*.pdf, contrast_*.pdf, sensitivity_5_95.pdf),
## the summary table summary_contrasts.csv (one row per task and contrast) and
## reconstruction_example.pdf (one county; county-level, not for redistribution).
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "full"
indir <- file.path("results", mode, "county"); figdir <- file.path(indir, "figures")
dir.create(figdir, showWarnings = FALSE)
source("R/01_preprocess.R")
files <- list.files(indir, pattern = "\\.rds$", full.names = TRUE)
res <- setNames(lapply(files, readRDS), sub("\\.rds$", "", basename(files)))
lab <- c("5th - 50th percentile", "50th - 95th percentile", "5th - 95th percentile")

## density from a quantile function on a fine age grid: f(Q(u)) = 1 / Q'(u)
qf_to_density <- function(q, u, ages = seq(0, 110, by = 0.5), bw = 1.5) {
  q <- cummax(q)                                   # monotone projection (Proposition prop:proj)
  ## distribution function by inverting Q, then smoothed derivative
  Fa <- approx(q, u, xout = ages, rule = 2, ties = "ordered")$y
  f <- c(0, diff(Fa)) / diff(ages)[1]
  W <- outer(ages, ages, function(a, b) dnorm(a - b, sd = bw))   # Gaussian smoothing,
  f <- as.numeric(W %*% f) / rowSums(W)                           # renormalized at the edges
  list(age = ages, dens = f / sum(f * diff(ages)[1]))
}

summ <- list()
for (nm in names(res)) {
  r <- res[[nm]]; u <- r$fit$u
  ## 1. estimated age-at-death densities across exposure levels
  pdf(file.path(figdir, paste0("ferf_", nm, ".pdf")), width = 6.5, height = 4.2)
  cols <- hcl.colors(length(r$doses), "viridis")
  dl <- lapply(seq_along(r$doses), function(j) qf_to_density(r$fit$theta[j, ], u))
  plot(NA, xlim = c(0, 110), ylim = c(0, max(sapply(dl, function(z) max(z$dens))) * 1.05),
       xlab = "Age at death (years)", ylab = "Density",
       main = sprintf("%s (n = %d)", r$stratum, r$n), cex.main = 0.95)
  for (j in seq_along(dl)) lines(dl[[j]]$age, dl[[j]]$dens, col = cols[j], lwd = 1.2)
  legend("topleft", bty = "n", cex = 0.8, lwd = 2, col = cols[c(1, 11, 21)],
         legend = sprintf("PM2.5 = %.1f (%s pct.)", r$doses[c(1, 11, 21)], c("5th", "50th", "95th")))
  dev.off()
  ## 2. contrast curves with pointwise Wald, simultaneous and HulC intervals
  pdf(file.path(figdir, paste0("contrast_", nm, ".pdf")), width = 9, height = 3.2)
  par(mfrow = c(1, 3), mar = c(4, 4, 2.2, 1))
  for (k in 1:3) {
    inf <- r$inference[[k]]
    lo <- inf$sim_lo; hi <- inf$sim_hi
    yl <- range(c(inf$lo, inf$hi, lo, hi, if (!is.null(r$hulc)) c(r$hulc$lwr[k, ], r$hulc$upr[k, ])), na.rm = TRUE)
    plot(u, inf$est, type = "n", ylim = yl, xlab = "Probability level u",
         ylab = "Difference in quantile (years)", main = lab[k], cex.main = 0.95)
    if (!is.null(r$hulc)) polygon(c(u, rev(u)), c(r$hulc$lwr[k, ], rev(r$hulc$upr[k, ])),
                                  col = adjustcolor("cyan3", 0.35), border = NA)
    ok <- !is.na(lo)
    polygon(c(u[ok], rev(u[ok])), c(lo[ok], rev(hi[ok])), col = adjustcolor("grey60", 0.35), border = NA)
    polygon(c(u, rev(u)), c(inf$lo, rev(inf$hi)), col = adjustcolor("darkorange", 0.45), border = NA)
    lines(u, inf$est, lwd = 1.3); abline(h = 0, lty = 3)
    mtext(sprintf("norm test p = %.3f", inf$norm_p), side = 3, line = 0.1, cex = 0.65)
  }
  dev.off()
  for (k in 1:3) {
    inf <- r$inference[[k]]; keep <- u >= 0.01 & u <= 0.99
    summ[[length(summ) + 1]] <- data.frame(
      task = r$task, stratum = r$stratum, n = r$n, bandwidth = r$h,
      t_low = r$doses[c(1, 11, 1)[k]], t_high = r$doses[c(11, 21, 21)[k]], contrast = lab[k],
      ess_low = r$fit$ess[c(1, 11, 1)[k]], ess_high = r$fit$ess[c(11, 21, 21)[k]],
      density_truncated = r$fit$trunc,
      max_abs_contrast = max(abs(inf$est[keep])), u_at_max = u[keep][which.max(abs(inf$est[keep]))],
      mean_contrast = mean(inf$est), norm_stat = inf$norm_stat, norm_p = inf$norm_p,
      frac_u_wald_excl0 = mean((inf$lo > 0 | inf$hi < 0)[keep]),
      sim_band_excl0 = any((inf$sim_lo > 0 | inf$sim_hi < 0)[keep]),
      median_wald_width = median((inf$hi - inf$lo)[keep]),
      frac_u_hulc_excl0 = if (is.null(r$hulc)) NA else mean((r$hulc$lwr[k, ] > 0 | r$hulc$upr[k, ] < 0)[keep], na.rm = TRUE),
      median_hulc_width = if (is.null(r$hulc)) NA else median((r$hulc$upr[k, ] - r$hulc$lwr[k, ])[keep], na.rm = TRUE),
      frac_u_hulc_na = if (is.null(r$hulc)) NA else mean(is.na(r$hulc$lwr[k, keep])),
      deaths_median = r$recon$deaths_median, imputed_share_median = r$recon$imputed_share_median,
      seconds = r$seconds)
  }
}
tab <- do.call(rbind, summ)
write.csv(tab, file.path(indir, "summary_contrasts.csv"), row.names = FALSE)

## 3. sensitivity: 5th - 95th contrast for the main all-county fit and each variant
pdf(file.path(figdir, "sensitivity_5_95.pdf"), width = 7, height = 4.5)
sn <- names(res)[grepl("^sens_|^main_All", names(res))]
cols <- c("black", hcl.colors(length(sn) - 1, "Dark 3"))
yl <- range(sapply(res[sn], function(r) range(r$inference[[3]]$est[r$fit$u >= 0.01 & r$fit$u <= 0.99])))
plot(NA, xlim = c(0, 1), ylim = yl, xlab = "Probability level u",
     ylab = "Difference in quantile (years)", main = "5th - 95th percentile contrast: sensitivity analyses",
     cex.main = 0.95)
for (i in seq_along(sn)) lines(res[[sn[i]]]$fit$u, res[[sn[i]]]$inference[[3]]$est, col = cols[i],
                                lwd = if (i == 1) 2.2 else 1)
abline(h = 0, lty = 3)
legend("topright", bty = "n", cex = 0.6, col = cols, lwd = 1.5, legend = sub("^(main|sens)_", "", sn))
dev.off()

## 4. reconstruction check: one county, class histogram vs corrected and legacy densities
cfg <- res[[grep("^main_All", names(res))[1]]]$cfg
d <- preprocess("data", cfg)
j <- which.min(abs(d$total_reported - median(d$total_reported)))
pdf(file.path(figdir, "reconstruction_example.pdf"), width = 6.5, height = 4.2)
p <- d$deaths[j, ] / sum(d$deaths[j, ]); w <- diff(AGE_BREAKS)
plot(NA, xlim = c(0, 110), ylim = c(0, max(p / w) * 1.6), xlab = "Age at death (years)", ylab = "Density",
     main = sprintf("County FIPS %05d: %d reported deaths", d$fips[j], d$total_reported[j]), cex.main = 0.95)
rect(AGE_BREAKS[-14], 0, AGE_BREAKS[-1], p / w, col = "grey90", border = "grey60")
uu <- (seq_len(2000) - 0.5) / 2000
dc <- qf_to_density(quantile_from_counts(d$deaths[j, ], uu, gompertz_tail(d$rate[["85+"]], cfg$gompertz_b)), uu, bw = 0.5)
dl <- qf_to_density(quantile_legacy(d$deaths[j, ], uu), uu, bw = 0.5)
lines(dc$age, dc$dens, lwd = 2); lines(dl$age, dl$dens, lwd = 1.5, col = "firebrick", lty = 2)
legend("topleft", bty = "n", cex = 0.8, lwd = 2, col = c("black", "firebrick"), lty = 1:2,
       legend = c("CDC class boundaries (corrected)", "equal bins 1-110 (archived code)"))
dev.off()
cat("Wrote", length(list.files(figdir)), "figures and summary_contrasts.csv to", indir, "\n")
