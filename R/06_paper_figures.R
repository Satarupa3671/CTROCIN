## 06_paper_figures.R  --  usage: Rscript R/06_paper_figures.R [smoke|full]
## Manuscript figures and LaTeX table rows from results/<mode>/county/*.rds.
## Writes results/<mode>/county/paper/: fig_strata_densities.pdf (main text),
## fig_contrasts_<group>.pdf (main text), fig_all_densities.pdf, fig_all_contrasts.pdf,
## fig_sensitivity.pdf and fig_reconstruction.pdf (supplement; the last shows one
## county), and numbers_for_text.txt with every number quoted in the text.
## In the manuscript folder the figures are named county_*.pdf instead of fig_*.pdf.
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "full"
indir <- file.path("results", mode, "county"); pdir <- file.path(indir, "paper"); dir.create(pdir, showWarnings = FALSE)
source("R/01_preprocess.R")
rd <- function(nm) readRDS(file.path(indir, paste0(nm, ".rds")))
strata <- c("High_income_high_Black_", "High_income_low_Black_", "Low_income_high_Black_", "Low_income_low_Black_")
stitle <- c("High income, high % Black", "High income, low % Black", "Low income, high % Black", "Low income, low % Black")
## Diverging blue-grey-red scale by exposure percentile within each analysis: dark blue at the
## 5th percentile, light grey at the median, dark red at the 95th, so the two ends stand out.
pal <- colorRampPalette(c("#053061", "#2166AC", "#6BAED6", "#D9D9D9", "#FC9272", "#CB181D", "#67001F"))
pcols <- pal(21)

## Display density from an estimated quantile function: monotone projection
## (cummax), inversion to a distribution function on a 0.5-year grid, differencing
## and Gaussian smoothing with sd bw years, renormalized to integrate to one.
qf_to_density <- function(q, u, ages = seq(0, 110, by = 0.5), bw = 2.5) {
  q <- cummax(q)
  Fa <- approx(q, u, xout = ages, rule = 2, ties = "ordered")$y
  f <- c(0, diff(Fa)) / 0.5
  W <- outer(ages, ages, function(a, b) dnorm(a - b, sd = bw))
  f <- as.numeric(W %*% f) / rowSums(W)
  list(age = ages, dens = f / sum(f * 0.5))
}
dens_list <- function(r) lapply(seq_along(r$doses), function(j) qf_to_density(r$fit$theta[j, ], r$fit$u))
## draw order: the median first, then outward, so the extreme (darkest) curves are on top
draw_order <- function(J) order(abs(seq_len(J) - (J + 1) / 2))
## horizontal colour key in the upper-left corner: exposure in ug/m3 at 5th, 50th, 95th percentiles
colorkey <- function(r) {
  u <- par("usr"); x0 <- u[1] + 0.05 * diff(u[1:2]); x1 <- u[1] + 0.55 * diff(u[1:2])
  y1 <- u[4] - 0.04 * diff(u[3:4]); y0 <- u[4] - 0.11 * diff(u[3:4])
  xs <- seq(x0, x1, length.out = 22)
  rect(xs[-22], y0, xs[-1], y1, col = pcols, border = NA); rect(x0, y0, x1, y1, border = "grey30", lwd = 0.6)
  text(c(x0, (x0 + x1) / 2, x1), y0, sprintf("%.1f", r$doses[c(1, 11, 21)]), pos = 1, cex = 0.7, offset = 0.25)
  text(x1, (y0 + y1) / 2, expression(PM[2.5] ~ (mu * g/m^3)), pos = 4, cex = 0.7)
}
top_room <- function(yr, f = 0.25) c(yr[1], yr[2] + f * diff(yr))
dens_panel <- function(r, main, dl = dens_list(r), xlim = c(65, 100)) {
  age <- dl[[1]]$age; inw <- age >= xlim[1] & age <= xlim[2]
  yr <- range(sapply(dl, function(z) range(z$dens[inw])))
  plot(NA, xlim = xlim, ylim = top_room(yr), xlab = "Age at death (years)", ylab = "Density",
       main = sprintf("%s (n = %d)", main, r$n), cex.main = 0.95, las = 1, cex.axis = 0.85)
  for (j in draw_order(length(dl))) lines(age, dl[[j]]$dens, col = pcols[j], lwd = 1.8)
  colorkey(r)
}
## density minus its average over the 21 exposure levels
ddiff_panel <- function(r, dl = dens_list(r), key = FALSE) {
  age <- dl[[1]]$age; D <- sapply(dl, `[[`, "dens"); C <- 1000 * (D - rowMeans(D)); iw <- age >= 30
  plot(NA, xlim = c(30, 105), ylim = top_room(range(C[iw, ]), if (key) 0.25 else 0), xlab = "Age at death (years)",
       ylab = expression("Density minus average" ~ (10^{-3})), las = 1, cex.lab = 0.85, cex.axis = 0.85)
  abline(h = 0, col = "grey60")
  for (j in draw_order(ncol(C))) lines(age, C[, j], col = pcols[j], lwd = 1.6)
  if (key) colorkey(r)
}
## quantile function minus its average over the 21 exposure levels, in years
qshift_panel <- function(r, key = FALSE) {
  u <- r$fit$u; iu <- u >= 0.05 & u <= 0.99; S <- sweep(r$fit$theta, 2, colMeans(r$fit$theta))
  plot(NA, xlim = c(0.05, 0.99), ylim = top_room(range(S[, iu]), if (key) 0.25 else 0), xlab = "Quantile level",
       ylab = "Quantile minus average (years)", las = 1, cex.lab = 0.85, cex.axis = 0.85)
  abline(h = 0, col = "grey60")
  for (j in draw_order(nrow(S))) lines(u[iu], S[j, iu], col = pcols[j], lwd = 1.6)
  if (key) colorkey(r)
}
## median age at death against exposure, points in the colours of the curves, pointwise 95% intervals
dose_panel <- function(r) {
  i <- which.min(abs(r$fit$u - 0.5)); y <- r$fit$theta[, i]; se <- r$fit$theta_se[, i]
  plot(NA, xlim = range(r$doses), ylim = range(c(y - 1.96 * se, y + 1.96 * se)), las = 1, cex.axis = 0.85, cex.lab = 0.85,
       xlab = expression(PM[2.5] ~ (mu * g/m^3)), ylab = "Median age at death (years)")
  polygon(c(r$doses, rev(r$doses)), c(y - 1.96 * se, rev(y + 1.96 * se)), col = "grey90", border = NA)
  lines(r$doses, y, col = "grey50"); points(r$doses, y, pch = 21, bg = pcols, col = "grey20", cex = 1.25)
}

## Figure: densities by group (main text), same type as before: a 2 x 2 grid of density panels
rs <- lapply(paste0("main_", strata), rd)
dls <- lapply(rs, dens_list)
pdf(file.path(pdir, "fig_strata_densities.pdf"), width = 8, height = 6.6)
par(mfrow = c(2, 2), mar = c(4, 4.6, 2.5, 0.8))
for (k in 1:4) dens_panel(rs[[k]], stitle[k], dls[[k]])
dev.off()

## Figure: all-county densities (supplement), one density panel
ra <- rd("main_All_counties"); dla <- dens_list(ra)
pdf(file.path(pdir, "fig_all_densities.pdf"), width = 6.2, height = 4.4)
par(mar = c(4, 4.6, 2.5, 0.8)); dens_panel(ra, "All counties", dla)
dev.off()

## Figure: contrasts with Wald, simultaneous and HulC intervals
contrast_fig <- function(r, file, ylab_years = TRUE, urange = c(0.05, 0.99)) {
  ## plotted on quantile levels urange; the infant deaths below 0.05 would otherwise set the axis
  lab <- c("5th minus 50th percentile", "50th minus 95th percentile", "5th minus 95th percentile")
  pdf(file, width = 9, height = 3.3)
  par(mfrow = c(1, 3), mar = c(4, 4.3, 2.2, 0.6))
  w <- r$fit$u >= urange[1] - 1e-9 & r$fit$u <= urange[2] + 1e-9; u <- r$fit$u[w]
  for (k in 1:3) {
    inf <- r$inference[[k]]
    hl <- if (!is.null(r$hulc)) r$hulc$lwr[k, w] else NULL; hu <- if (!is.null(r$hulc)) r$hulc$upr[k, w] else NULL
    yl <- range(c(inf$lo[w], inf$hi[w], inf$sim_lo[w], inf$sim_hi[w], hl, hu, 0), na.rm = TRUE)
    plot(u, inf$est[w], type = "n", ylim = yl, xlim = urange, xlab = "Quantile level u",
         ylab = "Difference in age at death (years)", main = lab[k], cex.main = 0.95, las = 1)
    if (!is.null(hl)) {
      ok <- !is.na(hl)
      polygon(c(u[ok], rev(u[ok])), c(hl[ok], rev(hu[ok])), col = adjustcolor("cyan3", 0.35), border = NA)
    }
    polygon(c(u, rev(u)), c(inf$lo[w], rev(inf$hi[w])), col = adjustcolor("darkorange2", 0.55), border = NA)
    ok <- !is.na(inf$sim_lo[w])
    lines(u[ok], inf$sim_lo[w][ok], lty = 2, lwd = 0.9); lines(u[ok], inf$sim_hi[w][ok], lty = 2, lwd = 0.9)
    lines(u, inf$est[w], lwd = 1.4); abline(h = 0, lty = 3, col = "grey40")
  }
  dev.off()
}
contrast_fig(ra, file.path(pdir, "fig_all_contrasts.pdf"))
for (k in 1:4) contrast_fig(rs[[k]], file.path(pdir, paste0("fig_contrasts_", strata[k], ".pdf")))

## Figure: sensitivity of the 5th - 95th contrast (supplement)
sens <- c(main_All_counties = "Main analysis", sens_previous_main = "Previous specification",
          sens_legacy_bins = "Equal bins (archived)", sens_impute_rate = "Expected counts capped at 9",
          sens_impute_zero = "Suppressed classes = 0", sens_impute_nine = "Suppressed classes = 9",
          sens_top_uniform_100 = "85+ uniform on [85,100]", sens_smooth_2yr = "Smoothed, sd 2 years",
          sens_min_deaths_100 = "At least 100 deaths", sens_exposure_2012 = "Exposure 2012",
          sens_exposure_2000_16 = "Exposure 2000-2016", sens_bandwidth_rule = "Bandwidth rule (x 1)", sens_bandwidth_2 = "Bandwidth x 2",
          sens_bandwidth_4 = "Bandwidth x 4", sens_folds_5 = "Five folds", sens_region_adjusted = "Census region added",
          sens_covariates_archived = "Archived 13 covariates", sens_density_hard_02 = "Hard floor 0.02, unnormalized",
          sens_density_soft_02 = "Soft floor 0.02", sens_density_none = "No density cap", sens_density_insample = "In-sample residual density")
sens <- sens[file.exists(file.path(indir, paste0(names(sens), ".rds")))]
rsn <- lapply(names(sens), rd)
pdf(file.path(pdir, "fig_sensitivity.pdf"), width = 9, height = 4.6)
layout(matrix(1:2, 1), widths = c(1, 0.42)); par(mar = c(4, 4.3, 1, 0.5))
yl <- range(sapply(rsn, function(r) range(r$inference[[3]]$est)))
cols <- c("black", hcl.colors(length(rsn) - 1, "Dark 3"))
plot(NA, xlim = c(0, 1), ylim = yl, xlab = "Quantile level u", ylab = "Difference in age at death (years)", las = 1)
for (i in rev(seq_along(rsn))) lines(rsn[[i]]$fit$u, rsn[[i]]$inference[[3]]$est, col = cols[i],
                                     lwd = if (i == 1) 2.4 else 1.1, lty = if (i == 3) 2 else 1)
abline(h = 0, lty = 3, col = "grey40")
par(mar = c(4, 0, 1, 0)); plot.new()
legend("left", bty = "n", cex = 0.8, col = cols, lwd = c(2.4, rep(1.1, length(rsn) - 1)),
       lty = c(1, 1, 2, rep(1, length(rsn) - 3)), legend = sens)
dev.off()

## Figure: reconstruction for one county (supplement)
cfg <- ra$cfg; d <- preprocess("data", cfg)
j <- which.min(abs(d$total_reported - median(d$total_reported)))
pdf(file.path(pdir, "fig_reconstruction.pdf"), width = 6.5, height = 4.2)
par(mar = c(4, 4.3, 1, 0.8))
p <- d$deaths[j, ] / sum(d$deaths[j, ]); w <- diff(AGE_BREAKS)
uu <- (seq_len(4000) - 0.5) / 4000
dc <- qf_to_density(quantile_from_counts(d$deaths[j, ], uu, gompertz_tail(d$rate[["85+"]], cfg$gompertz_b)), uu, bw = 0.3)
dl <- qf_to_density(quantile_legacy(d$deaths[j, ], uu), uu, bw = 0.3)
plot(NA, xlim = c(0, 110), ylim = c(0, max(c(dc$dens, dl$dens[dl$age < 109])) * 1.05),
     xlab = "Age at death (years)", ylab = "Density", las = 1)
rect(AGE_BREAKS[-14], 0, AGE_BREAKS[-1], p / w, col = "grey92", border = "grey65")
lines(dc$age, dc$dens, lwd = 2); lines(dl$age, dl$dens, lwd = 1.5, col = "firebrick", lty = 2)
legend("topleft", bty = "n", cex = 0.8, lwd = c(2, 1.5), col = c("black", "firebrick"), lty = 1:2,
       legend = c("CDC age classes, Gompertz tail above 85", "Equal bins on [1, 110]"))
dev.off()

## Numbers for the text
fmt <- function(x, d = 2) formatC(x, format = "f", digits = d)
out <- c()
for (nm in c("main_All_counties", paste0("main_", strata))) {
  r <- rd(nm); u <- r$fit$u; keep <- u >= 0.01 & u <= 0.99
  out <- c(out, sprintf("%s: n=%d h=%.3f doses(5,50,95)=%s ESS(5,50,95)=%s npos=%s trunc=%.3f",
                        nm, r$n, r$h, paste(fmt(r$doses[c(1, 11, 21)]), collapse = "/"),
                        paste(fmt(r$fit$ess[c(1, 11, 21)], 1), collapse = "/"),
                        paste(round(r$fit$npos[c(1, 11, 21)]), collapse = "/"), r$fit$trunc))
  for (k in 1:3) {
    inf <- r$inference[[k]]
    ex <- (inf$lo > 0 | inf$hi < 0) & keep
    sx <- (inf$sim_lo > 0 | inf$sim_hi < 0) & keep
    hx <- if (is.null(r$hulc)) rep(FALSE, length(u)) else ((r$hulc$lwr[k, ] > 0 | r$hulc$upr[k, ] < 0) & keep)
    hx[is.na(hx)] <- FALSE
    rng <- function(x) if (any(x)) paste(fmt(range(u[x])), collapse = "-") else "none"
    out <- c(out, sprintf("  k=%d est@u(.01,.05,.1,.25,.5,.75,.9,.95,.99)=%s | min=%.2f@%.3f max=%.2f@%.3f | normstat=%.3g p=%.4f crit=%.3g simcrit=%.2f | Wald excl0 frac=%.2f range=%s | sim excl0 frac=%.2f range=%s | HulC excl0 frac=%.2f range=%s NA=%.2f | medW wald=%.2f hulc=%s",
      k, paste(fmt(approx(u, inf$est, xout = c(.01, .05, .1, .25, .5, .75, .9, .95, .99))$y), collapse = ","),
      min(inf$est[keep]), u[keep][which.min(inf$est[keep])], max(inf$est[keep]), u[keep][which.max(inf$est[keep])],
      inf$norm_stat, inf$norm_p, inf$norm_crit, inf$crit_sim,
      mean(ex[keep]), rng(ex), mean(sx[keep]), rng(sx), mean(hx[keep]), rng(hx),
      if (is.null(r$hulc)) NA else mean(is.na(r$hulc$lwr[k, keep])),
      median((inf$hi - inf$lo)[keep]),
      if (is.null(r$hulc)) "NA" else fmt(median((r$hulc$upr[k, ] - r$hulc$lwr[k, ])[keep], na.rm = TRUE))))
  }
}
for (nm in names(sens)[-1]) {
  r <- rd(nm); inf <- r$inference[[3]]; u <- r$fit$u
  out <- c(out, sprintf("%s: n=%d h=%.3f est5-95@u(.05,.1,.25,.5,.75)=%s p=%.4f",
                        nm, r$n, r$h, paste(fmt(approx(u, inf$est, xout = c(.05, .1, .25, .5, .75))$y), collapse = ","), inf$norm_p))
}
for (s in strata) {
  nm <- paste0("median_strata_", s); if (!file.exists(file.path(indir, paste0(nm, ".rds")))) next
  r <- rd(nm); out <- c(out, sprintf("%s: n=%d p(5-50,50-95,5-95)=%s", nm, r$n,
                                     paste(sprintf("%.4f", sapply(r$inference, `[[`, "norm_p")), collapse = "/")))
}
writeLines(out, file.path(pdir, "numbers_for_text.txt")); cat(out, sep = "\n")
