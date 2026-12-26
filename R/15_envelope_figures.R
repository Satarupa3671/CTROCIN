## Pointwise 95% envelopes on the density scale at the 5th, 50th and 95th exposure percentiles.
## Uses the stored fits only (no re-estimation): for each exposure level, the pointwise 95% Wald limits
## of the estimated quantile function, theta(u) -/+ 1.96 se(u), are made monotone and converted to
## densities with the same display smoothing as the other density figures (Gaussian kernel, sd 2.5 years);
## the envelope at each age is the range of the densities of the estimate and of the two limits.
## Usage: Rscript R/15_envelope_figures.R [full|smoke]
## Writes results/<mode>/county/paper/fig_all_envelopes.pdf (Supplementary Figure
## fig:data:mort:envelopes), fig_strata_envelopes.pdf (main Figure
## fig:data:mort:grp:envelopes) and numbers_envelopes.txt.
args <- commandArgs(trailingOnly = TRUE); mode <- if (length(args)) args[1] else "full"
indir <- file.path("results", mode, "county"); pdir <- file.path(indir, "paper"); dir.create(pdir, showWarnings = FALSE)
rd <- function(nm) readRDS(file.path(indir, paste0(nm, ".rds")))
strata <- c("High_income_high_Black_", "High_income_low_Black_", "Low_income_high_Black_", "Low_income_low_Black_")
stitle <- c("High income, high % Black", "High income, low % Black", "Low income, high % Black", "Low income, low % Black")

qf_to_density <- function(q, u, ages = seq(0, 110, by = 0.5), bw = 2.5) {
  q <- cummax(pmin(pmax(q, 0), 110))
  Fa <- approx(q, u, xout = ages, rule = 2, ties = "ordered")$y
  f <- c(0, diff(Fa)) / 0.5
  W <- outer(ages, ages, function(a, b) dnorm(a - b, sd = bw))
  f <- as.numeric(W %*% f) / rowSums(W)
  list(age = ages, dens = f / sum(f * 0.5))
}
envelope <- function(r, j, z = qnorm(0.975)) {
  th <- r$fit$theta[j, ]; se <- r$fit$theta_se[j, ]; u <- r$fit$u
  d0 <- qf_to_density(th, u); dl <- qf_to_density(th - z * se, u); dh <- qf_to_density(th + z * se, u)
  D <- cbind(d0$dens, dl$dens, dh$dens)
  list(age = d0$age, est = d0$dens, lo = apply(D, 1, min), hi = apply(D, 1, max))
}
ecols <- c("#2166AC", "#7B3294", "#CB181D")      # 5th, 50th, 95th exposure percentiles
env_panel <- function(r, main, xlim = c(65, 100), legend_pos = "topleft") {
  idx <- c(1, 11, 21); E <- lapply(idx, function(j) envelope(r, j))
  inw <- E[[1]]$age >= xlim[1] & E[[1]]$age <= xlim[2]
  lo <- min(sapply(E, function(e) min(e$lo[inw]))); hi <- max(sapply(E, function(e) max(e$hi[inw])))
  yl <- c(lo, hi + 0.35 * (hi - lo))                # room at the top for the key
  plot(NA, xlim = xlim, ylim = yl, xlab = "Age at death (years)", ylab = "Density", main = main,
       cex.main = 0.95, las = 1, xaxs = "i")
  for (k in 1:3) {
    e <- E[[k]]; a <- e$age[inw]
    polygon(c(a, rev(a)), c(e$lo[inw], rev(e$hi[inw])), col = adjustcolor(ecols[k], 0.28), border = NA)
  }
  for (k in 1:3) lines(E[[k]]$age[inw], E[[k]]$est[inw], col = ecols[k], lwd = 1.7)
  legend(legend_pos, bty = "n", cex = 0.72, lwd = 2, col = ecols, seg.len = 1.4,
         legend = sprintf("%s percentile, %.1f", c("5th", "50th", "95th"), r$doses[idx]),
         title = expression(PM[2.5] ~ (mu * g/m^3)))
  invisible(E)
}

ra <- rd("main_All_counties")
pdf(file.path(pdir, "fig_all_envelopes.pdf"), width = 6.2, height = 4.4)
par(mar = c(4, 4.6, 2.5, 0.8)); Ea <- env_panel(ra, "All counties")
dev.off()

rs <- lapply(paste0("main_", strata), rd)
pdf(file.path(pdir, "fig_strata_envelopes.pdf"), width = 8, height = 6.6)
par(mfrow = c(2, 2), mar = c(4, 4.6, 2.5, 0.8))
Es <- lapply(1:4, function(k) env_panel(rs[[k]], stitle[k]))
dev.off()

## numbers for the text: do the envelopes at the 5th and 95th percentiles separate, and where?
sep_ages <- function(E, xlim = c(65, 100)) {
  a <- E[[1]]$age; w <- a >= xlim[1] & a <= xlim[2]
  above <- w & E[[1]]$lo > E[[3]]$hi; below <- w & E[[1]]$hi < E[[3]]$lo
  fmt <- function(s) if (any(s)) paste(range(a[s]), collapse = "-") else "none"
  sprintf("5th above 95th: %s (%d ages); 5th below 95th: %s (%d ages); median rel. width at 50th pct: %.2f",
          fmt(above), sum(above), fmt(below), sum(below),
          median(((E[[2]]$hi - E[[2]]$lo) / E[[2]]$est)[w]))
}
out <- c(paste("All counties:", sep_ages(Ea)), sprintf("%s: %s", stitle, sapply(Es, sep_ages)))
writeLines(out, file.path(pdir, "numbers_envelopes.txt")); cat(out, sep = "\n")
