## 11_tuning_report.R -- figure and LaTeX rows for the outcome-blind tuning diagnostics
## (R/08_tuning.R folds, R/09_bandwidth_cv.R bandwidth, density_calibration.csv caps).
## Usage: Rscript R/11_tuning_report.R [smoke|full], after R/08, 09, 12 and 14.
## Writes results/<mode>/county/paper/fig_tuning.pdf (Supplementary Figure
## fig:data:mort:tuning) and prints the rows of the density-floor table (tab:county-floor).
args <- commandArgs(trailingOnly = TRUE); mode <- if (length(args)) args[1] else "full"
td <- file.path("results", mode, "county", "tuning"); pdir <- file.path("results", mode, "county", "paper"); dir.create(pdir, showWarnings = FALSE)
cv <- read.csv(file.path(td, "bandwidth_cv_ll.csv"))
a <- aggregate(risk_ll ~ window + group + c, cv, mean)
groups <- c("All counties", "High income, high Black %", "High income, low Black %", "Low income, high Black %", "Low income, low Black %")
glab <- c("All counties", "High inc., high % Black", "High inc., low % Black", "Low inc., high % Black", "Low inc., low % Black")
cols <- c("black", "#1B9E77", "#D95F02", "#7570B3", "#E7298A")
sp <- read.csv(file.path(td, "spread_search.csv")); sp <- sp[sp$imp == "tpois" & sp$hmult == 3, ]
pdf(file.path(pdir, "fig_tuning.pdf"), width = 9, height = 3.6)
par(mfrow = c(1, 2), mar = c(4.2, 4.4, 2, 0.8))
plot(NA, xlim = range(a$c), ylim = c(1, 1.06), log = "x", las = 1, xlab = expression("Bandwidth multiple of" ~ hat(sigma)[T] * n^{-1/4}),
     ylab = "Cross-validation risk / minimum", main = "Bandwidth", cex.main = 0.95)
for (k in seq_along(groups)) { z <- a[a$window == "2000_2012" & a$group == groups[k], ]
  lines(z$c, z$risk_ll / min(z$risk_ll), col = cols[k], lwd = if (k == 1) 2 else 1.2, type = "b", pch = 16, cex = 0.5) }
abline(v = 3, lty = 3, col = "grey40")
legend("topright", glab, col = cols, lwd = c(2, rep(1.2, 4)), bty = "n", cex = 0.7)
sch <- c(none = "None", soft_005 = "0.005", soft_01 = "0.01", soft_02 = "0.02", soft_05 = "0.05")
M <- sapply(groups, function(g) sapply(names(sch), function(s) sp$maxshare[sp$group == g & sp$cap == s]))
barplot(t(M), beside = TRUE, names.arg = sch, col = cols, las = 1, ylim = c(0, 1), ylab = "Largest weight share of one county",
        xlab = "Soft density floor", main = "Density floor (bandwidth multiple 3)", cex.main = 0.95, cex.names = 0.85)
abline(h = 0.1, lty = 3, col = "grey40")
dev.off()
cat("% floor table rows: min ESS over 21 levels / largest weight share, bandwidth multiple 3\n")
for (s in names(sch)) cat(sch[s], " & ", paste(sapply(groups, function(g) { z <- sp[sp$group == g & sp$cap == s, ]
  sprintf("%.1f & %.2f", z$ess_min, z$maxshare) }), collapse = " & "), " \\\\\n", sep = "")
cat("% rho by floor, all counties\n"); print(sp[sp$group == "All counties", c("cap", "q_spread", "rho", "maxshare")])
f <- read.csv(file.path(td, "folds.csv")); f <- f[f$window == "2000_2012", ]; f <- f[order(f$L), ]
cat("% folds\n"); print(f[, c("L", "reg_loss", "dens_loglik")], digits = 4, row.names = FALSE)
z <- a[a$window == "2000_2012" & a$group == "All counties", ]; cat("% CV ratios all counties\n"); print(data.frame(c = z$c, ratio = round(z$risk_ll / min(z$risk_ll), 4)))
cal_old <- read.csv(file.path(td, "density_calibration.csv")); print(aggregate(loglik ~ group + inner, cal_old, mean))
