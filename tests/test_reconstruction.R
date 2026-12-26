## Unit checks of the age reconstruction in R/01_preprocess.R, on an artificial death
## vector (no data needed): monotone quantiles on [0, 110], exact class probabilities at
## the class boundaries, uniformity within a class, the Gompertz open class, and the
## archived equal-bin map. Run from the repository root: Rscript tests/test_reconstruction.R
source("R/01_preprocess.R")
tail <- gompertz_tail(m85 = 0.137, b = 0.1)
deaths <- c(5, 1, 1, 1, 2, 3, 8, 12, 30, 60, 90, 120, 110)
u <- (seq_len(5000) - 0.5) / 5000
q <- quantile_from_counts(deaths, u, tail)
stopifnot(all(diff(q) >= 0), min(q) >= 0, max(q) <= 110)
## class probabilities are reproduced exactly at the finite class boundaries
Fb <- sapply(AGE_BREAKS[2:13], function(a) mean(q < a))
stopifnot(max(abs(Fb - cumsum(deaths / sum(deaths))[1:12])) < 1e-3)
## within-class uniformity: the 25-34 class median is 30
p <- deaths / sum(deaths); c0 <- sum(p[1:6]); stopifnot(abs(quantile_from_counts(deaths, c0 + p[7] / 2, tail) - 30) < 1e-8)
## Gompertz tail: mass on [85,110], median above 85 and below 100
qt <- quantile_from_counts(deaths, 1 - p[13] / 2, tail); stopifnot(qt > 85, qt < 100)
## legacy map reproduces the archived equal bins
ql <- quantile_legacy(deaths, u); stopifnot(min(ql) >= 1, max(ql) <= 110, abs(quantile_legacy(deaths, 1) - 110) < 1e-8)
cat("All reconstruction checks passed. Median age in the 85+ class:", round(qt, 2), "\n")
