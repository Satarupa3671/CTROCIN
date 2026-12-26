## 03_hulc.R
## Adaptive HulC (Kuchibhotla, Balakrishnan and Wasserman, 2024, Algorithm 2), applied
## coordinatewise to the contrast curves on the quantile grid. The bandwidth, doses and
## tuning are held at their full-sample values, so the target is the smoothed contrast.
## Median bias is estimated from nsub subsamples of size n^(2/3); the number of splits B
## is the smallest B with (1/2-D)^B + (1/2+D)^B <= alpha (no randomization, so the
## interval is conservative). Coordinates whose B leaves fewer than min_split units per
## split are reported as NA.
##
## Manuscript: the adaptive HulC intervals of main Section "Data analysis" and
## Supplementary Section S3 (estimation and inference).
## Sourced by R/04_run.R (phase 2); writes nothing.

## Smallest number of splits B with (1/2 - Delta)^B + (1/2 + Delta)^B <= alpha, where
## Delta is the estimated median bias; B = Inf when Delta >= 1/2.
solve_for_B <- function(alpha, Delta) {
  if (Delta >= 0.5) return(Inf)
  B <- 1
  while (((0.5 - Delta)^B + (0.5 + Delta)^B) > alpha) B <- B + 1
  B
}

## Restrict the analysis data to the units idx.
subset_data <- function(dat, idx) {
  list(Q = dat$Q[idx, , drop = FALSE], u = dat$u, T = dat$T[idx], X = dat$X[idx, , drop = FALSE],
       region = dat$region[idx])
}

## HulC for each contrast and quantile level: estimate the median bias from nsub
## subsamples, choose B per coordinate, split the data into B disjoint groups,
## re-estimate the contrasts on each group (one fold partition), and report the
## range of the B estimates as the interval.
adaptive_hulc_contrasts <- function(dat, doses, contrasts, h, design, xgb_par, wopt,
                                    alpha = 0.05, nsub = 200, subsamp_exp = 2/3,
                                    min_split = 50, L = 5, seed = 11, cores = 1) {
  est_fun <- function(idx, s) {
    e <- estimate_ferf(subset_data(dat, idx), doses, contrasts, h, R = 1, L = L,
                       wopt = wopt, design = design, xgb_par = xgb_par, seed = s)
    as.vector(t(e$delta))                     # contrasts stacked: (k=1 all u, k=2 all u, ...)
  }
  n <- length(dat$T)
  ## all random subsets are drawn up front, so results do not depend on the core count
  set.seed(seed)
  ss <- round(n^subsamp_exp)
  subs <- lapply(seq_len(nsub), function(b) sample(n, ss))
  perm <- sample(n)
  full <- est_fun(seq_len(n), seed)
  S <- parallel::mclapply(seq_len(nsub), function(b) est_fun(subs[[b]], seed + b),
                          mc.cores = cores, mc.preschedule = TRUE)
  below <- Reduce(`+`, lapply(S, function(sub) (sub - full <= 0))) / nsub
  Delta <- abs(below - 0.5)
  Bvec <- vapply(Delta, solve_for_B, numeric(1), alpha = alpha)
  lwr <- upr <- rep(NA_real_, length(full))
  for (B in sort(unique(Bvec[is.finite(Bvec)]))) {
    if (n / B < min_split) next
    grp <- split(perm, rep(seq_len(B), length.out = n))
    E <- do.call(cbind, parallel::mclapply(seq_len(B), function(g) est_fun(grp[[g]], seed + 5000 + g),
                                           mc.cores = cores))
    sel <- which(Bvec == B)
    lwr[sel] <- apply(E[sel, , drop = FALSE], 1, min)
    upr[sel] <- apply(E[sel, , drop = FALSE], 1, max)
  }
  m <- length(dat$u); K <- nrow(contrasts)
  list(lwr = matrix(lwr, K, m, byrow = TRUE), upr = matrix(upr, K, m, byrow = TRUE),
       Delta = matrix(Delta, K, m, byrow = TRUE), B = matrix(Bvec, K, m, byrow = TRUE))
}
