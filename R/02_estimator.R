## 02_estimator.R
## Cross-fitted doubly robust estimator of the Wasserstein FERF (main text, eq. cf:est):
##   psi_i(t) = int K_h(s-t) m_l(s, X_i) ds + K_h(T_i - t) / f_l(T_i | X_i) * {V_i - m_l(T_i, X_i)},
## with V_i the county quantile function on the grid u, m_l the global linear Frechet
## regression (least squares of V on (1, T, X)) fitted outside fold l, and f_l a
## conditional density: XGBoost mean, constant scale, kernel density of standardized
## residuals, truncated below at f_min. Because m_l is linear in s and the kernel is a
## symmetric probability density, the window integral equals m_l(t, X_i) exactly.
## Repeated cross-fitting: R random fold partitions; estimates are averaged and the
## covariance adds the between-partition spread (Chernozhukov et al., 2018, Sec. 3.4).
##
## Manuscript: main Sections on the cross-fitted estimator and its inference (Wald
## intervals, simultaneous band, norm test) as applied in Section "Data analysis";
## Supplementary Section S3 (estimation and inference, bandwidth selection).
## Sourced by R/04_run.R, R/03_hulc.R and the tuning scripts; writes nothing.

suppressPackageStartupMessages(library(xgboost))

## Epanechnikov kernel k(z) = 0.75 (1 - z^2)_+ and K_h(x) = k(x/h)/h.
epan <- function(z) 0.75 * pmax(1 - z^2, 0)
Kh <- function(x, h) epan(x / h) / h

## Conditional exposure density f(t | x) = g({t - mu(x)}/sig)/sig: XGBoost
## conditional mean mu(x), residual scale sig, and a kernel density g (Sheather-Jones
## bandwidth) of the standardized residuals. With inner > 1 the residuals come from
## an inner inner-fold cross-fit of the boosting model inside the training data.
fit_density <- function(T, X, f_min, xgb_par, inner = 5) {
  fitx <- function(i) xgb.train(params = c(list(objective = "reg:squarederror", nthread = 1), xgb_par$params),
                                data = xgb.DMatrix(X[i, , drop = FALSE], label = T[i]),
                                nrounds = xgb_par$nrounds, verbose = 0)
  fit <- fitx(seq_along(T))
  ## Residual scale and shape from inner out-of-fold residuals: in-sample boosting residuals
  ## understate the prediction error, which makes the density too peaked and the weights too small.
  if (inner > 1) {
    res <- numeric(length(T)); ff <- sample(rep(seq_len(inner), length.out = length(T)))
    for (k in seq_len(inner)) { i <- which(ff == k)
      res[i] <- T[i] - predict(fitx(which(ff != k)), xgb.DMatrix(X[i, , drop = FALSE])) }
  } else res <- T - predict(fit, xgb.DMatrix(X))
  sig <- sd(res)
  kd <- density(res / sig, bw = "SJ", n = 2048, cut = 4)
  list(fit = fit, sig = sig, kd = kd, f_min = f_min)
}
## Evaluate the fitted density at (T_i, X_i); returns f and the fitted mean mu(X_i).
pred_density <- function(dfit, T, X) {
  mu <- predict(dfit$fit, xgb.DMatrix(X))
  z <- (T - mu) / dfit$sig
  g <- approx(dfit$kd$x, dfit$kd$y, xout = z, rule = 2)$y
  f <- pmax(g / dfit$sig, 1e-8)
  list(f = f, mu = mu)
}

## Effective density used in the weights.
##   floor: hard truncation max(f, floor); soft: sqrt(f^2 + soft^2), a smooth floor
##   that leaves f unchanged when f >> soft. Both may be zero (no cap).
effective_density <- function(f, wopt) {
  if (isTRUE(wopt$soft > 0)) f <- sqrt(f^2 + wopt$soft^2)
  pmax(f, if (is.null(wopt$floor)) 0 else wopt$floor, 1e-8)
}

## Nuisance fits for one fold partition; returns per-unit quantities needed for any dose.
## For each fold l, the outcome regression m_l(s, x) = B0 + s B1 (least squares of V
## on (1, T, Z) outside the fold) and the density f_l are fitted on the other folds
## and evaluated on fold l. resid = V_i - m_l(T_i, X_i).
crossfit_nuisances <- function(dat, folds, design, wopt, xgb_par) {
  n <- length(dat$T); m <- ncol(dat$Q)
  Z <- design(dat)                                   # covariate design (n x p), no intercept
  fraw <- mu <- sig <- numeric(n); kds <- list()
  mT <- matrix(NA_real_, n, m)                       # m_l(T_i, X_i)
  B0 <- matrix(NA_real_, n, m)                       # m_l(0, X_i) (intercept part)
  B1 <- matrix(NA_real_, n, m)                       # slope in s for unit i (same for all i in fold)
  for (l in sort(unique(folds))) {
    te <- which(folds == l); tr <- which(folds != l)
    D_tr <- cbind(1, dat$T[tr], Z[tr, , drop = FALSE])
    coef <- qr.coef(qr(D_tr), dat$Q[tr, , drop = FALSE])
    coef[is.na(coef)] <- 0
    base <- cbind(1, Z[te, , drop = FALSE]) %*% coef[-2, , drop = FALSE]
    B0[te, ] <- base
    B1[te, ] <- matrix(coef[2, ], length(te), m, byrow = TRUE)
    mT[te, ] <- base + dat$T[te] * B1[te, ]
    dfit <- fit_density(dat$T[tr], dat$X[tr, , drop = FALSE], 0, xgb_par,
                        inner = if (is.null(wopt$inner)) 5 else wopt$inner)
    pdn <- pred_density(dfit, dat$T[te], dat$X[te, , drop = FALSE])
    fraw[te] <- pdn$f; mu[te] <- pdn$mu; sig[te] <- dfit$sig; kds[[l]] <- dfit$kd
  }
  fT <- effective_density(fraw, wopt)
  list(fT = fT, fraw = fraw, trunc = fT > fraw * (1 + 1e-9), resid = dat$Q - mT, B0 = B0, B1 = B1,
       mu = mu, sig = sig, kds = kds, folds = folds, wopt = wopt)
}

## Inverse-density kernel weights at dose t, with optional trimming at a quantile of the
## positive weights and optional Hajek normalization (weights divided by their mean).
weights_at <- function(nu, T, t, h) {
  w <- Kh(T - t, h) / nu$fT
  q <- nu$wopt$trim_q
  if (isTRUE(q < 1) && any(w > 0)) w <- pmin(w, quantile(w[w > 0], q))
  if (isTRUE(nu$wopt$hajek) && mean(w) > 0) w <- w / mean(w)
  w
}

## Score matrix psi (n x m) at dose t for given nuisances:
##   psi_i(t) = m_l(t, X_i) + w_i(t) {V_i - m_l(T_i, X_i)}.
## Because m_l is linear in the dose and the kernel is symmetric, m_l(t, X_i) equals
## the integrated regression int K_h(s - t) m_l(s, X_i) ds of eq. cf:est.
score_at <- function(nu, T, t, h) {
  w <- weights_at(nu, T, t, h)
  (nu$B0 + t * nu$B1) + w * nu$resid
}

## Main estimation routine: estimates and covariances at a set of doses and contrasts.
## For each of R fold partitions (seed + 1000 r), theta_hat(t_j) = n^{-1} sum_i psi_i(t_j)
## and the contrast Delta_hat = theta_hat(t_a) - theta_hat(t_b); within-partition
## covariance cov(psi)/n. ess and npos are the effective sample size and the number
## of units with positive weight at each dose; trunc is the share of modified densities.
## Returns, for each repetition-averaged quantity, the estimate and Var(estimate).
estimate_ferf <- function(dat, doses, contrasts, h, R = 25, L = 5, f_min = 0.02,
                          design, xgb_par, seed = 1, wopt = NULL) {
  if (is.null(wopt)) wopt <- list(floor = f_min, soft = 0, trim_q = 1, hajek = FALSE)
  n <- length(dat$T); m <- ncol(dat$Q); J <- length(doses)
  est <- array(NA_real_, c(R, J, m))
  K <- nrow(contrasts)
  cest <- array(NA_real_, c(R, K, m))
  ## running sums of the within-partition covariances (memory does not grow with R)
  pcov_sum <- replicate(J, matrix(0, m, m), simplify = FALSE)
  ccov_sum <- replicate(K, matrix(0, m, m), simplify = FALSE)
  diag_ess <- matrix(NA_real_, R, J); diag_trunc <- numeric(R); diag_npos <- matrix(NA_real_, R, J)
  for (r in seq_len(R)) {
    set.seed(seed + 1000 * r)
    folds <- sample(rep(seq_len(L), length.out = n))
    nu <- crossfit_nuisances(dat, folds, design, wopt, xgb_par)
    diag_trunc[r] <- mean(nu$trunc)
    psi <- lapply(doses, function(t) score_at(nu, dat$T, t, h))
    for (j in seq_len(J)) {
      est[r, j, ] <- colMeans(psi[[j]])
      pcov_sum[[j]] <- pcov_sum[[j]] + cov(psi[[j]]) / n
      w <- weights_at(nu, dat$T, doses[j], h)
      diag_ess[r, j] <- sum(w)^2 / sum(w^2)
      diag_npos[r, j] <- sum(w > 0)
    }
    for (k in seq_len(K)) {
      dpsi <- psi[[contrasts[k, 1]]] - psi[[contrasts[k, 2]]]
      cest[r, k, ] <- colMeans(dpsi)
      ccov_sum[[k]] <- ccov_sum[[k]] + cov(dpsi) / n
    }
  }
  ## aggregation over partitions: mean estimate; covariance = mean within-partition
  ## covariance + spread of the partition estimates around their mean
  agg_cov <- function(est_r, cov_sum) {
    R <- nrow(est_r); D <- sweep(est_r, 2, colMeans(est_r))
    (cov_sum + crossprod(D)) / R
  }
  theta <- apply(est, c(2, 3), mean)
  theta_cov <- lapply(seq_len(J), function(j) agg_cov(matrix(est[, j, ], R), pcov_sum[[j]]))
  delta <- apply(cest, c(2, 3), mean)
  delta_cov <- lapply(seq_len(K), function(k) agg_cov(matrix(cest[, k, ], R), ccov_sum[[k]]))
  list(doses = doses, contrasts = contrasts, h = h, n = n, u = dat$u,
       theta = matrix(theta, J), theta_se = t(sapply(theta_cov, function(V) sqrt(pmax(diag(V), 0)))),
       delta = matrix(delta, K), delta_cov = delta_cov,
       ess = colMeans(diag_ess), npos = colMeans(diag_npos), trunc = mean(diag_trunc),
       rep_spread = apply(cest, c(2, 3), sd))
}

## Inference for a contrast (or a single dose) on the quantile grid.
## Pointwise Wald; simultaneous sup-t band over an interior range of u;
## norm test of nh||Delta||^2 against the weighted chi-square law (Corollary cor:norm-test),
## with the L2(0,1) norm approximated by the grid average.
## The sup-t critical value comes from nsim Gaussian draws with the estimated
## correlation; the norm-test null law sum_k lambda_k chi^2_1 uses 2e4 draws.
contrast_inference <- function(delta, V, u, alpha = 0.05, u_range = c(0.01, 0.99),
                               nsim = 1e5, seed = 7) {
  set.seed(seed)
  se <- sqrt(pmax(diag(V), 0)); z <- qnorm(1 - alpha / 2)
  keep <- u >= u_range[1] & u <= u_range[2]
  Vk <- V[keep, keep]; sek <- se[keep]
  ok <- sek > 1e-10
  C <- cov2cor(Vk[ok, ok] + diag(1e-12, sum(ok)))
  ev <- eigen(C, symmetric = TRUE)
  A <- ev$vectors %*% diag(sqrt(pmax(ev$values, 0)))
  draws <- unlist(lapply(1:(nsim / 2000), function(b)
    apply(abs(A %*% matrix(rnorm(ncol(A) * 2000), ncol(A))), 2, max)))
  csim <- quantile(draws, 1 - alpha)
  ## norm statistic (grid-average L2 norm); eigenvalues of V / m (V is already Var(est))
  m <- length(u)
  stat <- sum(delta^2) / m
  lam <- pmax(eigen(V / m, symmetric = TRUE, only.values = TRUE)$values, 0)
  lam <- lam[lam > 1e-14 * max(lam)]
  nulls <- colSums(lam * matrix(rchisq(length(lam) * 2e4, 1), length(lam)))
  list(est = delta, se = se, lo = delta - z * se, hi = delta + z * se,
       sim_lo = ifelse(keep, delta - csim * se, NA), sim_hi = ifelse(keep, delta + csim * se, NA),
       crit_sim = as.numeric(csim), norm_stat = stat, norm_p = mean(nulls >= stat),
       norm_crit = as.numeric(quantile(nulls, 1 - alpha)))
}


## Data-driven bandwidth (Kennedy et al., 2017, Sec. 3.5, adapted to Hilbert outcomes):
## leave-one-out cross-validation of a Nadaraya-Watson smoother with the Epanechnikov
## kernel applied to the doubly robust pseudo-outcome
##   xi_i = {V_i - m(T_i,X_i)} fbar(T_i) / f(T_i|X_i) + mbar(T_i),
## where fbar and mbar average the fitted density and regression over the covariates.
## The risk is the squared L2(0,1) norm, approximated by the grid average.
cv_bandwidth <- function(nu, T, hgrid, local_linear = TRUE) {
  n <- length(T)
  ## fbar(T_i) = n^{-1} sum_j f(T_i | X_j), with each unit's own out-of-fold model
  fbar <- numeric(n)
  for (l in seq_along(nu$kds)) {
    jl <- which(nu$folds == l); if (!length(jl)) next
    Zm <- outer(T, nu$mu[jl], "-") / nu$sig[jl[1]]
    G <- matrix(approx(nu$kds[[l]]$x, nu$kds[[l]]$y, xout = as.vector(Zm), rule = 2)$y, n)
    fbar <- fbar + rowSums(G) / nu$sig[jl[1]]
  }
  fbar <- fbar / n
  mbar0 <- colMeans(nu$B0); mbar1 <- colMeans(nu$B1)
  xi <- nu$resid * (fbar / nu$fT) + outer(rep(1, n), mbar0) + outer(T, mbar1)
  D <- outer(T, T, "-")                       # D[i, j] = T_i - T_j
  risk <- sapply(hgrid, function(h) {
    K <- epan(D / h); diag(K) <- 0
    if (local_linear) {                       # leave-one-out local-linear fit at T_i
      Dj <- -D                                # T_j - T_i
      S0 <- rowSums(K); S1 <- rowSums(K * Dj); S2 <- rowSums(K * Dj^2)
      den <- S0 * S2 - S1^2
      ok <- den > 1e-12 * pmax(S0 * S2, 1e-300) & rowSums(K > 0) >= 3
      Lw <- K * (S2 - Dj * S1) / den
    } else {
      S0 <- rowSums(K); ok <- S0 > 0; Lw <- K / S0
    }
    fit <- Lw[ok, , drop = FALSE] %*% xi
    c(risk = mean(rowMeans((xi[ok, , drop = FALSE] - fit)^2)), covered = mean(ok))
  })
  data.frame(h = hgrid, risk = risk["risk", ], covered = risk["covered", ])
}
