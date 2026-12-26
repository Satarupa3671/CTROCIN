## 01_preprocess.R
## Reconstruct county age-at-death distributions from the CDC Compressed Mortality
## File (2012) with the true age-class boundaries, and merge exposure and covariates.
##
## Manuscript: main Section "Data analysis" (sample, reconstruction, exposure,
## adjustment variables) and Supplementary Section S3 (real-data implementation).
## Inputs (paths relative to the repository root, see data/README.md):
##   data/mortality/Compressed Mortality, 2012.txt, data/exposure/county_pm25.csv,
##   data/confounder/{census,brfss}_county_interpolated.csv, temp_seasonal_county.csv.
## Sourced by R/04_run.R and the figure and tuning scripts; writes nothing.
##
## Reconstruction (one fixed map applied to every county):
##   * 13 CDC classes: [0,1), [1,5), [5,10), [10,15), [15,20), [20,25), [25,35),
##     [35,45), [45,55), [55,65), [65,75), [75,85), [85,110].
##   * Within each finite class the density is constant (piecewise-uniform).
##   * Within the open class 85+ the density has a Gompertz shape, hazard
##     a*exp(b*(x-85)) truncated at 110, with b fixed and a calibrated so that the
##     stationary death rate above 85 equals the national 85+ rate in the file.
##   * The file omits age classes with fewer than 10 deaths (CDC suppression).
##     "rate": expected deaths = class population x national class rate, capped at 9;
##     "zero" and "nine": lower and upper bounds for the suppressed counts;
##     "legacy10": 10 deaths, as in the archived preproc3.R.
##   * "legacy" reconstruction reproduces the archived script: 13 classes placed on
##     equal bins from 1 to 110 (kept only to show what the correction changes).
## Output: a list with quantile matrix Q (n x m), exposure, covariates, strata.

suppressPackageStartupMessages(library(stats))

AGE_BREAKS <- c(0, 1, 5, 10, 15, 20, 25, 35, 45, 55, 65, 75, 85, 110)
AGE_CODES  <- c("1", "1-4", "5-9", "10-14", "15-19", "20-24", "25-34", "35-44",
                "45-54", "55-64", "65-74", "75-84", "85+")
AGE_MAX    <- 110
X_ARCHIVED <- c("smoke_rate", "mean_bmi", "hispanic_pct", "poverty_mcare", "log_house_value", "no_grad",
                "owner_occupied", "median_age", "age_pct_0_14", "age_pct_65_plus", "log_pop_density",
                "summer_tmmx", "winter_tmmx")

## Read the CDC WONDER export: one row per county and reported age class (classes
## with 1-9 deaths are suppressed by CDC and classes with 0 deaths are hidden).
read_cmf <- function(path) {
  d <- read.delim(path, colClasses = "character", quote = "\"")
  d <- d[!is.na(d$County.Code) & d$County.Code != "", ]
  d$Deaths <- as.numeric(d$Deaths)
  d$Population <- suppressWarnings(as.numeric(d$Population))
  d$fips <- as.integer(d$County.Code)
  stopifnot(all(d$Age.Group.Code %in% AGE_CODES), min(d$Deaths) >= 10)
  d
}

## Population of each CDC age class from the census age shares (2012).
## Shares 0-14, 15-44, 45-64, 65+ are split uniformly by single year within band,
## except that 65+ is split by the national shares of 65-74, 75-84, 85+ among
## counties reporting all three classes in the mortality file.
class_population <- function(census_row, share65) {
  P <- census_row$population
  p014 <- census_row$age_pct_0_14 * P; p1544 <- census_row$age_pct_15_44 * P
  p4564 <- census_row$age_pct_45_65 * P; p65 <- census_row$age_pct_65_plus * P
  c(p014 * 1/15, p014 * 4/15, p014 * 5/15, p014 * 5/15,
    p1544 * 5/30, p1544 * 5/30, p1544 * 10/30, p1544 * 10/30,
    p4564 * 10/20, p4564 * 10/20,
    p65 * share65)
}

## Gompertz density on [85, AGE_MAX] with slope b and level a.
## The level a solves: 1 / (expected years lived above 85 under the truncated
## Gompertz survival) = m85, the national death rate of the 85+ class.
## Returns the distribution function on a 0.01-year grid, used to place the
## probability mass of the open class.
gompertz_tail <- function(m85, b = 0.1, grid = seq(85, AGE_MAX, by = 0.01)) {
  S_fun <- function(a) exp(-(a / b) * (exp(b * (grid - 85)) - 1))
  ## stationary death rate above 85 = 1 / (expected person-years above 85)
  rate_of <- function(a) {
    S <- S_fun(a); S <- (S - S[length(S)]) / (1 - S[length(S)])  # truncated at AGE_MAX
    1 / sum(S * 0.01)
  }
  a <- uniroot(function(a) rate_of(a) - m85, c(1e-4, 5))$root
  S <- S_fun(a); dens <- a * exp(b * (grid - 85)) * S
  dens <- dens / sum(dens * 0.01)
  list(a = a, b = b, grid = grid, cdf = cumsum(dens) * 0.01 / sum(dens * 0.01))
}

## Quantile function of a piecewise density given deaths per class.
## Class probabilities p_k = deaths_k / sum(deaths); within a finite class the
## quantile is linear in u (uniform density); in the open class it follows the
## Gompertz tail (or a uniform density on [85, 100] for top = "uniform100").
## The returned vector Q(u) is the county's 2-Wasserstein representation V_i.
quantile_from_counts <- function(deaths, u, tail, top = c("gompertz", "uniform100"),
                                 breaks = AGE_BREAKS) {
  top <- match.arg(top)
  p <- deaths / sum(deaths)
  cum <- c(0, cumsum(p))
  k <- findInterval(u, cum, rightmost.closed = TRUE, all.inside = TRUE)
  frac <- (u - cum[k]) / pmax(p[k], 1e-12)
  q <- breaks[k] + frac * (breaks[k + 1] - breaks[k])
  last <- k == length(p)
  if (any(last)) {
    if (top == "gompertz") {
      q[last] <- approx(tail$cdf, tail$grid, xout = pmin(frac[last], 1), ties = "ordered",
                        rule = 2)$y
    } else {
      q[last] <- 85 + frac[last] * 15
    }
  }
  q
}

## Optional Gaussian smoothing of a reconstructed distribution (sd in years), renormalized
## on [0, AGE_MAX]; mimics the two-year smoothing described in the archived analysis.
smooth_quantile <- function(q, u, sd, ages = seq(0, AGE_MAX, by = 0.1)) {
  Fa <- approx(q, u, xout = ages, rule = 2, ties = "ordered")$y
  Fa[1] <- 0; Fa[length(Fa)] <- 1
  f <- diff(Fa); mid <- ages[-1] - 0.05
  W <- outer(mid, mid, function(a, b) dnorm(a - b, sd = sd))
  W <- sweep(W, 2, colSums(W), "/")                 # each bin's mass stays inside [0, AGE_MAX]
  fs <- as.numeric(W %*% f)
  Fs <- c(0, cumsum(fs)) / sum(fs)
  approx(Fs, ages, xout = u, rule = 2, ties = "ordered")$y
}

## Legacy reconstruction (archived preproc3.R): classes laid on equal bins 1..110.
quantile_legacy <- function(deaths, u) {
  binY <- seq(1, 110, length.out = length(deaths) + 1)
  p <- deaths / sum(deaths); cum <- c(0, cumsum(p))
  k <- findInterval(u, cum, rightmost.closed = TRUE, all.inside = TRUE)
  binY[k] + (u - cum[k]) / pmax(p[k], 1e-12) * (binY[k + 1] - binY[k])
}

## Build the analysis data set for one configuration cfg (exposure window,
## imputation of suppressed classes, open-class shape, minimum deaths, grid size m,
## reconstruction, strata cut, covariate set, smoothing).
## Returns: Q (n x m quantile functions on u = (1:m - 0.5)/m), exposure T, covariate
## matrix X, census region, stratum, death counts and reconstruction constants.
preprocess <- function(datadir, cfg) {
  cmf <- read_cmf(file.path(datadir, "mortality", "Compressed Mortality, 2012.txt"))
  cen <- read.csv(file.path(datadir, "confounder", "census_county_interpolated.csv"))
  brf <- read.csv(file.path(datadir, "confounder", "brfss_county_interpolated.csv"))
  tmp <- read.csv(file.path(datadir, "confounder", "temp_seasonal_county.csv"))
  pm  <- read.csv(file.path(datadir, "exposure", "county_pm25.csv"))
  cen <- cen[cen$year == 2012, ]; brf <- brf[brf$year == 2012, ]; tmp <- tmp[tmp$year == 2012, ]
  tmp$fips <- as.integer(tmp$fips)

  ## exposure window
  yrs <- switch(cfg$exposure, "2000_2012" = 2000:2012, "2012" = 2012, "2000_2016" = 2000:2016)
  if (is.null(cfg$strata_cut)) cfg$strata_cut <- "q3"
  if (is.null(cfg$covariates)) cfg$covariates <- "main"
  pmw <- aggregate(pm25 ~ fips, data = pm[pm$year %in% yrs, ], FUN = mean)

  ## national class rates and 65+ split, from counties reporting the class
  agg <- aggregate(cbind(Deaths, Population) ~ Age.Group.Code, data = cmf, FUN = sum)
  rate <- setNames(agg$Deaths / agg$Population, agg$Age.Group.Code)[AGE_CODES]
  full65 <- tapply(cmf$Age.Group.Code %in% c("65-74", "75-84", "85+"), cmf$fips, sum) == 3
  c65 <- cmf[cmf$fips %in% as.integer(names(full65)[full65]) &
             cmf$Age.Group.Code %in% c("65-74", "75-84", "85+"), ]
  s65 <- tapply(c65$Population, c65$Age.Group.Code, sum)[c("65-74", "75-84", "85+")]
  share65 <- as.numeric(s65 / sum(s65))
  tail <- gompertz_tail(m85 = rate[["85+"]], b = cfg$gompertz_b)

  ## county death vectors
  cmf <- cmf[!(cmf$fips %/% 1000 %in% c(2, 15)), ]          # contiguous US
  counties <- sort(unique(cmf$fips))
  cen_idx <- match(counties, cen$fips)
  D <- matrix(NA_real_, length(counties), length(AGE_CODES), dimnames = list(counties, AGE_CODES))
  reported <- D
  for (j in seq_along(counties)) {
    dj <- cmf[cmf$fips == counties[j], ]
    obs <- setNames(dj$Deaths, dj$Age.Group.Code)[AGE_CODES]
    reported[j, ] <- !is.na(obs)
    if (any(is.na(obs))) {
      imp <- switch(cfg$impute,
        rate = if (is.na(cen_idx[j])) rep(NA_real_, 13) else
                 pmin(9, class_population(cen[cen_idx[j], ], share65) * rate),
        zero = rep(0, 13), nine = rep(9, 13), legacy10 = rep(10, 13),
        ## expected count given suppression: E(D | D <= 9) for D ~ Poisson(population x rate)
        tpois = if (is.na(cen_idx[j])) rep(NA_real_, 13) else {
          lam <- class_population(cen[cen_idx[j], ], share65) * rate
          ifelse(lam > 0, lam * ppois(8, lam) / ppois(9, lam), 0) },
        ## suppression covers 1-9 deaths: E(D | 1 <= D <= 9)
        tpois1 = if (is.na(cen_idx[j])) rep(NA_real_, 13) else {
          lam <- pmax(class_population(cen[cen_idx[j], ], share65) * rate, 1e-10)
          lam * ppois(8, lam) / (ppois(9, lam) - dpois(0, lam)) },
        five = rep(5, 13))
      obs[is.na(obs)] <- imp[is.na(obs)]
    }
    D[j, ] <- obs
  }
  total_reported <- rowSums(D * reported, na.rm = TRUE)

  ## merge
  ## main adjustment set (19 variables); the archived analysis used X_ARCHIVED (13)
  X_names <- c("hispanic_pct", "blk_pct", "white_pct", "asian_pct", "poverty",
               "log_income", "log_house_value", "owner_occupied", "no_grad",
               "log_pop_density", "median_age", "age_pct_0_14", "age_pct_65_plus",
               "smoke_rate", "mean_bmi", "summer_tmmx", "summer_rmax", "winter_tmmx", "winter_rmax")
  cen$log_income <- log(cen$median_household_income)
  cen$log_house_value <- log(cen$median_house_value)
  cen$log_pop_density <- log(cen$population_density)
  dat <- data.frame(fips = counties, total_reported = total_reported)
  X_all <- union(X_names, X_ARCHIVED)
  dat <- merge(dat, cen[, c("fips", "median_household_income", setdiff(X_all, c("smoke_rate", "mean_bmi",
               "summer_tmmx", "summer_rmax", "winter_tmmx", "winter_rmax")))], by = "fips")
  dat <- merge(dat, brf[, c("fips", "smoke_rate", "mean_bmi")], by = "fips")
  dat <- merge(dat, tmp[, c("fips", "summer_tmmx", "summer_rmax", "winter_tmmx", "winter_rmax")], by = "fips")
  dat <- merge(dat, pmw, by = "fips")
  dat <- dat[complete.cases(dat[, c(X_all, "pm25")]), ]
  dat <- dat[dat$total_reported >= cfg$min_deaths, ]
  Dm <- D[as.character(dat$fips), , drop = FALSE]
  dat <- dat[stats::complete.cases(Dm), ]; Dm <- Dm[stats::complete.cases(Dm), , drop = FALSE]

  u <- (seq_len(cfg$m) - 0.5) / cfg$m
  u_fine <- (seq_len(4000) - 0.5) / 4000
  Q <- t(apply(Dm, 1, function(dd) {
    if (cfg$reconstruction == "legacy") return(quantile_legacy(dd, u))
    if (isTRUE(cfg$smooth_sd > 0))
      return(smooth_quantile(quantile_from_counts(dd, u_fine, tail, top = cfg$top), u_fine,
                             cfg$smooth_sd)[round(u * 4000 + 0.5)])
    quantile_from_counts(dd, u, tail, top = cfg$top)
  }))

  ## census regions from state FIPS (for the regional sensitivity analysis)
  st <- dat$fips %/% 1000
  region <- ifelse(st %in% c(9, 23, 25, 33, 44, 50, 34, 36, 42), "NE",
            ifelse(st %in% c(17, 18, 26, 39, 55, 19, 20, 27, 29, 31, 38, 46), "MW",
            ifelse(st %in% c(10, 11, 12, 13, 24, 37, 45, 51, 54, 1, 21, 28, 47, 5, 22, 40, 48), "S", "W")))

  ## strata: "q3" = upper quartile versus the rest (archived analysis), "median" = halves
  cut_fun <- if (identical(cfg$strata_cut, "median")) median else function(x) quantile(x, 0.75, type = 7)
  cut_blk <- cut_fun(dat$blk_pct); cut_inc <- cut_fun(dat$median_household_income)
  hi_blk <- dat$blk_pct >= cut_blk
  hi_inc <- dat$median_household_income >= cut_inc
  stratum <- ifelse(hi_inc, ifelse(hi_blk, "High income, high Black %", "High income, low Black %"),
                            ifelse(hi_blk, "Low income, high Black %", "Low income, low Black %"))

  Xset <- if (identical(cfg$covariates, "archived")) X_ARCHIVED else X_names
  list(fips = dat$fips, Q = Q, u = u, T = dat$pm25, X = as.matrix(dat[, Xset]),
       region = region, stratum = stratum, total_reported = dat$total_reported,
       n_imputed_classes = rowSums(!reported[as.character(dat$fips), , drop = FALSE]),
       deaths = Dm, tail = tail[c("a", "b")], rate = rate, share65 = share65,
       cut_blk = cut_blk, cut_income = cut_inc)
}
