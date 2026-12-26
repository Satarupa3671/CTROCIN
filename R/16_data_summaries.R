## 16_data_summaries.R  --  usage (from the repository root): Rscript R/16_data_summaries.R [smoke|full]
## Descriptive summaries of the county data quoted in the manuscript: main Section
## "County age-at-death distributions" (sample, deaths, exposure, group cutoffs) and
## Supplementary Section S3 (missing classes, imputation, reconstruction constants).
## Input: data/ (see data/README.md). Output: results/<mode>/county/paper/numbers_data.txt.
## The summaries use the main specification of R/04_run.R; they involve no estimation, so
## smoke and full modes give the same numbers.

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args)) args[1] else "smoke"
stopifnot(mode %in% c("smoke", "full"))
source("R/01_preprocess.R")
pdir <- file.path("results", mode, "county", "paper")
dir.create(pdir, recursive = TRUE, showWarnings = FALSE)

## Main specification (as in R/04_run.R): 2000-2012 exposure, truncated-Poisson imputation,
## Gompertz open class with slope 0.1, counties with at least 10 reported deaths, 500 levels.
cfg <- list(exposure = "2000_2012", impute = "tpois", top = "gompertz", gompertz_b = 0.1,
            min_deaths = 10, m = 500, reconstruction = "fixed", strata_cut = "q3",
            covariates = "main", smooth_sd = 0)
d <- preprocess("data", cfg)
n <- length(d$T)

lines <- character()
add <- function(...) lines <<- c(lines, sprintf(...))

## Sample and deaths (main text)
reported <- sum(d$total_reported)
imputed <- sum(d$deaths) - reported
add("counties: %d", n)
add("reported deaths: %s; median per county: %g", format(reported, big.mark = ","),
    median(d$total_reported))
add("imputed deaths: %.1f%% of reported deaths", 100 * imputed / reported)

## Missing (suppressed or empty) age classes (Supplementary Section S3)
## Reported classes have at least 10 deaths (CDC suppresses 1-9), so a class with fewer than
## 10 deaths after imputation is a missing class.
miss_cls <- d$deaths < 10
stopifnot(all(rowSums(miss_cls) == d$n_imputed_classes))
below35 <- AGE_BREAKS[-1] <= 35                       # classes ending at or below 35 years
add("counties with at least one missing class: %.0f%%; median number of missing classes: %g",
    100 * mean(rowSums(miss_cls) > 0), median(rowSums(miss_cls)))
add("missing classes below age 35: %.0f%%", 100 * sum(miss_cls[, below35]) / sum(miss_cls))

## Exposure (main text)
add("exposure (2000-2012 average): range %.2f-%.2f; mean %.2f; sd %.2f", min(d$T), max(d$T),
    mean(d$T), sd(d$T))

## Group cutoffs and sizes (main text)
## blk_pct is stored as a proportion
add("upper-quartile cutoffs: median household income %.1f dollars; percentage of Black residents %.1f%%",
    d$cut_income, 100 * d$cut_blk)
tab <- table(d$stratum)
for (g in names(tab)) add("group %s: %d counties", g, tab[[g]])

## Kernel window at the 5th exposure percentile of all counties (main text)
t05 <- unname(quantile(d$T, 0.05))
h <- 3 * sd(d$T) * n^(-1/4)
hi_blk <- grepl("high Black", d$stratum)
add("all counties: 5th exposure percentile %.2f, h %.3f; counties with a high percentage of Black residents in its window: %d",
    t05, h, sum(hi_blk & abs(d$T - t05) < h))

## Reconstruction constants (Supplementary Section S3)
add("national 85+ death rate: %.3f per year; Gompertz level a: %.4f (slope b = %.1f)",
    d$rate[["85+"]], d$tail$a, d$tail$b)
tail <- gompertz_tail(m85 = d$rate[["85+"]], b = cfg$gompertz_b)
add("median age at death within the open class: %.1f years",
    approx(tail$cdf, tail$grid, xout = 0.5, ties = "ordered")$y)
add("national split of the 65+ band (65-74, 75-84, 85+): %s",
    paste(sprintf("%.3f", d$share65), collapse = ", "))
add("archived equal-width bins on [1,110]: open class starts at %.1f years",
    seq(1, 110, length.out = 14)[13])
med <- median(d$total_reported)
add("counties with the median number of reported deaths (%g): FIPS %s", med,
    paste(sprintf("%05d", d$fips[d$total_reported == med]), collapse = ", "))

writeLines(lines, file.path(pdir, "numbers_data.txt"))
cat(lines, sep = "\n")
