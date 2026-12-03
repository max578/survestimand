# Shared fixtures for the test suite, each a clean data frame with the response
# the method under test needs.

# Right-censored survival, complete cases on the columns the tests use.
.fx_lung <- function() {
  stats::na.omit(
    survival::lung[, c("time", "status", "age", "sex", "ph.ecog", "inst")])
}

# Competing risks (plasma-cell malignancy vs death), a multi-state factor
# response whose first level is censoring.
.fx_mgus <- function() {
  d <- survival::mgus2
  d$etime <- with(d, ifelse(pstat == 1, ptime, futime))
  d$event <- with(d, factor(
    ifelse(pstat == 1, "pcm", ifelse(death == 1, "death", "censor")),
    levels = c("censor", "pcm", "death")))
  d
}

# Recurrent events (counting-process response) for Andersen-Gill.
.fx_bladder <- function() {
  survival::bladder2
}

# Mixture cure: a planted cured fraction that rises with `x` and `z`, Weibull
# latency, uniform censoring, and frequency weights `fw` that depend on `z`, so
# a weighted average over rows differs from an unweighted one.
.fx_cure_weighted <- function() {
  .survkit_with_seed(11L, {
    n <- 300L
    x <- stats::rbinom(n, 1L, 0.5)
    z <- stats::rnorm(n)
    cured <- stats::rbinom(n, 1L, stats::plogis(-0.5 + x + z)) == 1L
    t <- ifelse(cured, Inf, stats::rweibull(n, 1.5, 2))
    cz <- stats::runif(n, 0, 8)
    data.frame(time = pmin(t, cz), status = as.integer(t <= cz), x = x,
               z = z, fw = ifelse(z > 0, 3L, 1L))
  })
}
