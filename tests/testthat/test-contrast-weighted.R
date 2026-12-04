# A standardised contrast on a weighted fit averages the predicted curves with
# the fit's weights. Expectations come from the unweighted fit on the data with
# every row repeated as many times as its weight, which the frequency-weighted
# fit must reproduce.

.fx_freq <- function() {
  v <- survival::veteran
  v$fw <- rep_len(c(1L, 3L, 2L, 1L, 2L), nrow(v))
  list(v = v, ve = v[rep(seq_len(nrow(v)), v$fw), ])
}

.std_pair <- function(method, ...) {
  d <- .fx_freq()
  fw_fit <- survestimand(survival::Surv(time, status) ~ trt + karno, d$v,
                         method = method, weights = fw, ...)
  ex_fit <- survestimand(survival::Surv(time, status) ~ trt + karno, d$ve,
                         method = method, ...)
  list(
    w = sest_contrast(fw_fit, d$v, arm = "trt", times = 180, tau = 300,
                      interval = "none"),
    e = sest_contrast(ex_fit, d$ve, arm = "trt", times = 180, tau = 300,
                      interval = "none"))
}

test_that("frequency-weighted Cox standardisation equals the expanded data", {
  # Breslow ties: a case weight is then exactly a repeated row.
  r <- .std_pair("cox", ties = "breslow")
  expect_equal(r$w$arms$estimate, r$e$arms$estimate, tolerance = 1e-6)
  expect_equal(r$w$contrasts$estimate, r$e$contrasts$estimate,
               tolerance = 1e-6)
})

test_that("frequency-weighted Weibull standardisation equals the expanded data", {
  skip_if_not_installed("flexsurv")
  r <- .std_pair("weibull")
  expect_equal(r$w$arms$estimate, r$e$arms$estimate, tolerance = 1e-6)
  expect_equal(r$w$contrasts$estimate, r$e$contrasts$estimate,
               tolerance = 1e-6)
})

test_that("frequency-weighted spline standardisation equals the expanded data", {
  skip_if_not_installed("flexsurv")
  # No interior knots, so the knot placement cannot depend on the repeats.
  r <- .std_pair("spline", k = 0)
  expect_equal(r$w$arms$estimate, r$e$arms$estimate, tolerance = 1e-6)
})

test_that("unit weights give the unweighted standardised contrast", {
  v <- survival::veteran
  v$one <- 1
  a <- survestimand(survival::Surv(time, status) ~ trt + karno, v,
                    method = "cox",
                    weights = one)
  b <- survestimand(survival::Surv(time, status) ~ trt + karno, v,
                    method = "cox")
  # Equal to rounding: the weighted path sums in a different order.
  expect_equal(
    sest_contrast(a, v, arm = "trt", tau = 300, interval = "none")$arms,
    sest_contrast(b, v, arm = "trt", tau = 300, interval = "none")$arms,
    tolerance = 1e-12)
})

test_that("frequency-weighted cure standardisation equals the expanded data", {
  skip_if_not_installed("flexsurvcure")
  d <- .fx_cure_weighted()
  de <- d[rep(seq_len(nrow(d)), d$fw), ]
  a <- survestimand(survival::Surv(time, status) ~ x + z, d, method = "cure",
                    weights = fw)
  b <- survestimand(survival::Surv(time, status) ~ x + z, de, method = "cure")
  ra <- sest_contrast(a, d, arm = "x", times = 2, tau = 4, interval = "none")
  rb <- sest_contrast(b, de, arm = "x", times = 2, tau = 4, interval = "none")
  expect_true("cured_fraction" %in% ra$arms$estimand)
  expect_equal(ra$arms$estimate, rb$arms$estimate, tolerance = 1e-6)
})
