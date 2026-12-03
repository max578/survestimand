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
  fw_fit <- survkit(survival::Surv(time, status) ~ trt + karno, d$v,
                    method = method, weights = fw, ...)
  ex_fit <- survkit(survival::Surv(time, status) ~ trt + karno, d$ve,
                    method = method, ...)
  list(
    w = survkit_contrast(fw_fit, d$v, arm = "trt", times = 180, tau = 300,
                         interval = "none"),
    e = survkit_contrast(ex_fit, d$ve, arm = "trt", times = 180, tau = 300,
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
  r <- .std_pair("weibull")
  expect_equal(r$w$arms$estimate, r$e$arms$estimate, tolerance = 1e-6)
  expect_equal(r$w$contrasts$estimate, r$e$contrasts$estimate,
               tolerance = 1e-6)
})

test_that("frequency-weighted spline standardisation equals the expanded data", {
  # No interior knots, so the knot placement cannot depend on the repeats.
  r <- .std_pair("spline", k = 0)
  expect_equal(r$w$arms$estimate, r$e$arms$estimate, tolerance = 1e-6)
})

test_that("unit weights give the unweighted standardised contrast", {
  v <- survival::veteran
  v$one <- 1
  a <- survkit(survival::Surv(time, status) ~ trt + karno, v, method = "cox",
               weights = one)
  b <- survkit(survival::Surv(time, status) ~ trt + karno, v, method = "cox")
  expect_identical(
    survkit_contrast(a, v, arm = "trt", tau = 300, interval = "none")$arms,
    survkit_contrast(b, v, arm = "trt", tau = 300, interval = "none")$arms)
})
