# Calibration at a horizon. Oracles: a correctly specified model on a large
# planted sample (slope 1, ICI near 0), and a planted miscalibration whose
# integrated calibration index has a closed form.

.cal_data <- function(n, rate, seed) {
  .sest_with_seed(seed, {
    x <- stats::rnorm(n)
    t <- stats::rexp(n, rate * exp(0.8 * x))
    cz <- stats::runif(n, 3, 8)
    data.frame(time = pmin(t, cz), status = as.integer(t <= cz), x = x)
  })
}

test_that("a correctly specified fit is calibrated", {
  skip_if_not_installed("flexsurv")
  d <- .cal_data(8000L, 0.2, 1L)
  fit <- survestimand(survival::Surv(time, status) ~ x, d,
                      method = "exponential")
  cal <- sest_calibration(fit, d, time = 2)
  expect_s3_class(cal, "sest_calibration")
  expect_lt(abs(cal$summary$slope - 1), 3 * cal$summary$slope_se)
  expect_lt(cal$summary$ici, 0.01)
  expect_lt(abs(cal$summary$oe_ratio - 1), 0.05)
  expect_identical(nrow(cal$curve), 8000L)
  expect_false(is.unsorted(cal$curve$predicted))
  expect_output(print(cal), "sest_calibration")
})

test_that("a planted shift of the cloglog risk gives its closed-form ICI", {
  skip_if_not_installed("flexsurv")
  # Trained where the rate is 0.2, scored where it is 0.2 * exp(c0): the
  # predicted cloglog risk is too low by c0, so the observed risk at predicted
  # p is 1 - (1 - p)^exp(c0), and the ICI is the mean gap between the two.
  c0 <- 0.5
  train <- .cal_data(20000L, 0.2, 2L)
  test <- .cal_data(20000L, 0.2 * exp(c0), 3L)
  fit <- survestimand(survival::Surv(time, status) ~ x, train,
                      method = "exponential")
  cal <- sest_calibration(fit, test, time = 2)
  p <- cal$curve$predicted
  ici_closed <- mean(abs((1 - (1 - p)^exp(c0)) - p))
  expect_equal(cal$summary$ici, ici_closed, tolerance = 0.05)
  expect_gt(cal$summary$oe_ratio, 1.2)
  expect_lt(abs(cal$summary$slope - 1), 3 * cal$summary$slope_se)
})

test_that("calibration refuses what it cannot answer", {
  d <- .fx_lung()
  fit <- survestimand(survival::Surv(time, status) ~ age, d, method = "cox",
                      warn_underpowered = FALSE)
  expect_error(sest_calibration(fit, d, time = 5000),
               class = "sest_refusal_horizon_beyond_data")
  expect_error(sest_calibration(fit, d, time = 10),
               class = "sest_refusal_too_few_events")
  mg <- .fx_mgus()
  fg <- survestimand(survival::Surv(etime, event) ~ age, mg,
                     method = "fine_gray", cause = "pcm",
                     warn_underpowered = FALSE)
  expect_error(sest_calibration(fg, mg, time = 60),
               class = "sest_refusal_not_supported")
})
