# Kaplan-Meier contrasts follow the fit: its weights, and only the arm on the
# right-hand side. Expectations are read from survival::survfit().

.fx_km_weighted <- function() {
  v <- survival::veteran
  v$w <- seq(0.5, 2, length.out = nrow(v))
  v
}

test_that("a frequency-weighted Kaplan-Meier contrast equals weighted survfit", {
  # Whole-number weights: survfit's default variance is Greenwood, as here.
  v <- survival::veteran
  v$w <- rep_len(1:3, nrow(v))
  fit <- survestimand(survival::Surv(time, status) ~ trt, v, method = "km",
                      weights = w)
  res <- sest_contrast(fit, v, arm = "trt", times = 180, tau = 300)
  sf <- survival::survfit(survival::Surv(time, status) ~ trt, v, weights = w)
  rm <- summary(sf, rmean = 300)$table
  st <- summary(sf, times = 180)

  a <- res$arms
  rm_rows <- a[a$estimand == "rmst", ]
  st_rows <- a[a$estimand == "survival", ]
  expect_equal(rm_rows$estimate, unname(rm[, "rmean"]))
  expect_equal(rm_rows$se, unname(rm[, "se(rmean)"]))
  expect_equal(st_rows$estimate, st$surv)
  expect_equal(st_rows$se, st$std.err)
  expect_equal(res$contrasts$estimate[res$contrasts$estimand == "rmst"],
               unname(diff(rm[, "rmean"])))
})

test_that("non-integer weights: survfit estimates, bootstrap by default, no delta", {
  # survfit switches to a robust variance for non-integer weights; the
  # Greenwood delta interval would treat them as counts.
  v <- .fx_km_weighted()
  fit <- survestimand(survival::Surv(time, status) ~ trt, v, method = "km",
                      weights = w)
  res <- sest_contrast(fit, v, arm = "trt", times = 180, tau = 300,
                       interval = "none")
  sf <- survival::survfit(survival::Surv(time, status) ~ trt, v, weights = w)
  a <- res$arms
  expect_equal(a$estimate[a$estimand == "rmst"],
               unname(summary(sf, rmean = 300)$table[, "rmean"]))
  expect_equal(a$estimate[a$estimand == "survival"],
               summary(sf, times = 180)$surv)

  boot <- sest_contrast(fit, v, arm = "trt", tau = 300, n_boot = 10L)
  expect_identical(boot$interval, "bootstrap")
  expect_error(sest_contrast(fit, v, arm = "trt", tau = 300,
                             interval = "delta"),
               class = "sest_refusal_not_supported")
})

test_that("an unweighted Kaplan-Meier contrast still equals survfit", {
  v <- survival::veteran
  fit <- survestimand(survival::Surv(time, status) ~ trt, v, method = "km")
  res <- sest_contrast(fit, v, arm = "trt", tau = 300)
  rm <- summary(survival::survfit(survival::Surv(time, status) ~ trt, v),
                rmean = 300)$table
  expect_equal(res$arms$estimate, unname(rm[, "rmean"]))
  expect_equal(res$arms$se, unname(rm[, "se(rmean)"]))
})

test_that("a Kaplan-Meier contrast refuses a strata() term", {
  v <- survival::veteran
  fit <- survestimand(survival::Surv(time, status) ~ trt + strata(celltype), v,
                      method = "km")
  expect_error(sest_contrast(fit, v, arm = "trt", tau = 300),
               class = "sest_refusal_not_supported")
})

test_that("a Kaplan-Meier contrast refuses a variable other than the arm", {
  v <- survival::veteran
  fit <- survestimand(survival::Surv(time, status) ~ trt + prior, v,
                      method = "km")
  expect_error(sest_contrast(fit, v, arm = "trt", tau = 300),
               class = "sest_refusal_not_supported")
})
