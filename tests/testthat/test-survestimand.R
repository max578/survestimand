# The registry, dispatch and extensibility.

test_that("the registry is populated and reports backend availability", {
  m <- sest_methods()
  expect_true(all(c("weibull", "cox", "km", "cox_ridge", "fine_gray", "cure")
                  %in% m$method))
  expect_true(is.logical(m$available))
  expect_setequal(
    unique(m$kind),
    c("parametric", "spline", "nonparametric", "cox", "frailty", "competing",
      "recurrent", "cure", "interval"))
})

test_that("an unknown method errors helpfully", {
  expect_error(
    survestimand(survival::Surv(time, status) ~ age, .fx_lung(),
                 method = "does_not_exist"),
    "unknown method")
})

test_that("the registry is user-extensible without an API change", {
  sest_register("my_exp", "parametric", "survival",
    fit = function(formula, data, ...) {
      raw <- survival::survreg(formula, data = data, dist = "exponential", ...)
      list(raw = raw, coef = stats::coef(raw), vcov = stats::vcov(raw),
           loglik = as.numeric(stats::logLik(raw)), n = nrow(data),
           n_events = NA_integer_, kind = "parametric", backend = "survival")
    })
  expect_true("my_exp" %in% sest_methods()$method)
  fit <- survestimand(survival::Surv(time, status) ~ age, .fx_lung(),
                      method = "my_exp", warn_underpowered = FALSE)
  expect_true(S7::S7_inherits(fit, sest_fit))
})

test_that("registering overrides an existing key", {
  n_before <- nrow(sest_methods())
  sest_register("cox", "cox", "survival", fit = .sest_fit_cox,
                note = "re-registered")
  expect_identical(nrow(sest_methods()), n_before)
  expect_identical(sest_methods()$note[sest_methods()$method == "cox"],
                   "re-registered")
})
