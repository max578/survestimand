# The bootstrap in sest_contrast() refits the model with the original call's
# arguments. Refitting on the data the fit was made on must give the fit back.

test_that("survestimand() keeps its call on the fit", {
  v <- survival::veteran
  v$w <- seq(0.5, 2, length.out = nrow(v))
  fit <- survestimand(survival::Surv(time, status) ~ trt + karno, v,
                      method = "cox",
                      weights = w)
  expect_true(is.call(fit@call))
  expect_identical(fit@call$weights, quote(w))
})

test_that("a weighted Cox fit refits to itself", {
  v <- survival::veteran
  v$w <- seq(0.5, 2, length.out = nrow(v))
  fit <- survestimand(survival::Surv(time, status) ~ trt + karno, v,
                      method = "cox",
                      weights = w)
  d <- .sest_attach_fit_columns(fit, v, environment())
  expect_equal(coef(.sest_refit(fit, d)), coef(fit))
})

test_that("a spline fit with k = 3 refits to itself", {
  skip_if_not_installed("flexsurv")
  v <- survival::veteran
  fit <- survestimand(survival::Surv(time, status) ~ trt, v, method = "spline",
                      k = 3L)
  expect_equal(coef(.sest_refit(fit, v)), coef(fit))
})

test_that("a ridge fit with theta = 5 refits to itself", {
  v <- survival::veteran
  fit <- survestimand(survival::Surv(time, status) ~ trt + karno, v,
                      method = "cox_ridge", theta = 5)
  expect_equal(coef(.sest_refit(fit, v)), coef(fit))
})

test_that("a contrast on a fit made with subset is refused", {
  v <- survival::veteran
  fit <- survestimand(survival::Surv(time, status) ~ trt + karno, v,
                      method = "cox",
                      subset = celltype != "large")
  expect_error(sest_contrast(fit, v, arm = "trt", tau = 300, n_boot = 5L),
               class = "sest_refusal_not_supported")
})

test_that("a refit reuses the values the fit was given, not same-named objects elsewhere", {
  df <- .fx_lung()
  f_env <- new.env()
  assign("th", 1e-4, envir = f_env)
  fo <- survival::Surv(time, status) ~ age + sex
  environment(fo) <- f_env
  fit_in_frame <- function() {
    th <- 50
    survestimand(fo, df, method = "cox_ridge", theta = th,
                 warn_underpowered = FALSE)
  }
  fit <- fit_in_frame()
  expect_equal(coef(.sest_refit(fit, df)), coef(fit))
  skip_if_not_installed("flexsurv")
  assign("kk", 0L, envir = f_env)
  sp_in_frame <- function() {
    kk <- 2L
    survestimand(fo, df, method = "spline", k = kk, warn_underpowered = FALSE)
  }
  sp <- sp_in_frame()
  expect_equal(coef(.sest_refit(sp, df)), coef(sp), tolerance = 1e-6)
})
