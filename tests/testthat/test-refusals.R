# Every input a function cannot answer is refused with a typed condition. The
# cases here are the ones the execution grid (tools/execution_grid.R) found
# ending in an untyped error or in a silent result.

refused <- function(expr, reason) {
  testthat::expect_error(expr, class = paste0("sest_refusal_", reason))
}

test_that("survestimand() refuses malformed calls with a typed condition", {
  d <- .fx_lung()
  f <- survival::Surv(time, status) ~ age + sex
  refused(survestimand(f, d, method = "nope"), "unknown_method")
  refused(survestimand(f, d, method = 1), "bad_argument")
  refused(survestimand("time ~ age", d, method = "cox"), "bad_argument")
  refused(survestimand(~ age, d, method = "cox"), "bad_argument")
  refused(survestimand(time ~ age, d, method = "cox"), "bad_response")
  refused(survestimand(f, as.matrix(d), method = "cox"), "bad_argument")
  refused(survestimand(f, d, method = "cox", check_power = NA), "bad_argument")
  refused(survestimand(f, d, method = "cox", on_underpowered = "sometimes"),
          "bad_argument")
  refused(survestimand(f, d, method = "cox", weights = 1:3), "bad_argument")
  refused(survestimand(f, d, method = "cox", weights = rep(-1, nrow(d))),
          "bad_argument")
  refused(survestimand(f, d, method = "cox_ridge", theta = -1), "bad_argument")
})

test_that("a column the data lacks is refused with the backend's message", {
  d <- .fx_lung()
  err <- tryCatch(
    survestimand(survival::Surv(time, status) ~ nope, d, method = "cox"),
    sest_refusal = function(e) e)
  expect_s3_class(err, "sest_refusal_backend_error")
  expect_match(conditionMessage(err), "nope")
})

test_that("times that are not times are refused before any backend runs", {
  d <- .fx_lung()
  f <- survival::Surv(time, status) ~ sex
  bad <- d
  bad$time[3L] <- Inf
  neg <- d
  neg$time[3L] <- -1
  for (m in c("km", "cox")) {
    refused(survestimand(f, bad, method = m), "bad_response")
    refused(survestimand(f, neg, method = m), "bad_response")
  }
  refused(sest_logrank(f, neg), "bad_response")
  refused(sest_pseudo(f, bad, arm = "sex", type = "rmst", time = 300),
          "bad_response")
  # A missing time is an incomplete row: the row is dropped, as the backends do.
  gap <- d
  gap$time[3L] <- NA
  expect_identical(survestimand(f, gap, method = "cox")@n, nrow(d) - 1L)
})

test_that("data with nothing to estimate from are refused", {
  d <- .fx_lung()
  f <- survival::Surv(time, status) ~ sex
  refused(survestimand(f, d[0L, ], method = "cox"), "no_data")
  refused(survestimand(f, d[0L, ], method = "km"), "no_data")
  cens <- d
  cens$status <- 0L
  refused(survestimand(f, cens, method = "cox"), "no_events")
  expect_identical(
    survestimand(f, cens, method = "km", warn_underpowered = FALSE)@n_events,
    0L)
  refused(sest_pseudo(f, cens, arm = "sex", type = "rmst", time = 300),
          "no_events")
  flat <- d
  flat$k <- 1
  suppressWarnings(
    refused(survestimand(survival::Surv(time, status) ~ k, flat,
                         method = "cox"), "not_estimable"))
})

test_that("a backend failure is a typed refusal carrying the backend's message", {
  skip_if_not_installed("flexsurv")
  d <- .fx_lung()
  one <- d[d$sex == 1, ]
  one$sex <- factor(one$sex)
  err <- tryCatch(
    survestimand(survival::Surv(time, status) ~ sex, one, method = "weibull"),
    sest_refusal = function(e) e)
  expect_s3_class(err, "sest_refusal_backend_error")
  # R-devel prefixes the contrasts message with the variable name.
  expect_match(conditionMessage(err), "stopped with: .*contrasts")
})

test_that("fits with no survival curve are refused by the curve functions", {
  mg <- .fx_mgus()
  cs <- survestimand(survival::Surv(etime, event == "pcm") ~ sex + age, mg,
                     method = "cause_specific")
  fg <- survestimand(survival::Surv(etime, event) ~ sex + age, mg,
                     method = "fine_gray", cause = "pcm")
  ag <- survestimand(survival::Surv(start, stop, event) ~ rx + number,
                     .fx_bladder(), method = "andersen_gill")
  for (fit in list(cs, fg, ag)) {
    refused(sest_curve(fit, times = 12), "not_supported")
    refused(sest_curve(fit, times = 12, type = "cumhaz"), "not_supported")
    refused(sest_rmst(fit, tau = 24), "not_supported")
  }
  refused(sest_score(ag, .fx_bladder(), times = 12), "not_supported")
})

test_that("hazard and quantile curves need a model with a distribution", {
  d <- .fx_lung()
  f <- survival::Surv(time, status) ~ sex
  for (m in c("km", "cox")) {
    fit <- survestimand(f, d, method = m)
    refused(sest_curve(fit, type = "hazard"), "not_supported")
    refused(sest_curve(fit, type = "quantile"), "not_supported")
    expect_true(all(sest_curve(fit, times = c(100, 300),
                               type = "cumhaz")$value >= 0))
  }
  km <- survestimand(f, d, method = "km")
  refused(predict(km), "not_supported")
  refused(as_sest_manifest(km), "no_coefficients")
})

test_that("arguments out of their domain are refused, never used", {
  d <- .fx_lung()
  f <- survival::Surv(time, status) ~ sex + age
  km <- survestimand(survival::Surv(time, status) ~ sex, d, method = "km")
  cx <- survestimand(f, d, method = "cox")
  refused(sest_contrast(km, d, arm = "sex", tau = 300, conf_level = 2),
          "bad_argument")
  refused(sest_contrast(km, d, arm = "sex", tau = 300, interval = "wald"),
          "bad_argument")
  refused(sest_pseudo(f, d, arm = "sex", type = "rmst", time = 300,
                      conf_level = -0.5), "bad_argument")
  refused(sest_pseudo(f, d, arm = "sex", type = "median", time = 300),
          "bad_argument")
  refused(sest_tidy(cx, conf_level = 1.5), "bad_argument")
  refused(sest_tidy(list()), "bad_argument")
  refused(sest_curve(cx, times = c(-10, 50)), "bad_argument")
  refused(sest_curve(cx, type = "density"), "bad_argument")
  refused(sest_curve(42), "bad_argument")
  refused(sest_rmst(cx, tau = -1), "bad_argument")
  refused(sest_rmst(stats::lm(time ~ age, d), tau = 300), "bad_argument")
  refused(sest_score(cx, d, times = -5), "bad_argument")
  refused(sest_score("cox", d, times = 300), "bad_argument")
  refused(sest_ph_check(cx, transform = "sqrt"), "bad_argument")
  refused(sest_ph_check(cx, cuts = "early"), "bad_argument")
  refused(sest_ph_check(cx, conf_level = 0), "bad_argument")
  refused(sest_power(f, d, min_epv = -1), "bad_argument")
  refused(sest_power(f, 1:10), "bad_argument")
  refused(sest_logrank(f, 1:10), "bad_argument")
  refused(as_sest_manifest(cx, n_draws = 0L), "bad_argument")
  refused(as_sest_manifest(cx, n_draws = 5L, seed = "one"), "bad_argument")
  refused(sest_cuminc(f, d), "bad_response")
  refused(sest_register(1, "cox", "survival", fit = identity), "bad_argument")
  refused(sest_register("bad", "cox", "survival", fit = "coxph"),
          "bad_argument")
  refused(sest_validate_method("nope", f, d), "unknown_method")
  refused(sest_refusal("underpowered"), "bad_argument")
})

test_that("sest_simulate() refuses an effect on a transition it does not have", {
  d <- data.frame(arm = factor(rep(c("ctl", "trt"), 20L)))
  rates <- list(recurrence = 0.1, death = 0.05, death_after = 0.2)
  refused(sest_simulate(d, "arm", rates = rates,
                        arm_effects = list(relapse = c(trt = -0.4)),
                        censor_time = 8, times = 5, tau = 5, n_mc = 1e3),
          "bad_argument")
  refused(sest_simulate(d, "arm", rates = rates, censor_time = 8, times = 5,
                        tau = 5, n_mc = 0), "bad_argument")
})

test_that("an interval-censored fit records its log-likelihood", {
  skip_if_not_installed("icenReg")
  data("miceData", package = "icenReg", envir = environment())
  f <- survival::Surv(l, u, type = "interval2") ~ grp
  fit <- survestimand(f, miceData, method = "interval_censored",
                      check_power = FALSE)
  raw <- icenReg::ic_par(f, data = miceData, model = "ph", dist = "weibull")
  expect_equal(fit@loglik, raw$llk)
  ic <- sest_ic(fit)
  expect_equal(ic$aic, -2 * raw$llk + 2 * length(stats::coef(raw)))
})

test_that("exact ties in the PH check and the power-gate refusal carry their classes", {
  cx <- survestimand(survival::Surv(time, status) ~ trt + karno,
                     survival::veteran, method = "cox", ties = "exact")
  refused(sest_ph_check(cx), "not_supported")
  df <- data.frame(time = c(1:20), status = rep(c(1, 0, 0, 0), 5),
                   x1 = seq(0, 1, length.out = 20), x2 = rep(0:1, 10))
  r <- survestimand(survival::Surv(time, status) ~ x1 + x2, df,
                    method = "cox", on_underpowered = "abstain")
  expect_s3_class(r, "sest_refusal_underpowered")
  expect_s3_class(r, "sest_refusal")
})

test_that("a character subset is refused with a message about subset", {
  refused(survestimand(survival::Surv(time, status) ~ age, .fx_lung(),
                       subset = "x"), "bad_argument")
})
