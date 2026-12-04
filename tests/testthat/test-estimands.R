# Cumulative incidence and restricted mean survival time.

test_that("cumulative incidence is monotone and sums within one", {
  df <- .fx_mgus()
  ci <- sest_cuminc(survival::Surv(etime, event) ~ 1, df)
  expect_setequal(unique(ci$cause), c("pcm", "death"))
  # each cause's CIF is non-decreasing in time.
  monotone <- tapply(ci$cif, ci$cause, function(x) all(diff(x) >= -1e-9))
  expect_true(all(monotone))
  # terminal incidence across causes is a probability.
  terminal <- tapply(ci$cif, ci$cause, function(x) x[length(x)])
  expect_lte(sum(terminal), 1 + 1e-8)
})

test_that("cumulative incidence supports grouping", {
  df <- .fx_mgus()
  ci <- sest_cuminc(survival::Surv(etime, event) ~ sex, df)
  expect_true(length(unique(ci$group)) == 2L)
})

test_that("cumulative incidence needs a multi-state response", {
  expect_error(
    sest_cuminc(survival::Surv(time, status) ~ 1, .fx_lung()),
    "multi-state")
})

test_that("restricted mean matches the area under the survival curve", {
  km <- survestimand(survival::Surv(time, status) ~ 1, .fx_lung(),
                     method = "km")
  r <- sest_rmst(km, tau = 365)
  expect_true(is.finite(r$rmst))
  # Independent trapezoidal integral of the KM curve to tau as an oracle.
  sf <- survival::survfit(survival::Surv(time, status) ~ 1, .fx_lung())
  grid <- sort(unique(pmin(c(sf$time[sf$time <= 365], 365), 365)))
  s <- summary(sf, times = grid, extend = TRUE)$surv
  trap <- sum(diff(c(0, grid)) * c(1, s[-length(s)]))
  expect_equal(r$rmst, trap, tolerance = 0.02)
})

test_that("restricted mean works for a parametric fit with an interval", {
  skip_if_not_installed("flexsurv")
  w <- survestimand(survival::Surv(time, status) ~ age, .fx_lung(),
                    method = "weibull", warn_underpowered = FALSE)
  r <- sest_rmst(w, tau = 365, newdata = data.frame(age = 60))
  expect_true(is.finite(r$rmst))
  expect_true(r$conf_low < r$rmst && r$rmst < r$conf_high)
})

test_that("a parametric restricted mean is seeded and leaves the caller's RNG alone", {
  skip_if_not_installed("flexsurv")
  w <- survestimand(survival::Surv(time, status) ~ age, .fx_lung(),
                    method = "weibull", warn_underpowered = FALSE)
  nd <- data.frame(age = 60)
  set.seed(99)
  before <- .Random.seed
  a <- sest_rmst(w, tau = 365, newdata = nd, seed = 7L)
  expect_identical(.Random.seed, before)
  expect_identical(sest_rmst(w, tau = 365, newdata = nd, seed = 7L), a)
  expect_false(identical(
    sest_rmst(w, tau = 365, newdata = nd, seed = 8L)$conf_low, a$conf_low))
})

test_that("a parametric restricted mean reports the sd of the simulated means", {
  skip_if_not_installed("flexsurv")
  w <- survestimand(survival::Surv(time, status) ~ age, .fx_lung(),
                    method = "weibull", warn_underpowered = FALSE)
  nd <- data.frame(age = 60)
  r <- sest_rmst(w, tau = 365, newdata = nd)
  # The same quantity from flexsurv's parameter draws, outside summary().
  set.seed(1)
  pars <- flexsurv::normboot.flexsurvreg(w@fit, B = 10000L, newdata = nd)
  draws <- flexsurv::rmst_weibull(365, shape = pars[, "shape"],
                                  scale = pars[, "scale"])
  expect_equal(r$se, stats::sd(draws), tolerance = 0.1)
})

test_that("a non-positive horizon is rejected", {
  km <- survestimand(survival::Surv(time, status) ~ 1, .fx_lung(),
                     method = "km")
  expect_error(sest_rmst(km, tau = -1), "positive")
  expect_error(sest_rmst(km, tau = c(1, 2)), "single")
})

test_that("competing-risk fits are refused by the restricted mean", {
  mg <- .fx_mgus()
  cs <- survestimand(survival::Surv(etime, pstat) ~ age, mg,
                     method = "cause_specific", warn_underpowered = FALSE)
  fg <- survestimand(survival::Surv(etime, event) ~ age, mg,
                     method = "fine_gray", cause = "pcm",
                     warn_underpowered = FALSE)
  expect_error(sest_rmst(cs, tau = 100), class = "sest_refusal_not_supported")
  expect_error(sest_rmst(fg, tau = 100), class = "sest_refusal_not_supported")
})

test_that("frailty and interval-censored fits are refused by rmst and curve", {
  skip_if_not_installed("coxme")
  fr <- survestimand(survival::Surv(time, status) ~ age + (1 | inst),
                     .fx_lung(),
                     method = "frailty", warn_underpowered = FALSE)
  expect_error(sest_rmst(fr, tau = 300), class = "sest_refusal_not_supported")
  expect_error(sest_curve(fr, times = 300), class = "sest_refusal_not_supported")
  skip_if_not_installed("icenReg")
  utils::data(miceData, package = "icenReg", envir = environment())
  ic <- survestimand(survival::Surv(l, u, type = "interval2") ~ grp, miceData,
                     method = "interval_censored", warn_underpowered = FALSE)
  expect_error(sest_rmst(ic, tau = 300), class = "sest_refusal_not_supported")
  expect_error(sest_curve(ic, times = 300), class = "sest_refusal_not_supported")
})

test_that("interval_censored refuses a right-censored response", {
  skip_if_not_installed("icenReg")
  expect_error(
    survestimand(survival::Surv(time, status) ~ age, .fx_lung(),
                 method = "interval_censored", warn_underpowered = FALSE),
    class = "sest_refusal_bad_response")
})

test_that("sest_rmst refuses a horizon past follow-up and a (start, stop] Cox fit", {
  df <- .fx_lung()
  km <- survestimand(survival::Surv(time, status) ~ 1, df, method = "km")
  expect_error(sest_rmst(km, tau = 5000),
               class = "sest_refusal_horizon_beyond_data")
  kg <- survestimand(survival::Surv(time, status) ~ sex, df, method = "km")
  last <- min(tapply(df$time, df$sex, max))
  expect_s3_class(sest_rmst(kg, tau = last), "data.frame")
  expect_error(sest_rmst(kg, tau = last + 1),
               class = "sest_refusal_horizon_beyond_data")
  cx <- survestimand(survival::Surv(time, status) ~ age, df, method = "cox",
                     warn_underpowered = FALSE)
  expect_error(sest_rmst(cx, tau = 5000),
               class = "sest_refusal_horizon_beyond_data")
  cp <- survestimand(survival::Surv(start, stop, event) ~ rx,
                     survival::bladder2, method = "cox",
                     warn_underpowered = FALSE)
  expect_error(sest_rmst(cp, tau = 10), class = "sest_refusal_not_supported")
  skip_if_not_installed("flexsurv")
  w <- survestimand(survival::Surv(time, status) ~ age, df, method = "weibull",
                    warn_underpowered = FALSE)
  expect_error(sest_rmst(w, tau = 5000),
               class = "sest_refusal_horizon_beyond_data")
})

test_that("sest_rmst returns one shape for every kind and honours conf_level", {
  v <- survival::veteran
  cols <- c("tau", "profile", "group", "rmst", "se", "conf_low", "conf_high")
  km <- sest_rmst(survestimand(survival::Surv(time, status) ~ trt, v,
                               method = "km"), tau = 300, conf_level = 0.9)
  expect_named(km, cols)
  expect_identical(km$group, c("trt=1", "trt=2"))
  expect_identical(km$profile, 1:2)
  # Oracle: survival's own restricted mean and its standard error.
  tab <- summary(survival::survfit(survival::Surv(time, status) ~ trt, v),
                 rmean = 300)$table
  expect_equal(km$rmst, unname(tab[, "rmean"]))
  expect_equal(km$conf_high - km$rmst,
               unname(tab[, "se(rmean)"]) * stats::qnorm(0.95))
  cx <- sest_rmst(survestimand(survival::Surv(time, status) ~ trt + karno, v,
                               method = "cox"), tau = 300, newdata = v[1:2, ])
  expect_named(cx, cols)
  expect_identical(cx$profile, 1:2)
  expect_true(all(is.na(cx$group)))
  skip_if_not_installed("flexsurv")
  w <- survestimand(survival::Surv(time, status) ~ trt + karno, v,
                    method = "weibull")
  a <- sest_rmst(w, tau = 300, newdata = v[1:2, ], conf_level = 0.8)
  b <- sest_rmst(w, tau = 300, newdata = v[1:2, ])
  expect_named(a, cols)
  expect_true(all(a$conf_high - a$conf_low < b$conf_high - b$conf_low))
})
