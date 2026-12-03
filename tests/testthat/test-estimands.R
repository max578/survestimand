# Cumulative incidence and restricted mean survival time.

test_that("cumulative incidence is monotone and sums within one", {
  df <- .fx_mgus()
  ci <- survkit_cuminc(survival::Surv(etime, event) ~ 1, df)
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
  ci <- survkit_cuminc(survival::Surv(etime, event) ~ sex, df)
  expect_true(length(unique(ci$group)) == 2L)
})

test_that("cumulative incidence needs a multi-state response", {
  expect_error(
    survkit_cuminc(survival::Surv(time, status) ~ 1, .fx_lung()),
    "multi-state")
})

test_that("restricted mean matches the area under the survival curve", {
  km <- survkit(survival::Surv(time, status) ~ 1, .fx_lung(), method = "km")
  r <- survkit_rmst(km, tau = 365)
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
  w <- survkit(survival::Surv(time, status) ~ age, .fx_lung(),
               method = "weibull", warn_underpowered = FALSE)
  r <- survkit_rmst(w, tau = 365, newdata = data.frame(age = 60))
  expect_true(is.finite(r$rmst))
  expect_true(r$conf_low < r$rmst && r$rmst < r$conf_high)
})

test_that("a parametric restricted mean is seeded and leaves the caller's RNG alone", {
  skip_if_not_installed("flexsurv")
  w <- survkit(survival::Surv(time, status) ~ age, .fx_lung(),
               method = "weibull", warn_underpowered = FALSE)
  nd <- data.frame(age = 60)
  set.seed(99)
  before <- .Random.seed
  a <- survkit_rmst(w, tau = 365, newdata = nd, seed = 7L)
  expect_identical(.Random.seed, before)
  expect_identical(survkit_rmst(w, tau = 365, newdata = nd, seed = 7L), a)
  expect_false(identical(
    survkit_rmst(w, tau = 365, newdata = nd, seed = 8L)$conf_low, a$conf_low))
})

test_that("a parametric restricted mean reports the sd of the simulated means", {
  skip_if_not_installed("flexsurv")
  w <- survkit(survival::Surv(time, status) ~ age, .fx_lung(),
               method = "weibull", warn_underpowered = FALSE)
  nd <- data.frame(age = 60)
  r <- survkit_rmst(w, tau = 365, newdata = nd)
  # The same quantity from flexsurv's parameter draws, outside summary().
  set.seed(1)
  pars <- flexsurv::normboot.flexsurvreg(w@fit, B = 10000L, newdata = nd)
  draws <- flexsurv::rmst_weibull(365, shape = pars[, "shape"],
                                  scale = pars[, "scale"])
  expect_equal(r$se, stats::sd(draws), tolerance = 0.1)
})

test_that("a non-positive horizon is rejected", {
  km <- survkit(survival::Surv(time, status) ~ 1, .fx_lung(), method = "km")
  expect_error(survkit_rmst(km, tau = -1), "positive")
  expect_error(survkit_rmst(km, tau = c(1, 2)), "single")
})

test_that("competing-risk fits are refused by the restricted mean", {
  mg <- .fx_mgus()
  cs <- survkit(survival::Surv(etime, pstat) ~ age, mg,
                method = "cause_specific", warn_underpowered = FALSE)
  fg <- survkit(survival::Surv(etime, event) ~ age, mg,
                method = "fine_gray", cause = "pcm", warn_underpowered = FALSE)
  expect_error(survkit_rmst(cs, tau = 100), class = "survkit_refusal_not_supported")
  expect_error(survkit_rmst(fg, tau = 100), class = "survkit_refusal_not_supported")
})

test_that("frailty and interval-censored fits are refused by rmst and curve", {
  skip_if_not_installed("coxme")
  fr <- survkit(survival::Surv(time, status) ~ age + (1 | inst), .fx_lung(),
                method = "frailty", warn_underpowered = FALSE)
  expect_error(survkit_rmst(fr, tau = 300), class = "survkit_refusal_not_supported")
  expect_error(survkit_curve(fr, times = 300), class = "survkit_refusal_not_supported")
  skip_if_not_installed("icenReg")
  utils::data(miceData, package = "icenReg", envir = environment())
  ic <- survkit(survival::Surv(l, u, type = "interval2") ~ grp, miceData,
                method = "interval_censored", warn_underpowered = FALSE)
  expect_error(survkit_rmst(ic, tau = 300), class = "survkit_refusal_not_supported")
  expect_error(survkit_curve(ic, times = 300), class = "survkit_refusal_not_supported")
})

test_that("interval_censored refuses a right-censored response", {
  skip_if_not_installed("icenReg")
  expect_error(
    survkit(survival::Surv(time, status) ~ age, .fx_lung(),
            method = "interval_censored", warn_underpowered = FALSE),
    class = "survkit_refusal_bad_response")
})
