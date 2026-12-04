# Numbers checked against an implementation survestimand does not call, or
# against the backend called directly.

test_that("cumulative incidence equals cmprsk::cuminc", {
  # Oracle: cmprsk 2.2.12, timepoints(cuminc(etime, status), c(60, 120, 240)).
  ci <- sest_cuminc(survival::Surv(etime, event) ~ 1, .fx_mgus())
  at <- function(cause, t) {
    x <- ci[ci$cause == cause, ]
    x$cif[findInterval(t, x$time)]
  }
  expect_equal(at("pcm", c(60, 120, 240)),
               c(0.03410371297, 0.06372216801, 0.09981371594), tolerance = 1e-9)
  expect_equal(at("death", c(60, 120, 240)),
               c(0.32036701027, 0.53181770408, 0.72402797614), tolerance = 1e-9)
})

test_that("Fine-Gray coefficients agree with cmprsk::crr", {
  # Oracle: cmprsk 2.2.12, crr(etime, status, cbind(age, sexM), failcode = 1).
  # finegray() and crr() weight tied censoring times differently, so the
  # coefficients agree to about 0.2 % (under 0.01 standard errors).
  fg <- survestimand(survival::Surv(etime, event) ~ age + sex, .fx_mgus(),
                     method = "fine_gray", cause = "pcm")
  expect_equal(unname(coef(fg)), c(-0.01733815349, -0.26003823788),
               tolerance = 5e-3)
})

test_that("a Cox restricted mean is the area under its survival curve", {
  v <- survival::veteran
  cx <- survestimand(survival::Surv(time, status) ~ trt + karno, v,
                     method = "cox")
  nd <- v[c(1L, 80L), ]
  r <- sest_rmst(cx, tau = 300, newdata = nd)
  sf <- survival::survfit(survival::coxph(survival::Surv(time, status) ~
                                            trt + karno, v), newdata = nd)
  k <- sf$time <= 300
  area <- colSums(diff(c(0, sf$time[k], 300)) * rbind(1, sf$surv[k, ]))
  expect_equal(r$rmst, unname(area), tolerance = 1e-10)
})

test_that("a parametric restricted mean is the integral of its survival function", {
  skip_if_not_installed("flexsurv")
  w <- survestimand(survival::Surv(time, status) ~ age, .fx_lung(),
                    method = "weibull", warn_underpowered = FALSE)
  r <- sest_rmst(w, tau = 365, newdata = data.frame(age = 60))
  p <- w@fit$res[, "est"]
  scale <- p["scale"] * exp(p["age"] * (60 - 0))
  s <- function(t) stats::pweibull(t, p["shape"], scale, lower.tail = FALSE)
  expect_equal(r$rmst, stats::integrate(s, 0, 365)$value, tolerance = 1e-6)
})

test_that("the C-index of a Cox fit is its concordance at every horizon", {
  df <- .fx_lung()
  fit <- survestimand(survival::Surv(time, status) ~ age + sex, df,
                      method = "cox", warn_underpowered = FALSE)
  sc <- sest_score(fit, df, times = c(200, 400, 600))
  expect_equal(sc$cindex, rep(survival::concordance(fit@fit)$concordance, 3L),
               tolerance = 1e-10)
})

test_that("every built-in method gives the coefficients of its backend called directly", {
  df <- .fx_lung()
  f <- survival::Surv(time, status) ~ age + sex
  same <- function(method, ref, ...) {
    fit <- survestimand(f, df, method = method, warn_underpowered = FALSE, ...)
    expect_equal(unname(coef(fit)), unname(stats::coef(ref)), tolerance = 1e-8,
                 label = method)
  }
  same("cox", survival::coxph(f, df))
  same("cause_specific", survival::coxph(f, df))
  bl <- survival::bladder2
  ag <- survestimand(survival::Surv(start, stop, event) ~ rx + number, bl,
                     method = "andersen_gill", warn_underpowered = FALSE)
  expect_equal(unname(coef(ag)), unname(coef(survival::coxph(
    survival::Surv(start, stop, event) ~ rx + number, bl))))
  skip_if_not_installed("flexsurv")
  dists <- c(exponential = "exp", weibull = "weibull", lognormal = "lnorm",
             loglogistic = "llogis", gompertz = "gompertz",
             generalized_gamma = "gengamma", gamma = "gamma")
  for (m in names(dists)) {
    same(m, flexsurv::flexsurvreg(f, data = df, dist = dists[[m]]))
  }
  same("spline", flexsurv::flexsurvspline(f, data = df, k = 2L))
  skip_if_not_installed("coxme")
  fr <- survestimand(survival::Surv(time, status) ~ age + (1 | inst), df,
                     method = "frailty", warn_underpowered = FALSE)
  expect_equal(unname(coef(fr)), unname(coef(coxme::coxme(
    survival::Surv(time, status) ~ age + (1 | inst), df))))
})
