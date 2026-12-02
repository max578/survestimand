# Pseudo-observation regression. Oracles: the ordinary leave-one-out jackknife
# (computed here from survfit, a different route from the infinitesimal
# jackknife of survival::pseudo), lm() with sandwich::vcovHC(type = "HC0"), and
# a planted exponential truth for the RMST difference.

.jackknife <- function(time, status, stat) {
  n <- length(time)
  full <- stat(time, status)
  vapply(seq_len(n), function(i) n * full - (n - 1) * stat(time[-i], status[-i]),
         numeric(1))
}

test_that("RMST and survival pseudo-values agree with the leave-one-out jackknife", {
  v <- survival::veteran
  rmst <- function(t, s) {
    summary(survival::survfit(survival::Surv(t, s) ~ 1), rmean = 365)$table[["rmean"]]
  }
  surv180 <- function(t, s) {
    summary(survival::survfit(survival::Surv(t, s) ~ 1), times = 180)$surv
  }
  r <- survkit_pseudo(survival::Surv(time, status) ~ trt + karno, v, arm = "trt",
                      type = "rmst", time = 365)
  jk <- .jackknife(v$time, v$status, rmst)
  expect_lt(max(abs(r$pseudo - jk)) / diff(range(jk)), 0.02)
  expect_gt(stats::cor(r$pseudo, jk), 0.999)
  r2 <- survkit_pseudo(survival::Surv(time, status) ~ trt + karno, v,
                       arm = "trt", type = "survival", time = 180)
  jk2 <- .jackknife(v$time, v$status, surv180)
  expect_lt(max(abs(r2$pseudo - jk2)), 0.02)
})

test_that("cumulative-incidence pseudo-values agree with the jackknife", {
  d <- .fx_mgus()[1:150, ]
  cif <- function(t, e) {
    sf <- survival::survfit(survival::Surv(t, e) ~ 1)
    summary(sf, times = 120, extend = TRUE)$pstate[, match("pcm", sf$states)]
  }
  r <- survkit_pseudo(survival::Surv(etime, event) ~ sex + age, d, arm = "sex",
                      type = "cif", time = 120, cause = "pcm")
  jk <- .jackknife(d$etime, d$event, cif)
  expect_lt(max(abs(r$pseudo - jk)), 0.02)
})

test_that("the regression and HC0 variance match lm and sandwich", {
  skip_if_not_installed("sandwich")
  v <- survival::veteran
  r <- survkit_pseudo(survival::Surv(time, status) ~ trt + karno + celltype, v,
                      arm = "trt", type = "rmst", time = 365)
  l <- stats::lm(r$pseudo ~ factor(trt) + karno + celltype, data = v)
  expect_equal(r$coefficients$estimate, unname(stats::coef(l)), tolerance = 1e-10)
  expect_equal(r$coefficients$se,
               unname(sqrt(diag(sandwich::vcovHC(l, type = "HC0")))),
               tolerance = 1e-10)
  expect_equal(r$contrasts$estimate, unname(stats::coef(l)[["factor(trt)2"]]),
               tolerance = 1e-10)
  # The arm-level means are standardised predictions of the same fit.
  nd <- v
  nd$trt <- 2
  expect_equal(r$arms$estimate[2L],
               mean(stats::predict(l, newdata = transform(nd, trt = 2))),
               tolerance = 1e-10)
})

test_that("with an arm interaction the contrast is the standardised difference", {
  skip_if_not_installed("sandwich")
  v <- survival::veteran
  r <- survkit_pseudo(survival::Surv(time, status) ~ trt * karno, v, arm = "trt",
                      type = "rmst", time = 365)
  l <- stats::lm(r$pseudo ~ factor(trt) * karno, data = v)
  diff_pred <- mean(stats::predict(l, newdata = transform(v, trt = 2))) -
    mean(stats::predict(l, newdata = transform(v, trt = 1)))
  expect_equal(r$contrasts$estimate, diff_pred, tolerance = 1e-10)
  # Delta-method error from sandwich's HC0 covariance.
  x2 <- stats::model.matrix(~ factor(trt, levels = 1:2) * karno,
                            transform(v, trt = 2))
  x1 <- stats::model.matrix(~ factor(trt, levels = 1:2) * karno,
                            transform(v, trt = 1))
  g <- colMeans(x2) - colMeans(x1)
  expect_equal(r$contrasts$se,
               sqrt(drop(t(g) %*% sandwich::vcovHC(l, type = "HC0") %*% g)),
               tolerance = 1e-10)
})

test_that("the RMST contrast recovers a planted exponential truth", {
  set.seed(41L)
  n <- 3000L
  arm <- rep(0:1, length.out = n)
  z <- rbinom(n, 1L, 0.5)
  rate <- 0.1 * exp(-0.5 * arm + 0.8 * z)
  t <- stats::rexp(n, rate)
  cens <- stats::runif(n, 8, 15)
  d <- data.frame(time = pmin(t, cens), status = as.integer(t <= cens),
                  arm = arm, z = z)
  truth <- function(a) {
    h <- 0.1 * exp(-0.5 * a + 0.8 * c(0, 1))
    mean((1 - exp(-h * 8)) / h)
  }
  r <- survkit_pseudo(survival::Surv(time, status) ~ arm + z, d, arm = "arm",
                      type = "rmst", time = 8)
  expect_lt(abs(r$contrasts$estimate - (truth(1) - truth(0))),
            3 * r$contrasts$se)
  expect_identical(r$interval, "sandwich")
})

test_that("pseudo refuses mismatched responses and arms", {
  v <- survival::veteran
  expect_error(survkit_pseudo(survival::Surv(time, status) ~ trt, v, arm = "trt",
                              type = "cif", time = 100, cause = "x"),
               class = "survkit_refusal_bad_response")
  expect_error(survkit_pseudo(survival::Surv(time, status) ~ karno, v,
                              arm = "trt", time = 100),
               class = "survkit_refusal_arm_not_in_model")
  d <- .fx_mgus()
  expect_error(survkit_pseudo(survival::Surv(etime, event) ~ sex, d, arm = "sex",
                              type = "rmst", time = 100),
               class = "survkit_refusal_bad_response")
})
