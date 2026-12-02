# `weights` and `id` passed to survkit() reach the backend as the user meant them:
# a bare name is read from `data` (as coxph, flexsurvreg and survfit read it),
# a vector is used as given. Every expectation is a direct backend call.

.fx_weighted_veteran <- function() {
  v <- survival::veteran
  v$w <- seq(0.5, 2, length.out = nrow(v))
  v
}

test_that("cox weights by column name and by vector equal a direct coxph call", {
  v <- .fx_weighted_veteran()
  ref <- survival::coxph(survival::Surv(time, status) ~ trt + karno, v,
                         weights = w)
  by_name <- survkit(survival::Surv(time, status) ~ trt + karno, v,
                     method = "cox", weights = w)
  by_vec <- survkit(survival::Surv(time, status) ~ trt + karno, v,
                    method = "cox", weights = v$w)
  expect_equal(coef(by_name), coef(ref))
  expect_equal(coef(by_vec), coef(ref))
  expect_equal(unname(vcov(by_name)), unname(vcov(ref)))
})

test_that("weibull weights equal a direct flexsurvreg call", {
  skip_if_not_installed("flexsurv")
  v <- .fx_weighted_veteran()
  ref <- flexsurv::flexsurvreg(survival::Surv(time, status) ~ trt + karno,
                               data = v, dist = "weibull", weights = w)
  fit <- survkit(survival::Surv(time, status) ~ trt + karno, v,
                 method = "weibull", weights = w)
  expect_equal(coef(fit), coef(ref), tolerance = 1e-6)
})

test_that("Kaplan-Meier weights equal a direct survfit call", {
  v <- .fx_weighted_veteran()
  ref <- survival::survfit(survival::Surv(time, status) ~ trt, v, weights = w)
  fit <- survkit(survival::Surv(time, status) ~ trt, v, method = "km",
                 weights = w)
  expect_equal(fit@fit$surv, ref$surv)
  expect_equal(fit@fit$n.risk, ref$n.risk)
})

test_that("Andersen-Gill id is read from the column the user names", {
  b <- survival::bladder2
  b$subj <- b$id
  b$id <- NULL
  ref <- survival::coxph(survival::Surv(start, stop, event) ~ rx, b, id = subj)
  fit <- survkit(survival::Surv(start, stop, event) ~ rx, b,
                 method = "andersen_gill", id = subj, warn_underpowered = FALSE)
  expect_equal(coef(fit), coef(ref))
  expect_equal(unname(vcov(fit)), unname(vcov(ref)))
})

test_that("Andersen-Gill id given as a vector is not replaced by a data column", {
  # The data carries an unrelated `id` column; the user's vector must win.
  b <- survival::bladder2
  s <- b$id
  b$id <- rev(b$id)
  ref <- survival::coxph(survival::Surv(start, stop, event) ~ rx, b, id = s)
  fit <- survkit(survival::Surv(start, stop, event) ~ rx, b,
                 method = "andersen_gill", id = s, warn_underpowered = FALSE)
  expect_equal(unname(vcov(fit)), unname(vcov(ref)))
})

test_that("a weights vector of the wrong length is refused before the backend", {
  v <- .fx_weighted_veteran()
  expect_error(
    survkit(survival::Surv(time, status) ~ trt, v, method = "cox",
            weights = v$w[-1]),
    "weights.*137"
  )
})
