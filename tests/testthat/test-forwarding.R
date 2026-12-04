# `weights` and `id` passed to survestimand() reach the backend as the user meant them:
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
  by_name <- survestimand(survival::Surv(time, status) ~ trt + karno, v,
                          method = "cox", weights = w)
  by_vec <- survestimand(survival::Surv(time, status) ~ trt + karno, v,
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
  fit <- survestimand(survival::Surv(time, status) ~ trt + karno, v,
                      method = "weibull", weights = w)
  expect_equal(coef(fit), coef(ref), tolerance = 1e-6)
})

test_that("Kaplan-Meier weights equal a direct survfit call", {
  v <- .fx_weighted_veteran()
  ref <- survival::survfit(survival::Surv(time, status) ~ trt, v, weights = w)
  fit <- survestimand(survival::Surv(time, status) ~ trt, v, method = "km",
                      weights = w)
  expect_equal(fit@fit$surv, ref$surv)
  expect_equal(fit@fit$n.risk, ref$n.risk)
})

test_that("Andersen-Gill id is read from the column the user names", {
  b <- survival::bladder2
  b$subj <- b$id
  b$id <- NULL
  ref <- survival::coxph(survival::Surv(start, stop, event) ~ rx, b, id = subj)
  fit <- survestimand(survival::Surv(start, stop, event) ~ rx, b,
                      method = "andersen_gill", id = subj,
                      warn_underpowered = FALSE)
  expect_equal(coef(fit), coef(ref))
  expect_equal(unname(vcov(fit)), unname(vcov(ref)))
})

test_that("Andersen-Gill id given as a vector is not replaced by a data column", {
  # The data carries an unrelated `id` column; the user's vector must win.
  b <- survival::bladder2
  s <- b$id
  b$id <- rev(b$id)
  ref <- survival::coxph(survival::Surv(start, stop, event) ~ rx, b, id = s)
  fit <- survestimand(survival::Surv(start, stop, event) ~ rx, b,
                      method = "andersen_gill", id = s,
                      warn_underpowered = FALSE)
  expect_equal(unname(vcov(fit)), unname(vcov(ref)))
})

test_that("a weights vector of the wrong length is refused before the backend", {
  v <- .fx_weighted_veteran()
  expect_error(
    survestimand(survival::Surv(time, status) ~ trt, v, method = "cox",
                 weights = v$w[-1]),
    "weights.*137"
  )
})

test_that("subset equals a direct coxph call and reaches the counts and the gate", {
  v <- .fx_weighted_veteran()
  ref <- survival::coxph(survival::Surv(time, status) ~ trt + karno, v,
                         weights = w, subset = celltype != "large")
  fit <- survestimand(survival::Surv(time, status) ~ trt + karno, v,
                      method = "cox", weights = w, subset = celltype != "large")
  expect_equal(coef(fit), coef(ref))
  expect_identical(fit@n, ref$n)
  expect_identical(fit@n_events, as.integer(ref$nevent))
  kept <- v[v$celltype != "large", ]
  expect_equal(fit@power$n_events,
               sest_power(survival::Surv(time, status) ~ trt + karno,
                          kept)$n_events)
})

test_that("subset by row index equals a direct survfit call", {
  v <- .fx_weighted_veteran()
  rows <- seq(1L, nrow(v), by = 2L)
  ref <- survival::survfit(survival::Surv(time, status) ~ trt, v,
                           subset = rows)
  fit <- survestimand(survival::Surv(time, status) ~ trt, v, method = "km",
                      subset = rows, warn_underpowered = FALSE)
  expect_equal(fit@fit$surv, ref$surv)
  expect_identical(fit@n, as.integer(sum(ref$n)))
})

test_that("fine_gray refuses caller weights and id", {
  mg <- survival::mgus2
  mg$etime <- with(mg, ifelse(pstat == 0, futime, ptime))
  ev <- with(mg, ifelse(pstat == 0, 2L * death, 1L))
  mg$event <- factor(ev, 0:2, labels = c("censor", "pcm", "death"))
  mg$w <- 1
  expect_error(
    survestimand(survival::Surv(etime, event) ~ age, mg, method = "fine_gray",
                 cause = "pcm", weights = w),
    class = "sest_refusal_not_supported"
  )
  expect_error(
    survestimand(survival::Surv(etime, event) ~ age, mg, method = "fine_gray",
                 cause = "pcm", id = id),
    class = "sest_refusal_not_supported"
  )
})

test_that("cure weights by column name and by vector equal a direct flexsurvcure call", {
  skip_if_not_installed("flexsurvcure")
  d <- .fx_cure_weighted()
  ref <- flexsurvcure::flexsurvcure(survival::Surv(time, status) ~ x, data = d,
                                    dist = "weibull", weights = fw)
  by_name <- survestimand(survival::Surv(time, status) ~ x, d, method = "cure",
                          weights = fw)
  by_vec <- survestimand(survival::Surv(time, status) ~ x, d, method = "cure",
                         weights = d$fw)
  expect_equal(coef(by_name@fit), coef(ref), tolerance = 1e-8)
  expect_equal(coef(by_vec@fit), coef(ref), tolerance = 1e-8)
})

test_that("cluster is read from data and reaches coxph", {
  df <- .fx_lung()
  fit <- survestimand(survival::Surv(time, status) ~ age + sex, df,
                      method = "cox", cluster = inst, warn_underpowered = FALSE)
  # Oracle: the robust variance coxph reports for the same call.
  ref <- survival::coxph(survival::Surv(time, status) ~ age + sex, df,
                         cluster = inst)
  expect_equal(unname(vcov(fit)), unname(vcov(ref)))
  expect_false(isTRUE(all.equal(unname(vcov(fit)), unname(vcov(
    survival::coxph(survival::Surv(time, status) ~ age + sex, df))))))
  # A bootstrap refit keeps working (the robust variance does not change the
  # point estimates).
  con <- sest_contrast(fit, df, arm = "sex", tau = 300, n_boot = 5L)
  expect_identical(con$n_boot_failed, 0L)
})
