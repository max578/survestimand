# Proportional-hazards check. Oracles: survival::cox.zph (the test) and the
# window-by-covariate interaction Cox model with a common baseline (the hazard
# ratio by window).

test_that("the PH score test matches cox.zph for every transform and tie rule", {
  v <- survival::veteran
  for (ties in c("efron", "breslow")) {
    fit <- survestimand(survival::Surv(time, status) ~ trt + karno + celltype,
                        v,
                        method = "cox", ties = ties)
    for (tr in c("km", "identity", "log", "rank")) {
      a <- sest_ph_check(fit, transform = tr)
      z <- survival::cox.zph(fit@fit, transform = tr)
      expect_equal(a$test$chisq, unname(z$table[, "chisq"]), tolerance = 1e-8)
      expect_equal(a$test$df, unname(as.integer(z$table[, "df"])))
      expect_equal(a$test$term, rownames(z$table))
    }
  }
})

test_that("the hazard ratio by window equals the interaction model", {
  v <- survival::veteran
  fit <- survestimand(survival::Surv(time, status) ~ trt + karno, v,
                      method = "cox")
  a <- sest_ph_check(fit, cuts = c(60, 180))
  sp <- survival::survSplit(data = v, cut = c(60, 180), end = "time",
                            event = "status", start = "tstart", episode = "w")
  ref <- survival::coxph(survival::Surv(tstart, time, status) ~
                           trt:factor(w) + karno:factor(w), data = sp)
  est <- stats::coef(ref)
  got <- a$hr_by_window
  expect_equal(got$log_hr[got$term == "trt"],
               unname(est[grep("trt", names(est))]), tolerance = 1e-6)
  expect_equal(got$log_hr[got$term == "karno"],
               unname(est[grep("karno", names(est))]), tolerance = 1e-6)
  expect_equal(sum(got$events[got$term == "trt"]), sum(v$status))
})

test_that("a planted time-varying effect is detected and a constant one is not", {
  set.seed(11L)
  n <- 1500L
  arm <- rbinom(n, 1L, 0.5)
  # Exponential, rate 0.1; arm halves the hazard before t = 5 only.
  e1 <- stats::rexp(n, 0.1 * ifelse(arm == 1L, 0.5, 1))
  t_tv <- ifelse(e1 <= 5, e1, 5 + stats::rexp(n, 0.1))
  t_ph <- stats::rexp(n, 0.1 * ifelse(arm == 1L, 0.5, 1))
  cens <- stats::runif(n, 5, 25)
  d_tv <- data.frame(time = pmin(t_tv, cens), status = as.integer(t_tv <= cens),
                     arm = arm)
  d_ph <- data.frame(time = pmin(t_ph, cens), status = as.integer(t_ph <= cens),
                     arm = arm)
  f_tv <- survestimand(survival::Surv(time, status) ~ arm, d_tv, method = "cox")
  f_ph <- survestimand(survival::Surv(time, status) ~ arm, d_ph, method = "cox")
  a_tv <- sest_ph_check(f_tv, cuts = 5)
  expect_lt(a_tv$test$p_value[1L], 1e-4)
  # Planted log HR: -log(2) before 5, 0 after.
  w <- a_tv$hr_by_window
  expect_lt(abs(w$log_hr[1L] + log(2)), 3 * w$se[1L])
  expect_lt(abs(w$log_hr[2L]), 3 * w$se[2L])
  expect_gt(sest_ph_check(f_ph)$test$p_value[1L], 0.001)
})

test_that("unsupported fits and empty windows are refused", {
  v <- survival::veteran
  ridge <- survestimand(survival::Surv(time, status) ~ trt + karno, v,
                        method = "cox_ridge")
  expect_error(sest_ph_check(ridge), class = "sest_refusal")
  strat <- survestimand(survival::Surv(time, status) ~ trt + survival::strata(celltype),
                        v, method = "cox")
  expect_error(sest_ph_check(strat), class = "sest_refusal")
  fit <- survestimand(survival::Surv(time, status) ~ trt, v, method = "cox")
  expect_error(sest_ph_check(fit, cuts = 5000),
               class = "sest_refusal_empty_window")
  expect_output(print(sest_ph_check(fit)), "GLOBAL")
})

test_that("a fit with a robust (cluster) variance is refused", {
  l <- .fx_lung()
  cl <- survestimand(survival::Surv(time, status) ~ age + sex + cluster(inst),
                     l,
                     method = "cox")
  expect_error(sest_ph_check(cl), class = "sest_refusal_not_supported")
})
