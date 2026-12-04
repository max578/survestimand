# Information criteria and stacked event types. Oracles: flexsurv's own AIC and
# BIC, stats::AIC on the coxph fit, and separate per-event-type Cox fits.

test_that("criteria match flexsurv and stats::AIC", {
  skip_if_not_installed("flexsurv")
  v <- survival::veteran
  f <- survival::Surv(time, status) ~ trt + karno
  w <- survestimand(f, v, method = "weibull")
  ln <- survestimand(f, v, method = "lognormal")
  cx <- survestimand(f, v, method = "cox")
  km <- survestimand(survival::Surv(time, status) ~ 1, v, method = "km")
  ic <- sest_ic(weibull = w, lognormal = ln, cox = cx, km = km)
  expect_equal(ic$aic[1:2], c(w@fit$AIC, ln@fit$AIC), tolerance = 1e-10)
  expect_equal(ic$bic[1:2], c(w@fit$BIC, ln@fit$BIC), tolerance = 1e-10)
  expect_equal(ic$aic[3L], stats::AIC(cx@fit), tolerance = 1e-10)
  expect_identical(ic$likelihood, c("full", "full", "partial", "none"))
  expect_true(is.na(ic$aic[4L]))
  expect_equal(min(ic$delta_aic[1:2]), 0)
  expect_equal(ic$delta_aic[3L], 0)
  expect_identical(sest_ic(list(a = w, b = cx))$fit, c("a", "b"))
  expect_error(sest_ic(w, survestimand(f, v[1:100, ], method = "cox")),
               class = "sest_refusal_different_data")
})

test_that("stacked data give the per-event-type Cox fits", {
  st <- sest_stack(survival::mgus2,
                   events = list(pcm = c("ptime", "pstat"),
                                 death = c("futime", "death")),
                   id = "id")
  expect_identical(nrow(st), 2L * nrow(survival::mgus2))
  expect_identical(levels(st$etype), c("pcm", "death"))
  expect_identical(st$time[st$etype == "death"], survival::mgus2$futime)
  st$male <- as.integer(st$sex == "M")
  m <- survival::coxph(survival::Surv(time, status) ~ male:etype +
                         survival::strata(etype), data = st, cluster = id)
  p <- survival::coxph(survival::Surv(ptime, pstat) ~ sex, survival::mgus2)
  d <- survival::coxph(survival::Surv(futime, death) ~ sex, survival::mgus2)
  expect_equal(unname(stats::coef(m)), unname(c(stats::coef(p), stats::coef(d))),
               tolerance = 1e-6)
  expect_false(isTRUE(all.equal(m$var, m$naive.var)))   # robust variance used
  bad <- survival::mgus2
  bad$time <- 1
  expect_error(sest_stack(bad, list(pcm = c("ptime", "pstat"))),
               class = "sest_refusal_name_clash")
})

test_that("penalised and frailty fits count the backend's degrees of freedom", {
  df <- .fx_lung()
  r <- survestimand(survival::Surv(time, status) ~ age + sex + ph.ecog, df,
                    method = "cox_ridge", theta = 5, warn_underpowered = FALSE)
  # Oracle: the degrees of freedom survival reports for the penalised fit.
  k <- attr(stats::logLik(r@fit), "df")
  expect_lt(k, 3)
  expect_equal(sest_ic(r)$k, k)
  expect_equal(attr(logLik(r), "df"), k)
  expect_equal(sest_ic(r)$aic, -2 * r@loglik + 2 * k)
  skip_if_not_installed("coxme")
  fr <- survestimand(survival::Surv(time, status) ~ age + (1 | inst), df,
                     method = "frailty", warn_underpowered = FALSE)
  expect_equal(sest_ic(fr)$k, attr(stats::logLik(fr@fit), "df"))
})
