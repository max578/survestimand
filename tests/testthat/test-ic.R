# Information criteria and stacked event types. Oracles: flexsurv's own AIC and
# BIC, stats::AIC on the coxph fit, and separate per-event-type Cox fits.

test_that("criteria match flexsurv and stats::AIC", {
  skip_if_not_installed("flexsurv")
  v <- survival::veteran
  f <- survival::Surv(time, status) ~ trt + karno
  w <- survkit(f, v, method = "weibull")
  ln <- survkit(f, v, method = "lognormal")
  cx <- survkit(f, v, method = "cox")
  km <- survkit(survival::Surv(time, status) ~ 1, v, method = "km")
  ic <- survkit_ic(weibull = w, lognormal = ln, cox = cx, km = km)
  expect_equal(ic$aic[1:2], c(w@fit$AIC, ln@fit$AIC), tolerance = 1e-10)
  expect_equal(ic$bic[1:2], c(w@fit$BIC, ln@fit$BIC), tolerance = 1e-10)
  expect_equal(ic$aic[3L], stats::AIC(cx@fit), tolerance = 1e-10)
  expect_identical(ic$likelihood, c("full", "full", "partial", "none"))
  expect_true(is.na(ic$aic[4L]))
  expect_equal(min(ic$delta_aic[1:2]), 0)
  expect_equal(ic$delta_aic[3L], 0)
  expect_identical(survkit_ic(list(a = w, b = cx))$fit, c("a", "b"))
  expect_error(survkit_ic(w, survkit(f, v[1:100, ], method = "cox")),
               class = "survkit_refusal_different_data")
})

test_that("stacked data give the per-event-type Cox fits", {
  st <- survkit_stack(survival::mgus2,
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
  expect_error(survkit_stack(bad, list(pcm = c("ptime", "pstat"))),
               class = "survkit_refusal_name_clash")
})
