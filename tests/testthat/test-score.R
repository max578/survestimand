# Predictive scoring: discrimination and calibration-accuracy.

test_that("scoring a Cox fit is sane and matches survival::concordance", {
  df <- .fx_lung()
  fit <- survestimand(survival::Surv(time, status) ~ age + sex, df,
                      method = "cox",
                      warn_underpowered = FALSE)
  sc <- sest_score(fit, df, times = c(200, 400, 600))
  expect_true(all(c("time", "cindex", "brier", "ipa") %in% names(sc)))
  expect_true(all(sc$cindex > 0.5 & sc$cindex < 0.8))
  expect_true(all(sc$brier > 0 & sc$brier < 0.25))
  # In-sample, the model beats the covariate-free reference (IPA > 0).
  expect_true(all(sc$ipa > 0))
  # The concordance matches the reference implementation on the fit's own risk.
  ref <- survival::concordance(fit@fit)$concordance
  expect_equal(sc$cindex[3L], ref, tolerance = 0.05)
})

test_that("scoring works for a parametric fit", {
  skip_if_not_installed("flexsurv")
  df <- .fx_lung()
  fit <- survestimand(survival::Surv(time, status) ~ age + sex, df, method = "weibull",
                      warn_underpowered = FALSE)
  sc <- sest_score(fit, df, times = c(200, 400))
  expect_true(all(sc$cindex > 0.5))
  expect_true(all(is.finite(sc$brier)))
})

test_that("scoring rejects a multi-state (non-right-censored) response", {
  mg <- .fx_mgus()
  fg <- survestimand(survival::Surv(etime, event) ~ age, mg,
                     method = "fine_gray",
                     cause = "pcm", warn_underpowered = FALSE)
  expect_error(sest_score(fg, mg, times = 60),
               class = "sest_refusal_not_supported")
})

test_that("scoring a fit with strata() needs survival only through the formula", {
  vet <- survival::veteran
  f <- survival::Surv(time, status) ~ trt + karno + strata(celltype)
  fq <- survival::Surv(time, status) ~ trt + karno + survival::strata(celltype)
  sc <- sest_score(survestimand(f, vet, method = "cox"), vet,
                   times = c(50, 100))
  ref <- sest_score(survestimand(fq, vet, method = "cox"), vet, times = c(50, 100))
  expect_equal(sc, ref)
})

test_that("competing-risk fits are refused by the score", {
  mg <- .fx_mgus()
  cs <- survestimand(survival::Surv(etime, pstat) ~ age, mg,
                     method = "cause_specific", warn_underpowered = FALSE)
  fg <- survestimand(survival::Surv(etime, event) ~ age, mg,
                     method = "fine_gray", cause = "pcm",
                     warn_underpowered = FALSE)
  expect_error(sest_score(cs, mg, times = 100),
               class = "sest_refusal_not_supported")
  expect_error(sest_score(fg, mg, times = 100),
               class = "sest_refusal_not_supported")
})

test_that("a grouped Kaplan-Meier fit scores each subject on its own group's curve", {
  # Oracle: survival::concordance on each subject's own-arm Kaplan-Meier
  # survival at t = 100 (veteran, ~ trt) gives C = 0.5253862.
  v <- survival::veteran
  fit <- survestimand(survival::Surv(time, status) ~ trt, v, method = "km")
  expect_no_warning(sc <- sest_score(fit, v, times = 100))
  expect_equal(sc$cindex, 0.5253862, tolerance = 1e-6)
  # Each subject's predicted survival is its own arm's curve.
  pm <- .sest_predict_matrix(fit, v, 100)
  km <- survival::survfit(survival::Surv(time, status) ~ trt, v)
  s <- summary(km, times = 100)$surv
  expect_equal(as.numeric(pm), s[v$trt])
  # A namespaced strata() term reads the same groups.
  f1 <- survestimand(survival::Surv(time, status) ~ strata(celltype), v,
                     method = "km")
  f2 <- survestimand(survival::Surv(time, status) ~ survival::strata(celltype),
                     v, method = "km")
  expect_equal(sest_score(f1, v, times = 100), sest_score(f2, v, times = 100))
})

test_that("rows with a missing covariate are dropped from predictions and response alike", {
  # lung has missing wt.loss: scoring on all rows equals scoring on the
  # complete rows.
  df <- survival::lung
  cc <- df[stats::complete.cases(df[, c("time", "status", "age", "wt.loss")]), ]
  fit <- survestimand(survival::Surv(time, status) ~ age + wt.loss, cc,
                      method = "cox", warn_underpowered = FALSE)
  expect_equal(sest_score(fit, df, times = c(200, 400)),
               sest_score(fit, cc, times = c(200, 400)))
  skip_if_not_installed("flexsurv")
  wb <- survestimand(survival::Surv(time, status) ~ age + wt.loss, cc,
                     method = "weibull", warn_underpowered = FALSE)
  expect_equal(sest_score(wb, df, times = c(200, 400)),
               sest_score(wb, cc, times = c(200, 400)))
})
