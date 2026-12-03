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

test_that("a parametric fit scored at one horizon keeps one prediction per row", {
  skip_if_not_installed("flexsurv")
  # Defect found 2026-12-03: with a single horizon the prediction matrix came
  # back 1 x n, so every row was scored with the first row's prediction.
  df <- .fx_lung()
  fit <- survestimand(survival::Surv(time, status) ~ age + ph.ecog, df,
                      method = "weibull", warn_underpowered = FALSE)
  one <- sest_score(fit, df, times = 300)
  two <- sest_score(fit, df, times = c(300, 500))
  expect_equal(one, two[1L, ], ignore_attr = TRUE)
  expect_gt(one$cindex, 0.55)
})
