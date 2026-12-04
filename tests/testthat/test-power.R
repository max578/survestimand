# The events-per-variable power gate.

test_that("the gate passes a well-powered model", {
  p <- sest_power(survival::Surv(time, status) ~ age + sex, .fx_lung())
  expect_identical(p$verdict, "ok")
  expect_false(p$underpowered)
  expect_true(p$events_per_variable >= 10)
})

test_that("the gate flags an under-powered model and survestimand() warns", {
  df <- .fx_lung()[1:25, ]
  p <- sest_power(survival::Surv(time, status) ~ age + sex + ph.ecog, df)
  expect_identical(p$verdict, "underpowered")
  expect_true(p$events_per_variable < 10)
  expect_true(is.character(p$advice))
  expect_warning(
    survestimand(survival::Surv(time, status) ~ age + sex + ph.ecog, df,
                 method = "cox"),
    "events per predictor")
})

test_that("a multi-state response counts the events of `cause`", {
  df <- .fx_mgus()
  p <- sest_power(survival::Surv(etime, event) ~ age + sex, df)
  expect_identical(p$verdict, "unknown")
  expect_true(is.na(p$events_per_variable))
  p <- sest_power(survival::Surv(etime, event) ~ age + sex, df, cause = "pcm")
  expect_identical(p$n_events, sum(df$event == "pcm"))
  expect_equal(p$events_per_variable, sum(df$event == "pcm") / 2)
  expect_error(sest_power(survival::Surv(etime, event) ~ age, df,
                          cause = "relapse"),
               class = "sest_refusal_bad_argument")
})

test_that("fine_gray is gated on the events of its cause", {
  df <- .fx_mgus()
  df <- rbind(df[df$event == "pcm", ][1L, ], df[df$event != "pcm", ][1:59, ])
  f <- survival::Surv(etime, event) ~ age + sex
  r <- survestimand(f, df, method = "fine_gray", cause = "pcm",
                    on_underpowered = "abstain")
  expect_true(is_sest_refusal(r))
  expect_identical(r$n_events, 1L)
  # One planted event: survival may also warn that a coefficient diverges;
  # that one warning is muffled by name, any other still surfaces.
  withCallingHandlers(
    expect_warning(survestimand(f, df, method = "fine_gray", cause = "pcm"),
                   "events per predictor"),
    warning = function(w) {
      if (grepl("beta may be infinite", conditionMessage(w), fixed = TRUE)) {
        invokeRestart("muffleWarning")
      }
    }
  )
})

test_that("the gate counts parameters, as coxph estimates them, not terms", {
  vet <- survival::veteran
  n_coef <- function(f, d) length(stats::coef(survival::coxph(f, d)))
  # celltype has 4 levels: 3 columns, plus trt, so 4 parameters.
  f <- survival::Surv(time, status) ~ celltype + trt
  expect_identical(sest_power(f, vet)$n_predictors, 4L)
  expect_identical(sest_power(f, vet)$n_predictors, n_coef(f, vet))
  expect_equal(sest_power(f, vet)$events_per_variable, 128 / 4)
  f <- survival::Surv(time, status) ~ celltype * trt
  expect_identical(sest_power(f, vet)$n_predictors, n_coef(f, vet))
  # strata() estimates no coefficient.
  f <- survival::Surv(time, status) ~ trt + strata(celltype)
  expect_identical(sest_power(f, vet)$n_predictors, n_coef(f, vet))
})

test_that("on counting-process data the gate counts events and drops cluster()", {
  h <- survival::heart
  f <- survival::Surv(start, stop, event) ~ transplant + age + cluster(id)
  p <- sest_power(f, h)
  expect_identical(p$n_events, as.integer(sum(h$event)))
  expect_identical(p$n_predictors,
                   length(stats::coef(survival::coxph(f, h))))
  fit <- survestimand(f, h, method = "cox")
  expect_identical(fit@n_events, as.integer(sum(h$event)))
  expect_identical(fit@power$verdict, "ok")
})

test_that("a random-effect term counts as one parameter, its variance", {
  d <- .fx_lung()
  p <- sest_power(
    survival::Surv(time, status) ~ age + factor(ph.ecog) + (1 | inst), d)
  fixed <- ncol(stats::model.matrix(~ age + factor(ph.ecog), d)) - 1L
  expect_identical(p$n_predictors, fixed + 1L)
})

test_that("check_power = FALSE skips the gate and never warns", {
  df <- .fx_lung()[1:25, ]
  expect_no_warning(
    fit <- survestimand(survival::Surv(time, status) ~ age + sex + ph.ecog, df,
                        method = "cox", check_power = FALSE))
  expect_identical(fit@power$verdict, "unchecked")
})

test_that("on_underpowered = 'abstain' returns a classed refusal, not a fit", {
  df <- .fx_lung()[1:25, ]
  decl <- survestimand(survival::Surv(time, status) ~ age + sex + ph.ecog, df,
                   method = "cox", on_underpowered = "abstain")
  expect_s3_class(decl, "sest_refusal")
  expect_true(any(grepl("_(refusal|abstention)$", class(decl))))
  expect_true(decl$underpowered)
  expect_identical(decl$min_epv, 10)
  expect_true(decl$events_per_variable < 10)
  expect_true(is.character(decl$reason))
})

test_that("print.sest_refusal dispatches for a caller (not just inside the namespace)", {
  df <- .fx_lung()[1:25, ]
  decl <- survestimand(survival::Surv(time, status) ~ age + sex + ph.ecog, df,
                   method = "cox", on_underpowered = "abstain")
  expect_identical(getS3method("print", "sest_refusal", envir = baseenv()),
                   survestimand:::print.sest_refusal)
  expect_output(print(decl), "sest_refusal")
})

test_that("on_underpowered = 'abstain' still fits a well-powered model", {
  fit <- survestimand(survival::Surv(time, status) ~ age + sex, .fx_lung(),
                      method = "cox", on_underpowered = "abstain")
  expect_true(S7::S7_inherits(fit, sest_fit))
})
