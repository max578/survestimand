# The consistent verb surface over sest_fit.

test_that("tidy separates auxiliary parameters and labels the ratio", {
  skip_if_not_installed("flexsurv")
  df <- .fx_lung()
  w <- survestimand(survival::Surv(time, status) ~ age + sex, df,
                    method = "weibull",
                    warn_underpowered = FALSE)
  tab <- sest_tidy(w)
  expect_true(all(c("term", "component", "estimate", "std_error", "ratio_type",
                    "ratio", "conf_low", "conf_high") %in% names(tab)))
  # shape and scale are auxiliary: never a ratio.
  aux <- tab[tab$component == "auxiliary", ]
  expect_true(all(c("log(shape)", "log(scale)") %in% aux$term))
  expect_true(all(is.na(aux$ratio)))
  expect_true(all(is.na(aux$ratio_type)))
  # Covariates are time ratios for an AFT family. Oracle: the same Weibull
  # model from survival::survreg().
  cov <- tab[tab$component == "covariate", ]
  expect_true(all(cov$ratio_type == "TR"))
  sr <- survival::survreg(survival::Surv(time, status) ~ age + sex, df,
                          dist = "weibull")
  expect_equal(cov$ratio, unname(exp(coef(sr)[c("age", "sex")])),
               tolerance = 1e-4)
})

test_that("Cox tidy gives hazard ratios for every covariate", {
  cx <- survestimand(survival::Surv(time, status) ~ age + sex, .fx_lung(),
                     method = "cox", warn_underpowered = FALSE)
  tab <- sest_tidy(cx)
  expect_true(all(tab$component == "covariate"))
  expect_true(all(tab$ratio_type == "HR"))
  expect_equal(tab$ratio, exp(tab$estimate))
})

test_that("tidy of a coefficient-free fit is an empty typed frame", {
  km <- survestimand(survival::Surv(time, status) ~ 1, .fx_lung(),
                     method = "km")
  tab <- sest_tidy(km)
  expect_identical(nrow(tab), 0L)
  expect_true("ratio_type" %in% names(tab))
})

test_that("print, summary and the base generics work", {
  cx <- survestimand(survival::Surv(time, status) ~ age + sex, .fx_lung(),
                     method = "cox", warn_underpowered = FALSE)
  expect_output(print(cx), "sest_fit")
  expect_output(print(cx), "power")
  tab <- summary(cx)
  expect_true(is.data.frame(tab))
  expect_type(coef(cx), "double")
  expect_true(is.matrix(vcov(cx)))
  ll <- logLik(cx)
  expect_s3_class(ll, "logLik")
  expect_identical(attr(ll, "df"), 2L)
  expect_true(is.finite(AIC(cx)))
  expect_type(predict(cx, type = "lp"), "double")
})

test_that("sest_curve returns survival, cumhaz and quantile types", {
  skip_if_not_installed("flexsurv")
  df <- .fx_lung()
  w <- survestimand(survival::Surv(time, status) ~ age, df, method = "weibull",
                    warn_underpowered = FALSE)
  s <- sest_curve(w, newdata = data.frame(age = 60), times = c(100, 300, 500))
  expect_true(all(c("time", "value", "profile") %in% names(s)))
  expect_true(all(s$value >= 0 & s$value <= 1))
  h <- sest_curve(w, newdata = data.frame(age = 60), times = c(100, 300),
                  type = "cumhaz")
  expect_true(all(h$value >= 0))
  q <- sest_curve(w, newdata = data.frame(age = 60), type = "quantile")
  expect_true(nrow(q) > 0L)
})

test_that("sest_curve for a survfit fit rejects the parametric-only types", {
  cx <- survestimand(survival::Surv(time, status) ~ age, .fx_lung(),
                     method = "cox",
                     warn_underpowered = FALSE)
  s <- sest_curve(cx, times = c(200, 400))
  expect_true(all(s$value >= 0 & s$value <= 1))
  expect_error(sest_curve(cx, type = "quantile"), "parametric")
})

test_that("Cox survival curves carry one column per covariate profile", {
  cx <- survestimand(survival::Surv(time, status) ~ age, .fx_lung(),
                     method = "cox",
                     warn_underpowered = FALSE)
  s <- sest_curve(cx, newdata = data.frame(age = c(50, 70)),
                  times = c(200, 400))
  expect_setequal(unique(s$profile), c(1L, 2L))
})

test_that("sest_curve labels each newdata row of a parametric fit as its own profile", {
  skip_if_not_installed("flexsurv")
  df <- .fx_lung()
  w <- survestimand(survival::Surv(time, status) ~ age, df, method = "weibull",
                    warn_underpowered = FALSE)
  nd <- data.frame(age = c(50, 70))
  s <- sest_curve(w, newdata = nd, times = c(100, 300))
  expect_equal(s$profile, c(1L, 1L, 2L, 2L))
  one <- sest_curve(w, newdata = nd[2L, , drop = FALSE], times = c(100, 300))
  expect_equal(s$value[s$profile == 2L], one$value)
})

test_that("sest_curve on a grouped Kaplan-Meier fit labels each group's curve", {
  v <- survival::veteran
  km <- survestimand(survival::Surv(time, status) ~ trt, v, method = "km")
  s <- sest_curve(km, times = c(30, 100))
  ref <- summary(survival::survfit(survival::Surv(time, status) ~ trt, v),
                 times = c(30, 100))
  expect_equal(s$profile, c(1L, 1L, 2L, 2L))
  expect_equal(s$group, c("trt=1", "trt=1", "trt=2", "trt=2"))
  expect_equal(s$value, ref$surv)
})

test_that("a registered parametric method on another backend is refused, not misread", {
  sest_register("exp_survreg_test", "parametric", "survival",
    fit = function(formula, data, ...) {
      raw <- survival::survreg(formula, data = data, dist = "exponential", ...)
      list(raw = raw, coef = stats::coef(raw), vcov = stats::vcov(raw),
           loglik = as.numeric(stats::logLik(raw)), n = nrow(data),
           n_events = NA_integer_, kind = "parametric", backend = "survival")
    })
  on.exit(rm("exp_survreg_test", envir = .sest_registry))
  fit <- survestimand(survival::Surv(time, status) ~ age, .fx_lung(),
                      method = "exp_survreg_test")
  expect_error(sest_curve(fit, times = 100), class = "sest_refusal_not_supported")
  expect_error(sest_rmst(fit, tau = 100), class = "sest_refusal_not_supported")
  expect_error(sest_score(fit, .fx_lung(), times = 100),
               class = "sest_refusal_not_supported")
  # No ratio type declared: no ratio is reported.
  expect_true(all(is.na(sest_tidy(fit)$ratio)))
  expect_error(sest_register("x", "parametrc", "survival", fit = identity),
               class = "sest_refusal_bad_argument")
  skip_if_not_installed("flexsurv")
  pr <- survestimand(survival::Surv(time, status) ~ age, .fx_lung(),
                     method = "spline", scale = "normal",
                     warn_underpowered = FALSE)
  td <- sest_tidy(pr)
  expect_identical(td$ratio_type[td$term == "age"], "probit")
  expect_true(all(is.na(td$ratio)))
})

test_that("sest_tidy names flexsurv baseline parameters on the scale they are reported", {
  skip_if_not_installed("flexsurv")
  w <- survestimand(survival::Surv(time, status) ~ age, .fx_lung(),
                    method = "weibull", warn_underpowered = FALSE)
  td <- sest_tidy(w)
  aux <- td[td$component == "auxiliary", ]
  expect_identical(aux$term, c("log(shape)", "log(scale)"))
  # Oracle: flexsurv's natural-scale estimates.
  expect_equal(exp(aux$estimate), unname(w@fit$res[c("shape", "scale"), "est"]))
  expect_identical(names(coef(w)), c("shape", "scale", "age"))
})

test_that("the gamma family, whose covariates act on the rate, reports no time ratio", {
  skip_if_not_installed("flexsurv")
  df <- .fx_lung()
  g <- survestimand(survival::Surv(time, status) ~ sex, df, method = "gamma",
                    warn_underpowered = FALSE)
  # Oracle: flexsurv puts gamma covariates on the rate, so exp(beta) is the
  # inverse of a time ratio.
  expect_identical(g@fit$dlist$location, "rate")
  td <- sest_tidy(g)
  expect_true(is.na(td$ratio_type[td$term == "sex"]))
  expect_true(is.na(td$ratio[td$term == "sex"]))
})
