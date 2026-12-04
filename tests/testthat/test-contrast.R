# Arm contrasts. Oracles: survival's own RMST and standard error per group
# (print(survfit, rmean =)), summary.survfit's Greenwood error, closed-form
# per-row curves built from the coefficients and survival::basehaz, and planted
# truths from an exponential model with a binary covariate.

# Exponential PH truth: rate lambda * exp(b * arm + g * z), z ~ Bernoulli(0.5).
.planted_exp <- function(n, seed, lambda = 0.1, b = -0.5, g = 0.8, cmax = 15) {
  set.seed(seed)
  arm <- rep(0:1, length.out = n)
  z <- rbinom(n, 1L, 0.5)
  t <- stats::rexp(n, lambda * exp(b * arm + g * z))
  cens <- stats::runif(n, 8, cmax)
  data.frame(time = pmin(t, cens), status = as.integer(t <= cens),
             arm = factor(arm), z = z)
}
.truth_exp <- function(a, t, tau, lambda = 0.1, b = -0.5, g = 0.8) {
  h <- lambda * exp(b * a + g * c(0, 1))
  c(survival = mean(exp(-h * t)), rmst = mean((1 - exp(-h * tau)) / h))
}

test_that("Kaplan-Meier contrasts match survival's RMST and Greenwood errors", {
  v <- survival::veteran
  km <- survestimand(survival::Surv(time, status) ~ trt, v, method = "km")
  r <- sest_contrast(km, v, arm = "trt", times = c(90, 180), tau = 365)
  sf <- survival::survfit(survival::Surv(time, status) ~ trt, v)
  tab <- summary(sf, rmean = 365)$table
  rm <- r$arms[r$arms$estimand == "rmst", ]
  expect_equal(rm$estimate, unname(tab[, "rmean"]), tolerance = 1e-10)
  expect_equal(rm$se, unname(tab[, "se(rmean)"]), tolerance = 1e-10)
  ss <- summary(sf, times = c(90, 180))
  sv <- r$arms[r$arms$estimand == "survival", ]
  expect_equal(sv$estimate, ss$surv, tolerance = 1e-12)
  expect_equal(sv$se, ss$std.err, tolerance = 1e-10)
  d <- r$contrasts[r$contrasts$estimand == "rmst", ]
  expect_equal(d$estimate, unname(tab[2, "rmean"] - tab[1, "rmean"]),
               tolerance = 1e-10)
  expect_equal(d$se, sqrt(sum(tab[, "se(rmean)"]^2)), tolerance = 1e-10)
  expect_identical(r$adjustment, "unadjusted")
})

test_that("standardised Cox curves equal the basehaz route", {
  v <- survival::veteran
  cx <- survestimand(survival::Surv(time, status) ~ trt + karno, v,
                     method = "cox")
  r <- sest_contrast(cx, v, arm = "trt", times = c(100, 200), tau = 300,
                     interval = "none")
  b <- stats::coef(cx@fit)
  bh <- survival::basehaz(cx@fit, centered = FALSE)
  h0 <- function(t) c(0, bh$hazard)[findInterval(t, bh$time) + 1L]
  sbar <- function(a, t) {
    mean(exp(-h0(t) * exp(b[["trt"]] * a + b[["karno"]] * v$karno)))
  }
  for (a in 1:2) {
    got <- r$arms[r$arms$arm == as.character(a), ]
    expect_equal(got$estimate[got$estimand == "survival"],
                 c(sbar(a, 100), sbar(a, 200)), tolerance = 1e-8)
    grid <- c(0, bh$time[bh$time <= 300], 300)
    s_left <- vapply(head(grid, -1L), function(t) sbar(a, t), numeric(1))
    expect_equal(got$estimate[got$estimand == "rmst"],
                 sum(diff(grid) * s_left), tolerance = 1e-8)
  }
})

test_that("standardised Weibull values equal the closed form from coefficients", {
  skip_if_not_installed("flexsurv")
  v <- survival::veteran
  w <- survestimand(survival::Surv(time, status) ~ trt + karno, v, method = "weibull")
  r <- sest_contrast(w, v, arm = "trt", times = 150, tau = 300,
                     interval = "none")
  cf <- w@fit$res[, "est"]
  surv_i <- function(t, a) {
    exp(-(t / (cf[["scale"]] * exp(cf[["trt"]] * a + cf[["karno"]] * v$karno)))^
          cf[["shape"]])
  }
  for (a in 1:2) {
    got <- r$arms[r$arms$arm == as.character(a), ]
    expect_equal(got$estimate[got$estimand == "survival"],
                 mean(surv_i(150, a)), tolerance = 1e-8)
    rm <- stats::integrate(function(t) vapply(t, function(u) mean(surv_i(u, a)),
                                              numeric(1)), 0, 300)$value
    expect_equal(got$estimate[got$estimand == "rmst"], rm, tolerance = 1e-5)
  }
})

test_that("standardised Cox and Weibull recover a planted marginal truth", {
  skip_if_not_installed("flexsurv")
  d <- .planted_exp(4000L, 21L)
  truth <- .truth_exp(1, 5, 8) - .truth_exp(0, 5, 8)
  km <- survestimand(survival::Surv(time, status) ~ arm, d, method = "km")
  ref <- sest_contrast(km, d, arm = "arm", times = 5, tau = 8)$contrasts
  for (m in c("cox", "exponential", "weibull")) {
    f <- survestimand(survival::Surv(time, status) ~ arm + z, d, method = m)
    r <- sest_contrast(f, d, arm = "arm", times = 5, tau = 8,
                       interval = "none")$contrasts
    # The KM standard error bounds the adjusted estimator's error.
    expect_lt(abs(r$estimate[1L] - truth[["survival"]]), 3 * ref$se[1L])
    expect_lt(abs(r$estimate[2L] - truth[["rmst"]]), 3 * ref$se[2L])
  }
})

test_that("a cure fit contrasts the cured fraction as the logistic model says", {
  skip_if_not_installed("flexsurvcure")
  set.seed(5L)
  n <- 3000L
  arm <- rep(0:1, length.out = n)
  age <- stats::rnorm(n)
  pi_i <- stats::plogis(-0.5 + 0.8 * arm + 0.3 * age)
  cured <- stats::runif(n) < pi_i
  t <- ifelse(cured, Inf, stats::rweibull(n, 1.5, 2))
  cens <- stats::runif(n, 6, 10)
  d <- data.frame(time = pmin(t, cens), status = as.integer(t <= cens),
                  arm = arm, age = age)
  cu <- survestimand(survival::Surv(time, status) ~ arm + age, d,
                     method = "cure")
  r <- sest_contrast(cu, d, arm = "arm", tau = 5, interval = "none")
  cf <- stats::coef(cu@fit)
  hand <- vapply(0:1, function(a) {
    mean(stats::plogis(cf[["theta"]] + cf[["arm"]] * a + cf[["age"]] * age))
  }, numeric(1))
  got <- r$arms[r$arms$estimand == "cured_fraction", ]
  expect_equal(got$estimate, hand, tolerance = 1e-6)
  truth <- mean(stats::plogis(-0.5 + 0.8 + 0.3 * age)) -
    mean(stats::plogis(-0.5 + 0.3 * age))
  dcf <- r$contrasts$estimate[r$contrasts$estimand == "cured_fraction"]
  expect_lt(abs(dcf - truth), 0.05)
})

test_that("the bootstrap is seeded, restores the RNG and brackets the estimate", {
  v <- survival::veteran
  cx <- survestimand(survival::Surv(time, status) ~ trt + karno, v,
                     method = "cox")
  set.seed(99L)
  before <- stats::runif(1L)
  set.seed(99L)
  r1 <- sest_contrast(cx, v, arm = "trt", tau = 300, n_boot = 25L, seed = 3L)
  after <- stats::runif(1L)
  expect_identical(before, after)
  r2 <- sest_contrast(cx, v, arm = "trt", tau = 300, n_boot = 25L, seed = 3L)
  expect_identical(r1$contrasts, r2$contrasts)
  expect_identical(r1$n_boot, 25L)
  expect_identical(r1$n_boot_failed, 0L)
  expect_true(all(r1$contrasts$conf_low <= r1$contrasts$conf_high))
  expect_true(all(r1$contrasts$se > 0))
  expect_output(print(r1), "contrasts against the reference arm")
})

test_that("contrasts refuse what they cannot answer", {
  v <- survival::veteran
  cx <- survestimand(survival::Surv(time, status) ~ karno, v, method = "cox")
  expect_error(sest_contrast(cx, v, arm = "trt", tau = 300),
               class = "sest_refusal_arm_not_in_model")
  cx2 <- survestimand(survival::Surv(time, status) ~ trt + karno, v,
                      method = "cox")
  expect_error(sest_contrast(cx2, v, arm = "trt", tau = 5000),
               class = "sest_refusal_horizon_beyond_data")
  expect_error(sest_contrast(cx2, v, arm = "trt", tau = 300,
                             interval = "delta"),
               class = "sest_refusal")
  expect_error(sest_contrast(cx2, v, arm = "trt"), class = "sest_refusal")
  st <- survestimand(survival::Surv(time, status) ~ trt +
                       survival::strata(celltype),
                     v, method = "cox")
  expect_error(sest_contrast(st, v, arm = "trt", tau = 300),
               class = "sest_refusal")
})

test_that("a contrast on data other than the fitting data is refused", {
  v <- survival::veteran
  km <- survestimand(survival::Surv(time, status) ~ trt, v, method = "km")
  cx <- survestimand(survival::Surv(time, status) ~ trt + karno, v,
                     method = "cox")
  expect_error(sest_contrast(km, v[1:85, ], arm = "trt", tau = 90),
               class = "sest_refusal_different_data")
  expect_error(sest_contrast(cx, v[1:85, ], arm = "trt", tau = 90,
                             interval = "none"),
               class = "sest_refusal_different_data")
  # Same rows, different events.
  v2 <- v
  v2$status[1:5] <- 0
  expect_error(sest_contrast(cx, v2, arm = "trt", tau = 90, interval = "none"),
               class = "sest_refusal_different_data")
  # The fitting data with extra incomplete rows passes.
  v3 <- rbind(v, transform(v[1:3, ], karno = NA))
  expect_s3_class(sest_contrast(cx, v3, arm = "trt", tau = 90,
                                interval = "none"), "sest_contrast")
})

test_that("a numeric arm takes its reference as a number or a string", {
  v <- survival::veteran
  cx <- survestimand(survival::Surv(time, status) ~ trt + karno, v,
                     method = "cox")
  a <- sest_contrast(cx, v, arm = "trt", tau = 180, reference = 2,
                     interval = "none")
  b <- sest_contrast(cx, v, arm = "trt", tau = 180, reference = "2",
                     interval = "none")
  expect_equal(a$contrasts, b$contrasts)
  expect_identical(a$contrasts$reference, "2")
  # Oracle: minus the contrast against reference 1.
  c1 <- sest_contrast(cx, v, arm = "trt", tau = 180, interval = "none")
  expect_equal(a$contrasts$estimate, -c1$contrasts$estimate)
})

test_that("n_boot must be a whole number", {
  v <- survival::veteran
  km <- survestimand(survival::Surv(time, status) ~ trt, v, method = "km")
  expect_error(sest_contrast(km, v, arm = "trt", tau = 90,
                             interval = "bootstrap", n_boot = 2.5),
               class = "sest_refusal_bad_argument")
})
