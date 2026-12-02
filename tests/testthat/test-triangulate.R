# Cross-method triangulation.

test_that("methods that agree are not flagged", {
  skip_if_not_installed("flexsurv")
  tri <- survkit_triangulate(survival::Surv(time, status) ~ age + sex,
                             .fx_lung(), methods = c("weibull", "cox", "km"),
                             tau = 500, time_star = 300)
  expect_s3_class(tri, "survkit_triangulation")
  expect_setequal(tri$methods, c("weibull", "cox", "km"))
  # The three methods concur on the restricted mean of the lung data.
  expect_false(tri$flagged)
  expect_identical(tri$estimand, "marginal")
  expect_true(all(c("scale_se", "spread_se") %in% names(tri$disagreement)))
  expect_output(print(tri), "verdict")
})

test_that("triangulation compares standardised values (the 2026-10-29 diagnosis)", {
  skip_if_not_installed("flexsurv")
  # The diagnosis cohort and its hand-computed standardised RMSTs at
  # tau = 11.716 (diagnose_rmst_triangulation_2026-10-29.log, section 4):
  # Weibull 9.4088, Cox 9.4561, Kaplan-Meier 9.4736.
  set.seed(20261028L)
  n <- 400L
  trt <- rbinom(n, 1L, 0.5)
  age <- rnorm(n, 60, 10)
  t <- (-log(runif(n)) / (0.02 * exp(-0.5 * trt + 0.04 * (age - 60))))^(1 / 1.5)
  cc <- runif(n, 0, 15)
  d <- data.frame(time = pmin(t, cc), status = as.integer(t <= cc), trt = trt,
                  age = age)
  tri <- survkit_triangulate(survival::Surv(time, status) ~ trt + age, d)
  expect_equal(tri$tau, 11.716, tolerance = 1e-4)
  expect_equal(tri$rmst$rmst, c(9.4088, 9.4561, 9.4736), tolerance = 1e-4)
  expect_false(tri$flagged)
})

test_that("a conditional comparison drops Kaplan-Meier and says so", {
  skip_if_not_installed("flexsurv")
  nd <- data.frame(age = 60, sex = 1)
  expect_warning(
    tri <- survkit_triangulate(survival::Surv(time, status) ~ age + sex,
                               .fx_lung(), methods = c("weibull", "cox", "km"),
                               tau = 500, newdata = nd),
    "no conditional estimand")
  expect_setequal(tri$methods, c("weibull", "cox"))
  expect_identical(tri$estimand, "conditional")
  w <- survkit(survival::Surv(time, status) ~ age + sex, .fx_lung(),
               method = "weibull")
  ref <- summary(w@fit, newdata = nd, type = "rmst", t = 500, tidy = TRUE,
                 ci = FALSE)$est
  expect_equal(tri$rmst$rmst[tri$rmst$method == "weibull"], ref,
               tolerance = 1e-8)
  expect_error(survkit_triangulate(survival::Surv(time, status) ~ age,
                                   .fx_lung(), newdata = .fx_lung()[1:2, ]),
               class = "survkit_refusal")
})

test_that("a grossly misspecified family disagrees and is flagged", {
  skip_if_not_installed("flexsurv")
  # Strongly non-constant hazard: the exponential (constant hazard) mis-estimates
  # the restricted mean relative to the flexible spline.
  set.seed(1L)
  d <- data.frame(time = stats::rweibull(400, shape = 3, scale = 100),
                  status = 1L)
  tri <- survkit_triangulate(survival::Surv(time, status) ~ 1, d,
                             methods = c("exponential", "spline"), tau = 60)
  expect_true(tri$flagged)
})

test_that("triangulation drops a method whose backend is missing", {
  skip_if_not_installed("flexsurv")
  expect_warning(
    tri <- survkit_triangulate(survival::Surv(time, status) ~ age, .fx_lung(),
                               methods = c("cox", "km", "interval_censored"),
                               tau = 400),
    "dropped")
  expect_false("interval_censored" %in% tri$methods)
})

test_that("triangulation needs at least two methods that fit", {
  expect_error(
    survkit_triangulate(survival::Surv(time, status) ~ age, .fx_lung(),
                        methods = "cox", tau = 400),
    "at least two")
})
