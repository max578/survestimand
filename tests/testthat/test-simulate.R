# Illness-death simulation. Oracles: the two truth routes against each other
# (exact integration and Monte Carlo), closed forms for special cases, a
# numerical convolution for the equal-rate branch, and survestimand's own
# estimators on a large planted sample (checked against the planted truth,
# not against themselves).

.sim_rates <- list(recurrence = c(0.25, 0.15, 0.03), death = c(0.01, 0.02, 0.03),
                   death_after = c(0.5, 0.4, 0.3))

test_that("exact and Monte Carlo truths agree with fading and a modifier", {
  set.seed(3L)
  d <- data.frame(arm = factor(sample(c("obs", "lev", "lev5fu"), 400, TRUE),
                               levels = c("obs", "lev", "lev5fu")),
                  age = stats::rnorm(400, 60, 12), node4 = rbinom(400, 1, 0.27))
  sim <- sest_simulate(d, "arm", cuts = c(1, 3), rates = .sim_rates,
    arm_effects = list(recurrence = c(lev = -0.05, lev5fu = -0.5),
                       death_after = c(lev5fu = -0.1)),
    covariate_effects = list(recurrence = c(node4 = 0.8), death = c(age = 0.05)),
    arm_modifiers = list(recurrence = c(age = 0.01)), fade_time = 2,
    fade_factor = 0.3, censor_time = 8, times = c(2, 5), tau = 5,
    seed = 11L, n_mc = 2e5)
  expect_s3_class(sim, "sest_simulation")
  expect_lt(max(abs(sim$truth$z)), 4)
  expect_setequal(unique(sim$truth$estimand),
                  c("os_survival", "os_rmst", "rec_cif", "rec_time_lost",
                    "efs_survival", "efs_rmst"))
  expect_identical(nrow(sim$truth), 3L * 9L + 2L * 9L)
  expect_true(all(c("efs_time", "efs_event", "os_time", "os_status") %in%
                    names(sim$data)))
  expect_true(all(sim$data$os_time <= 8 & sim$data$efs_time <= sim$data$os_time))
  expect_output(print(sim), "sest_simulation")
})

test_that("special cases match closed forms", {
  d <- data.frame(arm = c("a", "b"))
  # Death hazard the same before and after recurrence: OS is exponential.
  sim <- sest_simulate(d, "arm", rates = list(recurrence = 0.3, death = 0.1,
                                              death_after = 0.1),
                       arm_effects = list(recurrence = c(b = -0.7)),
                       censor_time = 10, times = 3, tau = 4, n_mc = 1e4)
  tr <- sim$truth[is.na(sim$truth$reference), ]
  expect_equal(tr$exact[tr$estimand == "os_survival"], rep(exp(-0.3), 2),
               tolerance = 1e-12)
  expect_equal(tr$exact[tr$estimand == "os_rmst"], rep((1 - exp(-0.4)) / 0.1, 2),
               tolerance = 1e-12)
  a1 <- c(0.3, 0.3 * exp(-0.7))
  h <- a1 + 0.1
  expect_equal(tr$exact[tr$estimand == "rec_cif"], a1 / h * (1 - exp(-h * 3)),
               tolerance = 1e-12)
  expect_equal(tr$exact[tr$estimand == "rec_time_lost"],
               a1 / h * (4 - (1 - exp(-h * 4)) / h), tolerance = 1e-12)
  # Event-free survival is exponential with rate recurrence + death.
  expect_equal(tr$exact[tr$estimand == "efs_survival"], exp(-h * 3),
               tolerance = 1e-12)
  expect_equal(tr$exact[tr$estimand == "efs_rmst"], (1 - exp(-h * 4)) / h,
               tolerance = 1e-12)
})

test_that("the equal-rate branch matches a numerical convolution", {
  # death_after = recurrence + death puts P01 on its limiting branch.
  d <- data.frame(arm = c("a", "b"))
  sim <- sest_simulate(d, "arm", rates = list(recurrence = 0.2, death = 0.1,
                                              death_after = 0.3),
                       censor_time = 10, times = 2.5, tau = 4, n_mc = 1e4)
  p01 <- function(t) stats::integrate(function(s) exp(-0.3 * s) * 0.2 *
                                        exp(-0.3 * (t - s)), 0, t)$value
  os <- function(t) exp(-0.3 * t) + p01(t)
  tr <- sim$truth[sim$truth$arm == "a", ]
  expect_equal(tr$exact[tr$estimand == "os_survival"], os(2.5), tolerance = 1e-8)
  expect_equal(tr$exact[tr$estimand == "os_rmst"],
               stats::integrate(function(t) vapply(t, os, numeric(1)), 0, 4)$value,
               tolerance = 1e-8)
})

test_that("survestimand's estimators recover the planted truth (large n)", {
  set.seed(8L)
  n <- 6000L
  d <- data.frame(arm = factor(rep(c("obs", "trt"), length.out = n)),
                  age = stats::rnorm(n, 60, 10))
  sim <- sest_simulate(d, "arm", cuts = 2, rates = lapply(.sim_rates, `[`, 1:2),
    arm_effects = list(recurrence = c(trt = -0.5)),
    covariate_effects = list(death = c(age = 0.04)), fade_time = 3,
    censor_time = stats::runif(n, 6, 9), times = 5, tau = 5, seed = 2L,
    n_mc = 2e5)
  sd <- sim$data
  tr <- sim$truth[!is.na(sim$truth$reference), ]
  km <- survestimand(survival::Surv(os_time, os_status) ~ arm, sd,
                     method = "km")
  ct <- sest_contrast(km, sd, arm = "arm", times = 5, tau = 5)$contrasts
  expect_lt(abs(ct$estimate[1L] - tr$exact[tr$estimand == "os_survival"]),
            3 * ct$se[1L])
  expect_lt(abs(ct$estimate[2L] - tr$exact[tr$estimand == "os_rmst"]),
            3 * ct$se[2L])
  cr <- sest_cr_contrast(survival::Surv(efs_time, efs_event) ~ arm, sd,
                         arm = "arm", cause = "recurrence", times = 5,
                         tau = 5)$contrasts
  expect_lt(abs(cr$estimate[1L] - tr$exact[tr$estimand == "rec_cif"]),
            3 * cr$se[1L])
  expect_lt(abs(cr$estimate[2L] - tr$exact[tr$estimand == "rec_time_lost"]),
            3 * cr$se[2L])
})

test_that("the seed reproduces the data and the RNG is restored", {
  d <- data.frame(arm = rep(c("a", "b"), 50))
  args <- list(d, "arm", rates = list(recurrence = 0.2, death = 0.05,
                                      death_after = 0.4),
               censor_time = 5, times = 3, tau = 4, seed = 5L, n_mc = 1e4)
  set.seed(1L)
  s1 <- do.call(sest_simulate, args)
  x1 <- stats::runif(1L)
  set.seed(1L)
  s2 <- do.call(sest_simulate, args)
  x2 <- stats::runif(1L)
  expect_identical(s1$data, s2$data)
  expect_identical(x1, x2)
  expect_error(do.call(sest_simulate,
                       utils::modifyList(args, list(rates = list(recurrence = -1)))),
               class = "sest_refusal")
  expect_error(do.call(sest_simulate, utils::modifyList(
    args, list(arm_effects = list(recurrence = c(zz = 1))))),
    class = "sest_refusal")
})

test_that("a reference arm not in the data and non-positive times are refused", {
  d <- data.frame(arm = factor(rep(c("ctl", "trt"), 20)))
  args <- list(data = d, arm = "arm", rates = list(recurrence = 0.1,
               death = 0.05, death_after = 0.2), censor_time = 5,
               times = 2, tau = 4, n_mc = 1000L)
  expect_error(do.call(sest_simulate, modifyList(args, list(reference = "placebo"))),
               class = "sest_refusal_bad_argument")
  expect_error(do.call(sest_simulate, modifyList(args, list(times = -1))),
               class = "sest_refusal_bad_argument")
  expect_error(do.call(sest_simulate, modifyList(args, list(times = c(1, Inf)))),
               class = "sest_refusal_bad_argument")
})
