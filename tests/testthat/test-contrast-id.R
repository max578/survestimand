# Contrasts on fits with `id`: the bootstrap resamples subjects, not rows, and a
# (start, stop] response is refused. The reference for the bootstrap is the same
# subjects with one row each: duplicating every subject adds no information, so
# the standard error must not shrink (a row bootstrap shrinks it by about
# 1 / sqrt(2)).

.fx_sim_subjects <- function() {
  base <- .sest_with_seed(3L, data.frame(
    arm = factor(rep(c("ctl", "trt"), 150)), age = stats::rnorm(300, 60, 10)))
  sim <- sest_simulate(base, "arm", cuts = 2,
    rates = list(recurrence = c(0.15, 0.05), death = c(0.06, 0.08),
                 death_after = c(0.4, 0.3)),
    arm_effects = list(death = c(trt = -0.5)),
    censor_time = 8, times = 3, tau = 5, seed = 1L, n_mc = 1e4)
  d <- sim$data
  d$pid <- seq_len(nrow(d))
  list(d = d, d2 = d[rep(seq_len(nrow(d)), each = 2L), ])
}

.boot_se <- function(fit, data) {
  sest_contrast(fit, data, arm = "arm", tau = 5, interval = "bootstrap",
                n_boot = 400L)$contrasts$se
}

test_that("a Kaplan-Meier bootstrap with id resamples subjects", {
  s <- .fx_sim_subjects()
  one <- survestimand(survival::Surv(os_time, os_status) ~ arm, s$d,
                      method = "km")
  two <- survestimand(survival::Surv(os_time, os_status) ~ arm, s$d2,
                      method = "km",
                      id = pid)
  ratio <- .boot_se(two, s$d2) / .boot_se(one, s$d)
  expect_gt(ratio, 0.85)
  expect_lt(ratio, 1.15)
})

test_that("a standardised Cox bootstrap with id resamples subjects", {
  # 800 standardised Cox refits take about 22 s.
  skip_on_cran()
  s <- .fx_sim_subjects()
  one <- survestimand(survival::Surv(os_time, os_status) ~ arm + age, s$d,
                      method = "cox")
  two <- survestimand(survival::Surv(os_time, os_status) ~ arm + age, s$d2,
                      method = "cox", id = pid)
  ratio <- .boot_se(two, s$d2) / .boot_se(one, s$d)
  expect_gt(ratio, 0.85)
  expect_lt(ratio, 1.15)
})

test_that("an id given as a vector is resampled the same way", {
  s <- .fx_sim_subjects()
  by_name <- survestimand(survival::Surv(os_time, os_status) ~ arm, s$d2,
                          method = "km", id = pid)
  by_vec <- survestimand(survival::Surv(os_time, os_status) ~ arm, s$d2,
                         method = "km", id = s$d2$pid)
  expect_identical(.boot_se(by_vec, s$d2), .boot_se(by_name, s$d2))
})

test_that("an arm that varies within id resamples whole ids across arms", {
  # rats: three rats per litter, one treated.
  r <- survival::rats
  fit <- survestimand(survival::Surv(time, status) ~ rx, r, method = "km",
                      id = litter)
  res <- sest_contrast(fit, r, arm = "rx", tau = 100,
                       interval = "bootstrap", n_boot = 50L)
  expect_true(is.finite(res$contrasts$se))
})

test_that("a (start, stop] response is refused", {
  fit <- survestimand(survival::Surv(start, stop, event) ~ transplant + age,
                      survival::heart, method = "cox")
  expect_error(
    sest_contrast(fit, survival::heart, arm = "transplant", tau = 100,
                  n_boot = 10L),
    class = "sest_refusal_not_supported")
})
