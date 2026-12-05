# Illness-death state occupation. Oracles: survival's own multi-state fit built
# with tmerge() as in its vignette (mgus2), the empirical state shares of an
# uncensored sample, and the planted truth of sest_simulate() on a large
# sample.

.occ_mgus <- function() {
  mg <- survival::mgus2
  mg[stats::complete.cases(mg[, c("ptime", "pstat", "futime", "death",
                                  "sex", "age")]), ]
}

test_that("Aalen-Johansen occupation matches survival's tmerge() layout", {
  mg <- .occ_mgus()
  oc <- sest_occupation(~ sex, mg, arm = "sex", illness = c("ptime", "pstat"),
                        death = c("futime", "death"), times = c(60, 120),
                        tau = 240)
  ref_d <- survival::tmerge(mg[, c("id", "sex")], mg, id = id,
                            death = event(futime, death),
                            pcm = event(ptime, pstat))
  ref_d$event <- factor(pmax(ref_d$pcm, 2 * ref_d$death), 0:2,
                        c("censor", "pcm", "death"))
  ref <- survival::survfit(survival::Surv(tstart, tstop, event) ~ sex,
                           data = ref_d, id = id)
  rp <- summary(ref, times = c(60, 120))
  a <- oc$arms[oc$arms$estimand == "occupation", ]
  for (k in 1:3) {
    st <- c("event_free", "illness", "death")[k]
    got <- a$estimate[a$state == st]
    expect_equal(got, unname(rp$pstate[, k]), tolerance = 1e-10)
    expect_equal(a$se[a$state == st], unname(rp$std.err[, k]), tolerance = 1e-10)
  }
  rt <- summary(ref, rmean = 240)$table
  b <- oc$arms[oc$arms$estimand == "time_in_state", ]
  expect_equal(b$estimate, unname(rt[c(1, 3, 5, 2, 4, 6), "rmean"]),
               tolerance = 1e-10)
  expect_identical(oc$n_same_time, 9L)
  expect_identical(oc$n_truncated, 0L)
  # The three probabilities sum to one, the times to tau, the contrasts to 0.
  s <- tapply(a$estimate, a[, c("arm", "time")], sum)
  expect_equal(as.vector(s), rep(1, 4), tolerance = 1e-10)
  expect_equal(as.vector(tapply(b$estimate, b$arm, sum)), rep(240, 2),
               tolerance = 1e-8)
  cc <- oc$contrasts
  sums <- tapply(cc$estimate, paste(cc$estimand, cc$time), sum)
  expect_equal(as.vector(sums), rep(0, 3), tolerance = 1e-8)
})

test_that("without censoring the estimates are the empirical state shares", {
  d <- .sest_with_seed(1L, {
    n <- 1500L
    arm <- factor(sample(c("a", "b"), n, TRUE))
    tr <- stats::rexp(n, ifelse(arm == "a", 0.3, 0.15))
    td0 <- stats::rexp(n, 0.1)
    td1 <- tr + stats::rexp(n, 0.5)
    rec <- tr < td0
    data.frame(arm = arm, ti = ifelse(rec, tr, td0), si = as.integer(rec),
               td = ifelse(rec, td1, td0), sd = 1L)
  })
  oc <- sest_occupation(~ arm, d, arm = "arm", illness = c("ti", "si"),
                        death = c("td", "sd"), times = 2, tau = 3)
  for (l in c("a", "b")) {
    i <- d$arm == l
    ef <- ifelse(d$si[i] == 1, d$ti[i], d$td[i])
    emp_p <- c(mean(ef > 2), mean(ef <= 2 & d$td[i] > 2), mean(d$td[i] <= 2))
    emp_t <- c(mean(pmin(ef, 3)), mean(pmin(d$td[i], 3) - pmin(ef, 3)),
               mean(3 - pmin(d$td[i], 3)))
    a <- oc$arms[oc$arms$arm == l, ]
    expect_equal(a$estimate[a$estimand == "occupation"], emp_p,
                 tolerance = 1e-10)
    expect_equal(a$estimate[a$estimand == "time_in_state"], emp_t,
                 tolerance = 1e-10)
  }
})

test_that("both methods recover the planted illness-death truth", {
  rates <- list(recurrence = c(0.25, 0.1), death = c(0.02, 0.03),
                death_after = c(0.5, 0.4))
  d <- .sest_with_seed(7L, data.frame(
    arm = factor(rep(c("obs", "trt"), 2500L)),
    node4 = stats::rbinom(5000L, 1L, 0.3)))
  sim <- sest_simulate(d, "arm", cuts = 2, rates = rates,
    arm_effects = list(recurrence = c(trt = -0.5), death_after = c(trt = 0.2)),
    covariate_effects = list(recurrence = c(node4 = 0.7)),
    censor_time = .sest_with_seed(8L, stats::runif(5000L, 6, 9)),
    times = 5, tau = 5, seed = 3L, n_mc = 2e5)
  sd <- sim$data
  sd$ill_time <- sd$efs_time
  sd$ill_status <- as.integer(sd$efs_event == "recurrence")
  tr <- sim$truth[!is.na(sim$truth$reference), ]
  truth <- function(e) tr$exact[tr$estimand == e]
  want_p <- c(truth("efs_survival"), truth("os_survival") - truth("efs_survival"),
              -truth("os_survival"))
  want_t <- c(truth("efs_rmst"), truth("os_rmst") - truth("efs_rmst"),
              -truth("os_rmst"))
  for (m in c("aalen_johansen", "pseudo")) {
    oc <- sest_occupation(~ arm + node4, sd, arm = "arm",
                          illness = c("ill_time", "ill_status"),
                          death = c("os_time", "os_status"), times = 5,
                          tau = 5, method = m)
    cp <- oc$contrasts[oc$contrasts$estimand == "occupation", ]
    ct <- oc$contrasts[oc$contrasts$estimand == "time_in_state", ]
    expect_true(all(abs(cp$estimate - want_p) < 3.5 * cp$se), label = m)
    expect_true(all(abs(ct$estimate - want_t) < 3.5 * ct$se), label = m)
  }
})

test_that("the pseudo method with the arm alone is close to Aalen-Johansen", {
  mg <- .occ_mgus()
  args <- list(~ sex, mg, arm = "sex", illness = c("ptime", "pstat"),
               death = c("futime", "death"), times = 120, tau = 240)
  aj <- do.call(sest_occupation, args)$contrasts
  ps <- do.call(sest_occupation, c(args, method = "pseudo"))$contrasts
  expect_equal(ps$estimate, aj$estimate, tolerance = 0.05)
  expect_identical(ps$state, aj$state)
})

test_that("occupation counts ties and truncations and refuses bad input", {
  d <- data.frame(arm = c("a", "a", "b", "b", "a", "b"),
                  ti = c(2, 3, 1, 4, 5, 2), si = c(1, 0, 1, 1, 0, 1),
                  td = c(2, 6, 3, 6, 5, 7), sd = c(1, 1, 0, 0, 1, 1))
  oc <- sest_occupation(~ arm, d, arm = "arm", illness = c("ti", "si"),
                        death = c("td", "sd"), tau = 3)
  expect_identical(oc$n_same_time, 1L)
  expect_identical(oc$n_truncated, 1L)
  bad <- d
  bad$ti[1] <- 9
  expect_error(sest_occupation(~ arm, bad, arm = "arm", illness = c("ti", "si"),
                               death = c("td", "sd"), tau = 3),
               class = "sest_refusal_bad_response")
  expect_error(sest_occupation(survival::Surv(td, sd) ~ arm, d, arm = "arm",
                               illness = c("ti", "si"), death = c("td", "sd"),
                               tau = 3),
               class = "sest_refusal_bad_argument")
  expect_error(sest_occupation(~ arm, d, arm = "arm", illness = "ti",
                               death = c("td", "sd"), tau = 3),
               class = "sest_refusal_bad_argument")
  expect_error(sest_occupation(~ arm, d, arm = "arm", illness = c("ti", "si"),
                               death = c("td", "sd"), tau = 30),
               class = "sest_refusal_horizon_beyond_data")
  expect_error(sest_occupation(~ arm, d, arm = "arm", illness = c("ti", "si"),
                               death = c("td", "sd")),
               class = "sest_refusal_bad_argument")
})
