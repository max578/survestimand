# Competing-risk contrasts. Oracles: survival's multi-state survfit (state
# probabilities and restricted mean time in state, with their errors),
# survival's multi-state coxph (per-row Aalen-Johansen predictions), and
# planted constant cause-specific hazards with closed-form incidence.

.fx_mg <- function() {
  d <- .fx_mgus()
  d[stats::complete.cases(d[, c("etime", "event", "sex", "age")]), ]
}

test_that("Aalen-Johansen values match survival's multi-state survfit", {
  d <- .fx_mg()
  r <- sest_cr_contrast(survival::Surv(etime, event) ~ sex, d, arm = "sex",
                        cause = "pcm", times = c(60, 120), tau = 240)
  sf <- survival::survfit(survival::Surv(etime, event) ~ sex, d)
  ss <- summary(sf, times = c(60, 120))
  cif <- r$arms[r$arms$estimand == "cif", ]
  expect_equal(cif$estimate, ss$pstate[, 2L], tolerance = 1e-10)
  expect_equal(cif$se, ss$std.err[, 2L], tolerance = 1e-10)
  tab <- summary(sf, rmean = 240)$table
  tl <- r$arms[r$arms$estimand == "time_lost", ]
  expect_equal(tl$estimate, unname(tab[c("sex=F, pcm", "sex=M, pcm"), "rmean"]),
               tolerance = 1e-8)
  expect_identical(r$cause, "pcm")
  expect_identical(r$adjustment, "unadjusted")
})

test_that("cause-specific Cox standardisation equals multi-state coxph predictions", {
  d <- .fx_mg()
  r <- sest_cr_contrast(survival::Surv(etime, event) ~ sex + age, d,
                        arm = "sex", cause = "pcm", times = c(60, 120),
                        tau = 240, method = "cause_specific_cox",
                        interval = "none", ties = "breslow")
  ms <- survival::coxph(survival::Surv(etime, event) ~ sex + age, d, id = id)
  for (s in c("F", "M")) {
    nd <- d
    nd$sex <- factor(s, levels = levels(d$sex))
    sm <- survival::survfit(ms, newdata = nd, stype = 1)   # product-integral
    p_pcm <- sm$pstate[, , match("pcm", sm$states)]     # times x rows
    cbar <- rowMeans(p_pcm)
    got <- r$arms[r$arms$arm == s, ]
    expect_equal(got$estimate[got$estimand == "cif"],
                 c(0, cbar)[findInterval(c(60, 120), sm$time) + 1L],
                 tolerance = 1e-6)
    k <- sm$time <= 240
    expect_equal(got$estimate[got$estimand == "time_lost"],
                 sum(diff(c(sm$time[k], 240)) * cbar[k]), tolerance = 1e-6)
  }
})

test_that("both methods recover planted closed-form incidence and time lost", {
  set.seed(31L)
  n <- 4000L
  arm <- rep(0:1, length.out = n)
  z <- rbinom(n, 1L, 0.5)
  h1 <- 0.05 * exp(-0.6 * arm + 0.5 * z)
  h2 <- 0.08 * exp(0.2 * arm)
  t1 <- stats::rexp(n, h1)
  t2 <- stats::rexp(n, h2)
  tt <- pmin(t1, t2)
  cens <- stats::runif(n, 6, 12)
  ev <- ifelse(tt > cens, 0L, ifelse(t1 < t2, 1L, 2L))
  d <- data.frame(time = pmin(tt, cens), arm = arm, z = z,
                  event = factor(ev, 0:2, c("censor", "rec", "death")))
  truth <- function(a, t, tau) {
    v <- vapply(0:1, function(zz) {
      a1 <- 0.05 * exp(-0.6 * a + 0.5 * zz)
      h <- a1 + 0.08 * exp(0.2 * a)
      c(cif = a1 / h * (1 - exp(-h * t)),
        lost = a1 / h * (tau - (1 - exp(-h * tau)) / h))
    }, numeric(2))
    rowMeans(v)
  }
  tr <- truth(1, 4, 6) - truth(0, 4, 6)
  aj <- sest_cr_contrast(survival::Surv(time, event) ~ arm, d, arm = "arm",
                         cause = "rec", times = 4, tau = 6)$contrasts
  cs <- sest_cr_contrast(survival::Surv(time, event) ~ arm + z, d,
                         arm = "arm", cause = "rec", times = 4, tau = 6,
                         method = "cause_specific_cox",
                         interval = "none")$contrasts
  for (r in list(aj, cs)) {
    expect_lt(abs(r$estimate[1L] - tr[["cif"]]), 3 * aj$se[1L])
    expect_lt(abs(r$estimate[2L] - tr[["lost"]]), 3 * aj$se[2L])
  }
})

test_that("the bootstrap runs for the Cox method and refusals are typed", {
  d <- .fx_mg()
  r <- sest_cr_contrast(survival::Surv(etime, event) ~ sex + age, d,
                        arm = "sex", cause = "pcm", tau = 240,
                        method = "cause_specific_cox", n_boot = 10L)
  expect_identical(r$n_boot, 10L)
  expect_true(all(is.finite(r$contrasts$se)))
  expect_error(sest_cr_contrast(survival::Surv(etime, event) ~ sex, d,
                                arm = "sex", cause = "nope", tau = 240),
               class = "sest_refusal")
  expect_error(sest_cr_contrast(survival::Surv(time, status) ~ trt,
                                survival::veteran, arm = "trt",
                                cause = "1", tau = 100),
               class = "sest_refusal_bad_response")
  expect_error(sest_cr_contrast(survival::Surv(etime, event) ~ sex + age, d,
                                arm = "sex", cause = "pcm", tau = 240,
                                method = "cause_specific_cox",
                                interval = "delta"),
               class = "sest_refusal")
  expect_output(print(r), "cause: pcm")
})

test_that("counting-process data and row arguments in ... are refused", {
  d <- .fx_mg()
  d$start <- 0
  expect_error(
    sest_cr_contrast(survival::Surv(start, etime, event) ~ sex, d,
                     arm = "sex", cause = "pcm", times = 60),
    class = "sest_refusal_bad_response")
  d$w <- 1
  for (a in list(list(weights = d$w), list(id = d$id), list(subset = d$age > 50))) {
    expect_error(
      do.call(sest_cr_contrast, c(list(
        survival::Surv(etime, event) ~ sex + age, d, arm = "sex",
        cause = "pcm", times = 60, method = "cause_specific_cox",
        interval = "none"), a)),
      class = "sest_refusal_not_supported")
  }
})

test_that("the Aalen-Johansen contrast refuses covariates it would ignore", {
  mg <- .fx_mgus()
  expect_error(sest_cr_contrast(survival::Surv(etime, event) ~ sex + age, mg,
                                arm = "sex", cause = "pcm", times = 120),
               class = "sest_refusal_not_supported")
})
