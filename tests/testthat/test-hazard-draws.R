# Piecewise-exponential splitting and draws. Oracles: survival::survSplit,
# the closed-form Poisson rate (events / exposure), closed-form exponential
# survival, RMST and competing-risk incidence, and stats::integrate over a
# piecewise hazard written independently here.

# Integrate f over [a, b], splitting at the knots where the hazard jumps.
.pint <- function(f, a, b, knots) {
  k <- sort(unique(c(a, knots[knots > a & knots < b], b)))
  sum(vapply(seq_len(length(k) - 1L), function(i) {
    stats::integrate(f, k[i], k[i + 1L], rel.tol = 1e-10)$value
  }, numeric(1)))
}

test_that("splitting matches survSplit and preserves exposure and events", {
  v <- survival::veteran
  sp <- sest_split(survival::Surv(time, status) ~ trt + karno, v,
                   cuts = c(30, 90, 180))
  ref <- survival::survSplit(data = v, cut = c(30, 90, 180), end = "time",
                             event = "status", start = "tstart", episode = "ep")
  expect_identical(nrow(sp), nrow(ref))
  expect_equal(sum(sp$exposure), sum(v$time), tolerance = 1e-12)
  expect_equal(sum(sp$event), sum(v$status))
  expect_equal(sort(sp$exposure), sort(as.numeric(ref$time - ref$tstart)),
               tolerance = 1e-12)
  expect_equal(as.numeric(table(sp$interval)), as.numeric(table(ref$ep)))
  expect_identical(levels(sp$interval), c("(0,30]", "(30,90]", "(90,180]",
                                          "(180,Inf]"))
})

test_that("a Poisson fit on the split data gives events over exposure", {
  v <- survival::veteran
  sp <- sest_split(survival::Surv(time, status) ~ 1, v, cuts = c(30, 90))
  g <- stats::glm(event ~ 0 + interval + offset(log_exposure),
                  family = stats::poisson(), data = sp)
  closed <- log(tapply(sp$event, sp$interval, sum) /
                  tapply(sp$exposure, sp$interval, sum))
  expect_equal(unname(stats::coef(g)), unname(as.numeric(closed)),
               tolerance = 1e-6)
})

test_that("one interval reproduces closed-form exponential survival and RMST", {
  d <- data.frame(arm = rep(0:1, each = 3), z = c(0, 1, 2, 0, 1, 2))
  dr <- matrix(c(log(0.1), -0.5, 0.3), nrow = 2L, ncol = 3L, byrow = TRUE,
               dimnames = list(NULL, c("interval(0,Inf]", "arm", "z")))
  r <- sest_from_hazard_draws(dr, cuts = numeric(0), ~ arm + z, d,
                              arm = "arm", times = c(2, 7), tau = 10)
  for (a in 0:1) {
    h <- 0.1 * exp(-0.5 * a + 0.3 * d$z)
    got <- r$arms[r$arms$arm == as.character(a), ]
    expect_equal(got$estimate[got$estimand == "survival"],
                 c(mean(exp(-h * 2)), mean(exp(-h * 7))), tolerance = 1e-12)
    expect_equal(got$estimate[got$estimand == "rmst"],
                 mean((1 - exp(-h * 10)) / h), tolerance = 1e-12)
  }
  expect_true(all(r$contrasts$se == 0))       # identical draws
})

test_that("several intervals agree with numerical integration", {
  d <- data.frame(arm = factor(c("a", "b", "a", "b")), age = c(-1, 0, 1, 2))
  cuts <- c(1, 3)
  dr <- matrix(c(log(0.2), log(0.05), log(0.4), -0.7, 0.25),
               nrow = 2L, ncol = 5L, byrow = TRUE,
               dimnames = list(NULL, c("i1", "i2", "i3", "armb", "age")))
  r <- sest_from_hazard_draws(dr, cuts, ~ arm + age, d, arm = "arm",
                              times = 2.5, tau = 5,
                              baseline = c("i1", "i2", "i3"))
  base <- c(0.2, 0.05, 0.4)
  surv_fun <- function(t, mult) {
    cum <- .pint(function(u) base[findInterval(u, c(0, cuts, Inf),
                                               left.open = TRUE)] * mult,
                 0, t, cuts)
    exp(-cum)
  }
  for (lev in c("a", "b")) {
    mult <- exp(-0.7 * (lev == "b") + 0.25 * d$age)
    s25 <- mean(vapply(mult, function(m) surv_fun(2.5, m), numeric(1)))
    rm <- mean(vapply(mult, function(m) {
      .pint(function(t) vapply(t, surv_fun, numeric(1), mult = m), 0, 5, cuts)
    }, numeric(1)))
    got <- r$arms[r$arms$arm == lev, ]
    expect_equal(got$estimate[got$estimand == "survival"], s25, tolerance = 1e-7)
    expect_equal(got$estimate[got$estimand == "rmst"], rm, tolerance = 1e-6)
  }
})

test_that("two cause-specific draw sets give closed-form incidence and time lost", {
  d <- data.frame(arm = c(0, 1))
  nm <- c("interval(0,Inf]", "arm")
  d1 <- matrix(c(log(0.05), -0.6), 2L, 2L, byrow = TRUE, dimnames = list(NULL, nm))
  d2 <- matrix(c(log(0.08), 0.2), 2L, 2L, byrow = TRUE, dimnames = list(NULL, nm))
  r <- sest_from_hazard_draws(d1, numeric(0), ~ arm, d, arm = "arm",
                              times = 4, tau = 6, draws_competing = d2)
  for (a in 0:1) {
    h1 <- 0.05 * exp(-0.6 * a)
    h <- h1 + 0.08 * exp(0.2 * a)
    got <- r$arms[r$arms$arm == as.character(a), ]
    expect_equal(got$estimate[got$estimand == "cif"],
                 h1 / h * (1 - exp(-h * 4)), tolerance = 1e-12)
    expect_equal(got$estimate[got$estimand == "time_lost"],
                 h1 / h * (6 - (1 - exp(-h * 6)) / h), tolerance = 1e-12)
  }
  # Across intervals the recursion agrees with numerical integration.
  d1b <- cbind(d1, i2 = log(0.02))
  colnames(d1b) <- c("i1", "arm", "i2")
  d2b <- cbind(d2, i2 = log(0.3))
  colnames(d2b) <- c("i1", "arm", "i2")
  r2 <- sest_from_hazard_draws(d1b, 2, ~ arm, d, arm = "arm", tau = 6,
                               times = 5, baseline = c("i1", "i2"),
                               draws_competing = d2b)
  h1f <- function(t) ifelse(t <= 2, 0.05, 0.02)
  h2f <- function(t) ifelse(t <= 2, 0.08, 0.3)
  s_f <- function(t) exp(-.pint(function(u) h1f(u) + h2f(u), 0, t, 2))
  cif_f <- function(t) .pint(function(u) vapply(u, function(x)
    s_f(x) * h1f(x), numeric(1)), 0, t, 2)
  got <- r2$arms[r2$arms$arm == "0", ]
  expect_equal(got$estimate[got$estimand == "cif"], cif_f(5), tolerance = 1e-7)
  expect_equal(got$estimate[got$estimand == "time_lost"],
               .pint(function(t) vapply(t, cif_f, numeric(1)), 0, 6, 2),
               tolerance = 1e-6)
})

test_that("draws from a Poisson fit recover a planted RMST difference", {
  set.seed(51L)
  n <- 3000L
  arm <- rep(0:1, length.out = n)
  t <- stats::rexp(n, 0.1 * exp(-0.5 * arm))
  cens <- stats::runif(n, 8, 15)
  d <- data.frame(time = pmin(t, cens), status = as.integer(t <= cens), arm = arm)
  sp <- sest_split(survival::Surv(time, status) ~ arm, d, cuts = c(2, 5))
  g <- stats::glm(event ~ 0 + interval + arm + offset(log_exposure),
                  family = stats::poisson(), data = sp)
  dr <- matrix(stats::rnorm(400 * 4), 400) %*% chol(stats::vcov(g))
  dr <- sweep(dr, 2L, stats::coef(g), `+`)
  colnames(dr) <- names(stats::coef(g))
  r <- sest_from_hazard_draws(dr, c(2, 5), ~ arm, d, arm = "arm", tau = 8)
  truth <- (1 - exp(-0.1 * exp(-0.5) * 8)) / (0.1 * exp(-0.5)) -
    (1 - exp(-0.1 * 8)) / 0.1
  expect_lt(abs(r$contrasts$estimate - truth), 3 * r$contrasts$se)
  expect_identical(r$interval, "posterior")
  expect_identical(dim(r$draws_contrasts), c(400L, 1L))
})

test_that("malformed draws are refused", {
  d <- data.frame(arm = c(0, 1))
  dr <- matrix(0, 2L, 2L, dimnames = list(NULL, c("interval(0,Inf]", "arm")))
  expect_error(sest_from_hazard_draws(dr, cuts = 1, ~ arm, d, arm = "arm",
                                      tau = 2), class = "sest_refusal")
  expect_error(sest_from_hazard_draws(dr[, 1, drop = FALSE], numeric(0),
                                      ~ arm, d, arm = "arm", tau = 2),
               class = "sest_refusal")
  expect_error(sest_split(survival::Surv(time, status) ~ trt,
                          survival::veteran, cuts = c(5, 2)),
               class = "sest_refusal")
})

test_that("sest_split numbers rows of data and refuses a time of zero", {
  v <- survival::veteran[1:6, ]
  v$karno[2L] <- NA
  sp <- sest_split(survival::Surv(time, status) ~ trt + karno, v, cuts = 50)
  expect_false(2L %in% sp$.id)
  expect_setequal(unique(sp$.id), c(1L, 3:6))
  expect_equal(sp$karno[sp$.id == 3L][1L], v$karno[3L])
  v$time[4L] <- 0
  v$karno[2L] <- 60
  expect_error(sest_split(survival::Surv(time, status) ~ trt, v, cuts = 50),
               class = "sest_refusal_bad_response")
  expect_error(sest_split(survival::Surv(time, status) ~ trt, "notdf",
                          cuts = 50), class = "sest_refusal_bad_argument")
})

test_that("hazard draws refuse unsorted cuts and an arm that is not a column", {
  v <- survival::veteran
  dr <- matrix(0, 2, 4, dimnames = list(NULL, c("interval(0,30]",
               "interval(30,90]", "interval(90,Inf]", "trt")))
  expect_error(sest_from_hazard_draws(dr, cuts = c(90, 30), ~ trt, v,
                                      arm = "trt", tau = 100),
               class = "sest_refusal_bad_argument")
  expect_error(sest_from_hazard_draws(dr, cuts = c(30, 90), ~ trt, v,
                                      arm = c("trt", "x"), tau = 100),
               class = "sest_refusal_bad_argument")
})
