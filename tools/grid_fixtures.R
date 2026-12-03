# tools/grid_fixtures.R: the data fixtures of the execution grid.
#
# One corpus, two readers. `tools/execution_grid.R` runs every grid cell on
# these fixtures, and `tools/validation_scenarios.R` asserts the metamorphic
# invariances of the scenario registry on the same ones. Every builder is
# deterministic: public data from survival, or a simulation under a literal
# seed that restores the caller's random-number state.
#
# Sourced, never run: it defines `grid_fixture()` and `grid_edge()` and has no
# side effects. It needs survival and nothing else.

# Evaluate `code` after set.seed(seed), restoring the caller's RNG state.
.fx_with_seed <- function(seed, code) {
  genv <- globalenv()
  had <- exists(".Random.seed", envir = genv, inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = genv, inherits = FALSE)
  on.exit(if (had) assign(".Random.seed", old, envir = genv) else
    rm(".Random.seed", envir = genv))
  set.seed(seed)
  code
}

# ---------------------------------------------------------------
# Public data
# ---------------------------------------------------------------

# Right-censored, two arms: the Veterans' Administration lung cancer trial.
# `arm` is a factor (standard, test); `karno` and `age` are covariates.
.fx_veteran <- function() {
  d <- survival::veteran
  d$arm <- factor(d$trt, levels = c(1, 2), labels = c("standard", "test"))
  d[, c("time", "status", "arm", "karno", "age", "celltype")]
}

# Competing risks: plasma-cell malignancy and death in `mgus2`. `event` is a
# factor whose first level is censoring; `arm` is sex.
.fx_mgus <- function() {
  d <- survival::mgus2
  d$etime <- with(d, ifelse(pstat == 1, ptime, futime))
  d$event <- factor(
    ifelse(d$pstat == 1, "pcm", ifelse(d$death == 1, "death", "censor")),
    levels = c("censor", "pcm", "death"))
  d$arm <- d$sex
  d <- d[, c("etime", "event", "arm", "age", "mspike")]
  d[stats::complete.cases(d), ]
}

# Recurrent events as a counting process: `bladder2`, arm `rx`.
.fx_bladder <- function() {
  d <- survival::bladder2
  d$arm <- factor(d$rx, levels = c(1, 2), labels = c("placebo", "thiotepa"))
  d[, c("id", "start", "stop", "event", "arm", "number", "size")]
}

# ---------------------------------------------------------------
# Simulated data with known rates
# ---------------------------------------------------------------

# Two-arm exponential trial. Arm "a" has hazard `rate`, arm "b" has hazard
# `rate * hr`; `x` is a standard-normal covariate with log hazard ratio
# `beta_x`. Follow-up is cut at `follow`, and an independent exponential
# censoring time with hazard `censor_rate` applies when it is positive.
# `p_b` is the share allocated to arm "b".
.fx_exp_arms <- function(n = 200L, rate = 0.1, hr = 0.7, beta_x = 0,
                         follow = 10, censor_rate = 0, p_b = 0.5,
                         seed = 20261203L) {
  .fx_with_seed(seed, {
    n_b <- round(n * p_b)
    arm <- factor(rep(c("a", "b"), c(n - n_b, n_b)), levels = c("a", "b"))
    x <- stats::rnorm(n)
    haz <- rate * ifelse(arm == "b", hr, 1) * exp(beta_x * x)
    t_event <- stats::rexp(n, haz)
    t_cens <- if (censor_rate > 0) stats::rexp(n, censor_rate) else rep(Inf, n)
    t_obs <- pmin(t_event, t_cens, follow)
    data.frame(time = t_obs, status = as.integer(t_event <= pmin(t_cens, follow)),
               arm = arm, x = x)
  })
}

# Illness-death trial with constant transition hazards: healthy to ill
# (`rate_ill`), healthy to dead (`rate_die`) and ill to dead (`rate_die_ill`).
# Arm "b" multiplies the healthy-to-ill hazard by `hr_ill`. Returns one row
# per subject with the time and indicator of illness and of death, cut at
# `follow`, and the first-event coding (`etime`, `event`) for competing risks.
.fx_illness_death <- function(n = 400L, rate_ill = 0.15, rate_die = 0.05,
                              rate_die_ill = 0.25, hr_ill = 0.6, follow = 8,
                              seed = 20261204L) {
  .fx_with_seed(seed, {
    arm <- factor(rep(c("a", "b"), length.out = n), levels = c("a", "b"))
    r_ill <- rate_ill * ifelse(arm == "b", hr_ill, 1)
    t_ill <- stats::rexp(n, r_ill)
    t_die0 <- stats::rexp(n, rate_die)
    ill <- t_ill < t_die0
    t_death <- ifelse(ill, t_ill + stats::rexp(n, rate_die_ill), t_die0)
    x <- stats::rnorm(n)
    ill_obs <- ill & t_ill <= follow
    data.frame(
      id = seq_len(n), arm = arm, x = x,
      ill_time = pmin(ifelse(ill, t_ill, t_death), follow),
      ill_status = as.integer(ill_obs),
      death_time = pmin(t_death, follow),
      death_status = as.integer(t_death <= follow),
      etime = pmin(t_ill, t_die0, follow),
      event = factor(
        ifelse(pmin(t_ill, t_die0) > follow, "censor",
               ifelse(ill, "ill", "death")),
        levels = c("censor", "ill", "death")))
  })
}

# Mixture cure: a cured fraction that rises with arm "b", Weibull latency,
# uniform censoring on (0, 8).
.fx_cure <- function(n = 400L, seed = 20261205L) {
  .fx_with_seed(seed, {
    arm <- factor(rep(c("a", "b"), length.out = n), levels = c("a", "b"))
    x <- stats::rnorm(n)
    cured <- stats::runif(n) < stats::plogis(-0.5 + (arm == "b"))
    t_event <- ifelse(cured, Inf, stats::rweibull(n, 1.5, 2))
    t_cens <- stats::runif(n, 0, 8)
    data.frame(time = pmin(t_event, t_cens),
               status = as.integer(t_event <= t_cens), arm = arm, x = x)
  })
}

# Shared frailty: 40 clusters of 10 with a log-normal frailty of standard
# deviation 0.7, exponential event times, follow-up cut at 10.
.fx_frailty <- function(n_cluster = 40L, size = 10L, seed = 20261206L) {
  .fx_with_seed(seed, {
    n <- n_cluster * size
    cluster <- rep(seq_len(n_cluster), each = size)
    b <- stats::rnorm(n_cluster, 0, 0.7)[cluster]
    arm <- factor(rep(c("a", "b"), length.out = n), levels = c("a", "b"))
    t_event <- stats::rexp(n, 0.1 * exp(b - 0.4 * (arm == "b")))
    data.frame(time = pmin(t_event, 10), status = as.integer(t_event <= 10),
               arm = arm, cluster = cluster)
  })
}

# Interval-censored: exponential event times seen only between inspections
# one unit apart; an event after the last inspection at 12 is right-censored
# (`right = Inf`).
.fx_interval <- function(n = 300L, seed = 20261207L) {
  .fx_with_seed(seed, {
    arm <- factor(rep(c("a", "b"), length.out = n), levels = c("a", "b"))
    t_event <- stats::rexp(n, 0.15 * exp(-0.5 * (arm == "b")))
    left <- pmin(floor(t_event), 12)
    right <- ifelse(t_event > 12, Inf, left + 1)
    data.frame(left = left, right = right, arm = arm)
  })
}

# ---------------------------------------------------------------
# Access
# ---------------------------------------------------------------

# Names of the fixtures, in the order the grid reports them.
grid_fixture_names <- function() {
  c("veteran", "mgus", "bladder", "exp_arms", "illness_death", "cure",
    "frailty", "interval")
}

# One fixture by name. `...` reaches the simulation builders. The first
# argument is not called `name`, which an `n = ` in `...` would match.
grid_fixture <- function(fixture, ...) {
  builder <- switch(
    fixture,
    veteran = .fx_veteran, mgus = .fx_mgus, bladder = .fx_bladder,
    exp_arms = .fx_exp_arms, illness_death = .fx_illness_death,
    cure = .fx_cure, frailty = .fx_frailty, interval = .fx_interval,
    stop("unknown fixture '", fixture, "'.", call. = FALSE))
  builder(...)
}

# ---------------------------------------------------------------
# The data-edge corpus
# ---------------------------------------------------------------

# Names of the data edges. Each is one defect or degenerate shape applied to
# the right-censored two-arm fixture (`time`, `status`, `arm`, `x`).
grid_edge_names <- function() {
  c("na_time", "na_status", "na_covariate", "na_arm", "inf_time", "nan_time",
    "negative_time", "zero_time", "empty", "one_row", "single_arm",
    "constant_covariate", "all_censored", "no_censoring", "character_arm",
    "logical_arm", "numeric_arm", "three_arms", "tied_times", "duplicated_rows",
    "tiny_n", "unbalanced_arms", "status_not_01", "rescaled_time")
}

# The two-arm exponential fixture with one edge applied.
grid_edge <- function(name) {
  d <- .fx_exp_arms(n = 120L, seed = 20261208L)
  n <- nrow(d)
  switch(
    name,
    na_time = {
      d$time[c(3L, 40L)] <- NA
    },
    na_status = {
      d$status[c(5L, 61L)] <- NA
    },
    na_covariate = {
      d$x[c(7L, 20L, 90L)] <- NA
    },
    na_arm = {
      d$arm[c(2L, 77L)] <- NA
    },
    inf_time = {
      d$time[10L] <- Inf
    },
    nan_time = {
      d$time[11L] <- NaN
    },
    negative_time = {
      d$time[12L] <- -1
    },
    zero_time = {
      d$time[13L] <- 0
    },
    empty = {
      d <- d[0L, , drop = FALSE]
    },
    one_row = {
      d <- d[1L, , drop = FALSE]
    },
    single_arm = {
      d <- d[d$arm == "a", , drop = FALSE]
    },
    constant_covariate = {
      d$x <- 1
    },
    all_censored = {
      d$status <- 0L
    },
    no_censoring = {
      d$status <- 1L
    },
    character_arm = {
      d$arm <- as.character(d$arm)
    },
    logical_arm = {
      d$arm <- d$arm == "b"
    },
    numeric_arm = {
      d$arm <- as.integer(d$arm == "b")
    },
    three_arms = {
      d$arm <- factor(rep(c("a", "b", "c"), length.out = n))
    },
    tied_times = {
      d$time <- ceiling(d$time)
    },
    duplicated_rows = {
      d <- d[rep(seq_len(n), each = 2L), , drop = FALSE]
    },
    tiny_n = {
      d <- d[c(1:4, 61:64), , drop = FALSE]
    },
    unbalanced_arms = {
      d <- d[c(1:60, 61:64), , drop = FALSE]
    },
    status_not_01 = {
      d$status <- d$status + 1L
    },
    rescaled_time = {
      d$time <- d$time * 1e6
    },
    stop("unknown edge '", name, "'.", call. = FALSE))
  rownames(d) <- NULL
  d
}
