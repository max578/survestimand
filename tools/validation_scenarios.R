# tools/validation_scenarios.R: the numerical-validation scenarios.
#
# Every scenario computes numbers with survestimand and the same numbers with
# an oracle survestimand does not call: a closed form, a second derivation
# written here, an established package on the same data, or a simulation with
# a known truth. Each writes inst/validation/results/<id>.csv with the columns
# `quantity`, `value` (survestimand) and `oracle`, and the run prints one line
# per scenario with the largest difference and the pass or fail at the
# tolerance inst/validation/scenarios.yaml gives the row.
#
# Run from the package root:  Rscript tools/validation_scenarios.R
# It runs against the installed package. Fixtures come from
# tools/grid_fixtures.R. Seeds are literal, and the run uses one core.

suppressPackageStartupMessages({
  library(survestimand)
  library(survival)
})
source(file.path("tools", "grid_fixtures.R"))

results_dir <- file.path("inst", "validation", "results")
registry_path <- file.path("inst", "validation", "scenarios.yaml")
dir.create(results_dir, showWarnings = FALSE, recursive = TRUE)

# ---------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------

# Rows of a result table: one per compared number.
.rows <- function(quantity, value, oracle) {
  if (length(value) != length(oracle) || length(quantity) != length(value)) {
    stop("quantity, value and oracle differ in length.", call. = FALSE)
  }
  data.frame(quantity = quantity, value = unname(as.numeric(value)),
             oracle = unname(as.numeric(oracle)), stringsAsFactors = FALSE)
}

# Labels such as "survival|2|a" for the rows of a sest_contrast table.
.labels <- function(tab, prefix) {
  paste(prefix, tab$estimand, format(tab$time, trim = TRUE), tab$arm,
        sep = "|")
}

# Evaluate `code` after set.seed(seed), restoring the caller's RNG state.
.with_seed <- function(seed, code) {
  genv <- globalenv()
  had <- exists(".Random.seed", envir = genv, inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = genv, inherits = FALSE)
  on.exit(if (had) assign(".Random.seed", old, envir = genv) else
    rm(".Random.seed", envir = genv))
  set.seed(seed)
  code
}

# Wilson score interval for a binomial proportion.
.wilson <- function(x, n, conf_level = 0.95) {
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  p <- x / n
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / (1 + z^2 / n)
  c(centre - half, centre + half)
}

# ---------------------------------------------------------------
# Independent references written for this file
# ---------------------------------------------------------------

# Product-limit survival, Greenwood error, restricted mean and its error, by
# an explicit loop over the distinct event times.
.hand_km <- function(time, status, times, tau) {
  ut <- sort(unique(time[status == 1]))
  n_t <- length(ut)
  surv <- numeric(n_t)
  green <- numeric(n_t)
  n_risk <- numeric(n_t)
  n_dead <- numeric(n_t)
  s <- 1
  g <- 0
  for (j in seq_len(n_t)) {
    n_risk[j] <- sum(time >= ut[j])
    n_dead[j] <- sum(time == ut[j] & status == 1)
    s <- s * (1 - n_dead[j] / n_risk[j])
    if (n_risk[j] > n_dead[j]) {
      g <- g + n_dead[j] / (n_risk[j] * (n_risk[j] - n_dead[j]))
    }
    surv[j] <- s
    green[j] <- g
  }
  s_at <- function(t) {
    j <- sum(ut <= t)
    if (j == 0L) 1 else surv[j]
  }
  g_at <- function(t) {
    j <- sum(ut <= t)
    if (j == 0L) 0 else green[j]
  }
  # Area of the step function between `from` and `tau`.
  area_from <- function(from) {
    knots <- c(from, ut[ut > from & ut < tau], tau)
    sum(diff(knots) * vapply(knots[-length(knots)], s_at, numeric(1)))
  }
  rmst <- area_from(0)
  in_tau <- which(ut <= tau & n_risk > n_dead)
  var_rmst <- sum(vapply(in_tau, function(j) {
    area_from(ut[j])^2 * n_dead[j] / (n_risk[j] * (n_risk[j] - n_dead[j]))
  }, numeric(1)))
  st <- vapply(times, s_at, numeric(1))
  list(survival = st,
       survival_se = st * sqrt(vapply(times, g_at, numeric(1))),
       rmst = rmst, rmst_se = sqrt(var_rmst))
}

# Survival and RMST by arm, their differences and delta errors, from a
# function `one(time, status)` returning the list .hand_km() returns.
.km_table <- function(d, times, tau, one) {
  lv <- levels(d$arm)
  per <- lapply(lv, function(l) {
    i <- d$arm == l
    one(d$time[i], d$status[i])
  })
  est <- unlist(lapply(per, function(p) c(p$survival, p$rmst)))
  se <- unlist(lapply(per, function(p) c(p$survival_se, p$rmst_se)))
  k <- length(times) + 1L
  ref <- seq_len(k)
  oth <- k + seq_len(k)
  list(est = est, se = se, diff = est[oth] - est[ref],
       diff_se = sqrt(se[oth]^2 + se[ref]^2))
}

# The same numbers from survival::survfit (summary and its rmean table).
.survfit_km <- function(time, status, times, tau) {
  sf <- survival::survfit(survival::Surv(time, status) ~ 1)
  ss <- summary(sf, times = times, extend = TRUE)
  tab <- summary(sf, rmean = tau)$table
  list(survival = ss$surv, survival_se = ss$std.err,
       rmst = unname(tab["rmean"]), rmst_se = unname(tab["se(rmean)"]))
}

# The rows comparing a Kaplan-Meier sest_contrast with a table of the same
# layout from .km_table().
.km_rows <- function(res, ref) {
  arms <- res$arms
  con <- res$contrasts
  rbind(
    .rows(.labels(arms, "estimate"), arms$estimate, ref$est),
    .rows(.labels(arms, "se"), arms$se, ref$se),
    .rows(.labels(con, "difference"), con$estimate, ref$diff),
    .rows(.labels(con, "difference_se"), con$se, ref$diff_se))
}

# One Kaplan-Meier scenario: survestimand against an oracle function.
.km_scenario <- function(d, times, tau, one) {
  fit <- survestimand(survival::Surv(time, status) ~ arm, d, method = "km")
  res <- sest_contrast(fit, d, arm = "arm", times = times, tau = tau)
  .km_rows(res, .km_table(d, times, tau, one))
}

# Constant-hazard illness-death closed forms: probability of being alive,
# its restricted mean, the cumulative incidence of the first transition and
# the time lost to it. `a` healthy to ill, `b` healthy to dead, `cc` ill to
# dead (`cc` differs from a + b).
.idm_closed <- function(a, b, cc, t, tau) {
  k <- a + b
  ex <- function(r, u) (1 - exp(-r * u)) / r
  alive <- function(u) {
    exp(-k * u) + a / (cc - k) * (exp(-k * u) - exp(-cc * u))
  }
  c(os_survival = alive(t),
    os_rmst = ex(k, tau) + a / (cc - k) * (ex(k, tau) - ex(cc, tau)),
    rec_cif = a / k * (1 - exp(-k * t)),
    rec_time_lost = a / k * (tau - ex(k, tau)))
}

# ---------------------------------------------------------------
# Kaplan-Meier contrasts
# ---------------------------------------------------------------

.scn_km_null_n24 <- function() {
  d <- grid_fixture("exp_arms", n = 24L, hr = 1, seed = 20261211L)
  .km_scenario(d, c(2, 5), 5, function(t, s) .hand_km(t, s, c(2, 5), 5))
}

.scn_km_moderate_n200 <- function() {
  d <- grid_fixture("exp_arms", n = 200L, hr = 0.7, seed = 20261212L)
  .km_scenario(d, c(2, 5), 5, function(t, s) .survfit_km(t, s, c(2, 5), 5))
}

.scn_km_strong_n2000 <- function() {
  d <- grid_fixture("exp_arms", n = 2000L, hr = 0.3, seed = 20261213L)
  .km_scenario(d, c(2, 5), 5, function(t, s) .hand_km(t, s, c(2, 5), 5))
}

# Missing covariate values must not drop rows from an arm-only contrast.
.scn_km_missing_n200 <- function() {
  d <- grid_fixture("exp_arms", n = 200L, hr = 0.7, seed = 20261214L)
  d$x[seq(3L, 200L, by = 10L)] <- NA
  .km_scenario(d, c(2, 5), 5, function(t, s) .survfit_km(t, s, c(2, 5), 5))
}

.scn_km_imbalance_n200 <- function() {
  d <- grid_fixture("exp_arms", n = 200L, hr = 0.7, p_b = 0.2,
                    censor_rate = 0.15, seed = 20261215L)
  .km_scenario(d, c(2, 4), 4, function(t, s) .survfit_km(t, s, c(2, 4), 4))
}

# Replicate datasets with no arm effect: the mean of the survival and RMST
# differences (RMST divided by tau) against zero.
.null_recovery <- function(n, n_rep, seed) {
  tau <- 5
  seeds <- seed + seq_len(n_rep)
  est <- vapply(seeds, function(s) {
    d <- grid_fixture("exp_arms", n = n, hr = 1, censor_rate = 0.05,
                      seed = s)
    fit <- survestimand(survival::Surv(time, status) ~ arm, d, method = "km")
    con <- sest_contrast(fit, d, arm = "arm", times = tau, tau = tau,
                         interval = "none")$contrasts
    con$estimate / ifelse(con$estimand == "rmst", tau, 1)
  }, numeric(2))
  mc_se <- apply(est, 1L, stats::sd) / sqrt(n_rep)
  message(sprintf("    replicate-mean Monte Carlo errors: %s",
                  paste(signif(mc_se, 3L), collapse = ", ")))
  .rows(c("mean survival difference at 5", "mean RMST difference to 5 / 5"),
        rowMeans(est), c(0, 0))
}

.scn_null_km_n200 <- function() .null_recovery(200L, 500L, 31000L)

.scn_null_km_n2000 <- function() .null_recovery(2000L, 200L, 32000L)

# ---------------------------------------------------------------
# Standardised Cox contrasts
# ---------------------------------------------------------------

# Veterans' trial, Efron ties on both sides: survival through
# riskRegression::ate() and the RMST as the area under ate() curves evaluated
# at every event time.
.scn_cox_ate_veteran <- function() {
  v <- grid_fixture("veteran")
  times <- c(90, 180)
  tau <- 365
  fit <- survestimand(survival::Surv(time, status) ~ arm + karno, v,
                      method = "cox")
  res <- sest_contrast(fit, v, arm = "arm", times = times, tau = tau,
                       interval = "none")
  cf <- survival::coxph(survival::Surv(time, status) ~ arm + karno, v,
                        ties = "efron", x = TRUE)
  grid <- sort(unique(v$time[v$status == 1 & v$time <= tau]))
  a <- riskRegression::ate(cf, treatment = "arm", times = c(times, grid),
                           data = v, se = FALSE, verbose = FALSE)
  mr <- as.data.frame(a$meanRisk)
  ref <- unlist(lapply(levels(v$arm), function(l) {
    m <- mr[mr$treatment == l, ]
    s_at <- 1 - m$estimate[match(times, m$time)]
    s_grid <- 1 - m$estimate[match(grid, m$time)]
    c(s_at, sum(diff(c(0, grid, tau)) * c(1, s_grid)))
  }))
  k <- length(times) + 1L
  rbind(.rows(.labels(res$arms, "estimate"), res$arms$estimate, ref),
        .rows(.labels(res$contrasts, "difference"), res$contrasts$estimate,
              ref[k + seq_len(k)] - ref[seq_len(k)]))
}

# Complete cases after missing covariates. The Breslow baseline hazard and
# the standardised curves are written out by hand from the coxph coefficients.
.scn_cox_hand_missing <- function() {
  d <- grid_fixture("exp_arms", n = 200L, hr = 0.7, beta_x = 0.5,
                    seed = 20261216L)
  d$x[seq(5L, 200L, by = 10L)] <- NA
  times <- c(2, 5)
  tau <- 6
  fit <- survestimand(survival::Surv(time, status) ~ arm + x, d,
                      method = "cox")
  res <- sest_contrast(fit, d, arm = "arm", times = times, tau = tau,
                       interval = "none")
  cc <- d[!is.na(d$x), ]
  beta <- stats::coef(fit@fit)
  lp_own <- beta[["armb"]] * (cc$arm == "b") + beta[["x"]] * cc$x
  ut <- sort(unique(cc$time[cc$status == 1]))
  dh <- vapply(ut, function(t) {
    sum(cc$time == t & cc$status == 1) / sum(exp(lp_own[cc$time >= t]))
  }, numeric(1))
  h0 <- cumsum(dh)
  ref <- unlist(lapply(c("a", "b"), function(l) {
    lp <- beta[["armb"]] * (l == "b") + beta[["x"]] * cc$x
    sbar <- vapply(h0, function(h) mean(exp(-h * exp(lp))), numeric(1))
    s_at <- c(1, sbar)[findInterval(times, ut) + 1L]
    k <- ut <= tau
    c(s_at, sum(diff(c(0, ut[k], tau)) * c(1, sbar[k])))
  }))
  k <- length(times) + 1L
  rbind(.rows(.labels(res$arms, "estimate"), res$arms$estimate, ref),
        .rows(.labels(res$contrasts, "difference"), res$contrasts$estimate,
              ref[k + seq_len(k)] - ref[seq_len(k)]),
        .rows("rows standardised over", res$n, nrow(cc)))
}

# ---------------------------------------------------------------
# Standardised parametric contrasts
# ---------------------------------------------------------------

.scn_weibull_standsurv <- function() {
  d <- grid_fixture("exp_arms", n = 200L, hr = 0.7, beta_x = 0.5,
                    seed = 20261217L)
  fit <- survestimand(survival::Surv(time, status) ~ arm + x, d,
                      method = "weibull")
  res <- sest_contrast(fit, d, arm = "arm", times = c(2, 5), tau = 5,
                       interval = "none")
  fw <- flexsurv::flexsurvreg(survival::Surv(time, status) ~ arm + x,
                              data = d, dist = "weibull")
  at <- list(list(arm = "a"), list(arm = "b"))
  ss <- flexsurv::standsurv(fw, at = at, t = c(2, 5), type = "survival")
  sr <- flexsurv::standsurv(fw, at = at, t = 5, type = "rmst")
  ref <- c(ss$at1, sr$at1, ss$at2, sr$at2)
  rbind(.rows(.labels(res$arms, "estimate"), res$arms$estimate, ref),
        .rows(.labels(res$contrasts, "difference"), res$contrasts$estimate,
              ref[4:6] - ref[1:3]))
}

# Exponential: S(t | x) = exp(-rate_i t) and RMST (1 - exp(-rate_i tau)) /
# rate_i at the fitted rates, averaged over the rows.
.scn_exponential_closed <- function() {
  d <- grid_fixture("exp_arms", n = 200L, hr = 0.7, beta_x = 0.5,
                    seed = 20261218L)
  times <- c(2, 5)
  tau <- 5
  fit <- survestimand(survival::Surv(time, status) ~ arm + x, d,
                      method = "exponential")
  res <- sest_contrast(fit, d, arm = "arm", times = times, tau = tau,
                       interval = "none")
  b <- stats::coef(fit)
  ref <- unlist(lapply(c(0, 1), function(is_b) {
    rate <- exp(b[["rate"]] + b[["armb"]] * is_b + b[["x"]] * d$x)
    c(vapply(times, function(t) mean(exp(-rate * t)), numeric(1)),
      mean((1 - exp(-rate * tau)) / rate))
  }))
  rbind(.rows(.labels(res$arms, "estimate"), res$arms$estimate, ref),
        .rows(.labels(res$contrasts, "difference"), res$contrasts$estimate,
              ref[4:6] - ref[1:3]))
}

# Mixture cure with Weibull latency: survival theta_i + (1 - theta_i) S_u(t),
# RMST theta_i tau + (1 - theta_i) times the Weibull restricted mean (an
# incomplete gamma function), cured fraction theta_i, all from the
# flexsurvcure coefficients.
.scn_cure_hand <- function() {
  d <- grid_fixture("cure")
  times <- c(1, 3)
  tau <- 5
  fit <- survestimand(survival::Surv(time, status) ~ arm + x, d,
                      method = "cure")
  res <- sest_contrast(fit, d, arm = "arm", times = times, tau = tau,
                       interval = "none")
  b <- stats::coef(fit)
  shape <- exp(b[["shape"]])
  scale <- exp(b[["scale"]])
  s_u <- function(t) exp(-(t / scale)^shape)
  rm_u <- scale / shape * gamma(1 / shape) *
    stats::pgamma((tau / scale)^shape, 1 / shape)
  ref <- unlist(lapply(c(0, 1), function(is_b) {
    th <- stats::plogis(b[["theta"]] + b[["armb"]] * is_b + b[["x"]] * d$x)
    c(vapply(times, function(t) mean(th + (1 - th) * s_u(t)), numeric(1)),
      mean(th * tau + (1 - th) * rm_u), mean(th))
  }))
  rbind(.rows(.labels(res$arms, "estimate"), res$arms$estimate, ref),
        .rows(.labels(res$contrasts, "difference"), res$contrasts$estimate,
              ref[5:8] - ref[1:4]))
}

# sest_rmst() on an exponential fit: (1 - exp(-rate tau)) / rate per arm.
.scn_rmst_exponential <- function() {
  d <- grid_fixture("exp_arms", n = 300L, hr = 0.6,
                    censor_rate = 0.05, seed = 20261219L)
  fit <- survestimand(survival::Surv(time, status) ~ arm, d,
                      method = "exponential")
  out <- sest_rmst(fit, tau = 6, newdata = data.frame(arm = c("a", "b")))
  b <- stats::coef(fit)
  rate <- exp(b[["rate"]] + c(0, b[["armb"]]))
  .rows(c("rmst|6|a", "rmst|6|b"), out$rmst, (1 - exp(-rate * 6)) / rate)
}

# ---------------------------------------------------------------
# Competing risks
# ---------------------------------------------------------------

# sest_cuminc() by arm on mgus2 against cmprsk::cuminc().
.scn_cuminc_cmprsk <- function() {
  m <- grid_fixture("mgus")
  times <- c(60, 120, 240)
  ci <- sest_cuminc(survival::Surv(etime, event) ~ arm, m)
  status <- as.integer(m$event) - 1L
  cc <- cmprsk::cuminc(m$etime, status, group = m$arm, cencode = 0)
  tp <- cmprsk::timepoints(cc, times)$est
  out <- NULL
  for (g in levels(m$arm)) {
    for (k in c("pcm", "death")) {
      sub <- ci[ci$group == paste0("arm=", g) & ci$cause == k, ]
      val <- c(0, sub$cif)[findInterval(times, sub$time) + 1L]
      orc <- tp[paste(g, match(k, levels(m$event)) - 1L), ]
      out <- rbind(out, .rows(paste("cif", k, times, g, sep = "|"), val, orc))
    }
  }
  out
}

# Aalen-Johansen cumulative incidence and time lost by arm against etm, the
# time lost as the area under the etm curve.
.scn_cr_aj_etm <- function() {
  d <- grid_fixture("illness_death", n = 400L)
  times <- c(2, 5)
  tau <- 6
  res <- sest_cr_contrast(survival::Surv(etime, event) ~ arm, d, arm = "arm",
                          cause = "ill", times = times, tau = tau)
  tra <- matrix(FALSE, 3L, 3L)
  tra[1L, 2:3] <- TRUE
  ref <- unlist(lapply(levels(d$arm), function(l) {
    s <- d[d$arm == l, ]
    ms <- data.frame(id = seq_len(nrow(s)), from = 0,
                     to = ifelse(s$event == "censor", "cens",
                                 ifelse(s$event == "ill", "1", "2")),
                     entry = 0, exit = s$etime)
    e <- etm::etm(ms, c("0", "1", "2"), tra, "cens", s = 0)
    tp <- etm::trprob(e, "0 1")
    tk <- e$time
    cif_at <- function(t) c(0, tp)[findInterval(t, tk) + 1L]
    k <- tk <= tau
    c(cif_at(times), sum(diff(c(tk[k], tau)) * tp[k]))
  }))
  rbind(.rows(.labels(res$arms, "estimate"), res$arms$estimate, ref),
        .rows(.labels(res$contrasts, "difference"), res$contrasts$estimate,
              ref[4:6] - ref[1:3]))
}

# Large-n recovery of the constant-hazard closed forms.
.scn_cr_aj_closed <- function() {
  rate_ill <- 0.15
  rate_die <- 0.05
  hr_ill <- 0.6
  d <- grid_fixture("illness_death", n = 20000L, rate_ill = rate_ill,
                    rate_die = rate_die, hr_ill = hr_ill, seed = 20261220L)
  times <- c(2, 5)
  tau <- 6
  res <- sest_cr_contrast(survival::Surv(etime, event) ~ arm, d, arm = "arm",
                          cause = "ill", times = times, tau = tau)
  ref <- unlist(lapply(c(1, hr_ill), function(h) {
    a <- rate_ill * h
    k <- a + rate_die
    c(a / k * (1 - exp(-k * times)), a / k * (tau - (1 - exp(-k * tau)) / k))
  }))
  message(sprintf("    largest standard error / estimate ratio: %.3g",
                  max(res$arms$se / res$arms$estimate)))
  .rows(.labels(res$arms, "estimate"), res$arms$estimate, ref)
}

# Cause-specific Cox standardisation against riskRegression::ate() on a CSC
# model with the product-limit survival (`product.limit = TRUE`).
.scn_cr_cs_ate <- function() {
  d <- grid_fixture("illness_death", n = 400L)
  times <- c(2, 5)
  tau <- 6
  res <- sest_cr_contrast(survival::Surv(etime, event) ~ arm + x, d,
                          arm = "arm", cause = "ill", times = times, tau = tau,
                          method = "cause_specific_cox", interval = "none")
  d$st <- as.integer(d$event) - 1L
  # CSC() reads the response by its name, so Hist() stays unqualified.
  csc <- riskRegression::CSC(Hist(etime, st) ~ arm + x, data = d)
  grid <- sort(unique(d$etime[d$st > 0L & d$etime <= tau]))
  a <- riskRegression::ate(csc, treatment = "arm", times = c(times, grid),
                           data = d, cause = 1, se = FALSE, verbose = FALSE,
                           product.limit = TRUE)
  mr <- as.data.frame(a$meanRisk)
  ref <- unlist(lapply(levels(d$arm), function(l) {
    m <- mr[mr$treatment == l, ]
    f_grid <- m$estimate[match(grid, m$time)]
    c(m$estimate[match(times, m$time)],
      sum(diff(c(grid, tau)) * f_grid))
  }))
  rbind(.rows(.labels(res$arms, "estimate"), res$arms$estimate, ref),
        .rows(.labels(res$contrasts, "difference"), res$contrasts$estimate,
              ref[4:6] - ref[1:3]))
}

# ---------------------------------------------------------------
# Pseudo-observations
# ---------------------------------------------------------------

# Tied event times: survival's infinitesimal jackknife against the exact
# leave-one-out jackknife of pseudo::pseudomean().
.scn_pseudo_rmst_ties <- function() {
  v <- grid_fixture("veteran")
  res <- sest_pseudo(survival::Surv(time, status) ~ arm + karno, v,
                     arm = "arm", type = "rmst", time = 180)
  ref <- pseudo::pseudomean(v$time, v$status, tmax = 180)
  .rows(paste0("pseudo|", seq_along(ref)), res$pseudo, ref)
}

.scn_pseudo_survival <- function() {
  d <- grid_fixture("exp_arms", n = 200L, hr = 0.7, beta_x = 0.5,
                    censor_rate = 0.05, seed = 20261221L)
  res <- sest_pseudo(survival::Surv(time, status) ~ arm + x, d, arm = "arm",
                     type = "survival", time = 5)
  ref <- as.numeric(pseudo::pseudosurv(d$time, d$status, tmax = 5)$pseudo)
  .rows(paste0("pseudo|", seq_along(ref)), res$pseudo, ref)
}

.scn_pseudo_competing <- function() {
  d <- grid_fixture("illness_death", n = 400L)
  status <- as.integer(d$event) - 1L
  f <- survival::Surv(etime, event) ~ arm + x
  r_cif <- sest_pseudo(f, d, arm = "arm", type = "cif", time = 5,
                       cause = "ill")
  r_lost <- sest_pseudo(f, d, arm = "arm", type = "time_lost", time = 5,
                        cause = "ill")
  o_cif <- pseudo::pseudoci(d$etime, status, tmax = 5)$pseudo$cause1[, 1L]
  o_lost <- pseudo::pseudoyl(d$etime, status, tmax = 5)$pseudo$cause1
  rbind(.rows(paste0("cif|", seq_along(o_cif)), r_cif$pseudo, o_cif),
        .rows(paste0("time_lost|", seq_along(o_lost)), r_lost$pseudo, o_lost))
}

# Coefficients, HC0 errors and standardised arm means against lm() and
# sandwich::vcovHC(type = "HC0") on survestimand's own pseudo-values.
.scn_pseudo_regression <- function() {
  v <- grid_fixture("veteran")
  res <- sest_pseudo(survival::Surv(time, status) ~ arm + karno + age, v,
                     arm = "arm", type = "rmst", time = 180)
  dd <- v
  dd$pv <- res$pseudo
  lf <- stats::lm(pv ~ arm + karno + age, data = dd)
  vc <- sandwich::vcovHC(lf, type = "HC0")
  means <- vapply(levels(v$arm), function(l) {
    nd <- dd
    nd$arm <- factor(l, levels = levels(v$arm))
    mean(stats::predict(lf, newdata = nd))
  }, numeric(1))
  rbind(.rows(paste0("coef|", res$coefficients$term),
              res$coefficients$estimate, stats::coef(lf)),
        .rows(paste0("se|", res$coefficients$term), res$coefficients$se,
              sqrt(diag(vc))),
        .rows(.labels(res$arms, "arm mean"), res$arms$estimate, means),
        .rows("contrast se", res$contrasts$se,
              sqrt(vc["armtest", "armtest"])))
}

# ---------------------------------------------------------------
# Piecewise-exponential draws and splitting
# ---------------------------------------------------------------

# Two identical draws of piecewise hazards with a covariate: survival is
# mean exp(-H0(t) exp(lp_i)) and the RMST its numerical integral.
.scn_hazard_draws_single <- function() {
  d <- grid_fixture("exp_arms", n = 200L, seed = 20261222L)
  cuts <- c(2, 5)
  rates <- c(0.1, 0.2, 0.15)
  b_arm <- log(0.7)
  b_x <- 0.3
  one <- c(interval1 = log(rates[1L]), interval2 = log(rates[2L]),
           interval3 = log(rates[3L]), armb = b_arm, x = b_x)
  dr <- rbind(one, one)
  times <- c(1, 3, 6)
  tau <- 7
  res <- sest_from_hazard_draws(dr, cuts = cuts, ~ arm + x, d, arm = "arm",
                                times = times, tau = tau)
  h0 <- function(t) {
    rates[1L] * pmin(t, 2) + rates[2L] * pmax(pmin(t, 5) - 2, 0) +
      rates[3L] * pmax(t - 5, 0)
  }
  ref <- unlist(lapply(c(0, 1), function(is_b) {
    m <- exp(b_arm * is_b + b_x * d$x)
    s_bar <- function(t) vapply(t, function(u) mean(exp(-h0(u) * m)),
                                numeric(1))
    c(s_bar(times),
      stats::integrate(s_bar, 0, tau, rel.tol = 1e-12,
                       subdivisions = 1000L)$value)
  }))
  rbind(.rows(.labels(res$arms, "estimate"), res$arms$estimate, ref),
        .rows(.labels(res$contrasts, "difference"), res$contrasts$estimate,
              ref[5:8] - ref[1:4]))
}

# Constant cause-specific hazards, the same in both intervals: incidence
# h1 / h (1 - exp(-h t)) and time lost h1 / h (tau - (1 - exp(-h tau)) / h).
.scn_hazard_draws_competing <- function() {
  d <- grid_fixture("exp_arms", n = 100L, seed = 20261223L)
  h1 <- 0.15
  h2 <- 0.05
  hr <- 0.6
  one <- c(interval1 = log(h1), interval2 = log(h1), armb = log(hr))
  two <- c(interval1 = log(h2), interval2 = log(h2), armb = 0)
  times <- c(1, 4)
  tau <- 6
  res <- sest_from_hazard_draws(rbind(one, one), cuts = 3, ~ arm, d,
                                arm = "arm", times = times, tau = tau,
                                draws_competing = rbind(two, two))
  ref <- unlist(lapply(c(1, hr), function(m) {
    a <- h1 * m
    h <- a + h2
    c(a / h * (1 - exp(-h * times)), a / h * (tau - (1 - exp(-h * tau)) / h))
  }))
  rbind(.rows(.labels(res$arms, "estimate"), res$arms$estimate, ref),
        .rows(.labels(res$contrasts, "difference"), res$contrasts$estimate,
              ref[4:6] - ref[1:3]))
}

# Events and exposure per interval from sest_split() against the sums
# computed from the unsplit data.
.scn_split_totals <- function() {
  v <- grid_fixture("veteran")
  cuts <- c(30, 90, 180)
  sp <- sest_split(survival::Surv(time, status) ~ arm + karno, v, cuts = cuts)
  edges <- c(0, cuts, Inf)
  k <- seq_len(length(edges) - 1L)
  exposure <- vapply(k, function(j) {
    sum(pmax(0, pmin(v$time, edges[j + 1L]) - edges[j]))
  }, numeric(1))
  events <- vapply(k, function(j) {
    sum(v$status == 1 & v$time > edges[j] & v$time <= edges[j + 1L])
  }, numeric(1))
  entered <- vapply(k, function(j) sum(v$time > edges[j]), numeric(1))
  rbind(.rows(paste0("exposure|", k),
              tapply(sp$exposure, sp$interval, sum), exposure),
        .rows(paste0("events|", k), tapply(sp$event, sp$interval, sum),
              events),
        .rows(paste0("rows|", k), as.numeric(table(sp$interval)), entered))
}

# ---------------------------------------------------------------
# Simulation truths
# ---------------------------------------------------------------

# Constant rates, no covariates: sest_simulate()'s exact truths against the
# illness-death closed forms.
.scn_simulate_closed <- function() {
  d <- data.frame(arm = factor(rep(c("ctl", "trt"), 50L)))
  a <- 0.12
  b <- 0.04
  cc <- 0.35
  hr <- 0.6
  sim <- sest_simulate(d, "arm",
                       rates = list(recurrence = a, death = b,
                                    death_after = cc),
                       arm_effects = list(recurrence = c(trt = log(hr))),
                       censor_time = 10, times = 4, tau = 6, seed = 20261224L,
                       n_mc = 1e5)
  tr <- sim$truth
  ctl <- .idm_closed(a, b, cc, 4, 6)
  trt <- .idm_closed(a * hr, b, cc, 4, 6)
  ref <- c(ctl, trt, trt - ctl)
  lab <- paste(tr$estimand, tr$time, tr$arm,
               ifelse(is.na(tr$reference), "arm", "contrast"), sep = "|")
  .rows(lab, tr$exact, ref)
}

# Piecewise rates, covariate effects, an arm modifier and a fading effect:
# sest_simulate()'s exact truths against a Monte Carlo written here, which
# draws every piece's competing exponentials afresh (memorylessness) instead
# of inverting the cumulative hazard.
.scn_simulate_mc <- function() {
  d <- .with_seed(20261225L, data.frame(
    arm = factor(rep(c("ctl", "trt"), 100L)), age = stats::rnorm(200L, 60, 10)))
  cuts <- 2
  rates <- list(recurrence = c(0.15, 0.06), death = c(0.02, 0.04),
                death_after = c(0.4, 0.3))
  arm_eff <- c(recurrence = -0.5, death = -0.2)
  cov_eff <- c(recurrence = 0.02, death = 0.03, death_after = 0.01)
  modifier <- 0.015
  fade_time <- 4
  fade_factor <- 0.5
  times <- 3
  tau <- 6
  sim <- sest_simulate(
    d, "arm", cuts = cuts, rates = rates,
    arm_effects = list(recurrence = c(trt = arm_eff[["recurrence"]]),
                       death = c(trt = arm_eff[["death"]])),
    covariate_effects = list(recurrence = c(age = cov_eff[["recurrence"]]),
                             death = c(age = cov_eff[["death"]]),
                             death_after = c(age = cov_eff[["death_after"]])),
    arm_modifiers = list(recurrence = c(age = modifier)),
    fade_time = fade_time, fade_factor = fade_factor, censor_time = 10,
    times = times, tau = tau, seed = 20261226L, n_mc = 1e5)

  # The independent Monte Carlo ------------------------------------------
  n_mc <- 400000L
  edges <- c(0, cuts, fade_time, Inf)
  base_piece <- c(1L, 2L, 2L)
  z <- d$age - mean(d$age)
  mc <- .with_seed(20261227L, {
    rows <- sample.int(nrow(d), n_mc, replace = TRUE)
    lapply(c("ctl", "trt"), function(l) {
      zr <- z[rows]
      haz <- function(q, piece) {
        arm_lp <- if (l == "trt") {
          f <- if (edges[piece] >= fade_time) fade_factor else 1
          eff <- c(arm_eff, death_after = 0)[[q]] +
            if (q == "recurrence") modifier * zr else 0
          f * eff
        } else {
          0
        }
        rates[[q]][base_piece[piece]] * exp(cov_eff[[q]] * zr + arm_lp)
      }
      state <- rep(0L, n_mc)
      t_rec <- rep(Inf, n_mc)
      t_death <- rep(Inf, n_mc)
      now <- rep(0, n_mc)
      for (p in seq_len(length(edges) - 1L)) {
        end <- edges[p + 1L]
        repeat {
          live <- which(state < 2L & now < end)
          if (!length(live)) break
          h_rec <- ifelse(state[live] == 0L, haz("recurrence", p)[live], 0)
          h_die <- ifelse(state[live] == 0L, haz("death", p)[live],
                          haz("death_after", p)[live])
          h <- h_rec + h_die
          w <- now[live] + stats::rexp(length(live), h)
          hit <- w <= end
          now[live[!hit]] <- end
          idx <- live[hit]
          is_rec <- stats::runif(length(idx)) < (h_rec / h)[hit]
          now[idx] <- w[hit]
          t_rec[idx[is_rec]] <- w[hit][is_rec]
          state[idx[is_rec]] <- 1L
          t_death[idx[!is_rec]] <- w[hit][!is_rec]
          state[idx[!is_rec]] <- 2L
        }
      }
      cbind(os_survival = as.numeric(t_death > times),
            os_rmst = pmin(t_death, tau),
            rec_cif = as.numeric(t_rec <= times),
            rec_time_lost = pmax(tau - t_rec, 0))
    })
  })
  est <- c(colMeans(mc[[1L]]), colMeans(mc[[2L]]),
           colMeans(mc[[2L]] - mc[[1L]]))
  se <- c(apply(mc[[1L]], 2L, stats::sd), apply(mc[[2L]], 2L, stats::sd),
          apply(mc[[2L]] - mc[[1L]], 2L, stats::sd)) / sqrt(n_mc)
  tr <- sim$truth
  message(sprintf(paste0("    largest |exact - Monte Carlo| / Monte Carlo ",
                         "error: %.2f, mean relative Monte Carlo error: %.3g"),
                  max(abs(tr$exact - est) / se), mean(se) / mean(abs(est))))
  lab <- paste(tr$estimand, tr$time, tr$arm,
               ifelse(is.na(tr$reference), "arm", "contrast"), sep = "|")
  .rows(lab, tr$exact, est)
}

# ---------------------------------------------------------------
# Tests, checks and scores
# ---------------------------------------------------------------

.scn_logrank_survdiff <- function() {
  v <- grid_fixture("veteran")
  lr <- sest_logrank(survival::Surv(time, status) ~ arm, v)
  sd0 <- survival::survdiff(survival::Surv(time, status) ~ arm, v)
  lr2 <- sest_logrank(survival::Surv(time, status) ~ arm, v,
                      strata = "celltype")
  sd2 <- survival::survdiff(
    survival::Surv(time, status) ~ arm + survival::strata(celltype), v)
  rbind(.rows("chisq", lr$statistic, sd0$chisq),
        .rows(paste0("observed|", 1:2), lr$table$observed, sd0$obs),
        .rows(paste0("expected|", 1:2), lr$table$expected, sd0$exp),
        .rows("variance|1,1", lr$variance[1L, 1L], sd0$var[1L, 1L]),
        .rows("stratified chisq", lr2$statistic, sd2$chisq),
        .rows(paste0("stratified expected|", 1:2), lr2$table$expected,
              rowSums(sd2$exp)))
}

# Heavily tied times and three groups: observed minus expected and the
# hypergeometric covariance by a loop over event times.
.scn_logrank_hand <- function() {
  d <- grid_fixture("exp_arms", n = 240L, hr = 0.7, seed = 20261228L)
  d$time <- ceiling(d$time)
  d$grp <- factor(rep(c("g1", "g2", "g3"), length.out = nrow(d)))
  lr <- sest_logrank(survival::Surv(time, status) ~ grp, d)
  lv <- levels(d$grp)
  o_e <- numeric(3L)
  vv <- matrix(0, 3L, 3L)
  for (t in sort(unique(d$time[d$status == 1]))) {
    at <- d$time >= t
    n_g <- vapply(lv, function(g) sum(at & d$grp == g), numeric(1))
    d_g <- vapply(lv, function(g) sum(d$time == t & d$status == 1 &
                                        d$grp == g), numeric(1))
    n <- sum(n_g)
    dd <- sum(d_g)
    o_e <- o_e + d_g - dd * n_g / n
    if (n > 1) {
      for (g in 1:3) {
        for (h in 1:3) {
          vv[g, h] <- vv[g, h] + dd * (n - dd) / (n - 1) * n_g[g] / n *
            ((g == h) - n_g[h] / n)
        }
      }
    }
  }
  stat <- drop(crossprod(o_e[1:2], solve(vv[1:2, 1:2], o_e[1:2])))
  rbind(.rows("chisq", lr$statistic, stat),
        .rows(paste0("o_minus_e|", lv), lr$table$o_minus_e, o_e),
        .rows(paste0("variance|", c("11", "12", "22")),
              lr$variance[cbind(c(1, 1, 2), c(1, 2, 2))],
              vv[cbind(c(1, 1, 2), c(1, 2, 2))]))
}

.scn_ph_coxzph <- function() {
  v <- grid_fixture("veteran")
  f <- survival::Surv(time, status) ~ arm + karno + age
  fit <- survestimand(f, v, method = "cox")
  cf <- survival::coxph(f, v)
  out <- NULL
  for (tr in c("km", "identity", "rank", "log")) {
    ph <- sest_ph_check(fit, transform = tr)
    z <- survival::cox.zph(cf, transform = tr)
    out <- rbind(out,
                 .rows(paste0("chisq|", tr, "|", ph$test$term), ph$test$chisq,
                       z$table[ph$test$term, "chisq"]))
  }
  out
}

# Brier score and IPA against riskRegression::Score() on data `d`.
.score_rows <- function(d, f, times) {
  fit <- survestimand(f, d, method = "cox")
  sc <- sest_score(fit, d, times = times)
  cf <- survival::coxph(f, d, x = TRUE)
  # Score() reads the response by its name, so Surv() stays unqualified.
  s <- riskRegression::Score(list(cox = cf), formula = Surv(time, status) ~ 1,
                             data = d, times = times,
                             metrics = "brier", summary = "ipa",
                             null.model = TRUE, cens.model = "km",
                             se.fit = FALSE, verbose = FALSE)
  b <- as.data.frame(s$Brier$score)
  b <- b[b$model == "cox", ]
  rbind(.rows(paste0("brier|", times), sc$brier,
              b$Brier[match(times, b$times)]),
        .rows(paste0("ipa|", times), sc$ipa, b$IPA[match(times, b$times)]))
}

.scn_score_continuous <- function() {
  d <- grid_fixture("exp_arms", n = 400L, hr = 0.7, beta_x = 0.5,
                    censor_rate = 0.05, seed = 20261229L)
  .score_rows(d, survival::Surv(time, status) ~ arm + x, c(2, 5, 8))
}

.scn_score_ties <- function() {
  .score_rows(grid_fixture("veteran"),
              survival::Surv(time, status) ~ arm + karno, c(30, 90, 180))
}

# sest_tidy() and sest_ic() against coxph and flexsurvreg called directly.
.scn_tidy_ic <- function() {
  v <- grid_fixture("veteran")
  f <- survival::Surv(time, status) ~ arm + karno
  fc <- survestimand(f, v, method = "cox")
  fw <- survestimand(f, v, method = "weibull")
  cf <- survival::coxph(f, v)
  wf <- flexsurv::flexsurvreg(f, data = v, dist = "weibull")
  tc <- sest_tidy(fc)
  tw <- sest_tidy(fw)
  ic <- sest_ic(cox = fc, weibull = fw)
  rbind(.rows(paste0("cox coef|", tc$term), tc$estimate, stats::coef(cf)),
        .rows(paste0("cox se|", tc$term), tc$std_error,
              sqrt(diag(stats::vcov(cf)))),
        .rows(paste0("weibull coef|", tw$term), tw$estimate,
              stats::coef(wf)),
        .rows(paste0("weibull se|", tw$term), tw$std_error,
              sqrt(diag(stats::vcov(wf)))),
        .rows(c("aic|cox", "aic|weibull"), ic$aic,
              c(stats::AIC(cf), stats::AIC(wf))),
        .rows(c("loglik|cox", "loglik|weibull"), ic$loglik,
              c(cf$loglik[2L], wf$loglik)))
}

# ---------------------------------------------------------------
# Coverage studies
# ---------------------------------------------------------------

# One shared set of 1,000 two-arm exponential datasets at n = 200 with the
# analytic RMST difference to 5 as the truth.
.coverage_cache <- new.env()

.coverage_run <- function() {
  if (!is.null(.coverage_cache$hits)) return(.coverage_cache$hits)
  n_sim <- 1000L
  tau <- 5
  rate <- 0.1
  hr <- 0.7
  truth <- (1 - exp(-rate * hr * tau)) / (rate * hr) -
    (1 - exp(-rate * tau)) / rate
  hits <- t(vapply(seq_len(n_sim), function(i) {
    d <- grid_fixture("exp_arms", n = 200L, rate = rate, hr = hr,
                      censor_rate = 0.05, seed = 40000L + i)
    ps <- sest_pseudo(survival::Surv(time, status) ~ arm, d, arm = "arm",
                      type = "rmst", time = tau)$contrasts
    fit <- survestimand(survival::Surv(time, status) ~ arm, d, method = "km")
    km <- sest_contrast(fit, d, arm = "arm", tau = tau)$contrasts
    c(pseudo = ps$conf_low <= truth && truth <= ps$conf_high,
      km = km$conf_low <= truth && truth <= km$conf_high)
  }, logical(2)))
  .coverage_cache$hits <- hits
  hits
}

.coverage_rows <- function(column) {
  hits <- .coverage_run()[, column]
  w <- .wilson(sum(hits), length(hits))
  message(sprintf("    coverage %.3f, Wilson 95%% interval [%.4f, %.4f]",
                  mean(hits), w[1L], w[2L]))
  .rows("coverage of the 95% interval", mean(hits), 0.95)
}

.scn_coverage_pseudo <- function() .coverage_rows("pseudo")

.scn_coverage_km <- function() .coverage_rows("km")

# ---------------------------------------------------------------
# Metamorphic invariances on the grid fixtures
# ---------------------------------------------------------------

# Every estimate and standard error of the four estimators on the veteran
# (Kaplan-Meier, Cox, pseudo-observation) and mgus (Aalen-Johansen)
# fixtures, with the time unit multiplied by `scale`. Labels carry the arm
# level and the time in the original unit, so a relabelled or rescaled run
# can be matched to the original.
.invariance_run <- function(v, m, scale = 1, arm_labels = NULL) {
  tv <- c(90, 180) * scale
  tau_v <- 365 * scale
  tm <- c(60, 120) * scale
  tau_m <- 240 * scale
  v$time <- v$time * scale
  m$etime <- m$etime * scale
  km <- survestimand(survival::Surv(time, status) ~ arm, v, method = "km")
  cx <- survestimand(survival::Surv(time, status) ~ arm + karno, v,
                     method = "cox")
  out <- list(
    km = sest_contrast(km, v, arm = "arm", times = tv, tau = tau_v),
    cox = sest_contrast(cx, v, arm = "arm", times = tv, tau = tau_v,
                        interval = "none"),
    aj = sest_cr_contrast(survival::Surv(etime, event) ~ arm, m, arm = "arm",
                          cause = "pcm", times = tm, tau = tau_m),
    pseudo = sest_pseudo(survival::Surv(time, status) ~ arm + karno, v,
                         arm = "arm", type = "rmst", time = tau_v))
  arm_tab <- do.call(rbind, lapply(names(out), function(nm) {
    a <- out[[nm]]$arms
    data.frame(key = paste(nm, a$estimand, a$arm, signif(a$time / scale, 6L),
                           sep = "|"),
               estimand = a$estimand, estimate = a$estimate, se = a$se)
  }))
  con_tab <- do.call(rbind, lapply(names(out), function(nm) {
    a <- out[[nm]]$contrasts
    data.frame(key = paste(nm, a$estimand, signif(a$time / scale, 6L),
                           sep = "|"),
               estimand = a$estimand, estimate = a$estimate, se = a$se)
  }))
  list(arms = arm_tab, contrasts = con_tab)
}

# Rows where both sides are NA (the standard errors of a fit run without an
# interval) carry nothing to compare. A row with one side NA stays and fails.
.drop_both_na <- function(tab) {
  tab[!(is.na(tab$value) & is.na(tab$oracle)), , drop = FALSE]
}

# Time-scaled estimands: RMST, time lost and their errors.
.scales_with_time <- function(estimand) estimand %in% c("rmst", "time_lost")

.invariance_fixtures <- function() {
  list(v = grid_fixture("veteran"), m = grid_fixture("mgus"))
}

.scn_stability_permutation <- function() {
  fx <- .invariance_fixtures()
  base <- .invariance_run(fx$v, fx$m)
  perm <- .with_seed(20261230L, {
    .invariance_run(fx$v[sample.int(nrow(fx$v)), ],
                    fx$m[sample.int(nrow(fx$m)), ])
  })
  .drop_both_na(rbind(
        .rows(paste0("arm estimate|", base$arms$key), perm$arms$estimate,
              base$arms$estimate),
        .rows(paste0("arm se|", base$arms$key), perm$arms$se, base$arms$se),
        .rows(paste0("contrast|", base$contrasts$key),
              perm$contrasts$estimate, base$contrasts$estimate),
        .rows(paste0("contrast se|", base$contrasts$key), perm$contrasts$se,
              base$contrasts$se)))
}

# Arm levels renamed and put in the opposite order, so the reference arm
# changes: arm rows must match by original level, contrasts change sign.
.scn_stability_relabel <- function() {
  fx <- .invariance_fixtures()
  base <- .invariance_run(fx$v, fx$m)
  v <- fx$v
  m <- fx$m
  v$arm <- factor(ifelse(v$arm == "standard", "s_arm", "t_arm"),
                  levels = c("t_arm", "s_arm"))
  m$arm <- factor(ifelse(m$arm == "F", "female", "male"),
                  levels = c("male", "female"))
  rel <- .invariance_run(v, m)
  map <- c(s_arm = "standard", t_arm = "test", female = "F", male = "M")
  parts <- strsplit(rel$arms$key, "|", fixed = TRUE)
  rel_key <- vapply(parts, function(p) {
    p[3L] <- map[[p[3L]]]
    paste(p, collapse = "|")
  }, character(1))
  i <- match(base$arms$key, rel_key)
  .drop_both_na(rbind(
        .rows(paste0("arm estimate|", base$arms$key), rel$arms$estimate[i],
              base$arms$estimate),
        .rows(paste0("arm se|", base$arms$key), rel$arms$se[i], base$arms$se),
        .rows(paste0("contrast, sign reversed|", base$contrasts$key),
              -rel$contrasts$estimate, base$contrasts$estimate),
        .rows(paste0("contrast se|", base$contrasts$key), rel$contrasts$se,
              base$contrasts$se)))
}

# Time multiplied by 1e6 and by 1e-6: RMST and time lost (and their errors)
# divided by the factor, survival and incidence as they are.
.scn_stability_time_scale <- function() {
  fx <- .invariance_fixtures()
  base <- .invariance_run(fx$v, fx$m)
  out <- NULL
  for (s in c(1e6, 1e-6)) {
    sc <- .invariance_run(fx$v, fx$m, scale = s)
    back_a <- ifelse(.scales_with_time(sc$arms$estimand), s, 1)
    back_c <- ifelse(.scales_with_time(sc$contrasts$estimand), s, 1)
    tag <- format(s, scientific = TRUE)
    out <- rbind(
      out,
      .rows(paste0(tag, "|arm estimate|", base$arms$key),
            sc$arms$estimate / back_a, base$arms$estimate),
      .rows(paste0(tag, "|arm se|", base$arms$key), sc$arms$se / back_a,
            base$arms$se),
      .rows(paste0(tag, "|contrast|", base$contrasts$key),
            sc$contrasts$estimate / back_c, base$contrasts$estimate),
      .rows(paste0(tag, "|contrast se|", base$contrasts$key),
            sc$contrasts$se / back_c, base$contrasts$se))
  }
  .drop_both_na(out)
}

# ---------------------------------------------------------------
# Run
# ---------------------------------------------------------------

scenarios <- list(
  "km-null-n24-handrolled" = .scn_km_null_n24,
  "km-moderate-n200-survfit" = .scn_km_moderate_n200,
  "km-strong-n2000-handrolled" = .scn_km_strong_n2000,
  "km-missing-covariate-n200-survfit" = .scn_km_missing_n200,
  "km-imbalance-censored-n200-survfit" = .scn_km_imbalance_n200,
  "null-recovery-km-n200" = .scn_null_km_n200,
  "null-recovery-km-n2000" = .scn_null_km_n2000,
  "cox-standardised-veteran-ate" = .scn_cox_ate_veteran,
  "cox-standardised-missing-n200-handrolled" = .scn_cox_hand_missing,
  "weibull-standardised-n200-standsurv" = .scn_weibull_standsurv,
  "exponential-standardised-n200-closed-form" = .scn_exponential_closed,
  "cure-standardised-n400-handrolled" = .scn_cure_hand,
  "rmst-exponential-n300-closed-form" = .scn_rmst_exponential,
  "cuminc-mgus-cmprsk" = .scn_cuminc_cmprsk,
  "cr-aalen-johansen-n400-etm" = .scn_cr_aj_etm,
  "cr-aalen-johansen-n20000-closed-form" = .scn_cr_aj_closed,
  "cr-cause-specific-cox-n400-ate" = .scn_cr_cs_ate,
  "pseudo-rmst-veteran-pseudomean" = .scn_pseudo_rmst_ties,
  "pseudo-survival-n200-pseudosurv" = .scn_pseudo_survival,
  "pseudo-competing-n400-pseudoci" = .scn_pseudo_competing,
  "pseudo-regression-veteran-hc0" = .scn_pseudo_regression,
  "hazard-draws-piecewise-n200-integral" = .scn_hazard_draws_single,
  "hazard-draws-competing-n100-closed-form" = .scn_hazard_draws_competing,
  "split-veteran-totals" = .scn_split_totals,
  "simulate-constant-rates-closed-form" = .scn_simulate_closed,
  "simulate-piecewise-independent-mc" = .scn_simulate_mc,
  "logrank-veteran-survdiff" = .scn_logrank_survdiff,
  "logrank-tied-three-groups-handrolled" = .scn_logrank_hand,
  "ph-check-veteran-coxzph" = .scn_ph_coxzph,
  "score-continuous-n400-riskregression" = .scn_score_continuous,
  "score-tied-veteran-riskregression" = .scn_score_ties,
  "tidy-ic-veteran-backends" = .scn_tidy_ic,
  "coverage-pseudo-rmst-n200" = .scn_coverage_pseudo,
  "coverage-km-delta-rmst-n200" = .scn_coverage_km,
  "stability-row-permutation" = .scn_stability_permutation,
  "stability-arm-relabel" = .scn_stability_relabel,
  "stability-time-rescale" = .scn_stability_time_scale
)

# Tolerances as check_scenarios.R applies them: the row's `tolerance`, else
# the default of its `quantity_class`.
default_tol <- c(point_direct = 1e-8, point_iterative = 1e-6,
                 std_error = 1e-4, var_component = 1e-3, loglik = 1e-6)
registry <- if (file.exists(registry_path)) {
  yaml::read_yaml(registry_path)$scenarios
} else {
  list()
}
reg_ids <- vapply(registry, function(r) r$id, character(1))
tolerance_of <- function(id) {
  r <- registry[[match(id, reg_ids)]]
  if (is.null(r)) return(NA_real_)
  if (!is.null(r$tolerance)) return(as.numeric(r$tolerance))
  default_tol[r$quantity_class] %||% NA_real_
}
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L || is.na(a)) b else a

only <- commandArgs(trailingOnly = TRUE)
run_ids <- if (length(only)) intersect(names(scenarios), only) else
  names(scenarios)

started <- proc.time()[["elapsed"]]
summary_rows <- list()
for (id in run_ids) {
  t0 <- proc.time()[["elapsed"]]
  tab <- scenarios[[id]]()
  utils::write.csv(
    data.frame(quantity = tab$quantity,
               value = sprintf("%.17g", tab$value),
               oracle = sprintf("%.17g", tab$oracle)),
    file.path(results_dir, paste0(id, ".csv")), row.names = FALSE,
    quote = TRUE, fileEncoding = "UTF-8")
  abs_diff <- max(abs(tab$value - tab$oracle))
  nz <- tab$oracle != 0
  rel_diff <- if (any(nz)) {
    max(abs(tab$value - tab$oracle)[nz] / abs(tab$oracle[nz]))
  } else {
    NA_real_
  }
  tol <- tolerance_of(id)
  verdict <- if (is.na(tol)) {
    "unregistered"
  } else if (isTRUE(all.equal(tab$value, tab$oracle, tolerance = tol))) {
    "pass"
  } else {
    "FAIL"
  }
  cat(sprintf("%-44s max abs %-9.3g max rel %-9.3g tol %-8.3g %-5s (%.1f s)\n",
              id, abs_diff, rel_diff, tol, verdict,
              proc.time()[["elapsed"]] - t0))
  summary_rows[[id]] <- verdict
}
cat(sprintf("\n%d scenarios, %d pass, %d fail, %d unregistered; run time %.1f s\n",
            length(summary_rows), sum(unlist(summary_rows) == "pass"),
            sum(unlist(summary_rows) == "FAIL"),
            sum(unlist(summary_rows) == "unregistered"),
            proc.time()[["elapsed"]] - started))
