# -- Planted illness-death data with known truths -----------------------------

#' Simulate recurrence and death with known causal truths
#'
#' Plant an illness-death process onto the arms and covariates of `data`:
#' recurrence, death without recurrence, and death after recurrence, each with
#' piecewise-constant baseline rates, arm effects that may fade after a time
#' and may depend on a covariate, and covariate effects. Administrative
#' censoring follows. The true value of each estimand is computed twice, by
#' exact integration and by Monte Carlo, and the two must agree.
#'
#' @details
#' **Model.** States are 0 (alive, no recurrence), 1 (recurrence) and 2
#' (dead). For subject \eqn{i} in arm \eqn{a}, transition \eqn{q} (`recurrence`
#' 0 to 1, `death` 0 to 2, `death_after` 1 to 2) has hazard
#' \deqn{h_q(t) = \lambda_{qk}\exp\{\gamma_q^\top (z_i - \bar z) +
#'   f(t)\,(\beta_{qa} + \delta_q^\top (z_i - \bar z))\}}
#' for \eqn{t} in interval \eqn{k}, where \eqn{\lambda_{qk}} are the `rates`,
#' \eqn{\gamma_q} the `covariate_effects`, \eqn{\beta_{qa}} the
#' `arm_effects` (zero for the reference arm), \eqn{\delta_q} the
#' `arm_modifiers` (applied to every non-reference arm), and
#' \eqn{f(t) = 1} before `fade_time` and `fade_factor` after it. Covariates are
#' centred at their sample means. Time is calendar time since randomisation
#' (a Markov model).
#'
#' **Estimands**, each arm standardised over the rows of `data` (the effect of
#' assigning everyone that arm), and each non-reference arm minus the
#' reference: `os_survival` (overall survival at each of `times`), `os_rmst`
#' (restricted mean survival to `tau`), `rec_cif` (probability of recurrence
#' by each of `times`, death without recurrence competing),
#' `rec_time_lost` (time lost to recurrence by `tau`, the area under
#' `rec_cif`), `efs_survival` (probability of being alive without recurrence
#' at each of `times`) and `efs_rmst` (restricted mean time alive without
#' recurrence to `tau`). The probability of being alive after a recurrence is
#' `os_survival - efs_survival`, and the mean time alive after a recurrence
#' is `os_rmst - efs_rmst`.
#'
#' **Two routes.** The exact route evolves the state probabilities through
#' each constant-rate piece in closed form and integrates them in closed form.
#' The Monte Carlo route draws `n_mc` subjects (rows of `data` sampled with
#' replacement, the same draws and random numbers for every arm), simulates
#' their uncensored histories, and averages. A route disagreement beyond five
#' Monte Carlo standard errors is a refusal.
#'
#' @param data A data frame holding the arm and the covariates named in the
#'   effects.
#' @param arm Name of the arm column.
#' @param cuts Increasing interior cut points of the baseline rates.
#' @param rates A list with numeric vectors `recurrence`, `death` and
#'   `death_after`, each of length `length(cuts) + 1`: the reference-arm
#'   rates at the mean covariates.
#' @param arm_effects A list (per transition, any subset) of named numeric
#'   log hazard ratios, one per non-reference arm level.
#' @param covariate_effects A list (per transition) of named numeric log
#'   hazard ratios per unit of each covariate column.
#' @param arm_modifiers A list (per transition) of named numeric changes in the
#'   arm log hazard ratio per unit of each covariate.
#' @param fade_time Time after which arm effects are multiplied by
#'   `fade_factor` (`NULL` for no fading).
#' @param fade_factor Multiplier of the arm effects after `fade_time`.
#' @param censor_time Administrative censoring time: a single time or one per
#'   row of `data`.
#' @param times Landmark times for `os_survival` and `rec_cif`.
#' @param tau Horizon for `os_rmst` and `rec_time_lost`.
#' @param reference Reference arm level (default: the first level).
#' @param seed Integer seed. The caller's random-number state is restored.
#' @param n_mc Monte Carlo draws per arm for the second route. Peak memory
#'   grows in proportion: about 36 MB per 100,000 draws in the two-arm
#'   example below.
#'
#' @returns A `sest_simulation` list: `data` (the input with `efs_time`,
#'   `efs_event` (a factor: censor, recurrence, death), `os_time`,
#'   `os_status`), `truth` (data frame of `estimand`, `time`, `arm`,
#'   `reference` (`NA` for arm rows), `exact`, `mc`, `mc_se`, `z`), and the
#'   settings.
#'
#' @examples
#' set.seed(1)
#' d <- data.frame(arm = factor(rep(c("ctl", "trt"), 100)),
#'                 age = stats::rnorm(200, 60, 10))
#' sim <- sest_simulate(d, "arm", cuts = 2,
#'   rates = list(recurrence = c(0.15, 0.05), death = c(0.02, 0.03),
#'                death_after = c(0.4, 0.3)),
#'   arm_effects = list(recurrence = c(trt = -0.4)),
#'   covariate_effects = list(death = c(age = 0.03)),
#'   censor_time = 8, times = 5, tau = 5, seed = 1L, n_mc = 1e5)
#' sim$truth
#' @family simulation
#' @seealso [sest_contrast()], [sest_cr_contrast()], [sest_pseudo()].
#' @export
sest_simulate <- function(data, arm, cuts = numeric(0), rates,
                          arm_effects = list(), covariate_effects = list(),
                          arm_modifiers = list(), fade_time = NULL,
                          fade_factor = 0, censor_time, times, tau,
                          reference = NULL, seed = 1L, n_mc = 1e5) {
  trans <- c("recurrence", "death", "death_after")
  if (!is.data.frame(data) || !arm %in% names(data)) {
    .sest_refuse("bad_argument", "`arm` must name a column of `data`.")
  }
  if (length(cuts) && (!is.numeric(cuts) || any(cuts <= 0) ||
                       is.unsorted(cuts, strictly = TRUE))) {
    .sest_refuse("bad_argument", "`cuts` must be increasing positive times.")
  }
  if (!is.list(rates) || !all(trans %in% names(rates)) ||
      any(vapply(rates[trans], function(r) {
        !is.numeric(r) || length(r) != length(cuts) + 1L || any(r < 0)
      }, logical(1)))) {
    .sest_refuse("bad_argument", "`rates` must hold non-negative ",
                 "`recurrence`, `death` and `death_after` vectors of length ",
                 length(cuts) + 1L, ".")
  }
  for (arg in c("arm_effects", "covariate_effects", "arm_modifiers")) {
    eff <- get(arg)
    if (!is.list(eff) || (length(eff) > 0L &&
                          (is.null(names(eff)) || !all(names(eff) %in% trans)))) {
      .sest_refuse("bad_argument", "`", arg, "` must be a list named by ",
                   "transitions: ", paste(trans, collapse = ", "), ".")
    }
  }
  if (!is.null(fade_time)) .sest_check_time(fade_time, "fade_time")
  if (!is.numeric(censor_time) || !length(censor_time) %in% c(1L, nrow(data)) ||
      any(!is.finite(censor_time)) || any(censor_time <= 0)) {
    .sest_refuse("bad_argument", "`censor_time` must be one positive time ",
                 "or one per row.")
  }
  .sest_check_time(tau, "tau")
  if (!is.numeric(times) || length(times) == 0L || any(!is.finite(times)) ||
      any(times <= 0)) {
    .sest_refuse("bad_argument", "`times` must be positive finite times.")
  }
  a <- data[[arm]]
  lv <- if (is.factor(a)) levels(droplevels(a)) else sort(unique(a))
  lv <- as.character(lv)
  reference <- reference %||% lv[1L]
  if (length(reference) != 1L || !as.character(reference) %in% lv) {
    .sest_refuse("bad_argument", "`reference` must be one level of the arm: ",
                 paste(lv, collapse = ", "), ".")
  }
  lv <- c(as.character(reference), setdiff(lv, as.character(reference)))
  .sest_check_count(n_mc, "n_mc", 1L)
  n_mc <- as.integer(n_mc)

  # Centred covariates named in any effect.
  covs <- unique(unlist(lapply(c(covariate_effects, arm_modifiers), names)))
  if (!all(covs %in% names(data)) ||
      !all(vapply(data[covs], is.numeric, logical(1))) ||
      anyNA(data[c(arm, covs)])) {
    .sest_refuse("bad_argument", "every covariate named in the effects must ",
                 "be a numeric column of `data` with no missing values.")
  }
  zc <- if (length(covs)) {
    sweep(as.matrix(data[covs]), 2L, colMeans(as.matrix(data[covs])))
  } else {
    matrix(0, nrow(data), 0L)
  }
  for (nm in names(arm_effects)) {
    if (!all(names(arm_effects[[nm]]) %in% lv[-1L])) {
      .sest_refuse("bad_argument", "`arm_effects$", nm, "` must be named by ",
                   "non-reference arm levels: ", paste(lv[-1L], collapse = ", "))
    }
  }
  edges <- sort(unique(c(0, cuts, fade_time, Inf)))
  base_k <- findInterval(edges[-length(edges)], c(0, cuts, Inf))
  after_fade <- if (is.null(fade_time)) {
    rep(FALSE, length(edges) - 1L)
  } else {
    edges[-length(edges)] >= fade_time
  }

  # Per-row log multipliers before and after the fade, per transition.
  lin <- function(eff, z) {
    if (is.null(eff) || !length(eff)) return(numeric(nrow(z)))
    drop(z[, names(eff), drop = FALSE] %*% eff)
  }
  rate_matrix <- function(rows, arm_level) {
    z <- zc[rows, , drop = FALSE]
    stats::setNames(lapply(trans, function(q) {
      cov_lp <- lin(covariate_effects[[q]], z)
      arm_lp <- if (identical(arm_level, lv[1L])) {
        numeric(length(rows))
      } else {
        (arm_effects[[q]][arm_level] %||% 0) %|NA|% 0 +
          lin(arm_modifiers[[q]], z)
      }
      f <- ifelse(after_fade, fade_factor, 1)
      base <- rates[[q]][base_k]
      exp(outer(cov_lp, rep(1, length(base))) + outer(arm_lp, f)) *
        rep(base, each = length(rows))
    }), trans)
  }

  # Exact route.
  exact <- do.call(rbind, lapply(lv, function(l) {
    r <- rate_matrix(seq_len(nrow(data)), l)
    v <- .sest_idm_exact(r, edges, times, tau)
    data.frame(estimand = names(v), time = .sest_idm_times(times, tau),
               arm = l, exact = unname(v), stringsAsFactors = FALSE)
  }))

  out <- .sest_with_seed(seed, {
    # Monte Carlo route: common rows and random numbers across arms.
    rows <- sample.int(nrow(data), n_mc, replace = TRUE)
    u <- matrix(stats::rexp(3L * n_mc), n_mc, 3L)
    mc_vals <- lapply(lv, function(l) {
      h <- .sest_idm_draw(rate_matrix(rows, l), edges, u)
      .sest_idm_mc_values(h, times, tau)
    })
    # The planted data set itself.
    hist <- .sest_idm_draw_own(data, arm, lv, rate_matrix, edges)
    list(mc = mc_vals, hist = hist)
  })

  mc <- do.call(rbind, lapply(seq_along(lv), function(j) {
    m <- out$mc[[j]]
    data.frame(arm = lv[j], mc = colMeans(m), mc_se = apply(m, 2L, stats::sd) /
                 sqrt(n_mc), stringsAsFactors = FALSE)
  }))
  truth <- cbind(exact, mc[, c("mc", "mc_se")], reference = NA_character_)
  # Contrasts: paired Monte Carlo differences.
  con <- do.call(rbind, lapply(seq_along(lv)[-1L], function(j) {
    dm <- out$mc[[j]] - out$mc[[1L]]
    e <- exact$exact[exact$arm == lv[j]] - exact$exact[exact$arm == lv[1L]]
    data.frame(estimand = exact$estimand[exact$arm == lv[j]],
               time = exact$time[exact$arm == lv[j]], arm = lv[j], exact = e,
               mc = colMeans(dm), mc_se = apply(dm, 2L, stats::sd) / sqrt(n_mc),
               reference = lv[1L], stringsAsFactors = FALSE)
  }))
  truth <- rbind(truth, con)
  truth$z <- (truth$mc - truth$exact) / truth$mc_se
  truth$z[truth$mc_se == 0 & truth$mc == truth$exact] <- 0
  truth <- truth[, c("estimand", "time", "arm", "reference", "exact", "mc",
                     "mc_se", "z")]
  rownames(truth) <- NULL
  if (any(!is.finite(truth$z)) || any(abs(truth$z) > 5)) {
    .sest_refuse("truth_routes_disagree", sprintf(paste0(
      "the exact and Monte Carlo truths disagree (largest |z| = %.2f); the ",
      "rates may be too high for the horizon, leaving too few subjects at ",
      "risk; lower them or shorten `times` and `tau`."), max(abs(truth$z))))
  }

  # Administrative censoring of the planted histories.
  h <- out$hist
  cens <- rep_len(censor_time, nrow(data))
  first <- pmin(h$t_rec, h$t_death0)
  first_type <- ifelse(h$t_rec < h$t_death0, 1L, 2L)
  d_time <- ifelse(h$t_rec < h$t_death0, h$t_death1, h$t_death0)
  data$efs_time <- pmin(first, cens)
  data$efs_event <- factor(ifelse(first <= cens, first_type, 0L), levels = 0:2,
                           labels = c("censor", "recurrence", "death"))
  data$os_time <- pmin(d_time, cens)
  data$os_status <- as.integer(d_time <= cens)

  structure(list(data = data, truth = truth, reference = lv[1L], levels = lv,
                 times = times, tau = tau, seed = as.integer(seed),
                 n_mc = n_mc),
            class = "sest_simulation")
}

`%|NA|%` <- function(a, b) ifelse(is.na(a), b, a)

.sest_idm_times <- function(times, tau) {
  c(times, tau, times, tau, times, tau)
}

# Closed-form state probabilities and areas through constant-rate pieces.
# `r` holds rows x pieces rate matrices for the three transitions.
.sest_idm_exact <- function(r, edges, times, tau) {
  ex <- function(x, u) ifelse(x > 1e-12, -expm1(-x * u) / x, u)
  piece_eval <- function(t_end) {
    # Returns per-row p0, p1, F_rec at t_end and the areas of (p0 + p1), F_rec
    # and p0 over [0, t_end].
    n <- nrow(r[[1L]])
    p0 <- rep(1, n)
    p1 <- f <- area_os <- area_f <- area_efs <- numeric(n)
    for (k in seq_len(length(edges) - 1L)) {
      if (edges[k] >= t_end) break
      u <- min(t_end, edges[k + 1L]) - edges[k]
      a <- r$recurrence[, k]
      b <- r$death[, k]
      cc <- r$death_after[, k]
      kk <- a + b
      e_k <- exp(-kk * u)
      e_c <- exp(-cc * u)
      same <- abs(cc - kk) < 1e-9
      p01 <- ifelse(same, a * u * e_c, a / ifelse(same, 1, cc - kk) * (e_k - e_c))
      int_p01 <- ifelse(same,
                        a * ifelse(cc > 1e-12, (1 - e_c * (1 + cc * u)) / cc^2,
                                   u^2 / 2),
                        a / ifelse(same, 1, cc - kk) * (ex(kk, u) - ex(cc, u)))
      frac <- ifelse(kk > 0, a / ifelse(kk > 0, kk, 1), 0)
      area_os <- area_os + p0 * ex(kk, u) + p0 * int_p01 + p1 * ex(cc, u)
      area_f <- area_f + f * u + p0 * frac * (u - ex(kk, u))
      area_efs <- area_efs + p0 * ex(kk, u)
      f <- f + p0 * frac * (1 - e_k)
      p1 <- p0 * p01 + p1 * e_c
      p0 <- p0 * e_k
    }
    list(os = mean(p0 + p1), f = mean(f), efs = mean(p0),
         area_os = mean(area_os), area_f = mean(area_f),
         area_efs = mean(area_efs))
  }
  s <- lapply(times, piece_eval)
  m <- piece_eval(tau)
  c(stats::setNames(vapply(s, `[[`, numeric(1), "os"), rep("os_survival", length(times))),
    os_rmst = m$area_os,
    stats::setNames(vapply(s, `[[`, numeric(1), "f"), rep("rec_cif", length(times))),
    rec_time_lost = m$area_f,
    stats::setNames(vapply(s, `[[`, numeric(1), "efs"), rep("efs_survival", length(times))),
    efs_rmst = m$area_efs)
}

# Draw a time from start `s` under piecewise-constant rates `rr` (rows x
# pieces), with unit-exponential variates `e`.
.sest_pwe_invert <- function(s, rr, edges, e) {
  out <- rep(NA_real_, length(s))
  remaining <- e
  for (k in seq_len(length(edges) - 1L)) {
    act <- is.na(out) & edges[k + 1L] > s
    if (!any(act)) next
    st <- pmax(edges[k], s[act])
    rk <- rr[act, k]
    if (is.infinite(edges[k + 1L])) {
      out[act] <- ifelse(rk > 0, st + remaining[act] / rk, Inf)
      next
    }
    cap <- rk * (edges[k + 1L] - st)
    hit <- remaining[act] <= cap
    idx <- which(act)
    out[idx[hit]] <- st[hit] + remaining[idx[hit]] / rk[hit]
    remaining[idx[!hit]] <- remaining[idx[!hit]] - cap[!hit]
  }
  out
}

# Uncensored illness-death histories for rate matrices `r` and variates `u`.
.sest_idm_draw <- function(r, edges, u) {
  n <- nrow(u)
  t_rec <- .sest_pwe_invert(numeric(n), r$recurrence, edges, u[, 1L])
  t_d0 <- .sest_pwe_invert(numeric(n), r$death, edges, u[, 2L])
  rec_first <- t_rec < t_d0
  t_d1 <- rep(Inf, n)
  if (any(rec_first)) {
    t_d1[rec_first] <- .sest_pwe_invert(
      t_rec[rec_first], r$death_after[rec_first, , drop = FALSE], edges,
      u[rec_first, 3L])
  }
  list(t_rec = t_rec, t_death0 = t_d0, t_death1 = t_d1)
}

# Per-draw contributions whose means are the estimands, in the order of
# .sest_idm_exact().
.sest_idm_mc_values <- function(h, times, tau) {
  rec_first <- h$t_rec < h$t_death0
  d_time <- ifelse(rec_first, h$t_death1, h$t_death0)
  r_time <- ifelse(rec_first, h$t_rec, Inf)
  e_time <- pmin(h$t_rec, h$t_death0)
  cbind(
    vapply(times, function(t) as.numeric(d_time > t), numeric(length(d_time))),
    pmin(d_time, tau),
    vapply(times, function(t) as.numeric(r_time <= t), numeric(length(d_time))),
    pmax(tau - r_time, 0),
    vapply(times, function(t) as.numeric(e_time > t), numeric(length(d_time))),
    pmin(e_time, tau))
}

# Histories for the rows of `data` under their own arms.
.sest_idm_draw_own <- function(data, arm, lv, rate_matrix, edges) {
  n <- nrow(data)
  u <- matrix(stats::rexp(3L * n), n, 3L)
  out <- list(t_rec = numeric(n), t_death0 = numeric(n), t_death1 = numeric(n))
  for (l in lv) {
    i <- which(as.character(data[[arm]]) == l)
    if (!length(i)) next
    h <- .sest_idm_draw(rate_matrix(i, l), edges, u[i, , drop = FALSE])
    for (nm in names(out)) out[[nm]][i] <- h[[nm]]
  }
  out
}

#' @export
print.sest_simulation <- function(x, ...) {
  cat(sprintf(paste0("<sest_simulation> %d rows; reference arm %s; seed %d; ",
                     "%g Monte Carlo draws per arm\n"),
              nrow(x$data), x$reference, x$seed, x$n_mc))
  print(x$truth, row.names = FALSE, digits = 4L)
  invisible(x)
}
