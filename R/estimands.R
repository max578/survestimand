# -- Decision-relevant estimands ----------------------------------------------
# Two summaries that live above any single fit: the non-parametric cumulative
# incidence of competing events (the Aalen-Johansen estimator, via a multi-state
# survfit), and the restricted mean survival time (the area under the survival
# curve to a horizon). Both are the quantities a decision actually turns on, and
# both read straight off the established survival machinery.

#' Compute cumulative incidence for competing risks
#'
#' The Aalen-Johansen estimator of the cumulative incidence function for each
#' competing event, computed from a multi-state `survival::survfit()`. Unlike one
#' minus a cause-specific Kaplan-Meier, this accounts for the competing events
#' and so sums, across causes, to the overall failure probability.
#'
#' @param formula A model formula whose response is a multi-state
#'   `survival::Surv(time, event)` with `event` a factor whose first level is
#'   censoring. The right-hand side is `1` or grouping variables.
#' @param data A data frame.
#' @param ... Passed to `survival::survfit()`.
#'
#' @returns A data frame with `time`, `group` (the stratum, or `"all"`),
#'   `cause`, `cif` (the cumulative incidence) and `cif_se` (its standard error).
#' @examples
#' mg <- survival::mgus2
#' mg$etime <- with(mg, ifelse(pstat == 1, ptime, futime))
#' mg$event <- with(mg, factor(ifelse(pstat == 1, "pcm",
#'                             ifelse(death == 1, "death", "censor")),
#'                             levels = c("censor", "pcm", "death")))
#' ci <- sest_cuminc(survival::Surv(etime, event) ~ 1, mg)
#' head(ci)
#' @family model-fitting
#' @seealso [survestimand()] with `method = "fine_gray"` for a regression on the
#'   subdistribution hazard.
#' @export
sest_cuminc <- function(formula, data, ...) {
  .sest_check_formula(formula)
  .sest_check_data(data)
  y <- .sest_response(formula, data)
  if (is.null(attr(y, "states"))) {
    .sest_refuse("bad_response", "sest_cuminc() needs a multi-state ",
                 "`Surv(time, event)` response with `event` a factor whose ",
                 "first level is censoring.")
  }
  raw <- .sest_backend(survival::survfit(formula, data = data, ...),
                       "survival")

  # Every state except the event-free "(s0)" is a competing event; its column of
  # the state-occupancy matrix is that event's cumulative incidence.
  event_states <- setdiff(raw$states, "(s0)")
  cols <- match(event_states, colnames(raw$pstate))
  se <- raw$std.err
  grp <- if (is.null(raw$strata)) {
    rep("all", length(raw$time))
  } else {
    rep(names(raw$strata), raw$strata)
  }

  out <- do.call(rbind, lapply(seq_along(event_states), function(k) {
    j <- cols[k]
    data.frame(
      time = raw$time, group = grp, cause = event_states[k],
      cif = raw$pstate[, j],
      cif_se = if (is.null(se)) NA_real_ else se[, j],
      stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  out
}

#' Compute the restricted mean survival time
#'
#' The restricted mean survival time (RMST) to a horizon `tau`: the area under
#' the survival curve on `[0, tau]`, a decision-relevant summary that stays
#' defined when the median is not reached. Parametric, spline and cure fits use
#' flexsurv's RMST; its standard error and interval come from 1000 draws of the
#' parameters from their asymptotic normal distribution, seeded by `seed`.
#' Cox-family and non-parametric fits use the area under `survival::survfit()`
#' with its standard error.
#'
#' @param fit A [sest_fit] of kind `"parametric"`, `"spline"`, `"cure"`,
#'   `"cox"` or `"nonparametric"`. Frailty, interval-censored, competing-risk
#'   and recurrent-event fits, and Cox fits with a `(start, stop]` response,
#'   have no single survival curve and are refused.
#' @param tau Numeric horizon (a single positive time) the mean is restricted
#'   to. A horizon past the last observed time (in any group, for a
#'   Kaplan-Meier fit with groups) is refused.
#' @param newdata A data frame of covariate profiles for the model-based fits.
#'   The default is one profile at the means of the covariates: a numeric 1/2
#'   arm is set to 1.5, and a factor enters through the means of its indicator
#'   columns. Give `newdata` for a profile that exists.
#' @param seed Integer seed for the simulated interval of parametric, spline
#'   and cure fits. The caller's random-number state is restored.
#' @param conf_level Confidence level of the interval.
#'
#' @returns A data frame with `tau`, `profile` (the row of `newdata`, or the
#'   group of a Kaplan-Meier fit), `group` (the group label of a Kaplan-Meier
#'   fit with groups, otherwise `NA`), `rmst`, `se`, `conf_low` and
#'   `conf_high`. The interval of a parametric, spline or cure fit is the
#'   percentile interval of the simulated restricted means; that of a Cox or
#'   Kaplan-Meier fit is the normal interval from the standard error.
#'
#' @details
#' \deqn{RMST(\tau) = \int_0^{\tau} S(t)\,dt}
#' where \eqn{S(t)} is the (model-based or Kaplan-Meier) survival function.
#' Restricting the integral to \eqn{[0, \tau]} keeps the summary defined and
#' identifiable from the observed follow-up even when the survival curve
#' never crosses one-half.
#'
#' @examples
#' fit <- survestimand(survival::Surv(time, status) ~ 1, survival::lung, method = "km")
#' sest_rmst(fit, tau = 365)
#' @family model-fitting
#' @seealso [sest_curve()] for the curve the mean integrates.
#' @export
sest_rmst <- function(fit, tau, newdata = NULL, seed = 1L,
                      conf_level = 0.95) {
  .sest_check_fit(fit)
  .sest_check_time(tau, "tau")
  .sest_check_conf_level(conf_level)
  engine <- .sest_check_has_curve(fit)
  .sest_check_seed(seed)
  if (identical(engine, "cox") &&
      identical(attr(fit@fit$y, "type"), "counting")) {
    .sest_refuse("not_supported", "a (start, stop] Cox fit has no single ",
                 "survival curve to integrate: its covariates may change ",
                 "over time.")
  }
  last <- .sest_last_time(fit, engine)
  if (tau > last) {
    .sest_refuse("horizon_beyond_data", sprintf(paste0(
      "`tau` = %g is past the last observed time (%g%s); choose a `tau` ",
      "within follow-up."), tau, last,
      if (identical(engine, "km") && !is.null(fit@fit$strata)) {
        " in at least one group"
      } else {
        ""
      }))
  }

  # Parametric / spline / cure: the backend's own restricted mean and interval.
  if (identical(engine, "flexsurv")) {
    s <- .sest_backend(
      .sest_with_seed(seed, summary(
        fit@fit, type = "rmst", t = tau, newdata = newdata,
        ci = TRUE, se = TRUE, cl = conf_level, tidy = TRUE)),
      fit@backend)
    return(data.frame(
      tau = tau, profile = seq_len(nrow(s)), group = NA_character_,
      rmst = s$est, se = s$se, conf_low = s$lcl, conf_high = s$ucl,
      stringsAsFactors = FALSE))
  }

  # Cox-family / non-parametric: area under the survfit curve to tau.
  sf <- if (identical(engine, "km")) {
    fit@fit
  } else {
    .sest_backend(.sest_survfit(fit@fit, newdata), fit@backend)
  }
  out <- .sest_backend(.sest_rmst_from_survfit(sf, tau, conf_level),
                       "survival")
  if (!identical(engine, "km") || is.null(sf$strata)) {
    out$group <- NA_character_
  }
  out
}

# The last observed time of the data a fit was made on; for a Kaplan-Meier
# fit with groups, the earliest of the groups' last times.
.sest_last_time <- function(fit, engine) {
  raw <- fit@fit
  switch(engine,
    flexsurv = max(raw$data$Y[, "stop"]),
    cox = max(raw$y[, 1L]),
    km = if (is.null(raw$strata)) {
      max(raw$time)
    } else {
      min(vapply(split(raw$time, rep(seq_along(raw$strata), raw$strata)),
                 max, numeric(1L)))
    })
}

# Restricted mean and its standard error from a survfit, read off the survival
# package's own `rmean` table so the number matches the reference implementation.
.sest_rmst_from_survfit <- function(sf, tau, conf_level = 0.95) {
  tab <- summary(sf, rmean = tau)$table
  if (is.null(dim(tab))) {
    tab <- matrix(tab, nrow = 1L, dimnames = list("all", names(tab)))
  }
  cn <- colnames(tab)
  i_rm <- which(grepl("rmean", cn) & !grepl("se", cn))
  i_se <- which(grepl("rmean", cn) & grepl("se", cn))
  rmean <- as.numeric(tab[, i_rm])
  se <- if (length(i_se) > 0L) as.numeric(tab[, i_se]) else rep(NA_real_, length(rmean))
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  data.frame(
    tau = tau, profile = seq_along(rmean), group = rownames(tab),
    rmst = rmean, se = se,
    conf_low = rmean - z * se, conf_high = rmean + z * se,
    stringsAsFactors = FALSE)
}
