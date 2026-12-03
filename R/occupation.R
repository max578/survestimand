# -- State occupation in an illness-death model ---------------------------------

#' State occupation and time in state for an illness-death model
#'
#' For an illness-death process (alive without the intermediate event, alive
#' after it, dead), estimate in each arm the probability of being in each state
#' at `times` and the mean time spent in each state up to `tau`, and their
#' differences from a reference arm.
#'
#' @details
#' **Input.** One row per subject in wide form: the time and status of the
#' intermediate event (`illness`, for example recurrence) and of death. The
#' function builds the counting-process layout itself: a subject whose illness
#' comes before death moves to the illness state at the illness time and is
#' followed to death or censoring; otherwise the subject leaves the first state
#' by death or is censored. Two cases are recorded and counted in the result:
#' an illness on the same day as death counts as a direct move to death
#' (`n_same_time`), as in `survival::tmerge()`; and a subject whose illness
#' follow-up ends (illness status 0) before the death time is censored at the
#' end of the illness follow-up (`n_truncated`), because the state after that
#' time is unknown. An illness time after the death time is refused.
#'
#' **`method = "aalen_johansen"`** (unadjusted) fits the Aalen-Johansen
#' estimator of the state occupation probabilities in each arm through
#' `survival::survfit()` on the multi-state layout. Standard errors are its
#' infinitesimal-jackknife errors; the time in state is the restricted mean of
#' each state's occupation curve (`summary(fit, rmean = tau)`), with its error.
#' Arm differences take the errors of the two arms as independent.
#'
#' **`method = "pseudo"`** (adjusted) computes, for every subject, the
#' pseudo-observation of each state's occupation probability at each of
#' `times` and of each state's time to `tau` from the pooled Aalen-Johansen fit
#' (`survival::pseudo()`), regresses them on the right-hand side of `formula`
#' with an identity link, and standardises over the sample as
#' [sest_pseudo()] does, with a sandwich (HC0) error. Under randomisation the
#' arm contrast estimates the marginal difference even if the covariate part of
#' the linear model is wrong, provided censoring does not depend on the
#' covariates.
#'
#' The three probabilities at a time sum to one, and the three times in state
#' sum to `tau`; the contrasts of each set sum to zero.
#'
#' @param formula A one-sided formula `~ arm + covariates`. The Aalen-Johansen
#'   method uses the arm only.
#' @param data A data frame, one row per subject.
#' @param arm Name of the arm column; it must be on the right-hand side.
#' @param illness Character vector of two column names: the time and the 0/1
#'   status of the intermediate event.
#' @param death Character vector of two column names: the time and the 0/1
#'   status of death.
#' @param times Numeric times for the occupation probabilities.
#' @param tau Single horizon for the time in each state.
#' @param method `"aalen_johansen"` or `"pseudo"`.
#' @param states Names of the three states, in the order: alive without the
#'   intermediate event, alive after it, dead.
#' @param reference Reference arm level (default: the first level).
#' @param conf_level Confidence level.
#'
#' @returns A `sest_contrast` list (see [sest_contrast()]) whose `arms` and
#'   `contrasts` carry an extra column `state`, with estimands `"occupation"`
#'   (probability of being in the state at `time`) and `"time_in_state"`
#'   (mean time in the state up to `time = tau`); plus `states`, `n_same_time`
#'   and `n_truncated`.
#'
#' @references
#' Andersen PK, Keiding N. Interpretability and importance of functionals in
#' competing risks and multistate models. *Statistics in Medicine* 2012;
#' 31(11-12): 1074-1088. \doi{10.1002/sim.4385}
#'
#' Andersen PK, Klein JP. Regression analysis for multistate models based on a
#' pseudo-value approach, with applications to bone marrow transplantation
#' studies. *Scandinavian Journal of Statistics* 2007; 34(1): 3-16.
#' \doi{10.1111/j.1467-9469.2006.00526.x}
#'
#' @examples
#' mg <- survival::mgus2
#' mg <- mg[stats::complete.cases(mg[, c("ptime", "pstat", "futime", "death")]), ]
#' sest_occupation(~ sex, mg, arm = "sex", illness = c("ptime", "pstat"),
#'                 death = c("futime", "death"), times = 120, tau = 240)
#' @family estimands-and-tests
#' @seealso [sest_cr_contrast()], [sest_pseudo()], [sest_simulate()].
#' @export
sest_occupation <- function(formula, data, arm, illness, death, times = NULL,
                            tau = NULL,
                            method = c("aalen_johansen", "pseudo"),
                            states = c("event_free", "illness", "death"),
                            reference = NULL, conf_level = 0.95) {
  method <- .sest_match_arg(method, c("aalen_johansen", "pseudo"), "method")
  .sest_check_conf_level(conf_level)
  .sest_check_data(data)
  if (!inherits(formula, "formula") || length(formula) != 2L) {
    .sest_refuse("bad_argument", "`formula` must be one-sided: ",
                 "`~ arm + covariates`.")
  }
  if (!is.character(arm) || length(arm) != 1L || !arm %in% names(data) ||
      !arm %in% all.vars(formula)) {
    .sest_refuse("bad_argument", "`arm` must name one column of `data` that ",
                 "is on the right-hand side of `formula`.")
  }
  for (nm in c("illness", "death")) {
    cols <- get(nm)
    if (!is.character(cols) || length(cols) != 2L || !all(cols %in% names(data))) {
      .sest_refuse("bad_argument", "`", nm, "` must name two columns of ",
                   "`data`: a time and a 0/1 status.")
    }
  }
  if (!is.character(states) || length(states) != 3L || anyDuplicated(states)) {
    .sest_refuse("bad_argument", "`states` must be three distinct names.")
  }
  if (is.null(times) && is.null(tau)) {
    .sest_refuse("bad_argument", "give `times`, `tau` or both.")
  }
  if (!is.null(times)) .sest_check_times(times, "times", null_ok = FALSE)
  if (!is.null(tau)) .sest_check_time(tau, "tau")

  needed <- unique(c(all.vars(formula), arm, illness, death))
  data <- data[stats::complete.cases(data[, needed, drop = FALSE]), , drop = FALSE]
  if (nrow(data) == 0L) {
    .sest_refuse("no_rows", "no row is complete on the columns needed.")
  }
  layout <- .sest_idm_layout(data[[illness[1L]]], data[[illness[2L]]],
                             data[[death[1L]]], data[[death[2L]]])

  a <- data[[arm]]
  lv <- if (is.factor(a)) levels(droplevels(a)) else sort(unique(a))
  if (length(lv) < 2L) {
    .sest_refuse("one_group", "the arm has fewer than two levels in `data`.")
  }
  reference <- reference %||% lv[1L]
  if (!reference %in% lv) {
    .sest_refuse("bad_argument", "`reference` is not a level of the arm.")
  }
  lv <- as.character(c(reference, setdiff(lv, reference)))
  horizon <- max(c(times, tau))
  last <- min(vapply(lv, function(l) {
    max(layout$end[as.character(a) == l])
  }, numeric(1)))
  if (horizon > last) {
    .sest_refuse("horizon_beyond_data", sprintf(paste0(
      "the horizon %g is past the last observed time (%g) in at least one ",
      "arm."), horizon, last))
  }

  long <- layout$long
  long$.arm <- as.character(a)[long$.id]
  if (identical(method, "aalen_johansen")) {
    rows <- lapply(lv, function(l) {
      d_local <- long[long$.arm == l, , drop = FALSE]
      sf <- .sest_backend(do.call(survival::survfit, list(
        formula = survival::Surv(.tstart, .tstop, .event) ~ 1, data = d_local,
        id = quote(.id))), "survival")
      out <- .sest_occupation_values(sf, times, tau, states)
      out$arm <- l
      out
    })
    arms <- do.call(rbind, rows)
    arms <- .sest_occupation_finish_arms(arms, conf_level)
    con <- do.call(rbind, lapply(lv[-1L], function(l) {
      x <- arms[arms$arm == l, ]
      r <- arms[arms$arm == lv[1L], ]
      est <- x$estimate - r$estimate
      se <- sqrt(x$se^2 + r$se^2)
      data.frame(estimand = x$estimand, time = x$time, state = x$state,
                 arm = l, reference = lv[1L], estimate = est, se = se,
                 stringsAsFactors = FALSE)
    }))
    con <- .sest_occupation_finish_arms(con, conf_level)
    interval <- "delta"
    adjustment <- "none (Aalen-Johansen within each arm)"
  } else {
    sf <- .sest_backend(do.call(survival::survfit, list(
      formula = survival::Surv(.tstart, .tstop, .event) ~ 1, data = long,
      id = quote(.id), model = TRUE)), "survival")
    d <- data
    d[[arm]] <- factor(as.character(d[[arm]]), levels = lv)
    rhs <- stats::delete.response(stats::terms(formula))
    pieces <- list()
    if (!is.null(times)) {
      ps <- .sest_backend(survival::pseudo(sf, times = times, type = "pstate"),
                          "survival")
      ps <- array(ps, dim = c(nrow(data), length(sf$states), length(times)))
      for (k in seq_along(times)) {
        for (s in seq_along(states)) {
          pieces[[length(pieces) + 1L]] <- list(
            estimand = "occupation", time = times[k], state = states[s],
            y = ps[, s, k])
        }
      }
    }
    if (!is.null(tau)) {
      ps <- .sest_backend(survival::pseudo(sf, times = tau, type = "sojourn"),
                          "survival")
      ps <- matrix(ps, nrow = nrow(data))
      for (s in seq_along(states)) {
        pieces[[length(pieces) + 1L]] <- list(
          estimand = "time_in_state", time = tau, state = states[s],
          y = ps[, s])
      }
    }
    std <- lapply(pieces, function(p) {
      res <- .sest_pseudo_standardise(rhs, d, arm, lv, p$y, conf_level)
      res$arms <- cbind(estimand = p$estimand, time = p$time, state = p$state,
                        res$arms, stringsAsFactors = FALSE)
      res$contrasts <- cbind(estimand = p$estimand, time = p$time,
                             state = p$state, res$contrasts,
                             stringsAsFactors = FALSE)
      res
    })
    arms <- do.call(rbind, lapply(std, `[[`, "arms"))
    con <- do.call(rbind, lapply(std, `[[`, "contrasts"))
    interval <- "sandwich"
    adjustment <- "pseudo-observation regression"
  }
  arms <- arms[, c("estimand", "time", "state", "arm", "estimate", "se",
                   "conf_low", "conf_high")]
  con <- con[, c("estimand", "time", "state", "arm", "reference", "estimate",
                 "se", "conf_low", "conf_high")]
  rownames(arms) <- rownames(con) <- NULL
  structure(
    list(arms = arms, contrasts = con, interval = interval,
         n_boot = NA_integer_, n_boot_failed = NA_integer_,
         conf_level = conf_level, method = method, adjustment = adjustment,
         seed = NA_integer_, n = nrow(data), states = states,
         n_same_time = layout$n_same_time, n_truncated = layout$n_truncated),
    class = "sest_contrast")
}

# Counting-process layout of illness-death data given in wide form. States of
# `.event`: censor, then the illness, then death.
.sest_idm_layout <- function(t_ill, s_ill, t_death, s_death) {
  ok <- function(s) all(s %in% c(0, 1))
  if (!is.numeric(t_ill) || !is.numeric(t_death) || any(t_ill < 0) ||
      any(t_death < 0) || !ok(s_ill) || !ok(s_death)) {
    .sest_refuse("bad_response", "the times must be non-negative numbers and ",
                 "the statuses 0 or 1.")
  }
  n_bad <- sum(t_ill > t_death)
  if (n_bad > 0L) {
    .sest_refuse("bad_response", n_bad, if (n_bad == 1L) " subject has" else
      " subjects have", " an illness time after the death time.")
  }
  n <- length(t_ill)
  same <- s_ill == 1 & s_death == 1 & t_ill == t_death
  ill <- s_ill == 1 & t_ill < t_death
  truncated <- s_ill == 0 & t_ill < t_death
  end <- ifelse(truncated, t_ill, t_death)
  d_end <- ifelse(truncated, 0, s_death)
  if (any(end <= 0)) {
    .sest_refuse("bad_response", "every subject needs a positive follow-up.")
  }
  if (any(ill & t_ill <= 0)) {
    .sest_refuse("bad_response", "an illness at time 0 cannot be placed.")
  }
  lev <- c("censor", "illness", "death")
  first <- data.frame(.id = seq_len(n), .tstart = 0,
                      .tstop = ifelse(ill, t_ill, end),
                      .event = ifelse(ill, "illness",
                                      ifelse(d_end == 1, "death", "censor")),
                      stringsAsFactors = FALSE)
  second <- data.frame(.id = which(ill), .tstart = t_ill[ill],
                       .tstop = end[ill],
                       .event = ifelse(d_end[ill] == 1, "death", "censor"),
                       stringsAsFactors = FALSE)
  long <- rbind(first, second)
  long <- long[order(long$.id, long$.tstart), , drop = FALSE]
  long$.event <- factor(long$.event, levels = lev)
  rownames(long) <- NULL
  list(long = long, end = end, n_same_time = sum(same),
       n_truncated = sum(truncated))
}

# Occupation probabilities at `times` and time in state to `tau` from a
# one-sample multi-state survfit whose states are (s0), illness, death.
.sest_occupation_values <- function(sf, times, tau, states) {
  # A state that no subject entered is left out by survfit; it scores zero.
  idx <- match(c("(s0)", "illness", "death"), sf$states)
  out <- NULL
  if (!is.null(times)) {
    ss <- summary(sf, times = times, extend = TRUE)
    p <- matrix(ss$pstate, nrow = length(times))
    se <- matrix(ss$std.err, nrow = length(times))
    for (s in seq_along(states)) {
      est_s <- if (is.na(idx[s])) rep(0, length(times)) else p[, idx[s]]
      se_s <- if (is.na(idx[s])) rep(0, length(times)) else se[, idx[s]]
      out <- rbind(out, data.frame(estimand = "occupation", time = times,
                                   state = states[s], estimate = est_s,
                                   se = se_s, stringsAsFactors = FALSE))
    }
  }
  if (!is.null(tau)) {
    tab <- summary(sf, rmean = tau)$table
    for (s in seq_along(states)) {
      est_s <- if (is.na(idx[s])) 0 else unname(tab[idx[s], "rmean"])
      se_s <- if (is.na(idx[s])) 0 else unname(tab[idx[s], "se(rmean)"])
      out <- rbind(out, data.frame(estimand = "time_in_state", time = tau,
                                   state = states[s], estimate = est_s,
                                   se = se_s, stringsAsFactors = FALSE))
    }
  }
  out
}

.sest_occupation_finish_arms <- function(x, conf_level) {
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  x$conf_low <- x$estimate - z * x$se
  x$conf_high <- x$estimate + z * x$se
  x
}
