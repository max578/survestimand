# -- Small-sample power gate --------------------------------------------------
# Survival models identify from EVENTS, not rows: a trial with 500 censored
# subjects and 4 deaths carries four data points for the hazard. The
# events-per-variable (EPV) heuristic (Peduzzi et al. 1996; >= 10 events per
# predictor) is the standard guard. survestimand() runs it on every fit and
# records the verdict so a caller can choose to simplify, penalise, or abstain
# rather than trust over-fit coefficients.

#' Assess a fit's small-sample power (events per variable)
#'
#' Assess whether a survival model is identifiable from the available events.
#' Returns the event count, the predictor count, the events-per-variable ratio
#' and a verdict. [survestimand()] attaches this to every fit and warns when a
#' model is under-powered.
#'
#' @details
#' The event count comes from the last column of the `survival::Surv()` response.
#' For a multi-state response (competing risks) it is the number of events of
#' `cause`; without `cause` the count is not defined and the verdict is
#' `"unknown"`. For a
#' counting-process response (recurrent events) the count is the
#' number of event rows, not the number of distinct subjects.
#'
#' The predictor count is the number of parameters the right-hand side asks
#' the model to estimate: the columns of the fixed-effect model matrix, so a
#' factor with k levels counts k - 1 and an interaction counts its columns, plus
#' one variance for each random-effect term (`(1 | g)` counts one). `strata()` and
#' `cluster()` terms estimate no coefficient and are not counted. A penalised
#' spline counts its basis columns, not its effective degrees of freedom.
#'
#' @param formula A model formula with a `survival::Surv()` response.
#' @param data A data frame.
#' @param min_epv Numeric events-per-variable floor (default `10`).
#' @param cause For a multi-state response, the level of the event whose
#'   events are counted. [survestimand()] passes the `cause` of a
#'   `fine_gray` fit.
#'
#' @return A list: `n`, `n_events`, `n_predictors`, `events_per_variable`,
#'   `min_epv`, `underpowered` (logical), `verdict` (`"ok"` / `"underpowered"` /
#'   `"unknown"`) and `advice`.
#'
#' @references
#' Peduzzi P, Concato J, Kemper E, Holford TR, Feinstein AR. A simulation
#' study of the number of events per variable in logistic regression
#' analysis. *Journal of Clinical Epidemiology* 1996; 49(12): 1373-1379.
#' \doi{10.1016/S0895-4356(96)00236-3}
#'
#' @examples
#' df <- data.frame(time = rexp(40), status = rbinom(40, 1, 0.3),
#'                  x1 = rnorm(40), x2 = rnorm(40))
#' sest_power(survival::Surv(time, status) ~ x1 + x2, df)$verdict
#'
#' @family model-fitting
#' @seealso [survestimand()], which runs this gate on every fit.
#' @export
sest_power <- function(formula, data, min_epv = 10, cause = NULL) {
  .sest_check_formula(formula)
  .sest_check_data(data)
  if (!is.numeric(min_epv) || length(min_epv) != 1L || !is.finite(min_epv) ||
      min_epv <= 0) {
    .sest_refuse("bad_argument", "`min_epv` must be a single positive number.")
  }
  counts <- .sest_counts(formula, data, cause)
  n_pred <- .sest_n_params(formula, data)
  epv <- if (is.na(counts$n_events) || n_pred == 0L) {
    NA_real_
  } else {
    counts$n_events / n_pred
  }
  underpowered <- isTRUE(epv < min_epv)
  list(
    n = counts$n, n_events = counts$n_events, n_predictors = n_pred,
    events_per_variable = epv, min_epv = min_epv, underpowered = underpowered,
    verdict = if (is.na(epv)) "unknown" else if (underpowered) "underpowered" else "ok",
    advice = if (underpowered) {
      sprintf(paste0("only %.1f events per predictor (< %g): coefficients and ",
                     "standard errors are unreliable -- prefer a simpler model, a ",
                     "penalised fit, or abstain."), epv, min_epv)
    } else {
      NA_character_
    })
}

# Parameters the right-hand side asks a model to estimate: the columns of the
# fixed-effect model matrix (a factor with k levels is k - 1 columns, an
# interaction its product), plus one variance per random-effect term
# `(... | g)`. `strata()` and `cluster()` estimate no coefficient.
.sest_n_params <- function(formula, data) {
  labels <- attr(stats::terms(formula), "term.labels")
  no_coef <- grepl("^(survival::)?(strata|cluster)\\(", labels)
  random <- grepl("|", labels, fixed = TRUE)
  fixed <- labels[!no_coef & !random]
  n_fixed <- 0L
  if (length(fixed) > 0L) {
    rhs <- .sest_surv_formula(
      stats::reformulate(fixed, env = environment(formula)))
    n_fixed <- ncol(.sest_backend(stats::model.matrix(rhs, data),
                                  "the model matrix")) - 1L
  }
  as.integer(n_fixed + sum(random))
}

# -- Typed refusal --------------------------------------------------------
# When a caller asks survestimand() to abstain rather than warn on an
# under-powered fit, the EPV gate's verdict is handed back as a classed
# refusal instead of a fitted model. The class vector ends in "_refusal" so
# a leader-side gate can recognise it via the shared naming convention
# (`is_orchestra_decline()`) without depending on survestimand's namespace.

#' A classed refusal from the small-sample power gate
#'
#' Construct the typed "will not fit" token [survestimand()] returns when
#' `on_underpowered = "abstain"` and the events-per-variable gate
#' ([sest_power()]) flags the model as under-powered. Not signalled as a
#' condition -- returned as an ordinary value, so a caller inspects it with
#' [is_sest_refusal()] and needs no `tryCatch()`.
#'
#' @param power A power-gate result from [sest_power()], already flagged
#'   `underpowered`.
#'
#' @return A classed list with class `c("sest_refusal_underpowered",
#'   "sest_refusal", "orchestra_refusal", "error", "condition")` and elements `reason`, `n`, `n_events`,
#'   `n_predictors`, `events_per_variable`, `min_epv`, `underpowered`
#'   (always `TRUE`), `message`.
#'
#' @section Reason codes:
#' Every refusal carries a `reason`. The value this function returns has
#' `reason = "underpowered"`. The other refusals are signalled as errors of
#' class `sest_refusal_<reason>` and `sest_refusal`, so a caller can catch one
#' reason, for example `tryCatch(expr, sest_refusal_no_events = function(e) NULL)`.
#'
#' | Reason | Raised when |
#' |---|---|
#' | `underpowered` | the events-per-variable gate flags the model |
#' | `bad_argument` | an argument has the wrong type, length or range |
#' | `bad_response` | the response is not a `survival::Surv()` object of the type the function takes, or its times are infinite or negative |
#' | `no_data` | `data` has no complete rows |
#' | `no_events` | the response has no events |
#' | `not_estimable` | no coefficient of the model can be estimated |
#' | `unknown_method` | the method is not in the registry ([sest_methods()]) |
#' | `backend_missing` | the package the method needs is not installed |
#' | `backend_error` | the backend stopped; the message carries its error |
#' | `not_supported` | the function does not answer for this kind of fit or option |
#' | `not_cox` | [sest_ph_check()] was given a fit that is not `method = "cox"` |
#' | `no_coefficients` | the fit has no coefficients to draw from |
#' | `no_covariance` | the fit has no finite, positive semi-definite covariance matrix to draw from |
#' | `arm_not_in_model` | the arm is not a term of the formula |
#' | `horizon_beyond_data` | the horizon is past the last observed time in an arm |
#' | `empty_window` | a window of [sest_ph_check()] has no events |
#' | `one_group` | the log-rank test was given a single group |
#' | `singular_variance` | a log-rank group has no events at risk |
#' | `rank_deficient` | the pseudo-observation design matrix is rank deficient |
#' | `bootstrap_failed` | a bootstrap refit failed; the message gives the first error |
#' | `different_data` | [sest_ic()] was given fits on different numbers of rows |
#' | `name_clash` | `data` already has a column [sest_stack()] adds |
#' | `truth_routes_disagree` | [sest_simulate()]'s exact and Monte Carlo truths disagree |
#'
#' @examples
#' df <- data.frame(time = rexp(20), status = rbinom(20, 1, 0.2),
#'                  x1 = rnorm(20), x2 = rnorm(20))
#' p <- sest_power(survival::Surv(time, status) ~ x1 + x2, df)
#' r <- sest_refusal(p)
#' is_sest_refusal(r)
#'
#' @family model-fitting
#' @seealso [survestimand()], [sest_power()], [is_sest_refusal()].
#' @export
sest_refusal <- function(power) {
  if (!is.list(power) || !isTRUE(power$underpowered)) {
    .sest_refuse("bad_argument", "`power` must be a result of sest_power() ",
                 "that is flagged under-powered.")
  }
  structure(
    list(
      reason = "underpowered",
      n = power$n, n_events = power$n_events,
      n_predictors = power$n_predictors,
      events_per_variable = power$events_per_variable,
      min_epv = power$min_epv, underpowered = TRUE,
      message = power$advice),
    class = c("sest_refusal_underpowered", "sest_refusal", "orchestra_refusal",
              "error", "condition"))
}

#' Is an object a survestimand power-gate refusal?
#'
#' @param x Any object.
#' @return A single logical.
#'
#' @examples
#' is_sest_refusal(42)
#'
#' @family model-fitting
#' @seealso [sest_refusal()].
#' @export
is_sest_refusal <- function(x) {
  inherits(x, "sest_refusal")
}

#' @export
print.sest_refusal <- function(x, ...) {
  cat("<sest_refusal>\n")
  cat("  reason:", x$reason, "\n")
  cat(sprintf("  events per predictor: %.1f (< %g)\n",
              x$events_per_variable, x$min_epv))
  cat(" ", x$message, "\n")
  invisible(x)
}
