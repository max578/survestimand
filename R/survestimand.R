# -- The entry point ----------------------------------------------------------

#' Fit a time-to-event model
#'
#' One interface over the established survival stack. `method` selects an
#' estimator from the registry ([sest_methods()]); the appropriate backend is
#' checked, a small-sample power gate runs ([sest_power()]), and the fit is
#' returned as a single typed object ([sest_fit]) with consistent `print`,
#' `summary`, `coef`, `vcov`, `predict` and [tidy()] methods.
#'
#' The left-hand side of `formula` is a `survival::Surv()` response. Extra
#' arguments in `...` pass to the backend estimator.
#'
#' @param formula A model formula, e.g. `survival::Surv(time, status) ~ x`.
#' @param data A data frame.
#' @param method Character registry key (default `"cox"`); see
#'   [sest_methods()].
#' @param ... Passed to the backend estimator. `weights`, `id`, `cluster`,
#'   `istate` and `subset` are read as the backend reads them: a bare name or
#'   expression is evaluated in `data`, and a vector is used as given. `subset` is applied
#'   to `data` before the power gate, so the counts describe the rows fitted.
#'   `fine_gray` refuses the four row arguments.
#' @param check_power Logical; run the events-per-variable gate (default `TRUE`).
#' @param warn_underpowered Logical; warn when the gate flags the model
#'   under-powered (default `TRUE`). Ignored when `on_underpowered =
#'   "abstain"`.
#' @param on_underpowered One of `"warn"` (default) or `"abstain"`. `"warn"`
#'   preserves the historical behaviour: the model is fitted regardless, with
#'   a warning when `warn_underpowered` is `TRUE`. `"abstain"` declines to
#'   fit at all when the gate flags the model under-powered, returning a
#'   [sest_refusal()] instead -- the typed token an orchestra-level caller
#'   can recognise via `is_orchestra_decline()`.
#'
#' @return A [sest_fit] object, or a [sest_refusal()] when
#'   `on_underpowered = "abstain"` and the power gate is not satisfied.
#'
#' @examples
#' fit <- survestimand(survival::Surv(time, status) ~ age + sex, survival::lung)
#' fit
#' coef(fit)
#' if (requireNamespace("flexsurv", quietly = TRUE)) {
#'   survestimand(survival::Surv(time, status) ~ age + sex, survival::lung,
#'                method = "weibull")
#' }
#'
#' @family model-fitting
#' @seealso [sest_methods()] for the registry, [sest_power()] for the gate.
#' @export
survestimand <- function(formula, data, method = "cox", ...,
                         check_power = TRUE, warn_underpowered = TRUE,
                         on_underpowered = c("warn", "abstain")) {
  .sest_check_formula(formula)
  .sest_check_data(data)
  .sest_check_flag(check_power, "check_power")
  .sest_check_flag(warn_underpowered, "warn_underpowered")
  on_underpowered <- .sest_match_arg(on_underpowered, c("warn", "abstain"),
                                     "on_underpowered")
  spec <- .sest_lookup(method)
  .sest_require(spec$backend, method)
  ev <- .sest_eval_dots(match.call(expand.dots = FALSE)$...,
                        data, parent.frame())
  data <- ev$data
  .sest_check_response(formula, data, spec$kind)

  power <- if (isTRUE(check_power)) {
    sest_power(formula, data, cause = ev$dots$cause)
  } else {
    list(verdict = "unchecked")
  }
  if (identical(power$verdict, "unknown") && power$n_predictors > 0L &&
      !identical(spec$kind, "nonparametric") && isTRUE(warn_underpowered)) {
    warning("survestimand(): the events per predictor cannot be counted for ",
            "a multi-state response without `cause`, so the power gate did ",
            "not run.", call. = FALSE)
  }
  if (isTRUE(check_power) && isTRUE(power$underpowered)) {
    if (identical(on_underpowered, "abstain")) {
      return(sest_refusal(power))
    }
    if (isTRUE(warn_underpowered)) {
      warning("survestimand(): ", power$advice, call. = FALSE)
    }
  }

  res <- .sest_backend(do.call(spec$fit, c(list(formula, data), ev$dots)),
                       spec$backend)
  cf <- res$coef %||% numeric(0)
  if (length(cf) > 0L && all(is.na(cf))) {
    .sest_refuse("not_estimable", "no coefficient of the model can be ",
                 "estimated from these data.")
  }
  out <- sest_fit(
    method = method, kind = res$kind, backend = res$backend, fit = res$raw,
    coefficients = stats::setNames(as.numeric(cf), names(cf)),
    vcov = res$vcov,
    loglik = res$loglik %||% NA_real_,
    n = as.integer(res$n %||% NA_integer_),
    n_events = as.integer(res$n_events %||% NA_integer_),
    ratio_type = res$ratio_type %||% NA_character_,
    aux_pars = res$aux_pars %||% character(0),
    power = power, formula = formula)
  # Set after construction: the S7 constructor drops a property named `call`.
  # The call records the values of the backend arguments, so a refit reuses
  # them wherever it runs.
  cl <- match.call()
  for (nm in setdiff(names(ev$dots), c("", .sest_row_args))) {
    cl[[nm]] <- call("quote", ev$dots[[nm]])
  }
  out@call <- cl
  out
}
