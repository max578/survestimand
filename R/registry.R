# -- Method registry ----------------------------------------------------------
# The extension point. Every estimator is a registry entry; `survestimand()` is a thin
# dispatcher over it. Adding a method -- a new family, a new backend, a bespoke
# engine -- is one `sest_register()` call and needs no change to the public
# API. This is what keeps the toolkit small at the core and open at the edges.

.sest_registry <- new.env(parent = emptyenv())

# The families a registered method may declare.
.sest_kinds <- c("parametric", "spline", "nonparametric", "cox", "frailty",
                 "competing", "recurrent", "cure", "interval")

#' Register a survival method
#'
#' Add (or override) an estimator in the method registry. The `fit` closure
#' receives `(formula, data, ...)` and returns a list with `raw` (the backend
#' fit), `coef`, `vcov`, `loglik`, `n`, `n_events`, `kind` and `backend`, and
#' optionally `ratio_type` (`"HR"`, `"TR"` or `"OR"`: how
#' [sest_tidy()] reads an exponentiated coefficient) and `aux_pars` (the names
#' of baseline parameters, which get no ratio).
#'
#' @param name Character key, e.g. `"weibull"`.
#' @param kind Character family: `"parametric"`, `"spline"`,
#'   `"nonparametric"`, `"cox"`, `"frailty"`, `"competing"`, `"recurrent"`,
#'   `"cure"` or `"interval"`. Survival curves, restricted means, scores and
#'   contrasts are computed for flexsurv, Cox (`survival::coxph()`) and
#'   Kaplan-Meier (`survival::survfit()`) backend objects, whatever the kind;
#'   for other backend objects they are refused.
#' @param backend Character name of the backend package the `fit` closure needs
#'   (checked via `requireNamespace()` before the fit runs).
#' @param fit A function `(formula, data, ...)` returning the normalised list.
#' @param note Character one-line description (shown by [sest_methods()]).
#'
#' @return Invisibly, the method name.
#' @examples
#' # An exponential model from survival::survreg(): an accelerated failure
#' # time model, so exp(coefficient) is a time ratio; the intercept is a
#' # baseline parameter.
#' sest_register("exp_survreg", "parametric", "survival",
#'   fit = function(formula, data, ...) {
#'     raw <- survival::survreg(formula, data = data, dist = "exponential", ...)
#'     list(raw = raw, coef = stats::coef(raw), vcov = stats::vcov(raw),
#'          loglik = as.numeric(stats::logLik(raw)),
#'          n = nrow(data), n_events = sum(data$status == 2),
#'          kind = "parametric", backend = "survival",
#'          ratio_type = "TR", aux_pars = "(Intercept)")
#'   })
#' fit <- survestimand(survival::Surv(time, status) ~ age, survival::lung,
#'                     method = "exp_survreg")
#' sest_tidy(fit)
#' @family method-registry
#' @seealso [sest_methods()] to list what is registered.
#' @export
sest_register <- function(name, kind, backend, fit, note = "") {
  for (arg in c("name", "kind", "backend", "note")) {
    val <- get(arg)
    if (!is.character(val) || length(val) != 1L || is.na(val)) {
      .sest_refuse("bad_argument", "`", arg, "` must be a single string.")
    }
  }
  if (!is.function(fit)) {
    .sest_refuse("bad_argument", "`fit` must be a function of ",
                 "(formula, data, ...).")
  }
  if (!kind %in% .sest_kinds) {
    .sest_refuse("bad_argument", "`kind` must be one of ",
                 paste0("\"", .sest_kinds, "\"", collapse = ", "), ".")
  }
  .sest_registry[[name]] <- list(
    name = name, kind = kind, backend = backend, fit = fit, note = note)
  invisible(name)
}

#' List the registered methods
#'
#' @return A data frame of `method`, `kind`, `backend`, `available` (is the
#'   backend installed) and `note`.
#' @examples
#' sest_methods()
#' @family method-registry
#' @seealso [sest_register()] to add a method.
#' @export
sest_methods <- function() {
  keys <- ls(.sest_registry, sorted = TRUE)
  if (length(keys) == 0L) {
    return(data.frame(method = character(0), kind = character(0),
                      backend = character(0), available = logical(0),
                      note = character(0), stringsAsFactors = FALSE))
  }
  do.call(rbind, lapply(keys, function(k) {
    s <- .sest_registry[[k]]
    data.frame(method = s$name, kind = s$kind, backend = s$backend,
               available = requireNamespace(s$backend, quietly = TRUE),
               note = s$note, stringsAsFactors = FALSE)
  }))
}

# Resolve a method, with a helpful message listing the alternatives.
.sest_lookup <- function(name) {
  if (!is.character(name) || length(name) != 1L || is.na(name)) {
    .sest_refuse("bad_argument", "`method` must be a single string.")
  }
  s <- .sest_registry[[name]]
  if (is.null(s)) {
    .sest_refuse("unknown_method", sprintf(
      "unknown method '%s'. Registered: %s.", name,
      paste(ls(.sest_registry, sorted = TRUE), collapse = ", ")))
  }
  s
}

# Populate the built-in methods (called from .onLoad).
.sest_register_builtins <- function() {
  parametric <- list(
    exponential = "exp", weibull = "weibull", lognormal = "lnorm",
    loglogistic = "llogis", gompertz = "gompertz",
    generalized_gamma = "gengamma", gamma = "gamma")
  for (nm in names(parametric)) {
    sest_register(nm, "parametric", "flexsurv",
      fit = .sest_make_flexsurv(parametric[[nm]]),
      note = sprintf("parametric %s, flexsurvreg(dist = '%s')",
                     if (.sest_aft_ratio_type(parametric[[nm]]) == "HR") "PH" else "AFT",
                     parametric[[nm]]))
  }
  sest_register("spline", "spline", "flexsurv",
    fit = .sest_fit_spline, note = "Royston-Parmar flexible spline")
  sest_register("km", "nonparametric", "survival",
    fit = .sest_fit_km,
    note = "Kaplan-Meier / Nelson-Aalen non-parametric baseline")
  sest_register("cox", "cox", "survival",
    fit = .sest_fit_cox, note = "Cox proportional hazards")
  sest_register("cox_ridge", "cox", "survival",
    fit = .sest_fit_cox_ridge,
    note = "ridge-penalised Cox (shrinkage for the few-events regime)")
  sest_register("frailty", "frailty", "coxme",
    fit = .sest_fit_frailty, note = "mixed-effects Cox / shared frailty")
  sest_register("cause_specific", "competing", "survival",
    fit = .sest_fit_cause_specific, note = "competing risks, cause-specific hazard")
  sest_register("fine_gray", "competing", "survival",
    fit = .sest_fit_fine_gray, note = "competing risks, Fine-Gray subdistribution")
  sest_register("andersen_gill", "recurrent", "survival",
    fit = .sest_fit_andersen_gill, note = "recurrent events, Andersen-Gill")
  sest_register("cure", "cure", "flexsurvcure",
    fit = .sest_fit_cure, note = "mixture cure model (optional backend)")
  sest_register("interval_censored", "interval", "icenReg",
    fit = .sest_fit_interval, note = "interval-censored regression (optional backend)")
  invisible(NULL)
}
