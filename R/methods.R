# -- Methods on sest_fit ---------------------------------------------------
# One consistent surface over every backend. Base generics (coef, vcov, logLik,
# AIC, predict) are wired through S7; richer verbs (sest_tidy, sest_curve)
# are plain exported functions so no extra generic dependency is pulled in.

#' @export
S7::method(print, sest_fit) <- function(x, ...) {
  cat(sprintf("<sest_fit> method = %s (%s, via %s)\n",
              x@method, x@kind, x@backend))
  cat(sprintf("  n = %s   events = %s\n", x@n, x@n_events))
  v <- x@power$verdict %||% "unchecked"
  if (identical(v, "underpowered")) {
    cat(sprintf("  power: UNDERPOWERED (%.1f events/predictor)\n",
                x@power$events_per_variable))
  } else if (identical(v, "ok")) {
    cat(sprintf("  power: ok (%.1f events/predictor)\n",
                x@power$events_per_variable))
  }
  cf <- x@coefficients
  if (length(cf)) {
    cat("  coefficients:\n")
    print(round(cf, 4L))
  }
  invisible(x)
}

#' @export
S7::method(coef, sest_fit) <- function(object, ...) object@coefficients

#' @export
S7::method(vcov, sest_fit) <- function(object, ...) object@vcov

#' @export
S7::method(logLik, sest_fit) <- function(object, ...) {
  structure(object@loglik, df = .sest_loglik_df(object), nobs = object@n,
            class = "logLik")
}

# Parameters behind a fit's log-likelihood: the degrees of freedom the
# backend reports (effective degrees of freedom for a penalised or frailty
# fit), or the number of coefficients.
.sest_loglik_df <- function(fit) {
  raw <- fit@fit
  if (inherits(raw, c("coxph", "coxme", "flexsurvreg"))) {
    df <- attr(stats::logLik(raw), "df")
    if (is.numeric(df) && length(df) == 1L && is.finite(df)) {
      return(df)
    }
  }
  length(fit@coefficients)
}

#' Predict from the raw backend fit
#'
#' `predict(object, ...)` on a [sest_fit] calls `stats::predict()` on the
#' backend fit inside it (e.g. `predict.coxph()`, `predict.flexsurvreg()`) and
#' passes `...` to it unchanged. A Kaplan-Meier fit has no such method and is
#' refused. For a backend-independent survival, hazard or quantile prediction
#' on a common time grid, use [sest_curve()] instead.
#'
#' @name predict.sest_fit
#' @usage NULL
#' @returns Whatever the backend's `predict` method returns.
#' @examples
#' fit <- survestimand(survival::Surv(time, status) ~ age + sex, survival::lung,
#'                method = "cox")
#' head(predict(fit, type = "lp"))
#' @seealso [sest_curve()] for a backend-independent prediction grid.
S7::method(predict, sest_fit) <- function(object, ...) {
  if (identical(object@kind, "nonparametric")) {
    .sest_refuse("not_supported", "a Kaplan-Meier fit has no `predict` ",
                 "method: use sest_curve().")
  }
  .sest_backend(stats::predict(object@fit, ...), object@backend)
}

# Summarise a fitted model: prints the fit header then the coefficient table,
# and returns the table invisibly.
#' @export
S7::method(summary, sest_fit) <- function(object, ...) {
  print(object)
  tab <- sest_tidy(object)
  cat("\n")
  print(tab, row.names = FALSE)
  invisible(tab)
}

#' Tidy a fitted model into a coefficient table
#'
#' Return the coefficient table with standard errors, the exponentiated effect
#' and Wald confidence intervals. Covariate rows and baseline distribution
#' parameters are separated by a `component` column (a baseline parameter that
#' flexsurv estimates on the log or logit scale is named so, for example
#' `log(shape)`), and the `ratio_type` column records whether a covariate
#' effect reads as a hazard ratio (proportional hazards), a time ratio
#' (accelerated failure time) or an odds ratio. Baseline parameters get no
#' ratio, and neither do the covariates of the flexsurv `gamma` family, which
#' act on its rate (exp(coefficient) is the inverse of a time ratio).
#'
#' @param fit A [sest_fit].
#' @param conf_level Confidence level for the Wald interval (default `0.95`).
#'
#' @returns A data frame with columns `term`, `component`
#'   (`"covariate"` / `"auxiliary"`), `estimate`, `std_error`, `ratio_type`,
#'   `ratio`, `conf_low` and `conf_high`. For auxiliary parameters `ratio_type`,
#'   `ratio` and the interval are `NA`, and so are `ratio` and the interval when
#'   the ratio type is not `"HR"`, `"TR"` or `"OR"` (a probit spline, or a fit
#'   that declares none).
#' @examples
#' fit <- survestimand(survival::Surv(time, status) ~ age + sex, survival::lung, method = "cox")
#' sest_tidy(fit)
#' @family fit-methods
#' @seealso [sest_curve()] for predicted survival.
#' @export
sest_tidy <- function(fit, conf_level = 0.95) {
  .sest_check_fit(fit)
  .sest_check_conf_level(conf_level)
  est <- fit@coefficients
  empty <- data.frame(
    term = character(0), component = character(0), estimate = numeric(0),
    std_error = numeric(0), ratio_type = character(0), ratio = numeric(0),
    conf_low = numeric(0), conf_high = numeric(0), stringsAsFactors = FALSE)
  if (length(est) == 0L) {
    return(empty)
  }

  # Standard errors from the covariance diagonal, when it is conformable.
  vc <- fit@vcov
  se <- if (!is.null(vc) && all(dim(as.matrix(vc)) == length(est))) {
    sqrt(diag(as.matrix(vc)))
  } else {
    rep(NA_real_, length(est))
  }

  # Split baseline distribution parameters from covariate effects, and only
  # exponentiate the covariate effects into a ratio.
  is_aux <- names(est) %in% fit@aux_pars
  no_ratio <- is_aux | !fit@ratio_type %in% c("HR", "TR", "OR")
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  ratio <- ifelse(no_ratio, NA_real_, exp(est))
  conf_low <- ifelse(no_ratio, NA_real_, exp(est - z * se))
  conf_high <- ifelse(no_ratio, NA_real_, exp(est + z * se))
  data.frame(
    term = .sest_aux_scale_names(fit, names(est)),
    component = ifelse(is_aux, "auxiliary", "covariate"),
    estimate = unname(est), std_error = unname(se),
    ratio_type = ifelse(is_aux, NA_character_, fit@ratio_type),
    ratio = unname(ratio),
    conf_low = unname(conf_low), conf_high = unname(conf_high),
    stringsAsFactors = FALSE)
}

# Term names with each flexsurv baseline parameter labelled by the scale its
# estimate is on, e.g. `log(shape)`.
.sest_aux_scale_names <- function(fit, terms) {
  dl <- if (inherits(fit@fit, "flexsurvreg")) fit@fit$dlist
  if (is.null(dl) || length(dl$transforms) != length(dl$pars)) {
    return(terms)
  }
  scale <- vapply(dl$transforms, function(tr) {
    if (identical(tr, base::log)) "log"
    else if (identical(tr, stats::qlogis)) "logit"
    else ""
  }, character(1L))
  i <- match(terms, dl$pars)
  hit <- !is.na(i) & nzchar(scale[i])
  terms[hit] <- paste0(scale[i[hit]], "(", terms[hit], ")")
  terms
}

#' Predict survival curves for a fit
#'
#' Backend-aware predictions over a time grid for one or more covariate
#' profiles. Parametric, spline and cure fits use the backend's own distribution
#' function and support every `type`. Cox and Kaplan-Meier fits use
#' `survival::survfit()` and support `"survival"` and `"cumhaz"`. Frailty,
#' interval-censored, competing-risk and recurrent-event fits have no survival
#' curve and are refused.
#'
#' @param fit A [sest_fit] of kind `"parametric"`, `"spline"`, `"cure"`,
#'   `"cox"` or `"nonparametric"`.
#' @param newdata A data frame of covariate profiles. The default is the
#'   profile at the means of the covariates: a numeric 1/2 arm is set to 1.5,
#'   and a factor enters through the means of its indicator columns (flexsurv
#'   gives one curve per combination when every covariate is a factor). Give
#'   `newdata` for a profile that exists.
#' @param times Numeric times at which to evaluate. The default is an automatic
#'   grid from the backend.
#' @param type Character quantity to predict: `"survival"` (default),
#'   `"hazard"`, `"cumhaz"` or `"quantile"`. `"hazard"` and `"quantile"` need a
#'   parametric, spline or cure fit.
#'
#' @returns A data frame with `time` (or `quantile`), `value` and `profile`,
#'   the row of `newdata` the curve is for. For a fit with groups (a
#'   Kaplan-Meier fit by a variable, or a stratified Cox fit) a `group` column
#'   gives each curve's group, and a Kaplan-Meier `profile` numbers the
#'   groups.
#' @examplesIf requireNamespace("flexsurv", quietly = TRUE)
#' fit <- survestimand(survival::Surv(time, status) ~ age, survival::lung, method = "weibull")
#' head(sest_curve(fit, times = c(100, 300, 500)))
#' @family fit-methods
#' @seealso [sest_tidy()] for the coefficient table, [sest_rmst()] for the
#'   restricted mean.
#' @export
sest_curve <- function(fit, newdata = NULL, times = NULL,
                       type = c("survival", "hazard", "cumhaz", "quantile")) {
  type <- .sest_match_arg(type, c("survival", "hazard", "cumhaz", "quantile"),
                          "type")
  .sest_check_fit(fit)
  .sest_check_times(times, "times")
  engine <- .sest_check_has_curve(fit)
  model_based <- identical(engine, "flexsurv")
  if (!model_based && !type %in% c("survival", "cumhaz")) {
    .sest_refuse("not_supported", sprintf(paste0(
      "type '%s' needs a parametric, spline or cure fit; a Cox or ",
      "Kaplan-Meier fit offers 'survival' and 'cumhaz'."), type))
  }

  # Non-parametric: the raw object is already a survfit.
  if (identical(engine, "km")) {
    return(.sest_curve_survfit(fit@fit, times, type))
  }

  # Parametric / spline / cure: the backend's own distribution function.
  if (model_based) {
    curves <- .sest_backend(
      summary(fit@fit, newdata = newdata, t = times, type = type,
              ci = FALSE),
      fit@backend)
    s <- do.call(rbind, Map(function(d, j) {
      d$profile <- j
      d
    }, unname(curves), seq_along(curves)))
    names(s)[names(s) == "est"] <- "value"
    keep <- intersect(c("time", "quantile", "value", "profile"), names(s))
    s <- s[, keep, drop = FALSE]
    rownames(s) <- NULL
    return(s)
  }

  # Cox: survfit on the raw fit.
  sf <- .sest_backend(.sest_survfit(fit@fit, newdata), fit@backend)
  .sest_curve_survfit(sf, times, type)
}

# Turn a survfit object into a tidy per-profile curve of `type`, "survival" or
# "cumhaz". Kaplan-Meier and Cox fits share this path.
.sest_curve_survfit <- function(sf, times, type = "survival") {
  ss <- summary(sf, times = times %||% sf$time, extend = TRUE)
  mat <- if (identical(type, "cumhaz")) {
    if (!is.null(ss$cumhaz)) ss$cumhaz else -log(ss$surv)
  } else {
    ss$surv
  }
  mat <- matrix(mat, nrow = length(ss$time))
  out <- do.call(rbind, lapply(seq_len(ncol(mat)), function(j) {
    data.frame(time = ss$time, value = mat[, j], profile = j,
               stringsAsFactors = FALSE)
  }))
  # Curves of a stratified survfit are stacked; label each with its group.
  if (!is.null(ss$strata)) {
    out$group <- rep(as.character(ss$strata), ncol(mat))
    if (ncol(mat) == 1L) out$profile <- as.integer(ss$strata)
  }
  out
}
