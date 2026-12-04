# -- Backend engines ----------------------------------------------------------
# One small fit closure per backend method. Each takes (formula, data, ...),
# calls the established estimator, and returns a normalised list the registry and
# `survestimand()` understand. Backends are checked for availability in
# survestimand() (Suggests + requireNamespace), so these closures assume their backend is loaded.
# The raw fit is always retained for backend-specific follow-up.

# Common normaliser: pull coefficients, covariance, log-likelihood and counts in
# one shape via the generics every backend fit supports, with counts read from
# the survival response so they are exact regardless of backend. `ratio_type`
# records how the exponentiated covariate coefficient should be read (a hazard
# ratio for proportional-hazards fits, a time ratio for accelerated-failure-time
# fits) and `aux_pars` names the baseline distribution parameters so the tidier
# can keep them out of the ratio column. `loglik` is for a backend whose fit
# has no logLik() method.
.sest_normalise <- function(raw, kind, backend, formula, data,
                            ratio_type = "HR", aux_pars = character(0),
                            loglik = NULL) {
  counts <- .sest_counts(formula, data)
  list(raw = raw, coef = stats::coef(raw), vcov = stats::vcov(raw),
       loglik = loglik %||% as.numeric(stats::logLik(raw)),
       n = counts$n, n_events = counts$n_events, kind = kind, backend = backend,
       ratio_type = ratio_type, aux_pars = aux_pars)
}

# Call a backend as `fun(formula = formula, data = data, ...)`, with `fun` a
# quoted name such as `quote(survival::coxph)`. coxph, flexsurvreg, survfit,
# coxme and flexsurvcure read `weights` and `id` from their own call, so a value
# forwarded through `...` reaches them as `..1`; ic_par takes them as values.
.sest_call_backend <- function(fun, formula, data, ...) {
  args <- list(...)
  pass <- intersect(names(args), .sest_row_args)
  pass <- pass[!vapply(args[pass], is.null, logical(1L))]
  call_env <- new.env(parent = environment(formula))
  if (length(pass) > 0L) {
    # The values live under reserved names in a child of the formula's
    # environment, and the call names them: model.frame() looks in `data` and
    # then the formula's environment, an ordinary argument in the calling frame,
    # so both readings resolve. The child holds only these vectors, not `data`.
    var_env <- new.env(parent = environment(formula))
    for (nm in pass) {
      sym <- paste0(".sest_", nm)
      assign(sym, args[[nm]], envir = var_env)
      args[[nm]] <- as.name(sym)
    }
    environment(formula) <- var_env
    call_env <- new.env(parent = var_env)
  }
  call_env$formula <- formula
  call_env$data <- data
  eval(as.call(c(list(fun, formula = quote(formula), data = quote(data)),
                 args)),
       call_env)
}

# The baseline distribution-parameter names of a flexsurv fit (e.g. `shape`,
# `scale`). These are the auxiliary parameters, separated from covariate effects
# by the tidier; covariate coefficients that model an ancillary parameter (named
# like `shape(age)`) are not in this set and stay covariates.
.sest_flexsurv_aux <- function(raw) {
  p <- raw$dlist$pars
  if (is.character(p)) p else character(0)
}

# How exp(beta) reads per flexsurv family, whose covariates act on the location
# parameter: a hazard ratio where it is the rate of a proportional-hazards
# family (exponential, Gompertz), a time ratio where it is a scale or mean
# (Weibull, log-normal, log-logistic, generalized gamma), and none for the
# gamma, whose location is its rate, so exp(beta) is an inverse time ratio.
.sest_aft_ratio_type <- function(dist) {
  if (dist %in% c("exp", "gompertz")) {
    "HR"
  } else if (identical(dist, "gamma")) {
    NA_character_
  } else {
    "TR"
  }
}

# `formula` with survival's special functions in reach: an environment between
# the formula and its own environment holds them, so `strata()`, `cluster()` and
# the rest evaluate without survival attached, as they do inside coxph().
.sest_surv_formula <- function(formula) {
  env <- new.env(parent = environment(formula))
  for (nm in c("Surv", "strata", "cluster", "pspline", "frailty", "ridge")) {
    assign(nm, getExportedValue("survival", nm), envir = env)
  }
  environment(formula) <- env
  formula
}

# Extract n and event count from the Surv() response on the left of `formula`.
# A multi-state response counts the events of `cause`, and has no count
# without it.
.sest_counts <- function(formula, data, cause = NULL) {
  resp <- stats::model.response(.sest_backend(
    stats::model.frame(.sest_surv_formula(formula), data),
    "the model frame"))
  n <- nrow(data)
  n_events <- NA_integer_
  if (inherits(resp, "Surv")) {
    rm <- unclass(resp)
    n <- nrow(rm)
    status <- rm[, ncol(rm)]                       # last column is the event flag
    states <- attr(resp, "states")
    if (is.null(states)) {
      n_events <- as.integer(sum(status != 0, na.rm = TRUE))
    } else if (!is.null(cause)) {
      if (!is.character(cause) || length(cause) != 1L || !cause %in% states) {
        .sest_refuse("bad_argument", "`cause` must be one level of the ",
                     "event: ", paste(states, collapse = ", "), ".")
      }
      n_events <- as.integer(sum(status == match(cause, states), na.rm = TRUE))
    }
  }
  list(n = as.integer(n), n_events = n_events)
}

# The response of `formula` on `data`, checked before a backend runs: a Surv()
# object with finite, non-negative times, at least one complete row and, for a
# model that estimates coefficients, at least one event.
.sest_check_response <- function(formula, data, kind) {
  mf <- .sest_backend(
    stats::model.frame(.sest_surv_formula(formula), data),
    "the model frame")
  y <- stats::model.response(mf)
  if (!inherits(y, "Surv")) {
    .sest_refuse("bad_response",
                 "the response must be a survival::Surv() object.")
  }
  .sest_check_surv_times(y)
  if (nrow(mf) == 0L) {
    .sest_refuse("no_data", "`data` has no complete rows.")
  }
  m <- unclass(y)
  if (is.null(attr(y, "states")) && !identical(kind, "nonparametric") &&
      !any(m[, ncol(m)] != 0, na.rm = TRUE)) {
    .sest_refuse("no_events", "the response has no events, so the model ",
                 "has nothing to estimate from.")
  }
  invisible(TRUE)
}

# Parametric accelerated-failure-time families (flexsurv).
.sest_make_flexsurv <- function(dist) {
  force(dist)
  ratio <- .sest_aft_ratio_type(dist)
  function(formula, data, ...) {
    raw <- .sest_call_backend(quote(flexsurv::flexsurvreg), formula, data,
                                  dist = dist, ...)
    .sest_normalise(raw, "parametric", "flexsurv", formula, data,
                    ratio_type = ratio, aux_pars = .sest_flexsurv_aux(raw))
  }
}

# Royston-Parmar flexible spline (flexsurv). The covariate interpretation follows
# the spline scale: proportional hazards, proportional odds, or a normal (probit)
# link.
.sest_fit_spline <- function(formula, data, k = 2L, scale = "hazard", ...) {
  scale <- .sest_match_arg(scale, c("hazard", "odds", "normal"), "scale")
  raw <- .sest_call_backend(quote(flexsurv::flexsurvspline), formula, data,
                                k = k, scale = scale, ...)
  ratio <- switch(scale, hazard = "HR", odds = "OR", normal = "probit",
                  NA_character_)
  .sest_normalise(raw, "spline", "flexsurv", formula, data,
                  ratio_type = ratio, aux_pars = .sest_flexsurv_aux(raw))
}

# Cox proportional hazards (survival). `model = TRUE` retains the model frame so
# survival curves and scoring on new data work after the fit closure returns.
.sest_fit_cox <- function(formula, data, ...) {
  raw <- .sest_call_backend(quote(survival::coxph), formula, data,
                                model = TRUE, ...)
  .sest_normalise(raw, "cox", "survival", formula, data, ratio_type = "HR")
}

# Ridge-penalised Cox (survival): shrinkage for the few-events regime, where the
# unpenalised partial-likelihood estimates are unreliable. The penalised terms
# enter one `survival::ridge()` term with a shared penalty; larger `theta`
# shrinks harder. A factor, character or logical term becomes one
# treatment-contrast column per non-reference level, with the levels fixed at
# fit time so prediction on new data keeps the coding. `strata()`, `cluster()`
# and `offset()` terms stay outside the penalty.
.sest_fit_cox_ridge <- function(formula, data, theta = 1, ...) {
  if (!is.numeric(theta) || length(theta) != 1L || !is.finite(theta) ||
      theta <= 0) {
    .sest_refuse("bad_argument", "`theta` must be a single positive number.")
  }
  tt <- stats::terms(formula)
  labels <- attr(tt, "term.labels")
  special <- grepl("^(survival::)?(strata|cluster)\\(", labels)
  penalised <- labels[!special]
  if (length(penalised) == 0L) {
    .sest_refuse("not_supported",
                 "cox_ridge needs at least one predictor to penalise.")
  }
  if (any(grepl(":", penalised, fixed = TRUE))) {
    .sest_refuse("not_supported", "cox_ridge does not take interaction ",
                 "terms; write the product as a column of `data`.")
  }

  # Column spec per penalised term, read from the fitting data ----------------
  env <- environment(formula) %||% parent.frame()
  spec <- lapply(penalised, function(lab) {
    x <- eval(str2lang(lab), data, env)
    if (is.matrix(x)) {
      .sest_refuse("not_supported", "cox_ridge takes one column per ",
                   "term; `", lab, "` gives a matrix.")
    }
    lev <- if (is.factor(x)) {
      levels(x)
    } else if (is.character(x) || is.logical(x)) {
      sort(unique(as.character(x[!is.na(x)])))
    }
    list(label = lab, levels = lev)
  })
  design_names <- unlist(lapply(spec, function(s) {
    if (is.null(s$levels)) s$label else paste0(s$label, s$levels[-1L])
  }))

  # Fit, with the design builder bound in the formula's environment ----------
  fit_env <- new.env(parent = env)
  fit_env$.sest_rx <- .sest_ridge_design(spec)
  offsets <- vapply(attr(tt, "variables")[-1L][attr(tt, "offset")],
                    deparse1, character(1L))
  rhs <- c(sprintf("survival::ridge(.sest_rx(%s), theta = %g)",
                   paste(penalised, collapse = ", "), theta),
           labels[special], offsets)
  fit_formula <- stats::reformulate(rhs, response = formula[[2L]],
                                    env = fit_env)
  raw <- .sest_call_backend(quote(survival::coxph), fit_formula, data,
                                model = TRUE, ...)
  out <- .sest_normalise(raw, "cox", "survival", formula, data,
                         ratio_type = "HR")
  names(out$coef) <- design_names
  dimnames(out$vcov) <- list(design_names, design_names)
  out
}

# The design builder `cox_ridge` places inside `survival::ridge()`: called with
# the evaluated penalised terms, it returns their columns, factors expanded
# against the levels recorded in `spec`. A level absent from `spec` is an error.
.sest_ridge_design <- function(spec) {
  function(...) {
    vals <- list(...)
    cols <- Map(function(x, s) {
      if (is.null(s$levels)) {
        return(matrix(as.numeric(x), ncol = 1L))
      }
      f <- factor(as.character(x), levels = s$levels)
      if (anyNA(f[!is.na(x)])) {
        .sest_refuse("bad_argument", "`", s$label,
                     "` has a level not seen in the fitting data.")
      }
      vapply(s$levels[-1L], function(l) as.numeric(f == l),
             numeric(length(x)))
    }, vals, spec)
    m <- do.call(cbind, cols)
    matrix(m, nrow = length(vals[[1L]]))
  }
}

# Kaplan-Meier survival and Nelson-Aalen cumulative hazard (survival): a
# non-parametric baseline the model-based fits are read against. No coefficients;
# the fitted curve lives in the raw survfit object.
.sest_fit_km <- function(formula, data, ...) {
  raw <- .sest_call_backend(quote(survival::survfit), formula, data, ...)
  counts <- .sest_counts(formula, data)
  list(raw = raw, coef = numeric(0), vcov = NULL, loglik = NA_real_,
       n = counts$n, n_events = counts$n_events, kind = "nonparametric",
       backend = "survival", ratio_type = NA_character_,
       aux_pars = character(0))
}

# Mixed-effects Cox / frailty (coxme); formula carries the random term, e.g.
# `Surv(t, d) ~ x + (1 | block)`.
.sest_fit_frailty <- function(formula, data, ...) {
  raw <- .sest_call_backend(quote(coxme::coxme), formula, data, ...)
  .sest_normalise(raw, "frailty", "coxme", formula, data, ratio_type = "HR")
}

# Competing risks -- cause-specific hazard (survival): the user encodes the cause
# of interest in the Surv() status; this is a Cox fit for that cause.
.sest_fit_cause_specific <- function(formula, data, ...) {
  raw <- .sest_call_backend(quote(survival::coxph), formula, data,
                                model = TRUE, ...)
  .sest_normalise(raw, "competing", "survival", formula, data,
                  ratio_type = "HR")
}

# Competing risks -- Fine-Gray subdistribution hazard. The response is a
# multi-state `Surv(time, event)` with `event` a factor whose first level is
# censoring; `cause` names the competing event of interest. survival::finegray
# builds the weighted risk set, then a weighted Cox fit gives the subdistribution
# hazard ratios.
.sest_fit_fine_gray <- function(formula, data, cause, ...) {
  states <- attr(stats::model.response(
    stats::model.frame(.sest_surv_formula(formula), data)), "states")
  if (is.null(states)) {
    .sest_refuse("bad_response", "fine_gray needs a multi-state ",
                 "`Surv(time, event)` response with `event` a factor whose ",
                 "first level is censoring.")
  }
  if (missing(cause) || !is.character(cause) || length(cause) != 1L ||
      !cause %in% states) {
    .sest_refuse("bad_argument", "fine_gray needs `cause`, one level of ",
                 "the event: ", paste(states, collapse = ", "), ".")
  }
  if (any(.sest_row_args %in% names(list(...)))) {
    .sest_refuse("not_supported", "fine_gray does not take `weights`, `id`, ",
                 "`cluster` or `istate`: it fits on the expanded Fine-Gray ",
                 "data, weighted by the censoring weights.")
  }
  fg <- survival::finegray(formula, data = data, etype = cause)
  rhs <- deparse(formula[[3L]], width.cutoff = 500L)
  fit_formula <- stats::reformulate(rhs, response = "survival::Surv(fgstart, fgstop, fgstatus)")
  raw <- survival::coxph(fit_formula, data = fg, weights = fg$fgwt, ...)
  out <- .sest_normalise(raw, "competing", "survival", formula, data,
                         ratio_type = "HR")
  out$n_events <- as.integer(sum(fg$fgstatus))
  out
}

# Recurrent events -- Andersen-Gill (survival); the response is a counting-process
# `Surv(start, stop, status)`. Note the event count sums status over intervals,
# not subjects.
.sest_fit_andersen_gill <- function(formula, data, ...) {
  raw <- .sest_call_backend(quote(survival::coxph), formula, data,
                                model = TRUE, ...)
  .sest_normalise(raw, "recurrent", "survival", formula, data,
                  ratio_type = "HR")
}

# Cure model (flexsurvcure) -- backend optional; registered so the method is
# discoverable, with an informative error until the backend is installed. The
# mixture-cure covariate effects mix a cure-fraction logistic with a latency
# distribution, so no single ratio type is declared.
.sest_fit_cure <- function(formula, data, dist = "weibull", weights = NULL,
                           ...) {
  # flexsurvcure 1.3.3 takes its starting values from `data` cut to the events
  # and looks `weights` up again there, so the weights must be a column of
  # `data` (the call names `.sest_weights`, which `data` then supplies).
  if (!is.null(weights)) data$.sest_weights <- weights
  raw <- .sest_call_backend(quote(flexsurvcure::flexsurvcure), formula, data,
                                dist = dist, weights = weights, ...)
  .sest_normalise(raw, "cure", "flexsurvcure", formula, data,
                  ratio_type = NA_character_,
                  aux_pars = .sest_flexsurv_aux(raw))
}

# Interval-censored (icenReg) -- backend optional; discoverable, informative
# error until installed. The covariate interpretation follows the model type.
.sest_fit_interval <- function(formula, data, model = "ph", dist = "weibull", ...) {
  y <- stats::model.response(
    stats::model.frame(.sest_surv_formula(formula), data))
  if (!inherits(y, "Surv") || !identical(attr(y, "type"), "interval")) {
    .sest_refuse("bad_response", "interval_censored needs a ",
                 "Surv(left, right, type = \"interval2\") response.")
  }
  raw <- .sest_call_backend(quote(icenReg::ic_par), formula, data,
                                model = model, dist = dist, ...)
  ratio <- switch(model, ph = "HR", po = "OR", aft = "TR", NA_character_)
  .sest_normalise(raw, "interval", "icenReg", formula, data,
                  ratio_type = ratio,
                  aux_pars = names(raw$baseline) %||% character(0),
                  loglik = raw$llk)
}
