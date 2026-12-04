# -- Typed refusals ---------------------------------------------------------------
# Every input a function cannot answer is refused with a condition of class
# `sest_refusal_<reason>`, `sest_refusal`. The classes match the power-gate
# refusal, so is_sest_refusal() and the manifest emitter recognise both. The
# validators below are the entry checks the exported functions share.

# Signal a typed refusal. `reason` is a short machine-readable code.
.sest_refuse <- function(reason, ...) {
  msg <- paste0(...)
  cond <- structure(
    list(reason = reason, message = msg, call = NULL),
    class = c(paste0("sest_refusal_", reason), "sest_refusal",
              "orchestra_refusal", "error", "condition"))
  stop(cond)
}

# Fits with no survival curve; returns how the curve of the others is
# computed (see .sest_curve_engine()). Frailty (coxme) and interval-censored (icenReg)
# fits carry none that survfit() or flexsurv can evaluate. A competing-risk fit
# models one cause among several, and a recurrent-event fit a rate of repeated
# events: neither hazard integrates to a survival probability.
.sest_check_has_curve <- function(fit) {
  if (fit@kind %in% c("frailty", "interval")) {
    .sest_refuse("not_supported", "survival curves and restricted means ",
                 "are not available for ", fit@kind, " fits.")
  }
  if (identical(fit@kind, "competing")) {
    .sest_refuse("not_supported", "a competing-risk fit has no survival ",
                 "curve to integrate: use sest_cuminc() for cumulative ",
                 "incidence and sest_cr_contrast() for contrasts.")
  }
  if (identical(fit@kind, "recurrent")) {
    .sest_refuse("not_supported", "a recurrent-event fit has no survival ",
                 "curve: its hazard is a rate of repeated events.")
  }
  .sest_curve_engine(fit)
}

# How a fit's survival curve is computed, read from the class of its backend
# object: "flexsurv", "cox" (survfit on a coxph fit) or "km" (the fit is a
# survfit).
.sest_curve_engine <- function(fit) {
  raw <- fit@fit
  if (inherits(raw, "flexsurvreg")) {
    .sest_require("flexsurv", fit@method)
    return("flexsurv")
  }
  if (inherits(raw, "coxph")) {
    return("cox")
  }
  if (identical(fit@kind, "nonparametric") && inherits(raw, "survfit")) {
    return("km")
  }
  .sest_refuse("not_supported", "survival curves are computed for ",
               "flexsurv, Cox and Kaplan-Meier fits; this fit's backend ",
               "object has class `", class(raw)[1L], "`.")
}

# A single positive, finite number.
.sest_check_time <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0) {
    .sest_refuse("bad_argument", "`", name, "` must be a single positive time.")
  }
  invisible(TRUE)
}

# A vector of finite, non-negative times, or NULL where the caller allows it.
.sest_check_times <- function(x, name, null_ok = TRUE) {
  if (is.null(x) && null_ok) {
    return(invisible(TRUE))
  }
  if (!is.numeric(x) || length(x) == 0L || any(!is.finite(x)) || any(x < 0)) {
    .sest_refuse("bad_argument", "`", name,
                 "` must be finite, non-negative times.")
  }
  invisible(TRUE)
}

# A sest_fit.
.sest_check_fit <- function(fit) {
  if (!S7::S7_inherits(fit, sest_fit)) {
    .sest_refuse("bad_argument", "`fit` must be a sest_fit from ",
                 "survestimand().")
  }
  invisible(TRUE)
}

# A data frame with at least one row.
.sest_check_data <- function(data, name = "data") {
  if (!is.data.frame(data)) {
    .sest_refuse("bad_argument", "`", name, "` must be a data frame.")
  }
  if (nrow(data) == 0L) {
    .sest_refuse("no_data", "`", name, "` has no rows.")
  }
  invisible(TRUE)
}

# A two-sided formula.
.sest_check_formula <- function(formula) {
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    .sest_refuse("bad_argument", "`formula` must be a two-sided formula ",
                 "with a survival::Surv() response.")
  }
  invisible(TRUE)
}

# A confidence level strictly between 0 and 1.
.sest_check_conf_level <- function(x) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0 || x >= 1) {
    .sest_refuse("bad_argument", "`conf_level` must be a single number ",
                 "between 0 and 1.")
  }
  invisible(TRUE)
}

# A single whole number of at least `min`.
.sest_check_count <- function(x, name, min = 1L) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < min ||
      x != round(x)) {
    .sest_refuse("bad_argument", "`", name, "` must be a whole number of at ",
                 "least ", min, ".")
  }
  invisible(TRUE)
}

# A single finite number, used as a random-number seed.
.sest_check_seed <- function(seed) {
  if (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed)) {
    .sest_refuse("bad_argument", "`seed` must be a single integer.")
  }
  invisible(TRUE)
}

# TRUE or FALSE.
.sest_check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    .sest_refuse("bad_argument", "`", name, "` must be TRUE or FALSE.")
  }
  invisible(TRUE)
}

# One of `choices`. The default of an argument written as a vector of choices
# is its first element.
.sest_match_arg <- function(x, choices, name) {
  if (identical(x, choices)) {
    return(choices[1L])
  }
  if (!is.character(x) || length(x) != 1L || is.na(x) || !x %in% choices) {
    .sest_refuse("bad_argument", "`", name, "` must be one of ",
                 paste0("\"", choices, "\"", collapse = ", "), ".")
  }
  x
}

# The times of a Surv() response are finite and not negative. Missing values
# pass: the row is dropped with the other incomplete rows.
.sest_check_surv_times <- function(y) {
  m <- unclass(y)
  cols <- intersect(colnames(m), c("time", "start", "stop", "time1", "time2"))
  tt <- m[, cols, drop = FALSE]
  if (identical(attr(y, "type"), "interval")) {
    # An open right end is coded as a missing or infinite `time2`.
    tt <- tt[, "time1", drop = FALSE]
  }
  if (any(is.infinite(tt) | (!is.na(tt) & tt < 0))) {
    .sest_refuse("bad_response", "the times of the response must be finite ",
                 "and not negative.")
  }
  invisible(TRUE)
}

# Evaluate a call into a backend package. An error raised there is signalled
# again as a typed refusal that carries the backend's message.
.sest_backend <- function(expr, backend) {
  tryCatch(expr, error = function(e) {
    if (inherits(e, "sest_refusal")) {
      stop(e)
    }
    .sest_refuse("backend_error", backend, " stopped with: ",
                 conditionMessage(e))
  })
}

# Read a right-censored `Surv(time, status)` response from a formula and data.
# Returns the model frame (missing rows dropped), time and 0/1 status.
.sest_rc_frame <- function(formula, data) {
  .sest_check_formula(formula)
  .sest_check_data(data)
  mf <- .sest_backend(
    stats::model.frame(formula, data, na.action = stats::na.omit),
    "the model frame")
  y <- stats::model.response(mf)
  if (!inherits(y, "Surv") || !identical(attr(y, "type"), "right") ||
      !is.null(attr(y, "states"))) {
    .sest_refuse("bad_response",
                 "the response must be a right-censored `Surv(time, status)` ",
                 "with a 0/1 status.")
  }
  .sest_check_surv_times(y)
  if (nrow(mf) == 0L) {
    .sest_refuse("no_data", "`data` has no complete rows.")
  }
  list(mf = mf, time = as.numeric(y[, 1L]), status = as.integer(y[, 2L]))
}
