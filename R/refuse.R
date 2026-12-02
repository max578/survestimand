# -- Typed refusals for the analysis verbs --------------------------------------
# Signalled as conditions with the classes of the power-gate refusal, so
# is_survkit_refusal() and the manifest emitter recognise both.

# Signal a typed refusal. `reason` is a short machine-readable code.
.survkit_refuse <- function(reason, ...) {
  msg <- paste0(...)
  cond <- structure(
    list(reason = reason, message = msg, call = NULL),
    class = c(paste0("survkit_refusal_", reason), "survkit_refusal",
              "orchestra_refusal", "error", "condition"))
  stop(cond)
}

# A single positive, finite number.
.survkit_check_time <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x <= 0) {
    .survkit_refuse("bad_argument", "`", name, "` must be a single positive time.")
  }
  invisible(TRUE)
}

# Read a right-censored `Surv(time, status)` response from a formula and data.
# Returns the model frame (missing rows dropped), time and 0/1 status.
.survkit_rc_frame <- function(formula, data) {
  mf <- stats::model.frame(formula, data, na.action = stats::na.omit)
  y <- stats::model.response(mf)
  if (!inherits(y, "Surv") || !identical(attr(y, "type"), "right") ||
      !is.null(attr(y, "states"))) {
    .survkit_refuse("bad_response",
                    "the response must be a right-censored `Surv(time, status)` ",
                    "with a 0/1 status.")
  }
  list(mf = mf, time = as.numeric(y[, 1L]), status = as.integer(y[, 2L]))
}
