# -- Typed refusals for the analysis verbs --------------------------------------
# The power gate returns its refusal as a value (see abstention.R). The analysis
# verbs added in 0.2.0 meet a different case: an input that would give a number
# with no defined meaning (Kaplan-Meier asked for a conditional profile, an arm
# that is not in the model, a horizon past the data). They signal a condition
# carrying the same classes, so a caller catches it with `tryCatch()` and
# recognises it with [is_survkit_refusal()], and the orchestra emitter turns it
# into an abstained manifest.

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
