# -- Internal utilities -------------------------------------------------------

# Null-coalescing helper (kept internal to avoid a hard rlang dependency).
`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a

# Survival curve from a fitted model, omitting `newdata` when it is NULL: passing
# an explicit `newdata = NULL` sends survfit down its reconstruction path, which
# needs the covariates in scope, whereas omitting it uses the covariate means.
.sest_survfit <- function(raw, newdata = NULL) {
  if (is.null(newdata)) {
    survival::survfit(raw)
  } else {
    survival::survfit(raw, newdata = newdata)
  }
}

# The backend arguments that hold one value per row of `data`.
.sest_row_args <- c("weights", "id", "cluster", "istate")

# Evaluate the extra arguments of a fit. The row arguments and `subset`
# follow the modelling convention: a bare name is a column of `data`, anything else is
# evaluated in the caller's frame. They are evaluated here so the engines
# receive values, never `...` promises a backend that reads its own call cannot
# see through. `subset` is applied to `data` (and to `weights` and `id`) here,
# so the power gate, the counts and the backend all see the same rows. Returns
# `list(dots, data)`.
.sest_eval_dots <- function(exprs, data, env) {
  nms <- names(exprs) %||% character(length(exprs))
  out <- vector("list", length(exprs))
  names(out) <- names(exprs)
  for (i1 in seq_along(exprs)) {
    if (nms[i1] %in% c(.sest_row_args, "subset")) {
      val <- eval(exprs[[i1]], data, env)
      if (nms[i1] != "subset" || is.logical(val)) {
        .sest_check_row_arg(val, nms[i1], nrow(data))
      }
    } else {
      val <- eval(exprs[[i1]], env)
    }
    out[i1] <- list(val)
  }

  if (!is.null(out$subset)) {
    if (!is.logical(out$subset) && !is.numeric(out$subset)) {
      .sest_refuse("bad_argument", "`subset` must be a logical vector or ",
                   "row numbers.")
    }
    rows <- if (is.logical(out$subset)) {
      which(out$subset)
    } else {
      seq_len(nrow(data))[out$subset]
    }
    data <- data[rows, , drop = FALSE]
    for (nm in intersect(names(out), .sest_row_args)) {
      if (!is.null(out[[nm]])) out[[nm]] <- out[[nm]][rows]
    }
  }
  out$subset <- NULL
  list(dots = out, data = data)
}

.sest_check_row_arg <- function(x, name, n) {
  if (!is.null(x) && length(x) != n) {
    .sest_refuse("bad_argument", sprintf(
      "`%s` has length %d; `data` has %d rows.", name, length(x), n))
  }
  if (identical(name, "weights") && !is.null(x) &&
      (!is.numeric(x) || any(!is.finite(x)) || any(x < 0))) {
    .sest_refuse("bad_argument", "`weights` must be finite and not negative.")
  }
  invisible(TRUE)
}

# Require a backend package, with a message that points at the install and the
# method that needs it.
.sest_require <- function(backend, method) {
  if (!requireNamespace(backend, quietly = TRUE)) {
    .sest_refuse("backend_missing", sprintf(
      "method '%s' needs the '%s' package. Install it with install.packages('%s').",
      method, backend, backend))
  }
  invisible(TRUE)
}
