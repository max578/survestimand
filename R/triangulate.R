# -- Cross-method triangulation -----------------------------------------------

#' Triangulate a survival question across methods
#'
#' Fit the same data under several methods and compare them on the restricted
#' mean survival time (and, if a landmark time is given, on survival at that
#' time). Every method is put on the same estimand first, so the spread across
#' methods measures disagreement about the shape of the hazard, not a
#' difference in what is being estimated.
#'
#' @details
#' **The estimand.** With `newdata = NULL` (the default) every method estimates
#' the *marginal* quantity of the sample: model-based fits are standardised
#' (each row's predicted curve, averaged over the rows of `data`), and
#' Kaplan-Meier is fitted to the whole sample. With a one-row `newdata`, the
#' model-based fits are compared *conditionally* at that profile and
#' Kaplan-Meier, which has no conditional counterpart, is dropped with a
#' warning. The `estimand` column of the result records which.
#'
#' **The flag.** The spread (largest minus smallest estimate) is divided by the
#' standard error of the sample's Kaplan-Meier estimate of the same quantity
#' (Greenwood for survival, the area formula for the RMST), and the methods are
#' flagged as disagreeing when this exceeds `threshold`. The default of 2 was
#' calibrated by simulation: under correctly specified proportional-hazards
#' truths the standardised spread stayed below 0.75 standard errors in 99
#' percent of replicates (n = 400, about 100 events). The relative spread
#' (spread over the mean) is reported as well but no longer drives the flag.
#'
#' **What the flag can and cannot see.** In the same calibration the flag
#' almost never fired on two misspecified truths (a log-normal
#' accelerated-failure-time truth, and a treatment effect that reverses at
#' \eqn{t = 3}): at n = 1000 it fired in 0 percent of replicates at 2 standard
#' errors and at most 6.5 percent at 1. Standardised Weibull and Cox fits
#' estimate the marginal RMST well even when their hazard model is wrong, so
#' agreement on this quantity is not evidence that a model is correctly
#' specified; use [survkit_ph_check()] and the hazard ratio by window for that.
#' For a conditional comparison the yardstick is still the marginal error,
#' which understates the noise of a conditional estimate; read that flag as
#' indicative.
#'
#' @param formula A model formula with a `survival::Surv()` response.
#' @param data A data frame.
#' @param methods Character vector of registry keys to compare (default
#'   `c("weibull", "cox", "km")`). Methods whose backend is missing, or that fail
#'   to fit, are dropped with a warning.
#' @param tau Numeric horizon for the restricted mean. The default is the 90th
#'   percentile of the observed times.
#' @param time_star Optional landmark time; when given, survival at `time_star`
#'   is compared as well.
#' @param newdata Optional one-row covariate profile for a conditional
#'   comparison.
#' @param threshold Spread, in standard errors of the Kaplan-Meier estimate,
#'   above which the methods are flagged (default `2`).
#' @param ... Passed to each [survkit()] fit.
#'
#' @returns A `survkit_triangulation` list: `methods`, `tau`, `time_star`,
#'   `estimand` (`"marginal"` or `"conditional"`), `rmst` and `survival`
#'   (per-method estimates with an `estimand` column), `disagreement` (per
#'   quantity: `spread`, `relative`, `scale_se`, `spread_se`, `flagged`),
#'   `flagged` and `threshold`. It has a `print` method.
#' @examplesIf requireNamespace("flexsurv", quietly = TRUE)
#' tri <- survkit_triangulate(survival::Surv(time, status) ~ age + sex,
#'                            survival::lung, methods = c("weibull", "cox", "km"),
#'                            tau = 500)
#' tri
#' @family model-fitting
#' @seealso [survkit_rmst()] for the quantity compared, [survkit()] for a single
#'   fit.
#' @export
survkit_triangulate <- function(formula, data, methods = c("weibull", "cox", "km"),
                                tau = NULL, time_star = NULL, newdata = NULL,
                                threshold = 2, ...) {
  data <- data[stats::complete.cases(data[, all.vars(formula), drop = FALSE]), ,
               drop = FALSE]
  if (is.null(tau)) {
    tau <- stats::quantile(.survkit_response_times(formula, data), 0.9,
                           names = FALSE, na.rm = TRUE)
  }
  conditional <- !is.null(newdata)
  if (conditional && (!is.data.frame(newdata) || nrow(newdata) != 1L)) {
    .survkit_refuse("bad_argument", "`newdata` must be a one-row data frame.")
  }

  # Fit each method, dropping any whose backend is missing or that errors. A
  # non-parametric method is fit marginally.
  kinds <- vapply(methods, function(m) {
    spec <- tryCatch(.survkit_lookup(m), error = function(e) NULL)
    if (is.null(spec)) NA_character_ else spec$kind
  }, character(1))
  if (conditional && any(kinds %in% "nonparametric")) {
    warning("triangulation: Kaplan-Meier has no conditional estimand and is ",
            "dropped when `newdata` is given.", call. = FALSE)
    methods <- methods[!kinds %in% "nonparametric"]
    kinds <- kinds[!kinds %in% "nonparametric"]
  }
  errors <- character(0)
  fits <- lapply(seq_along(methods), function(j) {
    if (is.na(kinds[j])) {
      errors[methods[j]] <<- "unknown method"
      return(NULL)
    }
    f <- if (identical(kinds[j], "nonparametric")) {
      stats::reformulate("1", response = deparse(formula[[2L]]))
    } else {
      formula
    }
    tryCatch(
      survkit(f, data, method = methods[j], check_power = FALSE, ...),
      error = function(e) {
        errors[methods[j]] <<- conditionMessage(e)
        NULL
      })
  })
  names(fits) <- methods
  if (length(errors) > 0L) {
    warning("triangulation dropped: ",
            paste(sprintf("%s (%s)", names(errors), errors), collapse = "; "),
            call. = FALSE)
  }
  fits <- fits[!vapply(fits, is.null, logical(1))]
  if (length(fits) < 2L) {
    stop("triangulation needs at least two methods that fit.", call. = FALSE)
  }

  # Every method on the same estimand.
  rows <- if (conditional) newdata else data
  est <- do.call(rbind, lapply(names(fits), function(m) {
    f <- fits[[m]]
    v <- if (identical(f@kind, "nonparametric")) {
      y <- .survkit_response(formula, data)
      k <- .survkit_km_one(y[, 1L], y[, 2L], time_star, tau)
      rbind(if (!is.null(k$survival)) data.frame(estimand = "survival",
                                                 k$survival[, c("time", "estimate")]),
            data.frame(estimand = "rmst", k$rmst[, c("time", "estimate")]))
    } else {
      .survkit_std_one(f, rows, time_star, tau)
    }
    v$method <- m
    v
  }))
  label <- if (conditional) "conditional" else "marginal"
  rmst <- est[est$estimand == "rmst", ]
  rmst <- data.frame(method = rmst$method, tau = tau, rmst = rmst$estimate,
                     estimand = label, stringsAsFactors = FALSE)
  surv <- NULL
  if (!is.null(time_star)) {
    sv <- est[est$estimand == "survival", ]
    surv <- data.frame(method = sv$method, time = time_star,
                       survival = sv$estimate, estimand = label,
                       stringsAsFactors = FALSE)
  }

  # The yardstick: the sample's Kaplan-Meier standard errors.
  y <- .survkit_response(formula, data)
  if (!identical(attr(y, "type"), "right")) {
    .survkit_refuse("bad_response", "triangulation needs a right-censored ",
                    "Surv(time, status) response.")
  }
  km <- .survkit_km_one(y[, 1L], y[, 2L], time_star, tau)
  dis <- .survkit_disagreement(rmst$rmst, "rmst", threshold, km$rmst$se)
  if (!is.null(surv)) {
    dis <- rbind(dis, .survkit_disagreement(surv$survival, "survival", threshold,
                                            km$survival$se))
  }

  structure(
    list(methods = names(fits), tau = tau, time_star = time_star,
         estimand = label, rmst = rmst, survival = surv, disagreement = dis,
         flagged = any(dis$flagged), threshold = threshold),
    class = "survkit_triangulation")
}

# Spread of a set of estimates, relative to their mean and in standard
# errors of the Kaplan-Meier estimate; flagged on the latter.
.survkit_disagreement <- function(values, quantity, threshold, scale_se) {
  values <- values[is.finite(values)]
  spread <- if (length(values) > 1L) diff(range(values)) else 0
  relative <- if (length(values) > 0L && mean(values) != 0) {
    spread / abs(mean(values))
  } else {
    NA_real_
  }
  if (!is.finite(scale_se) || scale_se <= 0) {
    .survkit_refuse("no_scale", "the Kaplan-Meier standard error of ", quantity,
                    " is not positive; the spread cannot be scaled.")
  }
  data.frame(
    quantity = quantity, spread = spread, relative = relative,
    scale_se = scale_se, spread_se = spread / scale_se,
    flagged = spread / scale_se > threshold, stringsAsFactors = FALSE)
}

# The time column of the Surv() response, for the default RMST horizon.
.survkit_response_times <- function(formula, data) {
  resp <- stats::model.response(stats::model.frame(formula, data))
  if (!inherits(resp, "Surv")) {
    stop("the formula response must be a `survival::Surv()` object.",
         call. = FALSE)
  }
  rm <- unclass(resp)
  rm[, if (ncol(rm) >= 3L) 2L else 1L]
}

#' @export
print.survkit_triangulation <- function(x, ...) {
  cat(sprintf("<survkit_triangulation> methods: %s; estimand: %s\n",
              paste(x$methods, collapse = ", "), x$estimand))
  cat(sprintf("  restricted mean at tau = %.4g\n", x$tau))
  print(x$rmst, row.names = FALSE)
  if (!is.null(x$survival)) {
    cat(sprintf("\n  survival at t = %.4g\n", x$time_star))
    print(x$survival, row.names = FALSE)
  }
  cat(sprintf("\n  disagreement (flag: spread > %g Kaplan-Meier standard errors):\n",
              x$threshold))
  print(x$disagreement, row.names = FALSE)
  verdict <- if (isTRUE(x$flagged)) {
    "DISAGREEMENT -- methods differ beyond threshold; suspect misspecification"
  } else {
    "agreement -- methods concur within threshold"
  }
  cat(sprintf("\n  verdict: %s\n", verdict))
  invisible(x)
}
