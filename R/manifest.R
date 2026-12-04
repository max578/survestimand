# -- Ensemble-manifest emission -----------------------------------------------
# Orchestra composition without coupling. A fitted model is turned into a draw
# ensemble (a Gaussian approximation of the sampling distribution of the
# coefficients), shaped like the `pesto_ensemble_manifest` contract (C2) so the
# composition layer can wrap it without survestimand importing any sibling. The
# emission is self-contained: it produces a `sest_manifest` that carries the
# manifest fields, and stays available with no orchestra package installed.

#' Emit an ensemble manifest from a fitted model
#'
#' Produce a draw ensemble for orchestra composition. Coefficients are drawn from
#' their Gaussian sampling approximation (mean = estimate, covariance = `vcov`;
#' a fit without a finite covariance matrix is refused),
#' and the result is shaped to the ensemble-manifest contract (a parameter draw
#' frame with provenance) so a `pesto_ensemble_manifest`-compatible adapter can
#' consume it.
#'
#' When `times` and a single-profile `newdata` are given and the fit is
#' parametric, spline or cure, the `outputs` slot carries a genuine per-draw
#' survival ensemble: the draws come from the backend's own sampling
#' distribution and each draw's survival is evaluated through the fitted
#' distribution function, so `params` and `outputs` share the same draws. For a
#' Cox-family or non-parametric fit a per-draw survival ensemble would also need
#' the baseline-hazard uncertainty, so `outputs` instead holds the
#' maximum-likelihood survival curve marked with `draw = 0`.
#'
#' @param fit A [sest_fit].
#' @param n_draws Integer number of draws (default `200L`).
#' @param times Optional numeric time grid for the survival outputs. `NULL`
#'   (default) emits a parameters-only manifest.
#' @param newdata Optional single covariate profile (one row) for the survival
#'   outputs. Required for the per-draw survival ensemble.
#' @param seed Optional integer RNG seed (recorded in the manifest). The
#'   caller's random-number state is restored.
#'
#' @returns A [sest_manifest] object.
#'
#' @examplesIf requireNamespace("flexsurv", quietly = TRUE)
#' fit <- survestimand(survival::Surv(time, status) ~ age, survival::lung, method = "weibull")
#' m <- as_sest_manifest(fit, n_draws = 50L, seed = 1L)
#' nrow(m@params)
#'
#' @seealso [sest_manifest] for the returned class, [survestimand()] for the
#'   fit.
#' @export
as_sest_manifest <- function(fit, n_draws = 200L, times = NULL,
                                 newdata = NULL, seed = NULL) {
  .sest_check_fit(fit)
  .sest_check_count(n_draws, "n_draws", 1L)
  .sest_check_times(times, "times")
  if (!is.null(seed)) {
    .sest_check_seed(seed)
    m <- .sest_with_seed(seed, as_sest_manifest(fit, n_draws, times, newdata))
    m@seed <- as.integer(seed)
    return(m)
  }
  est <- fit@coefficients
  if (length(est) == 0L) {
    .sest_refuse("no_coefficients", "the fit has no coefficients to draw ",
                 "from.")
  }

  # Prefer a genuine per-draw survival ensemble; fall back to Gaussian parameter
  # draws plus the maximum-likelihood curve when the ensemble is not available.
  grid <- numeric(0)
  ens <- NULL
  if (!is.null(times)) {
    grid <- as.numeric(times)
    ens <- .sest_surv_ensemble(fit, grid, newdata, n_draws)
  }

  outputs <- NULL
  if (!is.null(ens)) {
    draws <- ens$coef_draws
    outputs <- ens$outputs
  } else {
    draws <- .sest_draw_coef(est, fit@vcov, n_draws)
    if (!is.null(times)) {
      # A fit with no survival curve keeps its parameter draws and no outputs.
      pt <- tryCatch(sest_curve(fit, newdata = newdata, times = grid),
                     sest_refusal_not_supported = function(e) NULL)
      if (!is.null(pt)) {
        names(pt)[names(pt) == "value"] <- "survival"
        pt$draw <- 0L
        outputs <- pt
      }
    }
  }

  params <- data.frame(real_name = paste0("r", seq_len(nrow(draws))),
                       draws, check.names = FALSE, stringsAsFactors = FALSE)
  sest_manifest(
    params = params, outputs = outputs, time_grid = grid,
    method = fit@method,
    emitter_version = as.character(utils::packageVersion("survestimand")),
    seed = if (is.null(seed)) NA_integer_ else as.integer(seed))
}

# Per-draw survival ensemble for a flexsurv-backed fit. Uses the backend's own
# sampler to draw from the asymptotic normal of the estimates, then evaluates
# each draw's survival through the fitted distribution function so the parameter
# draws and the survival draws are one consistent ensemble. Returns NULL (the
# caller then falls back) unless the fit is flexsurv-backed and a single-profile
# `newdata` is supplied.
.sest_surv_ensemble <- function(fit, times, newdata, n_draws) {
  if (!inherits(fit@fit, "flexsurvreg")) {
    return(NULL)
  }
  if (is.null(newdata) || !requireNamespace("flexsurv", quietly = TRUE)) {
    return(NULL)
  }
  raw <- fit@fit
  dfns <- raw$dfns
  if (is.null(dfns) || is.null(dfns$p)) {
    return(NULL)
  }
  nb <- .sest_backend(
    flexsurv::normboot.flexsurvreg(raw, B = n_draws, newdata = newdata),
    "flexsurv")
  if (is.null(attr(nb, "rawsim"))) {
    return(NULL)
  }

  # Each row of `nb` holds the natural distribution parameters for one draw at
  # the requested profile; evaluate survival = 1 - F(t) through the backend's
  # own distribution function.
  param_names <- colnames(nb)
  surv <- vapply(seq_len(nrow(nb)), function(b) {
    args <- c(list(times), stats::setNames(as.list(nb[b, ]), param_names))
    1 - as.numeric(do.call(dfns$p, args))
  }, numeric(length(times)))

  outputs <- data.frame(
    draw = rep(seq_len(nrow(nb)), each = length(times)),
    time = rep(times, times = nrow(nb)),
    survival = as.numeric(surv), profile = 1L, stringsAsFactors = FALSE)
  list(outputs = outputs, coef_draws = as.data.frame(attr(nb, "rawsim")))
}

# Gaussian draws of the coefficients with mean `est` and covariance `vcov`,
# from the eigendecomposition of the covariance (the construction of
# MASS::mvrnorm(), so a seeded draw is the same with or without MASS).
.sest_draw_coef <- function(est, vcov, n_draws) {
  p <- length(est)
  v <- if (is.null(vcov)) NULL else as.matrix(vcov)
  if (is.null(v) || !identical(dim(v), c(p, p)) || any(!is.finite(v))) {
    .sest_refuse("no_covariance", "the fit has no finite covariance matrix ",
                 "for its ", p, " coefficients, so its sampling distribution ",
                 "cannot be drawn.")
  }
  e <- eigen(v, symmetric = TRUE)
  if (any(e$values < -1e-6 * abs(e$values[1L]))) {
    .sest_refuse("no_covariance", "the fit's covariance matrix is not ",
                 "positive semi-definite.")
  }
  x <- matrix(stats::rnorm(p * n_draws), n_draws)
  z <- t(drop(est) + e$vectors %*% diag(sqrt(pmax(e$values, 0)), p) %*% t(x))
  colnames(z) <- names(est) %||% paste0("b", seq_len(p))
  as.data.frame(z)
}
