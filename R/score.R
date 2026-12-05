# -- Predictive scoring -------------------------------------------------------
# Scores a fit on held-out (or in-sample) data at a set of horizons:
# discrimination by Harrell's concordance, and calibration-and-accuracy by the
# inverse-probability-of-censoring-weighted Brier score (Graf et al. 1999) with
# its index of prediction accuracy (one minus the Brier relative to a
# covariate-free Kaplan-Meier). Right-censored responses only.

#' Score a fit's predictions
#'
#' Evaluate a fitted model's predictions at one or more horizons: the concordance
#' index (discrimination) and the inverse-probability-of-censoring-weighted Brier
#' score with its index of prediction accuracy (calibration and accuracy against
#' a covariate-free Kaplan-Meier reference).
#'
#' @param fit A [sest_fit] of kind `"parametric"`, `"spline"`, `"cure"`,
#'   `"cox"` or `"nonparametric"` with a right-censored
#'   `survival::Surv(time, status)` response. Other kinds are refused.
#' @param data A data frame carrying the response and covariates to score on
#'   (in-sample if it is the training data, out-of-sample otherwise).
#' @param times Numeric horizons at which to score.
#'
#' @returns A data frame with `time`, `cindex` (Harrell's C using predicted risk
#'   at that horizon), `cindex_uno` (Uno's C truncated at that horizon),
#'   `brier` (IPCW Brier) and `ipa` (index of prediction accuracy). Under
#'   proportional hazards the order of the predicted risks is the same at every
#'   horizon, so a Cox fit has one Harrell's C for all `times`.
#'
#' @details
#' The inverse-probability-of-censoring-weighted Brier score at horizon
#' \eqn{t} is
#' \deqn{BS(t) = \frac{1}{n}\sum_{i=1}^n \Big[
#'   \frac{\big(0 - \hat S(t \mid x_i)\big)^2}{\hat G(T_i)}
#'   \mathbf{1}(T_i \le t, \delta_i = 1) +
#'   \frac{\big(1 - \hat S(t \mid x_i)\big)^2}{\hat G(t)}
#'   \mathbf{1}(T_i > t) \Big]}
#' where \eqn{\hat S(\cdot \mid x_i)} is the predicted survival probability,
#' \eqn{\hat G} is the Kaplan-Meier estimator of the *censoring* survival
#' function, and the index of prediction accuracy is
#' \eqn{IPA(t) = 1 - BS(t) / BS_0(t)} against a covariate-free reference
#' \eqn{BS_0}.
#'
#' Uno's C at horizon \eqn{t} weights each comparable pair, whose shorter time
#' \eqn{T_i < t} is an event, by \eqn{\hat G(T_i)^{-2}} (Uno et al. 2011); its
#' limit does not depend on the censoring distribution. It is computed by
#' `survival::concordance()` with `timewt = "n/G2"` and `ymax = t`.
#'
#' @references
#' Graf E, Schmoor C, Sauerbrei W, Schumacher M. Assessment and comparison of
#' prognostic classification schemes for survival data. *Statistics in
#' Medicine* 1999; 18(17-18): 2529-2545.
#' \doi{10.1002/(SICI)1097-0258(19990915/30)18:17/18<2529::AID-SIM274>3.0.CO;2-5}
#'
#' Uno H, Cai T, Pencina MJ, D'Agostino RB, Wei LJ. On the C-statistics for
#' evaluating overall adequacy of risk prediction procedures with censored
#' survival data. *Statistics in Medicine* 2011; 30(10): 1105-1117.
#' \doi{10.1002/sim.4154}
#'
#' @examples
#' fit <- survestimand(survival::Surv(time, status) ~ age + sex, survival::lung,
#'                method = "cox")
#' sest_score(fit, survival::lung, times = c(200, 400, 600))
#' @family model-fitting
#' @seealso [sest_curve()] for the predictions scored here.
#' @export
sest_score <- function(fit, data, times) {
  .sest_check_fit(fit)
  .sest_check_data(data)
  .sest_check_times(times, "times", null_ok = FALSE)
  if (identical(fit@kind, "competing")) {
    .sest_refuse("not_supported", "competing-risk fits are not scored: the ",
                 "C-index and Brier score here assume a single event type.")
  }
  engine <- .sest_check_has_curve(fit)
  mf <- .sest_backend(
    stats::model.frame(.sest_surv_formula(fit@formula), data),
    "the model frame")
  dropped <- attr(mf, "na.action")
  if (!is.null(dropped)) {
    data <- data[-dropped, , drop = FALSE]
  }
  if (nrow(data) == 0L) {
    .sest_refuse("no_data", "`data` has no complete rows.")
  }
  rc <- .sest_right_censored(stats::model.response(mf))

  surv_mat <- .sest_backend(.sest_predict_matrix(fit, data, times, engine),
                            fit@backend)
  brier <- .sest_brier(surv_mat, rc$time, rc$status, times)

  # Reference Brier: the covariate-free Kaplan-Meier survival for everyone.
  mfit <- survival::survfit(survival::Surv(rc$time, rc$status) ~ 1)
  m_surv <- .sest_step_surv(mfit)
  null_mat <- matrix(rep(vapply(times, m_surv, numeric(1)), each = length(rc$time)),
                     nrow = length(rc$time))
  brier_null <- .sest_brier(null_mat, rc$time, rc$status, times)
  ipa <- 1 - brier / brier_null

  # Marker is predicted survival at the horizon: survival::concordance reads a
  # larger marker as a longer survival time, so a higher predicted survival
  # scores concordant with a longer observed time.
  cindex <- vapply(seq_along(times), function(k) {
    df <- data.frame(.time = rc$time, .status = rc$status,
                     marker = surv_mat[, k])
    survival::concordance(
      survival::Surv(.time, .status) ~ marker, data = df)$concordance
  }, numeric(1))
  cindex_uno <- vapply(seq_along(times), function(k) {
    df <- data.frame(.time = rc$time, .status = rc$status,
                     marker = surv_mat[, k])
    survival::concordance(
      survival::Surv(.time, .status) ~ marker, data = df, timewt = "n/G2",
      ymax = times[k])$concordance
  }, numeric(1))

  data.frame(time = times, cindex = cindex, cindex_uno = cindex_uno,
             brier = brier, ipa = ipa, stringsAsFactors = FALSE)
}

# Per-subject predicted survival on the time grid, as an n-by-length(times)
# matrix, using each backend's own prediction machinery.
.sest_predict_matrix <- function(fit, data, times,
                                engine = .sest_curve_engine(fit)) {
  if (identical(engine, "km")) {
    return(.sest_km_matrix(fit, data, times))
  }
  if (identical(engine, "flexsurv")) {
    sm <- summary(fit@fit, newdata = data, t = times, type = "survival",
                  ci = FALSE)
    # One row per subject, one column per time, also when there is one time.
    return(matrix(vapply(sm, function(d) d$est, numeric(length(times))),
                  ncol = length(times), byrow = TRUE))
  }
  sf <- .sest_survfit(fit@fit, data)
  ss <- summary(sf, times = times, extend = TRUE)
  surv <- ss$surv
  if (is.null(dim(surv))) {
    surv <- matrix(surv, nrow = length(times))
  }
  t(surv)
}

# Kaplan-Meier survival on the time grid for each row of `data`, read from the
# curve of the row's own group.
.sest_km_matrix <- function(fit, data, times) {
  sf <- fit@fit
  ss <- summary(sf, times = times, extend = TRUE)
  if (is.null(sf$strata)) {
    return(matrix(ss$surv, nrow = nrow(data), ncol = length(times),
                  byrow = TRUE))
  }
  curves <- split(ss$surv, ss$strata)
  group <- .sest_km_groups(fit@formula, data)
  j <- match(group, names(curves))
  if (anyNA(j)) {
    .sest_refuse("bad_argument", "`data` has a group the Kaplan-Meier fit ",
                 "has no curve for: ", group[is.na(j)][1L], ".")
  }
  do.call(rbind, curves[j])
}

# The Kaplan-Meier group of each complete row of `data`, labelled as
# survival::survfit() labels its curves.
.sest_km_groups <- function(formula, data) {
  labels <- attr(stats::terms(formula), "term.labels")
  labels <- labels[!grepl("^(survival::)?cluster\\(", labels)]
  mf <- stats::model.frame(.sest_surv_formula(formula), data)
  mf <- mf[labels]
  names(mf) <- sub("survival::", "", names(mf), fixed = TRUE)
  as.character(survival::strata(mf))
}

# IPCW Brier score at each horizon: subjects who die by t contribute their
# squared error weighted by one over the censoring survival at their event time;
# subjects still at risk at t contribute weighted by the censoring survival at t;
# subjects censored before t drop out (weight zero).
.sest_brier <- function(surv_mat, time, status, times) {
  g <- .sest_censoring_km(time, status)
  # A death at T_i is weighted by the censoring survival just before T_i.
  g_ti <- pmax(g(time, left = TRUE), 1e-8)
  n <- length(time)

  vapply(seq_along(times), function(k) {
    t <- times[k]
    sk <- surv_mat[, k]
    g_t <- max(g(t), 1e-8)
    died <- time <= t & status == 1
    at_risk <- time > t
    w <- numeric(n)
    contrib <- numeric(n)
    w[died] <- 1 / g_ti[died]
    contrib[died] <- (0 - sk[died])^2
    w[at_risk] <- 1 / g_t
    contrib[at_risk] <- (1 - sk[at_risk])^2
    mean(w * contrib)
  }, numeric(1))
}

# Censoring survival G with events before censoring at a tied time, as in
# riskRegression; `left = TRUE` gives G(t-).
.sest_censoring_km <- function(time, status) {
  cj <- sort(unique(time[status == 0L]))
  n_j <- vapply(cj, function(c) sum(time > c | (time == c & status == 0L)),
                numeric(1))
  d_j <- tabulate(match(time[status == 0L], cj), nbins = length(cj))
  g <- cumprod(1 - d_j / n_j)
  function(t, left = FALSE) {
    c(1, g)[findInterval(t, cj, left.open = left) + 1L]
  }
}

# Right-continuous survival step function of a one-sample survfit.
.sest_step_surv <- function(sfit) {
  stats::stepfun(sfit$time, c(1, sfit$surv))
}

# Pull time and 0/1 status from a two-column right-censored Surv response.
.sest_right_censored <- function(resp) {
  if (!inherits(resp, "Surv")) {
    .sest_refuse("bad_response", "scoring needs a `survival::Surv()` ",
                 "response.")
  }
  rm <- unclass(resp)
  if (ncol(rm) != 2L) {
    .sest_refuse("bad_response", "scoring supports a right-censored ",
                 "`Surv(time, status)` response only.")
  }
  status <- rm[, 2L]
  if (!is.numeric(status) || any(!status %in% c(0, 1), na.rm = TRUE)) {
    .sest_refuse("bad_response", "the status must be 0/1 (right-censored).")
  }
  list(time = rm[, 1L], status = as.integer(status))
}
