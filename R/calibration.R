# -- Calibration of predicted risk at a horizon ------------------------------------

#' Calibration of a fit's predicted risk at a horizon
#'
#' Compare the risk a fit predicts by `time` with the risk observed, for the
#' rows of `data`: calibration in the large (observed against expected), the
#' calibration slope, and a smooth calibration curve with the integrated
#' calibration index (ICI) and its quantiles.
#'
#' @details
#' Let \eqn{p_i = 1 - \hat S(t \mid x_i)} be the predicted risk by \eqn{t} and
#' \eqn{c_i = \log\{-\log(1 - p_i)\}} its complementary log-log. The observed
#' risk is modelled by a Cox regression of the outcome on a natural cubic
#' spline of \eqn{c_i} with `df` degrees of freedom; the observed risk of row
#' \eqn{i} is \eqn{1 - \exp\{-\hat H_0(t)\exp(\hat\eta_i)\}} from that model.
#' The ICI is the mean of \eqn{|p_i - \hat o_i|} over the rows, and `e50`,
#' `e90` and `emax` are its median, 90th centile and maximum (Austin, Harrell
#' and van Klaveren 2020, who use restricted cubic splines; a natural cubic
#' spline is the same family of curves). The calibration slope is the
#' coefficient of \eqn{c_i} in a Cox regression on \eqn{c_i} alone: 1 for
#' predictions whose spread is right, below 1 when they are too extreme.
#' Calibration in the large compares the Kaplan-Meier risk by \eqn{t} with the
#' mean predicted risk.
#'
#' @param fit A [sest_fit] that [sest_score()] accepts: a right-censored
#'   `survival::Surv(time, status)` response and a survival curve per row.
#' @param data A data frame carrying the response and covariates (in-sample or
#'   held out).
#' @param time A single horizon.
#' @param df Degrees of freedom of the spline of the complementary log-log
#'   predicted risk.
#'
#' @returns A `sest_calibration` list: `summary` (a one-row data frame of
#'   `time`, `observed`, `expected`, `oe_ratio`, `slope`, `slope_se`, `ici`,
#'   `e50`, `e90`, `emax`, `n`, `events`) and `curve` (a data frame of
#'   `predicted` and `observed` risk per row, ordered by predicted risk).
#'
#' @references
#' Austin PC, Harrell FE, van Klaveren D. Graphical calibration curves and the
#' integrated calibration index (ICI) for survival models. *Statistics in
#' Medicine* 2020; 39(21): 2714-2742. \doi{10.1002/sim.8570}
#'
#' @examples
#' lung <- stats::na.omit(survival::lung[, c("time", "status", "age", "sex",
#'                                           "ph.ecog")])
#' fit <- survestimand(survival::Surv(time, status) ~ age + sex + ph.ecog,
#'                     lung, method = "cox")
#' sest_calibration(fit, lung, time = 365)
#' @family model-fitting
#' @seealso [sest_score()].
#' @export
sest_calibration <- function(fit, data, time, df = 3L) {
  .sest_check_fit(fit)
  .sest_check_data(data)
  .sest_check_time(time, "time")
  .sest_check_count(df, "df", 1L)
  if (identical(fit@kind, "competing")) {
    .sest_refuse("not_supported", "competing-risk fits are not calibrated ",
                 "here: the predicted risk assumes a single event type.")
  }
  .sest_check_has_curve(fit)
  resp <- stats::model.response(.sest_backend(
    stats::model.frame(.sest_surv_formula(fit@formula), data),
    "the model frame"))
  rc <- .sest_right_censored(resp)
  if (time > max(rc$time)) {
    .sest_refuse("horizon_beyond_data", sprintf(paste0(
      "the horizon %g is past the last observed time (%g)."), time,
      max(rc$time)))
  }
  if (sum(rc$status == 1L & rc$time <= time) < 2L * (df + 1L)) {
    .sest_refuse("too_few_events", "too few events by the horizon to fit ",
                 "the calibration curve.")
  }

  surv <- .sest_backend(.sest_predict_matrix(fit, data, time), fit@backend)
  p <- pmin(pmax(1 - surv[, 1L], 1e-10), 1 - 1e-10)
  cll <- log(-log(1 - p))
  cd <- data.frame(.time = rc$time, .status = rc$status, .cll = cll)

  # Smooth curve: Cox model on a natural spline of the cloglog predicted risk.
  cal <- .sest_backend(survival::coxph(
    survival::Surv(.time, .status) ~ splines::ns(.cll, df = df), data = cd),
    "survival")
  h0 <- survival::basehaz(cal, centered = FALSE)
  h0_t <- c(0, h0$hazard)[findInterval(time, h0$time) + 1L]
  lp <- stats::predict(cal, type = "lp", reference = "zero")
  obs <- 1 - exp(-h0_t * exp(lp))
  err <- abs(p - obs)

  # Slope: Cox model on the cloglog predicted risk alone.
  slope_fit <- .sest_backend(survival::coxph(
    survival::Surv(.time, .status) ~ .cll, data = cd), "survival")

  km <- survival::survfit(survival::Surv(rc$time, rc$status) ~ 1)
  observed <- 1 - .sest_step_surv(km)(time)
  expected <- mean(p)

  ord <- order(p)
  structure(
    list(summary = data.frame(
           time = time, observed = observed, expected = expected,
           oe_ratio = observed / expected,
           slope = unname(stats::coef(slope_fit)),
           slope_se = unname(sqrt(diag(stats::vcov(slope_fit)))),
           ici = mean(err), e50 = stats::median(err),
           e90 = unname(stats::quantile(err, 0.9)), emax = max(err),
           n = length(p), events = sum(rc$status == 1L & rc$time <= time),
           stringsAsFactors = FALSE),
         curve = data.frame(predicted = p[ord], observed = obs[ord])),
    class = "sest_calibration")
}

#' @export
print.sest_calibration <- function(x, ...) {
  cat(sprintf("<sest_calibration> at time %g; %d rows, %d events by then\n",
              x$summary$time, x$summary$n, x$summary$events))
  print(x$summary[, c("observed", "expected", "oe_ratio", "slope", "slope_se",
                      "ici", "e50", "e90", "emax")],
        row.names = FALSE, digits = 4L)
  invisible(x)
}
