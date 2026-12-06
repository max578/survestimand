# -- Pseudo-observation regression ----------------------------------------------

#' Pseudo-observation regression for an arm contrast
#'
#' Compute a pseudo-observation for every subject (survival at `time`, the
#' restricted mean to `time`, or, for a competing-risks outcome, the
#' cumulative incidence of a cause at `time` or the time lost to it), regress
#' the pseudo-observations on arm and covariates with an identity link, and
#' report the arm contrast with a sandwich (HC0) standard error.
#'
#' @details
#' Pseudo-observations come from `survival::pseudo()` on the pooled
#' Kaplan-Meier (or Aalen-Johansen) fit, which uses the infinitesimal
#' jackknife: for subject \eqn{i},
#' \eqn{\hat\theta_i = n\hat\theta - (n - 1)\hat\theta_{(-i)}} to first order.
#' The regression is ordinary least squares,
#' \eqn{\hat\beta = (X^\top X)^{-1} X^\top \hat\theta}, with variance
#' \eqn{(X^\top X)^{-1} X^\top \mathrm{diag}(e_i^2) X (X^\top X)^{-1}} (HC0).
#' The variance does not account for the pseudo-observations being estimated;
#' Andersen, Hansen and Klein (2004) report it adequate in practice.
#'
#' Each arm's standardised mean is \eqn{\bar x(a)^\top\hat\beta}, where
#' \eqn{\bar x(a)} is the average design row with everyone assigned \eqn{a}; the
#' contrast is the difference of these means, with its sandwich error. With the
#' arm as a main effect only, the contrast is the arm coefficient. Under
#' randomisation it estimates the marginal difference in the chosen quantity
#' even if the covariate part of the linear model is wrong, provided censoring
#' depends neither on the covariates nor on the arm: the pseudo-observations
#' come from one Kaplan-Meier (or Aalen-Johansen) fit of the pooled sample.
#'
#' @param formula `survival::Surv(time, status) ~ arm + covariates` (or a
#'   multi-state `Surv(time, event)` for `"cif"` and `"time_lost"`).
#' @param data A data frame.
#' @param arm Name of the arm column; it must be on the right-hand side.
#' @param type `"rmst"`, `"survival"`, `"cif"` or `"time_lost"`.
#' @param time The landmark time (survival, cumulative incidence) or the
#'   horizon (RMST, time lost).
#' @param cause For `"cif"` and `"time_lost"`, the level of the event.
#' @param reference Reference arm level (default: the first level).
#' @param conf_level Confidence level.
#'
#' @returns A `sest_contrast` list (see [sest_contrast()]) with
#'   `interval = "sandwich"`, plus `coefficients` (data frame of `term`,
#'   `estimate`, `se`), `pseudo` (the pseudo-observations, one per row used),
#'   `type` and `cause`.
#'
#' @references
#' Andersen PK, Hansen MG, Klein JP. Regression analysis of restricted mean
#' survival time based on pseudo-observations. *Lifetime Data Analysis* 2004;
#' 10(4): 335-350. \doi{10.1007/s10985-004-4771-0}
#'
#' @examples
#' v <- survival::veteran
#' sest_pseudo(survival::Surv(time, status) ~ trt + karno, v, arm = "trt",
#'                type = "rmst", time = 365)
#' @family estimands-and-tests
#' @seealso [sest_contrast()], [sest_cr_contrast()].
#' @export
sest_pseudo <- function(formula, data, arm,
                        type = c("rmst", "survival", "cif", "time_lost"),
                        time, cause = NULL, reference = NULL,
                        conf_level = 0.95) {
  type <- .sest_match_arg(type, c("rmst", "survival", "cif", "time_lost"),
                          "type")
  .sest_check_formula(formula)
  .sest_check_time(time, "time")
  .sest_check_conf_level(conf_level)
  cr <- type %in% c("cif", "time_lost")
  prep <- .sest_arm_prep(formula, data, arm, reference,
                         times = time, tau = NULL, need_in_model = TRUE)
  data <- prep$data
  lv <- prep$levels
  y <- .sest_response(formula, data)
  states <- attr(y, "states")
  if (cr) {
    if (is.null(states)) {
      .sest_refuse("bad_response", "`type = \"", type, "\"` needs a ",
                   "multi-state Surv(time, event) response.")
    }
    if (!is.character(cause) || length(cause) != 1L || !cause %in% states) {
      .sest_refuse("bad_argument", "`cause` must be one level of the event: ",
                   paste(states, collapse = ", "), ".")
    }
  } else if (!is.null(states) || !identical(attr(y, "type"), "right")) {
    .sest_refuse("bad_response", "`type = \"", type, "\"` needs a ",
                 "right-censored Surv(time, status) response.")
  }

  if (!any(as.integer(y[, 2L]) != 0L)) {
    .sest_refuse("no_events", "the response has no events, so there is ",
                 "nothing to contrast.")
  }

  # Pooled survfit with the data embedded in the call, so survival::pseudo()
  # can rebuild the model frame from inside this function.
  pd <- data.frame(.t = y[, 1L], .s = if (cr) {
    factor(y[, 2L], levels = 0:length(states), labels = c("censor", states))
  } else {
    y[, 2L]
  })
  sf <- do.call(survival::survfit,
                list(formula = survival::Surv(.t, .s) ~ 1, data = pd, model = TRUE))
  ptype <- if (type %in% c("rmst", "time_lost")) "sojourn" else "pstate"
  ps <- .sest_backend(survival::pseudo(sf, times = time, type = ptype),
                      "survival")
  ps <- if (cr) {
    matrix(ps, nrow = nrow(data))[, match(cause, sf$states)]
  } else if (identical(type, "rmst")) {
    matrix(ps, nrow = nrow(data))[, 1L]
  } else {
    as.numeric(ps)
  }

  d <- data
  d[[arm]] <- factor(as.character(d[[arm]]), levels = as.character(lv))
  rhs <- stats::delete.response(stats::terms(formula))
  std <- .sest_pseudo_standardise(rhs, d, arm, lv, ps, conf_level)
  arms <- cbind(estimand = type, time = time, std$arms,
                stringsAsFactors = FALSE)
  con <- cbind(estimand = type, time = time, std$contrasts,
               stringsAsFactors = FALSE)
  x <- std$x
  fit <- std$fit
  rownames(arms) <- NULL
  structure(
    list(arms = arms, contrasts = con, interval = "sandwich",
         n_boot = NA_integer_, n_boot_failed = NA_integer_,
         conf_level = conf_level, method = "pseudo",
         adjustment = "pseudo-observation regression", seed = NA_integer_,
         n = nrow(data), cause = cause, type = type,
         coefficients = data.frame(term = colnames(x), estimate = unname(fit$coef),
                                   se = sqrt(diag(fit$vcov)),
                                   stringsAsFactors = FALSE),
         pseudo = ps),
    class = "sest_contrast")
}

# Regress pseudo-observations `y` on the design of `rhs` and standardise over
# the rows of `d`: each arm's mean is the average design row with the arm set
# to that level, times the coefficients; contrasts are differences from the
# first level of `lv`, with the HC0 sandwich error.
.sest_pseudo_standardise <- function(rhs, d, arm, lv, y, conf_level) {
  x <- stats::model.matrix(rhs, d)
  fit <- .sest_ols_hc0(x, y)
  xbar <- vapply(lv, function(l) {
    da <- d
    da[[arm]] <- factor(rep(as.character(l), nrow(da)), levels = as.character(lv))
    colMeans(stats::model.matrix(rhs, da))
  }, numeric(ncol(x)))
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  est_a <- drop(crossprod(xbar, fit$coef))
  se_a <- sqrt(diag(crossprod(xbar, fit$vcov %*% xbar)))
  arms <- data.frame(arm = as.character(lv), estimate = unname(est_a),
                     se = unname(se_a), conf_low = unname(est_a - z * se_a),
                     conf_high = unname(est_a + z * se_a),
                     stringsAsFactors = FALSE)
  dx <- xbar[, -1L, drop = FALSE] - xbar[, 1L]
  est_c <- drop(crossprod(dx, fit$coef))
  se_c <- sqrt(diag(crossprod(dx, fit$vcov %*% dx)))
  con <- data.frame(arm = as.character(lv[-1L]),
                    reference = as.character(lv[1L]), estimate = unname(est_c),
                    se = unname(se_c), conf_low = unname(est_c - z * se_c),
                    conf_high = unname(est_c + z * se_c),
                    stringsAsFactors = FALSE)
  list(arms = arms, contrasts = con, x = x, fit = fit)
}

# Least squares with the HC0 sandwich covariance.
.sest_ols_hc0 <- function(x, y) {
  qx <- qr(x)
  if (qx$rank < ncol(x)) {
    .sest_refuse("rank_deficient", "the design matrix is rank deficient.")
  }
  xtx_inv <- chol2inv(qr.R(qx))[order(qx$pivot), order(qx$pivot)]
  b <- drop(xtx_inv %*% crossprod(x, y))
  e <- drop(y - x %*% b)
  meat <- crossprod(x * e)
  v <- xtx_inv %*% meat %*% xtx_inv
  names(b) <- colnames(x)
  dimnames(v) <- list(colnames(x), colnames(x))
  list(coef = b, vcov = v)
}
