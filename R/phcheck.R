# -- Proportional-hazards check -----------------------------------------------

#' Check proportional hazards for a Cox fit
#'
#' Test each term of a Cox fit for a hazard ratio that changes with time, and
#' estimate the hazard ratio in separate time windows.
#'
#' @details
#' **The test** is the score test of Grambsch and Therneau (1994) for adding
#' \eqn{\gamma_k\, x_k\, g(t)} to the model, evaluated at the fitted
#' \eqn{\hat\beta} and \eqn{\gamma = 0}. Its score is the sum over events of the
#' Schoenfeld residual times \eqn{g(t)}; its information is the full
#' \eqn{2p \times 2p} matrix, so the statistic for a term is the score's quadratic
#' form in the Schur complement of the \eqn{\beta} block. Ties are handled as the
#' fit handled them (Efron or Breslow). `transform = "km"` uses
#' \eqn{g(t) = 1 - \hat S(t-)}, the left-continuous Kaplan-Meier estimate of the
#' pooled sample; `"identity"`, `"log"` and `"rank"` are the alternatives.
#'
#' **The hazard ratio over time** comes from one Cox fit per window
#' \eqn{(c_{k-1}, c_k]}, with entry at \eqn{c_{k-1}} (left truncation). Because
#' every risk set lies inside one window, these fits equal the
#' window-by-covariate interaction model with a common baseline.
#'
#' Stratified, counting-process, weighted and penalised fits, and fits with
#' `ties = "exact"`, are refused.
#'
#' @param fit A [sest_fit] of kind `"cox"` from `method = "cox"`.
#' @param transform Time transform for the test: `"km"` (default),
#'   `"identity"`, `"log"` or `"rank"`.
#' @param cuts Interior cut points (in time units) for the hazard ratio by
#'   window. The default cuts at the tertiles of the event times.
#' @param conf_level Confidence level for the window intervals.
#'
#' @returns A `sest_ph_check` list: `test` (data frame of `term`, `chisq`,
#'   `df`, `p_value`, with a final `GLOBAL` row), `hr_by_window` (data frame of
#'   `window`, `start`, `end`, `events`, `term`, `log_hr`, `se`, `hr`,
#'   `conf_low`, `conf_high`), `transform` and `cuts`.
#'
#' @references
#' Grambsch PM, Therneau TM. Proportional hazards tests and diagnostics based
#' on weighted residuals. *Biometrika* 1994; 81(3): 515-526.
#' \doi{10.1093/biomet/81.3.515}
#'
#' @examples
#' fit <- survestimand(survival::Surv(time, status) ~ trt + karno,
#'                survival::veteran, method = "cox")
#' sest_ph_check(fit, cuts = c(60, 180))
#' @family estimands-and-tests
#' @seealso [sest_logrank()].
#' @export
sest_ph_check <- function(fit, transform = c("km", "identity", "log", "rank"),
                          cuts = NULL, conf_level = 0.95) {
  transform <- .sest_match_arg(transform, c("km", "identity", "log", "rank"),
                               "transform")
  .sest_check_conf_level(conf_level)
  if (!is.null(cuts) && (!is.numeric(cuts) || length(cuts) == 0L ||
                         any(!is.finite(cuts)) || any(cuts <= 0))) {
    .sest_refuse("bad_argument", "`cuts` must be positive finite times.")
  }
  raw <- .sest_check_plain_cox(fit)
  y <- raw$y
  time <- y[, 1L]
  status <- y[, 2L]
  x <- stats::model.matrix(raw)
  beta <- stats::coef(raw)
  x <- x[, names(beta), drop = FALSE]

  # g(t) at each observation's time; centring does not change the test.
  g_all <- switch(transform,
    identity = time,
    log = log(time),
    rank = rank(time),
    km = {
      km <- survival::survfit(survival::Surv(time, status) ~ 1)
      1 - c(1, km$surv)[findInterval(time, km$time, left.open = TRUE) + 1L]
    })

  st <- .sest_score_test(x, time, status, beta, g_all,
                         efron = identical(raw$method, "efron"))
  asgn <- raw$assign
  p <- length(beta)
  test_one <- function(cols) {
    kk <- c(seq_len(p), p + cols)
    u <- c(numeric(p), st$u[cols])
    drop(crossprod(u, solve(st$imat[kk, kk], u)))
  }
  chisq <- c(vapply(asgn, test_one, numeric(1)),
             GLOBAL = {
               u <- c(numeric(p), st$u)
               drop(crossprod(u, solve(st$imat, u)))
             })
  df <- c(lengths(asgn), GLOBAL = p)
  test <- data.frame(term = names(chisq), chisq = unname(chisq),
                     df = as.integer(df),
                     p_value = stats::pchisq(chisq, df, lower.tail = FALSE),
                     stringsAsFactors = FALSE)

  if (is.null(cuts)) {
    cuts <- unname(stats::quantile(time[status == 1L], c(1, 2) / 3))
  }
  cuts <- sort(unique(as.numeric(cuts)))
  hr <- .sest_hr_by_window(x, time, status, cuts, raw$method, conf_level)
  structure(list(test = test, hr_by_window = hr, transform = transform,
                 cuts = cuts),
            class = "sest_ph_check")
}

# The coxph object of a plain (unstratified, right-censored, unweighted,
# unpenalised) Cox fit, or a typed refusal.
.sest_check_plain_cox <- function(fit) {
  if (!S7::S7_inherits(fit, sest_fit) || !inherits(fit@fit, "coxph")) {
    .sest_refuse("not_cox", "`fit` must be a sest_fit from method = \"cox\".")
  }
  raw <- fit@fit
  if (!identical(fit@method, "cox") || !is.null(raw$coxlist2) ||
      !is.null(raw$pterms)) {
    .sest_refuse("not_supported", "penalised Cox fits are not supported.")
  }
  if (length(attr(stats::terms(raw), "specials")$strata) > 0L) {
    .sest_refuse("not_supported", "stratified Cox fits are not supported.")
  }
  if (identical(raw$method, "exact")) {
    .sest_refuse("not_supported", "the test handles Efron or Breslow ties; ",
                 "refit with `ties = \"efron\"` or `\"breslow\"`.")
  }
  if (is.null(raw$y) || ncol(raw$y) != 2L) {
    .sest_refuse("not_supported",
                 "only right-censored Surv(time, status) fits are supported.")
  }
  if (!is.null(raw$weights) && any(raw$weights != 1)) {
    .sest_refuse("not_supported", "weighted Cox fits are not supported.")
  }
  if (!is.null(raw$naive.var)) {
    .sest_refuse("not_supported", "fits with a robust (cluster or id) ",
                 "variance are not supported: the test assumes independent ",
                 "subjects.")
  }
  raw
}

# Score for gamma and the full information matrix of (beta, gamma) at
# (beta-hat, 0) for the model with extra terms x * g(t).
.sest_score_test <- function(x, time, status, beta, g_all, efron) {
  x <- sweep(x, 2L, colMeans(x))
  p <- ncol(x)
  r <- exp(drop(x %*% beta))
  tj <- sort(unique(time[status == 1L]))
  g_ev <- g_all[status == 1L]
  g_ev <- g_ev - mean(g_ev)
  gt <- g_ev[match(tj, time[status == 1L])]
  u <- numeric(p)
  i11 <- i12 <- i22 <- matrix(0, p, p)
  for (j in seq_along(tj)) {
    at_risk <- time >= tj[j]
    dead <- time == tj[j] & status == 1L
    d <- sum(dead)
    xr <- x[at_risk, , drop = FALSE]
    wr <- r[at_risk]
    dr <- dead[at_risk]
    steps <- if (efron) (seq_len(d) - 1L) / d else rep(0, d)
    xbar_sum <- numeric(p)
    v_sum <- matrix(0, p, p)
    for (s in steps) {
      w <- wr * ifelse(dr, 1 - s, 1)
      s0 <- sum(w)
      xbar <- colSums(w * xr) / s0
      v_sum <- v_sum + crossprod(xr * sqrt(w)) / s0 - tcrossprod(xbar)
      xbar_sum <- xbar_sum + xbar
    }
    resid <- colSums(x[dead, , drop = FALSE]) - xbar_sum
    u <- u + gt[j] * resid
    i11 <- i11 + v_sum
    i12 <- i12 + gt[j] * v_sum
    i22 <- i22 + gt[j]^2 * v_sum
  }
  list(u = u, imat = rbind(cbind(i11, i12), cbind(t(i12), i22)))
}

# One Cox fit per time window, with entry at the window's start.
.sest_hr_by_window <- function(x, time, status, cuts, ties, conf_level) {
  edges <- c(0, cuts, Inf)
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  out <- lapply(seq_len(length(edges) - 1L), function(k) {
    a <- edges[k]
    b <- edges[k + 1L]
    i <- time > a
    tstop <- pmin(time[i], b)
    ev <- as.integer(status[i] == 1L & time[i] <= b)
    if (sum(ev) == 0L) {
      .sest_refuse("empty_window", sprintf(
        "the window [%g, %g) has no events; choose other `cuts`.", a, b))
    }
    xw <- x[i, , drop = FALSE]
    cf <- survival::coxph(survival::Surv(rep(a, sum(i)), tstop, ev) ~ xw,
                          ties = ties)
    est <- stats::coef(cf)
    if (anyNA(est)) {
      .sest_refuse("empty_window", sprintf(
        "a covariate is not estimable in the window [%g, %g); choose other `cuts`.",
        a, b))
    }
    se <- sqrt(diag(stats::vcov(cf)))
    data.frame(window = k, start = a, end = b, events = sum(ev),
               term = colnames(x), log_hr = unname(est), se = unname(se),
               hr = exp(unname(est)), conf_low = exp(unname(est - z * se)),
               conf_high = exp(unname(est + z * se)), stringsAsFactors = FALSE)
  })
  do.call(rbind, out)
}

#' @export
print.sest_ph_check <- function(x, ...) {
  cat(sprintf("<sest_ph_check> transform = %s\n", x$transform))
  print(x$test, row.names = FALSE, digits = 4L)
  cat("\n  hazard ratio by time window:\n")
  print(x$hr_by_window[, c("window", "start", "end", "events", "term", "hr",
                           "conf_low", "conf_high")],
        row.names = FALSE, digits = 4L)
  invisible(x)
}
