# -- Log-rank test ------------------------------------------------------------
# The trial's own comparison: observed against expected events in each group,
# summed over the distinct event times (Mantel 1966; Peto & Peto 1972), with an
# optional stratification in which the observed-minus-expected vectors and their
# hypergeometric variances are summed over strata before the quadratic form.
# Written from the formula, not by calling survival::survdiff, so the test suite
# can check it against survdiff as an independent reference.

#' Log-rank test, optionally stratified
#'
#' Compare survival across the groups named on the right-hand side of
#' `formula` with the log-rank test. With `strata`, the test is the stratified
#' log-rank: each stratum contributes its own observed-minus-expected counts and
#' variance, and the sums enter one quadratic form.
#'
#' @details
#' At each distinct event time \eqn{t_j} in a stratum, with \eqn{n_j} at risk,
#' \eqn{d_j} events, and \eqn{n_{gj}} at risk in group \eqn{g}, the expected
#' count in group \eqn{g} is \eqn{E_{gj} = d_j n_{gj} / n_j} and the
#' hypergeometric covariance is
#' \deqn{V_{ghj} = d_j \frac{n_j - d_j}{n_j - 1} \frac{n_{gj}}{n_j}
#'   \left(\delta_{gh} - \frac{n_{hj}}{n_j}\right).}
#' The statistic is \eqn{(O - E)^\top V^{-} (O - E)} on the first \eqn{k - 1}
#' groups, referred to a chi-squared distribution on \eqn{k - 1} degrees of
#' freedom.
#'
#' @param formula A formula `survival::Surv(time, status) ~ group`, with a
#'   right-censored response. Several right-hand-side variables are crossed into
#'   one grouping.
#' @param data A data frame.
#' @param strata Optional character vector of column names in `data` to
#'   stratify on.
#'
#' @returns A `survkit_logrank` list: `statistic`, `df`, `p_value`, `table` (a
#'   data frame of `group`, `n`, `observed`, `expected`, `o_minus_e`),
#'   `variance` (the covariance matrix of `O - E`) and `strata` (the stratum
#'   names, or `NULL`). It has a `print` method.
#'
#' @references
#' Mantel N. Evaluation of survival data and two new rank order statistics
#' arising in its consideration. *Cancer Chemotherapy Reports* 1966; 50(3):
#' 163-170.
#'
#' @examples
#' survkit_logrank(survival::Surv(time, status) ~ trt, survival::veteran)
#' survkit_logrank(survival::Surv(time, status) ~ trt, survival::veteran,
#'                 strata = "celltype")
#' @family estimands-and-tests
#' @seealso [survkit_ph_check()] for the proportional-hazards check.
#' @export
survkit_logrank <- function(formula, data, strata = NULL) {
  if (!is.null(strata) && !all(strata %in% names(data))) {
    .survkit_refuse("bad_argument", "`strata` must name columns of `data`.")
  }
  data <- data[stats::complete.cases(data[, c(all.vars(formula), strata),
                                          drop = FALSE]), , drop = FALSE]
  rc <- .survkit_rc_frame(formula, data)
  rhs <- attr(stats::terms(formula), "term.labels")
  if (length(rhs) == 0L) {
    .survkit_refuse("bad_argument", "the formula needs a grouping variable.")
  }
  grp <- interaction(rc$mf[rhs], drop = TRUE, sep = ":")
  if (nlevels(grp) < 2L) {
    .survkit_refuse("one_group", "the log-rank test needs at least two groups.")
  }
  st <- if (is.null(strata)) {
    factor(rep("all", length(grp)))
  } else {
    interaction(data[strata], drop = TRUE, sep = ":")
  }

  k <- nlevels(grp)
  o_minus_e <- numeric(k)
  obs <- numeric(k)
  expct <- numeric(k)
  v <- matrix(0, k, k)
  for (s in levels(st)) {
    i <- st == s
    r <- .survkit_logrank_stratum(rc$time[i], rc$status[i], grp[i])
    obs <- obs + r$observed
    expct <- expct + r$expected
    v <- v + r$variance
  }
  o_minus_e <- obs - expct
  idx <- seq_len(k - 1L)
  vr <- v[idx, idx, drop = FALSE]
  if (qr(vr)$rank < length(idx)) {
    .survkit_refuse("singular_variance",
                    "the log-rank variance is singular: a group has no ",
                    "information (no events at risk).")
  }
  stat <- drop(crossprod(o_minus_e[idx], solve(vr, o_minus_e[idx])))
  dimnames(v) <- list(levels(grp), levels(grp))
  structure(
    list(statistic = stat, df = k - 1L,
         p_value = stats::pchisq(stat, k - 1L, lower.tail = FALSE),
         table = data.frame(group = levels(grp), n = as.integer(table(grp)),
                            observed = obs, expected = expct,
                            o_minus_e = o_minus_e, stringsAsFactors = FALSE),
         variance = v,
         strata = if (is.null(strata)) NULL else levels(st)),
    class = "survkit_logrank")
}

# Observed, expected and covariance for one stratum.
.survkit_logrank_stratum <- function(time, status, grp) {
  k <- nlevels(grp)
  tj <- sort(unique(time[status == 1L]))
  if (length(tj) == 0L) {
    return(list(observed = numeric(k), expected = numeric(k),
                variance = matrix(0, k, k)))
  }
  # At risk in each group at each event time: number with time >= t_j.
  n_g <- vapply(levels(grp), function(g) {
    tg <- sort(time[grp == g])
    length(tg) - findInterval(tj, tg, left.open = TRUE)
  }, numeric(length(tj)))
  d_g <- vapply(levels(grp), function(g) {
    tabulate(match(time[grp == g & status == 1L], tj), nbins = length(tj))
  }, numeric(length(tj)))
  n_g <- matrix(n_g, nrow = length(tj))
  d_g <- matrix(d_g, nrow = length(tj))
  n <- rowSums(n_g)
  d <- rowSums(d_g)
  expct <- colSums(d * n_g / n)
  fac <- ifelse(n > 1, d * (n - d) / (n - 1), 0)
  p <- n_g / n
  v <- diag(colSums(fac * p), k) - crossprod(sqrt(fac) * p)
  list(observed = colSums(d_g), expected = expct, variance = v)
}

#' @export
print.survkit_logrank <- function(x, ...) {
  cat(sprintf("<survkit_logrank>%s\n",
              if (is.null(x$strata)) "" else
                sprintf(" stratified by %d strata", length(x$strata))))
  print(x$table, row.names = FALSE, digits = 4L)
  cat(sprintf("\n  chi-squared = %.4g on %d df, p = %.4g\n",
              x$statistic, x$df, x$p_value))
  invisible(x)
}
