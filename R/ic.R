# -- Information criteria across fits and stacked event types -------------------

#' Compare fits by AIC and BIC
#'
#' Tabulate the log-likelihood, the number of estimated parameters, AIC and BIC
#' of several fits of the same data.
#'
#' @details
#' \eqn{AIC = -2\ell + 2k} and \eqn{BIC = -2\ell + k \log n}, with \eqn{k} the
#' degrees of freedom the backend reports for its log-likelihood (the number
#' of coefficients, or the effective degrees of freedom of a penalised or
#' frailty fit) and \eqn{n} the number of observations (the
#' convention of flexsurv; survival's `BIC()` for a Cox fit uses the number of
#' events instead). The `likelihood` column says what \eqn{\ell} is: `"full"`
#' for parametric, spline and cure fits, `"partial"` for Cox-type fits, and
#' `"none"` for Kaplan-Meier (whose criteria are then `NA`). Criteria are
#' comparable only between fits with the same kind of likelihood on the same
#' rows; the `delta_aic` column is computed within each likelihood type.
#'
#' @param ... [sest_fit] objects, or one list of them. Names become the
#'   `fit` column (the method otherwise).
#'
#' @returns A data frame with `fit`, `method`, `likelihood`, `n`, `n_events`,
#'   `loglik`, `k`, `aic`, `bic` and `delta_aic`.
#'
#' @examplesIf requireNamespace("flexsurv", quietly = TRUE)
#' v <- survival::veteran
#' f <- survival::Surv(time, status) ~ trt + karno
#' sest_ic(weibull = survestimand(f, v, method = "weibull"),
#'            lognormal = survestimand(f, v, method = "lognormal"),
#'            cox = survestimand(f, v, method = "cox"))
#' @family model-fitting
#' @export
sest_ic <- function(...) {
  fits <- list(...)
  if (length(fits) == 1L && is.list(fits[[1L]]) &&
      !S7::S7_inherits(fits[[1L]], sest_fit)) {
    fits <- fits[[1L]]
  }
  if (length(fits) == 0L ||
      !all(vapply(fits, S7::S7_inherits, logical(1), class = sest_fit))) {
    .sest_refuse("bad_argument", "give sest_fit objects.")
  }
  ns <- vapply(fits, function(f) f@n, integer(1))
  if (length(unique(ns)) > 1L) {
    .sest_refuse("different_data", "the fits use different numbers of rows (",
                 paste(ns, collapse = ", "), "), so their criteria are not ",
                 "comparable. A covariate with missing values drops rows from ",
                 "the fits that use it; fit every model on the same complete ",
                 "rows.")
  }
  nm <- names(fits) %||% rep("", length(fits))
  methods <- vapply(fits, function(f) f@method, character(1))
  nm[!nzchar(nm)] <- methods[!nzchar(nm)]
  lik <- vapply(fits, function(f) {
    if (identical(f@kind, "nonparametric")) "none"
    else if (f@kind %in% c("parametric", "spline", "cure", "interval")) "full"
    else "partial"
  }, character(1))
  ll <- vapply(fits, function(f) f@loglik, numeric(1))
  k <- vapply(fits, .sest_loglik_df, numeric(1))
  ll[lik == "none"] <- NA_real_
  aic <- -2 * ll + 2 * k
  bic <- -2 * ll + k * log(ns)
  delta <- aic - stats::ave(aic, lik, FUN = function(a) {
    if (all(is.na(a))) NA_real_ else min(a, na.rm = TRUE)
  })
  data.frame(fit = nm, method = unname(methods), likelihood = unname(lik),
             n = unname(ns), n_events = vapply(fits, function(f) f@n_events,
                                               integer(1), USE.NAMES = FALSE),
             loglik = unname(ll), k = unname(k), aic = unname(aic),
             bic = unname(bic), delta_aic = unname(delta),
             stringsAsFactors = FALSE)
}

#' Stack several event types per subject for a marginal Cox model
#'
#' Turn one row per subject with a time and status for each event type into
#' one row per subject and event type, for the marginal Cox model of Wei, Lin
#' and Weissfeld (1989), `coxph(Surv(time, status) ~ x + strata(etype) +
#' cluster(id))`, whose robust variance accounts for the events of one
#' subject being correlated.
#'
#' @param data A data frame, one row per subject.
#' @param events A named list; each element is a length-2 character vector
#'   naming the time and status columns of one event type.
#' @param id Name of the subject identifier column. `NULL` (default) numbers
#'   the rows and adds `.id`.
#'
#' @returns The stacked data frame: the columns of `data` that are not event
#'   columns, the identifier, `etype` (a factor in the order of `events`),
#'   `time` and `status`; ordered by subject, then event type.
#'
#' @references
#' Wei LJ, Lin DY, Weissfeld L. Regression analysis of multivariate incomplete
#' failure time data by modeling marginal distributions. *Journal of the
#' American Statistical Association* 1989; 84(408): 1065-1073.
#' \doi{10.1080/01621459.1989.10478873}
#'
#' @examples
#' st <- sest_stack(survival::mgus2,
#'                     events = list(pcm = c("ptime", "pstat"),
#'                                   death = c("futime", "death")),
#'                     id = "id")
#' survival::coxph(survival::Surv(time, status) ~ sex + survival::strata(etype),
#'                 data = st, cluster = id)
#' @family model-fitting
#' @export
sest_stack <- function(data, events, id = NULL) {
  if (!is.data.frame(data) || !is.list(events) || is.null(names(events)) ||
      any(!nzchar(names(events))) ||
      any(lengths(events) != 2L) || !all(unlist(events) %in% names(data))) {
    .sest_refuse("bad_argument", "`events` must be a named list of ",
                 "(time, status) column pairs of `data`.")
  }
  if (is.null(id)) {
    id <- ".id"
    data[[id]] <- seq_len(nrow(data))
  } else if (!id %in% names(data) || anyDuplicated(data[[id]])) {
    .sest_refuse("bad_argument", "`id` must name a column of `data` with ",
                 "one row per subject.")
  }
  keep <- setdiff(names(data), unlist(events))
  clash <- intersect(keep, c("etype", "time", "status"))
  if (length(clash)) {
    .sest_refuse("name_clash", "`data` already has columns that the stacked ",
                 "data adds: ", paste(clash, collapse = ", "), ".")
  }
  parts <- lapply(names(events), function(e) {
    data.frame(data[keep], etype = e, time = data[[events[[e]][1L]]],
               status = data[[events[[e]][2L]]], stringsAsFactors = FALSE,
               check.names = FALSE)
  })
  out <- do.call(rbind, parts)
  out$etype <- factor(out$etype, levels = names(events))
  out <- out[order(match(out[[id]], data[[id]]), out$etype), , drop = FALSE]
  rownames(out) <- NULL
  out
}
