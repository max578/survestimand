# -- Competing-risk arm contrasts -----------------------------------------------

#' Contrast cumulative incidence and time lost to a cause between arms
#'
#' For one cause of a competing-risks outcome, estimate in each arm the
#' cumulative incidence at `times` and the time lost to that cause up to `tau`,
#' and their differences from a reference arm.
#'
#' @details
#' The cumulative incidence of cause \eqn{k} is
#' \eqn{F_k(t) = \int_0^t S(u-)\, dA_k(u)}, where \eqn{S} is the probability of
#' being free of every cause and \eqn{A_k} the cause-specific cumulative hazard.
#' The time lost to cause \eqn{k} up to \eqn{\tau} is
#' \eqn{\int_0^\tau F_k(t)\, dt} (Andersen 2013): the expected time, within the
#' first \eqn{\tau}, spent after an event of cause \eqn{k}.
#'
#' **`method = "aalen_johansen"`** (unadjusted) computes the Aalen-Johansen
#' estimator in each arm. Standard errors are the infinitesimal-jackknife
#' errors that `survival::survfit()` reports for its multi-state fit (for the
#' time lost, the standard error of the restricted mean time in the state);
#' `interval = "delta"` combines them as for independent arms, so the label
#' names the normal interval, not the delta method.
#'
#' **`method = "cause_specific_cox"`** (standardised) fits one Cox model per
#' cause on the right-hand side of `formula`, predicts every row's cumulative
#' incidence with arm set to \eqn{a} (as the product-integral
#' \eqn{S(t) = \prod (1 - \sum_k dA_k)}), and averages over the sample.
#' Intervals come from the seeded bootstrap of [sest_contrast()].
#'
#' @param formula `survival::Surv(time, event) ~ arm + covariates`, with
#'   `event` a factor whose first level is censoring. For the Aalen-Johansen
#'   method the right-hand side is the arm alone; other variables are
#'   refused.
#' @param data A data frame.
#' @param arm Name of the arm column.
#' @param cause The level of `event` to contrast.
#' @param times Numeric times for the cumulative-incidence contrast.
#' @param tau Single horizon for the time lost.
#' @param method `"aalen_johansen"` or `"cause_specific_cox"`.
#' @param reference Reference arm level (default: the first level).
#' @param interval `"delta"` (Aalen-Johansen only), `"bootstrap"` or
#'   `"none"`. The default is `"delta"` for Aalen-Johansen and `"bootstrap"`
#'   for the Cox method.
#' @param n_boot,seed,conf_level As for [sest_contrast()].
#' @param ... Passed to `survival::coxph()` (for example `ties`). `weights`,
#'   `id` and `subset` are refused.
#'
#' @returns A `sest_contrast` list as from [sest_contrast()], with
#'   estimands `"cif"` and `"time_lost"` and an extra element `cause`.
#'
#' @references
#' Andersen PK. Decomposition of number of life years lost according to causes
#' of death. *Statistics in Medicine* 2013; 32(30): 5278-5285.
#' \doi{10.1002/sim.5903}
#'
#' @examples
#' mg <- survival::mgus2
#' mg$etime <- with(mg, ifelse(pstat == 1, ptime, futime))
#' mg$event <- factor(ifelse(mg$pstat == 1, "pcm",
#'                           ifelse(mg$death == 1, "death", "censor")),
#'                    levels = c("censor", "pcm", "death"))
#' sest_cr_contrast(survival::Surv(etime, event) ~ sex, mg, arm = "sex",
#'                     cause = "pcm", times = 120, tau = 240)
#' @family estimands-and-tests
#' @seealso [sest_contrast()], [sest_cuminc()].
#' @export
sest_cr_contrast <- function(formula, data, arm, cause, times = NULL,
                             tau = NULL,
                             method = c("aalen_johansen", "cause_specific_cox"),
                             reference = NULL, interval = NULL,
                             n_boot = 200L, seed = 1L, conf_level = 0.95,
                             ...) {
  method <- .sest_match_arg(method, c("aalen_johansen", "cause_specific_cox"),
                            "method")
  .sest_check_formula(formula)
  .sest_check_conf_level(conf_level)
  row_args <- intersect(...names(), c("weights", "id", "subset"))
  if (length(row_args) > 0L) {
    .sest_refuse("not_supported", "`", row_args[1L], "` is not supported ",
                 "here: each bootstrap sample resamples rows, and an ",
                 "argument indexed by row would not follow them.")
  }
  is_aj <- identical(method, "aalen_johansen")
  interval <- interval %||% if (is_aj) "delta" else "bootstrap"
  interval <- .sest_match_arg(interval, c("bootstrap", "delta", "none"),
                              "interval")
  if (identical(interval, "delta") && !is_aj) {
    .sest_refuse("not_supported", "the delta interval is available for ",
                 "the Aalen-Johansen method only.")
  }
  if (is_aj) .sest_check_km_rhs(formula, arm, "Aalen-Johansen contrast")
  prep <- .sest_arm_prep(formula, data, arm, reference, times, tau,
                         need_in_model = !is_aj)
  data <- prep$data
  lv <- prep$levels
  y <- .sest_response(formula, data)
  states <- attr(y, "states")
  if (is.null(states) || !identical(attr(y, "type"), "mright")) {
    .sest_refuse("bad_response", "the response must be a multi-state ",
                 "`Surv(time, event)` with `event` a factor whose first ",
                 "level is censoring.")
  }
  if (!is.character(cause) || length(cause) != 1L || !cause %in% states) {
    .sest_refuse("bad_argument", "`cause` must be one level of the event: ",
                 paste(states, collapse = ", "), ".")
  }
  dots <- list(...)

  point_fun <- function(d) {
    if (is_aj) {
      .sest_aj_values(d, formula, arm, lv, cause, times, tau)
    } else {
      .sest_cs_values(d, formula, arm, lv, cause, times, tau, dots)
    }
  }
  pt <- point_fun(data)
  arms <- pt[, c("estimand", "time", "arm", "estimate")]
  arms$se <- if (is_aj) pt$se else NA_real_
  res <- .sest_finish_contrast(arms, lv, interval, conf_level,
    boot = if (identical(interval, "bootstrap")) {
      .sest_bootstrap(data, arm, n_boot, seed,
                      function(d) point_fun(d)$estimate)
    })
  res$method <- method
  res$adjustment <- if (is_aj) "unadjusted" else "standardised"
  res$cause <- cause
  res$seed <- if (identical(interval, "bootstrap")) as.integer(seed) else NA_integer_
  res$n <- nrow(data)
  res
}

# Event times, at-risk counts, and event counts by state for one sample.
.sest_cr_counts <- function(time, status, n_states) {
  tj <- sort(unique(time[status > 0L]))
  n_j <- length(time) - findInterval(tj, sort(time), left.open = TRUE)
  d_kj <- vapply(seq_len(n_states), function(k) {
    tabulate(match(time[status == k], tj), nbins = length(tj))
  }, numeric(length(tj)))
  list(tj = tj, n_j = n_j, d_kj = matrix(d_kj, nrow = length(tj)))
}

# Area under a right-continuous step function (values `v` from knots `tk`,
# zero before the first knot) on [0, tau].
.sest_step_area <- function(tk, v, tau) {
  k <- tk <= tau
  sum(diff(c(tk[k], tau)) * v[k])
}

# Aalen-Johansen cumulative incidence and time lost per arm, with IJ errors.
.sest_aj_values <- function(data, formula, arm, lv, cause, times, tau) {
  y <- .sest_response(formula, data)
  states <- attr(y, "states")
  kc <- match(cause, states)
  time <- y[, 1L]
  status <- as.integer(y[, 2L])
  rows <- lapply(lv, function(l) {
    i <- data[[arm]] == l
    cc <- .sest_cr_counts(time[i], status[i], length(states))
    surv_after <- cumprod(1 - rowSums(cc$d_kj) / cc$n_j)
    s_before <- c(1, utils::head(surv_after, -1L))
    cif <- cumsum(s_before * cc$d_kj[, kc] / cc$n_j)
    cif_at <- function(t) c(0, cif)[findInterval(t, cc$tj) + 1L]
    # Infinitesimal-jackknife errors from survival's multi-state survfit.
    sf <- survival::survfit(survival::Surv(time[i], factor(
      status[i], levels = 0:length(states), labels = c("cens", states))) ~ 1)
    out <- NULL
    if (!is.null(times)) {
      ss <- summary(sf, times = times, extend = TRUE)
      se <- matrix(ss$std.err, nrow = length(times))[, match(cause, sf$states)]
      out <- rbind(out, data.frame(estimand = "cif", time = times,
                                   estimate = cif_at(times), se = se))
    }
    if (!is.null(tau)) {
      tab <- summary(sf, rmean = tau)$table
      out <- rbind(out, data.frame(
        estimand = "time_lost", time = tau,
        estimate = .sest_step_area(cc$tj, cif, tau),
        se = unname(tab[match(cause, sf$states), "se(rmean)"])))
    }
    out$arm <- as.character(l)
    out
  })
  out <- do.call(rbind, rows)
  out[, c("estimand", "time", "arm", "estimate", "se")]
}

# Standardised cumulative incidence and time lost from cause-specific Cox fits.
.sest_cs_values <- function(data, formula, arm, lv, cause, times, tau, dots) {
  y <- .sest_response(formula, data)
  states <- attr(y, "states")
  time <- y[, 1L]
  status <- as.integer(y[, 2L])
  rhs <- paste(deparse(formula[[3L]], width.cutoff = 500L), collapse = " ")
  fits <- lapply(seq_along(states), function(k) {
    d <- data
    d$.sk_time <- time
    d$.sk_event <- as.integer(status == k)
    f <- stats::as.formula(paste("survival::Surv(.sk_time, .sk_event) ~", rhs),
                           env = environment(formula))
    do.call(survival::coxph, c(list(formula = f, data = d, model = TRUE), dots))
  })
  kc <- match(cause, states)
  rows <- lapply(lv, function(l) {
    d <- data
    d[[arm]] <- if (is.factor(data[[arm]])) {
      factor(rep(as.character(l), nrow(d)), levels = levels(data[[arm]]))
    } else {
      rep(l, nrow(d))
    }
    d$.sk_time <- time
    d$.sk_event <- 0L
    # Cumulative hazards on a common time grid, times x rows, per cause.
    sfs <- lapply(fits, function(f) survival::survfit(f, newdata = d))
    tg <- sfs[[1L]]$time
    dh <- lapply(sfs, function(s) {
      h <- matrix(s$cumhaz, nrow = length(tg))
      rbind(h[1L, , drop = FALSE], diff(h))
    })
    dh_all <- Reduce(`+`, dh)
    s_after <- apply(1 - dh_all, 2L, cumprod)
    s_after <- matrix(s_after, nrow = length(tg))
    s_before <- rbind(1, s_after[-length(tg), , drop = FALSE])
    cif <- apply(s_before * dh[[kc]], 2L, cumsum)
    cif_bar <- rowMeans(matrix(cif, nrow = length(tg)))
    out <- NULL
    if (!is.null(times)) {
      out <- rbind(out, data.frame(estimand = "cif", time = times,
                                   estimate = c(0, cif_bar)[findInterval(times, tg) + 1L]))
    }
    if (!is.null(tau)) {
      out <- rbind(out, data.frame(estimand = "time_lost", time = tau,
                                   estimate = .sest_step_area(tg, cif_bar, tau)))
    }
    out$arm <- as.character(l)
    out
  })
  do.call(rbind, rows)
}
