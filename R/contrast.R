# -- Arm contrasts of survival and restricted mean ----------------------------

#' Contrast survival and restricted mean survival between arms
#'
#' Estimate, for each arm, the survival probability at `times` and the
#' restricted mean survival time (RMST) to `tau`, and their differences from a
#' reference arm. Model-based fits are standardised over the sample; a
#' Kaplan-Meier fit gives the unadjusted contrast.
#'
#' @details
#' **Standardised (model-based) fits.** For a Cox, parametric, spline or cure
#' fit, every row of `data` is assigned arm \eqn{a}, its survival curve
#' \eqn{\hat S(t \mid x_i, a)} is predicted, and the curves are averaged:
#' \eqn{\hat S_a(t) = n^{-1} \sum_i \hat S(t \mid x_i, a)}. A fit made with
#' `weights` averages with them,
#' \eqn{\hat S_a(t) = \sum_i w_i \hat S(t \mid x_i, a) / \sum_i w_i}, so
#' frequency weights give the contrast of the expanded data and sampling or
#' inverse-probability weights standardise to the population they describe.
#' The RMST of arm
#' \eqn{a} is the area under \eqn{\hat S_a} on \eqn{[0, \tau]}. Under
#' randomisation these are the survival and RMST the sample would have had if
#' everyone had been assigned \eqn{a}; their differences are causal effects of
#' assignment when the model is right. For a cure fit the cured fraction of
#' each arm, \eqn{n^{-1} \sum_i \hat\pi(x_i, a)} (weighted in the same way), is
#' contrasted as well.
#'
#' **Unadjusted (Kaplan-Meier).** For a fit with `method = "km"`, each arm's
#' Kaplan-Meier curve is computed from `data`, with the fit's `weights`, the
#' Greenwood standard error for survival and the standard error of the area for
#' the RMST (Klein and Moeschberger 2003, section 4.5). The fit's right-hand
#' side must be the arm or `1`; a fit that also splits by another variable,
#' a `strata()` term included, is refused.
#'
#' **Intervals.** `"delta"` (Kaplan-Meier only) treats the arms as independent
#' samples and adds the variances. It treats weights as counts, so with
#' non-integer weights it is refused and the default is `"bootstrap"`, the
#' boundary at which [survival::survfit()] moves to a robust variance.
#' `"bootstrap"` resamples rows (with their weights) within arm,
#' or, for a fit made with `id`, whole subjects: within arm when the arm is
#' constant within each subject, across arms otherwise. It
#' refits the model with the same call, and recomputes every quantity: the
#' standard error is the bootstrap standard deviation and the interval is the
#' percentile interval. It is seeded by `seed`, and the caller's random-number
#' state is restored afterwards. A replicate whose refit fails is counted and
#' reported; more than 10 percent failures is a refusal.
#'
#' Stratified Cox fits are refused, and so are fits made with `subset` (fit on
#' the subset rows as `data` instead). A `(start, stop]` response is refused:
#' with a time-varying arm the contrast is not an effect of assignment, and
#' sustained-treatment strategies need g-methods (for example the packages
#' TrialEmulation or lmtp). Horizons beyond the last observed time in any arm
#' are refused.
#'
#' @param fit A [sest_fit] of kind `"cox"`, `"parametric"`, `"spline"`,
#'   `"cure"` or `"nonparametric"` (`method = "km"`).
#' @param data The data frame the fit was made on: the sample to standardise
#'   over, and the source of the Kaplan-Meier curves. Data whose complete rows
#'   differ from the fit's in number or in events are refused.
#' @param arm Name of the arm column in `data` (a factor, character or 0/1
#'   column). For a model-based fit it must be a variable of the model.
#' @param times Numeric landmark times for the survival contrast.
#' @param tau Single horizon for the RMST contrast.
#' @param reference Reference arm level. The default is the first level.
#' @param interval `"bootstrap"`, `"delta"` or `"none"`. The default is
#'   `"delta"` for Kaplan-Meier without non-integer weights and `"bootstrap"`
#'   otherwise.
#' @param n_boot Number of bootstrap replicates.
#' @param seed Integer seed for the bootstrap.
#' @param conf_level Confidence level.
#'
#' @returns A `sest_contrast` list: `arms` (data frame of `estimand`,
#'   `time`, `arm`, `estimate`, `se`, `conf_low`, `conf_high`), `contrasts` (the
#'   same columns plus `reference`, for each arm minus the reference),
#'   `method`, `adjustment` (`"standardised"` or `"unadjusted"`), `interval`,
#'   `n_boot`, `n_boot_failed`, `seed`, `conf_level` and `n`. It has a `print`
#'   method and an [orchestraManifest::as_orchestra_manifest()] method.
#'
#' @references
#' Klein JP, Moeschberger ML. *Survival Analysis: Techniques for Censored and
#' Truncated Data*, 2nd edition. Springer, 2003.
#' \doi{10.1007/b97377}
#'
#' @examples
#' v <- survival::veteran
#' km <- survestimand(survival::Surv(time, status) ~ trt, v, method = "km")
#' sest_contrast(km, v, arm = "trt", times = 180, tau = 365)
#' cx <- survestimand(survival::Surv(time, status) ~ trt + karno, v,
#'                    method = "cox")
#' sest_contrast(cx, v, arm = "trt", times = 180, tau = 365, n_boot = 20L)
#' @family estimands-and-tests
#' @seealso [sest_cr_contrast()] for competing risks, [sest_pseudo()] for
#'   the pseudo-observation estimator.
#' @export
sest_contrast <- function(fit, data, arm, times = NULL, tau = NULL,
                          reference = NULL, interval = NULL, n_boot = 200L,
                          seed = 1L, conf_level = 0.95) {
  kinds <- c("cox", "parametric", "spline", "cure", "nonparametric")
  if (!S7::S7_inherits(fit, sest_fit) || !fit@kind %in% kinds) {
    .sest_refuse("not_supported", "`fit` must be a sest_fit of kind ",
                 paste(kinds, collapse = ", "), ".")
  }
  .sest_check_data(data)
  .sest_check_conf_level(conf_level)
  .sest_check_has_curve(fit)
  if (attr(.sest_response(fit@formula, data), "type") %in%
      c("counting", "mcounting")) {
    .sest_refuse("not_supported", "a (start, stop] response is not ",
                 "supported: with a time-varying arm the contrast is not ",
                 "an effect of assignment.")
  }
  is_km <- identical(fit@kind, "nonparametric")
  data <- .sest_attach_fit_columns(fit, data, parent.frame())
  w <- data$.sest_w
  frac_w <- !is.null(w) && any(w != round(w), na.rm = TRUE)
  interval <- interval %||% if (is_km && !frac_w) "delta" else "bootstrap"
  interval <- .sest_match_arg(interval, c("bootstrap", "delta", "none"),
                              "interval")
  if (identical(interval, "delta") && !is_km) {
    .sest_refuse("not_supported", "the delta interval is available for ",
                 "Kaplan-Meier only; use interval = \"bootstrap\".")
  }
  if (identical(interval, "delta") && frac_w) {
    .sest_refuse("not_supported", "the delta interval treats weights as ",
                 "counts; with non-integer weights use ",
                 "interval = \"bootstrap\".")
  }
  if (identical(fit@kind, "cox") &&
      length(attr(stats::terms(fit@fit), "specials")$strata) > 0L) {
    .sest_refuse("not_supported", "stratified Cox fits are not supported.")
  }
  prep <- .sest_arm_prep(fit@formula, data, arm, reference, times, tau,
                         need_in_model = !is_km)
  data <- prep$data
  lv <- prep$levels
  .sest_check_same_data(fit, data)
  if (is_km) .sest_check_km_rhs(fit@formula, arm)
  cure <- identical(fit@kind, "cure")

  point_fun <- function(f, d) {
    if (is_km) {
      .sest_km_values(d, f@formula, arm, lv, times, tau)
    } else {
      .sest_std_values(f, d, arm, lv, times, tau, cure)
    }
  }
  pt <- point_fun(fit, data)
  arms <- pt[, c("estimand", "time", "arm", "estimate")]
  arms$se <- if (is_km) pt$se else NA_real_
  res <- .sest_finish_contrast(arms, lv, interval, conf_level,
    boot = if (identical(interval, "bootstrap")) {
      .sest_bootstrap(data, arm, n_boot, seed, function(d) {
        f <- if (is_km) fit else .sest_refit(fit, d)
        point_fun(f, d)$estimate
      })
    })
  res$method <- fit@method
  res$adjustment <- if (is_km) "unadjusted" else "standardised"
  res$seed <- if (identical(interval, "bootstrap")) as.integer(seed) else NA_integer_
  res$n <- nrow(data)
  res
}

# Validate the arm, horizons and missing rows; return the complete-case data
# and the arm levels with the reference first.
.sest_arm_prep <- function(formula, data, arm, reference, times, tau,
                           need_in_model = TRUE, cause = NULL) {
  if (!is.data.frame(data)) {
    .sest_refuse("bad_argument", "`data` must be a data frame.")
  }
  if (!is.character(arm) || length(arm) != 1L || !arm %in% names(data)) {
    .sest_refuse("bad_argument", "`arm` must name one column of `data`.")
  }
  if (need_in_model && !arm %in% all.vars(formula[[3L]])) {
    .sest_refuse("arm_not_in_model", "the arm `", arm,
                 "` is not a variable of the model; a standardised contrast ",
                 "needs the model to depend on it.")
  }
  if (is.null(times) && is.null(tau)) {
    .sest_refuse("bad_argument", "give `times`, `tau` or both.")
  }
  if (!is.null(times) && (!is.numeric(times) || any(!is.finite(times)) ||
                          any(times <= 0))) {
    .sest_refuse("bad_argument", "`times` must be positive finite times.")
  }
  if (!is.null(tau)) .sest_check_time(tau, "tau")
  data <- data[stats::complete.cases(data[, unique(c(all.vars(formula), arm)),
                                          drop = FALSE]), , drop = FALSE]
  a <- data[[arm]]
  lv <- if (is.factor(a)) levels(droplevels(a)) else sort(unique(a))
  if (length(lv) < 2L) {
    .sest_refuse("one_group", "the arm has fewer than two levels in `data`.")
  }
  reference <- .sest_arm_level(reference %||% lv[1L], lv)
  lv <- c(reference, setdiff(lv, reference))
  # Horizon within the follow-up of every arm.
  y <- .sest_response(formula, data)
  tt <- unclass(y)[, if (ncol(unclass(y)) >= 3L) 2L else 1L]
  horizon <- max(c(times, tau))
  last <- min(vapply(lv, function(l) max(tt[data[[arm]] == l]), numeric(1)))
  if (horizon > last) {
    .sest_refuse("horizon_beyond_data", sprintf(paste0(
      "the horizon %g is past the last observed time (%g) in at least one ",
      "arm."), horizon, last))
  }
  list(data = data, levels = lv)
}

# The complete rows of `data` are the rows the fit was made on: the same
# number of rows and of events. Standardisation averages over these rows and
# the bootstrap refits on them.
.sest_check_same_data <- function(fit, data) {
  counts <- .sest_counts(fit@formula, data)
  if (!identical(counts$n, fit@n) ||
      (!is.na(fit@n_events) && !identical(counts$n_events, fit@n_events))) {
    .sest_refuse("different_data", sprintf(paste0(
      "`data` has %d complete rows with %d events; the fit was made on %d ",
      "rows with %d events. Pass the data frame the fit was made on."),
      counts$n, counts$n_events, fit@n, fit@n_events))
  }
  invisible(TRUE)
}

# The level of the arm `reference` names, in the arm's own type, so a numeric
# arm takes `2` or `"2"`.
.sest_arm_level <- function(reference, lv) {
  i <- if (length(reference) == 1L) {
    match(as.character(reference), as.character(lv))
  } else {
    NA_integer_
  }
  if (is.na(i)) {
    .sest_refuse("bad_argument", "`reference` must be one level of the arm: ",
                 paste(lv, collapse = ", "), ".")
  }
  lv[i]
}

# An unadjusted (Kaplan-Meier or Aalen-Johansen) contrast compares the arms
# pooled over everything else, so a formula that also splits by another
# variable (a strata() term included) is refused.
.sest_check_km_rhs <- function(formula, arm, what = "Kaplan-Meier contrast") {
  other <- setdiff(all.vars(formula[[3L]]), arm)
  if (length(other) > 0L) {
    .sest_refuse("not_supported", "the ", what, " pools over ",
                 "every variable but the arm, so `",
                 paste(other, collapse = "`, `"), "` would be ignored; ",
                 "use `~ ", arm, "`.")
  }
  invisible(TRUE)
}

# The Surv() response of `formula` evaluated on `data`.
.sest_response <- function(formula, data) {
  y <- .sest_backend(eval(formula[[2L]], data, environment(formula)),
                     "the response")
  if (!inherits(y, "Surv")) {
    .sest_refuse("bad_response", "the response must be a survival::Surv() object.")
  }
  .sest_check_surv_times(y)
  y
}

# Kaplan-Meier survival at `times` and RMST to `tau`, with Greenwood and
# area standard errors, for one arm. With case weights `w`, the numbers at
# risk and the event counts are weighted sums, as in survival::survfit().
.sest_km_one <- function(time, status, times, tau,
                         w = rep(1, length(time))) {
  ev <- status == 1L
  tj <- sort(unique(time[ev]))
  o <- order(time)
  at_risk <- rev(cumsum(rev(w[o])))
  n_j <- at_risk[findInterval(tj, time[o], left.open = TRUE) + 1L]
  d_j <- as.vector(rowsum(w[ev], time[ev]))
  s <- cumprod(1 - d_j / n_j)
  gw <- cumsum(ifelse(n_j > d_j, d_j / (n_j * (n_j - d_j)), 0))
  s_at <- function(t) c(1, s)[findInterval(t, tj) + 1L]
  out <- list()
  if (!is.null(times)) {
    st <- s_at(times)
    out$survival <- data.frame(time = times, estimate = st,
                               se = st * sqrt(c(0, gw)[findInterval(times, tj) + 1L]))
  }
  if (!is.null(tau)) {
    k <- tj <= tau
    knots <- c(0, tj[k], tau)
    area <- diff(knots) * c(1, s[k])
    # A_j: area under S from t_j to tau.
    a_j <- rev(cumsum(rev(area)))[-1L]
    term <- ifelse(n_j[k] > d_j[k] & a_j > 0,
                   a_j^2 * d_j[k] / (n_j[k] * (n_j[k] - d_j[k])), 0)
    out$rmst <- data.frame(time = tau, estimate = sum(area), se = sqrt(sum(term)))
  }
  out
}

.sest_km_values <- function(data, formula, arm, lv, times, tau) {
  y <- .sest_response(formula, data)
  if (!inherits(y, "Surv") || !identical(attr(y, "type"), "right")) {
    .sest_refuse("bad_response", "the Kaplan-Meier contrast needs a ",
                 "right-censored Surv(time, status) response.")
  }
  time <- y[, 1L]
  status <- y[, 2L]
  w <- data$.sest_w %||% rep(1, nrow(data))
  rows <- lapply(lv, function(l) {
    i <- data[[arm]] == l
    r <- .sest_km_one(time[i], status[i], times, tau, w[i])
    rbind(
      if (!is.null(r$survival)) cbind(estimand = "survival", r$survival),
      if (!is.null(r$rmst)) cbind(estimand = "rmst", r$rmst))
  })
  out <- do.call(rbind, Map(function(r, l) cbind(r, arm = as.character(l)),
                            rows, lv))
  out$estimand <- as.character(out$estimand)
  out[, c("estimand", "time", "arm", "estimate", "se")]
}

# Standardised survival, RMST (and cured fraction) per arm from a model fit.
.sest_std_values <- function(fit, data, arm, lv, times, tau, cure) {
  rows <- lapply(lv, function(l) {
    d <- data
    d[[arm]] <- if (is.factor(data[[arm]])) {
      factor(rep(as.character(l), nrow(d)), levels = levels(data[[arm]]))
    } else {
      rep(l, nrow(d))
    }
    out <- .sest_std_one(fit, d, times, tau, cure)
    out$arm <- as.character(l)
    out
  })
  out <- do.call(rbind, rows)
  out$estimand <- as.character(out$estimand)
  out
}

# Survival at `times`, RMST to `tau` (and the cured fraction) of a model fit,
# averaged over the rows of `d`, with the fit's weights when it has them.
.sest_std_one <- function(fit, d, times, tau, cure = FALSE) {
  out <- NULL
  w <- d$.sest_w
  # Average over rows: the columns of `m` (curves), or the elements of `x`.
  avg_cols <- function(m) {
    if (is.null(w)) rowMeans(m) else drop(m %*% w) / sum(w)
  }
  avg <- function(x) if (is.null(w)) mean(x) else sum(x * w) / sum(w)
  if (inherits(fit@fit, "coxph")) {
    sf <- survival::survfit(fit@fit, newdata = d)
    sbar <- avg_cols(matrix(sf$surv, nrow = length(sf$time)))
    if (!is.null(times)) {
      out <- rbind(out, data.frame(
        estimand = "survival", time = times,
        estimate = c(1, sbar)[findInterval(times, sf$time) + 1L]))
    }
    if (!is.null(tau)) {
      k <- sf$time <= tau
      out <- rbind(out, data.frame(
        estimand = "rmst", time = tau,
        estimate = sum(diff(c(0, sf$time[k], tau)) * c(1, sbar[k]))))
    }
    return(out)
  }
  # A covariate-free flexsurv fit has one curve; it takes no newdata.
  if (length(attr(stats::terms(fit@formula), "term.labels")) == 0L) {
    d <- NULL
    w <- NULL
  }
  if (!is.null(times)) {
    s <- summary(fit@fit, newdata = d, t = times, type = "survival", ci = FALSE)
    st <- avg_cols(matrix(vapply(s, function(z) z$est, numeric(length(times))),
                          nrow = length(times)))
    out <- rbind(out, data.frame(estimand = "survival", time = times,
                                 estimate = st))
  }
  if (!is.null(tau)) {
    r <- summary(fit@fit, newdata = d, t = tau, type = "rmst", ci = FALSE)
    out <- rbind(out, data.frame(estimand = "rmst", time = tau,
                                 estimate = avg(vapply(r, function(z) z$est,
                                                       numeric(1)))))
  }
  if (cure) {
    if (!identical(fit@fit$dlist$location, "theta")) {
      .sest_refuse("not_supported", "the cure fit's location parameter ",
                   "is not the cured fraction `theta`.")
    }
    th <- stats::predict(fit@fit, newdata = d, type = "link")[[".pred_link"]]
    out <- rbind(out, data.frame(estimand = "cured_fraction", time = Inf,
                                 estimate = avg(th)))
  }
  out
}

# The fit's weights and id as `.sest_w` and `.sest_id` columns of `data`,
# read from the fit's call in `data` and then where the fit was made (the
# formula's environment), so they follow the rows through the bootstrap. A fit
# made with `subset` is refused: its rows cannot be recovered from `data`.
.sest_attach_fit_columns <- function(fit, data, env) {
  cl <- fit@call
  env <- environment(fit@formula) %||% env
  if (!is.null(cl$subset)) {
    .sest_refuse("not_supported", "the fit was made with `subset`; fit on ",
                 "the subset rows as `data` and pass the same rows here.")
  }
  for (nm in c("weights", "id")) {
    if (is.null(cl[[nm]])) next
    v <- eval(cl[[nm]], data, env)
    if (length(v) != nrow(data)) {
      .sest_refuse("bad_argument", sprintf(paste0(
        "the fit's `%s` give %d values; `data` has %d rows."),
        nm, length(v), nrow(data)))
    }
    data[[if (nm == "weights") ".sest_w" else ".sest_id"]] <- v
  }
  data
}

# Refit a survestimand model on new data with the original call's extra
# arguments.
# Weights come from the `.sest_w` column, so a resampled row keeps its own.
.sest_refit <- function(fit, data) {
  cl <- as.list(fit@call)[-1L]
  drop <- c("formula", "data", "method", "check_power", "warn_underpowered",
            "on_underpowered", "weights", "id", "subset")
  nm <- names(cl) %||% rep("", length(cl))
  extra <- cl[nzchar(nm) & !nm %in% drop]
  env <- environment(fit@formula) %||% globalenv()
  extra <- lapply(extra, eval, envir = env)
  if (".sest_w" %in% names(data)) {
    extra$weights <- as.name(".sest_w")
  }
  do.call(survestimand, c(list(formula = fit@formula, data = data,
                               method = fit@method,
                               check_power = FALSE), extra))
}

# Seeded bootstrap within arm. `stat` maps a data frame to a numeric vector.
# Returns the replicate matrix (rows = replicates) and the failure count.
.sest_bootstrap <- function(data, arm, n_boot, seed, stat) {
  if (!is.numeric(n_boot) || length(n_boot) != 1L || n_boot < 2L) {
    .sest_refuse("bad_argument", "`n_boot` must be at least 2.")
  }
  if (!is.numeric(seed) || length(seed) != 1L || is.na(seed)) {
    .sest_refuse("bad_argument", "`seed` must be a single integer.")
  }
  # The units resampled are rows, or the subjects of `.sest_id` (each a set
  # of rows), drawn within arm unless an arm varies within a subject.
  arm_chr <- as.character(data[[arm]])
  units <- NULL
  strata <- arm_chr
  if (".sest_id" %in% names(data)) {
    units <- split(seq_len(nrow(data)), data$.sest_id, drop = TRUE)
    unit_arms <- lapply(units, function(r) unique(arm_chr[r]))
    strata <- if (all(lengths(unit_arms) == 1L)) {
      unlist(unit_arms, use.names = FALSE)
    } else {
      rep("all", length(units))
    }
  }
  .sest_with_seed(seed, {
    idx_by_arm <- split(seq_along(strata), strata)
    reps <- lapply(seq_len(n_boot), function(b) {
      i <- unlist(lapply(idx_by_arm, function(ix) ix[sample.int(length(ix),
                                                                 replace = TRUE)]),
                  use.names = FALSE)
      if (!is.null(units)) i <- unlist(units[i], use.names = FALSE)
      tryCatch(stat(data[i, , drop = FALSE]), error = function(e) e)
    })
  })
  failed <- vapply(reps, inherits, logical(1), what = "error")
  if (mean(failed) > 0.1) {
    .sest_refuse("bootstrap_failed", sprintf(
      "%d of %d bootstrap refits failed; first error: %s", sum(failed), n_boot,
      conditionMessage(reps[[which(failed)[1L]]])))
  }
  if (any(failed)) {
    warning(sprintf("%d of %d bootstrap refits failed and were dropped; first ",
                    sum(failed), n_boot),
            sprintf("error: %s", conditionMessage(reps[[which(failed)[1L]]])),
            call. = FALSE)
  }
  list(mat = do.call(rbind, reps[!failed]), n_failed = sum(failed),
       n_boot = as.integer(n_boot))
}

# Evaluate `code` after set.seed(seed), restoring the caller's RNG state.
.sest_with_seed <- function(seed, code) {
  genv <- globalenv()
  had <- exists(".Random.seed", envir = genv, inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = genv, inherits = FALSE)
  on.exit(if (had) assign(".Random.seed", old, envir = genv) else
    rm(".Random.seed", envir = genv))
  set.seed(seed)
  code
}

# Arms and contrasts tables with intervals; the columns of `boot$mat` follow
# the rows of `arms`.
.sest_finish_contrast <- function(arms, lv, interval, conf_level, boot = NULL) {
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  alpha <- (1 - conf_level) / 2
  key <- paste(arms$estimand, arms$time)
  ref <- arms$arm == as.character(lv[1L])
  ci <- which(!ref)
  ri <- match(key[ci], key[ref])
  ri <- which(ref)[ri]
  con <- data.frame(estimand = arms$estimand[ci], time = arms$time[ci],
                    arm = arms$arm[ci], reference = as.character(lv[1L]),
                    estimate = arms$estimate[ci] - arms$estimate[ri],
                    stringsAsFactors = FALSE)
  if (identical(interval, "bootstrap")) {
    m <- boot$mat
    dm <- m[, ci, drop = FALSE] - m[, ri, drop = FALSE]
    q <- function(mm) apply(mm, 2L, stats::quantile, probs = c(alpha, 1 - alpha),
                            names = FALSE)
    arms$se <- apply(m, 2L, stats::sd)
    qa <- q(m)
    arms$conf_low <- qa[1L, ]
    arms$conf_high <- qa[2L, ]
    con$se <- apply(dm, 2L, stats::sd)
    qd <- q(dm)
    con$conf_low <- qd[1L, ]
    con$conf_high <- qd[2L, ]
  } else if (identical(interval, "delta")) {
    con$se <- sqrt(arms$se[ci]^2 + arms$se[ri]^2)
    arms$conf_low <- arms$estimate - z * arms$se
    arms$conf_high <- arms$estimate + z * arms$se
    con$conf_low <- con$estimate - z * con$se
    con$conf_high <- con$estimate + z * con$se
  } else {
    arms$se <- NA_real_
    arms$conf_low <- arms$conf_high <- NA_real_
    con$se <- con$conf_low <- con$conf_high <- NA_real_
  }
  arms <- arms[, c("estimand", "time", "arm", "estimate", "se", "conf_low",
                   "conf_high")]
  con <- con[, c("estimand", "time", "arm", "reference", "estimate", "se",
                 "conf_low", "conf_high")]
  rownames(arms) <- rownames(con) <- NULL
  structure(list(arms = arms, contrasts = con, interval = interval,
                 n_boot = if (is.null(boot)) NA_integer_ else boot$n_boot,
                 n_boot_failed = if (is.null(boot)) NA_integer_ else boot$n_failed,
                 conf_level = conf_level),
            class = "sest_contrast")
}

#' @export
print.sest_contrast <- function(x, ...) {
  cat(sprintf("<sest_contrast> %s, %s; interval: %s%s\n", x$method,
              x$adjustment, x$interval,
              if (identical(x$interval, "bootstrap"))
                sprintf(" (%d replicates, seed %d)", x$n_boot, x$seed) else ""))
  if (!is.null(x$cause)) cat(sprintf("  cause: %s\n", x$cause))
  cat("  by arm:\n")
  print(x$arms, row.names = FALSE, digits = 4L)
  cat("\n  contrasts against the reference arm:\n")
  print(x$contrasts, row.names = FALSE, digits = 4L)
  invisible(x)
}
