# -- Piecewise-exponential splitting and draws of hazards ------------------------

#' Split follow-up into intervals for a piecewise-exponential Poisson fit
#'
#' Cut each subject's follow-up at `cuts` and return one row per subject and
#' interval entered, with the exposure (time at risk in the interval) and the
#' event indicator. A Poisson model for `event` with offset `log_exposure` and
#' one rate per `interval` is then the piecewise-exponential survival model.
#'
#' @details
#' Intervals are \eqn{(c_{k-1}, c_k]} with \eqn{c_0 = 0} and a last interval
#' \eqn{(c_K, \infty)}. A subject with time \eqn{T} and status \eqn{\delta}
#' enters every interval with \eqn{c_{k-1} < T}; its exposure there is
#' \eqn{\min(T, c_k) - c_{k-1}}, and the event is counted in the interval that
#' contains \eqn{T} when \eqn{\delta = 1}.
#'
#' @param formula `survival::Surv(time, status) ~ covariates`, right-censored.
#'   Use `Surv(time, event == "cause")` for one cause of a competing-risks
#'   outcome.
#' @param data A data frame.
#' @param cuts Increasing positive interior cut points.
#'
#' @returns A data frame with the covariate columns of the right-hand side and
#'   `.id` (row of `data`), `interval` (a factor labelled `"(a,b]"`), `start`,
#'   `stop`, `exposure`, `log_exposure` and `event`.
#'
#' @examples
#' sp <- survkit_split(survival::Surv(time, status) ~ trt + karno,
#'                     survival::veteran, cuts = c(30, 90, 180))
#' head(sp)
#' stats::glm(event ~ 0 + interval + trt + karno + offset(log_exposure),
#'            family = stats::poisson(), data = sp)
#' @family piecewise-exponential
#' @seealso [survkit_from_hazard_draws()].
#' @export
survkit_split <- function(formula, data, cuts) {
  if (!is.numeric(cuts) || any(!is.finite(cuts)) || any(cuts <= 0) ||
      is.unsorted(cuts, strictly = TRUE)) {
    .survkit_refuse("bad_argument", "`cuts` must be increasing positive times.")
  }
  rhs_vars <- all.vars(formula[[3L]])
  data <- data[stats::complete.cases(data[, all.vars(formula), drop = FALSE]), ,
               drop = FALSE]
  y <- .survkit_response(formula, data)
  if (!identical(attr(y, "type"), "right") || !is.null(attr(y, "states"))) {
    .survkit_refuse("bad_response", "the response must be a right-censored ",
                    "Surv(time, status).")
  }
  time <- y[, 1L]
  status <- y[, 2L]
  edges <- c(0, cuts, Inf)
  k <- length(edges) - 1L
  labels <- sprintf("(%s,%s]", format(edges[-length(edges)], trim = TRUE),
                    format(edges[-1L], trim = TRUE))
  n_int <- findInterval(time, edges, left.open = TRUE)   # interval holding T
  id <- rep(seq_along(time), n_int)
  j <- sequence(n_int)
  start <- edges[j]
  stop <- pmin(time[id], edges[j + 1L])
  out <- data.frame(.id = id, data[id, rhs_vars, drop = FALSE],
                    interval = factor(labels[j], levels = labels),
                    start = start, stop = stop, exposure = stop - start,
                    log_exposure = log(stop - start),
                    event = as.integer(status[id] == 1 & j == n_int[id]),
                    check.names = FALSE)
  rownames(out) <- NULL
  out
}

#' Standardised survival quantities from draws of piecewise-exponential hazards
#'
#' Turn draws of interval log-hazards and covariate effects (for example,
#' posterior draws from a Poisson fit to [survkit_split()] output) into draws of
#' each arm's standardised survival at `times` and RMST to `tau`, and of their
#' differences. Given a second set of draws for a competing cause, it returns
#' the cumulative incidence of the first cause at `times` and the time lost to
#' it up to `tau` instead.
#'
#' @details
#' For draw \eqn{b}, row \eqn{i} assigned arm \eqn{a}, and interval \eqn{k},
#' the hazard is \eqn{h_{ik} = \exp(\alpha_{bk} + x_i(a)^\top\beta_b)}.
#' Survival is \eqn{\exp(-H(t))} with \eqn{H} piecewise linear, and the RMST
#' and time lost are integrated in closed form within each interval. Every
#' quantity is averaged over the rows of `data` (standardisation), so each
#' draw gives one value per arm; the summary is the draw mean, the draw
#' standard deviation, and the equal-tailed interval.
#'
#' With `draws_competing`, the cause-1 cumulative incidence over an interval
#' starting at \eqn{s} is
#' \eqn{F(s) + S(s)\, h_1/h\, (1 - e^{-h u})}, with \eqn{h = h_1 + h_2}, and
#' the time lost integrates it. Rows of the two draw sets are paired.
#'
#' @param draws A matrix or data frame of draws, one row per draw.
#' @param cuts The interior cut points used to split the data.
#' @param formula A one-sided formula, e.g. `~ arm + age`, for the covariate
#'   design. Its model-matrix columns (without the intercept) must be columns
#'   of `draws`.
#' @param data The sample to standardise over.
#' @param arm Name of the arm column in `data`.
#' @param times Numeric times for survival or cumulative incidence.
#' @param tau Horizon for the RMST or the time lost.
#' @param baseline Names of the interval log-hazard columns in `draws`, in
#'   interval order. The default takes the columns whose names start with
#'   `"interval"`.
#' @param draws_competing Optional draws for the competing cause, with the same
#'   columns.
#' @param reference Reference arm level (default: the first level).
#' @param conf_level Probability of the equal-tailed interval.
#'
#' @returns A `survkit_contrast` (see [survkit_contrast()]) with
#'   `interval = "posterior"`, plus `draws_arms` and `draws_contrasts`
#'   (matrices, one row per draw, one column per row of `arms` and
#'   `contrasts`).
#'
#' @examples
#' v <- survival::veteran
#' sp <- survkit_split(survival::Surv(time, status) ~ trt + karno, v,
#'                     cuts = c(30, 90, 180))
#' g <- stats::glm(event ~ 0 + interval + trt + karno + offset(log_exposure),
#'                 family = stats::poisson(), data = sp)
#' # Draws from the large-sample normal approximation stand in for a posterior.
#' set.seed(1)
#' dr <- matrix(stats::rnorm(200 * length(stats::coef(g))), 200) %*%
#'   chol(stats::vcov(g))
#' dr <- sweep(dr, 2, stats::coef(g), `+`)
#' colnames(dr) <- names(stats::coef(g))
#' survkit_from_hazard_draws(dr, cuts = c(30, 90, 180), ~ trt + karno, v,
#'                           arm = "trt", times = 180, tau = 365)
#' @family piecewise-exponential
#' @seealso [survkit_split()].
#' @export
survkit_from_hazard_draws <- function(draws, cuts, formula, data, arm,
                                      times = NULL, tau = NULL, baseline = NULL,
                                      draws_competing = NULL, reference = NULL,
                                      conf_level = 0.95) {
  draws <- as.matrix(draws)
  if (!is.numeric(draws) || is.null(colnames(draws)) || nrow(draws) < 2L) {
    .survkit_refuse("bad_argument", "`draws` must be a named numeric matrix ",
                    "with at least two rows.")
  }
  if (is.null(times) && is.null(tau)) {
    .survkit_refuse("bad_argument", "give `times`, `tau` or both.")
  }
  if (!is.null(times) && (any(!is.finite(times)) || any(times <= 0))) {
    .survkit_refuse("bad_argument", "`times` must be positive finite times.")
  }
  if (!is.null(tau)) .survkit_check_time(tau, "tau")
  edges <- c(0, cuts, Inf)
  baseline <- baseline %||% grep("^interval", colnames(draws), value = TRUE)
  if (length(baseline) != length(edges) - 1L ||
      !all(baseline %in% colnames(draws))) {
    .survkit_refuse("bad_argument", sprintf(paste0(
      "`baseline` must name %d interval log-hazard columns of `draws` (one ",
      "per interval)."), length(edges) - 1L))
  }
  if (!arm %in% all.vars(formula)) {
    .survkit_refuse("arm_not_in_model", "the arm is not in `formula`.")
  }
  data <- data[stats::complete.cases(data[, all.vars(formula), drop = FALSE]), ,
               drop = FALSE]
  a <- data[[arm]]
  lv <- if (is.factor(a)) levels(droplevels(a)) else sort(unique(a))
  reference <- reference %||% lv[1L]
  if (!reference %in% lv || length(lv) < 2L) {
    .survkit_refuse("bad_argument", "the arm needs two levels including ",
                    "`reference`.")
  }
  lv <- c(reference, setdiff(lv, reference))
  cr <- !is.null(draws_competing)
  if (cr) {
    draws_competing <- as.matrix(draws_competing)
    if (!identical(dim(draws_competing), dim(draws)) ||
        !identical(colnames(draws_competing), colnames(draws))) {
      .survkit_refuse("bad_argument", "`draws_competing` must have the same ",
                      "rows and columns as `draws`.")
    }
  }

  # Design rows with every subject assigned each arm level.
  xs <- lapply(lv, function(l) {
    d <- data
    d[[arm]] <- if (is.factor(a)) factor(rep(as.character(l), nrow(d)),
                                         levels = levels(a)) else rep(l, nrow(d))
    x <- stats::model.matrix(formula, d)
    x[, colnames(x) != "(Intercept)", drop = FALSE]
  })
  beta_cols <- colnames(xs[[1L]])
  if (!all(beta_cols %in% colnames(draws))) {
    .survkit_refuse("bad_argument", "`draws` lacks the covariate columns: ",
                    paste(setdiff(beta_cols, colnames(draws)), collapse = ", "))
  }
  est_names <- c(if (!is.null(times)) rep(if (cr) "cif" else "survival",
                                          length(times)),
                 if (!is.null(tau)) if (cr) "time_lost" else "rmst")
  est_times <- c(times, tau)
  arms <- data.frame(estimand = rep(est_names, length(lv)),
                     time = rep(est_times, length(lv)),
                     arm = rep(as.character(lv), each = length(est_names)),
                     stringsAsFactors = FALSE)

  one_draw <- function(b) {
    unlist(lapply(xs, function(x) {
      h1 <- .survkit_interval_hazards(draws[b, ], baseline, beta_cols, x)
      h2 <- if (cr) .survkit_interval_hazards(draws_competing[b, ], baseline,
                                              beta_cols, x)
      .survkit_pwe_values(h1, h2, edges, times, tau)
    }))
  }
  mat <- t(vapply(seq_len(nrow(draws)), one_draw, numeric(nrow(arms))))
  mat <- matrix(mat, nrow = nrow(draws))
  arms$estimate <- colMeans(mat)
  arms$se <- NA_real_
  res <- .survkit_finish_contrast(arms, lv, "bootstrap", conf_level,
                                  boot = list(mat = mat, n_failed = 0L,
                                              n_boot = nrow(draws)))
  ci <- which(arms$arm != as.character(lv[1L]))
  ri <- which(arms$arm == as.character(lv[1L]))[
    match(paste(arms$estimand[ci], arms$time[ci]),
          paste(arms$estimand, arms$time)[arms$arm == as.character(lv[1L])])]
  res$interval <- "posterior"
  res$n_boot <- res$n_boot_failed <- NA_integer_
  res$method <- if (cr) "piecewise_exponential_competing" else
    "piecewise_exponential"
  res$adjustment <- "standardised"
  res$seed <- NA_integer_
  res$n <- nrow(data)
  res$n_draws <- nrow(draws)
  colnames(mat) <- paste(arms$estimand, arms$time, arms$arm, sep = "|")
  res$draws_arms <- mat
  dm <- mat[, ci, drop = FALSE] - mat[, ri, drop = FALSE]
  colnames(dm) <- paste(res$contrasts$estimand, res$contrasts$time,
                        res$contrasts$arm, sep = "|")
  res$draws_contrasts <- dm
  res
}

# Interval hazards, rows x intervals, for one draw.
.survkit_interval_hazards <- function(d, baseline, beta_cols, x) {
  lp <- if (length(beta_cols)) drop(x %*% d[beta_cols]) else numeric(nrow(x))
  exp(outer(lp, d[baseline], `+`))
}

# Standardised survival (or cause-1 incidence) at `times` and RMST (or time
# lost) to `tau` from interval hazards (rows x intervals).
.survkit_pwe_values <- function(h1, h2, edges, times, tau) {
  cr <- !is.null(h2)
  h <- if (cr) h1 + h2 else h1
  len <- diff(edges)
  # Survival and cause-1 incidence at each interval start.
  n_k <- ncol(h)
  s_start <- f_start <- matrix(0, nrow(h), n_k)
  s_start[, 1L] <- 1
  frac <- if (cr) h1 / h else NULL
  for (k in seq_len(n_k - 1L)) {
    decay <- exp(-h[, k] * len[k])
    s_start[, k + 1L] <- s_start[, k] * decay
    if (cr) f_start[, k + 1L] <- f_start[, k] + s_start[, k] * frac[, k] * (1 - decay)
  }
  at <- function(t) {
    k <- findInterval(t, edges, left.open = TRUE)
    u <- t - edges[k]
    if (cr) {
      mean(f_start[, k] + s_start[, k] * frac[, k] * (1 - exp(-h[, k] * u)))
    } else {
      mean(s_start[, k] * exp(-h[, k] * u))
    }
  }
  area <- function(tau) {
    kk <- seq_len(findInterval(tau, edges, left.open = TRUE))
    tot <- numeric(nrow(h))
    for (k in kk) {
      u <- min(tau, edges[k + 1L]) - edges[k]
      e <- (1 - exp(-h[, k] * u)) / h[, k]
      tot <- tot + if (cr) {
        f_start[, k] * u + s_start[, k] * frac[, k] * (u - e)
      } else {
        s_start[, k] * e
      }
    }
    mean(tot)
  }
  c(if (!is.null(times)) vapply(times, at, numeric(1)),
    if (!is.null(tau)) area(tau))
}
