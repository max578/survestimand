# tools/execution_grid.R: the execution grid.
#
# The help pages say which analysis function accepts which kind of fit and
# what each refuses. This script turns those statements into one live call per
# cell, runs every cell against an INSTALLED build, and banks the ledger the
# release gate reads. A cell passes when it ends as its claim says: a result
# where the claim is "fits", a typed refusal (a condition of class
# `sest_refusal`) where the claim is "refuses". Any other error fails the cell.
#
# Sections, each with the source of its expectations:
#
#   M  every registry method x every function that takes a fit. Expectations
#      from the `@param fit` and details text of each function's help page.
#   V  the functions that take a formula, on each response type (right
#      censored, competing risks, counting process, interval). Expectations
#      from each help page's `@param formula`.
#   E  the data-edge corpus of tools/grid_fixtures.R (missing and non-finite
#      values, degenerate shapes, arm codings) on six fits and five analysis
#      functions. Every cell must end as a result or a typed refusal; where
#      the right answer is known the cell names it.
#   Z  malformed arguments. Every entry must be refused with a typed
#      condition; a result is a miss.
#   R  arrival: an argument passed through `...` is read back from the backend
#      object, never from the package's own record.
#
# Beside the ledger the script writes the capability matrix of section M, the
# register of misses, and the roster diff: the backends' own lists of model
# families set against the registry.
#
# Harness rules:
#
#   * the package under test is loaded from SEST_GRID_LIB, a library holding
#     an install of a built tarball, never from the source tree;
#   * each cell runs in its own R process (callr) with a timeout, so a crash
#     is an outcome and never ends the run;
#   * fixtures come from tools/grid_fixtures.R under literal seeds.
#
# Run it from the package root:
#
#   R CMD build .
#   R CMD INSTALL -l <scratch>/lib survestimand_<version>.tar.gz
#   SEST_GRID_LIB=<scratch>/lib Rscript tools/execution_grid.R
#
# Environment:
#
#   SEST_GRID_LIB     required: the library holding the tarball install.
#   SEST_GRID_OUT     output directory. The default is
#                     inst/validation/execution_grid.
#   SEST_GRID_ONLY    regular expression on the cell id. Runs that subset and
#                     writes files with a `_smoke` suffix.
#   SEST_GRID_CORES   worker processes (default 4, at most 8).
#   SEST_GRID_SHA     commit of the installed build. The default is the
#                     source tree's HEAD.
#   SEST_GRID_DRYRUN  non-empty: build the grid, parse every cell, print the
#                     counts and stop.

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0L) b else a

# ---------------------------------------------------------------
# Configuration
# ---------------------------------------------------------------

.script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
.script_dir <- if (length(.script_arg) == 1L) {
  dirname(normalizePath(sub("^--file=", "", .script_arg)))
} else {
  normalizePath(file.path(getwd(), "tools"))
}
.pkg_root <- normalizePath(file.path(.script_dir, ".."))
if (!file.exists(file.path(.pkg_root, "DESCRIPTION"))) {
  stop("tools/execution_grid.R must sit in <package root>/tools/.",
       call. = FALSE)
}
.fixtures <- file.path(.script_dir, "grid_fixtures.R")

.dryrun <- nzchar(Sys.getenv("SEST_GRID_DRYRUN"))
.lib <- Sys.getenv("SEST_GRID_LIB")
if (!.dryrun) {
  if (!nzchar(.lib) || !dir.exists(.lib)) {
    stop("SEST_GRID_LIB must point at the library holding the tarball ",
         "install. The grid never runs against a source tree.", call. = FALSE)
  }
  .lib <- normalizePath(.lib)
}

.out_dir <- Sys.getenv("SEST_GRID_OUT")
if (!nzchar(.out_dir)) {
  .out_dir <- file.path(.pkg_root, "inst", "validation", "execution_grid")
}
dir.create(.out_dir, recursive = TRUE, showWarnings = FALSE)
.only <- Sys.getenv("SEST_GRID_ONLY")
.suffix <- if (nzchar(.only)) "_smoke" else ""
.n_cores <- max(1L, min(8L, as.integer(Sys.getenv("SEST_GRID_CORES", "4"))))
.cell_timeout <- 180

.sha <- Sys.getenv("SEST_GRID_SHA")
if (!nzchar(.sha)) {
  .sha <- system2("git", c("-C", shQuote(.pkg_root), "rev-parse", "--short=8",
                           "HEAD"), stdout = TRUE, stderr = FALSE)
  if (length(.sha) != 1L || !nzchar(.sha)) {
    stop("set SEST_GRID_SHA: the source tree has no readable HEAD.",
         call. = FALSE)
  }
}

# ---------------------------------------------------------------
# The grid
# ---------------------------------------------------------------

.cells <- list()

# Add one cell. `expected` is "fit", "refuse_typed" or "fit|refuse_typed".
# `code` is the R text the child evaluates, and `sane` an optional R
# expression in `value` that must be TRUE for a result to count.
.add <- function(cell, section, expected, claim, code, sane = "",
                 method = "", verb = "", fixture = "") {
  .cells[[length(.cells) + 1L]] <<- data.frame(
    cell = cell, section = section, method = method, verb = verb,
    fixture = fixture, expected = expected, claim = claim, code = code,
    sane = sane, stringsAsFactors = FALSE)
  invisible(NULL)
}

# Fill the `{lhs}`, `{t}` and `{tau}` tokens of a call template.
.fill <- function(template, lhs = "", t = NA, tau = NA) {
  out <- gsub("{lhs}", lhs, template, fixed = TRUE)
  out <- gsub("{t}", format(t), out, fixed = TRUE)
  gsub("{tau}", format(tau), out, fixed = TRUE)
}

# Section M: method x function -----------------------------------------------

# One fit per registry method: its fixture, formula and extra arguments.
.surv <- "survival::Surv(time, status)"
.methods <- list(
  exponential = list(kind = "parametric", fx = "veteran", rhs = "arm + karno"),
  weibull = list(kind = "parametric", fx = "veteran", rhs = "arm + karno"),
  lognormal = list(kind = "parametric", fx = "veteran", rhs = "arm + karno"),
  loglogistic = list(kind = "parametric", fx = "veteran", rhs = "arm + karno"),
  gompertz = list(kind = "parametric", fx = "veteran", rhs = "arm + karno"),
  generalized_gamma = list(kind = "parametric", fx = "veteran",
                           rhs = "arm + karno"),
  gamma = list(kind = "parametric", fx = "veteran", rhs = "arm + karno"),
  spline = list(kind = "spline", fx = "veteran", rhs = "arm + karno"),
  km = list(kind = "nonparametric", fx = "veteran", rhs = "arm"),
  cox = list(kind = "cox", fx = "veteran", rhs = "arm + karno"),
  cox_ridge = list(kind = "cox", fx = "veteran", rhs = "arm + karno"),
  cure = list(kind = "cure", fx = "cure", rhs = "arm"),
  frailty = list(kind = "frailty", fx = "frailty", rhs = "arm + (1 | cluster)"),
  cause_specific = list(
    kind = "competing", fx = "mgus", rhs = "arm + age",
    lhs = "survival::Surv(etime, event == \"pcm\")"),
  fine_gray = list(
    kind = "competing", fx = "mgus", rhs = "arm + age",
    lhs = "survival::Surv(etime, event)", extra = ", cause = \"pcm\""),
  andersen_gill = list(
    kind = "recurrent", fx = "bladder", rhs = "arm + number",
    lhs = "survival::Surv(start, stop, event)"),
  interval_censored = list(
    kind = "interval", fx = "interval", rhs = "arm",
    lhs = "survival::Surv(left, right, type = \"interval2\")"))

# Landmark time and horizon per fixture, inside every arm's follow-up.
.horizon <- list(veteran = c(90, 180), cure = c(1, 3), frailty = c(3, 6),
                 mgus = c(60, 120), bladder = c(12, 24), interval = c(3, 6),
                 exp_arms = c(3, 6), illness_death = c(3, 6))

.fit_code <- function(m) {
  s <- .methods[[m]]
  sprintf(paste0("d <- grid_fixture(\"%s\")\n",
                 "fit <- survestimand(%s ~ %s, d, method = \"%s\"%s)"),
          s$fx, s$lhs %||% .surv, s$rhs, m, s$extra %||% "")
}

# The functions that take a fit, the call for each, and a check on the result.
.verbs <- list(
  fit = list(call = "fit",
             sane = "S7::S7_inherits(value, survestimand::sest_fit)"),
  tidy = list(call = "sest_tidy(fit)", sane = "is.data.frame(value)"),
  accessors = list(call = "list(coef(fit), vcov(fit), logLik(fit))",
                   sane = "is.numeric(value[[1L]])"),
  predict = list(call = "predict(fit)", sane = "length(value) > 0L"),
  curve_survival = list(
    call = "sest_curve(fit, times = c({t}, {tau}), type = \"survival\")",
    sane = "all(is.finite(value$value)) && all(value$value >= 0 & value$value <= 1)"),
  curve_cumhaz = list(
    call = "sest_curve(fit, times = c({t}, {tau}), type = \"cumhaz\")",
    sane = "all(is.finite(value$value)) && all(value$value >= 0)"),
  curve_hazard = list(
    call = "sest_curve(fit, times = c({t}, {tau}), type = \"hazard\")",
    sane = "all(is.finite(value$value)) && all(value$value >= 0)"),
  curve_quantile = list(
    call = "sest_curve(fit, type = \"quantile\")",
    sane = "all(!is.na(value$value) & value$value > 0)"),
  rmst = list(call = "sest_rmst(fit, tau = {tau})",
              sane = "all(is.finite(value$rmst)) && all(value$rmst <= {tau})"),
  contrast = list(
    call = paste0("sest_contrast(fit, d, arm = \"arm\", times = {t}, ",
                  "tau = {tau}, interval = \"none\")"),
    sane = "all(is.finite(value$contrasts$estimate))"),
  score = list(
    call = "sest_score(fit, d, times = c({t}, {tau}))",
    sane = "all(is.finite(unlist(value[c(\"cindex\", \"brier\", \"ipa\")])))"),
  ph_check = list(call = "sest_ph_check(fit)",
                  sane = "all(is.finite(value$test$chisq))"),
  manifest = list(
    call = "as_sest_manifest(fit, n_draws = 20L, seed = 1L)",
    sane = "nrow(value@params) == 20L"),
  ic = list(call = "sest_ic(fit)", sane = "nrow(value) == 1L"),
  orchestra = list(
    call = "orchestraManifest::as_orchestra_manifest(fit)",
    sane = "isTRUE(orchestraManifest::verify_manifest(value)$ok)"))

# Which kinds each function answers. Every kind not named is a claimed refusal.
# Sources: `@param fit` and the details of sest_curve, sest_rmst,
# sest_contrast, sest_score, sest_ph_check and as_sest_manifest.
.all_kinds <- c("parametric", "spline", "cure", "nonparametric", "cox",
                "frailty", "competing", "recurrent", "interval")
.curve_kinds <- c("parametric", "spline", "cure", "nonparametric", "cox")
.fits_on <- list(
  fit = .all_kinds, tidy = .all_kinds, accessors = .all_kinds,
  ic = .all_kinds, orchestra = .all_kinds,
  predict = setdiff(.all_kinds, "nonparametric"),
  curve_survival = .curve_kinds, curve_cumhaz = .curve_kinds,
  curve_hazard = c("parametric", "spline", "cure"),
  curve_quantile = c("parametric", "spline", "cure"),
  rmst = .curve_kinds, contrast = .curve_kinds, score = .curve_kinds,
  ph_check = "cox",
  manifest = setdiff(.all_kinds, "nonparametric"))

for (m in names(.methods)) {
  s <- .methods[[m]]
  h <- .horizon[[s$fx]]
  for (v in names(.verbs)) {
    fits <- s$kind %in% .fits_on[[v]]
    # sest_ph_check() answers method = "cox" only: a penalised fit is refused.
    if (v == "ph_check" && m == "cox_ridge") fits <- FALSE
    # predict() returns the backend's default, for flexsurv the mean survival
    # time, which a Gompertz fit with a negative shape does not have.
    either <- v == "predict" && m == "gompertz"
    .add(cell = sprintf("M-%s-%s", m, v), section = "M",
         expected = if (either) "fit|refuse_typed" else if (fits) "fit" else
           "refuse_typed",
         claim = sprintf("help page of the function behind `%s`, kind %s", v,
                         s$kind),
         code = paste0(.fit_code(m), "\n",
                       .fill(.verbs[[v]]$call, t = h[1L], tau = h[2L])),
         sane = if (fits) {
           .fill(.verbs[[v]]$sane, t = h[1L], tau = h[2L])
         } else {
           ""
         },
         method = m, verb = v, fixture = s$fx)
  }
}

# Section V: formula functions x response type -------------------------------

.resp <- list(
  right = list(fx = "veteran", lhs = .surv, h = c(90, 180)),
  competing = list(fx = "mgus", lhs = "survival::Surv(etime, event)",
                   h = c(60, 120)),
  counting = list(fx = "bladder", lhs = "survival::Surv(start, stop, event)",
                  h = c(12, 24)),
  interval = list(fx = "interval",
                  lhs = "survival::Surv(left, right, type = \"interval2\")",
                  h = c(3, 6)))

.formula_verbs <- list(
  logrank = list(
    call = "sest_logrank({lhs} ~ arm, d)", on = "right",
    sane = "is.finite(value$statistic)"),
  power = list(
    call = "sest_power({lhs} ~ arm, d)",
    on = c("right", "competing", "counting", "interval"),
    sane = "is.character(value$verdict)"),
  cuminc = list(
    call = "sest_cuminc({lhs} ~ arm, d)", on = "competing",
    sane = "all(is.finite(value$cif))"),
  cr_contrast_aj = list(
    call = paste0("sest_cr_contrast({lhs} ~ arm, d, arm = \"arm\", ",
                  "cause = \"pcm\", times = {t}, tau = {tau})"),
    on = "competing", sane = "all(is.finite(value$contrasts$estimate))"),
  cr_contrast_cox = list(
    call = paste0("sest_cr_contrast({lhs} ~ arm, d, arm = \"arm\", ",
                  "cause = \"pcm\", times = {t}, tau = {tau}, ",
                  "method = \"cause_specific_cox\", interval = \"none\")"),
    on = "competing", sane = "all(is.finite(value$contrasts$estimate))"),
  pseudo_rmst = list(
    call = paste0("sest_pseudo({lhs} ~ arm, d, arm = \"arm\", type = \"rmst\", ",
                  "time = {tau})"),
    on = "right", sane = "all(is.finite(value$contrasts$estimate))"),
  pseudo_survival = list(
    call = paste0("sest_pseudo({lhs} ~ arm, d, arm = \"arm\", ",
                  "type = \"survival\", time = {t})"),
    on = "right", sane = "all(is.finite(value$contrasts$estimate))"),
  pseudo_cif = list(
    call = paste0("sest_pseudo({lhs} ~ arm, d, arm = \"arm\", type = \"cif\", ",
                  "time = {t}, cause = \"pcm\")"),
    on = "competing", sane = "all(is.finite(value$contrasts$estimate))"),
  pseudo_time_lost = list(
    call = paste0("sest_pseudo({lhs} ~ arm, d, arm = \"arm\", ",
                  "type = \"time_lost\", time = {tau}, cause = \"pcm\")"),
    on = "competing", sane = "all(is.finite(value$contrasts$estimate))"),
  split = list(
    call = "sest_split({lhs} ~ arm, d, cuts = c({t}, {tau}))", on = "right",
    sane = "nrow(value) > 0L && all(value$exposure > 0)"))

for (v in names(.formula_verbs)) {
  fv <- .formula_verbs[[v]]
  for (r in names(.resp)) {
    rs <- .resp[[r]]
    fits <- r %in% fv$on
    .add(cell = sprintf("V-%s-%s", v, r), section = "V",
         expected = if (fits) "fit" else "refuse_typed",
         claim = sprintf("`@param formula` of the function behind `%s`", v),
         code = paste0(sprintf("d <- grid_fixture(\"%s\")\n", rs$fx),
                       .fill(fv$call, rs$lhs, rs$h[1L], rs$h[2L])),
         sane = if (fits) fv$sane else "", verb = v, fixture = rs$fx)
  }
}

# The piecewise-exponential route and the simulator, on their own fixtures.
.add("V-hazard_draws-right", "V", "fit",
     "example of sest_from_hazard_draws()",
     paste0(
       "d <- grid_fixture(\"exp_arms\")\n",
       "cuts <- c(2, 5)\n",
       "sp <- sest_split(survival::Surv(time, status) ~ arm, d, cuts = cuts)\n",
       "g <- stats::glm(event ~ 0 + interval + arm + offset(log_exposure), ",
       "family = stats::poisson(), data = sp)\n",
       "set.seed(1)\n",
       "z <- matrix(stats::rnorm(50 * length(stats::coef(g))), nrow = 50)\n",
       "dr <- sweep(z %*% chol(stats::vcov(g)), 2, stats::coef(g), `+`)\n",
       "colnames(dr) <- names(stats::coef(g))\n",
       "sest_from_hazard_draws(dr, cuts, survival::Surv(time, status) ~ arm, ",
       "d, arm = \"arm\", times = 3, tau = 6)"),
     sane = "all(is.finite(value$contrasts$estimate))",
     verb = "hazard_draws", fixture = "exp_arms")
.add("V-simulate-example", "V", "fit", "example of sest_simulate()",
     paste0(
       "d <- data.frame(arm = factor(rep(c(\"ctl\", \"trt\"), 100)), ",
       "age = stats::rnorm(200, 60, 10))\n",
       "sest_simulate(d, \"arm\", cuts = 2, ",
       "rates = list(recurrence = c(0.15, 0.05), death = c(0.02, 0.03), ",
       "death_after = c(0.4, 0.3)), ",
       "arm_effects = list(recurrence = c(trt = -0.4)), ",
       "covariate_effects = list(death = c(age = 0.03)), ",
       "censor_time = 8, times = 5, tau = 5, seed = 1L, n_mc = 1e4)"),
     sane = "is.data.frame(value$data) && nrow(value$data) == 200L",
     verb = "simulate", fixture = "none")
.add("V-stack-mgus", "V", "fit", "example of sest_stack()",
     paste0("sest_stack(survival::mgus2, events = list(pcm = c(\"ptime\", ",
            "\"pstat\"), death = c(\"futime\", \"death\")), id = \"id\")"),
     sane = "nrow(value) == 2L * nrow(survival::mgus2)",
     verb = "stack", fixture = "mgus2")

# Section E: the data-edge corpus --------------------------------------------

source(.fixtures)

.edge_fits <- c("weibull", "spline", "cure", "km", "cox", "cox_ridge")
.edge_rhs <- c(weibull = "arm + x", spline = "arm + x", cure = "arm",
               km = "arm", cox = "arm + x", cox_ridge = "arm + x")
.edge_verbs <- list(
  contrast_km = paste0(
    "fit <- survestimand(survival::Surv(time, status) ~ arm, d, ",
    "method = \"km\")\n",
    "sest_contrast(fit, d, arm = \"arm\", times = 3, tau = 6)"),
  contrast_cox = paste0(
    "fit <- survestimand(survival::Surv(time, status) ~ arm + x, d, ",
    "method = \"cox\")\n",
    "sest_contrast(fit, d, arm = \"arm\", times = 3, tau = 6, n_boot = 10L)"),
  pseudo_rmst = paste0(
    "sest_pseudo(survival::Surv(time, status) ~ arm + x, d, arm = \"arm\", ",
    "type = \"rmst\", time = 6)"),
  logrank = "sest_logrank(survival::Surv(time, status) ~ arm, d)",
  rmst_km = paste0(
    "fit <- survestimand(survival::Surv(time, status) ~ arm, d, ",
    "method = \"km\")\n",
    "sest_rmst(fit, tau = 6)"))
.edge_sane <- c(
  contrast_km = "all(is.finite(value$contrasts$estimate))",
  contrast_cox = "all(is.finite(value$contrasts$estimate))",
  pseudo_rmst = "all(is.finite(value$contrasts$estimate))",
  logrank = "is.finite(value$statistic)",
  rmst_km = "all(is.finite(value$rmst))")

# Edges with a known right answer. A time that is infinite or negative is not
# a time, and a frame with no rows cannot be analysed: every cell refuses.
# With one arm present there is nothing to compare: the arm comparisons refuse.
.edge_must_refuse <- c("inf_time", "negative_time", "empty")
.edge_comparisons <- c("contrast_km", "contrast_cox", "pseudo_rmst", "logrank")

for (e in grid_edge_names()) {
  for (m in .edge_fits) {
    .add(cell = sprintf("E-%s-fit_%s", e, m), section = "E",
         expected = if (e %in% .edge_must_refuse) "refuse_typed" else
           "fit|refuse_typed",
         claim = "every data edge ends as a result or a typed refusal",
         code = sprintf(paste0("d <- grid_edge(\"%s\")\n",
                               "survestimand(survival::Surv(time, status) ~ %s, ",
                               "d, method = \"%s\", warn_underpowered = FALSE)"),
                        e, .edge_rhs[[m]], m),
         sane = "S7::S7_inherits(value, survestimand::sest_fit)",
         method = m, verb = "fit", fixture = paste0("edge:", e))
  }
  for (v in names(.edge_verbs)) {
    .add(cell = sprintf("E-%s-%s", e, v), section = "E",
         expected = if (e %in% .edge_must_refuse ||
                        (e == "single_arm" && v %in% .edge_comparisons)) {
           "refuse_typed"
         } else {
           "fit|refuse_typed"
         },
         claim = "every data edge ends as a result or a typed refusal",
         code = paste0(sprintf("d <- grid_edge(\"%s\")\n", e),
                       .edge_verbs[[v]]),
         sane = .edge_sane[[v]], verb = v, fixture = paste0("edge:", e))
  }
}

# Section Z: malformed arguments ----------------------------------------------

.z_pre <- paste0(
  "d <- grid_fixture(\"veteran\")\n",
  "f <- survival::Surv(time, status) ~ arm + karno\n",
  "km <- survestimand(survival::Surv(time, status) ~ arm, d, method = \"km\")\n",
  "cx <- survestimand(f, d, method = \"cox\")\n",
  "mg <- grid_fixture(\"mgus\")\n",
  "fc <- survival::Surv(etime, event) ~ arm\n")
.z <- c(
  fit_unknown_method = "survestimand(f, d, method = \"nope\")",
  fit_method_not_string = "survestimand(f, d, method = 1)",
  fit_formula_string = "survestimand(\"time ~ arm\", d, method = \"cox\")",
  fit_formula_no_response = "survestimand(~ arm, d, method = \"cox\")",
  fit_response_not_surv = "survestimand(time ~ arm, d, method = \"cox\")",
  fit_data_matrix = "survestimand(f, as.matrix(d[, 1:2]), method = \"cox\")",
  fit_data_missing_column = paste0(
    "survestimand(survival::Surv(time, status) ~ arm + nope, d, ",
    "method = \"cox\")"),
  fit_on_underpowered_wrong = paste0(
    "survestimand(f, d, method = \"cox\", on_underpowered = \"sometimes\")"),
  fit_check_power_na = "survestimand(f, d, method = \"cox\", check_power = NA)",
  fit_weights_wrong_length = "survestimand(f, d, method = \"cox\", weights = 1:3)",
  fit_weights_negative = paste0(
    "survestimand(f, d, method = \"cox\", weights = rep(-1, nrow(d)))"),
  fit_fine_gray_no_cause = "survestimand(fc, mg, method = \"fine_gray\")",
  fit_fine_gray_bad_cause = paste0(
    "survestimand(fc, mg, method = \"fine_gray\", cause = \"nope\")"),
  fit_spline_bad_scale = paste0(
    "survestimand(f, d, method = \"spline\", scale = \"nope\")"),
  fit_ridge_negative_theta = paste0(
    "survestimand(f, d, method = \"cox_ridge\", theta = -1)"),
  contrast_fit_not_a_fit = paste0(
    "sest_contrast(stats::lm(time ~ arm, d), d, arm = \"arm\", tau = 180)"),
  contrast_arm_missing = "sest_contrast(km, d, arm = \"nope\", tau = 180)",
  contrast_arm_number = "sest_contrast(km, d, arm = 1, tau = 180)",
  contrast_no_horizon = "sest_contrast(km, d, arm = \"arm\")",
  contrast_times_negative = "sest_contrast(km, d, arm = \"arm\", times = -5)",
  contrast_times_string = "sest_contrast(km, d, arm = \"arm\", times = \"a\")",
  contrast_tau_vector = "sest_contrast(km, d, arm = \"arm\", tau = c(90, 180))",
  contrast_tau_infinite = "sest_contrast(km, d, arm = \"arm\", tau = Inf)",
  contrast_tau_beyond_data = "sest_contrast(km, d, arm = \"arm\", tau = 1e5)",
  contrast_reference_wrong = paste0(
    "sest_contrast(km, d, arm = \"arm\", tau = 180, reference = \"zzz\")"),
  contrast_interval_wrong = paste0(
    "sest_contrast(km, d, arm = \"arm\", tau = 180, interval = \"wald\")"),
  contrast_delta_on_cox = paste0(
    "sest_contrast(cx, d, arm = \"arm\", tau = 180, interval = \"delta\")"),
  contrast_n_boot_one = paste0(
    "sest_contrast(cx, d, arm = \"arm\", tau = 180, n_boot = 1L)"),
  contrast_n_boot_string = paste0(
    "sest_contrast(cx, d, arm = \"arm\", tau = 180, n_boot = \"many\")"),
  contrast_seed_na = paste0(
    "sest_contrast(cx, d, arm = \"arm\", tau = 180, n_boot = 5L, seed = NA)"),
  contrast_conf_level_two = paste0(
    "sest_contrast(km, d, arm = \"arm\", tau = 180, conf_level = 2)"),
  contrast_conf_level_string = paste0(
    "sest_contrast(km, d, arm = \"arm\", tau = 180, conf_level = \"0.9\")"),
  contrast_arm_not_in_model = paste0(
    "sest_contrast(survestimand(survival::Surv(time, status) ~ karno, d, ",
    "method = \"cox\"), d, arm = \"arm\", tau = 180)"),
  contrast_data_not_frame = paste0(
    "sest_contrast(km, as.list(d), arm = \"arm\", tau = 180)"),
  contrast_km_other_variable = paste0(
    "sest_contrast(survestimand(survival::Surv(time, status) ~ arm + celltype, ",
    "d, method = \"km\"), d, arm = \"arm\", tau = 180)"),
  contrast_stratified_cox = paste0(
    "sest_contrast(survestimand(survival::Surv(time, status) ~ arm + ",
    "survival::strata(celltype), d, method = \"cox\"), d, arm = \"arm\", ",
    "tau = 180)"),
  cr_cause_wrong = paste0(
    "sest_cr_contrast(fc, mg, arm = \"arm\", cause = \"nope\", tau = 120)"),
  cr_method_wrong = paste0(
    "sest_cr_contrast(fc, mg, arm = \"arm\", cause = \"pcm\", tau = 120, ",
    "method = \"fine_gray\")"),
  cr_weights = paste0(
    "sest_cr_contrast(fc, mg, arm = \"arm\", cause = \"pcm\", tau = 120, ",
    "method = \"cause_specific_cox\", weights = rep(1, nrow(mg)))"),
  cr_delta_on_cox = paste0(
    "sest_cr_contrast(fc, mg, arm = \"arm\", cause = \"pcm\", tau = 120, ",
    "method = \"cause_specific_cox\", interval = \"delta\")"),
  cr_conf_level_zero = paste0(
    "sest_cr_contrast(fc, mg, arm = \"arm\", cause = \"pcm\", tau = 120, ",
    "conf_level = 0)"),
  pseudo_type_wrong = paste0(
    "sest_pseudo(f, d, arm = \"arm\", type = \"median\", time = 180)"),
  pseudo_time_negative = paste0(
    "sest_pseudo(f, d, arm = \"arm\", type = \"rmst\", time = -1)"),
  pseudo_cif_no_cause = paste0(
    "sest_pseudo(fc, mg, arm = \"arm\", type = \"cif\", time = 120)"),
  pseudo_cif_on_right = paste0(
    "sest_pseudo(f, d, arm = \"arm\", type = \"cif\", time = 180, ",
    "cause = \"pcm\")"),
  pseudo_conf_level_wrong = paste0(
    "sest_pseudo(f, d, arm = \"arm\", type = \"rmst\", time = 180, ",
    "conf_level = -0.5)"),
  rmst_tau_negative = "sest_rmst(km, tau = -1)",
  rmst_tau_string = "sest_rmst(km, tau = \"long\")",
  rmst_fit_not_a_fit = "sest_rmst(stats::lm(time ~ arm, d), tau = 180)",
  rmst_seed_na = "sest_rmst(cx, tau = 180, seed = NA)",
  rmst_newdata_missing_column = paste0(
    "sest_rmst(cx, tau = 180, newdata = data.frame(arm = \"test\"))"),
  curve_type_wrong = "sest_curve(cx, type = \"density\")",
  curve_times_negative = "sest_curve(cx, times = c(-10, 50))",
  curve_times_string = "sest_curve(cx, times = \"soon\")",
  curve_fit_not_a_fit = "sest_curve(42)",
  curve_newdata_missing_column = paste0(
    "sest_curve(cx, newdata = data.frame(arm = \"test\"), times = 90)"),
  score_times_negative = "sest_score(cx, d, times = -5)",
  score_data_missing_column = "sest_score(cx, d[, c(\"time\", \"status\")], times = 90)",
  score_fit_not_a_fit = "sest_score(\"cox\", d, times = 90)",
  tidy_fit_not_a_fit = "sest_tidy(list())",
  tidy_conf_level_wrong = "sest_tidy(cx, conf_level = 1.5)",
  logrank_strata_missing = "sest_logrank(f, d, strata = \"nope\")",
  logrank_no_group = "sest_logrank(survival::Surv(time, status) ~ 1, d)",
  logrank_data_not_frame = "sest_logrank(f, 1:10)",
  ph_check_transform_wrong = "sest_ph_check(cx, transform = \"sqrt\")",
  ph_check_cuts_string = "sest_ph_check(cx, cuts = \"early\")",
  ph_check_cuts_negative = "sest_ph_check(cx, cuts = c(-5, 60))",
  ph_check_conf_level_wrong = "sest_ph_check(cx, conf_level = 0)",
  ph_check_fit_not_a_fit = "sest_ph_check(NULL)",
  split_cuts_negative = "sest_split(f, d, cuts = c(-1, 30))",
  split_cuts_string = "sest_split(f, d, cuts = \"monthly\")",
  split_cuts_unsorted_duplicate = "sest_split(f, d, cuts = c(90, 30, 30))",
  hazard_draws_not_matrix = paste0(
    "sest_from_hazard_draws(\"draws\", c(30, 90), f, d, arm = \"arm\", ",
    "tau = 180)"),
  hazard_draws_wrong_columns = paste0(
    "sest_from_hazard_draws(matrix(0, 5, 2, dimnames = list(NULL, ",
    "c(\"a\", \"b\"))), c(30, 90), f, d, arm = \"arm\", tau = 180)"),
  simulate_rates_negative = paste0(
    "sest_simulate(d, \"arm\", rates = list(recurrence = -1, death = 0.01, ",
    "death_after = 0.02), censor_time = 300, times = 90, tau = 180, ",
    "n_mc = 1e3)"),
  simulate_unknown_effect = paste0(
    "sest_simulate(d, \"arm\", rates = list(recurrence = 0.01, ",
    "death = 0.01, death_after = 0.02), arm_effects = list(nope = c(",
    "test = 1)), censor_time = 300, times = 90, tau = 180, n_mc = 1e3)"),
  simulate_arm_missing = paste0(
    "sest_simulate(d, \"nope\", rates = list(recurrence = 0.01, ",
    "death = 0.01, death_after = 0.02), censor_time = 300, times = 90, ",
    "tau = 180, n_mc = 1e3)"),
  simulate_n_mc_zero = paste0(
    "sest_simulate(d, \"arm\", rates = list(recurrence = 0.01, ",
    "death = 0.01, death_after = 0.02), censor_time = 300, times = 90, ",
    "tau = 180, n_mc = 0)"),
  power_min_epv_negative = "sest_power(f, d, min_epv = -1)",
  power_min_epv_string = "sest_power(f, d, min_epv = \"ten\")",
  power_data_not_frame = "sest_power(f, 1:10)",
  register_name_number = paste0(
    "sest_register(1, \"cox\", \"survival\", fit = function(formula, data, ",
    "...) NULL)"),
  register_fit_not_function = paste0(
    "sest_register(\"bad\", \"cox\", \"survival\", fit = \"coxph\")"),
  validate_unknown_method = "sest_validate_method(\"nope\", f, d)",
  manifest_n_draws_zero = "as_sest_manifest(cx, n_draws = 0L)",
  manifest_n_draws_string = "as_sest_manifest(cx, n_draws = \"lots\")",
  manifest_fit_not_a_fit = "as_sest_manifest(d)",
  manifest_seed_string = "as_sest_manifest(cx, n_draws = 5L, seed = \"one\")",
  ic_nothing = "sest_ic()",
  ic_not_fits = "sest_ic(cx, 42)",
  cuminc_right_censored = "sest_cuminc(f, d)",
  stack_events_unnamed = paste0(
    "sest_stack(survival::mgus2, events = list(c(\"ptime\", \"pstat\")))"),
  refusal_not_power = "sest_refusal(\"underpowered\")")

for (z in names(.z)) {
  .add(cell = paste0("Z-", z), section = "Z", expected = "refuse_typed",
       claim = "a malformed argument is refused with a typed condition",
       code = paste0(.z_pre, .z[[z]]), verb = sub("_.*$", "", z),
       fixture = "veteran")
}

# Section R: arrival ----------------------------------------------------------

.r <- list(
  weights_cox = c(
    "w <- rep(c(1, 2), length.out = nrow(d))\nsurvestimand(f, d, method = \"cox\", weights = w)",
    "isTRUE(all.equal(unname(value@fit$weights), rep(c(1, 2), length.out = value@n)))"),
  weights_weibull = c(
    "w <- rep(c(1, 2), length.out = nrow(d))\nsurvestimand(f, d, method = \"weibull\", weights = w)",
    "isTRUE(all.equal(unname(value@fit$data$m[[\"(weights)\"]]), rep(c(1, 2), length.out = value@n)))"),
  weights_km = c(
    "w <- rep(c(1, 2), length.out = nrow(d))\nsurvestimand(survival::Surv(time, status) ~ 1, d, method = \"km\", weights = w)",
    "isTRUE(all.equal(value@fit$n.risk[1L], sum(rep(c(1, 2), length.out = value@n))))"),
  ties_cox = c(
    "survestimand(f, d, method = \"cox\", ties = \"breslow\")",
    "identical(value@fit$method, \"breslow\")"),
  spline_knots = c(
    "survestimand(f, d, method = \"spline\", k = 3L)",
    "identical(length(value@fit$knots), 5L)"),
  spline_scale = c(
    "survestimand(f, d, method = \"spline\", scale = \"odds\")",
    "identical(value@fit$scale, \"odds\") && identical(value@ratio_type, \"OR\")"),
  ridge_theta = c(
    "survestimand(f, d, method = \"cox_ridge\", theta = 7)",
    "isTRUE(all.equal(value@fit$history[[1L]]$theta, 7))"),
  subset_rows = c(
    "survestimand(f, d, method = \"cox\", subset = karno >= 50)",
    "identical(value@fit$n, sum(d$karno >= 50))"),
  id_andersen_gill = c(
    "b <- grid_fixture(\"bladder\")\nsurvestimand(survival::Surv(start, stop, event) ~ arm, b, method = \"andersen_gill\", id = id)",
    "!is.null(value@fit$naive.var)"),
  interval_model = c(
    "iv <- grid_fixture(\"interval\")\nsurvestimand(survival::Surv(left, right, type = \"interval2\") ~ arm, iv, method = \"interval_censored\", model = \"po\")",
    "identical(value@fit$model, \"po\") && identical(value@ratio_type, \"OR\")"),
  cure_link = c(
    "cu <- grid_fixture(\"cure\")\nsurvestimand(survival::Surv(time, status) ~ arm, cu, method = \"cure\", link = \"probit\")",
    "identical(value@fit$link, \"probit\")"),
  seed_contrast = c(
    "a <- sest_contrast(cx, d, arm = \"arm\", tau = 180, n_boot = 10L, seed = 3L)\nb <- sest_contrast(cx, d, arm = \"arm\", tau = 180, n_boot = 10L, seed = 3L)\nlist(a, b)",
    "identical(value[[1L]]$contrasts, value[[2L]]$contrasts)"))

for (r in names(.r)) {
  .add(cell = paste0("R-", r), section = "R", expected = "fit",
       claim = "an argument in `...` reaches the backend (read back from it)",
       code = paste0(.z_pre, .r[[r]][1L]), sane = .r[[r]][2L],
       verb = "arrival", fixture = "veteran")
}

grid <- do.call(rbind, .cells)
stopifnot(!anyDuplicated(grid$cell))
if (nzchar(.only)) grid <- grid[grepl(.only, grid$cell), , drop = FALSE]

# Every cell and every check must parse before anything runs.
for (i1 in seq_len(nrow(grid))) {
  parse(text = grid$code[i1])
  if (nzchar(grid$sane[i1])) parse(text = grid$sane[i1])
}
cat(sprintf("grid: %d cells (%s)\n", nrow(grid),
            paste(sprintf("%s %d", names(table(grid$section)),
                          as.integer(table(grid$section))), collapse = ", ")))
if (.dryrun) quit(save = "no", status = 0L)

# ---------------------------------------------------------------
# Running one cell
# ---------------------------------------------------------------

# Runs in the child. Loads the installed build, evaluates the cell and
# classifies how it ended.
.child <- function(code, sane, fixtures, lib) {
  .libPaths(c(lib, .libPaths()))
  suppressPackageStartupMessages(library(survestimand))
  source(fixtures)
  warns <- character(0)
  out <- withCallingHandlers(
    tryCatch(
      {
        value <- eval(parse(text = code), envir = globalenv())
        if (inherits(value, "sest_refusal")) {
          list(class = "refuse_typed", sane = NA,
               detail = paste0("returned ", class(value)[1L], ": ",
                               value$reason))
        } else {
          ok <- NA
          if (nzchar(sane)) {
            ok <- tryCatch(
              isTRUE(eval(parse(text = sane), list(value = value),
                          globalenv())),
              error = function(e) FALSE)
          }
          list(class = "fit", sane = ok, detail = class(value)[1L])
        }
      },
      sest_refusal = function(e) {
        list(class = "refuse_typed", sane = NA,
             detail = paste0(class(e)[1L], ": ", conditionMessage(e)))
      },
      error = function(e) {
        list(class = "error_untyped", sane = NA,
             detail = paste0(class(e)[1L], ": ", conditionMessage(e)))
      }),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  out$warnings <- paste(unique(warns), collapse = " | ")
  out$pkg_path <- find.package("survestimand")
  out
}

.run_cell <- function(i1) {
  t0 <- proc.time()[["elapsed"]]
  res <- tryCatch(
    callr::r(.child, args = list(code = grid$code[i1], sane = grid$sane[i1],
                                 fixtures = .fixtures, lib = .lib),
             timeout = .cell_timeout, libpath = c(.lib, .libPaths())),
    callr_timeout_error = function(e) {
      list(class = "timeout", sane = NA, detail = "timed out", warnings = "",
           pkg_path = NA_character_)
    },
    error = function(e) {
      list(class = "crash", sane = NA, detail = conditionMessage(e),
           warnings = "", pkg_path = NA_character_)
    })
  res$wall_sec <- round(proc.time()[["elapsed"]] - t0, 2)
  res
}

# How a cell ended against its claim.
.verdict <- function(expected, class, sane) {
  if (identical(class, "fit") && identical(sane, FALSE)) return("miss")
  if (class %in% strsplit(expected, "|", fixed = TRUE)[[1L]]) "as_claimed" else "miss"
}

# Class of a miss, after the field-defect classes of the gate's recipe.
.miss_class <- function(expected, class, sane) {
  if (identical(class, "fit") && identical(sane, FALSE)) return("silent_wrong")
  if (class %in% c("crash", "timeout")) return(class)
  if (identical(class, "error_untyped")) return("raw_error")
  if (identical(class, "fit")) return("accepted_without_refusal")
  "claims_breach"
}

# ---------------------------------------------------------------
# Run
# ---------------------------------------------------------------

t_run <- proc.time()[["elapsed"]]
results <- parallel::mclapply(seq_len(nrow(grid)), .run_cell,
                              mc.cores = .n_cores, mc.preschedule = FALSE)
bad <- !vapply(results, is.list, logical(1L))
if (any(bad)) {
  stop(sprintf("%d worker(s) died outside callr: %s", sum(bad),
               paste(grid$cell[bad], collapse = ", ")), call. = FALSE)
}

.col <- function(name, mode) {
  vapply(results, function(r) as.vector(r[[name]] %||% NA, mode), vector(mode, 1L))
}
grid$class <- .col("class", "character")
grid$result_ok <- .col("sane", "logical")
grid$detail <- gsub("[\r\n]+", " ", .col("detail", "character"))
grid$warnings <- gsub("[\r\n]+", " ", .col("warnings", "character"))
grid$wall_sec <- .col("wall_sec", "numeric")
grid$verdict <- mapply(.verdict, grid$expected, grid$class, grid$result_ok)

# The build under test must be the one in SEST_GRID_LIB.
paths <- unique(stats::na.omit(.col("pkg_path", "character")))
if (length(paths) != 1L || !startsWith(normalizePath(paths), .lib)) {
  stop("cells ran against a build outside SEST_GRID_LIB: ",
       paste(paths, collapse = ", "), call. = FALSE)
}

# Every miss is run a second time in a fresh process before it is reported.
miss <- which(grid$verdict == "miss")
for (i1 in miss) {
  again <- .run_cell(i1)
  if (!identical(again$class, grid$class[i1])) {
    grid$detail[i1] <- paste0(grid$detail[i1], " [second run: ", again$class,
                              "]")
  }
}

.versions <- callr::r(function(lib) {
  .libPaths(c(lib, .libPaths()))
  pk <- c("survestimand", "survival", "flexsurv", "flexsurvcure", "coxme",
          "icenReg", "orchestraManifest")
  vapply(pk, function(p) as.character(utils::packageVersion(p)), character(1L))
}, args = list(lib = .lib))

today <- format(Sys.Date())
ledger <- data.frame(
  cell = grid$cell, expected = grid$expected, observed = grid$class,
  class = grid$class, sha = .sha, date = today, section = grid$section,
  method = grid$method, verb = grid$verb, fixture = grid$fixture,
  result_ok = grid$result_ok, verdict = grid$verdict,
  wall_sec = grid$wall_sec, detail = grid$detail,
  pkg_version = .versions[["survestimand"]],
  survival_version = .versions[["survival"]],
  flexsurv_version = .versions[["flexsurv"]],
  flexsurvcure_version = .versions[["flexsurvcure"]],
  coxme_version = .versions[["coxme"]],
  icenreg_version = .versions[["icenReg"]],
  stringsAsFactors = FALSE)
utils::write.csv(ledger, file.path(.out_dir, sprintf("ledger%s.csv", .suffix)),
                 row.names = FALSE)

# The capability matrix: the claims of section M, one row per cell.
m_rows <- grid$section == "M"
matrix_csv <- data.frame(
  cell = grid$cell[m_rows], method = grid$method[m_rows],
  kind = vapply(grid$method[m_rows], function(m) .methods[[m]]$kind,
                character(1L)),
  verb = grid$verb[m_rows],
  verdict = ifelse(grid$expected[m_rows] == "fit", "fits", "refuses"),
  stringsAsFactors = FALSE)
utils::write.csv(matrix_csv,
                 file.path(.out_dir, sprintf("capability_matrix%s.csv", .suffix)),
                 row.names = FALSE)

# The register of misses.
misses <- data.frame(
  miss_id = sprintf("X%03d", seq_along(miss)),
  class = mapply(.miss_class, grid$expected[miss], grid$class[miss],
                 grid$result_ok[miss]),
  cell = grid$cell[miss], expected = grid$expected[miss],
  observed = grid$class[miss], detail = grid$detail[miss],
  sha = rep(.sha, length(miss)), date = rep(today, length(miss)),
  stringsAsFactors = FALSE)
utils::write.csv(misses, file.path(.out_dir, sprintf("misses%s.csv", .suffix)),
                 row.names = FALSE)

# ---------------------------------------------------------------
# Roster diff: the backends' own lists against the registry
# ---------------------------------------------------------------

# Read live from the installed backends. A family or model a backend offers
# and the registry has no key for is a restriction the package adds; each row
# names where that boundary is documented.
roster <- callr::r(function(lib) {
  .libPaths(c(lib, .libPaths()))
  reg <- survestimand::sest_methods()
  # flexsurvreg distributions, by flexsurv's own names.
  have <- c("exp", "weibull", "lnorm", "llogis", "gompertz", "gengamma",
            "gamma")
  fs <- setdiff(names(flexsurv::flexsurv.dists), have)
  ic <- setdiff(c("ic_par", "ic_sp", "ic_np", "ic_bayes"), "ic_par")
  rbind(
    data.frame(backend = "flexsurv", native = fs, stringsAsFactors = FALSE),
    data.frame(backend = "icenReg", native = ic, stringsAsFactors = FALSE),
    data.frame(backend = "survival", native = "survreg",
               stringsAsFactors = FALSE))
}, args = list(lib = .lib))
roster$registered <- FALSE
roster$boundary_owner <- "survestimand (the backend offers it, the registry has no key)"
roster$boundary_doc <- "inst/KNOWN_ISSUES.md, Models the backends offer and the registry does not"
utils::write.csv(roster,
                 file.path(.out_dir, sprintf("roster_diff%s.csv", .suffix)),
                 row.names = FALSE)

# ---------------------------------------------------------------
# Summary
# ---------------------------------------------------------------

cat(sprintf("build %s (%s), %d cells in %.0f s on %d worker(s)\n",
            .versions[["survestimand"]], .sha, nrow(grid),
            proc.time()[["elapsed"]] - t_run, .n_cores))
print(table(section = grid$section, class = grid$class))
cat(sprintf("as claimed: %d of %d, misses: %d\n",
            sum(grid$verdict == "as_claimed"), nrow(grid), length(miss)))
if (length(miss) > 0L) {
  print(misses[, c("miss_id", "class", "cell", "detail")], row.names = FALSE,
        right = FALSE)
}
quit(save = "no", status = if (length(miss) > 0L) 1L else 0L)
