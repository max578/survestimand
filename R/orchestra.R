# -- Orchestra manifest emission ------------------------------------------------

#' Emit survestimand results as orchestra manifests
#'
#' @description
#' Methods for `orchestraManifest::as_orchestra_manifest()`, registered when
#' orchestraManifest is installed (survestimand does not depend on it). Each
#' turns a survestimand result into an `orchestraManifest::orchestra_manifest` whose
#' `data_hash` lets `orchestraManifest::verify_manifest()` detect later changes.
#'
#' * A [sest_fit] emits `inferential_target = "parameters"`; `params` is the
#'   [sest_tidy()] table (`term`, `component`, `estimate`, `std_error`,
#'   `ratio_type`, `ratio`, `conf_low`, `conf_high`). A fit with no
#'   coefficients (Kaplan-Meier) emits an abstained manifest, reason
#'   `"no_coefficients"`.
#' * A `sest_contrast` (from [sest_contrast()], [sest_cr_contrast()],
#'   [sest_pseudo()] or [sest_from_hazard_draws()]) emits
#'   `inferential_target = "treatment_effects"`; `params` is the contrasts
#'   table (`estimand`, `time`, `arm`, `reference`, `estimate`, `se`,
#'   `conf_low`, `conf_high`) and the per-arm table is in
#'   `summary$metrics$arms`. Draws of the contrasts, when the result has them,
#'   are `outputs` (one row per draw).
#' * A survestimand refusal (the power-gate value or a caught refusal condition)
#'   emits an abstained manifest with an empty `params` and the refusal's
#'   reason.
#' * A [sest_manifest] (from [as_sest_manifest()]) emits `"parameters"` with
#'   its draws.
#'
#' `metadata$grounding` is `orchestraManifest::GROUNDING_UNVERIFIED`.
#'
#' Call `orchestraManifest::as_orchestra_manifest(x, run_id = NULL)` with a
#' survestimand result `x`. `run_id` is `NULL`, or a single string naming the
#' run; when `NULL`, an identifier is derived from the payload hash.
#'
#' @returns An `orchestraManifest::orchestra_manifest`.
#'
#' @examplesIf requireNamespace("orchestraManifest", quietly = TRUE)
#' v <- survival::veteran
#' km <- survestimand(survival::Surv(time, status) ~ trt, v, method = "km")
#' con <- sest_contrast(km, v, arm = "trt", tau = 365)
#' m <- orchestraManifest::as_orchestra_manifest(con)
#' m@inferential_target
#' orchestraManifest::verify_manifest(m)$ok
#'
#' @name as_orchestra_manifest.survestimand
NULL

# Assemble one manifest; the only place a manifest is built.
.sest_om <- function(params, outputs, target, method, summary, metadata,
                     run_id, seed = NA_integer_) {
  if (!is.null(run_id) && (!is.character(run_id) || length(run_id) != 1L ||
                           is.na(run_id) || !nzchar(run_id))) {
    .sest_refuse("bad_argument", "`run_id` must be NULL or one non-empty string.")
  }
  om <- asNamespace("orchestraManifest")
  seed <- as.integer(seed)
  dh <- om$manifest_data_hash(params, outputs, NULL, NULL, seed, summary)
  om$orchestra_manifest(
    emitter_package = "survestimand",
    emitter_version = as.character(utils::packageVersion("survestimand")),
    inferential_target = target,
    run_id = run_id %||% paste0("survestimand-", substr(sub("^sha256:", "", dh), 1L, 12L)),
    method = paste0("survestimand:", method),
    seed = seed,
    params = params,
    outputs = outputs,
    summary = summary,
    metadata = c(list(derived = FALSE, grounding = om$GROUNDING_UNVERIFIED,
                      versions = .sest_versions()), metadata),
    timestamp = Sys.time(),
    data_hash = dh)
}

.sest_versions <- function() {
  pk <- c("survestimand", "survival", "flexsurv", "flexsurvcure", "orchestraManifest")
  v <- vapply(pk, function(p) {
    if (requireNamespace(p, quietly = TRUE)) {
      as.character(utils::packageVersion(p))
    } else {
      NA_character_
    }
  }, character(1))
  c(as.list(v), R = paste(R.version$major, R.version$minor, sep = "."))
}

.sest_om_fit <- function(x, ..., run_id = NULL) {
  om <- asNamespace("orchestraManifest")
  tid <- sest_tidy(x)
  abstain <- nrow(tid) == 0L
  summ <- om$manifest_summary(
    headline = if (abstain) {
      sprintf("survestimand %s fit has no coefficients: no_coefficients",
              x@method)
    } else {
      sprintf("survestimand %s fit: %d coefficients, %s events of %s", x@method,
              nrow(tid), x@n_events, x@n)
    },
    abstained = abstain,
    abstain_reason = if (abstain) "no_coefficients" else NA_character_,
    metrics = list(method = x@method, kind = x@kind, backend = x@backend,
                   loglik = x@loglik, n = x@n, n_events = x@n_events,
                   ratio_type = x@ratio_type,
                   power_verdict = x@power$verdict %||% "unchecked"))
  .sest_om(
    params = if (abstain) data.frame() else tid, outputs = NULL,
    target = "parameters", method = x@method, summary = summ,
    metadata = list(formula = paste(deparse(x@formula), collapse = " "),
                    backend = x@backend),
    run_id = run_id)
}

.sest_om_contrast <- function(x, ..., run_id = NULL) {
  om <- asNamespace("orchestraManifest")
  draws <- x$draws_contrasts
  summ <- om$manifest_summary(
    headline = sprintf("survestimand %s contrasts (%s): %s", x$method,
                       x$adjustment,
                       paste(unique(x$contrasts$estimand), collapse = ", ")),
    abstained = FALSE,
    metrics = list(arms = x$arms, method = x$method, adjustment = x$adjustment,
                   interval = x$interval, conf_level = x$conf_level,
                   n = x$n, n_boot = x$n_boot, n_boot_failed = x$n_boot_failed,
                   cause = x$cause %||% NA_character_))
  .sest_om(
    params = x$contrasts,
    outputs = if (is.null(draws)) NULL else as.data.frame(draws),
    target = "treatment_effects", method = x$method, summary = summ,
    metadata = list(reference = unique(x$contrasts$reference)),
    run_id = run_id, seed = x$seed %||% NA_integer_)
}

.sest_om_refusal <- function(x, ..., run_id = NULL) {
  om <- asNamespace("orchestraManifest")
  reason <- x$reason %||% "refused"
  msg <- conditionMessage(x) %||% x$message %||% ""
  summ <- om$manifest_summary(
    headline = sprintf("survestimand declined: %s", reason),
    abstained = TRUE,
    abstain_reason = sprintf("survestimand:%s: %s", reason, msg),
    metrics = list(reason = reason, decline_class = class(x)[1L]))
  .sest_om(params = data.frame(), outputs = NULL, target = "parameters",
           method = paste0("refusal:", reason), summary = summ,
           metadata = list(refusal_class = class(x)), run_id = run_id)
}

.sest_om_legacy <- function(x, ..., run_id = NULL) {
  om <- asNamespace("orchestraManifest")
  p <- x@params
  summ <- om$manifest_summary(
    headline = sprintf("survestimand %s draw ensemble: %d draws", x@method,
                       nrow(p)),
    abstained = FALSE,
    metrics = list(n_draws = nrow(p), time_grid = x@time_grid,
                   legacy_emitter_version = x@emitter_version))
  .sest_om(params = p, outputs = x@outputs, target = "parameters",
           method = x@method, summary = summ,
           metadata = list(wrapped_from = "sest_manifest"),
           run_id = run_id, seed = x@seed)
}

# Bind the methods onto orchestraManifest's S7 generic. Called on load when
# orchestraManifest is loaded, and from a load hook when it loads later.
.sest_register_orchestra_methods <- function(...) {
  generic <- getExportedValue("orchestraManifest", "as_orchestra_manifest")
  S7::method(generic, sest_fit) <- .sest_om_fit
  S7::method(generic, sest_manifest) <- .sest_om_legacy
  S7::method(generic, S7::new_S3_class("sest_contrast")) <- .sest_om_contrast
  S7::method(generic, S7::new_S3_class("sest_refusal")) <- .sest_om_refusal
  invisible(TRUE)
}
