# Emit survestimand results as orchestra manifests

Methods for
[`orchestraManifest::as_orchestra_manifest()`](https://rdrr.io/pkg/orchestraManifest/man/as_orchestra_manifest.html),
registered when orchestraManifest is installed (survestimand does not
depend on it). Each turns a survestimand result into an
[`orchestraManifest::orchestra_manifest`](https://rdrr.io/pkg/orchestraManifest/man/orchestra_manifest.html)
whose `data_hash` lets
[`orchestraManifest::verify_manifest()`](https://rdrr.io/pkg/orchestraManifest/man/verify_manifest.html)
detect later changes.

- A
  [sest_fit](https://max578.github.io/survestimand/reference/sest_fit.md)
  emits `inferential_target = "parameters"`; `params` is the
  [`sest_tidy()`](https://max578.github.io/survestimand/reference/sest_tidy.md)
  table (`term`, `component`, `estimate`, `std_error`, `ratio_type`,
  `ratio`, `conf_low`, `conf_high`). A fit with no coefficients
  (Kaplan-Meier) emits an abstained manifest, reason
  `"no_coefficients"`.

- A `sest_contrast` (from
  [`sest_contrast()`](https://max578.github.io/survestimand/reference/sest_contrast.md),
  [`sest_cr_contrast()`](https://max578.github.io/survestimand/reference/sest_cr_contrast.md),
  [`sest_pseudo()`](https://max578.github.io/survestimand/reference/sest_pseudo.md)
  or
  [`sest_from_hazard_draws()`](https://max578.github.io/survestimand/reference/sest_from_hazard_draws.md))
  emits `inferential_target = "treatment_effects"`; `params` is the
  contrasts table (`estimand`, `time`, `arm`, `reference`, `estimate`,
  `se`, `conf_low`, `conf_high`) and the per-arm table is in
  `summary$metrics$arms`. Draws of the contrasts, when the result has
  them, are `outputs` (one row per draw).

- A survestimand refusal (the power-gate value or a caught refusal
  condition) emits an abstained manifest with an empty `params` and the
  refusal's reason.

- A
  [sest_manifest](https://max578.github.io/survestimand/reference/sest_manifest.md)
  (from
  [`as_sest_manifest()`](https://max578.github.io/survestimand/reference/as_sest_manifest.md))
  emits `"parameters"` with its draws.

`metadata$grounding` is
[`orchestraManifest::GROUNDING_UNVERIFIED`](https://rdrr.io/pkg/orchestraManifest/man/GROUNDING_UNVERIFIED.html).

Call `orchestraManifest::as_orchestra_manifest(x, run_id = NULL)` with a
survestimand result `x`. `run_id` is `NULL`, or a single string naming
the run; when `NULL`, an identifier is derived from the payload hash.

## Value

An
[`orchestraManifest::orchestra_manifest`](https://rdrr.io/pkg/orchestraManifest/man/orchestra_manifest.html).

## Examples

``` r
v <- survival::veteran
km <- survestimand(survival::Surv(time, status) ~ trt, v, method = "km")
con <- sest_contrast(km, v, arm = "trt", tau = 365)
m <- orchestraManifest::as_orchestra_manifest(con)
m@inferential_target
#> [1] "treatment_effects"
orchestraManifest::verify_manifest(m)$ok
#> [1] TRUE
```
