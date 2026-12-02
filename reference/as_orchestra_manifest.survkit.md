# Emit survkit results as orchestra manifests

Methods for
[`orchestraManifest::as_orchestra_manifest()`](https://rdrr.io/pkg/orchestraManifest/man/as_orchestra_manifest.html),
registered when orchestraManifest is installed (survkit does not depend
on it). Each turns a survkit result into an
[`orchestraManifest::orchestra_manifest`](https://rdrr.io/pkg/orchestraManifest/man/orchestra_manifest.html)
whose `data_hash` lets
[`orchestraManifest::verify_manifest()`](https://rdrr.io/pkg/orchestraManifest/man/verify_manifest.html)
detect later changes.

- A
  [survkit_fit](https://max578.github.io/survkit/reference/survkit_fit.md)
  emits `inferential_target = "parameters"`; `params` is the
  [`survkit_tidy()`](https://max578.github.io/survkit/reference/survkit_tidy.md)
  table (`term`, `component`, `estimate`, `std_error`, `ratio_type`,
  `ratio`, `conf_low`, `conf_high`). A fit with no coefficients
  (Kaplan-Meier) emits an abstained manifest, reason
  `"no_coefficients"`.

- A `survkit_contrast` (from
  [`survkit_contrast()`](https://max578.github.io/survkit/reference/survkit_contrast.md),
  [`survkit_cr_contrast()`](https://max578.github.io/survkit/reference/survkit_cr_contrast.md),
  [`survkit_pseudo()`](https://max578.github.io/survkit/reference/survkit_pseudo.md)
  or
  [`survkit_from_hazard_draws()`](https://max578.github.io/survkit/reference/survkit_from_hazard_draws.md))
  emits `inferential_target = "treatment_effects"`; `params` is the
  contrasts table (`estimand`, `time`, `arm`, `reference`, `estimate`,
  `se`, `conf_low`, `conf_high`) and the per-arm table is in
  `summary$metrics$arms`. Draws of the contrasts, when the result has
  them, are `outputs` (one row per draw).

- A `survkit_triangulation` emits `inferential_target = "consensus"`;
  `params` holds one row per method and quantity with its estimand.

- A survkit refusal (the power-gate value or a caught refusal condition)
  emits an abstained manifest with an empty `params` and the refusal's
  reason.

- A legacy
  [survkit_manifest](https://max578.github.io/survkit/reference/survkit_manifest.md)
  emits `"parameters"` with its draws.

`metadata$grounding` is
[`orchestraManifest::GROUNDING_UNVERIFIED`](https://rdrr.io/pkg/orchestraManifest/man/GROUNDING_UNVERIFIED.html).

Call `orchestraManifest::as_orchestra_manifest(x, run_id = NULL)` with a
survkit result `x`. `run_id` is `NULL`, or a single string naming the
run; when `NULL`, an identifier is derived from the payload hash.

## Value

An
[`orchestraManifest::orchestra_manifest`](https://rdrr.io/pkg/orchestraManifest/man/orchestra_manifest.html).

## Examples

``` r
v <- survival::veteran
km <- survkit(survival::Surv(time, status) ~ trt, v, method = "km")
con <- survkit_contrast(km, v, arm = "trt", tau = 365)
m <- orchestraManifest::as_orchestra_manifest(con)
m@inferential_target
#> [1] "treatment_effects"
orchestraManifest::verify_manifest(m)$ok
#> [1] TRUE
```
