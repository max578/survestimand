# Changelog

## survestimand 0.1.0

First release under the new name. It follows survkit 0.2.2, whose
entries below keep the old names.

### Breaking changes

- The package is renamed from survkit to survestimand. `survkit()` is
  now
  [`survestimand()`](https://max578.github.io/survestimand/reference/survestimand.md),
  and every other `survkit_*` function is now `sest_*` (for example
  [`sest_contrast()`](https://max578.github.io/survestimand/reference/sest_contrast.md),
  [`sest_rmst()`](https://max578.github.io/survestimand/reference/sest_rmst.md)),
  as are
  [`as_sest_manifest()`](https://max578.github.io/survestimand/reference/as_sest_manifest.md),
  [`is_sest_refusal()`](https://max578.github.io/survestimand/reference/is_sest_refusal.md)
  and the refusal classes (`sest_refusal_<reason>`). The old names are
  gone, with no aliases.
- `survkit_triangulate()` is removed. In simulations with a misspecified
  model it flagged at most 6.5 % of replicates (0 % at the default
  threshold), so it did not detect misfit.

### Bug fixes

- `method = "cox_ridge"` codes factors as treatment-contrast dummies.
  Previously a factor was penalised as a single numeric column.
- `weights` and `id` are evaluated in `data` and passed to every method.
  Andersen-Gill no longer picks up an unrelated column called `id`.
- `subset` is applied before the power check.
- `method = "cure"` accepts `weights`. `method = "fine_gray"` stops with
  an error when given `weights` or `id`.
- Bootstrap intervals from
  [`sest_contrast()`](https://max578.github.io/survestimand/reference/sest_contrast.md)
  refit each replicate with the original weights, spline `k` and ridge
  `theta`, which were previously ignored.
- [`sest_contrast()`](https://max578.github.io/survestimand/reference/sest_contrast.md)
  uses the fit’s weights for both Kaplan-Meier and standardised model
  contrasts, and bootstraps by subject when the fit has an `id`. It
  stops with an error for counting-process `(start, stop]` responses and
  for Kaplan-Meier fits stratified by anything other than the arm.
- [`sest_power()`](https://max578.github.io/survestimand/reference/sest_power.md)
  counts model parameters, not formula terms: a 4-level factor counts 3.
- [`sest_power()`](https://max578.github.io/survestimand/reference/sest_power.md)
  and
  [`sest_score()`](https://max578.github.io/survestimand/reference/sest_score.md)
  work on formulas with `strata()` or `cluster()` without attaching
  survival. Previously the power check returned “unknown” and
  [`sest_score()`](https://max578.github.io/survestimand/reference/sest_score.md)
  failed on stratified Cox fits.
- [`sest_rmst()`](https://max578.github.io/survestimand/reference/sest_rmst.md)
  for parametric fits gains a `seed` argument and returns a standard
  error.
- `as_sest_manifest(seed = )` no longer changes the global random-number
  state.
- These cases now stop with a classed error instead of returning a wrong
  result or an error from the underlying package:
  [`sest_rmst()`](https://max578.github.io/survestimand/reference/sest_rmst.md)
  and
  [`sest_score()`](https://max578.github.io/survestimand/reference/sest_score.md)
  on competing-risk fits,
  [`sest_ph_check()`](https://max578.github.io/survestimand/reference/sest_ph_check.md)
  on fits with a clustered (robust) variance,
  [`sest_rmst()`](https://max578.github.io/survestimand/reference/sest_rmst.md)
  and
  [`sest_curve()`](https://max578.github.io/survestimand/reference/sest_curve.md)
  on frailty and interval-censored fits, and `weights`, `id` or `subset`
  passed to
  [`sest_cr_contrast()`](https://max578.github.io/survestimand/reference/sest_cr_contrast.md).
