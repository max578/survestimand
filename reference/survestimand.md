# Fit a time-to-event model

One interface over the established survival stack. `method` selects an
estimator from the registry
([`sest_methods()`](https://max578.github.io/survestimand/reference/sest_methods.md));
the appropriate backend is checked, a small-sample power gate runs
([`sest_power()`](https://max578.github.io/survestimand/reference/sest_power.md)),
and the fit is returned as a single typed object
([sest_fit](https://max578.github.io/survestimand/reference/sest_fit.md))
with consistent `print`, `summary`, `coef`, `vcov`, `predict` and
[`tidy()`](https://generics.r-lib.org/reference/tidy.html) methods.

## Usage

``` r
survestimand(
  formula,
  data,
  method = "weibull",
  ...,
  check_power = TRUE,
  warn_underpowered = TRUE,
  on_underpowered = c("warn", "abstain")
)
```

## Arguments

- formula:

  A model formula, e.g. `survival::Surv(time, status) ~ x`.

- data:

  A data frame.

- method:

  Character registry key (default `"weibull"`); see
  [`sest_methods()`](https://max578.github.io/survestimand/reference/sest_methods.md).

- ...:

  Passed to the backend estimator. `weights`, `id` and `subset` are read
  as the backend reads them: a bare name or expression is evaluated in
  `data`, and a vector is used as given. `subset` is applied to `data`
  before the power gate, so the counts describe the rows fitted.
  `fine_gray` refuses `weights` and `id`.

- check_power:

  Logical; run the events-per-variable gate (default `TRUE`).

- warn_underpowered:

  Logical; warn when the gate flags the model under-powered (default
  `TRUE`). Ignored when `on_underpowered = "abstain"`.

- on_underpowered:

  One of `"warn"` (default) or `"abstain"`. `"warn"` preserves the
  historical behaviour: the model is fitted regardless, with a warning
  when `warn_underpowered` is `TRUE`. `"abstain"` declines to fit at all
  when the gate flags the model under-powered, returning a
  [`sest_refusal()`](https://max578.github.io/survestimand/reference/sest_refusal.md)
  instead – the typed token an orchestra-level caller can recognise via
  `is_orchestra_decline()`.

## Value

A
[sest_fit](https://max578.github.io/survestimand/reference/sest_fit.md)
object, or a
[`sest_refusal()`](https://max578.github.io/survestimand/reference/sest_refusal.md)
when `on_underpowered = "abstain"` and the power gate is not satisfied.

## Details

The left-hand side of `formula` is a
[`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html)
response. Extra arguments in `...` pass straight to the backend
estimator, so any backend option remains reachable.

## See also

[`sest_methods()`](https://max578.github.io/survestimand/reference/sest_methods.md)
for the registry,
[`sest_power()`](https://max578.github.io/survestimand/reference/sest_power.md)
for the gate.

Other model-fitting:
[`is_sest_refusal()`](https://max578.github.io/survestimand/reference/is_sest_refusal.md),
[`sest_cuminc()`](https://max578.github.io/survestimand/reference/sest_cuminc.md),
[`sest_ic()`](https://max578.github.io/survestimand/reference/sest_ic.md),
[`sest_power()`](https://max578.github.io/survestimand/reference/sest_power.md),
[`sest_refusal()`](https://max578.github.io/survestimand/reference/sest_refusal.md),
[`sest_rmst()`](https://max578.github.io/survestimand/reference/sest_rmst.md),
[`sest_score()`](https://max578.github.io/survestimand/reference/sest_score.md),
[`sest_stack()`](https://max578.github.io/survestimand/reference/sest_stack.md)

## Examples

``` r
df <- survival::lung
fit <- survestimand(survival::Surv(time, status) ~ age + sex, df, method = "weibull")
fit
#> <sest_fit> method = weibull (parametric, via flexsurv)
#>   n = 228   events = 165
#>   power: ok (82.5 events/predictor)
#>   coefficients:
#>   shape   scale     age     sex 
#>  0.2823  6.2749 -0.0123  0.3821 
coef(fit)
#>       shape       scale         age         sex 
#>  0.28229534  6.27485306 -0.01225703  0.38208514 
```
