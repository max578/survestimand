# A classed refusal from the small-sample power gate

Construct the typed "will not fit" token
[`survestimand()`](https://max578.github.io/survestimand/reference/survestimand.md)
returns when `on_underpowered = "abstain"` and the events-per-variable
gate
([`sest_power()`](https://max578.github.io/survestimand/reference/sest_power.md))
flags the model as under-powered. Not signalled as a condition –
returned as an ordinary value, so a caller inspects it with
[`is_sest_refusal()`](https://max578.github.io/survestimand/reference/is_sest_refusal.md)
rather than a [`tryCatch()`](https://rdrr.io/r/base/conditions.html).

## Usage

``` r
sest_refusal(power)
```

## Arguments

- power:

  A power-gate result from
  [`sest_power()`](https://max578.github.io/survestimand/reference/sest_power.md),
  already flagged `underpowered`.

## Value

A classed list with class
`c("sest_refusal", "orchestra_refusal", "error", "condition")` and
elements `reason`, `n`, `n_events`, `n_predictors`,
`events_per_variable`, `min_epv`, `underpowered` (always `TRUE`),
`message`.

## See also

[`survestimand()`](https://max578.github.io/survestimand/reference/survestimand.md),
[`sest_power()`](https://max578.github.io/survestimand/reference/sest_power.md),
[`is_sest_refusal()`](https://max578.github.io/survestimand/reference/is_sest_refusal.md).

Other model-fitting:
[`is_sest_refusal()`](https://max578.github.io/survestimand/reference/is_sest_refusal.md),
[`sest_cuminc()`](https://max578.github.io/survestimand/reference/sest_cuminc.md),
[`sest_ic()`](https://max578.github.io/survestimand/reference/sest_ic.md),
[`sest_power()`](https://max578.github.io/survestimand/reference/sest_power.md),
[`sest_rmst()`](https://max578.github.io/survestimand/reference/sest_rmst.md),
[`sest_score()`](https://max578.github.io/survestimand/reference/sest_score.md),
[`sest_stack()`](https://max578.github.io/survestimand/reference/sest_stack.md),
[`survestimand()`](https://max578.github.io/survestimand/reference/survestimand.md)

## Examples

``` r
df <- data.frame(time = rexp(20), status = rbinom(20, 1, 0.2),
                 x1 = rnorm(20), x2 = rnorm(20))
p <- sest_power(survival::Surv(time, status) ~ x1 + x2, df)
r <- sest_refusal(p)
is_sest_refusal(r)
#> [1] TRUE
```
