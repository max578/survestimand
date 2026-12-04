# Assess a fit's small-sample power (events per variable)

Assess whether a survival model is identifiable from the available
events. Returns the event count, the predictor count, the
events-per-variable ratio and a verdict.
[`survestimand()`](https://max578.github.io/survestimand/reference/survestimand.md)
attaches this to every fit and warns when a model is under-powered.

## Usage

``` r
sest_power(formula, data, min_epv = 10)
```

## Arguments

- formula:

  A model formula with a
  [`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html)
  response.

- data:

  A data frame.

- min_epv:

  Numeric events-per-variable floor (default `10`).

## Value

A list: `n`, `n_events`, `n_predictors`, `events_per_variable`,
`min_epv`, `underpowered` (logical), `verdict` (`"ok"` /
`"underpowered"` / `"unknown"`) and `advice`.

## Details

The event count comes from the last column of the
[`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html)
response. When that column is a multi-state factor (competing risks) the
event count cannot be read as a single 0/1 flag, so the verdict is
`"unknown"` rather than a guess. For a counting-process response
(recurrent events) the count is the number of event rows, not the number
of distinct subjects.

The predictor count is the number of parameters the right-hand side asks
the model to estimate: the columns of the fixed-effect model matrix, so
a factor with k levels counts k - 1 and an interaction counts its
columns, plus one variance for each random-effect term such as
`(1 | g)`. `strata()` and `cluster()` terms estimate no coefficient and
are not counted. A penalised spline counts its basis columns, not its
effective degrees of freedom.

## References

Peduzzi P, Concato J, Kemper E, Holford TR, Feinstein AR. A simulation
study of the number of events per variable in logistic regression
analysis. *Journal of Clinical Epidemiology* 1996; 49(12): 1373-1379.
[doi:10.1016/S0895-4356(96)00236-3](https://doi.org/10.1016/S0895-4356%2896%2900236-3)

## See also

[`survestimand()`](https://max578.github.io/survestimand/reference/survestimand.md),
which runs this gate on every fit.

Other model-fitting:
[`is_sest_refusal()`](https://max578.github.io/survestimand/reference/is_sest_refusal.md),
[`sest_cuminc()`](https://max578.github.io/survestimand/reference/sest_cuminc.md),
[`sest_ic()`](https://max578.github.io/survestimand/reference/sest_ic.md),
[`sest_refusal()`](https://max578.github.io/survestimand/reference/sest_refusal.md),
[`sest_rmst()`](https://max578.github.io/survestimand/reference/sest_rmst.md),
[`sest_score()`](https://max578.github.io/survestimand/reference/sest_score.md),
[`sest_stack()`](https://max578.github.io/survestimand/reference/sest_stack.md),
[`survestimand()`](https://max578.github.io/survestimand/reference/survestimand.md)

## Examples

``` r
df <- data.frame(time = rexp(40), status = rbinom(40, 1, 0.3),
                 x1 = rnorm(40), x2 = rnorm(40))
sest_power(survival::Surv(time, status) ~ x1 + x2, df)$verdict
#> [1] "underpowered"
```
