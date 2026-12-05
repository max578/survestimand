# Assess a fit's small-sample power (events per variable)

Count the events per estimated parameter of a survival model and compare
the count with a floor. The floor of 10 is a heuristic from simulations
of the Cox model (Peduzzi et al. 1995), not a guarantee: below it the
coefficients were biased and their standard errors inaccurate in those
simulations.
[`survestimand()`](https://max578.github.io/survestimand/reference/survestimand.md)
attaches the result to every fit and warns when a model falls below the
floor.

## Usage

``` r
sest_power(formula, data, min_epv = 10, cause = NULL)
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

- cause:

  For a multi-state response, the level of the event whose events are
  counted.
  [`survestimand()`](https://max578.github.io/survestimand/reference/survestimand.md)
  passes the `cause` of a `fine_gray` fit.

## Value

A list: `n`, `n_events`, `n_predictors`, `events_per_variable`,
`min_epv`, `underpowered` (logical), `verdict` (`"ok"` /
`"underpowered"` / `"unknown"`) and `advice`.

## Details

The event count comes from the last column of the
[`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html)
response. For a multi-state response (competing risks) it is the number
of events of `cause`; without `cause` the count is not defined and the
verdict is `"unknown"`. For a counting-process response (recurrent
events) the count is the number of event rows, not the number of
distinct subjects.

The predictor count is the number of parameters the right-hand side asks
the model to estimate: the columns of the fixed-effect model matrix, so
a factor with k levels counts k - 1 and an interaction counts its
columns, plus one variance for each random-effect term (`(1 | g)` counts
one). `strata()` and `cluster()` terms estimate no coefficient and are
not counted. A penalised spline counts its basis columns, not its
effective degrees of freedom.

## References

Peduzzi P, Concato J, Feinstein AR, Holford TR. Importance of events per
independent variable in proportional hazards regression analysis II.
Accuracy and precision of regression estimates. *Journal of Clinical
Epidemiology* 1995; 48(12): 1503-1510.
[doi:10.1016/0895-4356(95)00048-8](https://doi.org/10.1016/0895-4356%2895%2900048-8)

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
set.seed(1)
df <- data.frame(time = rexp(40), status = rbinom(40, 1, 0.3),
                 x1 = rnorm(40), x2 = rnorm(40))
sest_power(survival::Surv(time, status) ~ x1 + x2, df)$verdict
#> [1] "underpowered"
```
