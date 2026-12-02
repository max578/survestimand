# Triangulate a survival question across methods

Fit the same data under several methods and compare them on the
restricted mean survival time (and, if a landmark time is given, on
survival at that time). Every method is put on the same estimand first,
so the spread across methods measures disagreement about the shape of
the hazard, not a difference in what is being estimated.

## Usage

``` r
survkit_triangulate(
  formula,
  data,
  methods = c("weibull", "cox", "km"),
  tau = NULL,
  time_star = NULL,
  newdata = NULL,
  threshold = 2,
  ...
)
```

## Arguments

- formula:

  A model formula with a
  [`survival::Surv()`](https://rdrr.io/pkg/survival/man/Surv.html)
  response.

- data:

  A data frame.

- methods:

  Character vector of registry keys to compare (default
  `c("weibull", "cox", "km")`). Methods whose backend is missing, or
  that fail to fit, are dropped with a warning.

- tau:

  Numeric horizon for the restricted mean. The default is the 90th
  percentile of the observed times.

- time_star:

  Optional landmark time; when given, survival at `time_star` is
  compared as well.

- newdata:

  Optional one-row covariate profile for a conditional comparison.

- threshold:

  Spread, in standard errors of the Kaplan-Meier estimate, above which
  the methods are flagged (default `2`).

- ...:

  Passed to each
  [`survkit()`](https://max578.github.io/survkit/reference/survkit.md)
  fit.

## Value

A `survkit_triangulation` list: `methods`, `tau`, `time_star`,
`estimand` (`"marginal"` or `"conditional"`), `rmst` and `survival`
(per-method estimates with an `estimand` column), `disagreement` (per
quantity: `spread`, `relative`, `scale_se`, `spread_se`, `flagged`),
`flagged` and `threshold`. It has a `print` method.

## Details

**The estimand.** With `newdata = NULL` (the default) every method
estimates the *marginal* quantity of the sample: model-based fits are
standardised (each row's predicted curve, averaged over the rows of
`data`), and Kaplan-Meier is fitted to the whole sample. With a one-row
`newdata`, the model-based fits are compared *conditionally* at that
profile and Kaplan-Meier, which has no conditional counterpart, is
dropped with a warning. The `estimand` column of the result records
which.

**The flag.** The spread (largest minus smallest estimate) is divided by
the standard error of the sample's Kaplan-Meier estimate of the same
quantity (Greenwood for survival, the area formula for the RMST), and
the methods are flagged as disagreeing when this exceeds `threshold`.
The default of 2 was calibrated by simulation: under correctly specified
proportional-hazards truths the standardised spread stayed below 0.75
standard errors in 99 percent of replicates (n = 400, about 100 events).
The relative spread (spread over the mean) is reported as well but no
longer drives the flag.

**What the flag can and cannot see.** In the same calibration the flag
almost never fired on two misspecified truths (a log-normal
accelerated-failure-time truth, and a treatment effect that reverses at
\\t = 3\\): at n = 1000 it fired in 0 percent of replicates at 2
standard errors and at most 6.5 percent at 1. Standardised Weibull and
Cox fits estimate the marginal RMST well even when their hazard model is
wrong, so agreement on this quantity is not evidence that a model is
correctly specified; use
[`survkit_ph_check()`](https://max578.github.io/survkit/reference/survkit_ph_check.md)
and the hazard ratio by window for that. For a conditional comparison
the yardstick is still the marginal error, which understates the noise
of a conditional estimate; read that flag as indicative.

## See also

[`survkit_rmst()`](https://max578.github.io/survkit/reference/survkit_rmst.md)
for the quantity compared,
[`survkit()`](https://max578.github.io/survkit/reference/survkit.md) for
a single fit.

Other model-fitting:
[`is_survkit_refusal()`](https://max578.github.io/survkit/reference/is_survkit_refusal.md),
[`survkit()`](https://max578.github.io/survkit/reference/survkit.md),
[`survkit_cuminc()`](https://max578.github.io/survkit/reference/survkit_cuminc.md),
[`survkit_ic()`](https://max578.github.io/survkit/reference/survkit_ic.md),
[`survkit_power()`](https://max578.github.io/survkit/reference/survkit_power.md),
[`survkit_refusal()`](https://max578.github.io/survkit/reference/survkit_refusal.md),
[`survkit_rmst()`](https://max578.github.io/survkit/reference/survkit_rmst.md),
[`survkit_score()`](https://max578.github.io/survkit/reference/survkit_score.md),
[`survkit_stack()`](https://max578.github.io/survkit/reference/survkit_stack.md)

## Examples

``` r
tri <- survkit_triangulate(survival::Surv(time, status) ~ age + sex,
                           survival::lung, methods = c("weibull", "cox", "km"),
                           tau = 500)
tri
#> <survkit_triangulation> methods: weibull, cox, km; estimand: marginal
#>   restricted mean at tau = 500
#>   method tau     rmst estimand
#>  weibull 500 309.7616 marginal
#>      cox 500 310.8768 marginal
#>       km 500 310.3344 marginal
#> 
#>   disagreement (flag: spread > 2 Kaplan-Meier standard errors):
#>  quantity   spread    relative scale_se  spread_se flagged
#>      rmst 1.115257 0.003593844 11.24601 0.09916913   FALSE
#> 
#>   verdict: agreement -- methods concur within threshold
```
