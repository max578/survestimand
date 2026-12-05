# Compute the restricted mean survival time

The restricted mean survival time (RMST) to a horizon `tau`: the area
under the survival curve on `[0, tau]`, which is defined when the median
is not reached. Parametric, spline and cure fits use flexsurv's RMST;
its standard error and interval come from 1000 draws of the parameters
from their asymptotic normal distribution, seeded by `seed`. Cox-family
and non-parametric fits use the area under
[`survival::survfit()`](https://rdrr.io/pkg/survival/man/survfit.html)
with its standard error.

## Usage

``` r
sest_rmst(fit, tau, newdata = NULL, seed = 1L, conf_level = 0.95)
```

## Arguments

- fit:

  A
  [sest_fit](https://max578.github.io/survestimand/reference/sest_fit.md)
  of kind `"parametric"`, `"spline"`, `"cure"`, `"cox"` or
  `"nonparametric"`. Frailty, interval-censored, competing-risk and
  recurrent-event fits, and Cox fits with a `(start, stop]` response,
  have no single survival curve and are refused.

- tau:

  Numeric horizon (a single positive time) the mean is restricted to. A
  horizon past the last observed time (in any group, for a Kaplan-Meier
  fit with groups) is refused.

- newdata:

  A data frame of covariate profiles for the model-based fits. The
  default is one profile at the means of the covariates: a numeric 1/2
  arm is set to 1.5, and a factor enters through the means of its
  indicator columns. Give `newdata` for a profile that exists.

- seed:

  Integer seed for the simulated interval of parametric, spline and cure
  fits. The caller's random-number state is restored.

- conf_level:

  Confidence level of the interval.

## Value

A data frame with `tau`, `profile` (the row of `newdata`, or the group
of a Kaplan-Meier fit), `group` (the group label of a Kaplan-Meier fit
with groups, otherwise `NA`), `rmst`, `se`, `conf_low` and `conf_high`.
The interval of a parametric, spline or cure fit is the percentile
interval of the simulated restricted means; that of a Cox or
Kaplan-Meier fit is the normal interval from the standard error.

## Details

\$\$RMST(\tau) = \int_0^{\tau} S(t)\\dt\$\$ where \\S(t)\\ is the
(model-based or Kaplan-Meier) survival function. Restricting the
integral to \\\[0, \tau\]\\ keeps the summary defined and identifiable
from the observed follow-up even when the survival curve never crosses
one-half.

## See also

[`sest_curve()`](https://max578.github.io/survestimand/reference/sest_curve.md)
for the curve the mean integrates.

Other model-fitting:
[`is_sest_refusal()`](https://max578.github.io/survestimand/reference/is_sest_refusal.md),
[`sest_cuminc()`](https://max578.github.io/survestimand/reference/sest_cuminc.md),
[`sest_ic()`](https://max578.github.io/survestimand/reference/sest_ic.md),
[`sest_power()`](https://max578.github.io/survestimand/reference/sest_power.md),
[`sest_refusal()`](https://max578.github.io/survestimand/reference/sest_refusal.md),
[`sest_score()`](https://max578.github.io/survestimand/reference/sest_score.md),
[`sest_stack()`](https://max578.github.io/survestimand/reference/sest_stack.md),
[`survestimand()`](https://max578.github.io/survestimand/reference/survestimand.md)

## Examples

``` r
fit <- survestimand(survival::Surv(time, status) ~ 1, survival::lung, method = "km")
sest_rmst(fit, tau = 365)
#>   tau profile group     rmst       se conf_low conf_high
#> 1 365       1  <NA> 263.2219 7.798859 247.9364  278.5073
```
