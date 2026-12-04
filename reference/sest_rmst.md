# Compute the restricted mean survival time

The restricted mean survival time (RMST) to a horizon `tau`: the area
under the survival curve on `[0, tau]`, a decision-relevant summary that
stays defined when the median is not reached. Parametric, spline and
cure fits use flexsurv's RMST; its standard error and interval come from
1000 draws of the parameters from their asymptotic normal distribution,
seeded by `seed`. Cox-family and non-parametric fits use the area under
[`survival::survfit()`](https://rdrr.io/pkg/survival/man/survfit.html)
with its standard error.

## Usage

``` r
sest_rmst(fit, tau, newdata = NULL, seed = 1L)
```

## Arguments

- fit:

  A
  [sest_fit](https://max578.github.io/survestimand/reference/sest_fit.md)
  of kind `"parametric"`, `"spline"`, `"cure"`, `"cox"` or
  `"nonparametric"`. Frailty, interval-censored, competing-risk and
  recurrent-event fits have no survival curve and are refused.

- tau:

  Numeric horizon (a single positive time) the mean is restricted to.

- newdata:

  A data frame of covariate profiles for the model-based fits. The
  default is the backend's reference profile.

- seed:

  Integer seed for the simulated interval of parametric, spline and cure
  fits. The caller's random-number state is restored.

## Value

A data frame with `tau`, `group` (or `profile`), `rmst`, `se`,
`conf_low` and `conf_high`.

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
#>   tau group     rmst       se conf_low conf_high
#> 1 365   all 263.2219 7.798859 247.9364  278.5073
```
