# Limits of survestimand

What the package refuses and where its boundaries are. Each refusal is a
condition of class `sest_refusal_<reason>` and `sest_refusal`, so a caller can
catch one reason or all of them.

## Which functions answer which fits

| Function | Kinds of fit it answers |
|---|---|
| `sest_tidy()`, `coef()`, `vcov()`, `logLik()`, `sest_ic()` | every kind |
| `sest_curve()` with `type = "survival"` or `"cumhaz"` | parametric, spline, cure, Cox, Kaplan-Meier |
| `sest_curve()` with `type = "hazard"` or `"quantile"` | parametric, spline, cure |
| `sest_rmst()`, `sest_contrast()`, `sest_score()` | parametric, spline, cure, Cox, Kaplan-Meier |
| `sest_ph_check()` | `method = "cox"` with no penalty, strata, weights or robust variance |
| `as_sest_manifest()` | every fit that has coefficients |
| `predict()` | every kind but Kaplan-Meier |

Frailty and interval-censored fits have no survival curve the backends can
evaluate. A competing-risk fit models one cause among several and a
recurrent-event fit a rate of repeated events, so neither has a survival curve
to read or integrate: `sest_cuminc()` and `sest_cr_contrast()` answer
competing risks. The cells of this table are run against an installed build
before each release, and the record is in `validation/execution_grid/`.

## Models the backends offer and the registry does not

The registry has keys for seven `flexsurv::flexsurvreg()` distributions
(exponential, Weibull, log-normal, log-logistic, Gompertz, generalised gamma,
gamma), the parametric `icenReg::ic_par()` model for interval-censored data,
and the Cox models of survival. It has no key for the other flexsurv
distributions (`weibullPH`, `genf`, the original parameterisations and custom
distributions), for the semi-parametric, non-parametric and Bayesian icenReg
models (`ic_sp()`, `ic_np()`, `ic_bayes()`), or for `survival::survreg()`.
`sest_register()` adds a key for any of them in one call; its help page shows
`survreg`.

## Data the functions refuse

- A response whose times are infinite or negative (`bad_response`). A missing
  time or covariate drops the row, as the backends do.
- Data with no complete rows (`no_data`), a model with no events (`no_events`)
  and a model none of whose coefficients can be estimated (`not_estimable`).
- A horizon past the last observed time in any arm (`horizon_beyond_data`),
  and an arm with one level (`one_group`).
- An error raised inside a backend, such as a spline or cure model that does
  not converge on a very small sample, is signalled as `backend_error` with the
  backend's message.

## Conventions that differ from other packages

- `sest_score()` estimates the censoring distribution with every subject at
  risk at a tied time. Packages that remove the subjects with an event at that
  time first give a Brier score that differs in the fourth decimal place on
  data with ties, and the same score on data without.
- `sest_pseudo()` uses the infinitesimal jackknife of `survival::pseudo()`.
  It equals the leave-one-out jackknife when no observation is censored before
  the horizon and there are no ties, and is close to it otherwise.
