# Package index

## Fitting

One interface over the survival stack.

- [`survkit()`](https://max578.github.io/survkit/reference/survkit.md) :
  Fit a time-to-event model
- [`survkit_fit()`](https://max578.github.io/survkit/reference/survkit_fit.md)
  : Represent a fitted survival model
- [`predict.survkit_fit`](https://max578.github.io/survkit/reference/predict.survkit_fit.md)
  : Predict from the raw backend fit
- [`survkit_tidy()`](https://max578.github.io/survkit/reference/survkit_tidy.md)
  : Tidy a fitted model into a coefficient table
- [`survkit_curve()`](https://max578.github.io/survkit/reference/survkit_curve.md)
  : Predict survival curves for a fit

## Decision-relevant estimands

The quantities a decision turns on.

- [`survkit_rmst()`](https://max578.github.io/survkit/reference/survkit_rmst.md)
  : Compute the restricted mean survival time
- [`survkit_cuminc()`](https://max578.github.io/survkit/reference/survkit_cuminc.md)
  : Compute cumulative incidence for competing risks

## Arm contrasts and tests

Effects of assignment, competing risks and the trial’s tests.

- [`survkit_contrast()`](https://max578.github.io/survkit/reference/survkit_contrast.md)
  : Contrast survival and restricted mean survival between arms
- [`survkit_cr_contrast()`](https://max578.github.io/survkit/reference/survkit_cr_contrast.md)
  : Contrast cumulative incidence and time lost to a cause between arms
- [`survkit_pseudo()`](https://max578.github.io/survkit/reference/survkit_pseudo.md)
  : Pseudo-observation regression for an arm contrast
- [`survkit_logrank()`](https://max578.github.io/survkit/reference/survkit_logrank.md)
  : Log-rank test, optionally stratified
- [`survkit_ph_check()`](https://max578.github.io/survkit/reference/survkit_ph_check.md)
  : Check proportional hazards for a Cox fit

## Piecewise-exponential models

From a Poisson layout to standardised survival quantities.

- [`survkit_split()`](https://max578.github.io/survkit/reference/survkit_split.md)
  : Split follow-up into intervals for a piecewise-exponential Poisson
  fit
- [`survkit_from_hazard_draws()`](https://max578.github.io/survkit/reference/survkit_from_hazard_draws.md)
  : Standardised survival quantities from draws of piecewise-exponential
  hazards

## Simulation

Planted data with known truths.

- [`survkit_simulate()`](https://max578.github.io/survkit/reference/survkit_simulate.md)
  : Simulate recurrence and death with known causal truths

## Triangulation and scoring

Cross-method consistency checks.

- [`survkit_triangulate()`](https://max578.github.io/survkit/reference/survkit_triangulate.md)
  : Triangulate a survival question across methods
- [`survkit_ic()`](https://max578.github.io/survkit/reference/survkit_ic.md)
  : Compare fits by AIC and BIC
- [`survkit_stack()`](https://max578.github.io/survkit/reference/survkit_stack.md)
  : Stack several event types per subject for a marginal Cox model
- [`survkit_score()`](https://max578.github.io/survkit/reference/survkit_score.md)
  : Score a fit's predictions
- [`survkit_power()`](https://max578.github.io/survkit/reference/survkit_power.md)
  : Assess a fit's small-sample power (events per variable)

## The method registry

The extension point and its contract.

- [`survkit_register()`](https://max578.github.io/survkit/reference/survkit_register.md)
  : Register a survival method
- [`survkit_methods()`](https://max578.github.io/survkit/reference/survkit_methods.md)
  : List the registered methods
- [`survkit_contract()`](https://max578.github.io/survkit/reference/survkit_contract.md)
  : Describe the registry conformance contract
- [`survkit_validate_method()`](https://max578.github.io/survkit/reference/survkit_validate_method.md)
  : Validate a registered method against the contract

## Composition

Emission to the ensemble-manifest contract.

- [`as_orchestra_manifest.survkit`](https://max578.github.io/survkit/reference/as_orchestra_manifest.survkit.md)
  : Emit survkit results as orchestra manifests
- [`as_survkit_manifest()`](https://max578.github.io/survkit/reference/as_survkit_manifest.md)
  : Emit an ensemble manifest from a fitted model
- [`survkit_manifest()`](https://max578.github.io/survkit/reference/survkit_manifest.md)
  : Represent an ensemble-manifest emission

## Refusals

The typed result returned when a method declines to answer.

- [`survkit_refusal()`](https://max578.github.io/survkit/reference/survkit_refusal.md)
  : A classed refusal from the small-sample power gate
- [`is_survkit_refusal()`](https://max578.github.io/survkit/reference/is_survkit_refusal.md)
  : Is an object a survkit power-gate refusal?
