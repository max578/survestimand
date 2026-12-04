# Package index

## Fitting

One interface over the survival stack.

- [`survestimand()`](https://max578.github.io/survestimand/reference/survestimand.md)
  : Fit a time-to-event model
- [`sest_fit()`](https://max578.github.io/survestimand/reference/sest_fit.md)
  : Represent a fitted survival model
- [`predict.sest_fit`](https://max578.github.io/survestimand/reference/predict.sest_fit.md)
  : Predict from the raw backend fit
- [`sest_tidy()`](https://max578.github.io/survestimand/reference/sest_tidy.md)
  : Tidy a fitted model into a coefficient table
- [`sest_curve()`](https://max578.github.io/survestimand/reference/sest_curve.md)
  : Predict survival curves for a fit

## Decision-relevant estimands

The quantities a decision turns on.

- [`sest_rmst()`](https://max578.github.io/survestimand/reference/sest_rmst.md)
  : Compute the restricted mean survival time
- [`sest_cuminc()`](https://max578.github.io/survestimand/reference/sest_cuminc.md)
  : Compute cumulative incidence for competing risks

## Arm contrasts and tests

Effects of assignment, competing risks and the trial’s tests.

- [`sest_contrast()`](https://max578.github.io/survestimand/reference/sest_contrast.md)
  : Contrast survival and restricted mean survival between arms
- [`sest_cr_contrast()`](https://max578.github.io/survestimand/reference/sest_cr_contrast.md)
  : Contrast cumulative incidence and time lost to a cause between arms
- [`sest_pseudo()`](https://max578.github.io/survestimand/reference/sest_pseudo.md)
  : Pseudo-observation regression for an arm contrast
- [`sest_logrank()`](https://max578.github.io/survestimand/reference/sest_logrank.md)
  : Log-rank test, optionally stratified
- [`sest_ph_check()`](https://max578.github.io/survestimand/reference/sest_ph_check.md)
  : Check proportional hazards for a Cox fit

## Piecewise-exponential models

From a Poisson layout to standardised survival quantities.

- [`sest_split()`](https://max578.github.io/survestimand/reference/sest_split.md)
  : Split follow-up into intervals for a piecewise-exponential Poisson
  fit
- [`sest_from_hazard_draws()`](https://max578.github.io/survestimand/reference/sest_from_hazard_draws.md)
  : Standardised survival quantities from draws of piecewise-exponential
  hazards

## Simulation

Planted data with known truths.

- [`sest_simulate()`](https://max578.github.io/survestimand/reference/sest_simulate.md)
  : Simulate recurrence and death with known causal truths

## Model comparison and scoring

- [`sest_ic()`](https://max578.github.io/survestimand/reference/sest_ic.md)
  : Compare fits by AIC and BIC
- [`sest_stack()`](https://max578.github.io/survestimand/reference/sest_stack.md)
  : Stack several event types per subject for a marginal Cox model
- [`sest_score()`](https://max578.github.io/survestimand/reference/sest_score.md)
  : Score a fit's predictions
- [`sest_power()`](https://max578.github.io/survestimand/reference/sest_power.md)
  : Assess a fit's small-sample power (events per variable)

## The method registry

The extension point and its contract.

- [`sest_register()`](https://max578.github.io/survestimand/reference/sest_register.md)
  : Register a survival method
- [`sest_methods()`](https://max578.github.io/survestimand/reference/sest_methods.md)
  : List the registered methods
- [`sest_contract()`](https://max578.github.io/survestimand/reference/sest_contract.md)
  : Describe the registry conformance contract
- [`sest_validate_method()`](https://max578.github.io/survestimand/reference/sest_validate_method.md)
  : Validate a registered method against the contract

## Composition

Emission to the ensemble-manifest contract.

- [`as_orchestra_manifest.survestimand`](https://max578.github.io/survestimand/reference/as_orchestra_manifest.survestimand.md)
  : Emit survestimand results as orchestra manifests
- [`as_sest_manifest()`](https://max578.github.io/survestimand/reference/as_sest_manifest.md)
  : Emit an ensemble manifest from a fitted model
- [`sest_manifest()`](https://max578.github.io/survestimand/reference/sest_manifest.md)
  : Represent an ensemble-manifest emission

## Refusals

The typed result returned when a method declines to answer.

- [`sest_refusal()`](https://max578.github.io/survestimand/reference/sest_refusal.md)
  : A classed refusal from the small-sample power gate
- [`is_sest_refusal()`](https://max578.github.io/survestimand/reference/is_sest_refusal.md)
  : Is an object a survestimand power-gate refusal?
