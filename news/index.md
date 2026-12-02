# Changelog

## survkit 0.2.2

- The README introduces the package as it now stands: installation from
  r-universe, a worked example on `veteran` (a Cox fit, a standardised
  restricted mean survival time contrast and a pseudo-observation
  regression) and a table of the functions.
- DESCRIPTION has a new Title, and its Description names the optional
  modelling packages and cites Grambsch and Therneau (1994). The
  citation entry carries the new Title.
- “Getting started” vignette: the triangulation section describes the
  flag introduced in 0.2.0 (spread in Kaplan-Meier standard errors),
  where its plot had drawn the band from the 0.1.0 rule (relative
  spread). The text beside the Kaplan-Meier plot by age group now
  matches the plot (the curves cross, and the log-rank p-value is 0.39),
  and the cumulative incidence plot labels its time axis in months.
- The help pages for [`predict()`](https://rdrr.io/r/stats/predict.html)
  on a fit and for the orchestra manifest methods describe their
  arguments in the text. They had an argument list without a usage
  section, which R-devel’s check reports.
- cmprsk is no longer in Suggests: no code, test or vignette used it.
- No change to code, tests or results.

## survkit 0.2.1

- DESCRIPTION gains `Remotes: max578/orchestraManifest`, so installers
  that resolve Suggests from GitHub (pak, remotes) find the
  orchestraManifest package. No change to code, tests or results;
  0.2.0’s estimates stand.

## survkit 0.2.0

The causal survival estimands arrive: arm contrasts that do not rest on
proportional hazards, competing risks, pseudo-observations, and planted
data with known truths. Every new function is tested against a reference
survkit did not produce (survival’s own estimators, closed forms, or a
second route).

### Breaking changes

- [`survkit_triangulate()`](https://max578.github.io/survkit/reference/survkit_triangulate.md)
  now compares every method on one estimand. With `newdata = NULL` the
  model-based fits are standardised over the sample and compared with
  the marginal Kaplan-Meier estimate; with a one-row `newdata` the
  comparison is conditional and Kaplan-Meier is dropped with a warning.
  In 0.1.0 Weibull was evaluated at the covariate means (0/1 columns at
  their mean), Cox with 0/1 columns at 0, and Kaplan-Meier marginally,
  so the flag fired on correctly specified models (false-flag rate 0.72
  at log hazard ratio -1 in the diagnosis design; 0.000 now).
  `threshold` now counts standard errors of the Kaplan-Meier estimate
  (default 2) instead of a relative spread (0.10). The result gains
  `estimand`, and the disagreement table gains `scale_se` and
  `spread_se`. The flag rarely fires on misspecified hazards either,
  which the help now states.

### New features

- [`survkit_logrank()`](https://max578.github.io/survkit/reference/survkit_logrank.md):
  the log-rank test, optionally stratified.
- [`survkit_ph_check()`](https://max578.github.io/survkit/reference/survkit_ph_check.md):
  the Grambsch-Therneau test of proportional hazards for each term, and
  the hazard ratio in time windows.
- [`survkit_contrast()`](https://max578.github.io/survkit/reference/survkit_contrast.md):
  survival at given times and restricted mean survival time (RMST) by
  arm, and their differences from a reference arm; standardised over the
  sample for Cox, parametric, spline and cure fits (with the
  cured-fraction contrast for cure fits), unadjusted for Kaplan-Meier.
  Intervals by the delta method (Kaplan-Meier) or a seeded bootstrap
  within arm.
- [`survkit_cr_contrast()`](https://max578.github.io/survkit/reference/survkit_cr_contrast.md):
  cumulative incidence of a cause and time lost to it, by arm, from the
  Aalen-Johansen estimator or standardised from cause-specific Cox
  models.
- [`survkit_pseudo()`](https://max578.github.io/survkit/reference/survkit_pseudo.md):
  pseudo-observations for survival, RMST, cumulative incidence and time
  lost, regressed on arm and covariates with a sandwich (HC0) variance.
- [`survkit_split()`](https://max578.github.io/survkit/reference/survkit_split.md)
  and
  [`survkit_from_hazard_draws()`](https://max578.github.io/survkit/reference/survkit_from_hazard_draws.md):
  a piecewise-exponential Poisson layout, and draws of interval hazards
  turned into draws of standardised survival, RMST, cumulative incidence
  and time lost.
- [`survkit_simulate()`](https://max578.github.io/survkit/reference/survkit_simulate.md):
  recurrence and death planted on a data set’s arms and covariates
  (piecewise-constant rates, fading and covariate-dependent arm effects,
  administrative censoring), with each estimand’s true value computed by
  exact integration and by Monte Carlo.
- `as_orchestra_manifest()` methods (with orchestraManifest installed)
  for fits, contrasts, triangulations, refusals and the legacy
  `survkit_manifest`.
- [`survkit_ic()`](https://max578.github.io/survkit/reference/survkit_ic.md):
  AIC and BIC across fits, labelled by likelihood type.
- [`survkit_stack()`](https://max578.github.io/survkit/reference/survkit_stack.md):
  several event types per subject stacked for a marginal Cox model with
  `strata(etype)` and a cluster identifier.
- Analysis functions refuse with typed conditions (class
  `survkit_refusal_<reason>`, `survkit_refusal`, `orchestra_refusal`).
- New vignette: a worked example on `veteran` and `mgus2`.

### Bug fixes

- [`print()`](https://rdrr.io/r/base/print.html) on a
  `survkit_triangulation` printed a bare list under S7 1.0.0; every S3
  print method is now registered against base `print`.
- [`survkit_triangulate()`](https://max578.github.io/survkit/reference/survkit_triangulate.md)
  kept only the first row when a model had only factor covariates;
  standardisation removes the case.

### Other changes

- The package has a logo.
- README lists related packages and carries an r-universe badge.
- CI runs lintr (report-only).
- Suggests gains orchestraManifest (from max578.r-universe.dev) and
  sandwich.

## survkit 0.1.0

First public release. The registry-dispatched facade of the development
scaffold gains its value layer: the decision-relevant estimands and the
cross-method consistency checks that make survkit a methodology rather
than a wrapper.

### Breaking changes

- [`survkit_tidy()`](https://max578.github.io/survkit/reference/survkit_tidy.md)
  no longer exponentiates a parametric fit’s baseline parameters into a
  meaningless ratio, and it now labels each covariate effect by scale.
  The output gains a `component` column (`"covariate"` / `"auxiliary"`)
  and a `ratio_type` column (`"HR"` / `"TR"` / `"OR"` / probit).

  ``` r

  # before: shape and scale were listed as covariates with a bogus "ratio"
  #   term  estimate  ratio
  #   scale 6.27      531.0        <- exponentiated log-scale intercept
  #   sex   0.38      1.47         <- a time ratio, unlabelled

  # after: auxiliaries are separated, covariates carry their ratio type
  #   term  component  estimate  ratio_type  ratio
  #   scale auxiliary  6.27      <NA>        NA
  #   sex   covariate  0.38      TR          1.47
  ```

- [`survkit_curve()`](https://max578.github.io/survkit/reference/survkit_curve.md)
  returns its predicted quantity in a column named `value` (was
  `survival`), because the function now predicts hazard, cumulative
  hazard and quantiles as well as survival.

### New features

- [`survkit_triangulate()`](https://max578.github.io/survkit/reference/survkit_triangulate.md)
  fits the same data under several methods and reads their relative
  spread on the restricted mean (and, optionally, survival at a
  landmark) as a model-misspecification signal.
- [`survkit_rmst()`](https://max578.github.io/survkit/reference/survkit_rmst.md)
  computes the restricted mean survival time to a horizon, with the
  backend’s interval for parametric fits and the survival package’s
  standard error for Cox-family and non-parametric fits.
- [`survkit_cuminc()`](https://max578.github.io/survkit/reference/survkit_cuminc.md)
  gives the Aalen-Johansen cumulative incidence of each competing event.
- [`survkit_score()`](https://max578.github.io/survkit/reference/survkit_score.md)
  scores predictions with Harrell’s concordance and the
  inverse-probability-of-censoring-weighted Brier score and its index of
  prediction accuracy.
- [`survkit_contract()`](https://max578.github.io/survkit/reference/survkit_contract.md)
  and
  [`survkit_validate_method()`](https://max578.github.io/survkit/reference/survkit_validate_method.md)
  expose and check the registry conformance contract every `fit` closure
  must honour.
- New methods in the registry: `km` (Kaplan-Meier / Nelson-Aalen
  non-parametric baseline) and `cox_ridge` (ridge-penalised Cox for the
  few-events regime).
- [`survkit_curve()`](https://max578.github.io/survkit/reference/survkit_curve.md)
  gains a `type` argument (`"survival"`, `"hazard"`, `"cumhaz"`,
  `"quantile"`).
- [`as_survkit_manifest()`](https://max578.github.io/survkit/reference/as_survkit_manifest.md)
  now emits a genuine per-draw survival ensemble for parametric, spline
  and cure fits (the draws and the survival share one sample);
  Cox-family fits emit the maximum-likelihood curve marked `draw = 0`.
- [`survkit()`](https://max578.github.io/survkit/reference/survkit.md)
  gains an `on_underpowered = c("warn", "abstain")` argument. `"warn"`
  preserves the historical behaviour (fit anyway, with a warning);
  `"abstain"` declines to fit an under-powered model and instead returns
  a \[survkit_refusal()\] – a typed, classed token
  (`c("survkit_refusal", "orchestra_refusal", "error", "condition")`)
  recognisable to a leader-side gate via `is_orchestra_decline()`,
  rather than a bare [`warning()`](https://rdrr.io/r/base/warning.html)
  plus a fitted model regardless of the power gate’s verdict.

### Minor improvements and fixes

- The power gate returns `"unknown"` for a multi-state (competing-risks)
  response rather than pooling the competing events into one misleading
  count.
- Cox-family fits retain their model frame (`model = TRUE`), so survival
  curves and scoring on new data work reliably.
- `survkit_fit` carries `ratio_type` and `aux_pars` so the tidier can
  separate covariate effects from baseline parameters for any backend.

### Documentation

- Vignette (*Getting started with survkit*) gains three figures with
  captions and interpretive prose: a Kaplan-Meier curve by age group, a
  stacked cumulative-incidence plot for the competing-risks example, and
  a “triangulation fan” plotting each method’s restricted mean survival
  time against the disagreement band. It also states the governing
  equations for the events-per-variable gate, the restricted mean
  survival time and the IPCW Brier score, each with its source citation,
  and rewords the triangulation section so it no longer asserts that a
  flagged disagreement proves model misspecification (it can also arise
  from comparing different estimands, which the vignette now says
  explicitly).
- `README.md` leads with the package’s purpose in the first lines, and
  every code snippet is now self-contained and runnable end-to-end on
  [`survival::lung`](https://rdrr.io/pkg/survival/man/lung.html) /
  [`survival::mgus2`](https://rdrr.io/pkg/survival/man/mgus2.html) (the
  Fine-Gray, small-sample-gate and scoring snippets previously
  referenced undefined objects).
- Roxygen: several `@title`s rewritten as sentences/imperatives rather
  than noun phrases (`survkit_power`, `survkit_fit`, `survkit_manifest`,
  `survkit_contract`, `survkit_cuminc`, `survkit_rmst`,
  `survkit_curve`); `@examples` added for `survkit_fit`,
  `survkit_manifest` and the `predict` method on a fit (previously
  undocumented by example); `@references` added to `survkit_power` and
  `survkit_score`; governing-equation `@details` added to `survkit_rmst`
  and `survkit_score`.
