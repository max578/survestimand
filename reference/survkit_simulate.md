# Simulate recurrence and death with known causal truths

Plant an illness-death process onto the arms and covariates of `data`:
recurrence, death without recurrence, and death after recurrence, each
with piecewise-constant baseline rates, arm effects that may fade after
a time and may depend on a covariate, and covariate effects.
Administrative censoring follows. The true value of each estimand is
computed twice, by exact integration and by Monte Carlo, and the two
must agree.

## Usage

``` r
survkit_simulate(
  data,
  arm,
  cuts = numeric(0),
  rates,
  arm_effects = list(),
  covariate_effects = list(),
  arm_modifiers = list(),
  fade_time = NULL,
  fade_factor = 0,
  censor_time,
  times,
  tau,
  reference = NULL,
  seed = 1L,
  n_mc = 1e+06
)
```

## Arguments

- data:

  A data frame holding the arm and the covariates named in the effects.

- arm:

  Name of the arm column.

- cuts:

  Increasing interior cut points of the baseline rates.

- rates:

  A list with numeric vectors `recurrence`, `death` and `death_after`,
  each of length `length(cuts) + 1`: the reference-arm rates at the mean
  covariates.

- arm_effects:

  A list (per transition, any subset) of named numeric log hazard
  ratios, one per non-reference arm level.

- covariate_effects:

  A list (per transition) of named numeric log hazard ratios per unit of
  each covariate column.

- arm_modifiers:

  A list (per transition) of named numeric changes in the arm log hazard
  ratio per unit of each covariate.

- fade_time:

  Time after which arm effects are multiplied by `fade_factor` (`NULL`
  for no fading).

- fade_factor:

  Multiplier of the arm effects after `fade_time`.

- censor_time:

  Administrative censoring time: a single time or one per row of `data`.

- times:

  Landmark times for `os_survival` and `rec_cif`.

- tau:

  Horizon for `os_rmst` and `rec_time_lost`.

- reference:

  Reference arm level (default: the first level).

- seed:

  Integer seed. The caller's random-number state is restored.

- n_mc:

  Monte Carlo draws per arm for the second route.

## Value

A `survkit_simulation` list: `data` (the input with `efs_time`,
`efs_event` (a factor: censor, recurrence, death), `os_time`,
`os_status`), `truth` (data frame of `estimand`, `time`, `arm`,
`reference` (`NA` for arm rows), `exact`, `mc`, `mc_se`, `z`), and the
settings.

## Details

**Model.** States are 0 (alive, no recurrence), 1 (recurrence) and 2
(dead). For subject \\i\\ in arm \\a\\, transition \\q\\ (`recurrence` 0
to 1, `death` 0 to 2, `death_after` 1 to 2) has hazard \$\$h_q(t) =
\lambda\_{qk}\exp\\\gamma_q^\top (z_i - \bar z) + f(t)\\(\beta\_{qa} +
\delta_q^\top (z_i - \bar z))\\\$\$ for \\t\\ in interval \\k\\, where
\\\lambda\_{qk}\\ are the `rates`, \\\gamma_q\\ the `covariate_effects`,
\\\beta\_{qa}\\ the `arm_effects` (zero for the reference arm),
\\\delta_q\\ the `arm_modifiers` (applied to every non-reference arm),
and \\f(t) = 1\\ before `fade_time` and `fade_factor` after it.
Covariates are centred at their sample means. Time is calendar time
since randomisation (a Markov model).

**Estimands**, each arm standardised over the rows of `data` (the effect
of assigning everyone that arm), and each non-reference arm minus the
reference: `os_survival` (overall survival at each of `times`),
`os_rmst` (restricted mean survival to `tau`), `rec_cif` (probability of
recurrence by each of `times`, death without recurrence competing) and
`rec_time_lost` (time lost to recurrence by `tau`, the area under
`rec_cif`).

**Two routes.** The exact route evolves the state probabilities through
each constant-rate piece in closed form and integrates them in closed
form. The Monte Carlo route draws `n_mc` subjects (rows of `data`
sampled with replacement, the same draws and random numbers for every
arm), simulates their uncensored histories, and averages. A route
disagreement beyond five Monte Carlo standard errors is a refusal.

## See also

[`survkit_contrast()`](https://max578.github.io/survkit/reference/survkit_contrast.md),
[`survkit_cr_contrast()`](https://max578.github.io/survkit/reference/survkit_cr_contrast.md),
[`survkit_pseudo()`](https://max578.github.io/survkit/reference/survkit_pseudo.md).

## Examples

``` r
d <- data.frame(arm = factor(rep(c("ctl", "trt"), 100)),
                age = stats::rnorm(200, 60, 10))
sim <- survkit_simulate(d, "arm", cuts = 2,
  rates = list(recurrence = c(0.15, 0.05), death = c(0.02, 0.03),
               death_after = c(0.4, 0.3)),
  arm_effects = list(recurrence = c(trt = -0.4)),
  covariate_effects = list(death = c(age = 0.03)),
  censor_time = 8, times = 5, tau = 5, seed = 1L, n_mc = 1e5)
sim$truth
#>         estimand time arm reference       exact         mc        mc_se
#> 1    os_survival    5 ctl      <NA>  0.68746220  0.6875100 0.0014657495
#> 2        os_rmst    5 ctl      <NA>  4.24213865  4.2430323 0.0042648517
#> 3        rec_cif    5 ctl      <NA>  0.34864236  0.3495700 0.0015078895
#> 4  rec_time_lost    5 ctl      <NA>  1.17838187  1.1851174 0.0056532620
#> 5    os_survival    5 trt      <NA>  0.74148980  0.7412200 0.0013849723
#> 6        os_rmst    5 trt      <NA>  4.38041914  4.3811344 0.0039603859
#> 7        rec_cif    5 trt      <NA>  0.25018254  0.2517000 0.0013724030
#> 8  rec_time_lost    5 trt      <NA>  0.83228046  0.8383299 0.0050246952
#> 9    os_survival    5 trt       ctl  0.05402760  0.0537100 0.0007730837
#> 10       os_rmst    5 trt       ctl  0.13828049  0.1381021 0.0013960813
#> 11       rec_cif    5 trt       ctl -0.09845982 -0.0978700 0.0009396401
#> 12 rec_time_lost    5 trt       ctl -0.34610141 -0.3467876 0.0022812994
#>              z
#> 1   0.03261291
#> 2   0.20953692
#> 3   0.61519043
#> 4   1.19144743
#> 5  -0.19480718
#> 6   0.18059133
#> 7   1.10569792
#> 8   1.20393659
#> 9  -0.41082865
#> 10 -0.12780954
#> 11  0.62771259
#> 12 -0.30077161
```
