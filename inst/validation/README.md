# Numerical validation

This directory holds the evidence behind survestimand's numerical results:

- `scenarios.yaml`, the scenario registry (validation tier V2)
- `results/<id>.csv`, one file per scenario, with the columns `quantity`,
  `value` (computed by survestimand) and `oracle` (computed another way), one
  row per compared number
- `execution_grid/`, the execution grid of degenerate and extreme inputs,
  which has its own documentation there.

Nothing here is read by package code or rebuilt at check time.

## What the scenarios check

Each scenario compares numbers from survestimand with numbers from an oracle
that survestimand does not call:

| Class | Oracle | Scenarios |
|---|---|---|
| M-A | Closed form | exponential contrasts, `sest_rmst()`, piecewise-exponential draws, `sest_simulate()` truths, the three metamorphic invariances |
| M-B | A second derivation written in the generator | Kaplan-Meier loop, Breslow standardisation, cure-model formulas, numerical integration, interval totals, log-rank sums |
| M-D | An established package on the same data | survival, flexsurv, riskRegression, cmprsk, etm, pseudo, sandwich |
| M-E | Simulation with a known truth | null recovery, large-sample Aalen-Johansen, an independent Monte Carlo, the two coverage studies |

Every exported estimand function is covered: `sest_contrast()` (Kaplan-Meier,
Cox, Weibull, exponential and cure fits), `sest_rmst()`, `sest_cuminc()`,
`sest_cr_contrast()` (Aalen-Johansen and cause-specific Cox),
`sest_pseudo()`, `sest_from_hazard_draws()`, `sest_split()`,
`sest_simulate()`, `sest_logrank()`, `sest_ph_check()`, `sest_score()`,
`sest_tidy()` and `sest_ic()`.

## Regenerating the results

From the package root, with survestimand installed:

```sh
Rscript tools/validation_scenarios.R
```

The script rewrites every file in `results/` and prints one line per scenario:
the largest absolute and relative difference, the tolerance from
`scenarios.yaml`, and whether the row passes. Naming scenario ids after the
script name runs only those. The release gate (`check_scenarios.R`, run from
the package root) reads the cached files and compares each at its row's
tolerance.

The oracle packages are needed only by the generator and are not
dependencies of survestimand.

## Tolerances

Rows use the default of their tolerance class (`point_direct`, relative
1e-8) unless the row states a `tolerance` and a `tolerance_rationale`. Each
override comes from a measured property of the oracle, never from a
difference in survestimand's own estimate:

| Scenario | Tolerance | Mechanism | Measured |
|---|---|---|---|
| `cure-standardised-n400-handrolled` | 1e-6 | flexsurv integrates the cure survival curve numerically at the default `integrate()` accuracy | 4.2e-8 relative on the RMST rows |
| `cr-aalen-johansen-n20000-closed-form` | 0.07 | sampling error at n = 20,000 | 0.020, largest z 2.0 |
| `pseudo-rmst-veteran-pseudomean` | 1e-3 | infinitesimal jackknife (survestimand) against the exact jackknife (pseudo), with tied times | 2.7e-4 |
| `pseudo-survival-n200-pseudosurv` | 2e-3 | the same, with censoring before the horizon | 8.4e-4 |
| `score-tied-veteran-riskregression` | 1e-3 | at a tied time, riskRegression removes events from the censoring risk set before censorings, survestimand keeps them in it | 3.5e-4 |
| `simulate-piecewise-independent-mc` | 5e-3 | Monte Carlo error of 400,000 draws per arm | 1.4e-3, largest z 1.9 |
| `null-recovery-km-n200` | 0.01 absolute | three Monte Carlo errors of the mean of 500 replicates | 0.0018 |
| `null-recovery-km-n2000` | 0.005 absolute | three Monte Carlo errors of the mean of 200 replicates | 0.0018 |
| coverage rows | 0.0142 | Wilson 95 per cent half-width at 1,000 simulations | 0.0032 |

The measured column is the gate's mean relative difference unless it says
otherwise. On data without tied times and with no censoring before the
horizon, the infinitesimal and exact jackknife agree to 1e-13, and so do the
two censoring conventions of the Brier score.

## Coverage

Both studies use the same 1,000 two-arm exponential datasets (n = 200, rate
0.1, hazard ratio 0.7, censoring rate 0.05, seeds 40001 to 41000). The truth
is the analytic difference in restricted mean survival to 5, 0.2840.

| Interval | Coverage | Wilson 95 per cent interval |
|---|---|---|
| `sest_pseudo(type = "rmst")`, sandwich | 0.953 | 0.938 to 0.965 |
| `sest_contrast()`, Kaplan-Meier delta | 0.953 | 0.938 to 0.965 |

The two intervals agree to about 0.001 on each dataset, so they cover on the
same 953 datasets and are not two independent checks of calibration.

## Seeds

Every simulated dataset is built with a literal seed, given in the row's
`params`. Seeds are set through a helper that restores the caller's
random-number state. Public data come from survival: `veteran` and `mgus2`.

## Provenance of the cached results

- Run date: 2026-12-03, run time 17 seconds on one core.
- R 4.6.1 (2026-06-24), platform aarch64-apple-darwin23, macOS 26.7.1.
- BLAS: the reference BLAS shipped with R (`libRblas.0.dylib`), LAPACK
  3.12.1.
- survestimand 0.1.0, survival 3.8.11, flexsurv 2.3.2, flexsurvcure 1.3.3,
  riskRegression 2026.3.11, prodlim 2026.3.11, cmprsk 2.2.12, etm 1.1.2,
  pseudo 1.4.3, sandwich 3.1.3, yaml 2.3.12.

The degenerate-shape row of the registry points at the execution grid's
ledger, `execution_grid/ledger.csv`, and is checked from that file.
