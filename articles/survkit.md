# Getting started with survkit

`survkit` gives one interface over the established survival stack. You
choose a method by name; the toolkit picks the backend, runs a
small-sample power check, and hands back a single typed object that
prints, summarises, predicts and tidies the same way regardless of which
estimator produced it.

``` r

library(survkit)
```

This vignette covers fitting, prediction and the summaries of a single
fit. The second vignette, *Arm contrasts, competing risks and
manifests*, covers the comparison of two arms.

## What can it fit?

The method registry is the catalogue. Each row is an estimator;
`available` reports whether its backend is installed.

``` r

survkit_methods()
#>               method          kind      backend available
#> 1      andersen_gill     recurrent     survival      TRUE
#> 2     cause_specific     competing     survival      TRUE
#> 3                cox           cox     survival      TRUE
#> 4          cox_ridge           cox     survival      TRUE
#> 5               cure          cure flexsurvcure      TRUE
#> 6        exponential    parametric     flexsurv      TRUE
#> 7          fine_gray     competing     survival      TRUE
#> 8            frailty       frailty        coxme      TRUE
#> 9              gamma    parametric     flexsurv      TRUE
#> 10 generalized_gamma    parametric     flexsurv      TRUE
#> 11          gompertz    parametric     flexsurv      TRUE
#> 12 interval_censored      interval      icenReg      TRUE
#> 13                km nonparametric     survival      TRUE
#> 14       loglogistic    parametric     flexsurv      TRUE
#> 15         lognormal    parametric     flexsurv      TRUE
#> 16            spline        spline     flexsurv      TRUE
#> 17           weibull    parametric     flexsurv      TRUE
#>                                                         note
#> 1                            recurrent events, Andersen-Gill
#> 2                     competing risks, cause-specific hazard
#> 3                                   Cox proportional hazards
#> 4  ridge-penalised Cox (shrinkage for the few-events regime)
#> 5                      mixture cure model (optional backend)
#> 6                  parametric AFT, flexsurvreg(dist = 'exp')
#> 7                 competing risks, Fine-Gray subdistribution
#> 8                         mixed-effects Cox / shared frailty
#> 9                parametric AFT, flexsurvreg(dist = 'gamma')
#> 10            parametric AFT, flexsurvreg(dist = 'gengamma')
#> 11            parametric AFT, flexsurvreg(dist = 'gompertz')
#> 12           interval-censored regression (optional backend)
#> 13       Kaplan-Meier / Nelson-Aalen non-parametric baseline
#> 14              parametric AFT, flexsurvreg(dist = 'llogis')
#> 15               parametric AFT, flexsurvreg(dist = 'lnorm')
#> 16                            Royston-Parmar flexible spline
#> 17             parametric AFT, flexsurvreg(dist = 'weibull')
```

## A first fit

A Weibull accelerated-failure-time model on the lung-cancer data:

``` r

fit <- survkit(survival::Surv(time, status) ~ age + sex, survival::lung,
               method = "weibull")
fit
#> <survkit_fit> method = weibull (parametric, via flexsurv)
#>   n = 228   events = 165
#>   power: ok (82.5 events/predictor)
#>   coefficients:
#>   shape   scale     age     sex 
#>  0.2823  6.2749 -0.0123  0.3821
```

[`survkit_tidy()`](https://max578.github.io/survkit/reference/survkit_tidy.md)
gives the coefficient table with ratios and confidence intervals;
[`survkit_curve()`](https://max578.github.io/survkit/reference/survkit_curve.md)
gives predicted survival on a time grid.

``` r

survkit_tidy(fit)
#>    term component    estimate   std_error ratio_type     ratio  conf_low
#> 1 shape auxiliary  0.28229534 0.061883272       <NA>        NA        NA
#> 2 scale auxiliary  6.27485306 0.481366950       <NA>        NA        NA
#> 3   age covariate -0.01225703 0.006957472         TR 0.9878178 0.9744389
#> 4   sex covariate  0.38208514 0.127476840         TR 1.4653368 1.1413767
#>   conf_high
#> 1        NA
#> 2        NA
#> 3  1.001380
#> 4  1.881248
survkit_curve(fit, times = c(100, 300, 500))
#>   time     value profile
#> 1  100 0.8618418       1
#> 2  300 0.5282034       1
#> 3  500 0.2846043       1
```

## Switching method, same interface

The Cox proportional-hazards fit reads the same and tidies the same:

``` r

cox <- survkit(survival::Surv(time, status) ~ age + sex, survival::lung,
               method = "cox")
survkit_tidy(cox)
#>   term component    estimate   std_error ratio_type    ratio  conf_low
#> 1  age covariate  0.01704533 0.009223273         HR 1.017191 0.9989686
#> 2  sex covariate -0.51321852 0.167457962         HR 0.598566 0.4310936
#>   conf_high
#> 1 1.0357467
#> 2 0.8310985
```

## The small-sample gate

Survival models identify from events, not rows. Peduzzi et al.’s
events-per-variable (EPV) heuristic –
``` math
\mathrm{EPV} = \dfrac{\text{number of events}}{\text{number of predictors}},
```
with $`\mathrm{EPV} \geq 10`$ as the conventional floor – is the
standard guard against coefficients and standard errors that cannot be
trusted from too few failures. On a small subset the gate flags the fit
as under-powered:

``` r

small <- survival::lung[1:25, ]
survkit_power(survival::Surv(time, status) ~ age + sex + ph.ecog, small)
#> $n
#> [1] 24
#> 
#> $n_events
#> [1] 22
#> 
#> $n_predictors
#> [1] 3
#> 
#> $events_per_variable
#> [1] 7.333333
#> 
#> $min_epv
#> [1] 10
#> 
#> $underpowered
#> [1] TRUE
#> 
#> $verdict
#> [1] "underpowered"
#> 
#> $advice
#> [1] "only 7.3 events per predictor (< 10): coefficients and standard errors are unreliable -- prefer a simpler model, a penalised fit, or abstain."
```

[`survkit()`](https://max578.github.io/survkit/reference/survkit.md)
runs this automatically and warns, so you can simplify, penalise, or
abstain rather than trust over-fit estimates.

## Visualising a fit

The Kaplan-Meier curves show what a single hazard ratio or time ratio
would summarise. Here the lung-cancer patients are split at the median
age:

``` r

lung2 <- survival::lung
lung2$age_group <- factor(ifelse(lung2$age >= stats::median(lung2$age),
                                 "older", "younger"),
                          levels = c("younger", "older"))
km_fit <- survival::survfit(survival::Surv(time, status) ~ age_group, lung2)
plot(km_fit, col = c("#1b9e77", "#d95f02"), lwd = 2, conf.int = TRUE,
    xlab = "Days", ylab = "Survival probability",
    main = "Kaplan-Meier survival by age group")
legend("bottomleft", legend = levels(lung2$age_group),
      col = c("#1b9e77", "#d95f02"), lwd = 2, bty = "n")
```

![Kaplan-Meier survival by age group in the lung-cancer data, with
pointwise 95 percent confidence bands. The older group does worse in the
first 150 days; from about 200 days the two curves run close
together.](survkit_files/figure-html/fig-km-1.png)

Kaplan-Meier survival by age group in the lung-cancer data, with
pointwise 95 percent confidence bands. The older group does worse in the
first 150 days; from about 200 days the two curves run close together.

The older group’s survival falls faster in the first 150 days, after
which the curves come together and cross. The log-rank test does not
separate the groups:

``` r

survkit_logrank(survival::Surv(time, status) ~ age_group, lung2)
#> <survkit_logrank>
#>    group   n observed expected o_minus_e
#>  younger 106       73    78.49     -5.49
#>    older 122       92    86.51      5.49
#> 
#>   chi-squared = 0.7361 on 1 df, p = 0.3909
```

A single hazard ratio for age group would average an early difference
with a later absence of one.

## Competing risks

With a multi-state response (the event is a factor whose first level is
censoring), the Fine-Gray subdistribution hazard is one call:

``` r

mg <- survival::mgus2
mg$etime <- with(mg, ifelse(pstat == 1, ptime, futime))
mg$event <- with(mg, factor(ifelse(pstat == 1, "pcm",
                            ifelse(death == 1, "death", "censor")),
                            levels = c("censor", "pcm", "death")))
fg <- survkit(survival::Surv(etime, event) ~ age + sex, mg,
              method = "fine_gray", cause = "pcm")
survkit_tidy(fg)
#>   term component    estimate   std_error ratio_type     ratio  conf_low
#> 1  age covariate -0.01730171 0.005528135         HR 0.9828471 0.9722555
#> 2 sexM covariate -0.25975679 0.181707036         HR 0.7712391 0.5401567
#>   conf_high
#> 1 0.9935541
#> 2 1.1011801
```

## Cumulative incidence

For competing risks the Aalen-Johansen cumulative incidence of each
event is one call, and it accounts for the competing event rather than
treating it as censoring:

``` r

ci <- survkit_cuminc(survival::Surv(etime, event) ~ 1, mg)
head(ci)
#>   time group cause         cif      cif_se
#> 1    1   all   pcm 0.000000000 0.000000000
#> 2    2   all   pcm 0.001446164 0.001021853
#> 3    3   all   pcm 0.001446164 0.001021853
#> 4    4   all   pcm 0.002169246 0.001251056
#> 5    5   all   pcm 0.002892329 0.001444071
#> 6    6   all   pcm 0.003615411 0.001613935
```

Stacking the two causes’ cumulative incidence shows how much of the
total event probability each accounts for at any time, and confirms that
the two curves sum to a proper (non-decreasing, bounded) overall failure
probability:

``` r

pcm <- ci[ci$cause == "pcm", c("time", "cif")]
death <- ci[ci$cause == "death", c("time", "cif")]
grid_t <- sort(unique(c(pcm$time, death$time)))
pcm_y <- stats::approx(pcm$time, pcm$cif, xout = grid_t, method = "constant",
                       rule = 2)$y
death_y <- stats::approx(death$time, death$cif, xout = grid_t,
                         method = "constant", rule = 2)$y
plot(grid_t, pcm_y + death_y, type = "s", col = "#7570b3", lwd = 2,
    xlab = "Months", ylab = "Cumulative incidence",
    main = "Stacked cumulative incidence: pcm and death",
    ylim = c(0, max(pcm_y + death_y)))
lines(grid_t, pcm_y, type = "s", col = "#1b9e77", lwd = 2)
legend("topleft", legend = c("pcm", "pcm + death"),
      col = c("#1b9e77", "#7570b3"), lwd = 2, bty = "n")
```

![Aalen-Johansen cumulative incidence of plasma-cell malignancy (pcm)
and death, stacked so the top line is the probability of either event.
Most events are deaths; the cumulative incidence of pcm stays below
0.2.](survkit_files/figure-html/fig-cif-1.png)

Aalen-Johansen cumulative incidence of plasma-cell malignancy (pcm) and
death, stacked so the top line is the probability of either event. Most
events are deaths; the cumulative incidence of pcm stays below 0.2.

## Decision-relevant summaries

The restricted mean survival time (RMST) to a horizon $`\tau`$ is the
area under the survival curve on $`[0, \tau]`$,
``` math
\mathrm{RMST}(\tau) = \int_0^{\tau} S(t)\,dt,
```
a summary that stays defined when the median is never reached:

``` r

km <- survkit(survival::Surv(time, status) ~ 1, survival::lung, method = "km")
survkit_rmst(km, tau = 365)
#>   tau group     rmst       se conf_low conf_high
#> 1 365   all 263.2219 7.798859 247.9364  278.5073
```

Predictions can be scored for discrimination and calibration. The
concordance index, the censoring-weighted (IPCW) Brier score, and its
index of prediction accuracy are returned together. The Brier score at
horizon $`t`$ weights each subject by the inverse probability of *not*
being censored by $`t`$,
``` math
BS(t) = \frac{1}{n}\sum_{i=1}^n \left[
  \frac{\big(0-\hat S(t\mid x_i)\big)^2}{\hat G(T_i)}\,
  \mathbf{1}(T_i \leq t,\ \delta_i = 1) +
  \frac{\big(1-\hat S(t\mid x_i)\big)^2}{\hat G(t)}\,
  \mathbf{1}(T_i > t) \right],
```
where $`\hat S`$ is the predicted survival probability and $`\hat G`$ is
the Kaplan-Meier estimator of the censoring distribution (Graf et
al. 1999); the index of prediction accuracy,
$`IPA(t) = 1 - BS(t)/BS_0(t)`$, rescales against a covariate-free
reference $`BS_0`$:

``` r

survkit_score(cox, survival::lung, times = c(200, 400, 600))
#>   time   cindex     brier        ipa
#> 1  200 0.602853 0.2094928 0.03700922
#> 2  400 0.602853 0.2318152 0.01245320
#> 3  600 0.602853 0.1646295 0.01890319
```

## Triangulating across methods

[`survkit_triangulate()`](https://max578.github.io/survkit/reference/survkit_triangulate.md)
fits the same model under several methods and compares them on one
quantity: the restricted mean survival time of the whole sample, with
each model-based fit standardised over the rows of the data. The methods
are flagged when the spread of their estimates exceeds `threshold`
standard errors of the Kaplan-Meier estimate (default 2).

``` r

tri <- survkit_triangulate(survival::Surv(time, status) ~ age + sex,
                           survival::lung,
                           methods = c("weibull", "cox", "km"), tau = 500)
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

In the plot the shaded band is as wide as the flag threshold and centred
on the midpoint of the estimates. The methods are flagged when they
cannot all fit inside it.

``` r

est <- tri$rmst$rmst
mid <- mean(range(est))
half <- tri$threshold *
  tri$disagreement$scale_se[tri$disagreement$quantity == "rmst"] / 2
plot(seq_along(est), est, type = "n", xaxt = "n", xlab = "Method",
     ylab = "RMST (days)", xlim = c(0.5, length(est) + 0.5),
     ylim = mid + c(-1.5, 1.5) * half,
     main = sprintf("RMST to %g days by method", tri$tau))
rect(0.5, mid - half, length(est) + 0.5, mid + half,
     col = grDevices::adjustcolor("#7570b3", alpha.f = 0.15), border = NA)
abline(h = mid, lty = 2, col = "#7570b3")
points(seq_along(est), est, pch = 19, cex = 1.4, col = "#1b9e77")
axis(1, at = seq_along(est), labels = tri$rmst$method)
```

![Restricted mean survival time to 500 days under three methods. The
shaded band is two Kaplan-Meier standard errors wide; all three
estimates fall inside it, so the methods are not
flagged.](survkit_files/figure-html/fig-fan-1.png)

Restricted mean survival time to 500 days under three methods. The
shaded band is two Kaplan-Meier standard errors wide; all three
estimates fall inside it, so the methods are not flagged.

Agreement on this quantity does not show that a model is right:
standardised Weibull and Cox fits estimate the marginal restricted mean
well even when their hazard model is wrong.
[`survkit_ph_check()`](https://max578.github.io/survkit/reference/survkit_ph_check.md)
tests the shape of the hazard.

## Extending the toolkit

Adding a method is one registry call; the public interface does not
change.

``` r

survkit_register("exp_survreg", kind = "parametric", backend = "survival",
  fit = function(formula, data, ...) {
    raw <- survival::survreg(formula, data = data, dist = "exponential", ...)
    list(raw = raw, coef = coef(raw), vcov = vcov(raw),
         loglik = as.numeric(logLik(raw)), n = nrow(data),
         n_events = NA_integer_, kind = "parametric", backend = "survival")
  })
"exp_survreg" %in% survkit_methods()$method
#> [1] TRUE
```
