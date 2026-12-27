# Run the bootstrap refits in parallel

Every parametric bootstrap of the package refits a model to simulated
outcomes, at least once per draw. Under a parallel plan of the future
package the refits run on the plan's workers, with the same results.

## Details

Choose the plan before the call and leave it afterwards:


    future::plan(future::multisession, workers = 4)
    summary(fit, bootstrap = TRUE)
    future::plan(future::sequential)

It applies to `summary(bootstrap = TRUE)` and
`summary(df_method = "bootstrap")`
([`summary.maihda_model`](https://hdbt.github.io/MAIHDA/reference/summary.maihda_model.md)),
also when
[`tidy()`](https://hdbt.github.io/MAIHDA/reference/maihda_tidiers.md) or
[`glance()`](https://hdbt.github.io/MAIHDA/reference/maihda_glance.md)
passes them on, to
[`maihda`](https://hdbt.github.io/MAIHDA/reference/maihda.md),
[`calculate_pcv`](https://hdbt.github.io/MAIHDA/reference/calculate_pcv.md),
[`compare_maihda`](https://hdbt.github.io/MAIHDA/reference/compare_maihda.md),
[`compare_maihda_groups`](https://hdbt.github.io/MAIHDA/reference/compare_maihda_groups.md),
[`pcv_importance`](https://hdbt.github.io/MAIHDA/reference/pcv_importance.md)
and
[`maihda_contrasts`](https://hdbt.github.io/MAIHDA/reference/maihda_contrasts.md)
with `bootstrap = TRUE`, and to
[`maihda_proportional_odds_test`](https://hdbt.github.io/MAIHDA/reference/maihda_proportional_odds_test.md).
Without a plan of two or more workers the refits run in your session.

**Results.** The outcomes are simulated in your session. On one computer
the same [`set.seed()`](https://rdrr.io/r/base/Random.html) therefore
gives the same numbers, warnings and messages with any number of
workers, with three exceptions. On a processor with performance and
efficiency cores the last digits, and so a convergence warning, can
differ.
[`maihda_contrasts`](https://hdbt.github.io/MAIHDA/reference/maihda_contrasts.md)
and
[`maihda_proportional_odds_test`](https://hdbt.github.io/MAIHDA/reference/maihda_proportional_odds_test.md)
draw all their random numbers before the first refit, so what you draw
after a call that an interrupt or a handler of yours ended early can
differ. And the workers give R's own warnings in the language your
session had when they started.

**When it pays.** Starting the workers and loading the package there
takes several seconds, and each worker holds a copy of the package and
of the model, a few hundred megabytes of memory. The simulated outcomes
come on top: about 8 bytes for each row and draw in your session (800 MB
for 100,000 rows and 1000 draws), and as much again shared among the
workers. Binomial, count and growth models, whose refits take from
tenths of a second to tens of seconds each, gain most. A Gaussian model
without growth terms refits in a few hundredths of a second and gains
little. Use no more workers than the computer has cores.

**What the workers need.** They need the versions of MAIHDA and lme4
(and of ordinal for
[`maihda_proportional_odds_test`](https://hdbt.github.io/MAIHDA/reference/maihda_proportional_odds_test.md))
that your session has. Only the version numbers are compared, so restart
R after you install a package, and start the plan again. Unless they are
forks of your session (a `multicore` plan), the workers have neither the
functions and objects of your workspace nor the packages you attached.
The refits of a growth model evaluate its formula again, so write
`splines::ns(age, 3)` there, not `ns(age, 3)`; an optimiser of your own,
named in `control`, is out of reach for the refits that use it, which
are those of a growth model and of any model that
[`lme4::refit()`](https://rdrr.io/pkg/lme4/man/refit.html) refits (see
[`summary.maihda_model`](https://hdbt.github.io/MAIHDA/reference/summary.maihda_model.md),
argument `bootstrap`). Refits that a worker cannot do as your session
does run in your session instead, and a message says why.

**Workers in use.** Only free workers get refits, and with fewer than
two the refits run in your session, also with a message. A worker that
has done a future of yours is free once you have asked for its value.
After an interrupt or a time limit
([`setTimeLimit`](https://rdrr.io/r/base/setTimeLimit.html)) end the
plan with `future::plan(future::sequential)` and start it again: the
workers of a `multisession` or `multicore` plan have been stopped. Those
of a cluster of your own (`plan(cluster, workers = cl)`) finish their
refits first, so make that cluster again as well before you use it for
anything else.

Bayesian models (`engine = "brms"`) have posterior intervals and no
bootstrap; `cores` in
[`fit_maihda`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md) or
[`maihda`](https://hdbt.github.io/MAIHDA/reference/maihda.md) runs their
chains in parallel.

## See also

[`summary.maihda_model`](https://hdbt.github.io/MAIHDA/reference/summary.maihda_model.md),
[`calculate_pcv`](https://hdbt.github.io/MAIHDA/reference/calculate_pcv.md)

## Examples

``` r
# \donttest{
if (requireNamespace("future", quietly = TRUE)) {
  fit <- fit_maihda(BMI ~ Age + (1 | Gender:Race), data = maihda_health_data)
  plan_before <- future::plan(future::multisession, workers = 2)
  set.seed(1)
  print(summary(fit, bootstrap = TRUE, n_boot = 200))
  future::plan(plan_before)
}
#> boundary (singular) fit: see help('isSingular')
#> MAIHDA Model Summary
#> ====================
#> 
#> Variance Partition Coefficient (VPC/ICC):
#>   Estimate: 0.0585 [0.0191, 0.1295]
#>   (Bootstrap 95% CI)
#>   (200 successful bootstrap draws; Monte Carlo SE of the bootstrap mean 0.0019)
#> 
#> Variance Components:
#>                  component variance    sd proportion   lower upper
#>   Between-stratum (random)    2.738 1.655    0.05845  0.8634  6.66
#>  Within-stratum (residual)   44.109 6.641    0.94155 41.5324 46.24
#>                      Total   46.847 6.844    1.00000      NA    NA
#>   (Bootstrap 95% percentile intervals of the model's variance parameters)
#> 
#> Fixed Effects (Wald t, 95% intervals):
#>         term estimate       se statistic   df  p_value    lower    upper
#>  (Intercept) 28.03407 0.638267    43.922    9 8.21e-12 26.59021 29.47793
#>          Age  0.01798 0.007276     2.471 2989   0.0135  0.00371  0.03224
#>   df: containment (between-within).
#> 
#> Stratum Estimates (first 10):
#>  stratum stratum_id             label random_effect     se lower_95 upper_95
#>        1          1   male × Hispanic       0.19198 0.6958  -1.1718   1.5557
#>        2          2      male × Black       0.04293 0.5092  -0.9551   1.0410
#>        3          3    female × White      -0.50097 0.2040  -0.9008  -0.1012
#>        4          4  female × Mexican       0.80781 0.6190  -0.4055   2.0211
#>        5          5      male × White       0.27210 0.2094  -0.1383   0.6825
#>        6          6 female × Hispanic      -0.12718 0.6417  -1.3850   1.1306
#>        7          7      male × Other      -2.01516 0.5891  -3.1698  -0.8606
#>        8          8    male × Mexican       0.48681 0.5265  -0.5452   1.5188
#>        9          9    female × Black       3.28539 0.4719   2.3605   4.2102
#>       10         10    female × Other      -2.44370 0.5891  -3.5983  -1.2891
# }
```
