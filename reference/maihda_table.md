# Canonical MAIHDA results table and ranked-strata table

Assembles the two standard MAIHDA write-up deliverables from a fitted
analysis in one call: (a) a **model-results table** contrasting the null
and adjusted models (intercept, between-stratum variance and SD,
VPC/ICC, the PCV, and – for a binary outcome – the AUC and Median Odds
Ratio), and (b) a **ranked-strata table** ordering the intersectional
strata by their predicted outcome, so the best- and worst-off strata can
be read directly. It introduces no new estimator: the model-results
table reuses the quantities from
[`summary()`](https://rdrr.io/r/base/summary.html) (calling
[`summary()`](https://rdrr.io/r/base/summary.html) itself for a bare
[`fit_maihda`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md)
model), and the ranked-strata table reuses the same stratum predictions
as `plot(type = "predicted")`, so the table agrees exactly with
[`summary()`](https://rdrr.io/r/base/summary.html) and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html).
`include_fixed = TRUE` adds the fixed-effect estimates of the models, as
[`tidy`](https://hdbt.github.io/MAIHDA/reference/maihda_tidiers.md)
returns them.

## Usage

``` r
maihda_table(
  x,
  n_strata = 10L,
  scale = c("response", "link"),
  which = c("adjusted", "null"),
  digits = 3,
  ...,
  include_fixed = FALSE
)
```

## Arguments

- x:

  A `maihda_analysis` from
  [`maihda`](https://hdbt.github.io/MAIHDA/reference/maihda.md) (the
  usual input), or a single `maihda_model` from
  [`fit_maihda`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md).

- n_strata:

  Number of strata to show at each end (top and bottom) in the printed
  ranked-strata table. The returned `$strata` holds all strata (`NULL`
  for a longitudinal fit, whose strata are trajectories rather than
  single ranked values – see `$strata` in Value). Default 10.

- scale:

  Scale for the predicted stratum values: `"response"` (default) or
  `"link"`. For a cumulative (ordinal) model the response scale is the
  expected category score.

- which:

  For a two-model analysis, which model's predictions to rank the strata
  by: `"adjusted"` (default) or `"null"`. Ignored for a
  crossed-dimensions analysis or a single model.

- digits:

  Number of decimal places for the
  [`print()`](https://rdrr.io/r/base/print.html) method. Default 3.

- ...:

  For a `maihda_model` input, additional arguments passed to
  [`summary.maihda_model`](https://hdbt.github.io/MAIHDA/reference/summary.maihda_model.md)
  (e.g. `bootstrap = TRUE`). For a `maihda_analysis` input any further
  argument is an error, since the table shows the summaries
  [`maihda`](https://hdbt.github.io/MAIHDA/reference/maihda.md)
  computed: set `bootstrap`, `n_boot` and `conf_level` there.

- include_fixed:

  If `TRUE`, return the coefficients of the null and the adjusted model,
  or of the one model there is, in `$fixed_effects` and print them. Has
  to be named in full. Default `FALSE`.

## Value

An object of class `maihda_table`: a list with

- models:

  a data frame of the model-results table (statistics in rows; one
  estimate column per model, each with `*_lower`/`*_upper` interval
  columns)

- strata:

  a data frame of all strata ranked by predicted outcome, with `rank`,
  `stratum`, `label`, `n`, the predicted value and its 95% interval, and
  the stratum random effect and its interval (`random_effect`,
  `re_lower`, `re_upper`), all from the model the strata are ranked by
  (`ranked_by`). `NULL` when a single ranked value per stratum is not
  defined – in particular for a longitudinal (growth-curve) fit, whose
  strata are trajectories (see `strata_note`) – or if the stratum
  predictions could not otherwise be computed

- strata_interval:

  which interval `strata`'s predicted values carry: `"joint"` (fixed
  effects and stratum effect together, for every stratum), `"effect"`
  (the stratum effect's own interval), or `"mixed"` (joint where
  available); `NULL` when `strata` is

- strata_crossed:

  `TRUE` when the strata are ranked by a crossed-dimensions model, whose
  predictions and joint intervals also carry the dimension random
  effects

- strata_note:

  a character note explaining why `strata` is `NULL` (e.g. a
  longitudinal fit), or `NULL` when a ranked-strata table was produced

- models_note:

  a character note (or `NULL`) flagging that the PCV was computed from
  maximum-likelihood-refitted between-stratum variances while the
  variance/VPC rows are each model's own (REML) estimate – or from
  REML-type variances (`estimation = "REML"`) while those rows are
  maximum-likelihood estimates – so the PCV need not equal the reduction
  implied by the displayed variance rows; see
  [`calculate_pcv`](https://hdbt.github.io/MAIHDA/reference/calculate_pcv.md)

- fixed_effects:

  only with `include_fixed = TRUE`: a data frame with one row per model
  and coefficient, not rounded. `model` is `"null"` or `"adjusted"`, or
  `"crossed-dimensions"` or `"single"` where there is one model. `term`,
  `estimate`, `std.error`, `statistic`, `df`, `p.value`, `conf.low` and
  `conf.high` are those of `tidy(component = "fixed")`. `conf.level` is
  the level of the interval and `conf.method` its kind: `"Wald"`,
  `"parametric bootstrap"` or `"posterior credible"`, `NA` for a row
  without an interval

- fixed_models, fixed_note:

  only with `include_fixed = TRUE`: the `model` values with their
  display labels, and the note
  [`print()`](https://rdrr.io/r/base/print.html) puts under the fixed
  effects (the intervals' level and kind, the link scale, and a factor
  level without events, see
  [`summary.maihda_model`](https://hdbt.github.io/MAIHDA/reference/summary.maihda_model.md))

- model_keys, model_labels:

  the estimate-column keys and their display labels

- family, engine, mode, scale, ranked_by, n_obs, n_strata_total,
  context_vars:

  metadata used by [`print()`](https://rdrr.io/r/base/print.html)

## Details

The model-results table is mostly numeric and export-ready (e.g.
`write.csv(maihda_table(a)$models, ...)` or pass it to
[`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html)):
statistics are rows, models are columns, and each estimate has
accompanying `*_lower`/`*_upper` columns that hold the
confidence/credible interval when one is available (the intercept's
interval, the VPC bootstrap or posterior interval, and the bootstrap PCV
interval) and `NA` otherwise. The intercept carries the same interval
[`summary()`](https://rdrr.io/r/base/summary.html) reports for it – a
Wald interval for the likelihood engines, a credible interval for brms.
The between-stratum variance carries the interval
[`summary()`](https://rdrr.io/r/base/summary.html) reports for it – a
bootstrap percentile interval when bootstrapped, a credible interval for
brms – and the SD row the square roots of its bounds. The
[`print()`](https://rdrr.io/r/base/print.html) method renders the same
table in the familiar “estimate \[low, high\]” layout.

For a `"crossed-dimensions"` analysis (one model, no null/adjusted pair)
the results table has a single estimate column and gains “Additive
share” / “Interaction share” rows instead of the PCV. For a contextual
cross-classified analysis (`maihda(context = )`) it gains a “Context
share (VPC)” row. A bare
[`fit_maihda`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md)
model is also accepted and yields a single-model table (no PCV).

With `include_fixed = TRUE`, `$fixed_effects` holds the rows of
`tidy(component = "fixed")` for the null and the adjusted model, one
below the other, with the level and the kind of each interval, and
[`print()`](https://rdrr.io/r/base/print.html) shows the models side by
side. `which` does not select among them. A longitudinal analysis has
both of its models there, while its model-results table shows the null
model; where `time` does not start at 0, its term is `.maihda_ctime`,
the time since the first one in the units of `time`. The estimates are
on the scale of the model's link: for a logit link they are log-odds,
and [`exp()`](https://rdrr.io/r/base/Log.html) of `estimate`, `conf.low`
and `conf.high` gives odds ratios. An `engine = "ordinal"` fit has cut
points in place of an intercept; they are in `summary()$thresholds`. The
level is the one
[`maihda`](https://hdbt.github.io/MAIHDA/reference/maihda.md)`(conf_level = )`
was given. For bootstrap p-values and intervals, pass one fitted model:
`maihda_table(a$model_adjusted, df_method = "bootstrap", include_fixed = TRUE)`.

The ranked-strata table ranks every stratum by its model-predicted
outcome (on the `scale` requested), using the same stratum predictions
as `plot(type = "predicted")`: the predicted value carries that view's
95% interval (for an lme4 or brms fit one for the predicted value
itself, with the fixed effects' and the stratum effect's uncertainty
together, and the dimension effects' on a crossed-dimensions fit; for a
WeMix, ordinal or cumulative brms fit the stratum effect's own interval
around the fixed-effect prediction; see
[`plot`](https://hdbt.github.io/MAIHDA/reference/plot.maihda_model.md)),
and the stratum random effect (BLUP) of the same model is reported
alongside it. By default the ranking uses the **adjusted** model, as
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) on the analysis
does: its predictions draw a small stratum toward the value its
dimensions' main effects imply, and its stratum random effect is the
stratum's departure from those additive effects. Set `which = "null"` to
rank by the null model instead, whose stratum random effect is the
stratum's total departure from the overall mean. The full ranked table
is returned in `$strata`; [`print()`](https://rdrr.io/r/base/print.html)
shows the top and bottom `n_strata`.

## See also

[`maihda`](https://hdbt.github.io/MAIHDA/reference/maihda.md),
[`summary.maihda_model`](https://hdbt.github.io/MAIHDA/reference/summary.maihda_model.md),
[`calculate_pcv`](https://hdbt.github.io/MAIHDA/reference/calculate_pcv.md),
[`maihda_discriminatory_accuracy`](https://hdbt.github.io/MAIHDA/reference/maihda_discriminatory_accuracy.md).

## Examples

``` r
# \donttest{
data(maihda_health_data)
a <- maihda(BMI ~ Age + Gender + Race + (1 | Gender:Race), data = maihda_health_data)

tab <- maihda_table(a)
tab                 # printed: model-results table + top/bottom strata
#> MAIHDA Results Table
#> ====================
#> 
#> Engine: lme4 | Family: gaussian | Mode: two-model
#> Observations: 3000 | Strata: 10
#> 
#> Model results:
#>                 Statistic          Null (Model 1)      Adjusted (Model 2)
#>                 Intercept 28.034 [26.590, 29.478] 30.103 [27.199, 33.006]
#>  Between-stratum variance                   2.738                   1.379
#>        Between-stratum SD                   1.655                   1.174
#>                   VPC/ICC                   0.058                   0.030
#>    PCV (null -> adjusted)                                           0.496
#> 
#> Strata ranked by predicted value (adjusted model):
#>  Rank           Stratum    N               Predicted              Stratum RE
#>     1    female × Black  182 32.187 [31.251, 33.123]    1.290 [0.400, 2.180]
#>     2  female × Mexican   99 29.696 [28.457, 30.935]  -0.022 [-1.160, 1.115]
#>     3    male × Mexican  143 29.341 [28.291, 30.390]   0.022 [-0.962, 1.006]
#>     4      male × Black  154 29.185 [28.173, 30.197] -1.290 [-2.245, -0.336]
#>     5      male × White  990 29.163 [28.752, 29.575]    0.600 [0.193, 1.008]
#>     6   male × Hispanic   75 28.887 [27.482, 30.291]   0.301 [-0.957, 1.560]
#>     7 female × Hispanic   91 28.706 [27.415, 29.998]  -0.301 [-1.475, 0.873]
#>     8    female × White 1044 28.435 [28.034, 28.835] -0.600 [-0.997, -0.204]
#>     9      male × Other  111 26.369 [25.191, 27.547]   0.366 [-0.722, 1.455]
#>    10    female × Other  111 26.107 [24.929, 27.286]  -0.366 [-1.455, 0.722]
#>   Predicted intervals cover the fixed effects and the stratum effect together, given the variance estimates; Stratum RE is the adjusted model's stratum BLUP, the departure from the dimensions' additive effects.
#> 
#> Estimates are point values unless a [low, high] interval is shown. In the
#> model results, the intercept interval is the Wald one summary() reports.
#> With bootstrap = TRUE the variance, SD and VPC rows get parametric
#> bootstrap percentile intervals.
tab$models          # the numeric, export-ready results table
#>                  statistic        null null_lower null_upper    adjusted
#> 1                Intercept 28.03406530   26.59021   29.47793 30.10251452
#> 2 Between-stratum variance  2.73828213         NA         NA  1.37921627
#> 3       Between-stratum SD  1.65477555         NA         NA  1.17440039
#> 4                  VPC/ICC  0.05845177         NA         NA  0.03032209
#> 5   PCV (null -> adjusted)          NA         NA         NA  0.49632061
#>   adjusted_lower adjusted_upper
#> 1       27.19856       33.00647
#> 2             NA             NA
#> 3             NA             NA
#> 4             NA             NA
#> 5             NA             NA
tab$strata          # all strata ranked by predicted BMI
#>    rank stratum             label    n predicted predicted_lower
#> 1     1       9    female × Black  182  32.18671        31.25055
#> 2     2       4  female × Mexican   99  29.69605        28.45668
#> 3     3       8    male × Mexican  143  29.34057        28.29138
#> 4     4       2      male × Black  154  29.18538        28.17344
#> 5     5       5      male × White  990  29.16346        28.75224
#> 6     6       1   male × Hispanic   75  28.88663        27.48186
#> 7     7       6 female × Hispanic   91  28.70629        27.41485
#> 8     8       3    female × White 1044  28.43453        28.03396
#> 9     9       7      male × Other  111  26.36876        25.19057
#> 10   10      10    female × Other  111  26.10746        24.92927
#>    predicted_upper random_effect   re_lower   re_upper
#> 1         33.12287    1.29015787  0.4003001  2.1800156
#> 2         30.93543   -0.02217509 -1.1595540  1.1152038
#> 3         30.38975    0.02217509 -0.9618658  1.0062160
#> 4         30.19732   -1.29015787 -2.2446540 -0.3356618
#> 5         29.57467    0.60034566  0.1931667  1.0075247
#> 6         30.29140    0.30121492 -0.9572950  1.5597248
#> 7         29.99773   -0.30121492 -1.4750051  0.8725753
#> 8         28.83510   -0.60034566 -0.9971756 -0.2035157
#> 9         27.54694    0.36642220 -0.7221817  1.4550261
#> 10        27.28565   -0.36642220 -1.4550261  0.7221817

# write.csv(tab$models, "results.csv", row.names = FALSE)

# With the coefficients of both models
tab <- maihda_table(a, n_strata = 3, include_fixed = TRUE)
tab
#> MAIHDA Results Table
#> ====================
#> 
#> Engine: lme4 | Family: gaussian | Mode: two-model
#> Observations: 3000 | Strata: 10
#> 
#> Model results:
#>                 Statistic          Null (Model 1)      Adjusted (Model 2)
#>                 Intercept 28.034 [26.590, 29.478] 30.103 [27.199, 33.006]
#>  Between-stratum variance                   2.738                   1.379
#>        Between-stratum SD                   1.655                   1.174
#>                   VPC/ICC                   0.058                   0.030
#>    PCV (null -> adjusted)                                           0.496
#> 
#> Fixed effects:
#>          Term          Null (Model 1)      Adjusted (Model 2)
#>   (Intercept) 28.034 [26.590, 29.478] 30.103 [27.199, 33.006]
#>           Age    0.018 [0.004, 0.032]    0.018 [0.003, 0.032]
#>    Gendermale                          -0.453 [-2.734, 1.827]
#>  RaceHispanic                          -1.803 [-5.507, 1.901]
#>   RaceMexican                          -1.092 [-4.712, 2.528]
#>     RaceWhite                          -1.948 [-5.387, 1.490]
#>     RaceOther                         -4.386 [-8.017, -0.755]
#>   95% Wald intervals.
#> 
#> Strata ranked by predicted value (adjusted model):
#>  Rank          Stratum    N               Predicted              Stratum RE
#>     1   female × Black  182 32.187 [31.251, 33.123]    1.290 [0.400, 2.180]
#>     2 female × Mexican   99 29.696 [28.457, 30.935]  -0.022 [-1.160, 1.115]
#>     3   male × Mexican  143 29.341 [28.291, 30.390]   0.022 [-0.962, 1.006]
#>   ...              ...  ...                     ...                     ...
#>     8   female × White 1044 28.435 [28.034, 28.835] -0.600 [-0.997, -0.204]
#>     9     male × Other  111 26.369 [25.191, 27.547]   0.366 [-0.722, 1.455]
#>    10   female × Other  111 26.107 [24.929, 27.286]  -0.366 [-1.455, 0.722]
#>   (4 strata between ranks 4 and 7 not shown; see $strata)
#>   Predicted intervals cover the fixed effects and the stratum effect together, given the variance estimates; Stratum RE is the adjusted model's stratum BLUP, the departure from the dimensions' additive effects.
#> 
#> Estimates are point values unless a [low, high] interval is shown. In the
#> model results, the intercept interval is the Wald one summary() reports.
#> With bootstrap = TRUE the variance, SD and VPC rows get parametric
#> bootstrap percentile intervals.
tab$fixed_effects   # one row per model and coefficient, not rounded
#>      model         term    estimate   std.error  statistic   df      p.value
#> 1     null  (Intercept) 28.03406530 0.638266906 43.9221665    9 8.211973e-12
#> 2     null          Age  0.01797569 0.007275780  2.4706205 2989 1.354329e-02
#> 3 adjusted  (Intercept) 30.10251452 1.045924596 28.7807693    4 8.674698e-06
#> 4 adjusted          Age  0.01777119 0.007281786  2.4404993 2989 1.472467e-02
#> 5 adjusted   Gendermale -0.45345405 0.821229483 -0.5521648    4 6.102344e-01
#> 6 adjusted RaceHispanic -1.80292539 1.334183243 -1.3513327    4 2.479603e-01
#> 7 adjusted  RaceMexican -1.09172457 1.303770534 -0.8373594    4 4.495048e-01
#> 8 adjusted    RaceWhite -1.94828386 1.238391554 -1.5732374    4 1.907726e-01
#> 9 adjusted    RaceOther -4.38607075 1.307900169 -3.3535211    4 2.847556e-02
#>       conf.low   conf.high conf.level conf.method
#> 1 26.590205243 29.47792535       0.95        Wald
#> 2  0.003709647  0.03224173       0.95        Wald
#> 3 27.198562292 33.00646674       0.95        Wald
#> 4  0.003493374  0.03204901       0.95        Wald
#> 5 -2.733552628  1.82664453       0.95        Wald
#> 6 -5.507211920  1.90136115       0.95        Wald
#> 7 -4.711571885  2.52812275       0.95        Wald
#> 8 -5.386610023  1.49004231       0.95        Wald
#> 9 -8.017383772 -0.75475773       0.95        Wald

# Odds ratios for a binary outcome
b <- maihda(Obese ~ Age + Gender + Race + (1 | Gender:Race),
            data = maihda_health_data, family = "binomial")
#> Binary outcome 'Obese' recoded to 0/1: 'No' = 0 (reference), 'Yes' = 1 (modeled event). Set the factor levels (or supply a 0/1 outcome) to control which level is the event.
fixed <- maihda_table(b, include_fixed = TRUE)$fixed_effects
cbind(fixed[c("model", "term")], exp(fixed[c("estimate", "conf.low", "conf.high")]))
#>      model         term  estimate  conf.low conf.high
#> 1     null  (Intercept) 0.4502766 0.3195749 0.6344334
#> 2     null          Age 1.0037311 0.9992129 1.0082698
#> 3 adjusted  (Intercept) 0.7496810 0.5146108 1.0921293
#> 4 adjusted          Age 1.0035635 0.9990397 1.0081078
#> 5 adjusted   Gendermale 0.9089350 0.6904358 1.1965816
#> 6 adjusted RaceHispanic 0.6629343 0.4132752 1.0634123
#> 7 adjusted  RaceMexican 0.7981734 0.5164968 1.2334649
#> 8 adjusted    RaceWhite 0.6510034 0.4540785 0.9333308
#> 9 adjusted    RaceOther 0.2793763 0.1721458 0.4534013
# }
```
