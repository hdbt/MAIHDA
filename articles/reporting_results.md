# Reporting MAIHDA results: tidy output and publication tables

## From a fitted model to a manuscript

This vignette covers the three reporting helpers that turn a
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) analysis
into publication-ready output without you recomputing anything:
**[`glance()`](https://generics.r-lib.org/reference/glance.html)** (the
one-row headline),
**[`tidy()`](https://generics.r-lib.org/reference/tidy.html)**
(estimates as a tidy tibble), and
**[`maihda_table()`](https://hdbt.github.io/MAIHDA/reference/maihda_table.md)**
(the two canonical write-up tables). They read the quantities
[`summary()`](https://rdrr.io/r/base/summary.html) already computed, so
the tables always agree with
[`print()`](https://rdrr.io/r/base/print.html)/[`plot()`](https://rdrr.io/r/graphics/plot.default.html).

``` r

library(MAIHDA)
data("maihda_health_data")

a <- maihda(
  BMI ~ Age + Gender + Race + Education + (1 | Gender:Race:Education),
  data = maihda_health_data
)
```

## `glance()` – the one-row headline

[`glance()`](https://generics.r-lib.org/reference/glance.html) returns
the whole MAIHDA headline as a **one-row tibble**: the VPC/ICC (with its
interval when bootstrapped), the PCV, the additive/interaction shares,
the discriminatory accuracy (AUC/MOR) for a binary outcome, and the
bookkeeping (`n_strata`, `nobs`, `engine`, `family`, `mode`).

``` r

glance(a)
#> # A tibble: 1 × 16
#>      vpc vpc.conf.low vpc.conf.high   pcv pcv.conf.low pcv.conf.high
#>    <dbl>        <dbl>         <dbl> <dbl>        <dbl>         <dbl>
#> 1 0.0627           NA            NA 0.596           NA            NA
#> # ℹ 10 more variables: additive.share <dbl>, interaction.share <dbl>,
#> #   auc <dbl>, auc.adjusted <dbl>, mor <dbl>, n_strata <int>, nobs <int>,
#> #   engine <chr>, family <chr>, mode <chr>
```

This is the row no generic mixed-model tool emits, because the **PCV
needs the null + adjusted pair** that only a
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) analysis
holds. It is ideal for
[`rbind()`](https://rdrr.io/r/base/cbind.html)-ing many analyses into a
comparison table, or for pulling a single number into inline text –
e.g. the VPC is 6.3% and the additive share (PCV) is 59.6%.

[`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
[`glance()`](https://generics.r-lib.org/reference/glance.html) come from
the lightweight **`generics`** package – the same generics
`broom`/`broom.mixed` re-export – so they dispatch whether you have
`broom`, `generics`, or just `MAIHDA` loaded. There is no hard `broom`
dependency.

## `tidy()` – estimates as a tidy tibble

[`tidy()`](https://generics.r-lib.org/reference/tidy.html) returns
MAIHDA estimates in broom’s `estimate`/`std.error`/`conf.low`/
`conf.high` shape, ready for `dplyr`, `ggplot2`, or a table package.
Three `component`s are available.

The **stratum** estimates (the default) – one row per intersection, with
the human-readable label:

``` r

strata <- tidy(a, component = "strata")
head(strata)
#> # A tibble: 6 × 6
#>   stratum label                          estimate std.error conf.low conf.high
#>   <chr>   <chr>                             <dbl>     <dbl>    <dbl>     <dbl>
#> 1 1       male × Hispanic × Some College   -0.245     1.04   -2.29      1.80  
#> 2 2       male × Black × College Grad       0.772     1.11   -1.41      2.96  
#> 3 3       female × White × College Grad    -1.82      0.352  -2.51     -1.13  
#> 4 4       male × Hispanic × 8th Grade       0.921     1.32   -1.66      3.51  
#> 5 5       female × Mexican × 8th Grade      1.82      0.951  -0.0409    3.69  
#> 6 6       male × White × College Grad      -0.743     0.357  -1.44     -0.0431
```

The **variance components**:

``` r

tidy(a, component = "variance")
#> # A tibble: 3 × 6
#>   component                 variance    sd proportion conf.low conf.high
#>   <chr>                        <dbl> <dbl>      <dbl>    <dbl>     <dbl>
#> 1 Between-stratum (random)      2.90  1.70     0.0627       NA        NA
#> 2 Within-stratum (residual)    43.4   6.59     0.937        NA        NA
#> 3 Total                        46.3   6.80     1            NA        NA
```

`conf.low` and `conf.high` are `NA` here because the analysis was not
bootstrapped; with `maihda(bootstrap = TRUE)` they hold percentile
intervals over the refits behind the VPC interval, and with
`engine = "brms"` posterior credible intervals, for every row except the
`Total` and a level-1 variance the model does not estimate.

And the **fixed effects** (`component = "fixed"`). For a two-model
analysis, `which = "adjusted"` reads the adjusted model instead of the
default null:

``` r

tidy(a, component = "fixed", which = "adjusted")
#> # A tibble: 11 × 8
#>    term           estimate std.error statistic    df  p.value conf.low conf.high
#>    <chr>             <dbl>     <dbl>     <dbl> <dbl>    <dbl>    <dbl>     <dbl>
#>  1 (Intercept)     30.1      0.977      30.7      40 1.89e-29  2.81e+1   32.0   
#>  2 Age              0.0148   0.00745     1.99   2949 4.69e- 2  2.04e-4    0.0294
#>  3 Gendermale      -0.431    0.463      -0.933    40 3.57e- 1 -1.37e+0    0.504 
#>  4 RaceHispanic    -1.62     0.820      -1.98     40 5.51e- 2 -3.28e+0    0.0371
#>  5 RaceMexican     -1.06     0.790      -1.34     40 1.87e- 1 -2.66e+0    0.535 
#>  6 RaceWhite       -1.67     0.658      -2.53     40 1.53e- 2 -3.00e+0   -0.337 
#>  7 RaceOther       -3.92     0.797      -4.92     40 1.52e- 5 -5.53e+0   -2.31  
#>  8 Education9 - …   0.129    0.834       0.154    40 8.78e- 1 -1.56e+0    1.81  
#>  9 EducationHigh…   1.08     0.813       1.32     40 1.93e- 1 -5.67e-1    2.72  
#> 10 EducationSome…  -0.177    0.795      -0.222    40 8.25e- 1 -1.78e+0    1.43  
#> 11 EducationColl…  -0.960    0.825      -1.16     40 2.52e- 1 -2.63e+0    0.708
```

The `df` column holds containment (between-within) degrees of freedom: a
term constant within a stratum is tested against the strata (here 40,
the 50 strata minus the 10 columns constant within one), a covariate
varying within against *n* (`Age` above). See
[`?summary.maihda_model`](https://hdbt.github.io/MAIHDA/reference/summary.maihda_model.md).

Because the output is a plain tibble, you can build your *own* figure
instead of using the built-in
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) – here a
caterpillar of the stratum estimates, ordered by size. The default
(`which = "null"`) estimates plotted below are the null model’s *total*
between-stratum deviations (additive + interaction); for a caterpillar
of the pure interaction estimates, tidy the adjusted model instead:
`tidy(a, component = "strata", which = "adjusted")`.

``` r

library(ggplot2)

strata_ord <- strata[order(strata$estimate), ]
strata_ord$label <- factor(strata_ord$label, levels = strata_ord$label)

ggplot(strata_ord, aes(x = estimate, y = label)) +
  geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
  geom_pointrange(aes(xmin = conf.low, xmax = conf.high)) +
  labs(x = "Stratum random effect (BLUP)", y = NULL,
       title = "Intersectional strata, ordered by estimated deviation") +
  theme_minimal()
```

![](reporting_results_files/figure-html/tidy-plot-1.png)

## `maihda_table()` – the two canonical write-up tables

[`maihda_table()`](https://hdbt.github.io/MAIHDA/reference/maihda_table.md)
assembles the two deliverables a MAIHDA paper reports (cf. Evans et al.
2024): a **model-results table** contrasting the null (Model 1) and
adjusted (Model 2) fits, and a **ranked-strata table** ordering the
intersections by predicted outcome. The
[`print()`](https://rdrr.io/r/base/print.html) method shows both in the
familiar “estimate \[low, high\]” layout:

``` r

tab <- maihda_table(a)
tab
#> MAIHDA Results Table
#> ====================
#> 
#> Engine: lme4 | Family: gaussian | Mode: two-model
#> Observations: 3000 | Strata: 50
#> 
#> Model results:
#>                 Statistic          Null (Model 1)      Adjusted (Model 2)
#>                 Intercept 28.208 [27.298, 29.118] 30.050 [28.075, 32.026]
#>  Between-stratum variance                   2.900                   1.172
#>        Between-stratum SD                   1.703                   1.083
#>                   VPC/ICC                   0.063                   0.026
#>    PCV (null -> adjusted)                                           0.596
#> 
#> Strata ranked by predicted value (adjusted model):
#>  Rank                         Stratum   N               Predicted
#>     1    female × Black × High School  46 33.410 [31.863, 34.958]
#>     2 female × Black × 9 - 11th Grade  29 31.496 [29.708, 33.284]
#>     3   female × Black × Some College  76 31.449 [30.157, 32.741]
#>     4  female × Mexican × High School  20 30.744 [28.773, 32.715]
#>     5      male × Black × High School  44 30.716 [29.147, 32.286]
#>     6    female × Mexican × 8th Grade  33 30.591 [28.844, 32.339]
#>     7      female × Black × 8th Grade   1 30.382 [27.685, 33.080]
#>     8   female × Black × College Grad  30 30.158 [28.389, 31.928]
#>     9 male × Mexican × 9 - 11th Grade  34 30.025 [28.304, 31.746]
#>    10      male × White × High School 201 29.869 [29.010, 30.728]
#>   ...                             ... ...                     ...
#>    41      male × Other × High School  14 27.336 [25.203, 29.470]
#>    42     male × Other × Some College  28 27.139 [25.335, 28.944]
#>    43   female × White × College Grad 335 27.102 [26.422, 27.783]
#>    44      female × Other × 8th Grade  12 26.717 [24.465, 28.968]
#>    45 female × Other × 9 - 11th Grade   7 26.584 [24.208, 28.960]
#>    46   female × Other × Some College  37 26.278 [24.610, 27.946]
#>    47        male × Other × 8th Grade  11 26.139 [23.867, 28.411]
#>    48   male × Other × 9 - 11th Grade  14 25.942 [23.795, 28.089]
#>    49     male × Other × College Grad  44 25.664 [24.084, 27.245]
#>    50   female × Other × College Grad  46 25.316 [23.757, 26.875]
#>               Stratum RE
#>     1.595 [0.178, 3.012]
#>    0.587 [-1.002, 2.176]
#>    0.974 [-0.241, 2.188]
#>    0.084 [-1.626, 1.794]
#>   -0.645 [-2.079, 0.789]
#>    0.886 [-0.657, 2.429]
#>   -0.171 [-2.265, 1.923]
#>    0.358 [-1.219, 1.935]
#>    0.720 [-0.812, 2.253]
#>    0.119 [-0.718, 0.955]
#>                      ...
#>   -0.076 [-1.884, 1.731]
#>    1.072 [-0.529, 2.673]
#>  -0.997 [-1.666, -0.327]
#>   -0.165 [-2.010, 1.679]
#>   -0.307 [-2.253, 1.639]
#>   -0.318 [-1.819, 1.183]
#>   -0.339 [-2.202, 1.525]
#>   -0.550 [-2.358, 1.257]
#>    0.328 [-1.106, 1.763]
#>   -0.416 [-1.833, 1.001]
#>   (30 strata between ranks 11 and 40 not shown; see $strata)
#>   Predicted intervals cover the fixed effects and the stratum effect together, given the variance estimates; Stratum RE is the adjusted model's stratum BLUP, the departure from the dimensions' additive effects.
#> 
#> Estimates are point values unless a [low, high] interval is shown. In the
#> model results, the intercept interval is the Wald one summary() reports.
#> With bootstrap = TRUE the variance, SD and VPC rows get parametric
#> bootstrap percentile intervals.
```

The `$models` element is a **numeric, export-ready** data frame
(statistics in rows, a column per model with `*_lower`/`*_upper`
interval columns), so it drops straight into
[`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html) or
[`write.csv()`](https://rdrr.io/r/utils/write.table.html):

``` r

knitr::kable(tab$models, digits = 3,
             caption = "MAIHDA model-results table (null vs. adjusted).")
```

| statistic | null | null_lower | null_upper | adjusted | adjusted_lower | adjusted_upper |
|:---|---:|---:|---:|---:|---:|---:|
| Intercept | 28.208 | 27.298 | 29.118 | 30.050 | 28.075 | 32.026 |
| Between-stratum variance | 2.900 | NA | NA | 1.172 | NA | NA |
| Between-stratum SD | 1.703 | NA | NA | 1.083 | NA | NA |
| VPC/ICC | 0.063 | NA | NA | 0.026 | NA | NA |
| PCV (null -\> adjusted) | NA | NA | NA | 0.596 | NA | NA |

MAIHDA model-results table (null vs. adjusted). {.table
style="width:100%;"}

``` r

write.csv(tab$models, "maihda_results.csv", row.names = FALSE)
```

The `$strata` element holds every stratum ranked by predicted BMI (the
data behind the printed top/bottom rows):

``` r

head(tab$strata)
#>   rank stratum                           label  n predicted predicted_lower
#> 1    1      26    female × Black × High School 46  33.41047        31.86287
#> 2    2      45 female × Black × 9 - 11th Grade 29  31.49624        29.70839
#> 3    3      29   female × Black × Some College 76  31.44928        30.15744
#> 4    4      44  female × Mexican × High School 20  30.74425        28.77306
#> 5    5      13      male × Black × High School 44  30.71642        29.14658
#> 6    6       5    female × Mexican × 8th Grade 33  30.59145        28.84352
#>   predicted_upper random_effect   re_lower  re_upper
#> 1        34.95806     1.5952737  0.1782787 3.0122687
#> 2        33.28408     0.5869676 -1.0020691 2.1760044
#> 3        32.74112     0.9738620 -0.2405601 2.1882840
#> 4        32.71544     0.0841855 -1.6257013 1.7940723
#> 5        32.28626    -0.6448945 -2.0792762 0.7894871
#> 6        32.33938     0.8862213 -0.6567481 2.4291906
```

`include_fixed = TRUE` adds the coefficients.
[`print()`](https://rdrr.io/r/base/print.html) sets the two models side
by side, with a blank where a model does not have a coefficient:

``` r

tab <- maihda_table(a, n_strata = 1, include_fixed = TRUE)
tab
#> MAIHDA Results Table
#> ====================
#> 
#> Engine: lme4 | Family: gaussian | Mode: two-model
#> Observations: 3000 | Strata: 50
#> 
#> Model results:
#>                 Statistic          Null (Model 1)      Adjusted (Model 2)
#>                 Intercept 28.208 [27.298, 29.118] 30.050 [28.075, 32.026]
#>  Between-stratum variance                   2.900                   1.172
#>        Between-stratum SD                   1.703                   1.083
#>                   VPC/ICC                   0.063                   0.026
#>    PCV (null -> adjusted)                                           0.596
#> 
#> Fixed effects:
#>                     Term          Null (Model 1)      Adjusted (Model 2)
#>              (Intercept) 28.208 [27.298, 29.118] 30.050 [28.075, 32.026]
#>                      Age    0.015 [0.001, 0.029]    0.015 [0.000, 0.029]
#>               Gendermale                          -0.431 [-1.366, 0.504]
#>             RaceHispanic                          -1.620 [-3.278, 0.037]
#>              RaceMexican                          -1.062 [-2.659, 0.535]
#>                RaceWhite                         -1.667 [-2.996, -0.337]
#>                RaceOther                         -3.920 [-5.531, -2.310]
#>  Education9 - 11th Grade                           0.129 [-1.557, 1.814]
#>     EducationHigh School                           1.077 [-0.567, 2.720]
#>    EducationSome College                          -0.177 [-1.783, 1.430]
#>    EducationCollege Grad                          -0.960 [-2.627, 0.708]
#>   95% Wald intervals.
#> 
#> Strata ranked by predicted value (adjusted model):
#>  Rank                       Stratum   N               Predicted
#>     1  female × Black × High School  46 33.410 [31.863, 34.958]
#>   ...                           ... ...                     ...
#>    50 female × Other × College Grad  46 25.316 [23.757, 26.875]
#>              Stratum RE
#>    1.595 [0.178, 3.012]
#>                     ...
#>  -0.416 [-1.833, 1.001]
#>   (48 strata between ranks 2 and 49 not shown; see $strata)
#>   Predicted intervals cover the fixed effects and the stratum effect together, given the variance estimates; Stratum RE is the adjusted model's stratum BLUP, the departure from the dimensions' additive effects.
#> 
#> Estimates are point values unless a [low, high] interval is shown. In the
#> model results, the intercept interval is the Wald one summary() reports.
#> With bootstrap = TRUE the variance, SD and VPC rows get parametric
#> bootstrap percentile intervals.
```

The `$fixed_effects` element holds one row per model and coefficient:
the columns of `tidy(component = "fixed")`, not rounded, and the level
and the kind of each interval. For a logistic model the estimates are
log-odds; [`exp()`](https://rdrr.io/r/base/Log.html) of `estimate`,
`conf.low` and `conf.high` gives odds ratios.

``` r

head(tab$fixed_effects, 4)
#>      model        term    estimate   std.error statistic   df      p.value
#> 1     null (Intercept) 28.20790167 0.452880588 62.285517   49 2.561720e-48
#> 2     null         Age  0.01503495 0.007356933  2.043643 2949 4.107748e-02
#> 3 adjusted (Intercept) 30.05029676 0.977373433 30.745973   40 1.889984e-29
#> 4 adjusted         Age  0.01480264 0.007445613  1.988102 2949 4.689269e-02
#>       conf.low   conf.high conf.level conf.method
#> 1 2.729780e+01 29.11799929       0.95        Wald
#> 2 6.097022e-04  0.02946019       0.95        Wald
#> 3 2.807495e+01 32.02564215       0.95        Wald
#> 4 2.035149e-04  0.02940177       0.95        Wald
```

If you use **`gt`** or **`flextable`** for formatted tables, these
numeric frames feed them directly (shown only if `gt` is installed):

``` r

gt::gt(tab$models)
```

With one row group per model and the limits of each interval in one
column, the coefficients become a table for a paper:

``` r

fixed <- tab$fixed_effects[c("model", "term", "estimate", "conf.low", "conf.high")]
fixed$model <- tab$fixed_models[fixed$model]

g <- gt::gt(fixed, groupname_col = "model")
g <- gt::fmt_number(g, columns = c("estimate", "conf.low", "conf.high"), decimals = 3)
g <- gt::cols_merge(g, columns = c("conf.low", "conf.high"), pattern = "[{1}, {2}]")
g <- gt::cols_label(g, term = "Coefficient", estimate = "Estimate", conf.low = "95% CI")
gt::tab_source_note(g, tab$fixed_note)
```

## Choosing a model structure with `maihda_ic()`

The VPC and PCV do not tell you whether a different model specification
(another covariate set, strata definition, or family) fits better.
[`maihda_ic()`](https://hdbt.github.io/MAIHDA/reference/maihda_ic.md)
answers that with information criteria – `AIC`/`BIC` for the likelihood
engines, `WAIC`/`LOOIC` for brms – and a `delta` column (gap from the
best model):

``` r

maihda_ic(a)
#> MAIHDA Information Criteria
#> ===========================
#> 
#>              model    n            estimator df logLik   AIC   BIC delta
#>      Model1 (Null) 3000 ML (refit from REML)  4  -9940 19889 19913  15.5
#>  Model1 (Adjusted) 3000 ML (refit from REML) 13  -9924 19873 19951   0.0
#> 
#> delta = difference from the best model on AIC (lower is better).
#> REML lmer fit(s) were refitted with ML so AIC/BIC are comparable across different fixed effects.
#> Information criteria are only comparable across models fitted to the same analytic sample with the same weights,
#> and the same family and link unless all are count (Poisson / negative binomial), all binomial or all cumulative fits.
#> 
```

## See also

- [Introduction to
  MAIHDA](https://hdbt.github.io/MAIHDA/articles/introduction.md) – the
  end-to-end workflow.
- [Finding interaction
  patterns](https://hdbt.github.io/MAIHDA/articles/finding_interactions.md)
  – which strata show the clearest residual deviations from additive
  expectations.
- [Interpreting MAIHDA plots and
  diagnostics](https://hdbt.github.io/MAIHDA/articles/interpreting_plots.md)
  – and how to restyle the built-in plots.

## References

Evans, Clare R., George Leckie, S. V. Subramanian, Andrew Bell, and Juan
Merlo. 2024. “A Tutorial for Conducting Intersectional Multilevel
Analysis of Individual Heterogeneity and Discriminatory Accuracy
(MAIHDA).” *SSM - Population Health* 26: 101664.
<https://doi.org/10.1016/j.ssmph.2024.101664>.
