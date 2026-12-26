# Introduction to MAIHDA

## Introduction

The MAIHDA package provides specialized tools for conducting Multilevel
Analysis of Individual Heterogeneity and Discriminatory Accuracy (Evans
et al. 2018; Merlo 2018). This modern epidemiological approach is highly
effective for investigating intersectional health inequalities and
understanding how joint social categories (e.g., Race x Gender x
Education) influence individual outcomes.

By utilizing multilevel mixed-effects models (via `lme4` or `brms`),
MAIHDA allows researchers to:

1.  Automatically construct intersectional strata.
2.  Estimate between-stratum variance and Variance Partition
    Coefficients (VPC).
3.  Evaluate the Proportional Change in Variance (PCV): a descriptive,
    model-dependent measure of how much the between-stratum variance
    changes when additive main effects are added (it is not a causal
    decomposition, and a negative PCV does not by itself establish
    hidden structural inequality).
4.  Launch an interactive Shiny Dashboard for code-free analysis.

The fastest way in is the
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md)
function: a single call runs the whole standard analysis and returns one
object you can [`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html), and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html). This vignette
leads with that workflow, then opens it up to show the lower-level
building blocks
([`fit_maihda()`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md)
and friends) for when you need finer control.

## Which function should I use?

Start with
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md). The
other functions prepare an analysis, report it, or do one part of it.

| You want to | Use |
|:---|:---|
| Check the sample and the strata [before fitting](https://hdbt.github.io/MAIHDA/articles/planning_a_study.md) | [`maihda_describe()`](https://hdbt.github.io/MAIHDA/reference/maihda_describe.md) |
| Run the standard analysis: null model, adjusted model, PCV, plots | [`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) |
| Run it on repeated measures, [over time](https://hdbt.github.io/MAIHDA/articles/longitudinal.md) | `maihda(..., id = , time = )` |
| Compare the inequality [across groups](https://hdbt.github.io/MAIHDA/articles/group_comparison.md), such as countries | `maihda(..., group = )` or [`compare_maihda_groups()`](https://hdbt.github.io/MAIHDA/reference/compare_maihda_groups.md) |
| Make the [tables of a report](https://hdbt.github.io/MAIHDA/articles/reporting_results.md) | [`maihda_table()`](https://hdbt.github.io/MAIHDA/reference/maihda_table.md) |
| Estimate differences between chosen strata | [`maihda_contrasts()`](https://hdbt.github.io/MAIHDA/reference/maihda_contrasts.md) |
| Fit one model on its own | [`fit_maihda()`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md) |
| Build the strata yourself, or reuse them in several models | [`make_strata()`](https://hdbt.github.io/MAIHDA/reference/make_strata.md) |
| Work with models you have fitted: PCV, comparison, prediction | [`calculate_pcv()`](https://hdbt.github.io/MAIHDA/reference/calculate_pcv.md), [`compare_maihda()`](https://hdbt.github.io/MAIHDA/reference/compare_maihda.md), [`predict_maihda()`](https://hdbt.github.io/MAIHDA/reference/predict_maihda.md) |

A standard analysis holds both of its models: `analysis$model` is the
null model and `analysis$model_adjusted` the adjusted one.
[`summary()`](https://rdrr.io/r/base/summary.html),
[`plot()`](https://rdrr.io/r/graphics/plot.default.html),
[`maihda_table()`](https://hdbt.github.io/MAIHDA/reference/maihda_table.md),
[`maihda_interactions()`](https://hdbt.github.io/MAIHDA/reference/maihda_interactions.md)
and
[`maihda_contrasts()`](https://hdbt.github.io/MAIHDA/reference/maihda_contrasts.md)
take the analysis itself.
[`calculate_pcv()`](https://hdbt.github.io/MAIHDA/reference/calculate_pcv.md),
[`compare_maihda()`](https://hdbt.github.io/MAIHDA/reference/compare_maihda.md),
[`predict_maihda()`](https://hdbt.github.io/MAIHDA/reference/predict_maihda.md),
[`maihda_discriminatory_accuracy()`](https://hdbt.github.io/MAIHDA/reference/maihda_discriminatory_accuracy.md),
[`maihda_vpc_response()`](https://hdbt.github.io/MAIHDA/reference/maihda_vpc_response.md)
and
[`maihda_mor()`](https://hdbt.github.io/MAIHDA/reference/maihda_mor.md)
take a fitted model, so give them one of the two.

## Installation

``` r

# Released version (CRAN):
install.packages("MAIHDA")

# Development version (GitHub):
# install.packages("remotes")
# remotes::install_github("hdbt/MAIHDA")
```

## The data

The package includes a pedagogical subset of the National Health and
Nutrition Examination Survey (`maihda_health_data`). We use it to
examine how Body Mass Index (BMI) varies across intersectional
demographic groups.

``` r

library(MAIHDA)
data("maihda_health_data")

# A few sections below add individual-level covariates (Age, Poverty) or compare
# variances across models.
health_complete <- maihda_health_data[complete.cases(
  maihda_health_data[, c("BMI", "Age", "Gender", "Race", "Education", "Poverty")]
), ]
```

## The `maihda()` workflow

[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) runs the
standard MAIHDA pipeline in a single call. It is intrinsically a
two-model decomposition: it fits the null model (the intersectional
random intercept, excluding the stratum dimensions’ main effects) and
the adjusted model (the null plus the additive main effects of the
stratum dimensions), summarises the null model’s VPC/ICC, and reports
the PCV – the proportional change in between-stratum variance from null
to adjusted, i.e. the additive share of the intersectional inequality.

Write the stratum dimensions’ main effects in the formula and
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) treats
it as the fully-specified adjusted model, deriving the null by dropping
them. (Omit them – `BMI ~ 1 + (1 | Gender:Race:Education)` – and
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) adds
them to the adjusted model for you, with a
[`message()`](https://rdrr.io/r/base/message.html), so the decomposition
stays explicit.) Either way
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) fits
both models on the same analytic sample.

``` r

analysis <- maihda(
  BMI ~ Gender + Race + Education + (1 | Gender:Race:Education),
  data = health_complete
)

analysis                # VPC/ICC (null) and PCV (null -> adjusted)
#> MAIHDA Analysis
#> ===============
#> 
#> Null formula:    BMI ~ (1 | stratum)
#> Adjusted formula:BMI ~ Gender + Race + Education + (1 | stratum)
#> Engine: lme4 | Family: gaussian
#> VPC/ICC (null): 0.0636
#> PCV (null -> adjusted): 0.6615
#> Between-stratum variance: 2.9319 (null) -> 0.9924 (adjusted)
#>   Variance basis: as fitted (REML for Gaussian lmer, matching summary())
#>   ~66.2% of the between-stratum variance is additive (the dimensions' main
#>   effects); the remainder is the between-stratum variance remaining after the
#>   additive main effects -- a model-dependent quantity
#> Strata: 50
#> Intersectional interactions: 1 of 50 strata flagged (95% interval, BH-adjusted)
#>   strongest: male × White × Some College (+1.196, above)
#> 
#> Use summary() for variance components and plot(type = ...) for figures.
#> 
analysis$formula        # null:     BMI ~ (1 | stratum)
#> BMI ~ (1 | stratum)
#> <environment: 0x55e27d8afae0>
analysis$adjusted_formula  # adjusted: BMI ~ Gender + Race + Education + (1 | stratum)
#> BMI ~ Gender + Race + Education + (1 | stratum)
#> <environment: 0x55e27b9dcbc8>
```

The returned object carries everything: the full variance components,
the PCV decomposition, and both fitted models.

``` r

summary(analysis)       # variance components, VPC/ICC, stratum estimates
#> MAIHDA Model Summary
#> ====================
#> 
#> Null model. Use which = "adjusted" for the adjusted model.
#> 
#> Variance Partition Coefficient (VPC/ICC):
#>   Estimate: 0.0636
#> 
#> Variance Components:
#>                  component variance    sd proportion
#>   Between-stratum (random)    2.932 1.712    0.06357
#>  Within-stratum (residual)   43.187 6.572    0.93643
#>                      Total   46.118 6.791    1.00000
#> 
#> Fixed Effects (Wald t, 95% intervals):
#>         term estimate     se statistic df p_value lower upper
#>  (Intercept)    29.01 0.3113     93.19 49  <1e-16 28.38 29.64
#>   df: containment (between-within).
#> 
#> Stratum Estimates (first 10):
#>  stratum stratum_id                           label random_effect     se
#>        1          1  male × Hispanic × Some College       -0.3652 1.0426
#>        2          2     male × Black × College Grad        0.5847 1.1667
#>        3          3   female × White × College Grad       -1.8639 0.3550
#>        4          4     male × Hispanic × 8th Grade        1.1454 1.3490
#>        5          5    female × Mexican × 8th Grade        1.9078 1.0173
#>        6          6     male × White × College Grad       -0.7119 0.3652
#>        7          7    female × White × High School        0.2352 0.4374
#>        8          8     male × White × Some College        0.9413 0.3587
#>        9          9 female × White × 9 - 11th Grade        0.9152 0.6162
#>       10         10 female × Hispanic × High School        0.1229 1.0994
#>  lower_95  upper_95
#>  -2.40868  1.678302
#>  -1.70198  2.871286
#>  -2.55965 -1.168149
#>  -1.49872  3.789553
#>  -0.08613  3.901702
#>  -1.42775  0.004003
#>  -0.62207  1.092543
#>   0.23837  1.644306
#>  -0.29260  2.122989
#>  -2.03195  2.277736
#>   ... and 40 more strata
analysis$pcv            # proportional change in between-stratum variance
#> Proportional Change in Variance (PCV)
#> =====================================
#> 
#> PCV: 0.6615
#> 
#> Variance basis: as fitted (REML for Gaussian lmer, matching summary())
#> 
#> Between-stratum variance:
#>   Model 1: 2.931928
#>   Model 2: 0.992445
#>   Change:  1.939483 (66.15%)
#> 
#> Interpretation (PCV is the proportional change in between-stratum
#> variance between the models):
#>   Between-stratum variance is 66.2% lower in Model 2 than in Model 1.
```

**Interpretation.** The VPC/ICC tells us what share of the total
variance in BMI lies *between* the intersectional social groups rather
than *within* them. The PCV tells us how much of that between-stratum
variance is the additive sum of the dimensions’ main effects: if the
variance drops substantially (high PCV), the between-stratum differences
are largely additive; what remains is often read as the *intersectional
interaction*. The PCV is a model-dependent variance change, not a causal
decomposition, and a low or negative value does not by itself
automatically prove a true interaction: it can also reflect suppression,
rescaling on the latent scale for non-Gaussian models (Bauer 2009; Mood
2010), sample composition, or estimation uncertainty.

For publication-ready uncertainty, add `bootstrap = TRUE` (with
`n_boot`) to attach parametric-bootstrap confidence intervals to the VPC
and PCV. It refits the models many times, so it is omitted here;
[`?maihda_parallel`](https://hdbt.github.io/MAIHDA/reference/maihda_parallel.md)
shows how to run the refits in parallel.

### Visual diagnostics

The dedicated [plot interpretation
vignette](https://hdbt.github.io/MAIHDA/articles/interpreting_plots.md)
explains how to read each one.

``` r

# Variance partition (VPC) -- null model
plot(analysis, type = "vpc")
```

![](introduction_files/figure-html/maihda-plot-vpc-1.png)

``` r

# Predicted stratum values with 95% CIs -- adjusted model
# (model = "null" draws them from the null model).
# 50 strata (Gender x Race x Education), so the figure is tall to keep the
# rotated stratum labels readable.
plot(analysis, type = "predicted")
```

![](introduction_files/figure-html/maihda-plot-predicted-1.png)

When there are many strata, the **UpSet view** (`type = "upset"`) is a
more compact alternative to the rotated labels above. A dot matrix
encodes each stratum’s category on every dimension – a single
present/absent row for a binary 0/1 dimension, one row per level for a
multi-level factor such as `Race` or `Education` – with an
intersection-size bar above and the predicted values below, all sharing
one column order (largest stratum first, which `order_by` changes –
`order_by = "predicted_desc"` gives the ranked caterpillar of
`type = "predicted"` with the matrix in place of the long text labels).
Highlighting carries over: with `highlight_by = "rope"`, strata whose
interaction is credibly outside a *region of practical equivalence* are
drawn in the accent colour. Here a ROPE of +/-0.25 BMI flags only two
intersections – a reminder that the intersectional interactions are
mostly negligible in this small teaching subset (the [BRFSS case
study](https://hdbt.github.io/MAIHDA/articles/case_study_brfss.md) runs
on full data, where more surface). `n_strata` caps the columns for
readability, but any flagged stratum is always kept. Use
[`maihda_upset_size()`](https://hdbt.github.io/MAIHDA/reference/maihda_upset_size.md)
to get a width/height matched to the content.

``` r

# UpSet view of the same strata, highlighting ROPE-relevant interactions.
plot(analysis, type = "upset", n_strata = 25, select = "deviation",
     highlight_interactions = TRUE, highlight_by = "rope", rope = 0.25)
```

![](introduction_files/figure-html/maihda-plot-upset-1.png)

``` r

# Additive versus intersectional effect decomposition -- adjusted model
plot(analysis, type = "effect_decomp")
```

![](introduction_files/figure-html/maihda-plot-effect-decomp-1.png)

``` r

# Individual prediction-deviance dashboard -- adjusted model
plot(analysis, type = "prediction_deviation")
```

![](introduction_files/figure-html/maihda-plot-deviation-1.png)

### A crossed-dimensions alternative

Alongside the two-model PCV,
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) offers a
**crossed-dimensions** decomposition
(`decomposition = "crossed-dimensions"`) that estimates the additive and
interaction parts from a single model entering each dimension’s main
effect as a random intercept rather than a fixed effect. See
[`vignette("cross_classified", package = "MAIHDA")`](https://hdbt.github.io/MAIHDA/articles/cross_classified.md).

### A contextual cross-classified model

To model the strata *crossed with* a higher-level place or institution –
the literature’s cross-classified MAIHDA (patients within strata and
hospitals, Rodriguez-Lopez et al. 2020; students within strata and
schools, Prior and Leckie 2025) – pass `context = "school"` to
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) or
[`fit_maihda()`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md).
The summary then partitions the unexplained variance into
between-stratum vs. between-context vs. residual, and the headline
VPC/ICC becomes the between-stratum share conditional on the context
random effect. Also covered in
[`vignette("cross_classified", package = "MAIHDA")`](https://hdbt.github.io/MAIHDA/articles/cross_classified.md).

### Design-weighted MAIHDA (survey data)

For complex-survey data (NHANES, PISA, …), pass the sampling-weight
column via `sampling_weights`. Survey weights are not lme4’s `weights=`
(those are precision weights, which rescale the residual variance), so
the fit routes through
[`WeMix::mix()`](https://american-institutes-for-research.github.io/WeMix/reference/mix.html)
weighted pseudo-maximum-likelihood (Rabe-Hesketh and Skrondal 2006). The
whole workflow (VPC/ICC, PCV, stratum summaries, prediction, plots, and
the AUC for binary outcomes) is then design-weighted (see
[`?fit_maihda`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md)):

``` r

weighted <- maihda(outcome ~ age + (1 | gender:race:education),
                   data = survey_data, sampling_weights = "person_weight")
weighted
```

The wemix engine covers `gaussian(identity)` / `binomial(logit)` MAIHDA
with the single `(1 | stratum)` intercept; crossed random effects
(`context =`, `decomposition = "crossed-dimensions"`) and bootstrap
intervals require lme4/brms. `engine = "brms"` also accepts
`sampling_weights`, as likelihood weights: a pseudo-posterior (Savitsky
and Toth 2016) whose point estimates target the population-weighted
estimand, but with credible intervals that are not design-based.

### Comparing across groups

Add a higher-level grouping variable and
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) also
compares the decomposition across its levels. `maihda_country_data`
(OECD PISA 2018) has a real country grouping – it asks how much the
joint gender x socioeconomic-status inequality in mathematics
achievement differs across six countries. This workflow has its own
[group comparison
vignette](https://hdbt.github.io/MAIHDA/articles/group_comparison.md),
so here we just point to it:

``` r

data("maihda_country_data")
by_country <- maihda(math ~ gender + ses + (1 | gender:ses),
                     data = maihda_country_data, group = "country")
by_country
plot(by_country, type = "group_vpc")
```

## Under the hood: the building blocks

[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) is a
convenience wrapper around a set of lower-level functions:
[`fit_maihda()`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md)
fits one model,
[`calculate_pcv()`](https://hdbt.github.io/MAIHDA/reference/calculate_pcv.md)
compares two, [`summary()`](https://rdrr.io/r/base/summary.html) reads
the variance components, and
[`compare_maihda_groups()`](https://hdbt.github.io/MAIHDA/reference/compare_maihda_groups.md)
runs the group comparison. Reach for them directly when you need finer
control than the one-call workflow gives. In particular, a custom
adjusted model, a stepwise decomposition, or the discriminatory-accuracy
extensions for binary outcomes.

### Fit a single model

[`fit_maihda()`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md)
builds the intersectional strata on the fly and fits one multilevel
model. Use it when you only want a single fit, e.g. the null-model VPC
on its own.

``` r

model_null <- fit_maihda(BMI ~ 1 + (1 | Gender:Race:Education), data = health_complete)
summary(model_null)
#> MAIHDA Model Summary
#> ====================
#> 
#> Variance Partition Coefficient (VPC/ICC):
#>   Estimate: 0.0636
#> 
#> Variance Components:
#>                  component variance    sd proportion
#>   Between-stratum (random)    2.932 1.712    0.06357
#>  Within-stratum (residual)   43.187 6.572    0.93643
#>                      Total   46.118 6.791    1.00000
#> 
#> Fixed Effects (Wald t, 95% intervals):
#>         term estimate     se statistic df p_value lower upper
#>  (Intercept)    29.01 0.3113     93.19 49  <1e-16 28.38 29.64
#>   df: containment (between-within).
#> 
#> Stratum Estimates (first 10):
#>  stratum stratum_id                           label random_effect     se
#>        1          1  male × Hispanic × Some College       -0.3652 1.0426
#>        2          2     male × Black × College Grad        0.5847 1.1667
#>        3          3   female × White × College Grad       -1.8639 0.3550
#>        4          4     male × Hispanic × 8th Grade        1.1454 1.3490
#>        5          5    female × Mexican × 8th Grade        1.9078 1.0173
#>        6          6     male × White × College Grad       -0.7119 0.3652
#>        7          7    female × White × High School        0.2352 0.4374
#>        8          8     male × White × Some College        0.9413 0.3587
#>        9          9 female × White × 9 - 11th Grade        0.9152 0.6162
#>       10         10 female × Hispanic × High School        0.1229 1.0994
#>  lower_95  upper_95
#>  -2.40868  1.678302
#>  -1.70198  2.871286
#>  -2.55965 -1.168149
#>  -1.49872  3.789553
#>  -0.08613  3.901702
#>  -1.42775  0.004003
#>  -0.62207  1.092543
#>   0.23837  1.644306
#>  -0.29260  2.122989
#>  -2.03195  2.277736
#>   ... and 40 more strata
```

### A custom adjusted model and the PCV

[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) only
ever adds the stratum dimensions’ own main effects to the adjusted
model. To ask a different question (like how much of the between-stratum
variance is explained by individual-level covariates that are not strata
dimensions, here Age and Poverty) build the two models yourself and
compare them with
[`calculate_pcv()`](https://hdbt.github.io/MAIHDA/reference/calculate_pcv.md).
PCV compares variances across models, so both must use the same sample
(the `health_complete` data we prepared above):

``` r

model_cov <- fit_maihda(BMI ~ Age + Poverty + (1 | Gender:Race:Education),
                        data = health_complete)

calculate_pcv(model_null, model_cov)
#> Proportional Change in Variance (PCV)
#> =====================================
#> 
#> PCV: 0.0835
#> 
#> Variance basis: as fitted (REML for Gaussian lmer, matching summary())
#> 
#> Between-stratum variance:
#>   Model 1: 2.931928
#>   Model 2: 2.687139
#>   Change:  0.244789 (8.35%)
#> 
#> Interpretation (PCV is the proportional change in between-stratum
#> variance between the models):
#>   Between-stratum variance is 8.3% lower in Model 2 than in Model 1.
```

This PCV answers “how much between-stratum variance do Age and Poverty
account for?”, which is distinct from the additive-share PCV that
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) reports.
Add `bootstrap = TRUE` for parametric-bootstrap confidence intervals
(omitted here because it refits the model many times):

``` r

calculate_pcv(model_null, model_cov, bootstrap = TRUE, n_boot = 500)
```

### Stepwise PCV

Often researchers want to know exactly *which* variable explained the
variance.
[`stepwise_pcv()`](https://hdbt.github.io/MAIHDA/reference/stepwise_pcv.md)
adds covariates one-by-one and tracks the between-stratum variance
dynamically. It works on a data frame that already carries the `stratum`
column – the
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) object
exposes one ready to use as `analysis$model$original_data`:

``` r

stepwise_results <- stepwise_pcv(
  data    = analysis$model$original_data,  # carries the strata column
  outcome = "BMI",
  vars    = c("Age", "Gender", "Race", "Education", "Poverty")
)

print(stepwise_results)
#>  Step      Model        Added_Variable Variance  Step_PCV Total_PCV
#>     0 Null Model None (Intercept only)   2.9319  0.000000  0.000000
#>     1    Model 1                   Age   2.8628  0.023589  0.023589
#>     2    Model 2                Gender   2.9233 -0.021142  0.002946
#>     3    Model 3                  Race   1.3017  0.554721  0.556033
#>     4    Model 4             Education   0.9757  0.250461  0.667229
#>     5    Model 5               Poverty   0.9695  0.006302  0.669326
#> 
#> Variance basis: as fitted (REML for Gaussian lmer, matching summary())
#> 
```

Negative step PCVs in this table indicate an “unmasking”/suppression
pattern: adding a variable increased the between-stratum variance. This
is a model-dependent change in variance, not proof that a hidden
structural inequality was causally revealed (a negative PCV can also
reflect suppression, rescaling, sample composition, or estimation
uncertainty).

### Order-invariant attribution: Shapley values and dominance analysis

The stepwise table is order-dependent by construction: each step’s PCV
is a variable’s contribution *given the variables already entered*, so
reordering `vars` changes the answer.
[`pcv_importance()`](https://hdbt.github.io/MAIHDA/reference/pcv_importance.md)
removes that dependence. It treats the PCV as a value function over
variable subsets and averages each variable’s marginal PCV over all
entry orders, as the Shapley value does (Shorrocks 2013; Grömping 2006).
Passing the stratum dimensions splits the *additive share* fairly across
them – which dimension drives the additive between-stratum inequality:

``` r

imp <- pcv_importance(
  data    = analysis$model$original_data,
  outcome = "BMI",
  vars    = c("Gender", "Race", "Education")   # order does not matter
)
print(imp)
#> PCV Attribution Across Predictors
#> =================================
#> 
#> Method:  Shapley values (exact)
#> Outcome: BMI   Engine: lme4 (gaussian(identity))
#> Analytic sample: 2792 observations; 8 models fit (incl. null).
#> Variance basis: as fitted (REML for Gaussian lmer, matching summary())
#> 
#> Between-stratum variance: null 2.931928 -> full model 0.992445
#> Total PCV (null -> all variables): 0.6615
#> 
#>   Variable Contribution  Share
#>     Gender      -0.0217  -3.3%
#>       Race       0.5391 +81.5%
#>  Education       0.1441 +21.8%
#>      Total       0.6615 100.0%
#> 
#> Contributions are shares of the null model's between-stratum variance
#> explained (the PCV scale) and sum to the full-model Total PCV (efficiency).
#> Negative contributions flag suppression: the variable tends to RAISE the
#> between-stratum variance; signed values are reported (no normalisation).
#> 
plot(imp)
```

![](introduction_files/figure-html/bb-importance-1.png)

The contributions are signed (a suppressor comes out negative, exactly
as in the stepwise table) and always sum to the full-model Total PCV, so
the attribution is exhaustive. `method = "dominance"` adds the
conditional/complete dominance detail of Budescu (1993), and for many
variables `approx = "montecarlo"` replaces the exponential number of
exact subset fits with permutation sampling
([`?pcv_importance`](https://hdbt.github.io/MAIHDA/reference/pcv_importance.md)
for the costs and the latent-scale caveat for binary outcomes). For the
order-dependent sequential path use
[`stepwise_pcv()`](https://hdbt.github.io/MAIHDA/reference/stepwise_pcv.md)
(above).

### Discriminatory accuracy and the response-scale VPC

For a binary outcome the discriminatory accuracy (AUC / C-statistic and
Median Odds Ratio) is reported automatically. It rides along on the
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md)
summaries and headline [`print()`](https://rdrr.io/r/base/print.html)
(and on `summary(fit_maihda(...))`), so the strata’s AUC sits next to
the VPC with no extra call. The probability-scale (response) VPC is
estimated by simulation, so it is opt-in: add `response_vpc = TRUE`
(with a `seed`). You can still call the helpers directly on the fitted
models when you want them on their own:

``` r

# A binary-outcome analysis
ob <- maihda(Obese ~ Gender + Race + (1 | Gender:Race), data = maihda_health_data,
             response_vpc = TRUE, seed = 1)
ob
summary(ob)                 # carries the discriminatory_accuracy (+ vpc_response) slots

# ...or call the pieces directly on the fitted maihda_model objects:
maihda_discriminatory_accuracy(ob$model)           # AUC + MOR, null model
maihda_discriminatory_accuracy(ob$model_adjusted)  # adjusted model
maihda_vpc_response(ob$model, seed = 1)            # probability-scale VPC
```

The dedicated [binary outcomes
vignette](https://hdbt.github.io/MAIHDA/articles/binary_outcomes.md)
walks through the logistic model, the latent-scale VPC, and this
discriminatory-accuracy recipe in full.

### The group comparison directly

[`compare_maihda_groups()`](https://hdbt.github.io/MAIHDA/reference/compare_maihda_groups.md)
is the function `maihda(group = ...)` calls under the hood. Use it
directly for the same stratified comparison without the rest of the
one-call pipeline:

``` r

data("maihda_country_data")
compare_maihda_groups(math ~ 1 + (1 | gender:ses),
                      data = maihda_country_data, group = "country")
```

## Where to next

This vignette is the hub for the rest of the documentation:

- **[MAIHDA for binary
  outcomes](https://hdbt.github.io/MAIHDA/articles/binary_outcomes.md)**
  – logistic MAIHDA, the latent-scale VPC, and a discriminatory-accuracy
  (AUC) recipe.
- **[Interpreting MAIHDA plots and
  diagnostics](https://hdbt.github.io/MAIHDA/articles/interpreting_plots.md)**
  – how to read every plot type shown above, and what *not* to conclude
  from each.
- **[Comparing intersectional inequality across
  groups](https://hdbt.github.io/MAIHDA/articles/group_comparison.md)**
  – the full `maihda(group = ...)` /
  [`compare_maihda_groups()`](https://hdbt.github.io/MAIHDA/reference/compare_maihda_groups.md)
  workflow.
- **[Crossed random effects: dimensions and
  contexts](https://hdbt.github.io/MAIHDA/articles/cross_classified.md)**
  – the single-model additive-vs-interaction (crossed-dimensions)
  alternative to the two-model PCV, and the contextual cross-classified
  MAIHDA (strata crossed with schools, hospitals, regions) via
  `context =`.
- **[Interactive data
  analysis](https://hdbt.github.io/MAIHDA/articles/interactive_app.md)**
  – the no-code Shiny dashboard.

## Interactive Shiny App

The MAIHDA package ships with a fully-featured, interactive Shiny
Dashboard.

You can upload your own data (CSV, SPSS `.sav`, Stata `.dta`),
dynamically select variables, and compute Stepwise PCV tables and
prediction plots.

``` r

# Launch the interactive interface
run_maihda_app()
```

## Further reading

- Evans et al. (2018) and Merlo (2018) set out MAIHDA as an approach to
  intersectional inequalities in health.
- Jones et al. (2016) look for interactions with a multilevel model
  whose higher level is the cells of a cross-tabulation, an early form
  of the approach.
- Evans, Leckie, et al. (2024) walk through a MAIHDA analysis step by
  step.
- Evans, Borrell, et al. (2024) give a conceptual guide to the approach
  and reply to a critique of it.

## References

Bauer, Daniel J. 2009. “A Note on Comparing the Estimates of Models for
Cluster-Correlated or Longitudinal Data with Binary or Ordinal
Outcomes.” *Psychometrika* 74 (1): 97–105.
<https://doi.org/10.1007/s11336-008-9080-1>.

Budescu, David V. 1993. “Dominance Analysis: A New Approach to the
Problem of Relative Importance of Predictors in Multiple Regression.”
*Psychological Bulletin* 114 (3): 542–51.
<https://doi.org/10.1037/0033-2909.114.3.542>.

Evans, Clare R., Luisa N. Borrell, Andrew Bell, Daniel Holman, S. V.
Subramanian, and George Leckie. 2024. “Clarifications on the
Intersectional MAIHDA Approach: A Conceptual Guide and Response to
Wilkes and Karimi (2024).” *Social Science & Medicine* 350: 116898.
<https://doi.org/10.1016/j.socscimed.2024.116898>.

Evans, Clare R., George Leckie, S. V. Subramanian, Andrew Bell, and Juan
Merlo. 2024. “A Tutorial for Conducting Intersectional Multilevel
Analysis of Individual Heterogeneity and Discriminatory Accuracy
(MAIHDA).” *SSM - Population Health* 26: 101664.
<https://doi.org/10.1016/j.ssmph.2024.101664>.

Evans, Clare R., David R. Williams, Jukka-Pekka Onnela, and S. V.
Subramanian. 2018. “A Multilevel Approach to Modeling Health
Inequalities at the Intersection of Multiple Social Identities.” *Social
Science & Medicine* 203: 64–73.
<https://doi.org/10.1016/j.socscimed.2017.11.011>.

Grömping, Ulrike. 2006. “Relative Importance for Linear Regression in R:
The Package relaimpo.” *Journal of Statistical Software* 17 (1): 1–27.
<https://doi.org/10.18637/jss.v017.i01>.

Jones, Kelvyn, Ron Johnston, and David Manley. 2016. “Uncovering
Interactions in Multivariate Contingency Tables: A Multi-Level Modelling
Exploratory Approach.” *Methodological Innovations* 9.
<https://doi.org/10.1177/2059799116672874>.

Merlo, Juan. 2018. “Multilevel Analysis of Individual Heterogeneity and
Discriminatory Accuracy (MAIHDA) Within an Intersectional Framework.”
*Social Science & Medicine* 203: 74–80.
<https://doi.org/10.1016/j.socscimed.2017.12.026>.

Mood, Carina. 2010. “Logistic Regression: Why We Cannot Do What We Think
We Can Do, and What We Can Do about It.” *European Sociological Review*
26 (1): 67–82. <https://doi.org/10.1093/esr/jcp006>.

Prior, Lucy, and George Leckie. 2025. “Student Intersectional
Sociodemographic and School Variation in GCSE Final Grades in England
Following Covid-19 Examination Cancellations.” *Oxford Review of
Education* 51 (5): 763–84.
<https://doi.org/10.1080/03054985.2024.2407624>.

Rabe-Hesketh, Sophia, and Anders Skrondal. 2006. “Multilevel Modelling
of Complex Survey Data.” *Journal of the Royal Statistical Society:
Series A (Statistics in Society)* 169 (4): 805–27.
<https://doi.org/10.1111/j.1467-985X.2006.00426.x>.

Rodriguez-Lopez, Merida, Juan Merlo, Raquel Perez-Vicente, Peter Austin,
and George Leckie. 2020. “Cross-Classified Multilevel Analysis of
Individual Heterogeneity and Discriminatory Accuracy (MAIHDA) to
Evaluate Hospital Performance: The Case of Hospital Differences in
Patient Survival After Acute Myocardial Infarction.” *BMJ Open* 10 (10):
e036130. <https://doi.org/10.1136/bmjopen-2019-036130>.

Savitsky, Terrance D., and Daniell Toth. 2016. “Bayesian Estimation
Under Informative Sampling.” *Electronic Journal of Statistics* 10 (1):
1677–708. <https://doi.org/10.1214/16-EJS1153>.

Shorrocks, Anthony F. 2013. “Decomposition Procedures for Distributional
Analysis: A Unified Framework Based on the Shapley Value.” *The Journal
of Economic Inequality* 11 (1): 99–126.
<https://doi.org/10.1007/s10888-011-9214-z>.
