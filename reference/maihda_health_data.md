# NHANES Health Data Subset for MAIHDA Use

A pedagogical subset of the National Health and Nutrition Examination
Survey (NHANES) dataset, serving as a real-world example for Multilevel
Analysis of Individual Heterogeneity and Discriminatory Accuracy
(MAIHDA). Contains selected records demonstrating intersectional
demographic health inequalities.

## Usage

``` r
maihda_health_data
```

## Format

A data frame with 3,000 rows and 7 variables:

- BMI:

  Body Mass Index (kg/m^2), a continuous outcome variable.

- Obese:

  Factor indicating obesity status (No/Yes).

- Age:

  Age in years at screening, a continuous covariate.

- Gender:

  Gender of the participant (male/female).

- Race:

  Self-reported race/ethnicity.

- Education:

  Educational attainment level.

- Poverty:

  Poverty to income ratio, a continuous covariate. Some values may be
  missing.

## Source

Derived from the `NHANES` R package. Original data collected by the
Centers for Disease Control and Prevention (CDC).

## Note

This is a teaching/illustration dataset only. It is a non-random
subsample and does **not** carry the NHANES survey weights or complex
sampling design, so results are **not** survey-representative and should
not be used for substantive population inference. (For your own survey
data, the package supports design-weighted MAIHDA via the
`sampling_weights` argument of
[`fit_maihda`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md) /
[`maihda`](https://hdbt.github.io/MAIHDA/reference/maihda.md).)

## Examples

``` r
data(maihda_health_data)
# \donttest{
# Null and adjusted model, VPC/ICC and PCV:
analysis <- maihda(BMI ~ Age + Gender + Race + Education + (1 | Gender:Race:Education),
                   data = maihda_health_data)
analysis
#> MAIHDA Analysis
#> ===============
#> 
#> Null formula:    BMI ~ Age + (1 | stratum)
#> Adjusted formula:BMI ~ Age + Gender + Race + Education + (1 | stratum)
#> Engine: lme4 | Family: gaussian
#> VPC/ICC (null): 0.0627
#> PCV (null -> adjusted): 0.5957
#> Between-stratum variance: 2.9001 (null) -> 1.1724 (adjusted)
#>   Variance basis: as fitted (REML for Gaussian lmer, matching summary())
#>   ~59.6% of the between-stratum variance is additive (the dimensions' main
#>   effects); the remainder is the between-stratum variance remaining after the
#>   additive main effects -- a model-dependent quantity
#> Strata: 50
#> Intersectional interactions: 1 of 50 strata flagged (95% interval, BH-adjusted)
#>   strongest: male × White × Some College (+1.359, above)
#> 
#> Use summary() for variance components and plot(type = ...) for figures.
#> 
# }
```
