# MAIHDA: Multilevel Analysis of Individual Heterogeneity and Discriminatory Accuracy

[![CRAN
status](https://www.r-pkg.org/badges/version/MAIHDA)](https://CRAN.R-project.org/package=MAIHDA)
[![CRAN
downloads](https://cranlogs.r-pkg.org/badges/MAIHDA)](https://CRAN.R-project.org/package=MAIHDA)
[![R-CMD-check](https://github.com/hdbt/MAIHDA/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/hdbt/MAIHDA/actions/workflows/R-CMD-check.yaml)
[![R](https://img.shields.io/badge/R-%3E%3D4.1.0-blue)](https://www.r-project.org/)
[![License:
MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Codecov test
coverage](https://codecov.io/gh/hdbt/MAIHDA/branch/main/graph/badge.svg)](https://app.codecov.io/gh/hdbt/MAIHDA?branch=main)
[![Lifecycle:
stable](https://img.shields.io/badge/lifecycle-stable-blue.svg)](https://lifecycle.r-lib.org/articles/figures/lifecycle-stable.svg)

## Overview

The MAIHDA package provides a comprehensive toolkit for conducting
Multilevel Analysis of Individual Heterogeneity and Discriminatory
Accuracy (MAIHDA). This approach is particularly valuable for examining
intersectional inequalities in health and social outcomes by considering
the joint effects of multiple social categories (e.g., gender, race,
socioeconomic status).

## Key Features

- **One-call Workflow**:
  [`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) fits
  the null *and* adjusted models, summarises the VPC/ICC and the PCV
  decomposition (additive vs. intersectional), and (optionally) compares
  across a higher-level group in a single call
- **[Interactive Dashboard](https://hdbt.shinyapps.io/shiny/)**: A
  fully-featured Shiny application
  ([`run_maihda_app()`](https://hdbt.github.io/MAIHDA/reference/run_maihda_app.md))
  for no-code exploratory data analysis and model fitting
- **Model Fitting**: Multiple engines — `lme4` (frequentist), `brms`
  (Bayesian), `WeMix` (design-weighted pseudo-likelihood), and `ordinal`
  ([`ordinal::clmm`](https://rdrr.io/pkg/ordinal/man/clmm.html), for
  cumulative/ordered-factor outcomes)
- **Design-Weighted MAIHDA**: Survey/sampling weights via
  `sampling_weights` fit a population-weighted model using WeMix
  pseudo-maximum likelihood via `engine = "wemix"` or a brms
  pseudo-posterior via `engine = "brms"`.
- **Summaries & Decompositions**: Variance partition coefficients
  (VPC/ICC), stratum-specific estimates, stepwise Proportional Change in
  Variance (PCV), and order-invariant PCV attribution via Shapley values
  / dominance analysis
  ([`pcv_importance()`](https://hdbt.github.io/MAIHDA/reference/pcv_importance.md))
- **Multiple Prediction Types**: Individual-level and stratum-level
  predictions
- **Visualizations**: Predicted stratum values, VPC visualizations,
  mean-prediction vs. stratum-effect diagnostics, and observed
  vs. shrunken estimates, with multiplicity correction for flagged
  strata
- **Group Comparison**:
  [`compare_maihda_groups()`](https://hdbt.github.io/MAIHDA/reference/compare_maihda_groups.md)
  contrasts the between-stratum *share* of variance (VPC/ICC) and the
  between-/within-stratum variance components across levels of a
  higher-level variable such as country or region.
- **Contextual Cross-Classified MAIHDA**: `context = "school"` crosses
  the intersectional strata with a place/institution level (school,
  hospital, region)

## Installation

You can install the development version from GitHub:

``` r

# install.packages("devtools")
devtools::install_github("hdbt/MAIHDA")
```

or the current stable version from CRAN:

``` r

install.packages("MAIHDA")
```

## Quick Start: 30 Seconds to MAIHDA

``` r

library(MAIHDA)
data("maihda_health_data")

# Everything in one call: null + adjusted fit, VPC/ICC summary, and PCV decomposition.
analysis <- maihda(BMI ~ Age + Gender + Race + Education + (1 | Gender:Race:Education),
                   data = maihda_health_data)
analysis
summary(analysis)                     # null model: VPC/ICC, variance components
summary(analysis, which = "adjusted") # adjusted model: dimension main effects

plot(analysis, type = "vpc")
plot(analysis, type = "effect_decomp")
plot(analysis, type = "predicted", highlight_interactions = TRUE)
plot(analysis) # plots all plot types
```

## Main Functions

Start with
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md). The
table [Which function should I
use?](https://hdbt.github.io/MAIHDA/articles/introduction.html#which-function-should-i-use)
in the introduction says when to use the others.

### `maihda()`

A wrapper that runs the standard two-model MAIHDA workflow: it fits the
**null** model (covariates only) and the **adjusted** model (plus the
dimensions’ additive main effects), summarises the null-model VPC/ICC,
and reports the **PCV** (the additive share of the intersectional
inequality). When a `group` is supplied it also runs this decomposition
within each group. Alternatively, `decomposition = "crossed-dimensions"`
reads the additive/interaction split off a *single* model that enters
each dimension’s main effect as a random intercept. Returns one
`maihda_analysis` object with
[`print()`](https://rdrr.io/r/base/print.html),
[`summary()`](https://rdrr.io/r/base/summary.html), and
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) methods

### `maihda_table()`

Assembles the two standard MAIHDA write-up deliverables from a fitted
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) analysis
(or a single
[`fit_maihda()`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md)
model) in one call: (a) a **model-results table** contrasting the null
(Model 1) and adjusted (Model 2) fits — intercept, between-stratum
variance and SD, VPC/ICC, the PCV, and (for a binary outcome) the AUC
and Median Odds Ratio — and (b) a **ranked-strata table** ordering every
stratum by its predicted outcome (from the adjusted model by default),
with 95% intervals and the stratum random effect. The `$models` data
frame is numeric and export-ready
([`write.csv()`](https://rdrr.io/r/utils/write.table.html) /
[`knitr::kable()`](https://rdrr.io/pkg/knitr/man/kable.html));
[`print()`](https://rdrr.io/r/base/print.html) renders the familiar
“estimate \[low, high\]” layout plus the top/bottom strata. It adapts to
every fit type (crossed-dimensions shares, contextual
`Context share (VPC)`) and engine (lme4/brms/WeMix/ordinal); for an
ordinal model the intercept row is `NA` and the category thresholds are
reported by [`summary()`](https://rdrr.io/r/base/summary.html), not the
table. For a longitudinal (growth-curve) fit each stratum is a
trajectory rather than a single ranked value, so `$strata` is `NULL`
(with a `$strata_note` pointing to `predict(type = "strata")` /
`plot(type = "trajectories")`); the `$models` table is still produced.

``` r

analysis <- maihda(BMI ~ Age + Gender + Race + (1 | Gender:Race), data = maihda_health_data)
tab <- maihda_table(analysis)
tab          # printed: Model 1 vs Model 2 table + highest/lowest strata
tab$models   # numeric, export-ready results table
tab$strata   # all strata ranked by predicted BMI
```

### `make_strata()`

Creates intersectional strata from multiple categorical variables with
optional minimum count filtering.

### `fit_maihda()`

Fits **one** multilevel model, the building block of
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md). Use it
when you need a single model; for the full analysis (null model,
adjusted model and PCV) call
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md).

It uses the lme4 (default), brms, WeMix (design-weighted, via
`sampling_weights`), or ordinal
([`ordinal::clmm`](https://rdrr.io/pkg/ordinal/man/clmm.html), selected
automatically for ordered-factor outcomes) engine. Supports various
families including gaussian, binomial, poisson, negbinomial
(overdispersed counts; theta estimated via
[`lme4::glmer.nb()`](https://rdrr.io/pkg/lme4/man/glmer.nb.html) or
brms’s `shape` parameter, with the VPC using the latent-scale level-1
variance of Nakagawa, Johnson & Schielzeth 2017), and ordinal/cumulative
(proportional-odds models for ordered outcomes; latent-scale VPC with
pi^2/3 logit / 1 probit level-1 variance, response-scale predictions as
expected category scores).

### Contextual cross-classified MAIHDA (`context =`)

The *cross-classified* design crosses individuals’ intersectional strata
with a higher-level **context** – hospitals (patient survival), schools
(student achievement), neighbourhoods. Pass `context = "school"` to
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) (or to
[`fit_maihda()`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md)
for a single model) to fit
`outcome ~ covars + (1 | stratum) + (1 | school)` in one model; the
summary then splits the unexplained variance into **between-stratum**
(intersectional, net of the context), **between-context** (the general
contextual effect), and **residual**, and `plot(type = "context_vpc")`
visualises the partition.

``` r

data(maihda_country_data)
# Strata (gender x SES) crossed with country in ONE model -- contrast with
# group = "country", which instead fits an independent model per country.
a <- maihda(math ~ 1 + (1 | gender:ses), data = maihda_country_data,
            context = "country")
a$summary$context$vpc_context_total  # the country share of unexplained variance
plot(a, type = "context_vpc")
```

A context with few levels (like these 6 countries) identifies its
variance weakly with either engine (see
[`?fit_maihda`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md));
prefer many-level contexts for serious use.

### `summary()`

Provides comprehensive model summaries including:

- Variance Partition Coefficient (VPC/ICC)
- Variance components decomposition
- Stratum-specific random effects
- Optional bootstrap confidence intervals

### `predict_maihda()`

Makes predictions at two levels:

- **Individual**: Full predictions including random effects
- **Strata**: Stratum-specific random effects with uncertainty

### `plot()`

Creates various visualizations:

- **Predicted**: Predicted stratum values with confidence intervals
- **VPC plots**: Visualizes variance partitioning
- **Observed vs. Shrunken**: Shows shrinkage of stratum estimates
- **Effect Decomp**: Additive versus specific interaction decompositions

### `plot_prediction_deviation_panels()`

Creates a two-panel dashboard for visualizing predicted values and
highlighting the most notable cases or strata. What counts as notable
depends on the model type — the largest deviation from the mean
prediction (Gaussian/Poisson), the largest absolute deviance residual
(binomial), or the most surprising observation (ordinal).

### `compare_maihda()`

Compares VPC/ICC across multiple models with optional bootstrap
confidence intervals, and (by default, `ic = TRUE`) appends relative-fit
information criteria — AIC/BIC for the likelihood engines, WAIC/LOOIC
for brms — for comparing model structures.

### `maihda_ic()`

Reports the relative-fit information criteria for one or more models (or
a [`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md)
analysis, expanded into its null and adjusted models) to help choose
between model *structures* — a question the VPC/PCV do not address.
AIC/BIC for the likelihood engines (lme4, ordinal) and the Bayesian
WAIC/LOOIC for brms, with a `delta` column from the best model. REML
`lmer` fits are refitted with ML so AIC/BIC are comparable across models
with different fixed effects (the null-vs-adjusted case).

### `compare_maihda_groups()`

Compares the between-stratum *share* of variance (VPC/ICC) and the
between-/within-stratum variance components across the levels of a
higher-level grouping variable such as country, region, or survey wave,
fitting a stratified MAIHDA model per group.

### `calculate_pcv()`

Calculates the proportional change in between-stratum variance (PCV)
between two models.

- Formula: PCV = (Var_model1 - Var_model2) / Var_model1
- Point estimate works across all fitting engines (`lme4`, `brms`,
  `WeMix`, `ordinal`)
- Supports bootstrap confidence intervals for lme4 models

### `stepwise_pcv()`

Evaluates multiple sequential models by iteratively adding covariates
step-by-step. Each step’s PCV is the change in between-stratum variance
contributed by a predictor given the variables already in the model. For
a binary outcome it also reports the discriminatory-accuracy trajectory
(`AUC`, the step/total change in AUC, and `MOR`) alongside the PCV, so
the strata’s discriminatory accuracy can be tracked as covariates are
added. Pass `context =` to run it as a contextual cross-classified model
(a `(1 | context)` intercept held in every step, as in
`maihda(context = )`): the reported PCV is then net of the context, and
a `Context_Variance` column reports the absolute between-context
variance component (not a share of the total).

### `pcv_importance()`

The order-*invariant* counterpart of
[`stepwise_pcv()`](https://hdbt.github.io/MAIHDA/reference/stepwise_pcv.md):
apportions the full-model PCV fairly across the predictors, so each
variable’s contribution no longer depends on its entry order.
`method = "shapley"` (default) averages each variable’s marginal PCV
over all entry orders — exact up to ~10 variables (all subset models fit
once and cached), Monte-Carlo permutation sampling with per-variable MC
standard errors beyond; `method = "dominance"` adds Budescu’s
conditional/complete dominance detail (general dominance = the Shapley
values). Contributions are signed (a suppressor shows up as negative)
and always sum exactly to the full-model Total PCV (the Shapley
efficiency property). Attribute among the stratum dimensions to split
the additive share across dimensions, or among covariates as an
order-free variance-importance measure; optional parametric-bootstrap
CIs per contribution (`bootstrap = TRUE`, lme4 only).

### Longitudinal (growth-curve) MAIHDA

Supply `id` and `time` to
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) for a
3-level growth-curve MAIHDA (occasions within individuals within strata,
with random intercept *and* slope on time at both levels), the
life-course extension of Bell, Evans, Holman & Leckie (2024). The
between-stratum VPC is then time-varying, and
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) reports
the PCV separately for the baseline (intercept) and the slope variance —
the additive-vs-multiplicative split of the intersectional *trajectory*
inequality.
[`fit_maihda()`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md)
takes the same two arguments and fits a single growth model.

``` r

data(maihda_long_data)   # 600 persons x 5 waves; gender x ethnicity x education strata

# Null and adjusted 3-level growth models in one call
analysis <- maihda(wellbeing ~ wave + (1 | gender:ethnicity:education),
                   data = maihda_long_data, id = "id", time = "wave")

# Null model: the time-varying VPC
summary(analysis)                         # baseline VPC + the VPC trajectory over waves
plot(analysis, type = "vpc_trajectory")   # VPC(t) curve
plot(analysis, type = "trajectories")     # predicted per-stratum mean trajectories

# Null against adjusted model: the additive-vs-multiplicative PCV
analysis$pcv                              # PCV_intercept (baseline) and PCV_slope (trajectory)
plot(analysis, type = "pcv_trajectory")
```

### `run_maihda_app()`

Launches a locally-hosted, interactive Shiny Dashboard that exposes the
core functionalities for data modeling, visualization, and summarization
visually.

## Using brms for Bayesian Inference

``` r

# Requires brms package
analysis_brms <- maihda(
  BMI ~ Age + Gender + Race + Education + (1 | Gender:Race:Education),
  data = maihda_health_data,
  engine = "brms",
  chains = 4,
  iter = 2000
)

analysis_brms            # VPC/ICC with its credible interval, and the PCV
summary(analysis_brms)   # null model
```

## Design-Weighted MAIHDA (Survey Data)

For complex-survey data (NHANES, PISA, …), pass the sampling-weight
column via `sampling_weights`. Survey weights are **not** lme4
`weights=` (those are precision weights), so the fit routes through
[`WeMix::mix()`](https://american-institutes-for-research.github.io/WeMix/reference/mix.html)
– weighted pseudo-maximum-likelihood (Rabe-Hesketh & Skrondal 2006) –
and `engine = "lme4"` with sampling weights is an error rather than a
silent misfit.

``` r

# One call: design-weighted null + adjusted models and PCV. The engine switches
# to "wemix" automatically (install WeMix from CRAN).
analysis <- maihda(
  outcome ~ age + (1 | gender:race:education),
  data = survey_data,
  sampling_weights = "person_weight"
)
analysis            # design-weighted VPC/ICC and PCV
summary(analysis)   # sandwich (robust) SEs
# Works across the toolkit: stepwise PCV, group comparison, prediction, plots,
# and the design-weighted AUC for binary outcomes.
stepwise_pcv(strata_data, "outcome", c("gender", "race", "education"),
             sampling_weights = "person_weight")

# Bayesian alternative: weights enter as likelihood weights (pseudo-posterior --
# point estimates target the population-weighted estimand, not full design-based
# inference; credible intervals are not design-based).
maihda(outcome ~ age + (1 | gender:race:education), data = survey_data,
       engine = "brms", sampling_weights = "person_weight")
```

## Stepwise Proportional Change in Variance (PCV)

``` r

# Incrementally track the explained variables interactively
stepwise_results <- stepwise_pcv(
  data = data,
  outcome = "health_outcome",
  vars = c("gender", "race", "age")
)
print(stepwise_results)
```

## Order-Invariant PCV Attribution (Shapley / Dominance)

[`stepwise_pcv()`](https://hdbt.github.io/MAIHDA/reference/stepwise_pcv.md)’s
step contributions depend on the order the variables enter.
[`pcv_importance()`](https://hdbt.github.io/MAIHDA/reference/pcv_importance.md)
removes that dependence: it averages each variable’s marginal PCV over
all entry orders, with dominance analysis available under the same roof.

``` r

imp <- pcv_importance(
  data = data,
  outcome = "health_outcome",
  vars = c("gender", "race", "age")   # order does not matter
)
print(imp)   # signed contributions; sum = full-model Total PCV (efficiency)
plot(imp)    # bar chart of the attribution

# Budescu dominance analysis: adds conditional / complete dominance detail
pcv_importance(data, "health_outcome", c("gender", "race", "age"),
               method = "dominance")

# Monte-Carlo Shapley for many variables (exact needs 2^k - 1 subset fits)
set.seed(1)
pcv_importance(data, "health_outcome", many_vars,
               approx = "montecarlo", n_perm = 2000)
```

## Tidy output (`broom`)

[`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
[`glance()`](https://generics.r-lib.org/reference/glance.html) methods
turn a fitted model or analysis into tidy data for tables (`gt`,
`flextable`) and `ggplot2`, reading the quantities
[`summary()`](https://rdrr.io/r/base/summary.html) computes:

``` r

analysis <- maihda(BMI ~ Age + Gender + Race + Education + (1 | Gender:Race:Education),
                   data = maihda_health_data)

# One-row headline: VPC/ICC, PCV, AUC/MOR (binary), additive/interaction shares, n.
# This row has no equivalent in broom.mixed/easystats -- PCV needs the null+adjusted pair.
glance(analysis)

# Per-estimate tidy frames (broom's term/estimate/std.error/conf.low/conf.high shape):
tidy(analysis)                          # stratum (intersection) effects, with labels
tidy(analysis, component = "variance")  # variance components

# Fixed effects add statistic/df/p.value to that shape (Gaussian: a t on
# containment degrees of freedom; GLMM, WeMix and clmm: a Wald z, df NA):
tidy(analysis, component = "fixed", which = "adjusted")

# A caterpillar plot in two lines:
library(ggplot2)
tidy(analysis) |>
  ggplot(aes(reorder(label, estimate), estimate, ymin = conf.low, ymax = conf.high)) +
  geom_pointrange() + coord_flip()
```

## Interactive Shiny App

You can access a live, cloud-hosted version of the MAIHDA interactive
dashboard directly in your browser without installing R:
**<https://hdbt.shinyapps.io/shiny/>**

Alternatively, you can run all analyses described above in the browser
locally by typing:

``` r

library(MAIHDA)
run_maihda_app()
```

## Documentation

For detailed documentation and examples, see the package vignette:

``` r

vignette("introduction", package = "MAIHDA")
```

## Dependencies

**Required:**

- R (\>= 4.1.0)
- lme4 (\>= 1.1-27)
- ggplot2 (\>= 3.4.0)
- dplyr (\>= 1.0.0)
- tidyr (\>= 1.1.0)
- reformulas, cli, generics, patchwork, ggrepel, tidyselect, stats,
  tibble, rlang

**Optional:**

- brms (\>= 2.15.0) - for Bayesian models
- WeMix (\>= 4.0.0) - for design-weighted (survey) models via
  `sampling_weights`
- ordinal - for cumulative link mixed models
- MASS - for fixed-theta negative-binomial family objects
- future - for running bootstrap refits in parallel
  ([`?maihda_parallel`](https://hdbt.github.io/MAIHDA/reference/maihda_parallel.md))
- shiny, bslib, DT, plotly, shinyjs, shinycssloaders, future, promises -
  for the interactive dashboard
  ([`run_maihda_app()`](https://hdbt.github.io/MAIHDA/reference/run_maihda_app.md))
- haven - for uploading SPSS (.sav) / Stata (.dta) files in the
  dashboard
- knitr, rmarkdown - for building vignettes

Bootstrap confidence intervals use a parametric bootstrap via
`lme4::simulate()` /
[`lme4::refit()`](https://rdrr.io/pkg/lme4/man/refit.html); no external
bootstrap package is required.

## References

- Evans, C. R., Williams, D. R., Onnela, J. P., & Subramanian, S. V.
  (2018). A multilevel approach to modeling health inequalities at the
  intersection of multiple social identities. *Social Science &
  Medicine*, 203, 64-73.

- Merlo, J. (2018). Multilevel analysis of individual heterogeneity and
  discriminatory accuracy (MAIHDA) within an intersectional framework.
  *Social Science & Medicine*, 203, 74-80.

## Contributing

Contributions are welcome! Please feel free to submit a Pull Request.

## License

This project is licensed under the MIT License - see the
[LICENSE](https://hdbt.github.io/MAIHDA/LICENSE) file for details.

## Citation

If you use this package in your research, please cite:

``` text
Bulut (2025). *MAIHDA: Multilevel Analysis of Individual Heterogeneity and Discriminatory Accuracy.* R package version 0.3.1, https://github.com/hdbt/MAIHDA. doi: 10.32614/CRAN.package.MAIHDA
```

A BibTeX entry for LaTeX users is:

``` bibtex
@Manual{Bulut2025MAIHDA,
  title  = {MAIHDA: Multilevel Analysis of Individual Heterogeneity and Discriminatory Accuracy},
  author = {Hamid Bulut},
  year   = {2025},
  note   = {R package version 0.3.1},
  url    = {https://github.com/hdbt/MAIHDA},
  doi    = {10.32614/CRAN.package.MAIHDA}
}
```
