# Contrasts of predicted stratum means

Estimates differences, differences-in-differences and other linear
combinations of the predicted stratum means that
[`maihda_table()`](https://hdbt.github.io/MAIHDA/reference/maihda_table.md)
ranks, with standard errors and intervals from the joint uncertainty of
all the predictions. The covariance the strata share through the fixed
effects is counted, so each combination gets its own interval rather
than one assembled from the strata's separate intervals.

## Usage

``` r
maihda_contrasts(
  fit,
  contrasts,
  which = c("adjusted", "null"),
  conf_level = 0.95
)
```

## Arguments

- fit:

  A `maihda_analysis` from
  [`maihda`](https://hdbt.github.io/MAIHDA/reference/maihda.md) or a
  `maihda_model` from
  [`fit_maihda`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md),
  fitted with `engine = "lme4"` and `family = "gaussian"`.

- contrasts:

  A named list of contrasts, each a numeric vector of weights named by
  stratum ID (see Details). A single named numeric vector is taken as
  one contrast. Unnamed contrasts are named `contrast_1`, `contrast_2`,
  and so on.

- which:

  For a two-model analysis, the model whose predicted means are
  combined: `"adjusted"` (default) or `"null"`. Ignored for a
  crossed-dimensions analysis or a single model.

- conf_level:

  Confidence level of the intervals. Default 0.95.

## Value

A data frame of class `maihda_contrasts` with one row per contrast:

- contrast:

  the contrast's name

- estimate:

  the linear combination of the predicted stratum means

- std_error:

  its standard error

- lower, upper:

  the interval bounds

- conf_level:

  the confidence level

- model:

  the model whose predictions were combined: `"adjusted"`, `"null"`,
  `"crossed-dimensions"` or `"model"` (a single
  [`fit_maihda()`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md)
  model)

- method:

  `"joint Wald"`: a Wald interval from the joint covariance of the fixed
  and random effects, with the variance parameters taken as known

- interval:

  `"pointwise"`: each interval holds for its own contrast

- boundary:

  `TRUE` when a random-effect variance the predictions use is estimated
  at zero

The attribute `weights` holds the contrasts-by-strata weight matrix
(columns named by stratum ID), `vcov` the contrasts' covariance matrix
and `boundary_terms` the random-effect terms the predictions use whose
variance is estimated at zero.

## Details

**What is combined.** The predicted mean of a stratum is the value
[`maihda_table()`](https://hdbt.github.io/MAIHDA/reference/maihda_table.md)
reports in `$strata$predicted`: the mean over the stratum's rows of the
fixed part of the model plus the stratum's random effect (plus the
dimension random effects on a crossed-dimensions fit), weighted by the
prior weights when the fit has them. Context random effects are left
out. For a contrast with weights \\k\\ and predicted means \\m\\ the
estimate is \\k^\top m\\, so a single stratum with weight 1 returns its
table value and interval.

**Uncertainty.** The standard error is \\\sqrt{k^\top D C D^\top k}\\,
where \\D\\ maps the fixed and random effects to the predicted means and
\\C\\ is their joint covariance from Henderson's mixed-model equations,
so the interval covers the realised stratum effects as well as the fixed
effects. The variance parameters are taken as known (a plug-in): the
intervals make no allowance for the uncertainty of the variance
estimates (Kackar and Harville 1984), and with few strata, or a stratum
variance estimated near zero, they run short of their nominal level.
They are pointwise Wald intervals, one per contrast, with no adjustment
for multiplicity; the contrasts' joint covariance matrix is returned in
`attr(, "vcov")` for simultaneous inference.

**Weights.** Each contrast is a numeric vector named by stratum ID, the
`stratum` column of `maihda_table(fit)$strata`; strata it does not name
get weight 0. The IDs are assigned when the strata are built, so take
them from the fit at hand: a fit to other data can number the same
strata differently. Any finite weights are allowed:
`c("3" = -1, "48" = 1)` is stratum 48 minus stratum 3,
`c("3" = 1, "48" = -1, "6" = -1, "2" = 1)` a difference-in-differences,
`c("48" = 1)` the predicted mean of stratum 48 and
`c("3" = 0.5, "48" = 0.5)` the average of two strata. The intercept
cancels only when the weights sum to zero. In a
difference-in-differences across a 2 x 2 of two dimensions, the main
effects of those dimensions cancel as well, leaving the stratum effects
and the covariates whose means differ between the four strata.

**Boundary fits.** When a random-effect variance the predictions use
(the stratum variance, or a dimension variance on a crossed-dimensions
fit) is estimated at zero, the intervals take those effects as exactly
zero, with no uncertainty. With the stratum variance at zero, a contrast
in which the fixed effects cancel, such as a difference-in-differences
on an adjusted model, has a standard error at or near zero. Such fits
are flagged in `boundary` and warned about.

**Supported fits.** Gaussian models fitted with lme4: the null and
adjusted models of a two-model
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md)
analysis, with or without `context`, crossed-dimensions analyses, and
single
[`fit_maihda()`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md)
models. Other engines and families, and growth (longitudinal) models,
are refused with an error.

## References

Henderson, C. R. (1975). Best linear unbiased estimation and prediction
under a selection model. *Biometrics*, 31(2), 423-447.
[doi:10.2307/2529430](https://doi.org/10.2307/2529430)

Bates, D., Maechler, M., Bolker, B., & Walker, S. (2015). Fitting linear
mixed-effects models using lme4. *Journal of Statistical Software*,
67(1), 1-48.
[doi:10.18637/jss.v067.i01](https://doi.org/10.18637/jss.v067.i01)

Kackar, R. N., & Harville, D. A. (1984). Approximations for standard
errors of estimators of fixed and random effects in mixed linear models.
*Journal of the American Statistical Association*, 79(388), 853-862.
[doi:10.1080/01621459.1984.10477102](https://doi.org/10.1080/01621459.1984.10477102)

## See also

[`maihda_table`](https://hdbt.github.io/MAIHDA/reference/maihda_table.md)
for the predicted stratum means and their IDs,
[`maihda`](https://hdbt.github.io/MAIHDA/reference/maihda.md).

## Examples

``` r
# \donttest{
data(maihda_health_data)
a <- maihda(BMI ~ Age + (1 | Gender:Race:Education), data = maihda_health_data)
#> maihda(): added the additive main effect(s) of the stratum dimension(s) Gender, Race, Education to the adjusted model; the null model excludes them. List them in the formula to specify the adjusted model explicitly.

# Stratum IDs of a 2 x 2 of Gender and Race among college graduates
si <- a$model_adjusted$strata_info
id <- function(gender, race) {
  as.character(si$stratum[si$Gender == gender & si$Race == race &
                            si$Education == "College Grad"])
}
A <- id("female", "White"); B <- id("female", "Black")
C <- id("male", "White");   D <- id("male", "Black")

maihda_contrasts(a, list(
  black_vs_white_women = setNames(c(-1, 1), c(A, B)),
  gender_gap_difference = setNames(c(1, -1, -1, 1), c(A, B, C, D))
))
#> Contrasts of predicted stratum means
#> Model: adjusted model | Intervals: 95% pointwise
#> 
#>               Contrast Estimate    SE        Interval
#>   black_vs_white_women    3.056 0.952  [1.190, 4.923]
#>  gender_gap_difference   -1.512 1.305 [-4.069, 1.046]
#> 
#> Wald intervals from the joint covariance of the fixed and random effects,
#> taking the variance estimates as known.
# }
```
