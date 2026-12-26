# Contrasts of predicted stratum means

Estimates differences, differences-in-differences and other linear
combinations of the predicted stratum means that
[`maihda_table()`](https://hdbt.github.io/MAIHDA/reference/maihda_table.md)
ranks, with standard errors and intervals from the joint uncertainty of
all the predictions. The covariance the strata share through the fixed
effects is counted, so each combination gets its own interval rather
than one assembled from the strata's separate intervals. The intervals
of two or more contrasts are simultaneous by default: they are widened
so that all of them hold at once with probability `conf_level`.

## Usage

``` r
maihda_contrasts(
  fit,
  contrasts,
  which = c("adjusted", "null"),
  conf_level = 0.95,
  interval = c("simultaneous", "pointwise"),
  bootstrap = FALSE,
  n_boot = 1000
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

- interval:

  `"simultaneous"` (default): the intervals of all the contrasts hold
  together at `conf_level`. `"pointwise"`: each interval holds for its
  own contrast. A single contrast has the same interval either way.

- bootstrap:

  If `TRUE`, take the multiplier of the intervals from a parametric
  bootstrap that refits the model `n_boot` times, which allows for the
  uncertainty of the variance estimates (see Details). Default `FALSE`.

- n_boot:

  Number of bootstrap draws if `bootstrap = TRUE`. Default 1000. The
  refits can run in parallel; see
  [`maihda_parallel`](https://hdbt.github.io/MAIHDA/reference/maihda_parallel.md).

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

  `"joint Wald"`: an interval from the joint covariance of the fixed and
  random effects, with the variance parameters taken as known; or
  `"parametric bootstrap"`

- interval:

  `"simultaneous"`: the intervals of all the rows hold together; or
  `"pointwise"`: each interval holds for its own contrast

- boundary:

  `TRUE` when a random-effect variance the predictions use is estimated
  at zero

The attribute `weights` holds the contrasts-by-strata weight matrix
(columns named by stratum ID), `vcov` the contrasts' covariance matrix,
`multiplier` the number of standard errors on either side of each
estimate, `reliability` the average reliability of the strata in the
contrasts (see Details) and `boundary_terms` the random-effect terms the
predictions use whose variance is estimated at zero. With
`bootstrap = TRUE`, `n_boot` holds the number of draws, `n_boot_ok`
those whose refit succeeded, `n_boot_singular` those among them with a
random-effect variance of the predictions estimated at zero,
`n_boot_nonconverged` those whose optimiser did not converge (they are
kept) and `interval_reliable` whether at most half did not.

## Details

**What is combined.** The predicted mean of a stratum is the value
[`maihda_table()`](https://hdbt.github.io/MAIHDA/reference/maihda_table.md)
reports in `$strata$predicted`: the mean over the stratum's rows of the
fixed part of the model plus the stratum's random effect (plus the
dimension random effects on a crossed-dimensions fit), weighted by the
prior weights when the fit has them. Context random effects are left
out. For a contrast with weights \\k\\ and predicted means \\m\\ the
estimate is \\k^\top m\\, so a single stratum with weight 1 returns its
table value, and its pointwise interval is the table's. All the strata
come from one fit: to compare the same strata between groups, such as
two countries, make the group one of the stratum dimensions.

**Uncertainty.** The standard error is \\\sqrt{k^\top D C D^\top k}\\,
where \\D\\ maps the fixed and random effects to the predicted means and
\\C\\ is their joint covariance from Henderson's mixed-model equations,
so the interval covers the realised stratum effects as well as the fixed
effects. The variance parameters are taken as known (a plug-in): the
standard error makes no allowance for the uncertainty of the variance
estimates (Kackar and Harville 1984). Every interval is the estimate
plus or minus a multiplier times the standard error, and `interval` and
`bootstrap` choose the multiplier.

**Simultaneous or pointwise.** With separate 95% intervals the chance
that at least one of them misses its true contrast grows with their
number. Simultaneous intervals (the default) share one larger
multiplier, set so that all of them hold at once with probability
`conf_level`; the dependence between contrasts, such as a reference
stratum they share, is counted (Hothorn, Bretz and Westfall 2008). All
the contrasts of one call are adjusted together, and those of another
call are a separate set: put the comparisons a conclusion rests on in
one call. `interval = "pointwise"` gives each contrast the interval it
would have alone. One contrast has the same interval either way.

**Without the bootstrap** the multiplier comes from the contrasts' joint
normal distribution with the variance estimates taken as known, by
numerical integration accurate to about 0.01 at the 95% level. The
intervals fall short of their nominal level when the stratum variance is
poorly estimated: when the predicted means have low reliability (few
rows per stratum, or little variance between strata), or when there are
few strata. The reliability of a stratum's mean is \\\tau^2 / (\tau^2 +
\sigma^2 / n)\\, with \\\tau^2\\ the stratum variance (the interaction
variance on a crossed-dimensions fit), \\\sigma^2\\ the residual
variance and \\n\\ the stratum's rows, or the sum of their prior
weights. When its average over the strata in a simultaneous set is below
0.5, a message says so and suggests `bootstrap = TRUE`, unless the
stratum variance is estimated at zero (see Boundary fits).

**With `bootstrap = TRUE`** the multiplier also carries the uncertainty
of the variance estimates. Each of `n_boot` draws simulates new random
effects and responses from the fit, refits the model, and measures how
far the refit's contrasts are from the draw's true ones, in the refit's
own standard errors (Chatterjee, Lahiri and Li 2008); the multiplier is
the critical value of the largest such distance in each draw, or of each
contrast's own when `interval = "pointwise"`. In a refit with the
stratum variance at or near zero, a contrast in which the fixed effects
cancel has almost no standard error, so a refit's standard error counts
as at least half that of the fit. The bootstrap intervals are
approximate too: they rest on the fitted model and its normal random
effects and residuals, and they still fall short when the stratum
variance is estimated close to zero (a reliability below about 0.2). Set
a seed with [`set.seed()`](https://rdrr.io/r/base/Random.html) to
reproduce them.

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
on an adjusted model, has a standard error at or near zero, with or
without the bootstrap. Such fits are flagged in `boundary` and warned
about.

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

Hothorn, T., Bretz, F., & Westfall, P. (2008). Simultaneous inference in
general parametric models. *Biometrical Journal*, 50(3), 346-363.
[doi:10.1002/bimj.200810425](https://doi.org/10.1002/bimj.200810425)

Chatterjee, S., Lahiri, P., & Li, H. (2008). Parametric bootstrap
approximation to the distribution of EBLUP and related prediction
intervals in linear mixed models. *The Annals of Statistics*, 36(3),
1221-1245. [doi:10.1214/07-AOS512](https://doi.org/10.1214/07-AOS512)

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
#> Model: adjusted model | Intervals: 95% simultaneous, 2 contrasts
#> 
#>               Contrast Estimate    SE        Interval
#>   black_vs_white_women    3.056 0.952  [0.964, 5.148]
#>  gender_gap_difference   -1.512 1.305 [-4.378, 1.355]
#> 
#> Wald intervals from the joint covariance of the fixed and random effects,
#> taking the variance estimates as known. The 2 contrasts are adjusted
#> together: each interval is the estimate -/+ 2.20 standard errors, so that
#> all of them hold at once with 95% confidence. Contrasts from another call
#> are a separate set.

# Every other stratum of women against one reference, as one set
women <- setdiff(as.character(si$stratum[si$Gender == "female"]), A)
vs_reference <- setNames(lapply(women, function(k) setNames(c(1, -1), c(k, A))),
                         si$label[match(women, si$stratum)])
maihda_contrasts(a, vs_reference)
#> The stratum means in these contrasts have low reliability (0.43 on average), so the intervals are likely too narrow to hold together at 95%. bootstrap = TRUE allows for the uncertainty of the variance estimates.
#> Contrasts of predicted stratum means
#> Model: adjusted model | Intervals: 95% simultaneous, 24 contrasts
#> 
#>                            Contrast Estimate    SE        Interval
#>        female × Mexican × 8th Grade    3.489 0.955  [0.566, 6.413]
#>        female × White × High School    2.072 0.534  [0.436, 3.708]
#>     female × White × 9 - 11th Grade    2.563 0.672  [0.506, 4.620]
#>     female × Hispanic × High School    2.633 1.040 [-0.551, 5.816]
#>       female × White × Some College    1.868 0.483  [0.388, 3.348]
#>    female × Hispanic × College Grad    0.621 1.093 [-2.726, 3.968]
#>    female × Hispanic × Some College    1.016 1.005 [-2.060, 4.093]
#>        female × Black × High School    6.308 0.862  [3.667, 8.949]
#>       female × Black × Some College    4.347 0.745  [2.067, 6.627]
#>       female × Other × College Grad   -1.787 0.856 [-4.408, 0.835]
#>     female × Mexican × College Grad    1.072 1.271 [-2.820, 4.964]
#>        female × Other × High School    1.654 1.220 [-2.082, 5.389]
#>       female × Other × Some College   -0.824 0.921 [-3.643, 1.995]
#>     female × Mexican × Some College    1.325 1.009 [-1.765, 4.416]
#>       female × Hispanic × 8th Grade    2.555 1.187 [-1.081, 6.191]
#>          female × White × 8th Grade    1.939 1.014 [-1.164, 5.043]
#>          female × Other × 8th Grade   -0.385 1.201 [-4.063, 3.293]
#>   female × Mexican × 9 - 11th Grade    2.547 1.113 [-0.860, 5.953]
#>      female × Mexican × High School    3.642 1.062  [0.390, 6.895]
#>     female × Black × 9 - 11th Grade    4.394 0.976  [1.406, 7.382]
#>     female × Other × 9 - 11th Grade   -0.518 1.263 [-4.386, 3.349]
#>       female × Black × College Grad    3.056 0.952  [0.140, 5.973]
#>  female × Hispanic × 9 - 11th Grade    2.351 1.185 [-1.276, 5.979]
#>          female × Black × 8th Grade    3.280 1.418 [-1.063, 7.623]
#> 
#> Wald intervals from the joint covariance of the fixed and random effects,
#> taking the variance estimates as known. The 24 contrasts are adjusted
#> together: each interval is the estimate -/+ 3.06 standard errors, so that
#> all of them hold at once with 95% confidence. Contrasts from another call
#> are a separate set. The stratum means in these contrasts have low
#> reliability (0.43 on average), so the intervals are likely too narrow to
#> hold together at 95%. bootstrap = TRUE allows for the uncertainty of the
#> variance estimates.

# The same set with bootstrap intervals (refits the model 1000 times)
# maihda_contrasts(a, vs_reference, bootstrap = TRUE)
# }
```
