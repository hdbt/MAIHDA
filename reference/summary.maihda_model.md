# Summarize MAIHDA Model

Provides a summary of a MAIHDA model including variance partition
coefficients (VPC/ICC) and stratum-specific estimates.

## Usage

``` r
# S3 method for class 'maihda_model'
summary(
  object,
  bootstrap = FALSE,
  n_boot = 1000,
  conf_level = 0.95,
  response_vpc = FALSE,
  seed = NULL,
  df_method = c("between-within", "normal", "bootstrap"),
  ...
)
```

## Arguments

- object:

  A maihda_model object from
  [`fit_maihda()`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md).

- bootstrap:

  Logical indicating whether to compute parametric bootstrap confidence
  intervals for VPC/ICC and, from the same refits, for the variance
  components (see the section Intervals for the variance components).
  Default is FALSE. Supported for lme4 models only; `brms` models always
  return a posterior credible interval (see Details), so
  `bootstrap = TRUE` is rejected for them. Each simulated response is
  refitted from the fitted model's estimates. A Gaussian model, and a
  `glmer` fit with `nAGQ = 0` or a
  [`diag()`](https://rdrr.io/r/base/diag.html), `cs()` or `ar1()` block,
  is refitted by
  [`lme4::refit()`](https://rdrr.io/pkg/lme4/man/refit.html), except
  that under the `nloptwrap` (the `lmer` default) and `bobyqa`
  optimisers a random-effect standard deviation below 0.01 (of the
  residual one for a Gaussian model) starts at zero, as their first step
  from just above zero is too small to leave it. Any other `glmer` fit,
  such as a binomial or count model, is refitted by a search with the
  `bobyqa` algorithm whose first steps are in proportion to the standard
  errors of the fixed effects, whatever optimiser fitted the model. A
  growth fit (`fit_maihda(id =, time =)`) is then refitted as
  [`fit_maihda()`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md)
  fits the model, from the further starting values and, for a `glmer`
  fit, across a variance bound (see
  [`fit_maihda`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md),
  arguments `time` and `stratum_slope`), and the best fit is kept, at
  two to five times the time of one refit for a Gaussian model and ten
  to thirty times for a binomial or count one. A draw of a
  crossed-dimensions model that estimates the between-strata variance at
  zero has no additive and interaction share, and is left out of their
  intervals, which are `NA` when too few other draws remain. For a
  negative-binomial model (`glmer.nb`) the bootstrap refits hold the
  dispersion parameter theta fixed at its original estimate, as
  [`lme4::refit()`](https://rdrr.io/pkg/lme4/man/refit.html) does, so
  the interval is conditional on the estimated theta (theta's own
  sampling uncertainty is not propagated). The `ordinal` (clmm) engine
  has no simulate/refit machinery, so `bootstrap = TRUE` is rejected
  there (use `engine = "brms"` for interval estimates). For a Gaussian
  model carrying lme4 precision `weights`, the simulated responses draw
  each residual at \\\sigma / \sqrt{w_i}\\, so the interval rests on the
  same \\\sigma^2 / w_i\\ semantics as the point estimate above.

- n_boot:

  Number of bootstrap samples if bootstrap = TRUE. Default is 1000. The
  refits can run in parallel; see
  [`maihda_parallel`](https://hdbt.github.io/MAIHDA/reference/maihda_parallel.md).

- conf_level:

  Confidence level for the VPC/ICC interval – the lme4 bootstrap CI or
  the brms posterior credible interval. Default is 0.95.

- response_vpc:

  Logical; for a binomial (lme4) model, also compute the response-scale
  VPC
  ([`maihda_vpc_response`](https://hdbt.github.io/MAIHDA/reference/maihda_vpc_response.md))
  and attach it as the `vpc_response` slot. It is estimated by
  simulation, so it is opt-in (default `FALSE`) and uses `seed` for
  reproducibility. For a Poisson or negative-binomial (lme4) model whose
  only random effect is the stratum intercept, the same slot receives
  the count-scale VPC of Leckie et al. (2020), a closed form that needs
  no seed. Ignored for other families, engines and random-effect
  structures.

- seed:

  Optional integer seed for the response-scale VPC simulation when
  `response_vpc = TRUE`.

- df_method:

  Reference distribution for the fixed-effect p-values and intervals of
  an `lme4` fit: `"between-within"` (default) a \\t\\ on containment
  degrees of freedom for a Gaussian fit and a z elsewhere, `"normal"` a
  z, `"bootstrap"` a null-restricted parametric bootstrap costing
  `n_boot` refits *per tested fixed-effect coefficient*. `"bootstrap"`
  is the reference to use for a GLMM term that is constant within a
  stratum, such as an adjusted model's dimension main effects. Every
  other engine uses a z regardless.

- ...:

  Additional arguments (not currently used).

## Value

A maihda_summary object containing:

- vpc:

  Variance Partition Coefficient (ICC); for lme4 with `bootstrap = TRUE`
  and for all brms models this includes
  `ci_lower`/`ci_upper`/`conf_level`. For a contextual cross-classified
  fit this is the *between-stratum* share of all unexplained variance
  (net of the context)

- variance_components:

  Data frame of variance components. For a contextual cross-classified
  fit (`fit_maihda(context = )`) each context appears as its own
  `Context: <name>` row. When an interval was computed
  (`bootstrap = TRUE` for lme4, always for brms), the columns `lower`
  and `upper` hold each variance's interval at `conf_level`, `NA` for
  the `Total` row and for a level-1 variance the model does not estimate
  (see the section Intervals for the variance components)

- longitudinal:

  For a longitudinal (growth-curve) fit, the time-varying summary:
  `vpc_t` (the VPC over a reporting grid, with bootstrap or posterior
  bands), the per-level variances over that grid, the stratum and
  individual covariance blocks, and the two *trajectory VPCs*
  `vpc_intercept` and `vpc_slope` described below, each with an interval
  in `vpc_intercept_ci` / `vpc_slope_ci` (a posterior credible interval
  for brms, a bootstrap interval for a bootstrapped lme4 fit, `NA`
  otherwise) and the basis in `trajectory_vpc_method`, and the interval
  of the between-stratum variance at the reference time in
  `var_stratum_ref_ci` (`NA` for an lme4 fit without the bootstrap).
  `NULL` for a cross-sectional fit

- context:

  For a contextual cross-classified fit, the stratum vs. context
  partition: per-context variances and shares, the contexts' total share
  (`vpc_context_total`, with an interval when bootstrapped or for brms),
  and the between-stratum share (`vpc_stratum`); for brms also each
  context's number of levels in the fitted data (`context_levels`), and
  [`print()`](https://rdrr.io/r/base/print.html) names a context with
  fewer than 10, whose variance depends on the prior on its standard
  deviation, and the realised partition in `realised`: the same
  quantities for the effects of the strata and context levels in the
  data (see the section Realised strata and contexts of
  [`maihda`](https://hdbt.github.io/MAIHDA/reference/maihda.md)); `NULL`
  otherwise

- discriminatory_accuracy:

  For a binomial/Bernoulli outcome, the `maihda_da` object (AUC + MOR)
  from
  [`maihda_discriminatory_accuracy`](https://hdbt.github.io/MAIHDA/reference/maihda_discriminatory_accuracy.md);
  `NULL` otherwise. A contextual fit (`fit_maihda(context = )`) is
  included – its headline AUC is the intersectional-scope concordance
  that excludes the context random effect. `NULL` for a
  crossed-dimensions fit (whose headline here is the
  additive/interaction decomposition) and a longitudinal fit

- count_vpc:

  For a log-link count model, the `approximation` the level-1 variance
  came from, the marginal count `lambda` (and `theta` /
  `lambda_effective` for the negative binomial) it was evaluated at, the
  `alternatives` all three approximations give at that `lambda`
  (`level1_variance` is the one used), and `low_count` – `TRUE` below
  the \\\lambda = 2\\ threshold above which Nakagawa et al. (2017)
  report the three agree. These are plug-in values at a single `lambda`:
  on the likelihood engines that is exactly the number in
  `variance_components`, but a `brms` summary works draw by draw and
  reports the posterior median of the level-1 variance there, which
  differs slightly. `NULL` for every other family.

- vpc_response:

  The response-scale VPC (`maihda_vpc_response`) when
  `response_vpc = TRUE` for a binomial lme4 model, including a
  contextual fit (the context variance enters the VPC denominator), and
  the count-scale VPC for a Poisson or negative-binomial lme4 model
  whose only random effect is the stratum intercept; `NULL` otherwise
  (including for crossed-dimensions and longitudinal fits)

- stratum_estimates:

  Data frame of stratum-specific random effects with labels if available

- fixed_effects:

  Fixed-effect estimates. For the lme4, WeMix and ordinal engines a data
  frame with `term`, `estimate`, `se`, `statistic`, `df`, `p_value` and
  the Wald interval `lower`/`upper` at `conf_level`; `df` is `NA`
  wherever the reference is a z. The lme4 standard errors are those of
  [`vcov()`](https://rdrr.io/r/stats/vcov.html), but for some binomial
  and count models (see the section Standard errors of a binomial or
  count model); the WeMix ones are its sandwich (robust) ones. For brms,
  the [`brms::fixef()`](https://rdrr.io/pkg/nlme/man/fixed.effects.html)
  matrix (posterior mean, `Est.Error` and the credible-interval
  quantiles at `conf_level`). Available in a tidy, engine-independent
  shape from `tidy(x, component = "fixed")`

- separation:

  `NULL`, or a list that names the factor levels without events and the
  coefficients they leave without a finite estimate (section “Levels
  without events”): `levels`, a data frame with one row per level
  (`level`, `outcome`, `n_rows`, and `reference`, whether it is the
  reference level), and `terms`, the coefficients' names

- conf_level:

  The interval level used for the fixed effects (and, when bootstrapped
  or Bayesian, the VPC)

- df_method:

  The reference distribution the `fixed_effects` table used,
  `"between-within"`, `"normal"` or `"bootstrap"`

- thresholds:

  For a cumulative (ordinal) clmm fit, the threshold (cut point)
  estimates with standard errors – the cumulative model's "intercepts";
  NULL otherwise

- model_summary:

  The engine's own summary of the fitted model, with the engine's own
  standard errors

- diagnostics:

  Fit-quality diagnostics (singular fit / convergence) carried over from
  the fitted model and reported by the print method

- strata_autobin_info:

  The auto-binning recipe carried over from the fitted model: for each
  numeric stratum dimension
  [`make_strata()`](https://hdbt.github.io/MAIHDA/reference/make_strata.md)
  discretised, its `breaks` and `labels`. The cut-points are quantiles
  of the analytic sample, so they define the strata (and hence the
  estimand); the print method reports them. An empty list when nothing
  was binned

## Note

For `lme4` models a VPC/ICC interval is obtained from a parametric
bootstrap (`bootstrap = TRUE`). For `brms` models the VPC/ICC is
summarised directly from the posterior draws: the reported estimate is
the posterior median of the per-draw VPC (\\E\[\sigma^2\]\\-based, not
the biased \\E\[\sigma\]^2\\) and the interval is a central credible
interval at `conf_level` (default 95%), so no `bootstrap` argument is
needed. The variance-components table of a cross-sectional `brms` fit
reports the posterior median of each variance component – the
between-stratum row is the variance the PCV and the Median Odds Ratio
use, and its `sd` the posterior median SD – with the total and the
proportions computed from those rows, and each component's credible
interval in `lower` and `upper`. The stratum proportion therefore equals
the headline VPC when the level-1 variance is fixed by the link and the
stratum is the only random effect, and differs from it slightly
otherwise, because the median of a ratio is not the ratio of medians; in
a crossed-dimensions fit, whose between-strata variance is the sum of
several components, the share those rows add up to can differ markedly
from the headline VPC when dimensions have few levels. With few strata
the posterior of a variance is right-skewed, and its median overstates
the variance (and with it the VPC and the Median Odds Ratio); the
overstatement shrinks as strata are added. A longitudinal fit's table
holds the posterior means of its covariance blocks. For non-Gaussian
`brms` families the level-1 (residual) variance uses the usual
latent-scale approximation. For the count families (Poisson, negative
binomial) the marginal expected counts are propagated *per draw* – from
the fixed-part linear-predictor draws and each draw's total
random-intercept variance – for the intercept-only VPC structures
(strata, crossed-dimensions, contextual), so the credible interval
reflects fixed-effect and random-effect variance uncertainty; the
negative-binomial `shape` draws are always propagated. A random-slope
(longitudinal) structure, whose per-row random-effect design that fast
path does not carry, instead holds the marginal expected counts at a
posterior-mean plug-in (constant across draws) to avoid an expensive
\\ndraws \times nobs\\ computation.

## Interpreting the VPC/ICC

The VPC is the between-stratum variance divided by the total
*unexplained* variance. For the canonical single-stratum model that
denominator is between-stratum + residual, but if the model includes
additional random effects (e.g. `(1 | site)`) their variance is included
in the denominator too (between-stratum + other random effects +
residual), so the VPC is the between-stratum *share* of all unexplained
variance. It is a conditional/residual ICC that excludes variance
captured by the fixed effects, so for models with covariates it is
conditional on them. It is most commonly read from the null model
`outcome ~ 1 + (1 | stratum)`, where it is the total between-stratum
share. For non-Gaussian families the level-1 (residual) variance uses a
latent/distributional approximation (\\\pi^2/3\\ for logistic;
\\\log(1 + 1/\lambda)\\ for Poisson per Stryhn et al. 2006 and
\\\log(1 + 1/\lambda + 1/\theta)\\ for the negative binomial per
Nakagawa, Johnson & Schielzeth 2017 – their `"delta"` and `"trigamma"`
alternatives are available via `fit_maihda(count_approximation = )`, and
the choice is reported in the printed summary and in `count_vpc` because
the three diverge materially below a marginal count of 2 – each
evaluated at a single *marginal* expected count \\\lambda\\: the mean
over the analytic sample of the row-level \\\lambda_i = \exp(x_i'\beta +
v_i/2)\\ – the fixed-part prediction with the log-normal correction for
the row's total random-effect variance \\v_i\\. The counts are averaged
*before* the transform, which is where the cited \\\lambda\\ is defined
and which reduces to Nakagawa et al.'s \\\lambda = \exp(\beta_0 +
\sigma^2/2)\\ in the null model; *not* at the conditional fitted means,
whose BLUPs would tie the level-1 variance to the realized random
effects), so the VPC is on that latent scale; for a *weighted* Gaussian
model the level-1 variance is the mean conditional residual variance,
\\\bar{\sigma^2 / w_i}\\, since the per-observation residual variance is
\\\sigma^2 / w_i\\. The stratum random effects represent the total
between-stratum deviation; they equal the *pure* intersectional
(interaction) component only when the additive main effects of the
strata variables are included in the model.

For a Poisson or negative-binomial model the VPC can also be computed on
the count scale itself, with no approximation of the level-1 variance
(Leckie et al., 2020): see
[`maihda_vpc_response`](https://hdbt.github.io/MAIHDA/reference/maihda_vpc_response.md),
or set `response_vpc = TRUE`.

## Standard errors of a binomial or count model

lme4 takes the standard errors of a binomial or count model from second
derivatives of its likelihood, by differences with one step for every
coefficient. That step does not suit a covariate far from zero, such as
a calendar year, or in very large or very small units, such as a wealth
in euros or a share of a few per mille; in data aggregated over many
thousands of events it can be too long for one in the hundreds, such as
a population density. The standard errors
[`vcov()`](https://rdrr.io/r/stats/vcov.html) and
[`summary()`](https://rdrr.io/r/base/summary.html) give for the lme4 fit
in `object$model` can then be a tenth of the right ones, or twice as
large. For such a model
[`summary()`](https://rdrr.io/r/base/summary.html) of the `maihda_model`
takes the derivatives with steps matched to each coefficient, so its
standard errors do not depend on where a covariate has its zero or on
its unit. That takes a fraction of the time the model took to fit, and
none when the covariate is centred and scaled. Where the derivatives
give no standard errors, those of lme4's formula without derivatives
(`vcov(object$model, use.hessian = FALSE)`) are reported, with a
warning.

## Fixed-effect reference distribution

A Gaussian `lme4` fit refers each Wald statistic to a \\t\\ on
*containment* (between-within) degrees of freedom, reported in the `df`
column: a term absorbed by a random-effect grouping is tested against
that grouping's units minus the terms it absorbs, and a term absorbed by
none against \\n\\ minus the random-effect levels. A random slope counts
as absorbing. Set `df_method = "normal"` for a z instead.

A GLMM, a WeMix pseudo-ML fit and an
[`ordinal::clmm`](https://rdrr.io/pkg/ordinal/man/clmm.html) fit have no
finite-sample \\t\\ and use the Wald z; a brms summary reports the
posterior. For Kenward-Roger or Satterthwaite, apply pbkrtest or
lmerTest to `x$model`.

`df_method = "bootstrap"` replaces that reference for an `lme4` fit with
at least one fixed-effect term, and is the one to use for a GLMM, whose
z is anticonservative for a term constant within a stratum, most of all
when the strata are few. For each fixed-effect coefficient the model is
refitted with that coefficient *constrained to zero*, `n_boot` responses
are simulated from the restricted fit, the full model is refitted on
each, and the observed Wald statistic is referred to the resulting
distribution of \\\|t^\*\|\\. The restricted fit of a growth model is
made as
[`fit_maihda()`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md)
makes the model's own fit, with the same refits from further starting
values
([`fit_maihda`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md),
arguments `time` and `stratum_slope`), and so is the full model's refit
on each draw (see `bootstrap`). The estimate and standard error are
unchanged. The p-value is \\(1 + \\\\\|t^\*\| \ge \|t\|\\) / (B + 1)\\
over the \\B\\ refits that succeeded, and the interval is the estimate
plus or minus a critical value read from the same draws, times the
standard error, so zero falls outside it exactly when the p-value is at
most `1 - conf_level`. That agreement is algebraic, not a coverage
guarantee. `df` is `NA`, and so are the intercept's p-value and
interval: an intercept has no null model to simulate from.

The restriction is on the coefficient, not on its term. For a term
spanning several design columns (a factor with three or more levels, a
polynomial, an interaction between factors) each column is tested
against its own null: that column zeroed, the siblings kept and
re-estimated. What the constraint means follows the fitted contrasts:
treatment coding merges that level into the reference, sum coding sets
its deviation from the unweighted mean of the level means to zero.

The bootstrap is an approximation, not an exact test. Its null is a fit
estimated from the same data, so it is least reliable with few strata,
where the stratum variance is often estimated at exactly zero; a p-value
near the threshold from such a fit deserves little weight. `n_boot` sets
the Monte Carlo resolution, not that approximation: the p-value lies on
a grid of step \\1 / (B + 1)\\, and more draws only shrink its Monte
Carlo error. No `n_boot` makes the test exact.

It costs `n_boot` refits *per tested coefficient* – a \\k\\-level factor
costs \\k - 1\\ blocks – and is separate from the `bootstrap = TRUE` VPC
interval. A Gaussian refit takes milliseconds, a binomial one up to
about a second at \\n = 1000\\ and up to about four seconds at \\n =
6000\\, so `n_boot = 199` is the usual choice for a GLMM.
[`summary()`](https://rdrr.io/r/base/summary.html) warns when the draws
are too few for the requested level; the check is level-aware: 99, 199
and 999 are the smallest counts that put ten draws beyond the cut-off at
the 10%, 5% and 1% levels.

## Levels without events

If no row of a factor level has the event in a binomial model, the
coefficient of that level has no finite estimate: the lower it is, the
better the model fits. The fit stops at some large value, and the
standard error, the p-value and the interval reported there mean
nothing. With `lme4` the p-value is then usually large, however clearly
the level differs from the others. The same happens where every row of a
level has the event, where every count is zero, and where an ordinal
outcome is in its lowest or in its highest category on every row. A cell
of an interaction can be such a level too.
[`summary()`](https://rdrr.io/r/base/summary.html) names the level and
the coefficients concerned in a warning, in `$separation` and under the
printed fixed effects. In an `lme4` fit the intervals of the level's
predicted values, as in
[`maihda_table`](https://hdbt.github.io/MAIHDA/reference/maihda_table.md),
rest on the same standard errors and mean nothing either.

If it is the reference level, or if the factor is ordered or has sum
contrasts, the intercept and other coefficients of the factor, often all
of them, are concerned. With treatment contrasts and another reference
level ([`relevel`](https://rdrr.io/r/stats/relevel.html)), only the
level's own are. The other coefficients are estimated from the rows
outside the level. An ordinal fit can leave them without standard
errors; a fit to those rows alone gives them.

To test a factor with such a level, fit the model without the factor too
and compare the likelihoods, which stay finite:
`anova(without$model, with$model)` is the likelihood-ratio test of two
`lme4` fits, and
[`maihda_ic`](https://hdbt.github.io/MAIHDA/reference/maihda_ic.md)`(without, with)`
compares `lme4` or ordinal fits by AIC and BIC. For a finite estimate,
merge the level with a similar one.

[`summary()`](https://rdrr.io/r/base/summary.html) looks at one level at
a time. It says nothing where only the rows outside a named level leave
another level without events, or where a numeric covariate or several
variables together tell the rows with the event from those without. Such
coefficients have no finite estimates either, and usually very large
standard errors. It also says nothing about a `brms` fit, where such a
coefficient rests on its prior alone and needs a proper one (the default
of brms is flat).

## Intervals for the variance components

With `bootstrap = TRUE` an `lme4` summary gives each estimated variance
– the between-stratum variance, any other random-effect, context or
dimension variance, a growth model's covariances, and the residual
variance of a Gaussian fit – the percentile interval of its values over
the refits that form the VPC interval, so both intervals come from the
same draws and no further refit is made. A `brms` summary gives the
equal-tailed credible interval of the posterior draws whose median (for
a growth model, mean) the table reports. Both are at `conf_level`. A
level-1 variance the model does not estimate has no interval: the latent
\\\pi^2/3\\, 1 or \\\pi^2/6\\ a binomial or ordinal link fixes, and a
count model's approximation at the marginal expected count. Nor has the
`Total` row, a sum of the components. The WeMix and ordinal engines
report point estimates only.

The percentile interval of a between-stratum variance behaves like the
VPC interval. With few strata and a variance larger than the sampling
variance of a stratum's mean (in a Gaussian model, the residual variance
divided by the stratum size), it covers the true variance less often
than its level says, and when it misses, it lies below it. With a
variance well below that sampling variance, its lower bound is often
zero and it covers the true value more often than its level says. In a
crossed-dimensions model, whose between-stratum variance includes the
variances of the dimensions, few levels in a dimension make it too
narrow also with many strata. The interval of a Gaussian residual
variance is accurate when the observations far outnumber the strata.

## Two VPCs for a longitudinal fit

A longitudinal summary reports **two different variance partitions**,
and they are not interchangeable. They differ in one term of the
denominator: the level-1 (occasion) residual variance \\\sigma^2_e\\,
which in a growth model is *within-individual volatility* – how far a
single measurement falls from that person's own smooth trajectory. It
mixes measurement error, genuine short-term fluctuation, and any misfit
of the assumed functional form. A cross-sectional MAIHDA cannot separate
it from between-individual variance at all; repeated measures are what
split the two.

**The headline VPC** (`vpc`, and `longitudinal$vpc_t` over time) keeps
it: \$\$VPC_S(t) = \frac{Var_S(t)}{Var_S(t) + Var_I(t) +
\sigma^2_e}.\$\$ This is the discriminatory-accuracy question – how much
of an *observed measurement* at time \\t\\ a stratum accounts for – and
it is the quantity comparable to published cross-sectional MAIHDA VPCs.
Report this one unless you specifically mean the trajectory question.

**The trajectory VPCs** (`longitudinal$vpc_intercept` and
`longitudinal$vpc_slope`) drop it, following Bell et al. (2024),
equation (5): \$\$VPC\_{intercept} = \frac{Var_S(t_0)}{Var_S(t_0) +
Var_I(t_0)}, \qquad VPC\_{slope} =
\frac{SlopeVar_S(t_0)}{SlopeVar_S(t_0) + SlopeVar_I(t_0)}.\$\$ These ask
how intersectionally patterned people's *trajectories* are i.e., what
share of the between-individual variation in where a trajectory starts,
and in how fast it changes, lies between strata. Because \\\sigma^2_e\\
is absent neither is affected by how noisy the outcome measure is, which
makes them comparable across studies using different instruments.

Both are evaluated at the baseline \\t_0\\ (`ref_time`, the earliest
observed time), pairing with `PCV_intercept` and `PCV_slope` from
`maihda(decomposition = "longitudinal")`. The intercept VPC depends on
where time is zeroed and the slope VPC does not, so an intercept VPC
computed at another reference time, such as the mean age of Bell et
al.'s examples, differs from the one reported here. `vpc_slope` is `NA`
when the model was fit with `stratum_slope = FALSE` (no between-stratum
slope variance exists to take a share of).

Both come with an interval in `vpc_intercept_ci` / `vpc_slope_ci`, and
`trajectory_vpc_method` records its basis. For a `brms` fit the two
shares are computed *per posterior draw* and reported as the posterior
median with a credible interval, matching `vpc_t` and the headline VPC
on the same fit; for an `lme4` fit the point estimates are the plug-in
from the fitted covariance blocks and `summary(bootstrap = TRUE)` adds a
parametric-bootstrap interval (`NA` without one). Report the interval:
these shares are poorly determined when the strata are few.

## References

Bell, A., Evans, C., Holman, D., & Leckie, G. (2024). Extending
intersectional multilevel analysis of individual heterogeneity and
discriminatory accuracy (MAIHDA) to study individual longitudinal
trajectories, with application to mental health in the UK. *Social
Science & Medicine*, 351, 116955.
[doi:10.1016/j.socscimed.2024.116955](https://doi.org/10.1016/j.socscimed.2024.116955)

Leckie, G., Browne, W. J., Goldstein, H., Merlo, J., & Austin, P. C.
(2020). Partitioning variation in multilevel models for count data.
*Psychological Methods*, 25(6), 787-801.
[doi:10.1037/met0000265](https://doi.org/10.1037/met0000265)

## Examples

``` r
# \donttest{
strata_result <- make_strata(maihda_sim_data, vars = c("gender", "race"))
model <- fit_maihda(health_outcome ~ age + (1 | stratum), data = strata_result$data)
summary_result <- summary(model)

# With bootstrap CI
# summary_boot <- summary(model, bootstrap = TRUE, n_boot = 50)
# }
```
