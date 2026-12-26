# Compare MAIHDA Metrics Across Levels of a Grouping Variable

Fits a separate random-intercept MAIHDA model (intercept-only *random*
effects; any fixed-effect covariates in `formula` are still used) within
each level of a higher-level grouping variable (for example country,
region, or survey wave) and reports how the variance partition
coefficient (VPC/ICC) and the between-/within-stratum variance
components differ across those groups. When the strata are defined by at
least two dimensions it also fits the adjusted model (the dimensions'
additive main effects) within each group and reports the per-group `pcv`
– the proportional change in between-stratum variance, i.e. the additive
share of that group's intersectional inequality.

## Usage

``` r
compare_maihda_groups(
  formula,
  data,
  group,
  engine = "lme4",
  family = "gaussian",
  shared_strata = TRUE,
  min_group_n = 30,
  bootstrap = FALSE,
  n_boot = 1000,
  conf_level = 0.95,
  autobin = TRUE,
  decomposition = c("two-model", "crossed-dimensions"),
  context = NULL,
  sampling_weights = NULL,
  warn_linear = TRUE,
  estimation = c("fitted", "ML"),
  ...
)
```

## Arguments

- formula:

  A model formula. Either the shorthand intersectional form
  `outcome ~ covars + (1 | var1:var2)` (strata are built automatically)
  or `outcome ~ covars + (1 | stratum)` when `data` already contains a
  `stratum` column from
  [`make_strata`](https://hdbt.github.io/MAIHDA/reference/make_strata.md).
  Any dimension main effect listed must be written as its bare column
  name: a transformed term such as `factor(edu)` is rejected, because
  only a bare name is recognised as a dimension's main effect and the
  transform would otherwise survive into the derived null model.
  Transform the column in `data` instead
  (`data$edu <- factor(data$edu)`).

- data:

  A data frame containing the variables in `formula` and the grouping
  variable. An explicit `NA` level of the outcome, a grouping column,
  `context` or `group` is a missing value, as in
  [`fit_maihda`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md).

- group:

  Character string naming the grouping variable in `data` (e.g.
  `"country"`). A separate model is fitted for each non-missing level.

- engine:

  Modeling engine, "lme4" (default), "brms", "wemix" (the
  design-weighted fit; requires `sampling_weights` and is selected
  automatically when they are supplied with the default engine), or
  "ordinal" (cumulative link mixed model via
  [`ordinal::clmm()`](https://rdrr.io/pkg/ordinal/man/clmm.html);
  selected automatically for an ordinal family or an ordered-factor
  outcome).

- family:

  Model family. Default "gaussian". As in
  [`fit_maihda`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md),
  a binary outcome is auto-detected once, over the rows of all groups
  together, and switched to "binomial" (with a warning) so every group
  uses the same family. A family or link without a VPC, such as
  `Gamma(link = "log")`, is an error before any group is fitted
  ([`fit_maihda`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md)
  lists those that have one).

- shared_strata:

  Logical. When TRUE (default) intersectional strata are defined once on
  the full data so that a stratum denotes the same combination in every
  group; this makes the stratum *definitions* comparable across groups.
  The cut-points of an auto-binned numeric dimension come from the
  analytic rows (see `min_group_n`) of all groups together, those of a
  group that is skipped or whose fit fails included; to leave a group
  out, drop its rows from `data`. Note that a group may still not
  contain every stratum, so two groups' VPCs can be estimated over
  different sets of populated strata – they are then not strictly
  directly comparable, and the function warns when this happens. When
  FALSE, strata are rebuilt independently within each group (stratum
  identities are then not comparable across groups at all).

- min_group_n:

  Minimum size of the *analytic* sample a group must have to be
  modelled: the rows its model can use, with covariate transformations
  applied and rows with a missing outcome, covariate, stratum dimension
  or `context` dropped. With `engine = "brms"` a missing value in any
  column of the formula drops the row, also under a term that gives the
  row a value, such as `is.na(x)`. Groups with a smaller usable sample
  are skipped with a warning, even if they have more raw rows. Default
  30.

- bootstrap:

  Logical; compute per-group parametric-bootstrap intervals of the VPC
  and, from the same refits, of the between-stratum variance. lme4
  engine only. Default FALSE.

- n_boot:

  Number of bootstrap samples when `bootstrap = TRUE`. Default 1000. The
  refits can run in parallel; see
  [`maihda_parallel`](https://hdbt.github.io/MAIHDA/reference/maihda_parallel.md).

- conf_level:

  Confidence level for the intervals: the lme4 bootstrap intervals, or
  the credible intervals a brms comparison always has. Default 0.95.
  Recorded as a `"conf_level"` attribute on a comparison with intervals.

- autobin:

  Logical passed to
  [`make_strata`](https://hdbt.github.io/MAIHDA/reference/make_strata.md)
  controlling tertile binning of numeric grouping variables. Default
  TRUE.

- decomposition:

  Per-group additive-vs-interaction decomposition: the two-model null
  -\> adjusted PCV (`"two-model"`, default) or the single
  crossed-dimensions model (`"crossed-dimensions"`). The
  crossed-dimensions form requires `shared_strata = TRUE` and at least
  two stratum dimensions, and adds the `var_additive`,
  `var_interaction`, `additive_share` and `interaction_share` columns
  (in place of `pcv` / `var_between_adjusted`); `var_between` is then
  the total between-strata variance (additive + interaction). See
  [`maihda`](https://hdbt.github.io/MAIHDA/reference/maihda.md) for the
  underlying model and its caveats.

- context:

  Optional character vector naming higher-level *context* column(s) in
  `data` (e.g. `"school"`, `"region"`). Each per-group fit then becomes
  a contextual cross-classified model –
  `outcome ~ covars + (1 | stratum) + (1 | context)` – so within every
  group the stratum random intercept is crossed with the context random
  intercept(s). `vpc`/`var_between` are then the between-stratum
  quantities *net of* the context, and two columns report the per-group
  context partition: `var_context` (the between-context variance, summed
  over contexts) and `vpc_context` (the contexts' share of the group's
  unexplained variance). The per-context split is kept on the
  `"context_per"` attribute. A per-group subset shrinks each context's
  level count, so groups with too few context levels (\< 10) to identify
  the context variance are named in a single warning. Forwarded to
  [`fit_maihda`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md);
  not available for the `wemix`/`ordinal` engines (they fit no crossed
  random effect), and the `context` may not name the `group` variable
  itself.

- sampling_weights:

  Optional name of a sampling-weight column in `data` for
  design-weighted per-group fits; see
  [`fit_maihda`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md).
  The column is sliced with each group's rows, so every group is fitted
  with its own members' weights. Not compatible with `engine = "lme4"`,
  `bootstrap = TRUE`, or (under the wemix engine)
  `decomposition = "crossed-dimensions"`.

- warn_linear:

  Logical; when `TRUE` (default) a one-time warning is emitted if a
  numeric stratum-defining dimension enters the per-group *adjusted*
  models as a raw linear slope rather than as categorical main effects,
  which silently changes the PCV/decomposition interpretation (see
  [`maihda_adjusted_terms`](https://hdbt.github.io/MAIHDA/reference/maihda_adjusted_terms.md)).
  Set to `FALSE` internally when
  [`maihda`](https://hdbt.github.io/MAIHDA/reference/maihda.md)
  delegates here, because it has already warned on the same data.

- estimation:

  Variance-estimation basis for each group's per-group PCV, `"fitted"`
  (default) or `"ML"`; see
  [`calculate_pcv`](https://hdbt.github.io/MAIHDA/reference/calculate_pcv.md).
  Affects Gaussian `lmer` fits only. Recorded as an `"estimation"`
  attribute on the returned comparison; the basis actually used is
  recorded as `"estimation_used"` (`"mixed"` when a group's ML refit was
  skipped at the boundary, leaving it on REML). Both are shown by
  [`print()`](https://rdrr.io/r/base/print.html). An `"ml_variances"`
  attribute is `TRUE` when the groups' fits estimate their variances by
  maximum likelihood (`glmer`, wemix or ordinal fits, or `lmer` fits
  made with `REML = FALSE`) or the PCVs compare maximum-likelihood
  refits (`estimation = "ML"`); under the default `estimation`
  [`print()`](https://rdrr.io/r/base/print.html) notes it below a table
  with PCVs, as
  [`calculate_pcv`](https://hdbt.github.io/MAIHDA/reference/calculate_pcv.md)
  does.

- ...:

  Additional arguments passed to
  [`fit_maihda`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md)
  (and on to `lmer`/`glmer`). `weights`, `subset` and `offset` are an
  error on the `wemix`, `brms` and `ordinal` engines.

## Value

A `data.frame` of class `maihda_group_comparison` with one row per group
and columns `group`, `n`, `n_strata`, `vpc`, `var_between`, `var_other`,
`var_residual` and `status`. When a group's summary supplies intervals –
lme4 percentile bootstrap intervals with `bootstrap = TRUE`, or brms
posterior credible intervals, which need no bootstrapping –
`ci_lower`/`ci_upper` hold the interval of the VPC and
`var_between_lower`/`var_between_upper` that of `var_between` (for a
crossed-dimensions comparison, of the additive and interaction variances
summed within each refit or draw). When the strata are defined by at
least two dimensions, two further columns report the per-group null -\>
adjusted decomposition: `pcv` (proportional change in between-stratum
variance when the dimensions' additive main effects are added; computed
on the variance basis set by `estimation` – see
[`calculate_pcv`](https://hdbt.github.io/MAIHDA/reference/calculate_pcv.md)),
`var_between_adjusted` (a *derived* coherence quantity, reported as
`var_between * (1 - pcv)` so it shares the scale of the REML
`var_between`/`vpc` and the table satisfies
`pcv = (var_between - var_between_adjusted) / var_between` exactly – it
is **not** the adjusted fit's own variance), and
`var_between_adjusted_ml` (the adjusted model's *actual* between-stratum
variance, read straight off the adjusted fit on the same basis as the
PCV; under the default `estimation = "fitted"` this is the REML
variance, coinciding with `var_between_adjusted`, and under
`estimation = "ML"` it is the ML variance, differing from
`var_between_adjusted` only by the small REML-vs-ML gap in the null
variance; despite its name it is not always a maximum-likelihood
estimate; for a `brms` fit it is the posterior median of the adjusted
variance, which `var_between_adjusted` equals as well). All three are
`NA` for a group whose adjusted fit failed. A fourth column,
`pcv_status`, records the decomposition outcome per group: `"ok"` when
the PCV was computed, `"failed"` when the adjusted model or PCV errored
(`pcv` is then `NA` and the group is named in a warning – the group's
own `status` can still be `"ok"` because its null VPC model succeeded),
and `"singular"` when the adjusted fit was singular and the PCV
saturated near 100% – *not* warned about, since a singular adjusted fit
is indistinguishable from genuinely additive strata (a legitimate,
common result), so it is flagged only in this column. These four columns
are omitted entirely when the strata have a single dimension. When
`context` is supplied, two further columns report each group's
contextual partition: `var_context` (the between-context variance,
summed over contexts) and `vpc_context` (the contexts' share of the
group's unexplained variance); the per-context split is on the
`"context_per"` attribute and the context name(s) on `"context_var"`.
These are dropped when no context is supplied. `n` is the size of the
group's analytic sample (see `min_group_n`), also for a group that was
skipped or whose fit failed. `var_other` is the variance of any
additional random effects and is 0 for the canonical single-stratum
model. Groups that were skipped or failed have `NA` metrics and an
explanatory `status`; for a failed fit it is `"fit failed: "` followed
by the first line of the error, whose whole message is in a warning.

## Details

It estimates one VPC per group as a stratified analysis: each group is
modelled independently – the grouping variable itself is not modelled as
a crossed random effect, and the strata are not adjusted for it. (A
`context` argument, if supplied, does add a crossed contextual random
intercept *within* each group's model, making each per-group fit
contextual cross-classified; the groups themselves remain independently
fitted.)

The VPC is the *share* of the unexplained variance that lies between
strata, not the absolute magnitude of intersectional inequality. Because
it is a ratio, a group's VPC can differ from another's because the
between-stratum variance differs, because the within-stratum (residual)
variance differs, or both – two groups with the same between-stratum
variance can have very different VPCs. To compare the absolute amount of
between-stratum (intersectional) variation across groups, read the
returned `var_between` column, with its interval when there is one,
alongside the VPC rather than treating a higher VPC as "more
inequality".

It is **descriptive**: it reports each group's VPC and between-stratum
variance (with intervals when available – lme4 bootstrap or brms
credible intervals) for side-by-side comparison, but does not test
whether they differ between groups. The per-group intervals describe
each group's own uncertainty; whether two intervals overlap is *not* a
valid test of the difference between two groups' VPCs or variances,
which would require modelling that difference directly.

With few strata in a group, or few levels in a dimension of a
crossed-dimensions comparison, the bootstrap interval of a
between-stratum variance clearly above zero is too narrow, as is the
VPC's: it covers the true value less often than `conf_level` says, and
mostly lies below it when it misses (see the section Intervals for the
variance components of
[`summary.maihda_model`](https://hdbt.github.io/MAIHDA/reference/summary.maihda_model.md)).

Robustness: a group whose *analytic* sample has fewer than `min_group_n`
observations is always skipped with a warning. A group whose analytic
sample has fewer than two populated strata is also skipped (VPC is
undefined with a single stratum) when the stratum membership is known
before fitting – that is, when `shared_strata = TRUE` or `data` already
carries a `stratum` column. Under `shared_strata = FALSE` strata are
rebuilt inside each group, so a degenerate single-stratum group is
instead reported with a "fit failed" status rather than a pre-fit skip.
With `engine = "brms"` or `"wemix"` and a binomial family, a group whose
outcome, if it is not [`cbind()`](https://rdrr.io/r/base/cbind.html),
`trials()` or a proportion, has one value on every analytic row, such as
a 0/1 outcome without a 1, is skipped with a warning, since no model of
it can be estimated, and so, under
[`brms::bernoulli()`](https://paulbuerkner.com/brms/reference/brmsfamily.html),
is a group with any outcome of one value; under lme4, `glmer()` refuses
such a group by default, and it is reported as a failed fit. With
`family` left unspecified, an outcome with one value on the analytic
rows of all groups together is an error, and a group whose outcome has
one value on its own analytic rows is skipped with a warning on every
engine, unless the outcome is binary: the family is then binomial and
the rules above hold. A singular fit yields a VPC of 0 rather than an
error (unlike
[`calculate_pcv`](https://hdbt.github.io/MAIHDA/reference/calculate_pcv.md)).
A hard fit failure in one group records `NA` and a status note without
aborting the whole comparison; one warning names the groups whose fit
failed and gives each distinct reason once.

Fit-quality diagnostics: on every engine, one warning names the groups
with a fit problem, and such a group keeps a `status` of `"ok"` (the fit
did complete). A group is named for a singular fit when its
between-stratum variance is estimated at zero, so that `var_between` and
the VPC are 0. A zero in another variance component – a context, a
further random effect, the interaction or a dimension of the
crossed-dimensions model – leaves them as estimated and does not name
the group. A group is also named when its model did not converge and, in
a two-model decomposition, when its adjusted model did not. The warning
says which: an adjusted model affects the group's PCV, not its VPC, and
`pcv_status` does not record it. A `brms` model is named when its
largest R-hat is above 1.01 or its sampler had a divergent transition,
and is never reported as singular.

## See also

[`compare_maihda`](https://hdbt.github.io/MAIHDA/reference/compare_maihda.md)
for comparing different models on the same data;
[`plot.maihda_group_comparison`](https://hdbt.github.io/MAIHDA/reference/plot.maihda_group_comparison.md)
for visualising the result.

## Examples

``` r
# \donttest{
data(maihda_country_data)
# How does gender x SES inequality in PISA math scores differ across countries?
cmp <- compare_maihda_groups(
  math ~ 1 + (1 | gender:ses),
  data = maihda_country_data,
  group = "country"
)
#> boundary (singular) fit: see help('isSingular')
#> boundary (singular) fit: see help('isSingular')
#> boundary (singular) fit: see help('isSingular')
#> boundary (singular) fit: see help('isSingular')
#> boundary (singular) fit: see help('isSingular')
print(cmp)
#> MAIHDA Group Comparison
#> =======================
#> 
#> Group variable: country 
#> Engine: lme4  | Family: gaussian  | Strata: shared/global 
#> Variance basis: as fitted (REML for Gaussian lmer, matching summary()) 
#> 
#>           group   n n_strata     vpc var_between var_other var_residual    pcv
#>         Finland 600        6 0.10994       785.8         0         6361 1.0000
#>         Germany 600        6 0.14448      1271.6         0         7529 1.0000
#>           Italy 600        6 0.11890      1065.3         0         7895 1.0000
#>           Japan 600        6 0.13344      1032.3         0         6704 0.9266
#>          Mexico 600        6 0.13649       771.5         0         4881 1.0000
#>  United Kingdom 600        6 0.06011       470.5         0         7357 1.0000
#>  var_between_adjusted var_between_adjusted_ml pcv_status status
#>                  0.00                    0.00   singular     ok
#>                  0.00                    0.00   singular     ok
#>                  0.00                    0.00   singular     ok
#>                 75.78                   75.78         ok     ok
#>                  0.00                    0.00   singular     ok
#>                  0.00                    0.00   singular     ok
plot(cmp, type = "vpc")

# }
```
