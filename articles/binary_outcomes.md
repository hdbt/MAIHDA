# MAIHDA for Binary Outcomes (Discriminatory Accuracy)

## Why binary outcomes?

Many of the original MAIHDA applications target a **binary** health
outcome – obese vs. not, hypertensive vs. not, screened vs. not. Merlo’s
framing of *discriminatory accuracy* (Merlo et al. 2016; Merlo 2018) is,
at heart, a question about a binary classifier: how well do the
intersectional strata alone separate people who do and do not have the
outcome?

For a binary outcome the model is a multilevel **logistic** regression:

``` math
\text{logit}\,\Pr(y_{ij} = 1) = \beta_0 + u_j, \qquad u_j \sim N(0, \sigma_u^2),
```

where $`j`$ indexes the intersectional stratum. MAIHDA reads off two
complementary quantities from this model:

- the **VPC/ICC**, the share of the (latent) variation that lies
  *between* strata;
- the **discriminatory accuracy** (e.g. the AUC / C-statistic), how well
  stratum membership predicts the individual outcome.

A high between-stratum VPC can still go with only *moderate*
discriminatory accuracy at the individual level – that contrast is the
whole point of the “DA” in MAIHDA, and this vignette shows how to get
both numbers.

``` r

library(MAIHDA)
data("maihda_health_data")

# A two-level outcome: obese (Yes) vs. not (No)
table(maihda_health_data$Obese)
#> 
#>   No  Yes 
#> 1923 1077
```

## Fitting a logistic MAIHDA model

[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) runs the
whole analysis in one call. It fits the model above (the null model),
fits the adjusted model that adds the main effects of gender, race and
education, and compares the two. It also detects a two-level outcome: if
you leave `family` at its default, the function switches to
`family = "binomial"`, recodes the response to 0/1 for `glmer()`, and
warns you so the change is never silent:

``` r

analysis <- maihda(
  Obese ~ Gender + Race + Education + (1 | Gender:Race:Education),
  data = maihda_health_data
)
#> Warning: The outcome variable appears to be binary. Automatically switching to
#> family = 'binomial'. To fit a Linear Probability Model, explicitly specify
#> family = 'gaussian'.
#> Binary outcome 'Obese' recoded to 0/1: 'No' = 0 (reference), 'Yes' = 1 (modeled event). Set the factor levels (or supply a 0/1 outcome) to control which level is the event.
```

The warning is a feature, not a problem. To be explicit (and to silence
the warning), pass `family = "binomial"` yourself – this is the
recommended form for scripts:

``` r

analysis <- maihda(
  Obese ~ Gender + Race + Education + (1 | Gender:Race:Education),
  data   = maihda_health_data,
  family = "binomial"
)
```

> If you actually want a linear probability model on a 0/1 outcome, ask
> for it explicitly with `family = "gaussian"`; the auto-switch only
> fires for the default family.

Printing the analysis gives the headline numbers, which the sections
below take one at a time:

``` r

analysis
#> MAIHDA Analysis
#> ===============
#> 
#> Null formula:    Obese ~ (1 | stratum)
#> Adjusted formula:Obese ~ Gender + Race + Education + (1 | stratum)
#> Engine: lme4 | Family: binomial
#> VPC/ICC (null): 0.0634
#> PCV (null -> adjusted): 0.7760
#> Between-stratum variance: 0.2227 (null) -> 0.0499 (adjusted)
#>   ~77.6% of the between-stratum variance is additive (the dimensions' main
#>   effects); the remainder is the between-stratum variance remaining after the
#>   additive main effects -- a model-dependent quantity
#> 
#> Note: these are maximum-likelihood variances. With few or small strata they run
#> low, and lower the more fixed effects a model has, so the PCV runs high;
#> estimation = "REML" compares REML-type variances instead (see ?calculate_pcv).
#> 
#> Discriminatory accuracy (null model):
#>   AUC: 0.626 | MOR: 1.569 | cases/controls: 1077/1923
#>   Adjusted-model AUC: 0.613
#> Strata: 50
#> Intersectional interactions: 1 of 50 strata flagged (95% interval, BH-adjusted)
#>   strongest: male × White × Some College (+0.371, above)
#> 
#> Use summary() for variance components and plot(type = ...) for figures.
#> 
```

## The VPC is on the latent scale

[`summary()`](https://rdrr.io/r/base/summary.html) reports the VPC/ICC
for the logistic model. There is no observed-scale residual variance for
a Bernoulli outcome, so MAIHDA uses the standard **latent-scale**
approximation: the level-1 (within-stratum) variance is fixed at
$`\pi^2/3 \approx 3.29`$ for the logit link (and the corresponding
constant for a probit link). The VPC is therefore the between-stratum
share of variation on that underlying latent scale, not on the
probability scale.

``` r

summary(analysis)       # the null model
#> MAIHDA Model Summary
#> ====================
#> 
#> Null model. Use which = "adjusted" for the adjusted model.
#> 
#> Variance Partition Coefficient (VPC/ICC):
#>   Estimate: 0.0634
#> 
#> Variance Components:
#>                  component variance     sd proportion
#>   Between-stratum (random)   0.2227 0.4719     0.0634
#>  Within-stratum (residual)   3.2899 1.8138     0.9366
#>                      Total   3.5125 1.8742     1.0000
#> 
#> Discriminatory accuracy (binomial MAIHDA)
#>   AUC (C-statistic): 0.626
#>   Median Odds Ratio: 1.569
#>   Cases / controls:  1077 / 1923
#>   (AUC is apparent / in-sample: scored on the same rows used to fit the
#>   model, so it is optimistically biased -- more so with sparse strata. It
#>   is a descriptive measure, not cross-validated out-of-sample discrimination.)
#> 
#> Fixed Effects (Wald z, 95% intervals):
#>         term estimate      se statistic  p_value  lower   upper
#>  (Intercept)   -0.616 0.09028    -6.823 8.91e-12 -0.793 -0.4391
#> 
#> Stratum Estimates (first 10):
#>  stratum stratum_id                           label random_effect     se
#>        1          1  male × Hispanic × Some College     -0.075830 0.3155
#>        2          2     male × Black × College Grad     -0.001519 0.3325
#>        3          3   female × White × College Grad     -0.360940 0.1186
#>        4          4     male × Hispanic × 8th Grade      0.218455 0.3808
#>        5          5    female × Mexican × 8th Grade      0.437831 0.2809
#>        6          6     male × White × College Grad     -0.293341 0.1187
#>        7          7    female × White × High School     -0.006275 0.1322
#>        8          8     male × White × Some College      0.502989 0.1077
#>        9          9 female × White × 9 - 11th Grade      0.259744 0.1835
#>       10         10 female × Hispanic × High School     -0.006767 0.3208
#>  lower_95 upper_95
#>   -0.6941  0.54247
#>   -0.6533  0.65027
#>   -0.5935 -0.12842
#>   -0.5280  0.96491
#>   -0.1127  0.98835
#>   -0.5259 -0.06075
#>   -0.2654  0.25284
#>    0.2919  0.71406
#>   -0.1000  0.61950
#>   -0.6355  0.62199
#>   ... and 40 more strata
```

Read from this null model, the VPC is the **total** between-stratum
share of latent variation in the odds of obesity. As in the Gaussian
case, the stratum random effects capture the *combined* additive +
interaction differences across strata; they isolate the *pure*
intersectional (interaction) component only once the additive main
effects of the strata variables are in the model, as they are in the
adjusted model.

> For a binomial model
> [`summary()`](https://rdrr.io/r/base/summary.html) reports the
> discriminatory accuracy (AUC / Median Odds Ratio) automatically, so
> the printed summary above already carries that block – the
> [Discriminatory
> accuracy](#discriminatory-accuracy-auc-and-median-odds-ratio) section
> below explains how to read it and how to obtain the pieces on their
> own.

For an interpretable **probability-scale** complement to the
latent-scale VPC, the package provides
[`maihda_vpc_response()`](https://hdbt.github.io/MAIHDA/reference/maihda_vpc_response.md),
which estimates the response-scale VPC by simulation (Goldstein et al.
2002). It takes one fitted model; `analysis$model` is the null model:

``` r

maihda_vpc_response(analysis$model, seed = 1)
#> Response-scale VPC (simulation method)
#>   VPC: 0.0478
#>   10000 simulated stratum effects; between-stratum variance 0.2227 (latent scale).
#> 
```

Report it *alongside* – not instead of – the latent-scale VPC: it
depends on the overall prevalence, and for adjusted models it is
evaluated at the mean covariate profile, so it is best read from the
null model. `response_vpc = TRUE` in the
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) call
(with a `seed`) puts it into the printed analysis.

## Adjusted model and PCV

The adjusted model adds the main effects of gender, race and education.
The PCV is the share by which the between-stratum variance falls when
they enter: the additive part of the inequality. The sum of the three
main effects does not explain the rest.

``` r

analysis$pcv
#> Proportional Change in Variance (PCV)
#> =====================================
#> 
#> PCV: 0.7760
#> 
#> Variance basis: as fitted (maximum likelihood)
#> 
#> Between-stratum variance:
#>   Model 1: 0.222680
#>   Model 2: 0.049874
#>   Change:  0.172806 (77.60%)
#> 
#> Interpretation (PCV is the proportional change in between-stratum
#> variance between the models):
#>   Between-stratum variance is 77.6% lower in Model 2 than in Model 1.
#> 
#> Note: these are maximum-likelihood variances. With few or small strata they run
#> low, and lower the more fixed effects a model has, so the PCV runs high;
#> estimation = "REML" compares REML-type variances instead (see ?calculate_pcv).
#> 
```

`summary(analysis, which = "adjusted")` shows the main effects
themselves.

The same caveats as in the continuous case apply, with one extra
wrinkle: for non-Gaussian models the latent residual variance is fixed
by the link, so a change in the between-stratum variance is partly a
**rescaling** of the latent scale (Bauer 2009; Mood 2010), not only
“variance explained”. Interpret the PCV as a model-dependent,
descriptive change, not a causal decomposition.

`glmer()` estimates these variances by maximum likelihood. With few or
small strata they run low, and lower the more fixed effects a model has
(Harville 1977), so the PCV runs high – most of all when the second
model adds the strata’s own main effects, as the adjusted model does.
`estimation = "REML"` compares REML-type variances instead, the
counterpart of what the default does for a continuous outcome (Patterson
and Thompson 1971). It needs strata large enough for their own estimates
to be precise (see
[`?calculate_pcv`](https://hdbt.github.io/MAIHDA/reference/calculate_pcv.md)).
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) takes it
as an argument;
[`calculate_pcv()`](https://hdbt.github.io/MAIHDA/reference/calculate_pcv.md)
applies it to the two models the analysis already holds:

``` r

pcv_reml <- calculate_pcv(analysis$model, analysis$model_adjusted,
                          estimation = "REML")
pcv_reml
#> Proportional Change in Variance (PCV)
#> =====================================
#> 
#> PCV: 0.5530
#> 
#> Variance basis: REML-type (fixed effects integrated out; see ?calculate_pcv)
#> 
#> Between-stratum variance:
#>   Model 1: 0.232744
#>   Model 2: 0.104045
#>   Change:  0.128700 (55.30%)
#>   As fitted (maximum likelihood): 0.222680 -> 0.049874, PCV 0.7760
#> 
#> Interpretation (PCV is the proportional change in between-stratum
#> variance between the models):
#>   Between-stratum variance is 55.3% lower in Model 2 than in Model 1.
```

The additive share is 78% with the variances as fitted and 55% with the
REML-type ones, so say which of the two you report.

> **When lme4 reports a convergence problem.** lme4’s convergence checks
> may find that an adjusted model “failed to converge” or “is nearly
> unidentifiable”, most often when the model also has a covariate far
> from zero or in large units, such as `Age` in years. lme4 takes its
> checks in the units of the covariates and with a tight tolerance, so
> they can fire at the maximum itself. The package fits such a model
> once more from its estimates and returns that fit when lme4 accepts
> it. Otherwise it measures the fit with the fixed effects centred and
> scaled, counts it as converged within a tenth of a standard error of
> the maximum, and does not pass lme4’s warning on:
> [`print()`](https://rdrr.io/r/base/print.html) says what lme4 warned
> of and how far the fit is from the maximum. Centring and scaling the
> covariate, together with
> `control = lme4::glmerControl(optimizer = "bobyqa")`, usually keeps
> lme4’s checks from firing.

### The PCV of another covariate

A covariate in the
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) formula
enters both models, so the PCV of the analysis never counts it. To ask
how much of the between-stratum variance a covariate accounts for, here
age, fit that one model with
[`fit_maihda()`](https://hdbt.github.io/MAIHDA/reference/fit_maihda.md)
and compare it with the null model:

``` r

model_age <- fit_maihda(
  Obese ~ Age + (1 | Gender:Race:Education),
  data = maihda_health_data, family = "binomial"
)
#> Binary outcome 'Obese' recoded to 0/1: 'No' = 0 (reference), 'Yes' = 1 (modeled event). Set the factor levels (or supply a 0/1 outcome) to control which level is the event.

calculate_pcv(analysis$model, model_age)
#> Proportional Change in Variance (PCV)
#> =====================================
#> 
#> PCV: 0.0167
#> 
#> Variance basis: as fitted (maximum likelihood)
#> 
#> Between-stratum variance:
#>   Model 1: 0.222680
#>   Model 2: 0.218955
#>   Change:  0.003725 (1.67%)
#> 
#> Interpretation (PCV is the proportional change in between-stratum
#> variance between the models):
#>   Between-stratum variance is 1.7% lower in Model 2 than in Model 1.
#> 
#> Note: these are maximum-likelihood variances. With few or small strata they run
#> low, and lower the more fixed effects a model has, so the PCV runs high;
#> estimation = "REML" compares REML-type variances instead (see ?calculate_pcv).
#> 
```

Age accounts for hardly any of it. The two models must have the same
rows and strata, as they do here, where no age is missing. With a
covariate that has missing values, drop those rows before you fit either
model.

## What “interaction” means on the logit scale

In the adjusted model the stratum random effect is the pure
intersectional component.
[`maihda_interactions()`](https://hdbt.github.io/MAIHDA/reference/maihda_interactions.md)
reads it from the analysis and flags the strata whose component is
credibly non-zero:

``` r

maihda_interactions(analysis)
#> ── Intersectional interactions ─────────────────────────────────────────────────
#> 1 of 50 strata flagged (95% interval; BH-adjusted conservative p-values).
#> Model: adjusted (two-model); interaction on the link (latent) scale.
#> A log-odds departure (logit link): the flags test additivity on the link
#>   scale, not in risks.
#>   prob_diff is that same departure in probability points (pi_j - pi^A_j);
#>   scale = "response" returns it with its interval.
#> 
#>  stratum                       label   n interaction prob_diff     se  lower
#>        8 male × White × Some College 328      0.3713    0.0896 0.0993 0.1766
#>   upper   p_value p_adjusted flagged direction
#>  0.5659 0.0001849   0.009245    TRUE     above
#> 
#> Interaction BLUPs are shrunken (partially pooled) estimates; treat flags as
#>   exploratory. See ?maihda_interactions.
#> 
```

Read the numbers on the scale they were computed on. In the Gaussian
case the stratum BLUP $`u_j`$ is the part of the stratum’s mean outcome
attributable to interaction, in the outcome’s own units. Here it is a
deviation in **log-odds** – so what is flagged is *multiplicative*,
odds-scale interaction. Evans et al. (2024, sec. 2.5.1) say it plainly:
in a logistic MAIHDA you can “no longer directly interpret $`u_j`$ as
the change in mean outcomes (i.e., shift in probabilities) attributable
to interaction effects”. The printed output says so too, which is why
the binomial fit above carries a line the Gaussian one does not – and
why it prints a `prob_diff` column the Gaussian one does not: the same
departure expressed in probability points, so the log-odds figure is
never the only number on screen. That column is a display convenience;
`scale = "response"` below is how to get it, with its interval, as data.

There are in fact **three** quantities in play here, and this analysis
reports two of them. Keeping them apart is the whole of the difficulty.

**1. The multiplicative interaction, $`u_j`$** – whether a dimension
multiplies the odds by the same factor at every level of the others.
That is what was just printed, and what `flagged` is about.

**2. The same departure in probability points, $`\pi^{B}_{j}`$** – the
units to report if your reader thinks in risks. More on it in a moment.

**3. The additive (risk-difference) interaction** – whether a dimension
adds the same number of *percentage points* of risk at every level of
the others. Neither 1 nor 2 reports this, and it is generally non-zero
even when $`u_j`$ is exactly zero. Take a model with a $`-2`$ baseline
and $`+0.7`$ for each of two dimensions and no interaction whatsoever:

``` r

p <- function(a, b) plogis(-2 + 0.7 * a + 0.7 * b)

c(`risk added by B, at A = 0` = p(0, 1) - p(0, 0),
  `risk added by B, at A = 1` = p(1, 1) - p(1, 0))
#> risk added by B, at A = 0 risk added by B, at A = 1 
#>                0.09496209                0.14017868
```

The odds ratio for B is identical at both levels of A – that is what
$`u_j = 0`$ means – yet B adds nine and a half points of risk in one
group and fourteen in the other. The excess is a property of the
logistic curve, which is steeper in the middle than in the tails, not a
finding about the world. So **“no strata flagged” supports “no credible
multiplicative interaction”, not “no interaction”**: quantity 3 is
generally non-zero regardless, and it is often the one a policy audience
cares about (VanderWeele and Knol 2014).

*Generally*, not always – worth knowing, because the exception is a
perfectly ordinary design rather than a curiosity. The risk-difference
interaction is positive below the curve’s midpoint and negative above
it, so it must pass through zero, and it does so where the two
comparisons straddle the midpoint symmetrically:

``` r

rd_int <- function(b0, a, b) {
  (plogis(b0 + a + b) - plogis(b0 + a)) - (plogis(b0 + b) - plogis(b0))
}

vapply(c(`-2.0` = -2, `-0.7` = -0.7, `0.0` = 0), rd_int, numeric(1), a = 0.7, b = 0.7)
#>          -2.0          -0.7           0.0 
#>  4.521658e-02  5.551115e-17 -3.419166e-02
```

At an intercept of $`-(a + b)/2 = -0.7`$ the risks add exactly. That is
one configuration out of many, and nothing in the flags tells you which
one you are in – which is the point: they are not evidence about
quantity 3 in either direction.

Quantity 2, then. Evans et al. (2024) define it as the gap between a
stratum’s total predicted probability and the probability implied by the
additive main effects alone,

``` math
\pi^{B}_{j} = \pi_j - \pi^{A}_{j}, \qquad
\pi_j = \mathrm{logit}^{-1}(x_j'\beta + u_j), \qquad
\pi^{A}_{j} = \mathrm{logit}^{-1}(x_j'\beta),
```

and rank-plot $`\pi^{B}_{j}`$ where the linear case plots $`u_j`$. Ask
for it with `scale = "response"`:

``` r

maihda_interactions(analysis, scale = "response")
#> ── Intersectional interactions ─────────────────────────────────────────────────
#> 1 of 50 strata flagged (95% interval; BH-adjusted conservative p-values).
#> Model: adjusted (two-model); interaction on the response (outcome) scale.
#> A probability difference (pi_j - pi^A_j, Evans et al. 2024): the
#>   interaction carried onto the outcome scale; flags match the
#>   log-odds scale.
#> 
#>  stratum                       label   n interaction   lower  upper   p_value
#>        8 male × White × Some College 328      0.0896 0.04188 0.1381 0.0001849
#>  p_adjusted flagged direction
#>    0.009245    TRUE     above
#> 
#> Interaction BLUPs are shrunken (partially pooled) estimates; treat flags as
#>   exploratory. See ?maihda_interactions.
#> 
```

Same strata, same evidence, readable units: a flagged stratum’s
interaction is now a difference in **percentage points** of predicted
probability rather than a log-odds departure.

That correspondence is exact, not approximate. Write $`g`$ for the map
from a stratum’s BLUP to its $`\pi^{B}_{j}`$; $`g`$ is strictly
increasing and $`g(0) = 0`$, so the estimate, both interval endpoints
and zero carry across together. `flagged`, `direction` and the p-values
are identical under either scale, and the response-scale interval is the
exact image of the link-scale one – no simulation, and no delta-method
approximation. It inherits the same conditionality (fixed effects and
variance components held at their point estimates). Two things do
change: `se` is dropped, because the resulting interval is deliberately
asymmetric about the estimate and no single standard error would
reproduce it; and the ranking can differ, since the same log-odds
departure buys more probability near $`\pi = 0.5`$ than out in the tail.

A `rope` is then read in the same units, which is often where the
argument becomes concrete – “are more than two percentage points of this
stratum’s risk attributable to its interaction?” is a question a reader
can actually answer:

``` r

table(maihda_interactions(analysis, scale = "response", rope = 0.02)$decision)
#> 
#> inconclusive     relevant 
#>           49            1
```

**If it is quantity 3 you want**, neither scale will give it to you –
`scale = "response"` re-expresses the multiplicative interaction, it
does not replace it with the risk-difference one. Fit a linear
probability model instead (as in Rodriguez-Lopez et al. 2023):
`family = "gaussian"` on the 0/1 outcome, the option that the warning at
the top of this page names. There the BLUP *is* the risk-difference
interaction by construction, at the usual costs (predictions outside
$`[0, 1]`$, heteroskedastic residuals).

## Discriminatory accuracy (AUC and Median Odds Ratio)

The VPC summarises *variation*; discriminatory accuracy summarises
*prediction*. For a binomial model
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md) reports
it **automatically**, in its headline
[`print()`](https://rdrr.io/r/base/print.html) and in the
`discriminatory_accuracy` slot of its summaries.
[`maihda_discriminatory_accuracy()`](https://hdbt.github.io/MAIHDA/reference/maihda_discriminatory_accuracy.md)
returns the same quantity on its own, for one fitted model. It bundles
the two individual-level summaries for a logistic MAIHDA model: the
**AUC / C-statistic** (how well the predicted probabilities separate
cases from non-cases) and the **Median Odds Ratio (MOR)** of Larsen and
Merlo (2005), the between-stratum heterogeneity expressed on the
odds-ratio scale. The strata-only model’s AUC is the discriminatory
accuracy of the intersectional strata *themselves* – the central
quantity of Merlo (2018). Comparing it with the model that has age as
well shows whether individual information beyond stratum membership
sharpens classification:

``` r

maihda_discriminatory_accuracy(analysis$model)  # null model: the strata alone
#> Discriminatory accuracy (binomial MAIHDA)
#>   AUC (C-statistic): 0.626
#>   Median Odds Ratio: 1.569
#>   Cases / controls:  1077 / 1923
#>   (AUC is apparent / in-sample: scored on the same rows used to fit the
#>   model, so it is optimistically biased -- more so with sparse strata. It
#>   is a descriptive measure, not cross-validated out-of-sample discrimination.)
#> 
maihda_discriminatory_accuracy(model_age)       # the strata and age
#> Discriminatory accuracy (binomial MAIHDA)
#>   AUC (C-statistic): 0.628
#>   Median Odds Ratio: 1.563
#>   Cases / controls:  1077 / 1923
#>   (AUC is apparent / in-sample: scored on the same rows used to fit the
#>   model, so it is optimistically biased -- more so with sparse strata. It
#>   is a descriptive measure, not cross-validated out-of-sample discrimination.)
#> 
```

You can also call the pieces directly: `maihda_auc(prob, y)` on any
vector of predicted probabilities and 0/1 outcomes (it equals the
Mann-Whitney U statistic, so it needs no extra package), and
`maihda_mor(model)` for the Median Odds Ratio.

``` r

prob_null <- predict_maihda(analysis$model, type = "individual", scale = "response")
y_obs     <- as.numeric(lme4::getME(analysis$model$model, "y"))

maihda_auc(prob_null, y_obs)
#> [1] 0.6261898
```

An AUC of 0.5 is chance. Here both models sit around 0.6: even a
non-trivial between-stratum VPC translates into only **modest** accuracy
at the *individual* level – exactly the cautionary message that
motivates discriminatory-accuracy reporting in MAIHDA. Age is new
information about the individual, and it barely moves the AUC. The
adjusted model of the analysis has no information beyond the strata at
all: its main effects are those of the categories that *define* them. It
still predicts one probability per stratum and only orders the strata a
little differently, hence the similar AUC that the printed analysis
gives for it.

> **The MOR needs the logit link.** The Median Odds Ratio is an
> odds-ratio-scale quantity, so it is defined only for
> `binomial(link = "logit")` (the default). For a
> `binomial(link = "probit")` fit,
> [`maihda_mor()`](https://hdbt.github.io/MAIHDA/reference/maihda_mor.md)
> errors and
> [`maihda_discriminatory_accuracy()`](https://hdbt.github.io/MAIHDA/reference/maihda_discriminatory_accuracy.md)
> reports the AUC with `mor = NA` – the AUC, being rank-based, is
> link-agnostic.

## Plots adapt to the binomial family

The standard plots recognise the binomial family and switch to the
probability scale and to deviance-based diagnostics automatically.
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) on the analysis
draws each one from the model it is meant for:

``` r

# Predicted probabilities per stratum with intervals -- adjusted model
plot(analysis, type = "predicted")
```

![](binary_outcomes_files/figure-html/plot-predicted-1.png)

``` r

# Latent-scale variance partition -- null model
plot(analysis, type = "vpc")
```

![](binary_outcomes_files/figure-html/plot-vpc-1.png)

``` r

# For binomial fits the dashboard highlights the largest absolute
# deviance residuals rather than raw deviations from the mean -- adjusted model
plot(analysis, type = "prediction_deviation")
```

![](binary_outcomes_files/figure-html/plot-prediction-deviation-1.png)

See the [plot interpretation
vignette](https://hdbt.github.io/MAIHDA/articles/interpreting_plots.md)
for how to read each of these.

## Count outcomes work the same way

A Poisson (count) outcome follows the identical pattern – pass
`family = "poisson"` to
[`maihda()`](https://hdbt.github.io/MAIHDA/reference/maihda.md). The VPC
then uses the log-link latent-scale residual variance, and the summary,
PCV, and plotting helpers all behave as above.

One thing to watch with counts: that latent-scale residual variance is
an *approximation*, and which one you use matters when the outcome is
rare. `maihda(count_approximation = )` offers the three of Nakagawa et
al. (2017) – `"lognormal"` (the default), `"delta"` and `"trigamma"`.
They agree above a mean count of about 2 and diverge sharply below it:
at a mean count of 0.34 they give level-1 variances of 1.37, 2.94 and
9.76, so the same model reports a VPC six times larger under one than
another. [`summary()`](https://rdrr.io/r/base/summary.html) therefore
names the approximation and the mean count it was evaluated at, and
warns when that count is at or below 2. Report which one you used.

The VPC can also be computed on the count scale itself. For a Poisson or
negative-binomial model
[`maihda_vpc_response()`](https://hdbt.github.io/MAIHDA/reference/maihda_vpc_response.md)
evaluates the exact expressions of Leckie et al. (2020): the share of
the variance of the observed counts that lies between strata, with no
level-1 approximation to choose. `maihda(response_vpc = TRUE)` adds it
to the summary, below the latent-scale VPC. The two answer different
questions, so say which one you report.

## References

Bauer, Daniel J. 2009. “A Note on Comparing the Estimates of Models for
Cluster-Correlated or Longitudinal Data with Binary or Ordinal
Outcomes.” *Psychometrika* 74 (1): 97–105.
<https://doi.org/10.1007/s11336-008-9080-1>.

Evans, Clare R., George Leckie, S. V. Subramanian, Andrew Bell, and Juan
Merlo. 2024. “A Tutorial for Conducting Intersectional Multilevel
Analysis of Individual Heterogeneity and Discriminatory Accuracy
(MAIHDA).” *SSM - Population Health* 26: 101664.
<https://doi.org/10.1016/j.ssmph.2024.101664>.

Goldstein, Harvey, William Browne, and Jon Rasbash. 2002. “Partitioning
Variation in Multilevel Models.” *Understanding Statistics* 1 (4):
223–31. <https://doi.org/10.1207/s15328031us0104_02>.

Harville, David A. 1977. “Maximum Likelihood Approaches to Variance
Component Estimation and to Related Problems.” *Journal of the American
Statistical Association* 72 (358): 320–38.
<https://doi.org/10.1080/01621459.1977.10480998>.

Larsen, Klaus, and Juan Merlo. 2005. “Appropriate Assessment of
Neighborhood Effects on Individual Health: Integrating Random and Fixed
Effects in Multilevel Logistic Regression.” *American Journal of
Epidemiology* 161 (1): 81–88. <https://doi.org/10.1093/aje/kwi017>.

Leckie, George, William J. Browne, Harvey Goldstein, Juan Merlo, and
Peter C. Austin. 2020. “Partitioning Variation in Multilevel Models for
Count Data.” *Psychological Methods* 25 (6): 787–801.
<https://doi.org/10.1037/met0000265>.

Merlo, Juan. 2018. “Multilevel Analysis of Individual Heterogeneity and
Discriminatory Accuracy (MAIHDA) Within an Intersectional Framework.”
*Social Science & Medicine* 203: 74–80.
<https://doi.org/10.1016/j.socscimed.2017.12.026>.

Merlo, Juan, Philippe Wagner, Nermin Ghith, and George Leckie. 2016. “An
Original Stepwise Multilevel Logistic Regression Analysis of
Discriminatory Accuracy: The Case of Neighbourhoods and Health.” *PLOS
ONE* 11 (4): e0153778. <https://doi.org/10.1371/journal.pone.0153778>.

Mood, Carina. 2010. “Logistic Regression: Why We Cannot Do What We Think
We Can Do, and What We Can Do about It.” *European Sociological Review*
26 (1): 67–82. <https://doi.org/10.1093/esr/jcp006>.

Nakagawa, Shinichi, Paul C. D. Johnson, and Holger Schielzeth. 2017.
“The Coefficient of Determination $`R^2`$ and Intra-Class Correlation
Coefficient from Generalized Linear Mixed-Effects Models Revisited and
Expanded.” *Journal of the Royal Society Interface* 14 (134): 20170213.
<https://doi.org/10.1098/rsif.2017.0213>.

Patterson, H. D., and R. Thompson. 1971. “Recovery of Inter-Block
Information When Block Sizes Are Unequal.” *Biometrika* 58 (3): 545–54.
<https://doi.org/10.1093/biomet/58.3.545>.

Rodriguez-Lopez, Merida, George Leckie, Jay S. Kaufman, and Juan Merlo.
2023. “Multilevel Modelling for Measuring Interaction of Effects Between
Multiple Categorical Variables: An Illustrative Application Using Risk
Factors for Preeclampsia.” *Paediatric and Perinatal Epidemiology* 37
(2): 154–64. <https://doi.org/10.1111/ppe.12932>.

VanderWeele, Tyler J., and Mirjam J. Knol. 2014. “A Tutorial on
Interaction.” *Epidemiologic Methods* 3 (1): 33–72.
<https://doi.org/10.1515/em-2013-0005>.
