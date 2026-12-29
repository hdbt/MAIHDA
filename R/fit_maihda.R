#' Fit a Single MAIHDA Model
#'
#' Fits one multilevel model for MAIHDA (Multilevel Analysis of Individual
#' Heterogeneity and Discriminatory Accuracy) using lme4, brms, WeMix (for
#' design-weighted (survey) data), or -- for an ordered-factor outcome -- a
#' cumulative link mixed model via \code{ordinal::clmm()}. For the full analysis,
#' with the null model, the adjusted model and the PCV, use \code{\link{maihda}},
#' which fits its models with this function.
#'
#' @param formula A formula specifying the model. Can include a random effect
#'   for stratum (e.g., \code{outcome ~ fixed_vars + (1 | stratum)}) or can
#'   directly specify the intersection variables to be used for forming strata
#'   (e.g., \code{outcome ~ fixed_vars + (1 | var1:var2:var3)}). If variables
#'   other than "stratum" are provided in the random effect, \code{\link{make_strata}}
#'   will be called internally to compute the strata and the formula will be
#'   updated.
#'   A random slope, such as \code{(1 + x | stratum)}, is fitted, but
#'   \code{summary()}, the VPC, the PCV and the other MAIHDA summaries need
#'   intercept-only random effects outside a longitudinal model (see \code{id}).
#'   Fitted by \code{glmer()} (\code{glmer.nb()} for \code{family = "negbinomial"})
#'   with \code{nAGQ} of 1 or more, a model with a random slope is refitted once when
#'   its fit stops with the variance of a block's first term, usually its intercept,
#'   at zero (in a block of three or more terms, also what is left of a later term's
#'   variance after the terms before it): glmer's first stage can leave it there,
#'   where the likelihood can still rise as that variance and the term's covariances
#'   with the later terms move off zero, and its second stage stops there too. The
#'   refit starts from the other side of that bound: with one later term, the sign of
#'   their covariance reversed; with two or more, along the direction in which the
#'   likelihood rises fastest. It is made by glmer's second stage with the
#'   \code{bobyqa} optimiser and replaces the fit when its -2 log-likelihood is lower
#'   by more than 1e-4.
#'   Such a model is then searched with each random-effect block's terms re-expressed
#'   as described for \code{lmer()} below and the fixed effects as the coefficients of
#'   centred and scaled columns, from lme4's starting values of the variance parameters
#'   with the fit's fixed effects and from the fit's own estimates, and refitted from the
#'   lower end by glmer's second stage with \code{bobyqa} when its -2 log-likelihood is
#'   lower by more than 1e-4: with a slope covariate far from zero or in large units,
#'   such as a birth or calendar year, glmer's own second stage cannot resolve the
#'   slope's variance and can stop short of the maximum, often with what is left of that
#'   variance at zero, where lme4 calls the fit singular. Fitting then takes about one
#'   and a half times as long, and up to about four times.
#'   A fit refitted either way is refitted once more from its estimates by glmer's
#'   second stage with the optimiser your control names for that stage
#'   (\code{Nelder_Mead} by default; where Nelder-Mead's own first steps fail, or it
#'   stops without converging, its first steps are 0.1\% of each estimate, at least
#'   1e-6). This adds up to about three quarters to the time of a \code{glmer()} fit so
#'   refitted, and about doubles that of a \code{glmer.nb()} fit. Kept unless it ends
#'   higher than the refit or its optimiser reports a failure, the fit then records
#'   that optimiser, as glmer's own fits do; \code{lme4::refit()} of a fit without a
#'   control runs the optimiser the fit records, at its package's defaults.
#'   Fitted by \code{lmer()} outside a longitudinal model, a model with a random
#'   slope is refitted from the other side of such a bound when lmer's fit stops at
#'   one, and from a start carried back from the same model with each random-effect
#'   block's terms, other than an intercept, centred at their means and divided by their
#'   standard deviations in a block with an intercept, and divided by their root mean
#'   squares in a block without one, such as \code{(0 + x | ctx)} or the slope of
#'   \code{(1 + x || stratum)}. Besides stopping at the bound, lmer can stop short of
#'   the optimum when a slope covariate is far from zero or in large units, such as age
#'   in years or a calendar year, and where what is left of the variance of a block's
#'   last term after the terms before it is zero while the criterion still falls as that
#'   variance moves off zero; the fit kept and lmer's own fit are then refitted once
#'   more from that variance moved to the lowest criterion along it. A refit replaces
#'   lmer's fit when its REML criterion (deviance for a maximum-likelihood fit) is lower
#'   by more than 1e-4, the lowest of them kept; this takes about four times as long as
#'   one fit, and up to about nine times where lmer's own fit stops with a variance at
#'   zero.
#'   Pass \code{start} through \code{...} to fit from your own starting values only.
#' @param data A data frame containing the variables in the formula. An explicit
#'   \code{NA} level of a factor (\code{addNA()}) is a missing value in the outcome,
#'   in a grouping column of a random-effect term, in \code{context} and in \code{id},
#'   as \code{\link{make_strata}} reads it in a stratum dimension, and a message names
#'   those columns; in a covariate it stays a level of its own.
#' @param engine Character string specifying which engine to use: "lme4"
#'   (default), "brms", "wemix" (design-weighted pseudo-maximum-likelihood via
#'   \code{WeMix::mix()}; requires \code{sampling_weights}), or "ordinal"
#'   (cumulative link mixed model via \code{ordinal::clmm()}; requires an
#'   ordinal family). When \code{sampling_weights} is supplied and \code{engine}
#'   is left at its default, the engine switches to "wemix" automatically (with
#'   a message); likewise an ordinal family (or an auto-detected ordered-factor
#'   outcome) switches the default engine to "ordinal".
#' @param family Character string, family object, or family function specifying
#'   the model family. Common options: "gaussian", "binomial", "poisson",
#'   "negbinomial". Default is "gaussian".
#'   \code{family = "negbinomial"} fits an overdispersed count model with the
#'   dispersion parameter theta \emph{estimated} from the data: lme4 via
#'   \code{lme4::glmer.nb()} and brms via its \code{shape} parameter (log link
#'   only; not supported by the wemix engine). A fixed-theta
#'   \code{MASS::negative.binomial(theta)} family object is also accepted with
#'   \code{engine = "lme4"} and is fitted with \code{glmer()}, honouring the
#'   supplied theta. With lme4 an estimated theta needs \code{nAGQ} of 0 or 1:
#'   \code{glmer.nb()} mis-estimates theta under adaptive quadrature, so
#'   \code{nAGQ > 1} is an error there (a fixed theta is not affected).
#'   Whether theta is estimated or supplied, the lme4 engine takes no \code{weights}
#'   other than 1 for this family: lme4 applies them to only one term of the
#'   log-likelihood. Where each weight is a number of rows, repeat the rows, as in
#'   \code{data[rep(seq_len(nrow(data)), w), ]}. \code{engine = "brms"} takes any
#'   weights, written in the formula as \code{y | weights(w)}.
#'   \code{family = "ordinal"} (alias \code{"cumulative"}; or
#'   \code{\link{maihda_cumulative}("probit")} / \code{brms::cumulative()} for a
#'   non-logit link) fits a cumulative (proportional-odds) model for an
#'   \emph{ordered-factor} outcome: \code{ordinal::clmm()} under the automatic
#'   "ordinal" engine, \code{brms::cumulative()} under \code{engine = "brms"}.
#'   The VPC/ICC lives on the latent scale (level-1 variance \eqn{\pi^2/3}
#'   logit / 1 probit, as for binomial models) and response-scale predictions
#'   are \emph{expected category scores} (categories scored 1..K in order). An
#'   ordered-factor outcome with 3+ levels under the default family selects
#'   this model automatically, with a warning. The logit and probit links are
#'   supported; \code{sampling_weights}, \code{context}, and lme4-style
#'   \code{weights}/\code{subset}/\code{offset} arguments are not available on
#'   the clmm path.
#'   If the outcome variable appears to be binary and the default family is used,
#'   the function will automatically switch to "binomial", recode two-level
#'   responses to 0/1 for \code{glmer()}, and issue a warning. A row with a
#'   missing value in a model term, \code{context}, \code{id} or \code{time} does
#'   not count in either automatic choice, and with \code{engine = "brms"} neither
#'   does a row that brms drops, such as one with a missing \code{x} beside
#'   \code{is.na(x)}. With \code{family} left unspecified, an outcome with one value
#'   on every row the model fits (a number, a logical, a label or one observed factor
#'   level) is an error on every engine, naming the outcome, the value and the number
#'   of rows: no model of it can be estimated.
#'   When a two-level non-0/1 response is recoded (on either the auto-detected or
#'   an explicit \code{family = "binomial"} path), the mapping follows the usual
#'   convention -- the first level becomes 0 (reference) and the second becomes 1
#'   (the modeled event), where "first/second" means alphabetical order for a
#'   character outcome and the declared order for a factor. The chosen mapping is
#'   reported via a \code{message()} and stored on the result as
#'   \code{$response_recoding}; set the factor levels (or supply a 0/1 outcome) to
#'   control which level is the event.
#'   With \code{engine = "brms"} or \code{"wemix"}, a binomial outcome that is not
#'   \code{cbind()}, \code{trials()} or a proportion and has one value on every row the
#'   model fits, as a 0/1 outcome without a 1 has, is an error that names the outcome,
#'   the value and the number of rows: no model of it can be estimated. Under
#'   \code{brms::bernoulli()}, so is any outcome with one value on those rows.
#'   \code{engine = "lme4"} leaves such an outcome to \code{glmer()}, which stops on it
#'   by default.
#'   A VPC/ICC needs a level-1 variance on the scale of the stratum variance, which is
#'   defined for \code{gaussian("identity")}, the binomial/Bernoulli families with a
#'   logit, probit, or complementary log-log (\code{cloglog}) link (latent level-1
#'   variance \eqn{\pi^2/3}, 1, and \eqn{\pi^2/6} respectively), the ordinal families
#'   (the same values: cumulative with a logit or probit link, and \pkg{brms}'s
#'   \code{sratio()}, \code{cratio()} and \code{acat()} with any of the three links),
#'   \code{poisson("log")}, and the negative binomial with a log link (level-1 variance
#'   \code{log(1 + 1/lambda + 1/theta)} at the \emph{marginal} expected count
#'   \code{lambda}; Nakagawa, Johnson & Schielzeth 2017 -- see
#'   \code{\link{summary.maihda_model}} for how \code{lambda} is computed).
#'   \code{fit_maihda()} refuses any other link of a cumulative or negative binomial
#'   model. It fits any other family or link that the engine can, such as
#'   \code{Gamma(link = "log")}, after a message: \code{summary()} stops on that model,
#'   and so do the functions built on \code{summary()}, such as
#'   \code{\link{compare_maihda}}. \code{\link{maihda}} and
#'   \code{\link{compare_maihda_groups}} refuse such a family before they fit anything.
#'   \code{\link{calculate_pcv}}, \code{\link{stepwise_pcv}} and
#'   \code{\link{pcv_importance}} compare stratum variances only and take it. (With
#'   \code{engine = "lme4"} that needs \pkg{lme4} 2.1-0 or later for a Gamma, an inverse
#'   Gaussian or a non-identity Gaussian model: an older one misestimates the stratum
#'   variance, and these functions warn that the PCV can be far off.)
#' @param autobin Logical indicating whether numeric variables used only for
#'   automatic strata creation should be binned by \code{\link{make_strata}}.
#'   Default is TRUE.
#' @param context Optional character vector naming one or more higher-level
#'   \emph{context} columns in \code{data} (e.g. \code{"school"},
#'   \code{"hospital"}, \code{"region"}). Each enters the model as a crossed
#'   intercept-only random effect alongside the intersectional stratum effect --
#'   \code{outcome ~ covars + (1 | stratum) + (1 | context)} -- giving the
#'   \emph{contextual cross-classified MAIHDA} of the literature (individuals
#'   cross-classified by stratum and place/institution). \code{\link{summary.maihda_model}}
#'   then partitions the unexplained variance into between-stratum vs.
#'   between-context vs. residual, and the headline VPC/ICC remains the
#'   between-stratum share (now net of the context). A context variable may not be
#'   a stratum dimension or \code{"stratum"} itself, and may not already appear as
#'   a fixed-effect term (its variance would then be absorbed by the fixed part).
#'   A context with few levels (say < 10) identifies its variance weakly with
#'   either engine: \code{lme4} estimates it imprecisely, at zero (a singular fit)
#'   when the levels differ little, and with \code{engine = "brms"} its posterior
#'   depends on the prior on its standard deviation (under the default prior it
#'   comes out high when the context effects are smaller than that prior's scale,
#'   most with two or three levels), and the context share and the VPC depend on
#'   it. Prefer contexts with many levels; with few, report the context
#'   share with its interval (a \code{brms} summary also gives the realised partition,
#'   which depends little on that prior when each context and stratum has enough data;
#'   see the section Realised strata and contexts of \code{\link{maihda}}), or enter
#'   the context as a fixed effect instead
#'   (\code{outcome ~ context + (1 | ...)}, without \code{context =}) when only
#'   the strata net of it are wanted.
#'   Writing the random effect directly in the formula (\code{... + (1 | school)})
#'   fits the same model but is summarised generically as "Other random effects";
#'   only \code{context =} activates the labelled contextual partition.
#'   Not supported by the \code{wemix} engine.
#' @param sampling_weights Optional single character string naming a numeric
#'   column of \code{data} holding individual \emph{sampling} (survey/design)
#'   weights, for a \strong{weighted MAIHDA} on survey data. Sampling weights are
#'   not the same thing as lme4's \code{weights=} (precision weights, which
#'   rescale the residual variance), so combining \code{sampling_weights} with
#'   \code{engine = "lme4"} is an error.
#'
#'   \strong{What this does and does not buy you.} A single person-level weight
#'   column is all this argument accepts: there is no representation of the
#'   sampling hierarchy -- no primary sampling units, no sampling strata, no
#'   higher-stage or conditional weights, no finite-population corrections, and no
#'   replicate weights. Weighting the likelihood makes the point estimates target
#'   the population-weighted estimand, which is the main reason to use it. The
#'   standard errors, however, are \emph{not} general design-based standard errors
#'   for a multistage or stratified sample, because none of the design features
#'   that drive them are supplied. Treat the intervals as approximate unless your
#'   design genuinely matches the assumptions below; for full design-based
#'   inference on such data, use replicate weights with a survey-specific package.
#'
#'   Two engines support them:
#'   \itemize{
#'     \item \code{engine = "wemix"} (chosen automatically when \code{engine} is
#'       left at its default): weighted pseudo-maximum-likelihood via
#'       \code{WeMix::mix()} (Rabe-Hesketh & Skrondal 2006), the estimator used
#'       for NAEP/PISA analysis. The individual weights enter at level 1
#'       unchanged and the level-2 (stratum) weights are 1, because
#'       intersectional strata are treated as exhaustive population cells
#'       included with certainty -- so this is a \emph{single-stage} weighted
#'       model, and it is that assumption the inference rests on. Supports
#'       \code{gaussian(identity)} and \code{binomial(logit)} models with the
#'       canonical single \code{(1 | stratum)} random intercept and no
#'       \code{offset()} term: \code{WeMix::mix()} leaves an offset out of the
#'       model it fits, so a formula with one is an error. For a Gaussian outcome,
#'       fit the response minus the offset instead (the same model) and add the
#'       offset back to its predictions. A \code{binomial(logit)} model whose
#'       between-stratum variance is estimated at zero is an error as well:
#'       \code{WeMix::mix()} cannot return that fit. It is a common result for
#'       the adjusted model when the strata are additive, and
#'       \code{engine = "brms"} returns a fit there. Fixed-effect
#'       standard errors are the sandwich (robust) errors WeMix reports, which
#'       account for the weighting and for dependence within the model's own
#'       grouping (the intersectional strata) -- but not for clustering or
#'       stratification induced by the sample design, which the strata do not
#'       represent. The VPC/PCV are reported as point estimates (no bootstrap --
#'       see \code{\link{summary.maihda_model}}).
#'     \item \code{engine = "brms"}: the weights enter the model as likelihood
#'       weights (\code{y | weights(w)}), normalized to mean 1, giving a
#'       \emph{pseudo-posterior}: point estimates target the population-weighted
#'       estimand but credible intervals are not design-based -- interpret them
#'       cautiously. Full design-based (replicate-weight / linearised) variances
#'       for the variance components are not computed.
#'   }
#'   Rows with a missing or non-positive sampling weight are dropped with a
#'   warning. The column names \code{.maihda_sw} (brms likelihood weight) and
#'   \code{.maihda_l2wt} (WeMix level-2 weight) are \strong{reserved} for the
#'   design-weighted engines: they are written into the analytic data internally,
#'   so a model that supplies \code{sampling_weights} may not also reference a
#'   variable of either name in its formula (fitting would error). Default
#'   \code{NULL} (unweighted).
#' @param id Optional single character string naming a person/unit identifier
#'   column for a \strong{longitudinal (growth-curve) MAIHDA} on long-format data
#'   (one row per measurement occasion). Id values must be \emph{globally}
#'   unique to a person -- ids numbered within a site or group (person "1" in
#'   every site) would merge different people's trajectories, and an id
#'   appearing in more than one stratum is rejected with an error. Supplied
#'   together with \code{time}, it
#'   makes the model a 3-level growth curve -- occasions within individuals
#'   (\code{id}) within intersectional strata -- with a random intercept and slope
#'   on \code{time} at \emph{both} the individual and stratum levels. The growth
#'   random effects are added automatically: write the strata shorthand
#'   \code{(1 | var1:var2)} (or \code{(1 | stratum)}) only, not the slopes. The
#'   between-stratum variance (and hence the VPC) then becomes a function of time;
#'   \code{\link{summary.maihda_model}} reports the time-varying VPC. Longitudinal
#'   fits are supported by \code{engine = "lme4"}/\code{"brms"} only (not
#'   \code{wemix}/\code{ordinal}), and are incompatible with \code{context} and
#'   \code{sampling_weights}. Default \code{NULL} (cross-sectional). See
#'   Bell, Evans, Holman & Leckie (2024).
#' @param time Optional single character string naming a numeric measurement-time
#'   column (e.g. wave 0, 1, 2, ... or age), required for a longitudinal MAIHDA;
#'   see \code{id}. When the time axis does not start at 0 (age, calendar year,
#'   waves coded 10, 11, ...), the growth terms are fit on internally
#'   \emph{centered} time (\code{time - min(time)}, with a message): the raw
#'   polynomial basis over an offset range is ill-conditioned and can silently
#'   converge to a wrong solution. With \code{engine = "lme4"} the model is also fit
#'   on time divided by the power of ten that puts its span between 1 and 10 (days
#'   over five years are divided by 1000; a span already between 1 and 10 is left as
#'   it is), with a message: counted in fine units (days, or months for a quadratic
#'   curve), lme4's optimisers stop far from the optimum, mostly without a convergence
#'   warning. A model fitted by \code{glmer()} (\code{glmer.nb()} for
#'   \code{family = "negbinomial"}) is refitted as well: glmer's first stage often
#'   leaves a growth block's intercept variance at zero, where the likelihood still
#'   rises with the sign of the intercept-slope covariance reversed, and its second
#'   stage stops there. Linear growth with a stratum slope is refitted from two more
#'   starts, which reset the person-level block and start the stratum block at half the
#'   person-level intercept SD and 0.71 times its slope SD, with an intercept-slope
#'   correlation of 0.71 or -0.71; a refit replaces the fit when its -2 log-likelihood
#'   is lower by more than 1e-4. Then any glmer growth fit that still has a block's
#'   intercept variance at zero is refitted from the other side of that bound by glmer's
#'   second stage with the \code{bobyqa} optimiser and, when that refit is kept, once more:
#'   across the bound again if it stops at one, otherwise from where it stops; each refit
#'   is kept on the same terms. Every glmer growth fit is then searched as a glmer model
#'   with a random slope is (see \code{formula}), with the penalised least squares inside
#'   each likelihood evaluation run to a relative tolerance of 1e-10 (lme4's is 1e-7), and
#'   refitted from the lower end when its -2 log-likelihood is lower by 0.001 or more:
#'   glmer's own second stage stops quadratic growth fits short of the maximum, often near
#'   a zero variance of the quadratic term, where lme4 calls the fit singular. This takes
#'   about three times as long as one fit; the searches add about a fifth to that, and a
#'   refit from them about as much again. A fit any of these refits replaced is then
#'   refitted once more from its estimates by glmer's second stage with the optimiser your
#'   control names for that stage, as described for \code{formula}, which adds about a
#'   twentieth. \code{lme4::refit()} of a glmer growth fit on a simulated response
#'   (\code{lme4::bootMer()} makes one for each draw) runs the optimiser the fit records
#'   from the fit's estimates, and \code{Nelder_Mead}, the default, often stops short of
#'   the response's maximum there; the bootstraps of \code{summary()} refit each draw as
#'   \code{fit_maihda()} fits the model. Pass
#'   \code{start} through \code{...} to fit from your own starting values only; they are
#'   on the internal time when \code{time} is scaled. All results (the time-varying VPC,
#'   the PCV, the fixed effects in \code{summary()}, plots,
#'   predictions) are reported on the original \code{time} scale; the lme4 fit stored
#'   in the result's \code{model} element is on the internal time. The column name
#'   \code{.maihda_ctime} is reserved for the internal time variable. Default
#'   \code{NULL}.
#' @param time_degree Polynomial degree of the growth curve when \code{time} is
#'   supplied: 1 (default) linear, 2 quadratic, etc. The brms engine supports
#'   degree 1 only.
#' @param stratum_slope Longitudinal only: keep the stratum-level random slope(s)
#'   on \code{time}? \code{TRUE} (default) fits the canonical Bell et al. (2024)
#'   structure, \code{(time | id) + (time | stratum)}, in which the between-stratum
#'   variance is a function of time. \code{FALSE} fits \code{(time | id) +
#'   (1 | stratum)}: the individual level keeps its growth block, but strata differ
#'   in \emph{level} only, so the between-stratum variance -- and the numerator of
#'   the VPC -- is constant over time and no \code{PCV_slope} is defined. It assumes
#'   that the strata do not diverge over time. A \code{(time | stratum)} block that
#'   collapses to a perfect intercept-slope correlation does not show that: few
#'   strata, few occasions per stratum or irregular measurement times produce such
#'   fits when the strata diverge too, and where they do, \code{FALSE} moves their
#'   slope differences into the person-level slope variance. The VPC still varies
#'   with time through the person-level slope
#'   variance and the residual, so this is a time-constant between-stratum
#'   \emph{variance}, not a time-constant VPC. A Gaussian growth model fitted by
#'   \code{lmer()} with a stratum slope, or with quadratic or higher growth, is fitted
#'   from lme4's starting values and again from more starts, and a refit replaces lmer's
#'   fit when its REML criterion (deviance for a maximum-likelihood fit) is lower by more
#'   than 1e-4: lme4's default optimiser can stop at a boundary of a random-effect block
#'   away from the optimum. When another of these fits within 1e-4 of the criterion of the
#'   fit that would be kept lies on every variance bound that fit lies on and on at least
#'   one more, and stands at an optimum of the criterion, the one of them on the most
#'   bounds is kept: where the optimum lies on a variance bound, a fit can stop just short
#'   of it, and the fit on the bound is the one whose singular-fit caveat and \code{NA}
#'   PCVs describe that optimum. lme4 runs no convergence check on a singular fit; it
#'   counts as standing at an optimum when the package's own measure puts it within 1e-4
#'   of a stationary point of the criterion. When lme4's convergence check flags the fit
#'   that would be kept and accepts another of these fits whose criterion is within 1e-4
#'   of it, that one is kept: the check's tolerance lies within the range in which the
#'   optimiser stops, so that the same optimum is flagged from one start and not from
#'   another, and on one processor and not on another. With linear growth the starts are
#'   scaled by the person-level
#'   block, with a positive and a negative stratum intercept-slope correlation; with
#'   quadratic or higher growth one start is lmer's fit of the same model on time
#'   centred at the middle of its range, and, when that refit and lmer's fit differ by
#'   more than 0.01, another has both covariance blocks diagonal; when the fit so kept
#'   does not stand at an optimum by the package's own measure, singular or not, the
#'   criterion is minimised by \code{\link[minqa]{bobyqa}} from lme4's default start with
#'   each random-effect block's terms centred and scaled, the model is refitted from where
#'   that ends, and the refit is kept when its criterion is lower by more than 1e-4.
#'   Pass \code{start} through \code{...} to fit from your own starting values only; they
#'   are on the internal time when \code{time} is scaled (see \code{time}).
#' @param interactions Opt-in per-stratum interaction diagnostic
#'   (\code{\link{maihda_interactions}}), attached as the \code{interactions} slot
#'   and shown by \code{print()}. \code{FALSE} (default) skips it; \code{TRUE}
#'   computes it with the diagnostic's default correction (\code{adjust = "BH"}); or
#'   pass a \code{\link[stats]{p.adjust}} method name, including \code{"none"} for the
#'   uncorrected view. It is meaningful only on an \emph{adjusted} model (the
#'   dimensions' main effects in the fixed part); on a null model
#'   \code{maihda_interactions} warns. This is the single-fit parallel to the
#'   default-on \code{interactions} of \code{\link{maihda}}.
#' @param count_approximation Which latent-scale level-1 (observation) variance
#'   approximation the VPC/ICC of a \emph{log-link count} model uses, from table 1
#'   of Nakagawa, Johnson & Schielzeth (2017): \code{"lognormal"} (default,
#'   \eqn{\ln(1 + 1/\lambda\ [+\ 1/\theta])}), \code{"delta"}
#'   (\eqn{1/\lambda\ [+\ 1/\theta]}), or \code{"trigamma"}
#'   (\eqn{\psi_1(\lambda)} for Poisson,
#'   \eqn{\psi_1((1/\lambda + 1/\theta)^{-1})} for the negative binomial), with
#'   \eqn{\lambda} the marginal expected count (see
#'   \code{\link{summary.maihda_model}}). The three agree above about
#'   \eqn{\lambda = 2} and diverge sharply below it, where the VPC depends heavily
#'   on the choice; \code{summary()} reports the method and \eqn{\lambda}, and
#'   warns below that threshold. Nakagawa et al. recommend the trigamma form; at low
#'   counts it gives the smallest VPC of the three. The default is the approximation
#'   \code{performance::icc()} uses, but evaluated at a different \eqn{\lambda} on
#'   an adjusted model, so the two VPCs agree exactly only for a null model. Used
#'   by \code{summary()}, the bootstrap intervals and the longitudinal VPC(t);
#'   ignored for every other family. The count-scale VPC of Leckie et al. (2020),
#'   from \code{\link{maihda_vpc_response}}, partitions the variance of the counts
#'   themselves and does not depend on this choice.
#' @param ... Additional arguments passed to \code{lmer}/\code{glmer} (lme4),
#'   \code{brm} (brms), or \code{WeMix::mix()} (wemix; e.g. \code{nQuad},
#'   \code{fast}). The wemix engine rejects \code{mix()}'s \code{center_grand} and
#'   \code{center_group}, under any partial spelling: WeMix centres the covariates
#'   internally without keeping the centring constants, so predictions could not
#'   reproduce the fit. Centre covariates in \code{data} before fitting instead.
#'   It likewise rejects an \code{offset()} term in the formula (see
#'   \code{sampling_weights}).
#'   The lme4 engine rejects a \code{control} that makes lme4 scale the covariates
#'   (\code{autoscale = TRUE}, or a \code{check.scaleX} that rescales): lme4 leaves such
#'   a fit on the scaled covariates, which the predictions, contrasts and plots do not
#'   allow for. Rescale covariates in the formula or in \code{data} instead, for
#'   example \code{I(income / 1000)} or \code{scale(income)}, which also centres.
#'   The lme4-style \code{weights} (precision weights),
#'   \code{subset}, and \code{offset} arguments are honoured only by the
#'   \code{lme4} engine, which applies them directly (no \code{weights} for a
#'   negative-binomial model, see \code{family}). The exception is a model whose
#'   dispersion \pkg{lme4} estimates, as 2.1-0 and later do by default for a
#'   \code{Gamma()}, an \code{inverse.gaussian()} or a non-identity \code{gaussian()}
#'   family: its weights are divided by their mean over the fitted rows. Only their ratios
#'   then matter: they are not counts of rows, and a row that stands for several has to be
#'   repeated. The dispersion, \code{sigma(fit$model)^2}, is that of a row of average
#'   weight. A row whose weight is missing, zero, negative or not finite is left out of the
#'   fit. \code{TRUE} and \code{FALSE} count as 1 and 0, a time span and text that holds
#'   numbers are read as numbers, and blank text and \code{"NA"} are missing weights; a
#'   factor, a list and other text in a row of the model are an error.
#'   The \code{wemix}, \code{ordinal}, and \code{brms} engines reject all three
#'   arguments: none takes them as a top-level fitting argument (brms in particular
#'   expects weighting/offset as formula addition terms, \code{weights(.)} /
#'   \code{offset(.)}, and design weights via \code{sampling_weights}). Prefilter
#'   \code{data} instead of using \code{subset} on those engines.
#'   On \code{engine = "brms"} the response may carry the \code{trials()} and
#'   \code{weights()} addition terms (\code{y | trials(n)}, \code{y | weights(w)});
#'   any other -- \code{se()}, \code{rate()}, \code{cens()}, \code{trunc()},
#'   \code{mi()}, ... -- is refused, since the VPC, predictions and summaries do not
#'   model it. Write an exposure as \code{+ offset(log(expo))} rather than
#'   \code{rate(expo)}: for a Poisson model the same model, which they do (for a
#'   negative binomial, brms's \code{rate()} also scales the shape by the exposure,
#'   which the offset does not).
#'   An \code{engine = "brms"} fit without a \code{seed} takes its sampler seed from
#'   R's random-number stream, so \code{set.seed()} before the call reproduces it,
#'   with the chains run in parallel (\code{cores > 1}) as well.
#'
#' @return A maihda_model object containing:
#'   \item{model}{The fitted model object (lme4, brms, WeMix, or ordinal::clmm). An
#'     ordinal fit with a between-stratum variance of zero comes from
#'     \code{clmm()}'s general routine, \code{clmm.control(useMatrix = TRUE)}, the
#'     one that can return it. An ordinal model with fixed effects is fitted on its
#'     design with the columns centred and scaled (scaled only under
#'     \code{threshold = "symmetric2"}), since a covariate far from zero or on a large
#'     or tiny scale can stall the optimiser, and is returned in the formula's own
#'     terms with the gradient and Hessian of that fit, which give its standard
#'     errors; a fit given a \code{start} is made as the formula stands. With a link
#'     other than the log, an lme4 fit of a \code{Gamma()} model, and from \pkg{lme4}
#'     2.1-0 on also of an \code{inverse.gaussian()} or a non-identity
#'     \code{gaussian()} one, is made on the outcome divided by its mean, the scale
#'     lme4's starting values and steps suit, and returned in the unit of the data. In
#'     that unit you give \code{start}, \code{offset}, \code{etastart} and
#'     \code{mustart}; a \code{control} acts on the divided outcome. Where lme4 cannot
#'     do this, the fit is that to the outcome as it stands, with a warning that it can
#'     be far from the best one. \code{update()}, \code{lme4::refit()} and
#'     \code{lme4::bootMer()} fit the outcome as it stands, and so does
#'     \code{\link{calculate_pcv}(bootstrap = TRUE)} for models fitted with
#'     \code{nAGQ = 0}. For an outcome with a mean far from 1 they can end far from the
#'     best fit or stop: divide the outcome by its mean yourself before you use them. An lme4
#'     fit's call gives its control as a call to \code{lme4::lmerControl()} or
#'     \code{lme4::glmerControl()}, so \code{lme4::bootMer()} and
#'     \code{confint(method = "boot")} refit it as they refit lme4's own fits. A
#'     glmer fit that \code{fit_maihda()} last refitted by bobyqa, or by Nelder-Mead
#'     with first steps of its own where Nelder-Mead's own fail, names that refit's
#'     control instead, bound in the formula's environment, and both stop on it: a
#'     draw refitted from the fit with those steps can stop short of its maximum. A
#'     control whose optimiser is a function is named the same way, as
#'     \code{lme4::refit()} does not take one. The standard errors that \code{vcov()}
#'     and \code{summary()} give for a binomial or count lme4 fit itself can be wrong
#'     when a covariate is far from zero, such as a calendar year, or in large or very
#'     small units; \code{\link[=summary.maihda_model]{summary()}} of the
#'     \code{maihda_model} gives the right ones}
#'   \item{engine}{The engine used ("lme4", "brms", "wemix", or "ordinal")}
#'   \item{sampling_weights}{The sampling-weight column name when supplied,
#'     NULL otherwise}
#'   \item{formula}{The model formula}
#'   \item{data}{The data used for fitting}
#'   \item{family}{The family used}
#'   \item{strata_info}{The strata information from make_strata() if available, NULL otherwise}
#'   \item{context_vars}{The context variable name(s) when \code{context} was
#'     supplied, NULL otherwise}
#'   \item{interactions}{The \code{maihda_interactions} diagnostic when
#'     \code{interactions} is not \code{FALSE}, NULL otherwise}
#'   \item{response_recoding}{For a recoded two-level outcome, a data frame mapping
#'     each original level to its 0/1 value and role (reference/event); NULL when no
#'     recoding occurred}
#'   \item{diagnostics}{Fit-quality diagnostics, surfaced by the print and
#'     summary methods: singular fit / convergence for lme4, WeMix and ordinal
#'     (clmm) fits, and MCMC convergence (maximum Rhat, divergent transitions)
#'     for brms. lme4 checks a fit in the units of its covariates (a \code{glmer()}
#'     fit in those of its fixed effects and random slopes, an \code{lmer()} fit in
#'     those of its random slopes), so its checks can fire at the maximum when such a
#'     covariate is far
#'     from zero or in large units, as a calendar year or an income is. When they
#'     fire and the optimiser reports success, the fit counts as converged if it lies
#'     within a tenth of a standard error of a stationary point of its likelihood (the
#'     restricted likelihood for an lmer fit by REML), measured with those covariates
#'     centred and scaled (a slope in a \code{diag()} block only scaled); the distance is
#'     \code{stationary_distance}, and lme4's
#'     messages are kept in \code{lme4_overruled} when the fit converged by it.
#'     lme4's warnings are then not passed on: \code{print()} and \code{summary()} say
#'     what lme4 warned of and how far the fit is. A fit that does not count as converged
#'     keeps its warnings. lme4's gradient tolerance also lies inside the range in which
#'     its optimisers stop, so it flags fits a few millionths of a deviance unit above
#'     their optimum. A fit that lme4's checks flag is therefore first fitted once more
#'     from its estimates, and that fit is returned when lme4 checks and accepts it and
#'     its criterion is not higher by more than 1e-4: an \code{lmer()} fit with a tighter
#'     stop of its optimiser (\code{xtol_rel = 1e-5}, \code{ftol_abs = 1e-10}) unless you
#'     pass a \code{control}, a \code{glmer()} fit by its second stage with the control
#'     of its call. A fit from your own \code{start} and a \code{glmer.nb()} fit are not
#'     fitted again. For a model fitted to the outcome divided by its mean (see
#'     \code{model}) all of this is read from that fit, so the unit of the outcome does
#'     not decide it.
#'     lme4's singular-fit test, a diagonal entry of a random-effect block's relative
#'     Cholesky factor below 1e-4, is taken in the units of the covariates too and can fire
#'     on a block with a slope on such a covariate that is not at the boundary: in an lmer
#'     fit, or a glmer fit with \code{nAGQ} of 1 or more, outside a longitudinal model, a
#'     block with a slope is at the boundary when a diagonal entry of its factor with the terms
#'     centred and scaled (in a block without an intercept, divided by their root mean
#'     square) is below 0.01, and lme4's own verdict is \code{lme4_singular} where the
#'     two differ. A fit with a \code{diag()}, \code{cs()} or \code{ar1()} block keeps
#'     lme4's test. In a \code{Gamma()}, an \code{inverse.gaussian()} or a non-identity
#'     \code{gaussian()} model such an entry is a standard deviation on the scale of the
#'     link, which under any link but the log changes with the unit of the outcome. It is
#'     divided by the level-1 standard deviation on that scale before either limit
#'     applies, so that unit does not decide the verdict. Where lme4 calls such a fit
#'     singular and the record does not, lme4's message is not passed on and
#'     \code{print()} reports it instead; \code{lme4_singular_units} holds what lme4's
#'     test depends on there: \code{"outcome"}, \code{"covariates"}, both or neither.
#'     A glmer fit (\code{nAGQ}
#'     of 1 or more), or an lmer fit outside a longitudinal model, with the variance
#'     of a random-effect block's first term, usually
#'     its intercept, at zero (or, in a block of three or more terms, what is left of
#'     a later term's variance after the terms before it, such as a quadratic growth
#'     block's slope perfectly correlated with its intercept), where the likelihood
#'     still rises as the block's variances and covariances move, or as that variance
#'     and the term's covariances with the later terms
#'     move off zero, has stopped at a bound of lme4's parametrisation and counts as
#'     not converged; those blocks are in \code{boundary_traps}. A slope's entry can lie
#'     within lme4's 1e-4 of that bound at its natural size when its covariate is in
#'     large units, as a covariate in thousands is; such a column is not at a bound
#'     (\code{at_bound} is \code{FALSE}), and the fit counts as not converged when the
#'     likelihood still rises as the block's variances and covariances move. An lmer fit
#'     outside a
#'     longitudinal model that lme4 calls singular, which lme4 does not check further,
#'     or one with a random slope that lme4 does not check because of its size (by
#'     default one of 10,000 rows or more, or with 10 or more variance parameters),
#'     counts as not converged when a search of the same model, from lme4's starting
#'     values with each random-effect block's terms centred and scaled and from a
#'     variance at zero moved off it, reaches a REML criterion (deviance for a
#'     maximum-likelihood fit) 0.01 or more below the fit's; that amount is
#'     \code{search_gain}. A fit refitted as described under \code{formula} has been
#'     through those searches already, so this concerns a fit made from your own
#'     \code{start} or a singular one without a random slope. A glmer fit with \code{nAGQ} of 1 or
#'     more and a random slope, outside a longitudinal model and with no \code{diag()},
#'     \code{cs()} or \code{ar1()} block, that lme4 calls singular
#'     is searched from the fit with its random-effect terms and fixed effects centred
#'     and scaled, and counts as not converged when the search reaches a deviance 0.01
#'     or more below the fit's (\code{search_gain}); such a fit refitted as described
#'     under \code{formula} has been through such searches already and is not searched
#'     again. A glmer fit with \code{nAGQ} of 1 or more and a random slope, outside a
#'     longitudinal model, that lme4 does not check because of its size (by default one
#'     of 10,000 rows or more, or with 20 or more parameters, fixed effects included)
#'     and does not call singular is measured as one whose checks fired, and counts as
#'     not converged, with \code{lme4_unchecked} TRUE, a tenth of a standard error or
#'     more from a stationary point; where that cannot be measured it is searched in the
#'     same way. An lme4 fit also
#'     carries likelihood-adequacy caveats -- count overdispersion and zero
#'     inflation, stratum random-effect non-normality and longitudinal residual
#'     autocorrelation -- reported only when a conservative threshold is crossed,
#'     since the VPC/PCV and interaction estimates are conditional on the
#'     likelihood holding. Every one of those checks is lme4-only, so a cumulative
#'     (clmm) fit raises no adequacy caveat at all: it stores a single descriptive
#'     fixed-only proportional-odds proxy statistic, never flagged because it
#'     cannot be separated from stratum heterogeneity; use
#'     \code{\link{maihda_proportional_odds_test}} to test that assumption}
#'
#' @seealso \code{\link{maihda}} for the full analysis;
#'   \code{\link{summary.maihda_model}}, \code{\link{calculate_pcv}},
#'   \code{\link{compare_maihda}} and \code{\link{predict_maihda}} for what to do
#'   with a single fitted model.
#'
#' @examples
#' \donttest{
#' # Standard approach: manually create strata first
#' strata_result <- make_strata(maihda_sim_data, vars = c("gender", "race", "education"))
#' model <- fit_maihda(health_outcome ~ age + (1 | stratum),
#'                     data = strata_result$data,
#'                     engine = "lme4")
#'
#' # Simplified approach: specify stratifying variables directly in the grouping structure
#' # The function internally calls make_strata() to create intersectionals
#' model2 <- fit_maihda(health_outcome ~ age + (1 | gender:race:education),
#'                      data = maihda_sim_data,
#'                      engine = "lme4")
#'
#' # Contextual cross-classified MAIHDA: strata crossed with a higher-level
#' # context (here country) -- the literature's cross-classified MAIHDA.
#' data(maihda_country_data)
#' model3 <- fit_maihda(math ~ 1 + (1 | gender:ses),
#'                      data = maihda_country_data,
#'                      context = "country")
#' summary(model3)  # between-stratum vs. between-country vs. residual
#' }
#'
#' @export
#' @importFrom lme4 lmer glmer
#' @importFrom reformulas findbars nobars
#' @importFrom rlang enquos eval_tidy
#' @importFrom stats gaussian binomial poisson
fit_maihda <- function(formula, data, engine = "lme4", family = "gaussian",
                       autobin = TRUE, context = NULL, sampling_weights = NULL,
                       id = NULL, time = NULL, time_degree = 1,
                       stratum_slope = TRUE, interactions = FALSE,
                       count_approximation = c("lognormal", "delta", "trigamma"),
                       ...) {
  # Input validation
  if (!inherits(formula, "formula")) {
    stop("'formula' must be a formula object")
  }

  if (!is.data.frame(data)) {
    stop("'data' must be a data frame")
  }

  # Validated up front (not lazily at summary() time) so a typo fails at the fit
  # rather than several minutes of MCMC later. Inert for every family whose
  # level-1 variance is a distribution constant; only the log-link count branches
  # read it.
  count_approximation <- maihda_check_count_approximation(count_approximation)

  # Not assigned when it is left out: missing(engine) is asked below.
  if (!missing(engine)) {
    engine <- maihda_plain_engine(engine)
  }

  # Sampling (design) weights select the design-weighted engine. lme4 weights are
  # PRECISION weights -- feeding survey weights to lmer/glmer maximises the wrong
  # objective -- so an explicit engine = "lme4" with sampling_weights is an error
  # rather than a silent misfit; the default engine switches to "wemix".
  if (!is.null(sampling_weights)) {
    sampling_weights <- maihda_validate_sampling_weights(sampling_weights, data)
    if (missing(engine)) {
      engine <- "wemix"
      message("fit_maihda(): 'sampling_weights' supplied; using engine = \"wemix\" ",
              "(design-weighted pseudo-maximum-likelihood via WeMix). Set 'engine' ",
              "explicitly to silence this message or to choose engine = \"brms\".")
    } else if (identical(engine, "lme4")) {
      stop("Sampling weights are not supported by engine = \"lme4\": lme4's ",
           "weights are precision weights (they rescale the residual variance), ",
           "not sampling weights, so survey weights would give invalid estimates. ",
           "Use engine = \"wemix\" (pseudo-maximum-likelihood, recommended) or ",
           "engine = \"brms\" (pseudo-posterior).", call. = FALSE)
    }
  }

  if (!is.character(engine) || length(engine) != 1 ||
      !engine %in% c("lme4", "brms", "wemix", "ordinal")) {
    stop("'engine' should be one of: lme4, brms, wemix, ordinal", call. = FALSE)
  }

  # A variable taken out with `-`, as pid of y ~ x - pid, is in no term of the model, so
  # its missing values drop no row: the formula goes on without it, as stats::update()
  # writes it on the strata shorthand route. brms keeps those rows by itself and gets
  # the formula as written.
  if (!identical(engine, "brms")) {
    formula <- maihda_drop_removed_terms(formula)
  }

  context <- maihda_validate_context(context, data)

  if (identical(engine, "wemix")) {
    if (is.null(sampling_weights)) {
      stop("engine = \"wemix\" is the design-weighted MAIHDA fit and requires ",
           "'sampling_weights' (the sampling-weight column). For an unweighted ",
           "fit use engine = \"lme4\" or \"brms\".", call. = FALSE)
    }
    if (!is.null(context)) {
      stop("engine = \"wemix\" does not support 'context' (WeMix fits no crossed ",
           "random effects). Use engine = \"lme4\" or \"brms\" for a contextual ",
           "cross-classified model.", call. = FALSE)
    }
  }

  # An explicit NA level (addNA()) of the outcome, a grouping column, the context or
  # the id is a missing value, as make_strata() reads it in a stratum dimension: every
  # engine, the family detection and the auto-bin cut-points leave those rows out.
  na_read <- maihda_na_levels_as_missing(
    data, maihda_na_level_columns(formula, data, context, id), "fit_maihda()")
  data <- na_read$data
  na_levels <- na_read$na_levels

  # Capture the forwarded engine arguments as quosures (each keeps its expression
  # AND its environment) and evaluate them once, here, against the data. Plain
  # `...` forwarding turns data-masked arguments into ..1/..2 promises that bypass
  # the data mask once fit_maihda is called through maihda()/compare_maihda_groups();
  # rlang::eval_tidy() instead resolves each argument against the data columns first
  # and then the caller's scope, so weights = a_column, weights = a_caller_variable,
  # and subset = y %in% c("no", "yes") all work at any nesting depth. Evaluating the
  # subset here, against the ORIGINAL response, also makes it immune to the 0/1
  # recoding below. The resulting values feed binary detection and the engine call.
  dot_quos <- rlang::enquos(...)
  # Internal fast-path flag set only by maihda()'s crossed-dimensions preliminary
  # pass, which needs the resolved strata/family metadata but discards the fit
  # itself. Pull it out of the engine dots BEFORE they are evaluated, so it is
  # neither eval'd against the data nor forwarded to lme4/brms; a full fit never
  # sees it (default FALSE). It is intentionally not a formal argument -- it is an
  # internal switch, not part of the public fit_maihda() interface.
  metadata_only <- isTRUE(tryCatch(
    rlang::eval_tidy(dot_quos[[".metadata_only"]]), error = function(e) FALSE))
  dot_quos[[".metadata_only"]] <- NULL
  dot_vals <- lapply(dot_quos, function(q) rlang::eval_tidy(q, data = data))
  # A partial spelling (subs = keep, weig = w) reaches the engine as subset / weights;
  # rename it before anything below reads or refuses those by exact name (see
  # maihda_resolve_engine_dots()).
  dot_vals <- maihda_resolve_engine_dots(dot_vals, engine, family)
  subset_value <- dot_vals[["subset"]]
  # Resolve a character (row-name) subset to a positional logical mask against this
  # data's own row names, up front, so the engine receives a logical vector rather
  # than a raw character subset. base `[`'s character row-indexing partial-matches
  # and inserts phantom NA rows, so a raw character subset can make the fitted sample
  # diverge from the analytic sample family detection, 0/1 recoding and strata
  # binning key off (all of which resolve names by exact %in% via maihda_row_mask).
  # A no-op for logical/numeric subsets and when there is no `subset`.
  if (is.character(subset_value)) {
    subset_value <- rownames(data) %in% subset_value
    dot_vals[["subset"]] <- subset_value
  }
  weights_value <- dot_vals[["weights"]]
  # The external offset= (lme4's only NA-dropping fitting argument besides weights)
  # is forwarded to the engine below, where lme4 puts it in its model frame and
  # na.omit drops offset-NA rows. Extract it here so every analytic mask -- family
  # detection, 0/1 recoding, strata auto-binning, longitudinal validation/centering
  # -- is keyed off the SAME rows the engine fits: an offset-NA row carrying an
  # out-of-sample outcome value would otherwise flip the auto-detected family, and an
  # out-of-range occasion would mis-anchor the growth time-centering. Only the lme4
  # engine accepts an offset (wemix/brms/ordinal reject it above/below), so this is
  # NULL on every other path.
  offset_value <- dot_vals[["offset"]]

  maihda_check_weights_conflict(sampling_weights, dot_vals)

  # Read lme4 PRECISION weights as numbers and normalize invalid ones (zero / negative /
  # non-finite -> NA, the case lme4 actually drops) up front, so binary/ordinal
  # detection, strata auto-binning, and the fit all use the same analytic sample. Shared
  # with compare_maihda_groups(), maihda() and maihda_describe() via
  # maihda_normalize_precision_weights() so the four cannot drift apart. A no-op on the
  # wemix/brms paths (they reject precision weights below) and when no `weights` was
  # supplied.
  if (!is.null(weights_value)) {
    weights_value <- maihda_normalize_precision_weights(
      weights_value, nrow(data), engine, "fit_maihda()",
      rows = maihda_lme4_rows(formula, data, subset = subset_value, offset = offset_value,
                              extra_vars = c(context, id, time)))
    dot_vals[["weights"]] <- weights_value
  }

  # Neither engine takes lme4's data-masked fitting arguments: WeMix::mix() has no
  # subset/offset, and brms expects weighting / offset information as formula
  # ADDITION terms (weights(), offset()), absorbing a top-level one into `...`
  # where it is ignored -- while family detection and strata auto-binning above DID
  # honour it, so preprocessing would describe one analytic sample and the engine fit
  # another. Reject them with guidance rather than fit the wrong model. (Design
  # weights come through 'sampling_weights', which brms supports as likelihood
  # weights.) compare_maihda_groups() refuses them the same way, once. The ordinal
  # engine refuses them in its own block below, after the family handshake, so an
  # explicit engine = "ordinal" keeps reporting a family contradiction first.
  if (engine %in% c("wemix", "brms")) {
    maihda_refuse_engine_dots(engine, dot_vals)
  }

  # The weighted engines drop rows whose sampling weight is non-finite or <= 0
  # (not just NA), so base the binary/ordinal detection AND any 0/1 recoding on the
  # same analytic sample: maihda_sampling_weight_mask() maps those engine-excluded
  # weights to NA, which the shared row mask (maihda_row_mask) already drops.
  # Precision (lme4 prior) weights keep their NA-only handling.
  detect_weights <- if (!is.null(sampling_weights)) {
    maihda_sampling_weight_mask(data[[sampling_weights]])
  } else {
    weights_value
  }
  # WeMix::mix() also leaves out every row with a missing value in a column the formula
  # names (maihda_wemix_named_rows()).
  if (identical(engine, "wemix")) {
    detect_weights[!maihda_wemix_named_rows(formula, data)] <- NA
  }

  # Automatically switch to binomial for binary outcomes if family is default.
  # Detect on the analytic sample lme4/brms will actually fit -- the model frame
  # after transformations, NA-dropping, any `subset`, and dropping rows with a
  # missing prior weight -- so an outcome that is only 0/1 once excluded rows are
  # removed is still recognised as binary. An ORDERED factor outcome with 3+
  # levels under the default family likewise auto-switches to the cumulative
  # (ordinal) model -- it would otherwise just error inside lmer() -- with the
  # binary check taking precedence (a 2-level ordered factor is a binomial
  # model). Both switches warn so the family choice is never silent. The context, id
  # and time enter the formula only below, so the detection is given their names: the
  # fit drops a row missing one of them too. An outcome with one value on those rows is
  # refused before a family is chosen: it is no binary outcome, and a Gaussian model of
  # it has a residual variance of 0.
  if (missing(family)) {
    later_vars <- c(context, id, time)
    maihda_stop_constant_outcome(formula, data, subset = subset_value,
                                 weights = detect_weights, offset = offset_value,
                                 extra_vars = later_vars, engine = engine)
    is_binary <- tryCatch(
      maihda_response_is_binary(formula, data, subset = subset_value,
                                weights = detect_weights, offset = offset_value,
                                extra_vars = later_vars, engine = engine),
      error = function(e) FALSE)
    if (isTRUE(is_binary)) {
      warning("The outcome variable appears to be binary. Automatically switching to family = 'binomial'. To fit a Linear Probability Model, explicitly specify family = 'gaussian'.", call. = FALSE)
      family <- "binomial"
    } else if (isTRUE(tryCatch(
      maihda_response_is_ordinal(formula, data, subset = subset_value,
                                 weights = detect_weights, offset = offset_value,
                                 extra_vars = later_vars, engine = engine),
      error = function(e) FALSE))) {
      warning("The outcome variable is an ordered factor. Automatically ",
              "switching to the cumulative (ordinal) model, family = 'ordinal'. ",
              "Specify a family explicitly to override.", call. = FALSE)
      family <- "ordinal"
    }
  }

  # Family <-> engine handshake for the cumulative (ordinal) model. lme4 cannot
  # fit it, so an ordinal family with the default engine auto-switches to the
  # clmm-based "ordinal" engine (mirroring the sampling_weights -> wemix switch
  # above), an explicit engine = "lme4" is an error, and engine = "ordinal"
  # without an ordinal family is an error. An explicit engine = "wemix" falls
  # through to maihda_wemix_check_family()'s targeted rejection.
  is_ordinal <- maihda_family_is_ordinal(
    if (is.function(family)) tryCatch(family(), error = function(e) NULL) else family
  )
  if (is_ordinal) {
    if (missing(engine) && is.null(sampling_weights)) {
      engine <- "ordinal"
      message("fit_maihda(): ordinal (cumulative) family; using engine = ",
              "\"ordinal\" (ordinal::clmm). Set 'engine' explicitly to silence ",
              "this message or to choose engine = \"brms\".")
    } else if (identical(engine, "lme4")) {
      stop("lme4 cannot fit a cumulative (ordinal) model. Use engine = ",
           "\"ordinal\" (ordinal::clmm, the default for this family) or ",
           "engine = \"brms\" (brms::cumulative).", call. = FALSE)
    }
  } else if (identical(engine, "ordinal")) {
    stop("engine = \"ordinal\" fits cumulative (ordinal) models; supply ",
         "family = \"ordinal\" / maihda_cumulative() (or let an ordered-factor ",
         "outcome select it automatically).", call. = FALSE)
  }
  if (identical(engine, "ordinal")) {
    if (!is.null(sampling_weights)) {
      stop("engine = \"ordinal\" does not support 'sampling_weights'. Use ",
           "engine = \"brms\" for a sampling-weighted cumulative model ",
           "(pseudo-posterior).", call. = FALSE)
    }
    if (!is.null(context)) {
      stop("engine = \"ordinal\" does not support 'context' (the clmm path fits ",
           "the canonical single (1 | stratum) structure only). Use engine = ",
           "\"brms\" for a contextual cross-classified cumulative model.",
           call. = FALSE)
    }
    maihda_refuse_engine_dots(engine, dot_vals)
  }
  maihda_refuse_lme4_scaling(engine, dot_vals)
  # A brms response addition term other than trials() / weights() -- se(), rate(),
  # cens(), trunc(), mi(), ... -- changes the model in ways the VPC, predictions and
  # summaries do not follow; refused here, before any data work (see
  # maihda_brms_check_addition_terms()). The cumulative path refuses every addition
  # term itself, below.
  if (identical(engine, "brms") && !is_ordinal) {
    maihda_brms_check_addition_terms(formula)
  }

  # Longitudinal (3-level growth) MAIHDA: when 'time' is supplied, validate the
  # id/time specification now (engine and the wemix/ordinal/context/sampling
  # restrictions are already resolved). The growth formula is built AFTER strata
  # resolution below, so this only records the validated spec.
  lng_spec <- NULL
  if (!is.null(time) || !is.null(id)) {
    lng_spec <- maihda_validate_longitudinal(id, time, time_degree, data,
                                             engine = engine,
                                             sampling_weights = sampling_weights,
                                             context = context,
                                             formula = formula,
                                             stratum_slope = stratum_slope,
                                             family = family)
  }

  # Parse formula to find grouping variables and resolve the strata shorthand.
  # Shared with maihda_describe(), so the pre-model description is built from
  # exactly the same parsing/strata machinery as the fit.
  # Auto-bin the strata cut-points on EXACTLY the rows the fit uses, so
  # fit_maihda(data, subset = keep, ...) gives the same tertile boundaries -- and
  # therefore the same stratum membership and VPC/PCV -- as fitting the already
  # filtered analytic data. A row the fit drops can still carry an extreme but
  # non-missing value of the binning variable, which would shift the quantiles and
  # redefine OTHER rows' strata. The fitted rows leave out those removed by `subset`,
  # by a missing outcome or covariate (na.omit over the model frame, or brms's own
  # rule, transformed terms such as log(x) included), by a missing precision weight or
  # offset, by an invalid sampling weight (non-finite / <= 0, mapped to NA in
  # `detect_weights` above), and by a missing context, id or time, which enter the
  # formula only below (maihda_strata_bin_rows()).
  strata_bin_rows <- maihda_strata_bin_rows(
    formula, data, subset = subset_value, weights = detect_weights,
    offset = offset_value, extra_vars = c(context, lng_spec$id, lng_spec$time),
    engine = engine)
  strata_res <- maihda_resolve_strata_formula(formula, data, autobin,
                                              bin_rows = strata_bin_rows)
  formula <- strata_res$formula
  data <- strata_res$data
  strata_info <- strata_res$strata_info
  strata_vars <- strata_res$strata_vars
  strata_sep <- strata_res$strata_sep
  strata_autobin_info <- strata_res$autobin_info

  # Longitudinal growth structure: now that the stratum grouping is resolved,
  # replace the random part with the canonical 3-level growth blocks
  # (time... | id) + (time... | stratum) and ensure the time polynomial is in the
  # fixed part. The fit then flows through the unchanged lme4/brms branches (they
  # already pass random slopes to the engine); $longitudinal_info tags the model so
  # summary()/predict()/plot() route to the time-varying path.
  longitudinal_info <- NULL
  if (!is.null(lng_spec)) {
    has_stratum_re <- any(vapply(reformulas::findbars(formula),
      function(b) "stratum" %in% all.vars(b[[3]]), logical(1)))
    if (!has_stratum_re) {
      stop("A longitudinal MAIHDA needs a stratum random effect. Use the shorthand ",
           "(1 | var1:var2) or include (1 | stratum); the id/time growth slopes are ",
           "added automatically (do not write them in the formula).", call. = FALSE)
    }
    # The analytic sample -- exactly the rows the engine fits, after `subset`, a
    # missing precision weight, and missing-value dropping over the resolved
    # formula's variables plus id/time. Every ROW-SENSITIVE longitudinal check and
    # the time-centering below key off THIS mask, not the full input: validating or
    # centering on rows the fit drops is what let an excluded row (an out-of-subset
    # occasion, a missing outcome/covariate, a value only a transformation such as
    # log(x) makes missing, a zero/NA-weight row) spuriously fail the cross-stratum id
    # check, slip past the repeated-measures gate, or mis-anchor the centering. id and
    # time are not in the formula yet. Falls back to keeping every row if the mask
    # cannot be built.
    analytic_keep <- tryCatch(
      maihda_strata_bin_rows(formula, data, subset = subset_value,
                             weights = weights_value, offset = offset_value,
                             extra_vars = c(lng_spec$id, lng_spec$time),
                             engine = engine),
      error = function(e) rep(TRUE, nrow(data)))
    if (!any(analytic_keep)) analytic_keep <- rep(TRUE, nrow(data))
    analytic_data <- data[analytic_keep, , drop = FALSE]

    # Genuinely repeated measures, re-checked on the analytic sample: at least one id
    # must recur among the FITTED rows, else the (time | id) person effects are
    # unidentified and this is not a longitudinal design. maihda_validate_longitudinal()
    # already applied this to the full input; repeating it here catches data whose only
    # repeats sit on rows the fit drops (an out-of-subset/missing/zero-weight occasion).
    lng_ids <- analytic_data[[lng_spec$id]]
    if (!any(duplicated(lng_ids[!is.na(lng_ids)]))) {
      stop("The data do not look longitudinal: every '", lng_spec$id, "' value is ",
           "unique, so there are no repeated measurements to model. Supply ",
           "long-format data (one row per measurement occasion).", call. = FALSE)
    }
    # Ids must identify people globally, not within a site/group: an id spanning more
    # than one stratum would merge different people's trajectories in (time | id).
    # Checked on the analytic sample so an excluded row cannot inject a spurious
    # (id, stratum) pairing the fit never sees.
    maihda_check_longitudinal_ids(analytic_data, lng_spec$id)
    # Growth-term identifiability, re-checked on the analytic sample: the input
    # passed maihda_validate_longitudinal(), but the rows dropped above can push
    # the FITTED rows below the thresholds -- fewer than time_degree + 1 distinct
    # times, or no person left with two distinct times -- leaving lme4 to return
    # arbitrary slope variances with only a singularity note.
    maihda_check_longitudinal_times(analytic_data, lng_spec$id, lng_spec$time,
                                    lng_spec$time_degree)

    # Fit the growth terms on internally CENTERED time whenever the time axis does
    # not start at 0 (age, calendar year, waves coded 10, 11, ...): the raw
    # polynomial basis over an offset range is near-collinear, and lme4 can converge
    # to a false optimum WITHOUT flagging a convergence failure, silently corrupting
    # the time-varying VPC and the PCV. Centering makes the fit the same optimization
    # problem as the equivalent 0-anchored coding. Every user-facing time (ref_time,
    # reporting grids, plots) stays on the original scale, and prediction newdata
    # rebuilds the derived column from the original time column (see
    # maihda_prepare_prediction_data). Center on the analytic rows (analytic_keep):
    # deriving the centre from excluded early/late waves would leave the fitted times
    # off-centre and defeat the stability protection.
    #
    # An lme4 fit (maihda_longitudinal_scales_time()) is also fit on time divided by the
    # power of ten that puts its span in [1, 10) (maihda_longitudinal_scale(); 1, no
    # scaling, for a span already there): counted in fine units such as days, the slope
    # entries of lme4's covariance parameters are tiny next to the intercept's and lmer and
    # glmer stop far from the optimum, in most fits recorded as converged. The stored fit
    # stays on the internal time and every quantity in units of time is converted back
    # where it is read (see the header of longitudinal.R). Scaled on the analytic rows,
    # as centred.
    tv <- data[[lng_spec$time]]
    center <- maihda_longitudinal_center(tv[analytic_keep])
    time_scale <- if (maihda_longitudinal_scales_time(engine, family)) {
      maihda_longitudinal_scale(tv[analytic_keep])
    } else {
      1
    }
    time_term <- lng_spec$time
    if (center != 0 || time_scale != 1) {
      # A formula already referencing the derived column is a package-derived
      # refit (maihda()'s null/adjusted pair re-entering with the first fit's
      # original_data): recomputing the column from the original time column is
      # idempotent and needs no repeat message. A fresh user column of the
      # reserved name was rejected by maihda_validate_longitudinal() above.
      derived_refit <- .maihda_ctime_col %in% all.vars(formula)
      data[[.maihda_ctime_col]] <- if (time_scale == 1) {
        tv - center
      } else {
        (tv - center) / time_scale
      }
      time_term <- .maihda_ctime_col
      if (!derived_refit) {
        span <- diff(range(tv[analytic_keep], na.rm = TRUE))
        k <- format(time_scale, scientific = FALSE)
        why <- c(if (center != 0) paste0("starts at ", center, ", not 0"),
                 if (time_scale != 1) paste0("spans ", format(span), " time units"))
        how <- if (time_scale == 1) {
          paste0("internally centered time (", lng_spec$time, " - ", center, ")")
        } else if (center == 0) {
          paste0("internally scaled time (", lng_spec$time, " / ", k, ")")
        } else {
          paste0("internally centered and scaled time ((", lng_spec$time, " - ", center,
                 ") / ", k, ")")
        }
        message("fit_maihda(): the time axis '", lng_spec$time, "' ",
                paste(why, collapse = " and "), ", so the growth terms are fit on ",
                how, " for numerical stability. All results are reported on the ",
                "original '", lng_spec$time, "' scale.")
      }
    }
    formula <- maihda_longitudinal_formula(formula, lng_spec$id, time_term,
                                           lng_spec$time_degree,
                                           orig_time = lng_spec$time,
                                           stratum_slope = lng_spec$stratum_slope)
    # time_range/ref_time here are provisional (pre-fit): they are recomputed
    # from the fitted analytic frame after the engine drops rows (see below),
    # so a baseline wave lost to missing outcomes does not anchor the VPC/PCV.
    longitudinal_info <- list(id = lng_spec$id, time = lng_spec$time,
                              time_degree = lng_spec$time_degree,
                              stratum_slope = lng_spec$stratum_slope,
                              time_term = time_term, time_center = center,
                              time_scale = time_scale,
                              time_range = range(tv, na.rm = TRUE),
                              ref_time = min(tv, na.rm = TRUE))
  }

  # Contextual cross-classified MAIHDA: append the higher-level context random
  # intercept(s) AFTER the stratum random effect is resolved, so the shorthand
  # (1 | var1:var2) path and the pre-built (1 | stratum) path both end up with
  # outcome ~ covars + (1 | stratum) + (1 | context). Idempotent: a context that
  # is already a random-effect grouping (e.g. when maihda() refits a derived
  # formula that carries the context term) is validated and tagged but not
  # appended again.
  context_info <- NULL
  if (!is.null(context)) {
    formula <- maihda_apply_context_formula(formula, context, strata_vars)
    context_info <- list(context_vars = context)
  }

  # Convert family to family object if it's a string or constructor function
  # (shared with maihda_describe(), so both resolve a family spec identically).
  family <- maihda_resolve_family_spec(family)

  # Recompute on the RESOLVED family (the handshake above peeked at the raw
  # input), and refuse the links a cumulative or negative-binomial model does not take.
  is_ordinal <- maihda_family_is_ordinal(family)
  maihda_check_family_link(family)

  # Negative binomial in any accepted form: the "negbinomial" marker from the
  # string path, brms::negbinomial (function or object), or a fixed-theta
  # MASS::negative.binomial(theta) object, whose label "Negative Binomial(<theta>)"
  # the normalizer maps to the canonical name.
  is_negbin <- identical(maihda_normalize_family_name(family$family), "negbinomial")
  # lme4::glmer.nb() chooses theta by maximising glmer's logLik(), which under adaptive
  # quadrature (nAGQ > 1) leaves out the saturated log-likelihood -- a term that
  # depends on theta. theta and the variance components then come out wrong without
  # a warning: theta 0.087 against 1.62 at nAGQ = 1, and a stratum SD of 0, on a fit
  # whose integrated log-likelihood was 480 lower. A fixed theta is not estimated.
  nagq_value <- dot_vals[["nAGQ"]]
  if (is_negbin && identical(engine, "lme4") && identical(family$family, "negbinomial") &&
      is.numeric(nagq_value) && length(nagq_value) == 1L && isTRUE(nagq_value > 1)) {
    stop("engine = \"lme4\" cannot estimate the negative-binomial theta with ",
         "nAGQ > 1: lme4::glmer.nb() then chooses theta on a quadrature ",
         "log-likelihood that leaves out a theta-dependent term, so theta and the ",
         "variance components come out wrong. Use nAGQ = 1 (the Laplace ",
         "approximation), or fix theta with family = MASS::negative.binomial(theta).",
         call. = FALSE)
  }
  maihda_refuse_negbin_weights(engine, family, weights_value, rows = subset_value)

  # Recode a two-level (Bernoulli) response to 0/1 (glmer and brms bernoulli both
  # accept 0/1). Aggregated binomial responses -- cbind(success, failure) or
  # `y | trials(n)` -- are left untouched and remain binomial() models.
  is_binomial_family <- family$family %in% c("binomial", "quasibinomial")
  response_is_binary <- is_binomial_family &&
    maihda_response_is_binary(formula, data, subset = subset_value,
                              weights = detect_weights, offset = offset_value,
                              engine = engine)
  response_recoding <- NULL
  if (response_is_binary) {
    data <- maihda_prepare_binomial_response(data, formula, subset = subset_value,
                                             weights = detect_weights,
                                             offset = offset_value, engine = engine)
    # Mapping of original outcome levels to 0/1 (which level is the modeled event),
    # captured so it is inspectable on the returned model object.
    response_recoding <- attr(data, "response_recoding")

    # That recoding rewrites data[[outcome]] BY NAME, so it reaches a bare column
    # only; an EXPRESSION response arrives at the engine exactly as it evaluates. A
    # logical, a 0/1 value or a two-level factor is fine, but a character or a
    # non-0/1 numeric coding is not, and the engine's own complaint ("response must
    # be numeric or factor", "y values must be 0 <= y <= 1") says nothing about the
    # spelling being the cause. Name the cause and the remedy instead -- the same
    # outcome stored as a column IS recoded and fits.
    if (!is.symbol(formula[[2]])) {
      resp_value <- maihda_analytic_response(formula, data, subset = subset_value,
                                             weights = detect_weights,
                                             offset = offset_value, engine = engine)
      if (!maihda_binomial_expression_is_engine_ready(resp_value)) {
        # Describe the offending value without assuming its type: the predicate
        # refuses anything that is not logical / 0/1 / factor, so this has to cope
        # with whatever else turned up rather than error inside an error.
        resp_desc <- if (is.character(resp_value)) {
          "character values"
        } else {
          vals <- tryCatch(
            utils::head(sort(unique(as.character(resp_value[!is.na(resp_value)]))), 2),
            error = function(e) character(0))
          if (length(vals)) paste0("the values ", paste(vals, collapse = "/")) else
            paste0("a ", paste(class(resp_value), collapse = "/"), " value")
        }
        stop("The response ", paste(deparse(formula[[2]]), collapse = " "),
             " is a two-level outcome, but it is written as an expression and ",
             "evaluates to ", resp_desc,
             ". The 0/1 recoding applies to a bare outcome column only, so the ",
             "engine would receive this as it stands and reject it. Store the ",
             "outcome as a column of 'data' (which IS recoded), or write the ",
             "expression so it yields a logical or 0/1 value.", call. = FALSE)
      }
    }
  }

  # The pre-fit descriptive frame stored as $original_data: the FULL data (after
  # strata resolution and any 0/1 recoding) BEFORE the engine's analytic-sample drop,
  # so maihda_describe() can report the original total, missingness, and
  # excluded-weight counts against the analytic $data. Left NULL here and defaulted to
  # the path's `data` just before the result is built; only the brms paths that change
  # `data` in place below (the design-weighted one prunes it, a cumulative model takes
  # its outcome over the categories of the fitted rows) set it explicitly to the frame
  # before that change.
  # The wemix/ordinal paths intentionally leave it NULL -> it defaults to their
  # pre-built analytic sample, matching maihda_describe()'s documented contract
  # (totals == analytic there).
  original_data <- NULL

  # Metadata-only fast path (maihda()'s crossed-dimensions preliminary pass). That
  # decomposition builds and fits a SINGLE cross-classified model from the resolved
  # strata/family metadata; the preliminary fit of the supplied formula was only
  # ever read for that metadata and then discarded, so fitting it doubled the cost
  # (worst for brms: an extra compile + MCMC). Return the metadata -- resolved above
  # by the SAME strata / family / response-recoding machinery a full fit uses, so it
  # cannot drift from the fitted path -- and skip the engine dispatch entirely.
  # $original_data mirrors the default applied at the result-building tail (the full
  # pre-fit frame, after strata resolution and any 0/1 recoding). No class of
  # "maihda_model" so a stray summary()/predict() on it errors instead of silently
  # treating an unfitted stub as a model.
  if (isTRUE(metadata_only)) {
    return(structure(
      list(
        formula = formula,
        family = family,
        count_approximation = count_approximation,
        strata_info = strata_info,
        strata_vars = strata_vars,
        strata_sep = strata_sep,
        strata_autobin_info = strata_autobin_info,
        original_data = data,
        context_vars = context,
        context_info = context_info,
        longitudinal_info = longitudinal_info,
        metadata_only = TRUE
      ),
      class = "maihda_model_metadata"
    ))
  }

  if (identical(engine, "wemix")) {
    # WeMix supports linear and binomial-logit models with the canonical single
    # (1 | stratum) intercept; reject anything else with a targeted message before
    # touching the engine. An aggregated binomial response (cbind / trials) has no
    # WeMix representation either.
    maihda_wemix_check_family(family)
    maihda_wemix_check_formula(formula)
    if (is_binomial_family && !response_is_binary) {
      # A 0/1 outcome with one value only on the rows mix() fits is no aggregated
      # response: say what it is.
      maihda_stop_constant_binary(formula, data, engine, family, subset = subset_value,
                                  weights = detect_weights, offset = offset_value)
      stop("engine = \"wemix\" supports a binary (Bernoulli) 0/1 outcome only; ",
           "aggregated binomial responses (cbind(success, failure) or trials) ",
           "are not supported. Use engine = \"lme4\" or \"brms\".", call. = FALSE)
    }
    # mix() leaves a formula offset() out of the fit (see maihda_wemix_check_offset()).
    maihda_wemix_check_offset(formula)
  }

  maihda_note_no_vpc(family, engine)

  # The factor levels and contrast matrices of the fitted design, kept for the engines
  # whose predictions rebuild that design by hand (wemix, ordinal; see
  # maihda_engine_fixed_coding()). lme4's prediction path reads the same record off
  # lme4's own design matrix, and brms predicts through its own machinery.
  fixed_coding <- NULL

  # Build the engine call from the already-evaluated `...` values. Each value is
  # bound in a private environment and referenced by name so the model's stored
  # call stays small and readable (e.g. weights = .maihda_arg_weights) rather than
  # embedding whole vectors, and the pre-evaluated subset is a plain logical that no
  # longer depends on the (now recoded) response. The formula's environment is
  # pointed at this env so that lme4/brms, which evaluate `weights`/`subset` against
  # the formula's environment, find the bound values (and the `data` symbol).
  # TRUE once maihda_fit_lmer_slopes(), or maihda_fit_glmer_bound() for a model with a
  # random slope, has made the fit from its searches, which maihda_fit_diagnostics()
  # otherwise runs on such a fit when lme4 calls it singular.
  searched <- FALSE
  # The warnings and messages an lme4 fit raised, held until its record is made.
  fit_conditions <- NULL
  # The lme4 fit to the outcome divided by its mean that the returned fit was made from.
  made_fit <- NULL
  if (engine == "wemix") {
    # Design-weighted pseudo-ML fit. The guard above bans data-masked engine
    # arguments (weights/subset/offset) for wemix, so the remaining dots are plain
    # values WeMix::mix() takes directly -- the fit_env machinery the other
    # engines need is unnecessary here. maihda_fit_wemix() also pre-builds the
    # analytic sample (complete cases, positive weights), so the `data` it
    # returns matches the rows actually fitted.
    maihda_require_wemix()
    wemix_fit <- maihda_fit_wemix(formula, data, family, sampling_weights, dot_vals)
    model <- wemix_fit$model
    data <- wemix_fit$data
    fixed_coding <- wemix_fit$coding
  } else if (engine == "ordinal") {
    # Cumulative link mixed model via ordinal::clmm(). Like the wemix branch,
    # the guard above bans data-masked engine arguments (weights/subset/offset),
    # so the remaining dots are plain values clmm() takes directly, and
    # maihda_fit_clmm() pre-builds the analytic sample (complete cases) so the
    # `data` it returns matches the rows actually fitted.
    maihda_require_ordinal()
    maihda_ordinal_check_formula(formula)
    data <- maihda_ordinal_prepare_response(data, formula)
    ord_fit <- maihda_fit_clmm(formula, data, family, dot_vals)
    model <- ord_fit$model
    data <- ord_fit$data
    fixed_coding <- ord_fit$coding
  } else {

  fit_env <- new.env(parent = environment(formula))
  fit_env$data <- data
  dot_args <- list()
  for (nm in names(dot_vals)) {
    bind_nm <- paste0(".maihda_arg_", nm)
    assign(bind_nm, dot_vals[[nm]], envir = fit_env)
    dot_args[[nm]] <- as.name(bind_nm)
  }
  # glmer() writes into its offset while it fits and puts it back only at its end. Where the
  # model frame keeps the vector it is given (na.action = na.fail or na.pass), that is a column
  # of the user's data and the offset of every other fit from this call: its restarts and the
  # refits of a bootstrap. The call names a copy, made whenever it is evaluated, so that a fit
  # that stops half way changes its own alone.
  if (is.numeric(dot_vals[["offset"]])) {
    dot_args[["offset"]] <- quote(.maihda_arg_offset + 0)
  }
  environment(formula) <- fit_env

  # A negative-binomial request without a theta (the "negbinomial" marker from
  # the family string, or brms::negbinomial) means theta is to be ESTIMATED:
  # lme4 does that in glmer.nb(), brms via its 'shape' parameter. A fixed-theta
  # MASS::negative.binomial(theta) object instead is a complete GLM family that
  # plain glmer() accepts, so it takes the ordinary glmer path below, honouring
  # the user's theta.
  negbin_estimate_theta <- is_negbin &&
    identical(family$family, "negbinomial")

  if (engine == "lme4") {
    if (negbin_estimate_theta) {
      # glmer.nb() takes NO family argument -- it fits a Poisson glmer first,
      # ML-estimates theta, and refits with negative.binomial(theta). Its `...`
      # is forwarded to glmer(), so the bound dot_args (weights/subset/offset/
      # control, plus glmer.nb's own interval/tol/nb.control) pass through
      # unchanged via the fit_call below.
      fit_fun <- quote(lme4::glmer.nb)
      fit_args <- list(formula = formula, data = quote(data))
    } else {
      # Use lmer only for Gaussian with the identity link -- lmer takes no family
      # argument and silently ignores a non-identity link. Route a non-identity
      # Gaussian (e.g. gaussian(link = "log")) through glmer() so the link is
      # actually honoured, consistent with the family reported on the result.
      use_lmer <- family$family == "gaussian" && family$link == "identity"
      fit_fun <- if (use_lmer) quote(lme4::lmer) else quote(lme4::glmer)
      fit_args <- list(formula = formula, data = quote(data))
      if (!use_lmer) {
        fit_args$family <- family
      }
    }
  } else if (engine == "brms") {
    # Check if brms is installed
    if (!requireNamespace("brms", quietly = TRUE)) {
      stop("Package 'brms' is required but not installed. Please install it with: install.packages('brms')")
    }

    # A binomial or brms::bernoulli() outcome with one value only on the rows brms fits
    # (no event, or nothing but events) has no model to estimate: stop before brms, which
    # would ask for trials() under binomial().
    if (!response_is_binary) {
      maihda_stop_constant_binary(formula, data, engine, family, subset = subset_value,
                                  weights = detect_weights, offset = offset_value)
    }

    if (is_ordinal) {
      # The same response validation/coercion the clmm path applies: brms's
      # cumulative() needs an ordered factor, and the category order is
      # load-bearing either way. It reads the formula before the sampling weights
      # below put their weights() term beside the outcome; maihda() refits a weighted
      # fit's stored formula, which has that term already.
      data <- maihda_ordinal_prepare_response(
        data,
        if (is.null(sampling_weights)) formula else maihda_strip_brms_weights_term(formula))
      fit_env$data <- data
    }

    # Sampling weights enter the brms model as likelihood weights, which gives a
    # PSEUDO-posterior: point estimates target the population-weighted estimand,
    # intervals are not design-based. The weights are normalized to mean 1 so
    # expansion weights do not inflate the effective sample size, and rows with
    # missing/non-positive weights are dropped here so the stored data matches the
    # fitted rows.
    if (!is.null(sampling_weights)) {
      # Keep the pre-prune frame as $original_data (the descriptive total). The drop
      # below is the brms engine's analytic-sample selection -- the pseudo-likelihood
      # counterpart of lme4's na.omit -- so the fitted $data reflects it, but
      # $original_data must stay the full pre-fit frame (as on the lme4 path) or
      # maihda_describe() cannot report the original total / missingness / excluded
      # invalid-weight rows and would make total == analytic. A derived null/adjusted
      # refit re-enters here and re-prunes this same frame, so the fitted models are
      # unchanged; only the recorded provenance differs.
      original_data <- data
      prep <- maihda_prepare_brms_sampling_weights(data, formula, sampling_weights)
      data <- prep$data
      formula <- prep$formula
      fit_env$data <- data
      # No row-aligned `...` need re-slicing after this drop: the brms engine
      # rejects the lme4-style weights/subset/offset arguments (the only row-length
      # forwarded values) up front, so every remaining dot is a scalar / non-row
      # object brms takes as-is.
      message("fit_maihda(): sampling weights enter the brms model as likelihood ",
              "weights (normalized to mean 1), giving a pseudo-posterior: point ",
              "estimates target the population-weighted estimand, but credible ",
              "intervals are not design-based -- interpret them cautiously.")
    }

    # brms models a 0/1 response with bernoulli(); passing binomial() would
    # require a trials specification and errors on Bernoulli data. Only rewrite
    # when the response really is a two-level vector -- aggregated binomial
    # (cbind / trials) must stay binomial().
    if (response_is_binary) {
      family <- brms::bernoulli(link = family$link)
    }

    if (is_negbin) {
      if (!negbin_estimate_theta) {
        # A fixed-theta MASS::negative.binomial(theta) object has no brms
        # counterpart (brms always estimates its 'shape' = theta).
        stop("A fixed-theta negative.binomial(theta) family object is only ",
             "supported by engine = \"lme4\". For brms, use family = ",
             "\"negbinomial\" (theta is estimated as the 'shape' parameter).",
             call. = FALSE)
      }
      # Convert the plain marker list from the family-string path into the
      # proper brmsfamily; a user-supplied brms::negbinomial object already is one.
      family <- brms::negbinomial(link = family$link)
    }

    if (is_ordinal) {
      # Re-check the category count on the analytic sample the same way the clmm
      # path does, but BEFORE the (expensive) Stan fit: a category present only on
      # rows brms drops for missingness would otherwise silently reduce the model
      # order. sampling_weights, if any, already pruned `data` above.
      resp_name <- all.vars(formula[[2]])[1]
      ord_y <- data[[resp_name]]
      fitted_y <- droplevels(ord_y[maihda_brms_complete_rows(formula, data)])
      maihda_ordinal_assert_min_levels(fitted_y, resp_name,
                                       weighted = !is.null(sampling_weights))
      # brms counts the thresholds and names the categories on every row it is given
      # that has an outcome, but numbers the outcome on the rows it keeps, so a category
      # that only the rows it drops have would add a threshold no row informs, and each
      # category after it would carry the name of the one before it. The model takes the
      # categories of the rows it fits, as on the clmm path: rows of any other category,
      # which brms drops anyway, reach it without an outcome, and $original_data keeps
      # their values.
      if (nlevels(fitted_y) < nlevels(ord_y)) {
        if (is.null(original_data)) original_data <- data
        data[[resp_name]] <- factor(ord_y, levels = levels(fitted_y), ordered = TRUE,
                                    exclude = NULL)
        fit_env$data <- data
      }
      family <- maihda_brms_cumulative_family(family)
    }

    # brms passes an unseeded fit's seed = NA to rstan, which draws the seed from R's
    # random-number stream in the process that runs the chains. With parallel chains
    # (cores > 1) each chain runs in a process of its own whose stream starts afresh,
    # so set.seed() would not reproduce the fit; draw the seed here instead, from this
    # session's stream, where a serial fit's seed comes from. Under future = TRUE brms
    # runs the chains as futures seeded from this session, so nothing is drawn. The
    # dots are read by the brm() formals they bind to, so a partial spelling (se = 7,
    # cor = 2) counts, and a drawn seed takes the user's own spelling.
    brm_names <- names(maihda_resolve_dot_names(dot_vals, brms::brm,
                                                c("formula", "data", "family"),
                                                watch = c("seed", "cores", "future")))
    brm_dot <- function(arg, default) {
      at <- which(brm_names == arg)
      if (length(at) == 0L) default else dot_vals[[at[1L]]]
    }
    seed_value <- brm_dot("seed", NULL)
    cores_value <- brm_dot("cores", getOption("mc.cores", 1L))
    if ((is.null(seed_value) || (length(seed_value) == 1L && is.na(seed_value))) &&
        isTRUE(suppressWarnings(as.numeric(cores_value)) > 1) &&
        !isTRUE(brm_dot("future", getOption("future", FALSE)))) {
      seed_name <- c(names(dot_vals)[brm_names == "seed"], "seed")[1L]
      bind_name <- paste0(".maihda_arg_", seed_name)
      assign(bind_name, sample.int(.Machine$integer.max, 1L), envir = fit_env)
      dot_args[[seed_name]] <- as.name(bind_name)
    }

    fit_fun <- quote(brms::brm)
    fit_args <- list(formula = formula, data = quote(data),
                     family = family)
  }

  fit_call <- as.call(c(list(fit_fun), fit_args, dot_args))
  # The estimates of a model with a dispersion must not follow the unit of its precision
  # weights (see maihda_scale_precision_weights()).
  if (engine == "lme4" && !is.null(dot_vals[["weights"]])) {
    fit_env$.maihda_arg_weights <- maihda_scale_precision_weights(dot_vals, fit_call, fit_env,
                                                                  family)
  }
  # A growth model with a linear stratum slope, or with a time polynomial of degree 2 or
  # more, is refitted from more starting points and the fit with the lowest criterion is
  # kept: lmer's default optimiser can stop at a boundary of a random-effect block away
  # from the optimum (see maihda_fit_lmer_growth()).
  fit_model <- function(call) {
    if (maihda_growth_restarts_apply(fit_fun, longitudinal_info, dot_vals)) {
      maihda_fit_lmer_growth(call, fit_env, longitudinal_info$id,
                             time = maihda_lng_time_term(longitudinal_info),
                             time_degree = longitudinal_info$time_degree)
    } else if (maihda_glmer_growth_applies(fit_fun, longitudinal_info, dot_vals)) {
      # A glmer growth model is refitted from more starts and across a bound its first fit
      # can stop at (see maihda_fit_glmer_growth()).
      maihda_fit_glmer_growth(call, fit_env, longitudinal_info$id)
    } else if (maihda_glmer_bound_applies(fit_fun, longitudinal_info, dot_vals)) {
      # Any other glmer fit is refitted once from across such a bound, which only a
      # random-effect block with a slope can stop at, and a fit with a slope from searches
      # with its random effects and fixed effects re-expressed (see
      # maihda_fit_glmer_bound()).
      bound_fit <- maihda_fit_glmer_bound(call, fit_env)
      searched <<- isTRUE(tryCatch(maihda_lme4_has_slope(bound_fit), error = function(e) FALSE))
      bound_fit
    } else if (maihda_lmer_slopes_apply(fit_fun, longitudinal_info, dot_vals, formula)) {
      # An lmer fit with a random slope is refitted from across such a bound, from a start
      # carried back from its random-effect blocks' terms centred and scaled, and from a
      # variance at zero where the criterion falls off zero (see maihda_fit_lmer_slopes()).
      searched <<- TRUE
      maihda_fit_lmer_slopes(call, fit_env)
    } else {
      eval(call, fit_env)
    }
  }
  if (engine == "lme4") {
    lmm <- identical(fit_fun, quote(lme4::lmer))
    own_start <- "start" %in% names(maihda_resolve_dot_names(
      dot_vals, if (lmm) lme4::lmer else lme4::glmer,
      if (lmm) c("formula", "data") else c("formula", "data", "family"), watch = "start"))
    # What the fit raises is held until its record is made (below), and a fit that lme4's
    # convergence checks flag is refitted once from its estimates, the refit returned when
    # lme4 accepts it (see maihda_lme4_accepted_refit()); a fit from starting values of the
    # user's own is left as it is.
    run <- function(call) {
      fitted <- maihda_hold_fit_conditions(fit_model(call))
      if (own_start) fitted else maihda_lme4_accepted_refit(fitted, call, fit_env)
    }
    # A model whose fit depends on the unit of the outcome is fitted to the outcome divided by
    # its mean and given back in the outcome's unit, `made_fit` the fit as made (see
    # maihda_fit_outcome_unit()).
    fitted <- maihda_fit_outcome_unit(fit_call, fit_env, run)
    model <- fitted$value
    made_fit <- fitted$made
    fit_conditions <- fitted$conditions
    # The call names its control by a binding of `fit_env`, where lme4::bootMer() and
    # confint(method = "boot") do not look (see maihda_lme4_call_control()).
    model@call$control <- maihda_lme4_call_control(model@call$control, fit_env)
  } else {
    model <- fit_model(fit_call)
  }

  }

  # Capture fit-quality diagnostics (singular fit / non-convergence) and likelihood-
  # adequacy caveats so they can be reported by print()/summary(); lme4 surfaces the
  # convergence warnings only once at fit time. longitudinal_info (id / time) lets the
  # adequacy pass compute within-unit residual autocorrelation.
  diagnostics <- maihda_fit_diagnostics(model, longitudinal_info, searched = searched,
                                        made = made_fit)
  # What an lme4 fit raised is passed on now, without the warnings of lme4's convergence
  # checks when the record calls the fit converged, or the message of its singular-fit test
  # where the record overrules that (maihda_lme4_conditions_passed_on()).
  maihda_signal_conditions(
    maihda_lme4_conditions_passed_on(fit_conditions, diagnostics, scaled = !is.null(made_fit)))

  # Store the actual analytic model frame so downstream calculations use the
  # same rows as lme4/brms after their NA handling. The wemix and ordinal paths
  # pre-built their analytic samples above (complete cases), so `data` already
  # IS the fitted frame -- and model.frame() is undefined for WeMixResults,
  # while clmm's frame would drop the non-model columns (e.g. the stratum
  # dimension variables) the plots and group comparisons need.
  model_data <- if (engine %in% c("wemix", "ordinal")) {
    data
  } else {
    maihda_model_frame(model, fallback = data)
  }
  strata_info <- maihda_refresh_strata_counts(strata_info, model_data)
  attr(model_data, "strata_info") <- strata_info
  attr(model_data, "strata_vars") <- strata_vars
  attr(model_data, "strata_sep") <- strata_sep
  attr(model_data, "strata_autobin_info") <- strata_autobin_info

  # Recompute the longitudinal reference time and time range from the FITTED
  # analytic frame, not the pre-fit data: lme4/brms drop rows with missing
  # outcomes (or predictors), which can remove an entire baseline wave. The
  # earlier capture (from `data`) recorded ref_time = min(time) over rows that
  # may not all survive the fit; the VPC/PCV summaries then report a baseline at
  # a time not represented in the fitted sample (an extrapolation). model_data
  # holds the rows the engine actually used, so its min/range are the analytic
  # baseline and span.
  if (!is.null(longitudinal_info)) {
    # A centered fit's model frame carries only the derived centered column;
    # re-attach the original time (centered + offset) so every consumer reading
    # object$data[[time]] -- the reporting grids, the ref_time recomputation
    # below, the trajectory plots -- stays on the user's original time scale.
    tt <- longitudinal_info$time_term
    if (!identical(tt, longitudinal_info$time) &&
        !longitudinal_info$time %in% names(model_data) &&
        tt %in% names(model_data)) {
      sc <- maihda_lng_time_scale(longitudinal_info)
      model_data[[longitudinal_info$time]] <- if (sc == 1) {
        model_data[[tt]] + longitudinal_info$time_center
      } else {
        # A scaled time does not always give back the original when multiplied back
        # (1001 / 1000 * 1000 is not 1001 in floating point), and the reporting grid is
        # built from the distinct times, so each fitted row's own time is read from the
        # data.
        idx <- match(rownames(model_data), rownames(data))
        if (anyNA(idx)) {
          model_data[[tt]] * sc + longitudinal_info$time_center
        } else {
          data[[longitudinal_info$time]][idx]
        }
      }
    }
    tv_fit <- model_data[[longitudinal_info$time]]
    longitudinal_info$time_range <- range(tv_fit, na.rm = TRUE)
    longitudinal_info$ref_time <- min(tv_fit, na.rm = TRUE)
  }

  # Default the descriptive frame to this path's `data` unless a brms path already
  # captured the frame before it changed `data` above. For lme4 / unweighted brms
  # this is the full pre-fit frame; for wemix / ordinal it is the pre-built analytic
  # sample (totals == analytic, as documented).
  if (is.null(original_data)) original_data <- data

  # A MAIHDA reads the stratum random intercept's variance as between-stratum
  # inequality, so a fixed part that cannot represent the outcome's mean hands that
  # mean to the random intercept and the VPC/MOR/PCV stop describing the strata.
  # Checked on the RESOLVED formula and the frames actually available, once per fit,
  # so it also covers a null the caller supplied that way rather than derived.
  #
  # NOT for a cumulative model: its free THRESHOLDS are the intercepts, so the fixed
  # design never carries an intercept column and `0 +` is a no-op there. Verified
  # against clmm() directly -- ord ~ 0 + x + (1 | st) and ord ~ x + (1 | st) return
  # the same logLik (-609.885347) and the same stratum variance (0.314094) -- so the
  # warning would be a false alarm on every ordinal and brms-cumulative fit.
  if (!isTRUE(is_ordinal)) {
    maihda_warn_no_grand_mean(formula, list(original_data, model_data))
  }

  result <- structure(
    list(
      model = model,
      engine = engine,
      formula = formula,
      data = model_data,
      original_data = original_data,
      family = family,
      count_approximation = count_approximation,
      strata_info = strata_info,
      strata_vars = strata_vars,
      strata_sep = strata_sep,
      strata_autobin_info = strata_autobin_info,
      context_vars = context,
      context_info = context_info,
      sampling_weights = sampling_weights,
      longitudinal_info = longitudinal_info,
      response_recoding = response_recoding,
      diagnostics = diagnostics,
      fixed_coding = fixed_coding
    ),
    class = "maihda_model"
  )
  # The columns whose explicit NA level this call read as a missing value, with the
  # rows in it; absent when none.
  if (length(na_levels) > 0) result$na_levels <- na_levels

  # Opt-in per-stratum interaction diagnostic (parallel to maihda(), which computes
  # it by default). For a single fit this is meaningful only on the *adjusted*
  # model -- maihda_interactions() warns if the formula looks like a null model.
  if (!isFALSE(interactions)) {
    result <- maihda_attach_interactions(result, interactions)
  }

  return(result)
}

# The control of an lme4 fit's call, `control`, which fit_maihda() gives as a name bound in `env`
# (the formula's environment), written as lme4 writes a control given in the call: a call to
# lmerControl() or glmerControl() with each setting that differs from that function's default.
# lme4::bootMer(), which confint(method = "boot") calls, evaluates the call's control where it is
# called, so a name bound in `env` stops it, and then refits each draw from the fit by
# lme4::refit() with that control. Written so is a control with the user's own optimiser settings:
# the user's (`.maihda_arg_control`), and that of the last pass of a glmer fit a refit replaced
# (`.maihda_arg_finish_control`, maihda_glmer_finish()) when the pass took Nelder-Mead's own first
# steps. Controls with first steps of the package's own keep their names, so bootMer() stops on
# such a fit rather than refit its draws short: those of the refits by bobyqa
# (`.maihda_arg_refit_control`, `.maihda_arg_search_control`; with the search's, 36 of 36 draws
# of four Poisson fits with a slope on a birth year ended more than 0.01 short of their maximum
# in -2 log-likelihood, 24 by more than 1), and that of a last pass with first steps of 0.1% of
# each estimate (11 of 12 draws of two adjusted fits with a slope on a calendar or a birth year
# ended more than 0.01 short, by up to 2.2, where Nelder-Mead's own first steps failed on all 12).
# `control` is returned as it is when it is not such a name, when its optimiser is a function, or
# when the call does not give back the bound control exactly.
maihda_lme4_call_control <- function(control, env) {
  name <- if (is.name(control)) as.character(control) else ""
  if (!name %in% c(".maihda_arg_control", ".maihda_arg_finish_control")) {
    return(control)
  }
  value <- get0(name, envir = env, inherits = FALSE)
  glmm <- inherits(value, "glmerControl")
  if (!glmm && !inherits(value, "lmerControl")) {
    return(control)
  }
  default <- if (glmm) lme4::glmerControl() else lme4::lmerControl()
  user <- get0(".maihda_arg_control", envir = env, inherits = FALSE)
  if (is.null(user)) {
    user <- default
  }
  own <- c("optimizer", "optCtrl")
  if (!identical(unclass(value)[own], unclass(user)[own])) {
    return(control)
  }
  # An optimiser given as a function would be written into the call as its source, and
  # lme4::refit() does not take one.
  optimizer <- value$optimizer
  if (is.function(optimizer) ||
      (is.list(optimizer) && any(vapply(optimizer, is.function, logical(1))))) {
    return(control)
  }
  args <- list()
  for (field in names(value)) {
    # The checks are arguments of their own (check.rankX = , check.conv.grad = ).
    nested <- field %in% c("checkControl", "checkConv")
    settings <- if (nested) value[[field]] else value[field]
    defaults <- if (nested) default[[field]] else default[field]
    for (nm in names(settings)) {
      if (!identical(settings[[nm]], if (nm %in% names(defaults)) defaults[[nm]])) {
        args[nm] <- list(settings[[nm]])
      }
    }
  }
  written <- as.call(c(list(if (glmm) quote(lme4::glmerControl) else quote(lme4::lmerControl)),
                       args))
  if (identical(tryCatch(eval(written, baseenv()), error = function(e) NULL), value)) {
    written
  } else {
    control
  }
}

# ---- a fit that lme4's convergence checks flag ------------------------------------------

# The value of `expr`, a fit, with the warnings and messages it raised held back, in the order
# raised: a value / conditions pair as maihda_eval_holding_conditions() returns. When the fit
# stops with an error, what it had raised until then is signalled before the error passes;
# lme4's error about covariates on very different scales (check.scaleX = "stop") passes
# without the advice its warning gives too (maihda_drop_autoscale_advice()).
maihda_hold_fit_conditions <- function(expr) {
  held <- list()
  hold <- function(restart) {
    function(cnd) {
      held[[length(held) + 1L]] <<- cnd
      invokeRestart(restart)
    }
  }
  value <- withCallingHandlers(
    expr,
    warning = hold("muffleWarning"),
    message = hold("muffleMessage"),
    error = function(e) {
      maihda_signal_conditions(held)
      text <- conditionMessage(e)
      kept <- maihda_drop_autoscale_advice(text)
      if (!identical(kept, text)) {
        stop(kept, call. = FALSE)
      }
    })
  list(value = value, conditions = held)
}

# The control of the refit of an lmer fit that lme4's convergence checks flag
# (maihda_lme4_flagged_refit()), as written into that refit's call. lmer's default optimiser
# (lme4::nloptwrap(), NLopt's BOBYQA) stops on nloptr's default xtol_rel of 1e-4, which sets
# its last trust-region radius, or on lme4's own ftol_abs of 1e-8 (10 and 3 of 13 flagged
# linear growth fits without a stratum slope on 576 rows; a smaller xtol_abs changed none of
# 73 fits), and so 1e-8 to 1e-4 above the optimum, while lme4's gradient check, 0.002 on a
# scaled gradient, asks for about 2e-6 or less. With xtol_rel at 1e-5 and ftol_abs at 1e-10 a
# refit from the estimates ended 1e-10 to 6e-10 above the optimum (medians of four designs),
# in about half the fit's evaluations.
.maihda_flagged_refit_control <- quote(
  lme4::lmerControl(optCtrl = list(xtol_rel = 1e-5, ftol_abs = 1e-10)))

# The refit of the lme4 fit `model`, which `fit_call` (evaluated in `fit_env`) made and lme4's
# convergence checks flag: a value / conditions pair, or NULL when there is none to offer. An
# lmer fit is fitted again from its variance parameters, with the stop of
# `.maihda_flagged_refit_control` when the call gives lmer() no control, under any spelling
# lmer() binds to `control`, and with the call's own otherwise; NULL when the refit ends more
# than `tol` above the fit in its criterion. A glmer fit is fitted again from its estimates by
# glmer's second stage with the call's own control (maihda_glmer_finish()). A glmer.nb fit is
# not refitted: its dispersion would be searched again.
maihda_lme4_flagged_refit <- function(model, fit_call, fit_env, tol = 1e-4) {
  if (identical(fit_call[[1L]], quote(lme4::lmer))) {
    refit_call <- fit_call
    refit_call$start <- unname(lme4::getME(model, "theta"))
    bound <- tryCatch(names(as.list(match.call(lme4::lmer, fit_call))),
                      error = function(e) names(fit_call))
    if (!"control" %in% bound) {
      refit_call$control <- .maihda_flagged_refit_control
    }
    refit <- maihda_eval_holding_conditions(refit_call, fit_env)
    rise <- maihda_lmer_criterion(refit$value) - maihda_lmer_criterion(model)
    if (isTRUE(rise <= tol)) refit else NULL
  } else if (identical(fit_call[[1L]], quote(lme4::glmer))) {
    maihda_glmer_finish(list(value = model, conditions = list()), fit_call, fit_env, tol,
                        again = TRUE)
  } else {
    NULL
  }
}

# The fit fit_maihda() returns for `fitted`, the value / conditions pair of an lme4 fit made
# by `fit_call` in `fit_env`: `fitted` itself unless lme4's convergence checks flag it
# (maihda_lme4_check_flagged()) and lme4 checks and accepts its refit
# (maihda_lme4_flagged_refit(), maihda_lme4_check_accepted()); then that refit, with what it
# raised. A refit that fails, that lme4 flags too, that it did not check (a singular one) or
# whose optimiser reports a failure leaves `fitted` as it is, with lme4's warning, and leaves
# `fit_env` as it found it: the refit of a glmer fit binds its control there under a name the
# fit's own call may carry already (`.maihda_arg_finish_control`, maihda_glmer_finish()).
#
# lme4 flags fits that lie at their optimum for every purpose: its gradient tolerance lies
# inside the range in which its optimisers stop. Linear growth fits without a stratum slope,
# which are fitted once, were flagged in 13 of 600 on 576 rows, in 28 of 300 numerically
# equivalent copies of the bundled panel maihda_long_data, in 23 of 200 on 3,000 rows and in 7
# of 60 on 8,000, each 1.9e-6 to 2.0e-5 above the REML optimum (an SD within 1% of the
# optimum's, or within 0.008 residual SDs of a variance of zero there; the baseline VPC within
# 2.3e-4), and the refit was accepted for 70 of those 71 and for all 12 flagged fits of the
# logistic model with the strata's main effects on the bundled maihda_health_data (5e-6 to
# 1.2e-4 above the maximum). Quadratic growth fits without a stratum slope, whose candidates
# lme4 often flags from every start, were returned flagged by their fitter in 40 of 120 and 41
# of 90 when it chose by maihda_pick_accepted() alone; the refit was accepted for 22 and 27 of
# them and ended singular, where the optimum is singular, for 14 and 10. lme4's checks also
# fire at the optimum itself where a covariate is far from zero or in large units (19 of 22
# flagged fits with a random slope on an age in years); there no refit is accepted, and the
# record's own measure decides (maihda_lme4_conditions_passed_on()).
maihda_lme4_accepted_refit <- function(fitted, fit_call, fit_env, tol = 1e-4) {
  if (!maihda_lme4_check_flagged(fitted$value)) {
    return(fitted)
  }
  bound <- ".maihda_arg_finish_control"
  had <- exists(bound, envir = fit_env, inherits = FALSE)
  before <- if (had) get(bound, envir = fit_env, inherits = FALSE)
  refit <- tryCatch(maihda_lme4_flagged_refit(fitted$value, fit_call, fit_env, tol),
                    error = function(e) NULL)
  if (is.null(refit) || !maihda_lme4_check_accepted(refit$value)) {
    if (had) {
      assign(bound, before, envir = fit_env)
    } else if (exists(bound, envir = fit_env, inherits = FALSE)) {
      rm(list = bound, envir = fit_env)
    }
    return(fitted)
  }
  refit
}

# `conditions`, the warnings and messages an lme4 fit raised, as fit_maihda() passes them on
# once the fit's record `diagnostics` (maihda_fit_diagnostics()) is made: without the
# warnings of lme4's convergence checks when the record calls the fit converged and holds
# lme4's messages in `lme4_overruled`, where print() and summary() report them. lme4 words
# such a warning as the messages it leaves in the fit (model@optinfo$conv$lme4$messages): its
# gradient check raises a warning for each of its messages, and its Hessian check, which a
# glmer fit gets for its fixed effects and again for all its parameters, one warning for all
# the messages of a pass, joined by ";" (a very large eigenvalue and a large eigenvalue ratio
# come as one). The warnings dropped are therefore those whose text is one of the overruled
# messages or several that follow each other, joined so, each time it was raised: glmer.nb()
# raises the same text for fits it makes on its way to the one it returns. A fit the record
# does not call converged keeps every warning, and so does one whose optimiser reported a
# failure, which the record never overrules. lme4's message about a singular fit is left out
# where the record overrules it for a glmer fit with a dispersion (`lme4_singular_units`): print()
# reports it. It is left out too where the fit raised it on the outcome divided by its mean
# (`scaled`, maihda_fit_outcome_unit()) and the record does not call the returned fit singular.
maihda_lme4_conditions_passed_on <- function(conditions, diagnostics, scaled = FALSE) {
  if ((isTRUE(diagnostics$lme4_singular) && !is.null(diagnostics$lme4_singular_units)) ||
      (scaled && isFALSE(diagnostics$singular))) {
    conditions <- Filter(function(cnd) {
      !grepl("boundary (singular)", conditionMessage(cnd), fixed = TRUE)
    }, conditions)
  }
  overruled <- trimws(as.character(unlist(diagnostics$lme4_overruled)))
  if (!length(conditions) || !isTRUE(diagnostics$converged) || !length(overruled)) {
    return(conditions)
  }
  n <- length(overruled)
  texts <- unlist(lapply(seq_len(n), function(i) {
    vapply(i:n, function(j) paste(overruled[i:j], collapse = ";"), character(1))
  }))
  Filter(function(cnd) {
    !(inherits(cnd, "warning") && trimws(conditionMessage(cnd)) %in% texts)
  }, conditions)
}

# Resolve the intersectional-strata shorthand in a MAIHDA formula. Automatic
# strata creation is only safe for the documented shorthand: one intercept-only
# non-stratum grouping term such as (1 | gender:race); more complex
# random-effect structures must be specified explicitly after calling
# make_strata(). When the shorthand is present, make_strata() builds the strata,
# `data` gains the stratum column (plus the strata_* attributes), and the
# formula's grouping term is rewritten to (1 | stratum); a formula that already
# groups on `stratum` passes through, picking up any strata_* attributes that
# make_strata() attached to `data`. Shared by fit_maihda() and
# maihda_describe() so the pre-model description and the fit build their strata
# from the same machinery -- identical IDs, labels, counts, and validation.
# TRUE when a random-effect term's left-hand side carries a random INTERCEPT --
# whether written explicitly (`1`, `1 + x`, `0 + 1`) or implicitly (`x`, which lme4
# expands to `1 + x`). This is TRUE for any term that CONTAINS an intercept (not only a
# bare intercept), so it catches a compound intercept-plus-slope term. maihda_resolve_strata_formula()
# uses it to reject more than one intercept-bearing term on 'stratum': (1 | stratum) +
# (1 + x | stratum), and (1 | stratum) + (x | stratum), each put two intercepts on the
# same grouping factor, which lme4 splits arbitrarily across 'stratum' and 'stratum.1'
# (non-identifiable). A slope-only second term (0 + x | stratum) carries no intercept and
# stays identifiable. Reads the formula's intercept attribute -- exactly how lme4 itself
# decides whether a term has a random intercept -- so it needs no data and cannot disagree
# with the fitted structure. Returns FALSE on any parse error (conservative: no over-reject).
maihda_re_lhs_has_intercept <- function(lhs) {
  fm <- tryCatch(stats::as.formula(paste("~", paste(deparse(lhs), collapse = " "))),
                 error = function(e) NULL)
  if (is.null(fm)) return(FALSE)
  int <- tryCatch(attr(stats::terms(fm), "intercept"), error = function(e) 0L)
  isTRUE(int == 1L)
}

# TRUE when a random-effect term's design matrix -- built on the analytic `data` the
# way lme4 builds it, model.matrix(~ lhs, data) -- carries the all-ones (intercept)
# vector in its COLUMN SPACE. This catches an intercept that maihda_re_lhs_has_intercept()
# (which reads only the formula intercept attribute) misses because it is realized
# NUMERICALLY rather than written as `1`: a constant slope column such as (0 + one |
# stratum) with one == 1, or a full dummy encoding (0 + f | stratum) whose columns sum
# to the intercept. Two stratum terms that each span the intercept put two intercepts on
# the same grouping factor, which lme4 fits as separate 'stratum'/'stratum.1' variance
# components and splits the between-stratum variance arbitrarily across -- the same
# non-identifiable defect the attribute test guards against for explicit duplicates.
# Membership is tested by QR rank: the all-ones vector is in colspace(Z) exactly when
# rank([Z, 1]) == rank(Z). Falls back to the attribute test when the design cannot be
# built or ranked (an absent/all-NA column, a parse error): conservative -- it never
# silently drops the guard, and never over-rejects on an un-buildable term.
maihda_re_lhs_spans_intercept <- function(lhs, data) {
  fm <- tryCatch(stats::as.formula(paste("~", paste(deparse(lhs), collapse = " "))),
                 error = function(e) NULL)
  if (!is.null(fm) && is.data.frame(data) && nrow(data) > 0L) {
    z <- tryCatch(
      stats::model.matrix(fm, stats::model.frame(fm, data = data,
                                                 na.action = stats::na.omit)),
      error = function(e) NULL)
    if (!is.null(z) && nrow(z) > 0L && ncol(z) > 0L) {
      r_z <- tryCatch(qr(z)$rank, error = function(e) NA_integer_)
      r_aug <- tryCatch(qr(cbind(z, 1))$rank, error = function(e) NA_integer_)
      if (!is.na(r_z) && !is.na(r_aug)) {
        return(isTRUE(r_aug == r_z))
      }
    }
  }
  maihda_re_lhs_has_intercept(lhs)
}

maihda_resolve_strata_formula <- function(formula, data, autobin = TRUE,
                                          bin_rows = NULL) {
  re_terms <- reformulas::findbars(formula)
  strata_info <- attr(data, "strata_info")
  strata_vars <- attr(data, "strata_vars")
  if (is.null(strata_vars) || length(strata_vars) == 0) {
    strata_vars <- maihda_infer_strata_vars(strata_info)
  }
  strata_sep <- attr(data, "strata_sep")
  strata_autobin_info <- attr(data, "strata_autobin_info")

  if (length(re_terms) > 0) {
    grouping_vars_by_term <- lapply(re_terms, function(x) all.vars(x[[3]]))
    is_stratum_term <- vapply(grouping_vars_by_term, function(vars) {
      identical(vars, "stratum")
    }, logical(1))
    has_stratum_group <- any(is_stratum_term)

    # Reject more than one random-effect term that puts an INTERCEPT on 'stratum'.
    # lme4 fits `... + (1 | stratum) + (1 | stratum)` -- and equally the compound
    # `(1 | stratum) + (1 + x | stratum)`, or `(1 | stratum) + (x | stratum)` whose
    # second intercept is implicit -- as two SEPARATE stratum variance components
    # ("stratum" and "stratum.1") and splits the between-stratum variance arbitrarily
    # between them. That partition is non-identifiable and makes the VPC and PCV
    # ill-defined: the summary counts only the first component as between-stratum
    # variance and misclassifies the rest as "other random effects". Test each stratum
    # term for an intercept by whether its random-effect design matrix -- built on the
    # ANALYTIC rows lme4 fits (bin_rows) -- spans the intercept vector
    # (maihda_re_lhs_spans_intercept), not merely by its formula intercept attribute.
    # That catches every spelling -- 1, 0 + 1, 1 + x, and a bare slope x with its implicit
    # intercept -- AND an intercept realized NUMERICALLY: a constant slope column such as
    # (0 + one | stratum) with one == 1, or a full dummy encoding whose columns sum to 1,
    # both of which the attribute test reports as "no intercept" yet lme4 fits as a second
    # stratum intercept variance. A single compound (1 + x | stratum) term (one correlated
    # intercept+slope) and an uncorrelated pair (1 | stratum) + (0 + x | stratum) (second
    # term a genuinely varying slope, no intercept in its column space) are both
    # identifiable and are left to the downstream intercept-only validation / the fit.
    if (sum(is_stratum_term) > 1) {
      # The analytic sample (subset / missing / weight-NA rows dropped) -- a column can be
      # constant there yet vary in the raw data, so the intercept-span test must see the
      # rows the fit uses. bin_rows is that keep mask (NULL when no filtering applies).
      analytic_data <- if (!is.null(bin_rows) && is.logical(bin_rows) &&
                           length(bin_rows) == nrow(data)) {
        data[bin_rows, , drop = FALSE]
      } else {
        data
      }
      has_intercept <- vapply(re_terms[is_stratum_term], function(term) {
        maihda_re_lhs_spans_intercept(term[[2]], analytic_data)
      }, logical(1))
      if (sum(has_intercept) > 1) {
        stop("The model formula includes ", sum(has_intercept), " random-effect terms ",
             "that each put an intercept on 'stratum' (e.g. (1 | stratum) and ",
             "(1 + x | stratum), or (x | stratum) whose intercept is implicit; ",
             "(0 + 1 | stratum) also builds an intercept column). Duplicate stratum ",
             "intercepts are non-identifiable: lme4 splits the between-stratum variance ",
             "arbitrarily across them (fitted as 'stratum' and 'stratum.1'), so the VPC ",
             "and PCV are not well defined. Use a single stratum intercept -- combine ",
             "them into one (1 + x | stratum) term, or make the extra term slope-only, ",
             "(0 + x | stratum).", call. = FALSE)
      }
    }

    if (!has_stratum_group) {
      if (length(re_terms) != 1) {
        stop("Automatic strata creation only supports a single intercept-only random effect, ",
             "for example (1 | gender:race). For more complex random-effects structures, ",
             "call make_strata() first and include (1 | stratum) explicitly.",
             call. = FALSE)
      }

      random_lhs <- paste(deparse(re_terms[[1]][[2]]), collapse = " ")
      if (random_lhs != "1") {
        stop("Automatic strata creation only supports intercept-only random effects, ",
             "for example (1 | gender:race).",
             call. = FALSE)
      }

      if (!maihda_is_colon_interaction(re_terms[[1]][[3]])) {
        stop("Automatic strata creation supports a single variable or a colon ",
             "interaction such as (1 | gender:race). For other grouping expressions ",
             "(e.g. interaction(), paste(), cut()), call make_strata() first and use ",
             "(1 | stratum).", call. = FALSE)
      }

      strata_vars <- grouping_vars_by_term[[1]]
      missing_grouping_vars <- setdiff(strata_vars, names(data))
      if (length(missing_grouping_vars) > 0) {
        stop("Grouping variables not found in data: ",
             paste(missing_grouping_vars, collapse = ", "), call. = FALSE)
      }
      if ("stratum" %in% names(data)) {
        stop("Automatic strata creation would overwrite an existing 'stratum' column. ",
             "Use the existing (1 | stratum) model or rename/remove that column first.",
             call. = FALSE)
      }

      strata_result <- make_strata(data, vars = strata_vars, autobin = autobin,
                                   bin_rows = bin_rows)
      data$stratum <- strata_result$data$stratum
      strata_info <- strata_result$strata_info
      strata_sep <- strata_result$sep
      strata_autobin_info <- strata_result$autobin_info
      attr(data, "strata_info") <- strata_info
      attr(data, "strata_vars") <- strata_vars
      attr(data, "strata_sep") <- strata_sep
      attr(data, "strata_autobin_info") <- strata_autobin_info

      fixed_formula <- maihda_nobars(formula)
      formula <- stats::update(fixed_formula, . ~ . + (1 | stratum))
    }
  }

  list(formula = formula, data = data, strata_info = strata_info,
       strata_vars = strata_vars, strata_sep = strata_sep,
       autobin_info = strata_autobin_info)
}

# Append the contextual cross-classified random intercept(s) to a formula whose
# stratum grouping is already resolved, validating the roles first: the formula
# must carry a stratum random effect, and a context variable may not double as a
# stratum dimension or as a fixed-effect term (either would absorb the variance
# the contextual partition is meant to estimate). Idempotent: a context that is
# already a random-effect grouping (e.g. a maihda() refit of a derived formula
# that carries the context term) is validated but not appended again. Shared by
# fit_maihda() and maihda_describe().
maihda_apply_context_formula <- function(formula, context, strata_vars) {
  re_terms_now <- reformulas::findbars(formula)
  grouping_vars_now <- unique(unlist(
    lapply(re_terms_now, function(x) all.vars(x[[3]])), use.names = FALSE))
  if (!"stratum" %in% grouping_vars_now) {
    stop("'context' adds a crossed contextual random effect alongside the ",
         "intersectional stratum effect, but the formula has no stratum random ",
         "effect. Use the shorthand (1 | var1:var2) or include (1 | stratum).",
         call. = FALSE)
  }
  clash_dims <- intersect(context, strata_vars)
  if (length(clash_dims) > 0) {
    stop("Context variable(s) ", paste(clash_dims, collapse = ", "),
         " also define the intersectional strata. A variable cannot be both a ",
         "stratum dimension and a higher-level context; remove it from one of ",
         "the two roles.", call. = FALSE)
  }
  clash_fixed <- intersect(context, all.vars(maihda_nobars(formula)[[3]]))
  if (length(clash_fixed) > 0) {
    stop("Context variable(s) ", paste(clash_fixed, collapse = ", "),
         " already appear in the fixed part of the formula, which would absorb ",
         "the context variance the contextual partition is meant to estimate. ",
         "Supply the context only via 'context', or only as a fixed effect, ",
         "not both.", call. = FALSE)
  }
  context_to_add <- setdiff(context, grouping_vars_now)
  if (length(context_to_add) > 0) {
    re_add <- paste(
      sprintf("(1 | %s)",
              vapply(context_to_add, maihda_quote_name, character(1))),
      collapse = " + ")
    formula <- stats::update(formula,
                             stats::as.formula(paste(". ~ . +", re_add)))
  }
  formula
}

# `engine` without a name, a class or any other attribute, for the functions a user gives one. A
# string taken from a vector of settings, as settings["engine"], has a name. identical(), with
# which the checks of the engine compare it, then takes it for another engine, while `==`, with
# which the engine is picked, does not: the model would be fitted and no check applied. Not by
# as.character(), whose method for some classes, glue's for one, keeps the name. Anything but
# text comes back as it is, for the check that refuses it.
maihda_plain_engine <- function(engine) {
  if (is.character(engine)) {
    attributes(engine) <- NULL
  }
  engine
}

# Resolve a user family specification (name string, family/constructor function,
# or family-like list) to the family object the engines and summaries consume.
# "negbinomial" (the brms spelling) resolves to a plain marker list rather than
# a stats family object: there is no theta-free negative-binomial family
# constructor in stats -- lme4 estimates theta itself via glmer.nb() and brms
# via its 'shape' parameter, so no theta is needed (or wanted) here. Shared by
# fit_maihda() and maihda_describe().
maihda_resolve_family_spec <- function(family) {
  if (is.character(family)) {
    family <- switch(family,
                     gaussian = gaussian(),
                     binomial = binomial(),
                     poisson = poisson(),
                     negbinomial = list(family = "negbinomial", link = "log"),
                     ordinal = ,
                     cumulative = maihda_cumulative("logit"),
                     stop("Unsupported family: ", family))
  } else if (is.function(family)) {
    family <- family()
  }

  if (!is.list(family) || is.null(family$family) || is.null(family$link)) {
    stop("'family' must be a family name, family object, or family function.",
         call. = FALSE)
  }
  family
}

# The links a resolved family is refused with on every engine. A cumulative model takes
# logit and probit, for which its latent-scale VPC is defined: maihda_cumulative() and
# brms::cumulative() objects as well as the "ordinal" / "cumulative" strings. A
# negative-binomial one, in any accepted form, takes log, the link its latent-scale level-1
# variance log1p(1 / mu + 1 / theta) is derived for.
maihda_check_family_link <- function(family) {
  if (maihda_family_is_ordinal(family)) {
    maihda_ordinal_check_family(family)
  }
  if (identical(maihda_normalize_family_name(family$family), "negbinomial") &&
      !identical(family$link, "log")) {
    stop("The negative-binomial family is only supported with the log link ",
         "(the latent-scale level-1 variance behind the VPC/ICC is defined for ",
         "it); this model uses link = '", family$link, "'.", call. = FALSE)
  }
  invisible(TRUE)
}

#' Print method for maihda_model
#'
#' @param x A maihda_model object
#' @param ... Additional arguments
#' @return No return value, called for side effects.
#' @export
print.maihda_model <- function(x, ...) {
  cat(maihda_palette()$bold("MAIHDA Model"), "\n", sep = "")
  cat("============\n\n")
  cat("Engine:", x$engine, "\n")
  cat("Family:", x$family$family, "\n")
  cat("Formula:", deparse(x$formula), "\n")
  if (!is.null(x$context_vars)) {
    cat("Context:", paste(x$context_vars, collapse = ", "),
        "(crossed contextual random intercept)\n")
  }
  if (!is.null(x$longitudinal_info)) {
    lng <- x$longitudinal_info
    ct <- maihda_lng_time_center(lng)
    sc <- maihda_lng_time_scale(lng)
    internal <- if (sc != 1) {
      sprintf(" (growth terms on internal time %s / %s; the underlying model is in those units)",
              if (ct != 0) sprintf("(%s - %g)", lng$time, ct) else lng$time,
              format(sc, scientific = FALSE))
    } else if (ct != 0) {
      sprintf(" (growth terms internally centered at %g)", ct)
    } else {
      ""
    }
    cat(sprintf("Longitudinal: id = %s, time = %s%s, degree = %d (3-level growth)\n",
                lng$id, lng$time, internal, lng$time_degree))
  }
  if (!is.null(x$sampling_weights)) {
    cat("Sampling weights:", x$sampling_weights,
        if (identical(x$engine, "wemix")) {
          "(design-weighted pseudo-maximum-likelihood)"
        } else {
          "(likelihood weights; pseudo-posterior)"
        }, "\n")
  }
  cat("\n")
  maihda_print_fit_diagnostics(x$diagnostics, cc_info = x$cc_info)
  maihda_print_interactions_line(x$interactions)
  cat("Underlying model:\n")
  if (inherits(x$model, "merMod")) {
    # lme4 prints its warning about covariates on very different scales with the fit.
    shown <- paste(utils::capture.output(print(x$model, ...)), collapse = "\n")
    cat(maihda_drop_autoscale_advice(shown), "\n", sep = "")
  } else {
    print(x$model, ...)
  }
  invisible(x)
}
