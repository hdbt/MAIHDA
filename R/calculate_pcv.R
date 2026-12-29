#' Calculate Proportional Change in Between-Stratum Variance (PCV)
#'
#' Calculates the proportional change in between-stratum variance (PCV) between
#' two MAIHDA models. The PCV measures how much the between-stratum variance
#' changes when moving from one model to another, and is calculated as:
#' PCV = (Var_model1 - Var_model2) / Var_model1.
#'
#' @param model1 A maihda_model object from \code{fit_maihda()}. This is the
#'   reference model (typically a simpler or baseline model).
#' @param model2 A maihda_model object from \code{fit_maihda()}. This is the
#'   comparison model (typically a more complex model with additional predictors).
#' @param bootstrap Logical indicating whether to compute bootstrap confidence
#'   intervals for the PCV. Default is FALSE. \strong{lme4 engine only}: the
#'   parametric bootstrap relies on lme4's \code{simulate()}/\code{refit()}, so
#'   for the brms, wemix, and ordinal engines the PCV is reported as a point
#'   estimate and \code{bootstrap = TRUE} is an error (see Details).
#' @param n_boot Number of bootstrap samples if bootstrap = TRUE. Default is 1000.
#'   A value below about 200 warns that the interval's tail endpoints are unstable
#'   (the hard minimum is 10). The refits can run in parallel; see
#'   \code{\link{maihda_parallel}}.
#' @param conf_level Confidence level for bootstrap intervals. Default is 0.95.
#' @param estimation Which between-stratum variances are compared: \code{"fitted"}
#'   (default), \code{"ML"} or \code{"REML"}. \code{"fitted"} uses each model's own
#'   estimate (REML for a Gaussian \code{lmer} fit, maximum likelihood for a
#'   \code{glmer} fit). \code{"ML"} refits REML \code{lmer} fits by maximum likelihood
#'   first, which overstates the PCV when strata are few. \code{"REML"} compares
#'   REML-type variances for binomial and Poisson \code{glmer} fits, whose
#'   maximum-likelihood PCV is overstated in the same way. See Details.
#'
#' @return A list containing:
#'   \item{pcv}{The estimated proportional change in variance}
#'   \item{pvc}{Deprecated duplicate of \code{pcv}; reading it warns, and it will be
#'     removed in a future release}
#'   \item{var_model1}{Between-stratum variance from model1}
#'   \item{var_model2}{Between-stratum variance from model2}
#'   \item{estimation}{The variance-estimation basis requested (\code{"fitted"},
#'     \code{"ML"} or \code{"REML"})}
#'   \item{estimation_used}{The basis actually used: \code{"fitted"}, \code{"ML"},
#'     \code{"mixed"}, \code{"REML"} or \code{"posterior"}. \code{"mixed"} arises under
#'     \code{estimation = "ML"} when a model keeps its REML fit -- its between-stratum
#'     variance is on the boundary so the ML refit is skipped, or \code{\link[lme4]{refitML}}
#'     failed -- so the comparison is partly REML rather than the pure ML one
#'     requested. \code{"REML"} is reported when the REML-type variances of a
#'     \code{glmer} fit were compared; \code{estimation = "REML"} on REML \code{lmer}
#'     fits uses them as fitted and reports \code{"fitted"}. \code{"posterior"} is
#'     reported for a \code{brms} comparison (a Bayesian posterior, on which
#'     \code{"ML"} and \code{"REML"} are no-ops). \code{print()} states the basis}
#'   \item{ml_variances}{Logical; \code{TRUE} when the compared variances are
#'     maximum-likelihood estimates (a \code{glmer}, wemix or ordinal fit, or an
#'     \code{lmer} fit made or refitted by maximum likelihood). \code{print()} notes it
#'     under the default \code{estimation}}
#'   \item{reml_available}{Logical; \code{TRUE} when \code{estimation = "REML"} would
#'     compare REML-type variances for these two models (binomial or Poisson
#'     \code{glmer} fits it accepts)}
#'   \item{dispersion_fixed}{Present, and \code{TRUE}, when \pkg{lme4} estimated a compared
#'     variance with the model's dispersion held at 1, so that the PCV can be far off (see
#'     Details). The function warns, and \code{print()} repeats the warning in place of its
#'     note on \code{ml_variances}}
#'   \item{pcv_fitted, var_model1_fitted, var_model2_fitted}{Present when
#'     \code{estimation_used} is \code{"REML"}: the PCV and the two variances as fitted
#'     by maximum likelihood, the values \code{estimation = "fitted"} returns}
#'   \item{adjusted_at_boundary}{Logical; \code{TRUE} when model2's between-stratum
#'     variance is on the singularity boundary, so the PCV is pinned near 1 (100\%) and
#'     its interval/SE are unreliable -- consistent with genuinely additive strata as
#'     well as a degenerate fit (\code{print()} states this)}
#'   \item{ml_refit_failed}{Logical; \code{TRUE} when \code{estimation = "ML"} was
#'     requested but \code{\link[lme4]{refitML}} failed for a model, so its REML fit was
#'     used instead (the comparison is then not on a pure ML basis)}
#'   \item{ci_lower}{Lower bound of confidence interval (if bootstrap = TRUE)}
#'   \item{ci_upper}{Upper bound of confidence interval (if bootstrap = TRUE)}
#'   \item{bootstrap}{Logical indicating if bootstrap was used}
#'   \item{n_boot_nonconverged}{Number of contributing bootstrap draws whose refit
#'     optimiser did not converge (\code{optinfo$conv$opt != 0}); these are retained
#'     in the interval and counted, so \code{n_boot_ok} does not imply convergence}
#'   \item{interval_reliable}{Logical (bootstrap only); \code{FALSE} when more than
#'     half the contributing draws did not converge, in which case the interval is
#'     still returned but flagged unreliable (see Details)}
#'
#' @details
#' The PCV is the proportional change in between-stratum variance when moving from
#' model1 to model2: a positive value means model2 has lower between-stratum
#' variance, a negative value means higher. It is the share of model1's
#' between-stratum variance \emph{explained} by model2 only in the canonical nested
#' case, where model2 adds fixed-effect predictors to model1 on the same outcome,
#' analytic sample and strata. The function does not require nesting, so for
#' non-nested models the PCV is simply a model-dependent difference in variance,
#' not an explained proportion.
#'
#' \strong{REML vs ML (the \code{estimation} argument).} \code{estimation} sets which
#' between-stratum variances are compared:
#' \describe{
#'   \item{\code{"fitted"} (default)}{each model's own estimate -- the REML estimate
#'     for a Gaussian \code{lmer} fit, the variance
#'     \code{\link{summary.maihda_model}} reports.}
#'   \item{\code{"ML"}}{REML \code{lmer} fits are refitted by maximum likelihood
#'     (\code{\link[lme4]{refitML}}) first, and the bootstrap interval is computed on
#'     the same basis. Use it to match an analysis fitted by maximum likelihood.}
#'   \item{\code{"REML"}}{REML-type variances. REML \code{lmer} fits are used as
#'     fitted. For a binomial or Poisson \code{glmer} fit whose only random effect is
#'     the stratum intercept, the between-stratum variance is re-estimated with the
#'     fixed effects integrated out, as REML does for a Gaussian model (see below).}
#' }
#' The PCV is a ratio of two variance estimates and uses no likelihood value, so it
#' does not need maximum-likelihood fits (likelihood-ratio tests and information
#' criteria do; see \code{\link{maihda_ic}}). REML estimates each model's
#' between-stratum variance with little bias. Maximum likelihood makes no allowance for
#' the degrees of freedom spent on the fixed effects, so it underestimates that
#' variance, and by more in the adjusted model than in the null model: the PCV is
#' \emph{overstated}, most of all with few strata. In a balanced design whose fixed
#' effects are constant within strata, ML multiplies REML's estimate of the variance of
#' the stratum means, \eqn{\sigma^2_u + \sigma^2_e / n}, by \eqn{(J - p) / J} (\eqn{J}
#' strata, \eqn{p} fixed-effect coefficients, neither estimate at zero): 23/24 for the
#' null model of a 2 x 3 x 4 design but 17/24 for the adjusted one. The bootstrap
#' interval inherits the bias, because it simulates from and refits on the same basis.
#'
#' \code{"fitted"} and \code{"ML"} differ for Gaussian \code{lmer} fits only.
#' \code{glmer} and the wemix and ordinal engines estimate variances by maximum
#' likelihood, so under either setting their PCV is overstated in the same way: most
#' with few strata, and more when strata are small or uneven in size, because the
#' shortfall applies to the between-stratum variance plus the sampling variance of a
#' stratum's own estimate. \code{print()} notes when the compared variances are
#' maximum-likelihood estimates.
#'
#' \code{estimation = "REML"} corrects that shortfall for binomial and Poisson
#' \code{glmer} fits. Each variance minimises the Laplace-approximated deviance
#' evaluated at the joint mode of the fixed and random effects (lme4's
#' \code{nAGQ = 0} deviance) plus the log-determinant of the fixed-effect information,
#' which integrates the fixed effects out; for the logit and log links this is the
#' criterion \code{glmmTMB(REML = TRUE)} minimises. The models are not refitted, and
#' the as-fitted values are returned alongside (\code{pcv_fitted},
#' \code{var_model1_fitted}, \code{var_model2_fitted}).
#'
#' Use it when strata are few but each holds enough observations for its own estimate
#' to be precise: the PCV then has little bias, though with very few strata it stays
#' imprecise. When the strata are small as well, neither basis is dependable. A
#' variance estimate cannot fall below zero, so with that much noise the REML-type
#' estimate averages too high, most in the adjusted model: the PCV then varies widely
#' from sample to sample and can come out far too low, even negative, where the
#' maximum-likelihood PCV stays too high.
#'
#' \code{estimation = "REML"} is an error for the wemix and ordinal engines, for other
#' \code{glmer} families, for a fit with a further random effect such as a
#' \code{context}, for an \code{lmer} fit made by maximum likelihood, and with
#' \code{bootstrap = TRUE} on a \code{glmer} fit.
#'
#' A \code{brms} fit is a Bayesian posterior: \code{"ML"} and \code{"REML"} perform no
#' refit and \code{estimation_used} is \code{"posterior"}. Single-model VPC/ICC
#' summaries always use the model as fitted.
#'
#' \strong{Latent-scale families and rescaling.} For families whose level-1
#' variance is a fixed latent-scale constant -- binomial/Bernoulli
#' (\eqn{\pi^2/3} logit, 1 probit) and the cumulative (ordinal) model -- the
#' linear predictor is identified only up to scale. Adding predictors that
#' explain \emph{within-stratum} (individual-level) variation cannot shrink that
#' fixed level-1 variance; the latent scale stretches instead, inflating the
#' coefficients and the between-stratum variance alike (Bauer 2009; Mood 2010).
#' Part of a null-vs-adjusted change in the between-stratum variance is then
#' rescaling rather than genuinely explained variance, so latent-scale PCVs tend
#' to be understated and can turn negative on this account alone. The canonical
#' MAIHDA adjusted model -- which adds the stratum dimensions' main effects,
#' constant \emph{within} each stratum -- is largely unaffected, but the caveat
#' is first-order whenever an added predictor varies within strata (an
#' individual-level covariate, as in the \code{\link{stepwise_pcv}} steps that
#' add one). The count families' level-1 variance is not a fixed constant, but
#' as with any non-identity link the same non-collapsibility logic applies in
#' attenuated form. Gaussian identity-link PCVs are not subject to this.
#'
#' \strong{Families with a dispersion parameter.} A Gamma, an inverse Gaussian or a
#' non-identity Gaussian model has a dispersion (for the Gaussian, the residual variance) to
#' estimate beside the between-stratum variance. An \pkg{lme4} older than 2.1-0 holds the
#' dispersion at 1 while it estimates that variance: the further the dispersion is from 1,
#' the further off the variance and the PCV can be. The function warns about such a fit, and
#' says the same where it stops because model1's variance is zero: refit the models with
#' \pkg{lme4} 2.1-0 or later.
#'
#' When bootstrap = TRUE, the function uses a parametric bootstrap: it simulates
#' new responses from model2 and refits both models to each, as
#' \code{\link[=summary.maihda_model]{summary(bootstrap = TRUE)}} refits one, to obtain
#' confidence intervals for the PCV estimate.
#' For negative-binomial models (\code{glmer.nb}) the refits hold the
#' dispersion parameter theta fixed at its original estimate, so the interval is
#' conditional on the estimated theta.
#'
#' A bootstrap draw whose \emph{null-model} between-stratum variance lands on
#' the zero boundary has no defined PCV (the denominator is zero); such draws
#' are excluded, so the percentile interval is \emph{conditional on estimating
#' a positive null variance}. Whenever any draws hit the boundary the function
#' warns, reports the count as \code{n_boot_boundary} on the result, and
#' \code{print()} repeats the caveat -- a sizeable boundary share signals weak
#' between-stratum variation, and the PCV itself is then fragile.
#'
#' Bootstrap draws whose refit optimiser reports non-convergence are kept in the
#' interval (they still have a defined PCV) and counted in
#' \code{n_boot_nonconverged}, which \code{print()} shows. When more than half the
#' contributing draws did not converge the interval is still returned, but with a
#' warning and \code{interval_reliable = FALSE}; treat it as indicative only and
#' check for singular or failing fits.
#'
#' The bootstrap is available for the \code{lme4} engine only. For the other
#' engines the PCV is a \emph{point estimate}: a brms fit's posterior credible
#' interval (reported by \code{\link{summary.maihda_model}}) covers a single
#' fit's VPC/ICC, not the PCV, which compares two separately fitted models -- no
#' posterior interval for the PCV itself is computed -- and a design-based
#' (wemix) interval would require replicate weights.
#'
#' \strong{brms fits.} For two \code{brms} fits the variances compared are the
#' posterior medians of each model's between-stratum variance, the values the
#' variance-components table of \code{\link{summary.maihda_model}} shows. The
#' posterior of a between-stratum variance is
#' right-skewed when strata are few, and more so in the adjusted model, which spends
#' degrees of freedom on the main effects. The PCV is therefore \emph{understated}
#' with few strata -- the opposite direction to maximum likelihood -- and with very
#' few strata it can be negative where the true value is positive. The understatement
#' shrinks as strata are added.
#'
#' @examples
#' \donttest{
#' # Create strata and fit two models
#' strata_result <- make_strata(maihda_sim_data, c("gender", "race"))
#' model1 <- fit_maihda(health_outcome ~ age + (1 | stratum), data = strata_result$data)
#' model2 <- fit_maihda(health_outcome ~ age + gender + (1 | stratum), data = strata_result$data)
#'
#' # Calculate PCV without bootstrap
#' pcv_result <- calculate_pcv(model1, model2)
#' print(pcv_result$pcv)
#'
#' # Calculate PCV with bootstrap CI
#' # pcv_boot <- calculate_pcv(model1, model2, bootstrap = TRUE, n_boot = 500)
#' # print(pcv_boot)
#' }
#'
#' @seealso \code{\link{stepwise_pcv}} for the sequential (one-variable-at-a-time)
#'   PCV, and \code{\link{maihda}} which computes the canonical null-vs-adjusted
#'   PCV automatically.
#'
#' @references
#' Bauer, D. J. (2009). A note on comparing the estimates of models for
#' cluster-correlated or longitudinal data with binary or ordinal outcomes.
#' \emph{Psychometrika}, 74(1), 97-105.
#'
#' Mood, C. (2010). Logistic regression: why we cannot do what we think we can
#' do, and what we can do about it. \emph{European Sociological Review}, 26(1),
#' 67-82.
#' @export
#' @importFrom lme4 lmer glmer VarCorr
calculate_pcv <- function(model1, model2, bootstrap = FALSE,
                         n_boot = 1000, conf_level = 0.95,
                         estimation = c("fitted", "ML", "REML")) {
  estimation <- match.arg(estimation)
  # Input validation
  if (!inherits(model1, "maihda_model")) {
    stop("'model1' must be a maihda_model object from fit_maihda()")
  }

  if (!inherits(model2, "maihda_model")) {
    stop("'model2' must be a maihda_model object from fit_maihda()")
  }

  if (model1$engine != model2$engine) {
    stop("Both models must use the same engine.")
  }

  if (!is.logical(bootstrap) || length(bootstrap) != 1 || is.na(bootstrap)) {
    stop("'bootstrap' must be TRUE or FALSE.", call. = FALSE)
  }
  if (bootstrap) {
    bootstrap_args <- maihda_validate_bootstrap_args(n_boot, conf_level)
    n_boot <- bootstrap_args$n_boot
    conf_level <- bootstrap_args$conf_level
  }

  validate_pcv_models(model1, model2)

  # REML vs ML basis for the cross-model variance comparison (see Details and the
  # `estimation` argument). "fitted" (default) keeps each lmer fit's own REML
  # between-stratum variance -- matching summary() and avoiding ML's finite-sample
  # downward bias. "ML" refits any REML lmer fit with ML first (and before the
  # parametric bootstrap below, which reuses these fits, so the interval is on the
  # same basis as the point estimate). A no-op for glmer / the brms/wemix/ordinal
  # engines, already on ML.
  model1 <- maihda_pcv_apply_estimation(model1, estimation)
  model2 <- maihda_pcv_apply_estimation(model2, estimation)
  # maihda_pcv_refit_ml() flags (and warns about) a model whose intended ML refit
  # FAILED -- it then keeps the REML fit -- so the result does not read as a clean ML
  # comparison when it is not one.
  ml_refit_failed <- isTRUE(model1$ml_refit_failed) || isTRUE(model2$ml_refit_failed)
  # Under estimation = "ML", a model whose between-stratum variance is on the boundary
  # keeps its REML fit (maihda_pcv_refit_ml() skips the destabilising refit there), so
  # the comparison is then partly REML. Record the basis ACTUALLY used ("mixed") so the
  # result does not claim a pure ML refit when one model stayed REML.
  # A FAILED refitML() (ml_refit_failed) likewise leaves a model on REML, so it is
  # "mixed" too -- not the pure ML the label would otherwise assert. The engine also
  # matters: a brms comparison is a posterior, never an ML-refit (handled downstream).
  ml_refit_skipped <- isTRUE(model1$ml_refit_skipped_boundary) ||
    isTRUE(model2$ml_refit_skipped_boundary)
  estimation_used <- maihda_pcv_estimation_used(
    estimation, ml_refit_skipped || ml_refit_failed, engine = model1$engine)

  # Extract between-stratum variance from both models
  var1 <- maihda_pcv_between_variance(model1)
  var2 <- maihda_pcv_between_variance(model2)

  # Validate variances
  if (is.na(var1) || is.na(var2)) {
    stop("Unable to extract variance components from one or both models")
  }

  # estimation = "REML". A REML lmer pair already holds REML variances and a brms pair
  # is a posterior, so both are compared as fitted; a binomial or Poisson glmer pair
  # has its maximum-likelihood variances replaced by REML-type ones (`restricted`), and
  # everything else is refused by maihda_pcv_reml_check(). This sits after the
  # variances are read so that the refusals made there (a longitudinal or
  # crossed-dimensions fit, a random slope) keep their directed messages.
  restricted <- FALSE
  var1_fitted <- var1
  var2_fitted <- var2
  if (identical(estimation, "REML")) {
    maihda_pcv_reml_check(model1, bootstrap = bootstrap)
    maihda_pcv_reml_check(model2, bootstrap = bootstrap)
    restricted <- maihda_pcv_is_glmer(model1) && maihda_pcv_is_glmer(model2)
    if (restricted) {
      var1 <- maihda_restricted_variance_lme4(model1$model)
      var2 <- maihda_restricted_variance_lme4(model2$model)
      estimation_used <- "REML"
    }
  }

  # Whether lme4 misestimated model1's variance: a zero then says little about the strata.
  dispersion_fixed1 <- maihda_glmer_dispersion_fixed(model1$model)
  if (var1 <= 0) {
    stop("Between-stratum variance in model1 is zero or negative. PCV cannot be calculated. ",
         maihda_pcv_zero_variance_text(
           dispersion_fixed1,
           "This may indicate a singular fit or no between-stratum variation."))
  }
  # A strictly positive but boundary-level variance (an effectively singular
  # fit, e.g. 1e-9 after the ML refit) passes the check above yet makes the
  # ratio explode -- PCVs in the thousands with no warning. Apply the same
  # relative singularity tolerance lme4 uses to flag the stratum term (shared
  # with stepwise_pcv() and pcv_importance()). Under the REML-type basis the test is
  # made on the variance actually compared, not on the fitted one.
  at_boundary <- function(model, variance) {
    if (!restricted) return(maihda_pcv_null_at_boundary(model))
    maihda_variance_at_boundary(variance, stats::sigma(model$model)^2)
  }
  if (at_boundary(model1, var1)) {
    maihda_pcv_degenerate_null_stop("model1", dispersion_fixed1)
  }

  # A singular ADJUSTED fit -- model2's between-stratum variance on the boundary --
  # pins the PCV at ~1 (100%). Crucially this is NOT distinguishable from genuine
  # additivity: an interaction variance that is truly ~0 (no intersectional effect
  # beyond the additive main effects) gives an identical boundary fit, and for MAIHDA
  # that additive result is a common, legitimate finding. So we do NOT warn (a warning
  # would fire on the normal additive case and wrongly imply the 100% is spurious);
  # instead the status is recorded on the result (adjusted_at_boundary) and
  # print.pcv_result() surfaces it with the honest caveat that boundary inference (the
  # CI/SE) is unreliable and that additivity and a degenerate fit cannot be told apart.
  # (This replaced an estimation = "ML"-only warning that left the default basis with no
  # flag at all.) model1 at the boundary is a hard stop above (a zero PCV denominator is
  # undefined); model2 at the boundary still yields a numerically valid ratio. (Despite
  # its name maihda_pcv_null_at_boundary() is a general stratum-boundary test.)
  adjusted_at_boundary <- at_boundary(model2, var2)

  # Calculate PCV
  pcv <- (var1 - var2) / var1

  # Create result object. The deprecated 'pvc' element (reading it warns: see
  # `$.pcv_result`) and the trailing "pvc_result" class duplicate 'pcv'/"pcv_result".
  result <- list(
    pcv = pcv,
    pvc = pcv,
    var_model1 = var1,
    var_model2 = var2,
    estimation = estimation,
    estimation_used = estimation_used,
    adjusted_at_boundary = adjusted_at_boundary,
    ml_refit_failed = ml_refit_failed,
    ml_variances = !restricted && maihda_pcv_ml_variances(model1, model2),
    reml_available = maihda_pcv_reml_available(model1, model2),
    bootstrap = FALSE
  )
  # Under the REML-type basis the maximum-likelihood values stay on the result, so the
  # two bases can be read side by side.
  if (restricted) {
    result$var_model1_fitted <- var1_fitted
    result$var_model2_fitted <- var2_fitted
    result$pcv_fitted <- if (is.finite(var1_fitted) && var1_fitted > 0 &&
                             !maihda_pcv_null_at_boundary(model1)) {
      (var1_fitted - var2_fitted) / var1_fitted
    } else {
      NA_real_
    }
  }
  # Set only where it holds, so the result of any other pair has no such element. The two
  # fits may come from different versions of lme4.
  if (dispersion_fixed1 || maihda_glmer_dispersion_fixed(model2$model)) {
    result$dispersion_fixed <- TRUE
    warning(maihda_pcv_dispersion_text(), call. = FALSE)
  }

  # Bootstrap confidence intervals if requested
  if (bootstrap) {
    pcv_ci <- bootstrap_pcv(model1, model2, n_boot, conf_level)
    result$ci_lower <- pcv_ci[1]
    result$ci_upper <- pcv_ci[2]
    result$bootstrap <- TRUE
    result$conf_level <- conf_level
    result$n_boot_ok <- attr(pcv_ci, "n_ok")
    result$mc_se <- attr(pcv_ci, "mc_se")
    result$n_boot_boundary <- attr(pcv_ci, "n_boundary")
    result$n_boot_nonconverged <- attr(pcv_ci, "n_nonconverged")
    result$interval_reliable <- attr(pcv_ci, "interval_reliable")
  }

  class(result) <- c("pcv_result", "pvc_result")
  return(result)
}

#' Read an element of a PCV result
#'
#' \code{$} and \code{[[} read a \code{\link{calculate_pcv}} result as a list.
#' Reading its deprecated \code{pvc} element, a copy of \code{pcv}, warns; read
#' \code{pcv} instead.
#'
#' @param x A \code{pcv_result} object from \code{\link{calculate_pcv}}.
#' @param name,i The element's name (or, for \code{[[}, its position).
#' @param ... Passed on to the list method.
#' @return The element.
#' @keywords internal
#' @export
`$.pcv_result` <- function(x, name) {
  if (identical(name, "pvc")) maihda_pvc_read_warning()
  NextMethod()
}

#' @rdname cash-.pcv_result
#' @export
`[[.pcv_result` <- function(x, i, ...) {
  if (identical(i, "pvc")) maihda_pvc_read_warning()
  NextMethod()
}

# Classed like .Deprecated()'s warning, so a caller can catch or muffle it by class.
maihda_pvc_read_warning <- function() {
  warning(warningCondition(
    paste0("The 'pvc' element of a calculate_pcv() result is deprecated and will be ",
           "removed; read 'pcv' instead."),
    class = "deprecatedWarning", call = NULL))
}

# Apply the requested variance-estimation basis before a cross-model PCV comparison.
# "fitted" keeps each model's own fit (the REML estimate for a Gaussian lmer fit);
# "ML" refits a REML lmer fit with maximum likelihood via maihda_pcv_refit_ml(). Only
# Gaussian lmer fits are affected -- glmer and the wemix/ordinal engines are already
# maximum-likelihood, and a brms fit is a Bayesian posterior (not ML at all), so
# maihda_pcv_refit_ml() returns them unchanged either way; the reported basis for brms
# is "posterior" (maihda_pcv_estimation_used()), never an ML-refit. "REML" leaves the
# fits alone too: calculate_pcv() computes its REML-type variances from the fits as
# they stand (maihda_restricted_variance_lme4()).
# `estimation` is validated (match.arg) by the exported callers before it reaches here.
maihda_pcv_apply_estimation <- function(model, estimation) {
  if (identical(estimation, "ML")) maihda_pcv_refit_ml(model) else model
}

# Resolve the variance-estimation basis a PCV comparison ACTUALLY used, from the
# requested `estimation`, whether any model's ML refit was left on REML (`mixed` --
# skipped at the boundary OR a failed refitML(); see maihda_pcv_refit_ml()), and the
# `engine`. Under estimation = "ML" a model left on REML makes the comparison "mixed"
# (partly REML), not a pure ML one; "fitted" is never mixed. brms fits are Bayesian
# Stan POSTERIORS, not maximum likelihood -- estimation = "ML" is a no-op there (no
# refit occurs), so the basis is always the as-fitted posterior scale, reported as
# "posterior" and never an "ML-refit". Callers record the result and render it with
# maihda_pcv_basis_label(). estimation = "REML" resolves to "fitted": fits that
# already hold REML variances are compared as fitted, and calculate_pcv() records
# "REML" itself when it compared the REML-type variances of a glmer pair instead.
maihda_pcv_estimation_used <- function(estimation, mixed, engine = NULL) {
  if (identical(engine, "brms")) return("posterior")
  if (identical(estimation, "REML")) return("fitted")
  if (identical(estimation, "ML") && isTRUE(mixed)) "mixed" else estimation
}

# Human-readable variance-basis label shared by every PCV print method
# (calculate_pcv(), stepwise_pcv(), pcv_importance(), compare_maihda_groups()) so the
# wording cannot drift. `basis` is the basis ACTUALLY used
# (maihda_pcv_estimation_used()); an older serialized object may carry only the
# requested "fitted"/"ML", which map to the same text.
maihda_pcv_basis_label <- function(basis) {
  if (is.null(basis)) basis <- "fitted"
  switch(basis,
    ML = "ML-refit (maximum-likelihood variances; see ?calculate_pcv)",
    mixed = paste0("mixed -- ML requested, but a model kept its REML fit (a ",
                   "between-stratum variance at the boundary, or a failed refit), so ",
                   "not a pure ML comparison"),
    posterior = "posterior medians (brms fits, not maximum likelihood)",
    "as fitted (REML for Gaussian lmer, matching summary())"
  )
}

# The basis line of a calculate_pcv() result, or of a series' basis record
# (maihda_pcv_series_basis(), or a pcv_importance() result). Two bases are worded
# here: the REML-type variances of a glmer pair (calculate_pcv() only), and as-fitted
# variances that are maximum-likelihood estimates (glmer, wemix or ordinal fits).
# Everything else is maihda_pcv_basis_label()'s.
maihda_pcv_result_basis_label <- function(x) {
  basis <- x$estimation_used
  if (is.null(basis)) basis <- x$estimation
  if (identical(basis, "REML")) {
    return("REML-type (fixed effects integrated out; see ?calculate_pcv)")
  }
  if (identical(basis, "fitted") && isTRUE(x$ml_variances)) {
    return("as fitted (maximum likelihood)")
  }
  maihda_pcv_basis_label(basis)
}

# The basis record that a stepwise_pcv() table or a compare_maihda_groups()
# comparison keeps in its attributes, in the shape maihda_pcv_result_basis_label()
# and maihda_pcv_show_ml_note() read. NULL when the object records no basis.
maihda_pcv_series_basis <- function(x) {
  estimation <- attr(x, "estimation")
  estimation_used <- attr(x, "estimation_used")
  if (is.null(estimation) && is.null(estimation_used)) return(NULL)
  list(estimation = estimation, estimation_used = estimation_used,
       ml_variances = attr(x, "ml_variances"),
       dispersion_fixed = attr(x, "dispersion_fixed"))
}

# TRUE for a maihda_model holding a glmer fit (a generalised linear mixed model on the
# lme4 engine).
maihda_pcv_is_glmer <- function(model) {
  identical(model$engine, "lme4") &&
    isTRUE(tryCatch(lme4::isGLMM(model$model), error = function(e) FALSE))
}

# TRUE when the between-stratum variances of any of the models are maximum-likelihood
# estimates: a glmer fit, an lmer fit made (or refitted) by maximum likelihood, or the
# wemix / ordinal engines. A brms fit is a posterior.
maihda_pcv_ml_variances <- function(...) {
  one <- function(model) {
    switch(model$engine,
      lme4 = !isTRUE(tryCatch(lme4::isREML(model$model), error = function(e) FALSE)),
      wemix = ,
      ordinal = TRUE,
      FALSE)
  }
  any(vapply(list(...), one, logical(1)))
}

# Refuse estimation = "REML" where no REML or REML-type between-stratum variance
# exists for `model`. A brms fit passes (a posterior, on which the setting is a no-op,
# as "ML" is) and so does a REML lmer fit (compared as fitted). A glmer fit passes
# when maihda_restricted_variance_lme4() applies to it: a binomial or Poisson family
# and the stratum intercept as its only random effect. `bootstrap` is refused for a
# glmer fit because the parametric bootstrap refits by maximum likelihood.
maihda_pcv_reml_check <- function(model, bootstrap = FALSE) {
  engine <- model$engine
  if (identical(engine, "brms")) return(invisible(TRUE))
  if (!identical(engine, "lme4")) {
    stop("estimation = \"REML\" is not available for engine = \"", engine, "\", which ",
         "estimates variances by maximum likelihood only. Use estimation = ",
         "\"fitted\".", call. = FALSE)
  }
  fit <- model$model
  if (!maihda_pcv_is_glmer(model)) {
    if (!isTRUE(tryCatch(lme4::isREML(fit), error = function(e) FALSE))) {
      stop("estimation = \"REML\" needs REML fits, but this Gaussian model was fitted ",
           "by maximum likelihood (REML = FALSE). Refit it by REML, or use ",
           "estimation = \"fitted\".", call. = FALSE)
    }
    return(invisible(TRUE))
  }
  fam <- tryCatch(stats::family(fit)$family, error = function(e) NA_character_)
  if (!isTRUE(fam %in% c("binomial", "poisson"))) {
    stop("estimation = \"REML\" is available for binomial and Poisson glmer fits; ",
         "this model's family is ", fam, ". Use estimation = \"fitted\".",
         call. = FALSE)
  }
  n_theta <- length(lme4::getME(fit, "theta"))
  if (n_theta != 1L) {
    stop("estimation = \"REML\" needs a glmer fit whose only random effect is the ",
         "stratum intercept; this model has ", n_theta, " variance parameters (a ",
         "context or another grouping term). Use estimation = \"fitted\".",
         call. = FALSE)
  }
  if (isTRUE(bootstrap)) {
    stop("bootstrap = TRUE is not available with estimation = \"REML\" for a glmer ",
         "fit. Use bootstrap = FALSE, or estimation = \"fitted\" for a bootstrap ",
         "interval on the maximum-likelihood variances.", call. = FALSE)
  }
  invisible(TRUE)
}

# TRUE when estimation = "REML" would replace the maximum-likelihood variances of this
# pair by REML-type ones, i.e. both are glmer fits maihda_pcv_reml_check() accepts.
# print() points to the option from its maximum-likelihood note only then.
maihda_pcv_reml_available <- function(model1, model2) {
  if (!maihda_pcv_is_glmer(model1) || !maihda_pcv_is_glmer(model2)) return(FALSE)
  isTRUE(tryCatch({
    maihda_pcv_reml_check(model1)
    maihda_pcv_reml_check(model2)
    TRUE
  }, error = function(e) FALSE))
}

# maihda()'s up-front refusals of estimation = "REML", made before any model is
# fitted from what the arguments alone decide. The crossed-dimensions decomposition
# computes no PCV, so the setting has nothing to act on there and passes.
maihda_reml_workflow_check <- function(engine, decomposition, group) {
  if (identical(decomposition, "crossed-dimensions")) return(invisible(TRUE))
  if (identical(decomposition, "longitudinal")) {
    stop("estimation = \"REML\" is not available for a longitudinal MAIHDA. The ",
         "default estimation = \"fitted\" compares the REML variances of Gaussian ",
         "growth fits.", call. = FALSE)
  }
  if (!is.null(group)) {
    stop("estimation = \"REML\" is not available with 'group': the per-group ",
         "comparison takes estimation = \"fitted\" or \"ML\". Drop 'group', or run ",
         "maihda() on each group's rows.", call. = FALSE)
  }
  if (isTRUE(engine %in% c("wemix", "ordinal"))) {
    stop("estimation = \"REML\" is not available for engine = \"", engine, "\", which ",
         "estimates variances by maximum likelihood only. Use estimation = ",
         "\"fitted\".", call. = FALSE)
  }
  invisible(TRUE)
}

# The random-effect terms object lme4's model builders take: reformulas::mkReTrms()
# where the installed reformulas has it, lme4's own otherwise.
maihda_mk_re_trms <- function(bars, fr) {
  if ("mkReTrms" %in% getNamespaceExports("reformulas")) {
    reformulas::mkReTrms(bars, fr)
  } else {
    lme4::mkReTrms(bars, fr)
  }
}

# REML-type between-stratum variance of a binomial or Poisson glmer fit whose only
# random effect is the stratum intercept.
#
# glmer estimates the variance by maximum likelihood: the Laplace approximation of the
# likelihood with the random effects integrated out and the fixed effects held at
# their estimates. REML integrates the fixed effects out as well. lme4's nAGQ = 0
# deviance function evaluates the Laplace approximation at the JOINT mode of the fixed
# and random effects, as a function of the relative standard deviation theta alone;
# adding the log-determinant of the fixed-effect block of that joint system
# (pp$ldRX2()) completes the Laplace approximation of the likelihood with both
# integrated out. The variance returned minimises that criterion over theta >= 0. For
# the logit and log links it is the criterion glmmTMB(REML = TRUE) minimises; for
# other links lme4 weights by the expected information where TMB uses the observed.
#
# lme4's default inner tolerance (tolPwrss = 1e-7) leaves the criterion uneven at
# about 1e-4, enough to move its minimiser in the fourth decimal; it is built with
# 1e-10 instead, and with the default only if those tighter iterations fail somewhere
# on the scan.
maihda_restricted_variance_lme4 <- function(model) {
  theta_ml <- as.numeric(lme4::getME(model, "theta"))[1]
  upper <- if (is.finite(theta_ml)) max(2, 4 * theta_ml) else 2
  for (tol in c(1e-10, 1e-7)) {
    found <- maihda_minimise_nonneg(maihda_restricted_criterion_lme4(model, tol), upper)
    if (found$n_failed == 0L) break
  }
  if (identical(found$status, "unevaluable")) {
    stop("The REML-type criterion could not be evaluated for this fit.", call. = FALSE)
  }
  if (identical(found$status, "unbounded")) {
    stop("The REML-type criterion has no minimum below a between-stratum standard ",
         "deviation of ", format(found$upper, digits = 3), " on the latent scale, so ",
         "no REML-type variance is reported for this fit.", call. = FALSE)
  }
  (found$theta * stats::sigma(model))^2
}

# The REML-type criterion of a glmer fit as a function of theta (see
# maihda_restricted_variance_lme4()).
#
# The deviance function is rebuilt from the fit's own model frame, design matrix and
# random-effect terms, so the rows, prior weights and offsets are the fit's, and it
# works on fresh copies of lme4's reference objects: `model` itself is not touched.
# lme4's deviance function finds lme4's own helpers (GHrule()) through the frame that
# built it, so it is built from a frame enclosed by the lme4 namespace: lme4 is
# imported here, not attached, and a frame of this package would not reach them. The
# builder's arguments are passed as names bound in that frame.
maihda_restricted_criterion_lme4 <- function(model, tol_pwrss = 1e-10) {
  build <- new.env(parent = asNamespace("lme4"))
  build$fr <- stats::model.frame(model)
  build$X <- lme4::getME(model, "X")
  build$reTrms <- maihda_mk_re_trms(reformulas::findbars(stats::formula(model)),
                                    build$fr)
  build$family <- stats::family(model)
  build$control <- lme4::glmerControl(tolPwrss = tol_pwrss)
  devfun <- suppressMessages(suppressWarnings(do.call(
    lme4::mkGlmerDevfun,
    list(fr = quote(fr), X = quote(X), reTrms = quote(reTrms),
         family = quote(family), nAGQ = 0L, control = quote(control)),
    envir = build)))
  pp <- environment(devfun)$pp
  function(theta) {
    dev <- devfun(theta)
    # ldRX2() reads the decomposition devfun() has just left at this theta.
    dev + pp$ldRX2()
  }
}

# The minimiser of a criterion of one non-negative parameter (here a random-effect
# standard deviation) whose minimum is at zero or at one interior point.
#
# The scan is geometric -- zero, then `upper` halved fourteen times up to `upper`
# itself -- so an interior minimum is bracketed by its two neighbours wherever it
# lies. A scan in equal steps is not enough: such a criterion is flat next to zero,
# and a minimum well inside the first step is then stepped over and zero returned.
# optimize() refines inside the bracket. The interior point is kept only when it beats
# zero by more than `gain`, which rounding in the criterion cannot produce. `upper` is
# widened while the scan's minimum is its last point.
#
# Returns the minimiser `theta`, the `upper` reached, the number of evaluations that
# failed or were not finite (`n_failed`; they count as +Inf), and `status`: "ok",
# "unbounded" (still decreasing at the widest `upper`) or "unevaluable" (no finite
# value on the scan).
maihda_minimise_nonneg <- function(crit, upper = 2, gain = 1e-8, widen = 3L) {
  n_failed <- 0L
  value <- function(theta) {
    v <- tryCatch(crit(theta), error = function(e) NA_real_)
    if (length(v) == 1L && is.finite(v)) return(v)
    n_failed <<- n_failed + 1L
    Inf
  }
  result <- function(theta, status) {
    list(theta = theta, upper = upper, n_failed = n_failed, status = status)
  }
  for (attempt in seq_len(widen + 1L)) {
    grid <- c(0, upper * 2^(-14:0))
    values <- vapply(grid, value, numeric(1))
    if (!any(is.finite(values))) return(result(NA_real_, "unevaluable"))
    best <- which.min(values)
    if (best < length(grid)) break
    if (attempt <= widen) upper <- upper * 4
  }
  if (best == length(grid)) return(result(NA_real_, "unbounded"))
  # optimize() warns when handed a non-finite value; value() has already counted it.
  opt <- suppressWarnings(stats::optimize(
    value, c(grid[max(best - 1L, 1L)], grid[best + 1L]), tol = 1e-8))
  theta <- if (opt$objective < values[best]) opt$minimum else grid[best]
  if (isTRUE(values[1] - min(opt$objective, values[best]) <= gain)) theta <- 0
  result(theta, "ok")
}

# Invoked only when the ML estimation basis is requested (estimation = "ML"; see
# maihda_pcv_apply_estimation()), this refits a REML lmer fit with ML
# (maihda_lmer_refit_ml(): lme4::refitML(), checked when its optimiser reports a code).
# ML shrinks the adjusted model's variance by more than the null's and so overstates
# the PCV with few strata (see ?calculate_pcv), which is why it is not the default.
# Non-REML fits (glmer / the GLMM families) and the brms/wemix/ordinal engines are
# returned unchanged. Longitudinal fits are returned unchanged TOO, but
# only because their null-vs-adjusted comparison applies the same rule itself:
# maihda_longitudinal_pcv() ML-refits its growth models via
# maihda_longitudinal_refit_ml() (longitudinal.R), whose boundary guard reads the
# whole stratum growth block rather than the single intercept cell checked here.
# Single-model VPC/ICC summaries deliberately keep their REML fit.
maihda_pcv_refit_ml <- function(model) {
  if (!inherits(model, "maihda_model") || !identical(model$engine, "lme4") ||
      !is.null(model$longitudinal_info)) {
    return(model)
  }
  is_reml <- tryCatch(isTRUE(lme4::isREML(model$model)), error = function(e) FALSE)
  if (!is_reml) return(model)
  # Skip the ML refit only when the STRATUM variance is itself on the boundary
  # (effectively zero): there its between-stratum variance is ~0 under either
  # criterion, re-optimising only adds optimiser instability, and the refit would
  # nudge an exact-zero variance off the boundary, masking the zero-variance guard in
  # calculate_pcv(). A fit can be globally singular because a NON-stratum random
  # effect (e.g. an extra grouping factor like (1 | site)) sits on the boundary while
  # the stratum variance is comfortably nonzero -- so the test is on the stratum
  # variance, not on global isSingular(), which would skip the refit for those too.
  # If refitML() itself fails, the tryCatch below keeps the original (REML) fit.
  if (maihda_stratum_at_boundary_lme4(model$model)) {
    # ML refit deliberately skipped at the boundary (see above). Record it so the
    # caller can report an HONEST basis: under estimation = "ML" a model kept on its
    # REML fit here makes the cross-model comparison partly REML -- a "mixed" basis,
    # not the pure ML comparison the "ML" label would otherwise
    # claim. (Forcing the refit instead is worse: refitML() of a boundary fit can end with
    # a bobyqa exit code and still returns the same ~0 variance.)
    model$ml_refit_skipped_boundary <- TRUE
    return(model)
  }
  refit <- tryCatch(maihda_lmer_refit_ml(model$model), error = function(e) NULL)
  if (!is.null(refit)) {
    model$model <- refit
  } else {
    # The ML refit was warranted (a non-boundary REML fit) but failed. Returning the
    # REML fit silently would let a downstream PCV / IC be labelled "ML" though no ML
    # refit occurred, so flag it (the caller records this on the result) and warn --
    # do not pretend the comparison is on a pure ML basis.
    model$ml_refit_failed <- TRUE
    warning("estimation = \"ML\" was requested, but lme4::refitML() failed for one ",
            "model; its REML fit is used instead, so this is not a pure ML-basis ",
            "comparison. Compare against estimation = \"fitted\".", call. = FALSE)
  }
  model
}

# TRUE when a between-stratum variance is effectively zero RELATIVE to the
# residual/latent scale -- lme4::isSingular()'s relative tolerance for a single
# intercept term (its scaled SD parameter sd_stratum / sd_residual below `tol`),
# applied uniformly across engines so the wemix and ordinal boundary tests use the
# same rule as lme4. `residual_var` is the level-1 / latent residual VARIANCE on the
# same scale as `stratum_var`: sigma^2 for a Gaussian fit with an identity link, pi^2/3
# on the logit latent scale, 1 on the probit latent scale. With no usable residual scale,
# falls back to an absolute near-zero test. A non-finite or non-positive stratum variance
# counts as the boundary (calculate_pcv()'s own zero-variance guard then surfaces it).
maihda_variance_at_boundary <- function(stratum_var, residual_var, tol = 1e-4) {
  if (!is.finite(stratum_var) || stratum_var <= 0) return(TRUE)
  if (!is.finite(residual_var) || residual_var <= 0) {
    return(stratum_var <= .Machine$double.eps)
  }
  sqrt(stratum_var) / sqrt(residual_var) < tol
}

# The `residual_var` of that test for an lme4 fit, on the scale of its random effects:
# sigma^2 for an lmer fit, and 1 (glmer's sigma) for a glmer family without a scale
# parameter. In a family with one (maihda_glmer_has_scale()) sigma^2 is on the scale of the
# outcome, and the random effects are on that of the link. There it is the variance of the
# working residuals, (y - mu) d eta / d mu: the mean of their squares, weighted by the
# working weights. From lme4 2.0-1 on, that gives the same answer in every unit of the
# outcome (an older lme4 reports these variances times sigma^2); lme4::isSingular(), a test
# of theta, does so under a log link at best. It does not read sigma(), which lme4 2.1-0
# can leave at 1 in a refit. NA when the fit cannot be read.
maihda_boundary_residual_variance_lme4 <- function(model) {
  tryCatch({
    if (maihda_glmer_has_scale(model)) {
      stats::weighted.mean(maihda_fit_rows_residuals(model, type = "working")^2,
                           maihda_fit_rows_weights(model, type = "working"))
    } else {
      stats::sigma(model)^2
    }
  }, error = function(e) NA_real_)
}

# TRUE when the stratum random-intercept variance of an lme4 fit sits on the lower
# boundary (effectively zero), via the shared relative tolerance above with the
# level-1 variance on the same scale. Used by maihda_pcv_refit_ml() to decide whether an
# ML refit is worthwhile -- it is not when the stratum is itself at zero, but it IS when
# only another grouping factor is on the boundary. Returns TRUE (skip the refit) if the
# stratum variance cannot be read at all.
maihda_stratum_at_boundary_lme4 <- function(model, tol = 1e-4) {
  stratum_var <- tryCatch(maihda_stratum_variance_lme4(model),
                          error = function(e) NA_real_)
  maihda_variance_at_boundary(stratum_var, maihda_boundary_residual_variance_lme4(model),
                              tol = tol)
}

# TRUE when a maihda_model's between-stratum (PCV denominator) variance sits on the
# singularity boundary -- effectively zero relative to the residual/latent scale.
# Every PCV entry point -- calculate_pcv(), stepwise_pcv() and pcv_importance() --
# needs this before dividing by that variance, because a strictly positive but
# boundary-level variance (e.g. 3e-9 from a clmm fit or 5e-24 from a WeMix fit) passes
# a plain > 0 test yet makes the ratio explode or saturate. Dispatches per engine so
# the wemix and ordinal optimizers -- which return a tiny POSITIVE value rather than
# lme4's exact zero -- are covered too, each scaled against its own residual/latent
# variance via maihda_variance_at_boundary(). brms is excluded by design: the
# posterior median the PCV compares is essentially never at an exact boundary, and
# flagging a small one as "degenerate" would misread genuine near-zero
# between-stratum variation carrying honest posterior uncertainty.
maihda_pcv_null_at_boundary <- function(model) {
  isTRUE(tryCatch(
    switch(model$engine,
      lme4 = maihda_stratum_at_boundary_lme4(model$model),
      wemix = {
        v <- maihda_wemix_variances(model)
        maihda_variance_at_boundary(v$stratum, v$residual)
      },
      ordinal = {
        v <- maihda_clmm_variances(model)
        maihda_variance_at_boundary(v$stratum, v$residual)
      },
      FALSE
    ),
    error = function(e) FALSE
  ))
}

# Standard error for a degenerate (effectively singular) PCV denominator, shared
# by every PCV entry point so the guidance is identical wherever the boundary is
# hit. `subject` names the offending model in the message (e.g. "model1" for the
# reference model of a two-model comparison, or "the null model"). The other two arguments are
# those of maihda_pcv_zero_variance_text().
maihda_pcv_degenerate_null_stop <- function(subject, dispersion_fixed = FALSE,
                                            rerun = NULL) {
  stop("Between-stratum variance in ", subject, " is at the zero boundary (an ",
       "effectively singular fit), so the PCV denominator is degenerate and the ",
       "ratio is not meaningful. ",
       maihda_pcv_zero_variance_text(
         dispersion_fixed, "This indicates no usable between-stratum variation.", rerun),
       call. = FALSE)
}

#' Extract Between-Stratum Variance
#'
#' Internal function to extract between-stratum variance from a MAIHDA model. For a
#' \code{brms} fit it is the posterior median of the variance draws.
#'
#' @param model A maihda_model object
#'
#' @return Numeric value of between-stratum variance
#' @keywords internal
#' @importFrom lme4 VarCorr
extract_between_variance <- function(model) {
  engine <- model$engine
  fitted_model <- model$model

  # A longitudinal (growth-curve) fit has a random intercept AND slope on the
  # stratum, so the between-stratum variance is a function of time -- there is no
  # single scalar to return. Route the user to the time-varying decomposition.
  if (!is.null(model$longitudinal_info)) {
    if (isFALSE(model$longitudinal_info$stratum_slope)) {
      # stratum_slope = FALSE: the between-stratum variance IS a single number. Still
      # routed to the longitudinal tools -- the PCV machinery below is built around a
      # cross-sectional REML/ML refit rule that deliberately skips growth fits -- but
      # do not claim a time-varying variance that this model does not have.
      stop("This is a longitudinal MAIHDA. Its stratum level was fit with a random ",
           "intercept only (stratum_slope = FALSE), so the between-stratum variance ",
           "is a single, time-constant number -- but it is read from a growth fit, ",
           "whose null-vs-adjusted comparison needs the longitudinal PCV. Use ",
           "maihda(decomposition = \"longitudinal\"): its PCV_intercept is exactly ",
           "this quantity, and summary()$variance_components reports the variance ",
           "itself.", call. = FALSE)
    }
    stop("This is a longitudinal MAIHDA: the between-stratum variance is ",
         "time-varying (random intercept + slope), so a single PCV/VPC scalar is ",
         "undefined. Use maihda(decomposition = \"longitudinal\") for the ",
         "additive-vs-multiplicative PCV (baseline and slope), or summary() for ",
         "the time-varying VPC.", call. = FALSE)
  }

  # A crossed-dimensions fit ($cc_info) spreads the between-stratum variance across
  # SEVERAL crossed random effects -- each dimension's additive main-effect intercept
  # PLUS the intersection ("stratum") interaction -- whose variances SUM to the total
  # between-stratum variance (maihda_cc_partition(): between = additive + interaction).
  # This function returns only the single "stratum" (interaction) component, so using it
  # as the PCV denominator for a crossed-dimensions model silently drops the additive
  # part and can even reverse the PCV's sign. Reject it here rather than return a wrong
  # scalar; the crossed-dimensions decomposition reports its own PCV analogue (the
  # additive/interaction shares). The response-scale VPC (maihda_vpc_response()) and the
  # MOR (maihda_mor_between_variance()) already SUM all crossed REs themselves and guard
  # $cc_info before ever calling this function, so they are unaffected.
  if (!is.null(model$cc_info)) {
    stop("This is a crossed-dimensions MAIHDA: the between-stratum variance is the sum ",
         "of the additive dimension effects and the intersection interaction, not the ",
         "single intersection variance, so a two-model PCV would use the wrong ",
         "denominator (and can reverse in sign). Use maihda(decomposition = ",
         "\"crossed-dimensions\"), whose summary reports the additive and interaction ",
         "shares -- the crossed-dimensions analogue of the PCV -- alongside the total ",
         "between-stratum VPC.", call. = FALSE)
  }

  if (engine == "lme4") {
    maihda_validate_intercept_only_random_effects_lme4(
      fitted_model,
      context = "PCV calculations"
    )
    return(maihda_stratum_variance_lme4(fitted_model))

  } else if (engine == "wemix") {
    # The wemix engine only ever fits the canonical single intercept-only
    # (1 | stratum) structure (enforced at fit time), so no random-slope
    # validation is needed here.
    return(maihda_wemix_variances(model)$stratum)

  } else if (engine == "ordinal") {
    # Like wemix, the ordinal engine enforces the canonical single
    # intercept-only (1 | stratum) structure at fit time.
    return(maihda_clmm_variances(model)$stratum)

  } else if (engine == "brms") {
    if (!requireNamespace("brms", quietly = TRUE)) {
      stop("Package 'brms' is required to work with brms models. Please install it with: install.packages('brms')")
    }
    maihda_validate_intercept_only_random_effects_brms(
      brms::VarCorr(fitted_model),
      context = "PCV calculations"
    )
    return(maihda_stratum_variance_brms(fitted_model))

  } else {
    stop("Unsupported engine: ", engine,
         ". Supported engines are 'lme4', 'brms', 'wemix', and 'ordinal'.")
  }
}

# The between-stratum variance a PCV compares: each model's own estimate
# (extract_between_variance(); for a brms fit the posterior median of its variance
# draws). Every PCV entry point -- calculate_pcv(), stepwise_pcv() and
# pcv_importance() -- reads its variances here, and the MOR and summary()'s
# variance-components table hold the same value for a model.
maihda_pcv_between_variance <- function(model) {
  extract_between_variance(model)
}

validate_pcv_models <- function(model1, model2) {
  response1 <- paste(deparse(model1$formula[[2]]), collapse = "")
  response2 <- paste(deparse(model2$formula[[2]]), collapse = "")
  if (!identical(response1, response2)) {
    stop("PCV requires both models to use the same outcome. ",
         "Model 1 uses '", response1, "' and Model 2 uses '", response2, "'.",
         call. = FALSE)
  }

  # Canonical "family(link)" keys (maihda_model_family_key falls back to the
  # wrapper-recorded family for engines where stats::family() is undefined, and
  # normalises labels so e.g. two glmer.nb fits with different estimated thetas
  # -- reported as "Negative Binomial(<theta>)" -- still compare equal).
  fam_key1 <- maihda_model_family_key(model1)
  fam_key2 <- maihda_model_family_key(model2)
  if (!identical(fam_key1, fam_key2)) {
    stop("PCV requires both models to use the same model family and link. ",
         "Model 1 uses ", fam_key1, " and Model 2 uses ", fam_key2, ".",
         call. = FALSE)
  }

  # nobs()/model.frame() are undefined for WeMixResults; the wrapper helpers fall
  # back to the stored analytic frame (the fitted rows) so the n, row-identity and
  # response checks below still apply to those engines instead of degrading to a
  # silent pass.
  n1 <- maihda_wrapper_nobs(model1)
  n2 <- maihda_wrapper_nobs(model2)
  if (is.finite(n1) && is.finite(n2) && n1 != n2) {
    stop("PCV requires both models to use the same analytic sample. ",
         "Model 1 used ", n1, " observations and Model 2 used ", n2, ".",
         call. = FALSE)
  }

  # Match on the SET of row identifiers, not their order: two fits to the same rows
  # in a different order describe the same analytic sample (variance components, and
  # hence the PCV, are order-invariant), so requiring identical order rejected valid
  # comparisons. A genuinely different sample of the same size -- disjoint or only
  # partially overlapping rows -- still differs as a set and is caught here; and when
  # the ids are default 1:n names shared across unrelated data, the response, stratum
  # and weight fingerprints below (all row-order independent) disambiguate.
  rows1 <- maihda_wrapper_row_ids(model1)
  rows2 <- maihda_wrapper_row_ids(model2)
  if (!is.null(rows1) && !is.null(rows2) && !setequal(rows1, rows2)) {
    stop("PCV requires both models to use the same analytic sample; the two models ",
         "were fitted to different sets of observations.", call. = FALSE)
  }

  # Content fingerprint: catch unrelated datasets that share n and default 1:n
  # row names but hold different responses.
  fp1 <- maihda_wrapper_response_fingerprint(model1)
  fp2 <- maihda_wrapper_response_fingerprint(model2)
  if (!is.na(fp1) && !is.na(fp2) && !identical(fp1, fp2)) {
    stop("PCV requires both models to be fitted to the same analytic data; the ",
         "outcome values differ between the two models.", call. = FALSE)
  }

  # Prior weights change the variance estimates, so a PCV across fits that used
  # different weights would compare incomparable quantities. (An unweighted fit and
  # an explicit weights = rep(1, n) fit are treated as equal.)
  if (length(unique(maihda_weight_fingerprints(list(model1, model2)))) > 1L) {
    stop("PCV requires both models to use the same prior weights; the two models ",
         "were fit with different weights.", call. = FALSE)
  }

  # Same idea for SAMPLING weights (design-weighted fits): a PCV across fits that
  # used different design weights -- or one weighted and one unweighted fit --
  # would compare incomparable variance estimates. The fingerprint covers the
  # column name and its values on the analytic rows.
  if (!identical(maihda_sampling_weight_fingerprint(model1),
                 maihda_sampling_weight_fingerprint(model2))) {
    stop("PCV requires both models to use the same sampling weights; the two ",
         "models were fit with different (or differently specified) ",
         "sampling weights.", call. = FALSE)
  }

  if (!"stratum" %in% names(model1$data) || !"stratum" %in% names(model2$data)) {
    stop("PCV requires both models to include a 'stratum' column in their analytic data.",
         call. = FALSE)
  }
  # Compare the PARTITION the stratum column induces over the analytic rows, not the
  # arbitrary integer labels (fit_maihda numbers strata by order of appearance, so a
  # different row order relabels the same cell) nor the incidental row order.
  row_strata1 <- maihda_stratum_partition_key(model1$data$stratum, rownames(model1$data))
  row_strata2 <- maihda_stratum_partition_key(model2$data$stratum, rownames(model2$data))
  if (!identical(row_strata1, row_strata2)) {
    stop("PCV requires both models to assign each analytic row to the same stratum.",
         call. = FALSE)
  }

  strata1 <- unique(as.character(model1$data$stratum))
  strata2 <- unique(as.character(model2$data$stratum))
  strata1 <- sort(strata1[!is.na(strata1)])
  strata2 <- sort(strata2[!is.na(strata2)])
  if (!identical(strata1, strata2)) {
    stop("PCV requires both models to use the same stratum definitions.",
         call. = FALSE)
  }

  info1 <- model1$strata_info
  info2 <- model2$strata_info
  if (!is.null(info1) && !is.null(info2) &&
      "label" %in% names(info1) && "label" %in% names(info2)) {
    # Compare the SET of intersectional cell labels the two models define, not the
    # labels ordered by stratum id: the id -> label mapping is order-dependent (a
    # different row order renumbers the cells), so an id-ordered comparison rejected
    # identical strata that were merely relabelled.
    labels1 <- sort(as.character(info1$label))
    labels2 <- sort(as.character(info2$label))
    if (!identical(labels1, labels2)) {
      stop("PCV requires both models to use the same stratum labels.",
           call. = FALSE)
    }
  }

  # Beyond the stratum, both models must share the SAME random-effects grouping
  # structure. The checks above pin the outcome, family, sample, weights, and the
  # stratum assignment, but a PCV is defined as the change in the between-stratum
  # variance across a change in the FIXED part only. A model that also adds, drops,
  # or reassigns another grouping -- (1 | stratum) vs (1 | stratum) + (1 | site) --
  # changes the variance decomposition itself, so the reported PCV would fold that
  # structural change into the covariate-attributable number.
  re_groupings <- function(m) {
    bars <- tryCatch(reformulas::findbars(m$formula), error = function(e) NULL)
    if (is.null(bars)) return(character(0))
    sort(vapply(bars, function(b) paste(deparse(b[[3]]), collapse = ""),
                character(1)))
  }
  g1 <- re_groupings(model1)
  g2 <- re_groupings(model2)
  if (!identical(g1, g2)) {
    stop("PCV requires both models to use the same random-effects grouping ",
         "structure; a changed structure (an added, removed, or relabelled ",
         "grouping such as (1 | site)) alters the variance decomposition and would ",
         "confound the covariate-attributable change. Model 1 groups on {",
         paste(g1, collapse = ", "), "} and Model 2 on {", paste(g2, collapse = ", "),
         "}.", call. = FALSE)
  }
  # For each shared non-stratum grouping that is a single data column, the row-level
  # assignments must match too (the stratum assignment is already checked above).
  # These are user-supplied grouping columns (e.g. a 'site'), whose labels are stable
  # -- unlike the auto-numbered stratum -- so aligning by row name (rather than the
  # partition key used for the stratum) keeps the check exact while making it
  # independent of row order.
  for (g in setdiff(g1, "stratum")) {
    if (g %in% names(model1$data) && g %in% names(model2$data) &&
        !identical(
          maihda_order_by_ids(as.character(model1$data[[g]]), rownames(model1$data)),
          maihda_order_by_ids(as.character(model2$data[[g]]), rownames(model2$data)))) {
      stop("PCV requires both models to assign each analytic row to the same '", g,
           "' random-effect level; the '", g, "' assignments differ between the ",
           "two models.", call. = FALSE)
    }
  }

  invisible(TRUE)
}

# Permutation mapping model2's model-frame row order onto model1's, keyed on the
# persistent row names -- the same identifiers validate_pcv_models() aligns on when
# it accepts two fits of the SAME observations supplied in a DIFFERENT row order.
# The parametric bootstrap simulates responses in model2's order and refit()
# replaces the response POSITIONALLY, so without this permutation a model2-ordered
# draw fed into model1's refit would pair each simulated value with the WRONG row.
# Returns NULL -- meaning "leave the draw as-is", the safe positional fallback --
# when the two frames are already in the same order (the identity permutation, the
# common case) or when the row ids are unusable (absent, NA, non-unique, or not the
# same set), degrading to the previous order-sensitive behaviour.
maihda_pcv_boot_align <- function(model1, model2) {
  ids1 <- rownames(maihda_model_frame(model1))
  ids2 <- rownames(maihda_model_frame(model2))
  if (is.null(ids1) || is.null(ids2) || length(ids1) != length(ids2) ||
      anyNA(ids1) || anyNA(ids2) ||
      anyDuplicated(ids1) != 0L || anyDuplicated(ids2) != 0L ||
      !setequal(ids1, ids2)) {
    return(NULL)
  }
  perm <- match(ids1, ids2)
  if (identical(perm, seq_along(perm))) NULL else perm
}

# Reorder a simulated response by `perm`. lme4::refit() replaces the response
# positionally, so a response simulated in one fit's row order must be permuted
# into another's before refitting there. Handles a plain vector (one value per row)
# and an aggregated-binomial cbind(success, failure) n x 2 matrix (one row per
# observation) alike.
maihda_reorder_response <- function(resp, perm) {
  if (is.matrix(resp)) resp[perm, , drop = FALSE] else resp[perm]
}

#' Bootstrap PCV
#'
#' Internal function to compute bootstrap confidence intervals for PCV.
#'
#' @param model1 First maihda_model object
#' @param model2 Second maihda_model object
#' @param n_boot Number of bootstrap samples
#' @param conf_level Confidence level
#'
#' @return A vector with lower and upper confidence bounds
#' @keywords internal
#' @importFrom lme4 lmer glmer VarCorr
bootstrap_pcv <- function(model1, model2, n_boot, conf_level) {
  engine <- model1$engine
  if (engine != "lme4") {
    # Engine-specific, honest guidance. The PCV compares TWO separately fitted
    # models, so a brms fit's posterior credible interval -- which summary()
    # reports for a single fit's VPC/ICC -- does not carry over to the PCV;
    # calculate_pcv() reports the PCV as a point estimate for every non-lme4
    # engine. The actionable advice is therefore bootstrap = FALSE, not an
    # engine switch (the old message told brms users to "refit with brms").
    hint <- switch(engine,
      brms = paste0(
        "For brms models the PCV is reported as a point estimate (from the ",
        "posterior-median between-stratum variances of two separately fitted ",
        "models); no posterior interval for the PCV itself is computed -- ",
        "summary()'s credible interval covers a single fit's VPC/ICC, not the ",
        "PCV. Call calculate_pcv() with bootstrap = FALSE."),
      wemix = paste0(
        "A design-based PCV interval would require replicate weights (not ",
        "implemented); the design-weighted PCV is reported as a point ",
        "estimate. Call calculate_pcv() with bootstrap = FALSE."),
      ordinal = paste0(
        "ordinal::clmm has no simulate()/refit() machinery; the PCV is ",
        "reported as a point estimate. Call calculate_pcv() with ",
        "bootstrap = FALSE."),
      paste0("The PCV is reported as a point estimate for this engine; call ",
             "calculate_pcv() with bootstrap = FALSE.")
    )
    stop("Bootstrap PCV intervals are only available for lme4 models (the ",
         "parametric bootstrap relies on lme4's simulate()/refit()). ", hint,
         call. = FALSE)
  }

  # NA, not the 0 of numeric(): the loop below skips a draw whose refit stopped (NULL from
  # maihda_map_draws()), and maihda_bootstrap_ci() leaves out what is still NA.
  pcv_boot <- rep(NA_real_, n_boot)
  boundary <- rep(FALSE, n_boot)
  # Count draws that contribute to the interval but whose refit optimiser did not
  # converge, so the reported n_boot_ok does not silently imply convergence.
  n_nonconv <- 0L

  # Parametric Bootstrap: Simulate new responses from the adjusted model (model2)
  # This mathematically preserves the hierarchical structure (random effects)
  # and the fixed-effects distributions, unlike naive row-resampling.
  sim_data <- maihda_simulate_lme4(model2$model, nsim = n_boot)

  # The draws are in model2's row order. model2's own refit takes them as-is, but
  # model1 may have been fitted to the SAME observations in a different order (which
  # validate_pcv_models() permits), so each draw is permuted into model1's row order
  # before refitting model1. NULL means the frames are already aligned (or the ids
  # are unusable): the draw is then used positionally, as before.
  perm1 <- maihda_pcv_boot_align(model1$model, model2$model)

  draws <- maihda_map_draws(n_boot, function(i) sim_data[[i]], maihda_pcv_draw,
                            model1 = model1$model, model2 = model2$model, perm1 = perm1)
  for (i in which(lengths(draws) > 0L)) {
    pcv_boot[i] <- draws[[i]]$pcv
    boundary[i] <- draws[[i]]$boundary
    if (draws[[i]]$failed) n_nonconv <- n_nonconv + 1L
  }

  # Boundary draws are excluded from the interval, which is therefore
  # CONDITIONAL on the null model estimating a positive between-stratum
  # variance. Near the boundary that conditioning can affect a sizeable share
  # of draws without ever tripping maihda_bootstrap_ci()'s >50% failure
  # warning, so any boundary mass is surfaced explicitly.
  n_boundary <- sum(boundary)
  if (n_boundary > 0) {
    warning(sprintf(paste0(
      "%d of %d PCV bootstrap draw(s) estimated a zero between-stratum ",
      "variance in the null model; the PCV is undefined there, so these draws ",
      "are excluded and the interval is conditional on a positive null ",
      "variance. A sizeable boundary share signals weak between-stratum ",
      "variation -- interpret the PCV and its interval cautiously."),
      n_boundary, n_boot), call. = FALSE)
  }

  # Non-converged draws are retained (an lme4 relative-gradient flag is often a
  # false positive), but the count is reported and, above a documented share of the
  # contributing draws, the interval is flagged unreliable (interval_reliable).
  reliable <- maihda_report_nonconvergence(n_nonconv, sum(is.finite(pcv_boot)), "PCV")

  # Reduce to an interval, requiring a minimum number of successful refits and
  # warning on a high failure rate. Boundary draws are a legitimate exclusion (the
  # PCV is undefined there), not a failure, so they are passed as n_excluded and do
  # not count against the success-fraction gate.
  ci <- maihda_bootstrap_ci(pcv_boot, n_boot, conf_level, "PCV",
                            n_excluded = n_boundary)
  attr(ci, "n_boundary") <- n_boundary
  attr(ci, "n_nonconverged") <- n_nonconv
  attr(ci, "interval_reliable") <- reliable

  return(ci)
}

# One draw of bootstrap_pcv(): both models refitted to `y`, a response in model2's row order
# (`perm1` takes it into model1's, NULL when the orders agree).
maihda_pcv_draw <- function(y, model1, model2, perm1) {
  y1 <- if (is.null(perm1)) y else maihda_reorder_response(y, perm1)
  boot_model1 <- maihda_refit_draw(model1, y1)
  boot_model2 <- maihda_refit_draw(model2, y)
  var1 <- maihda_stratum_variance_lme4(boot_model1)
  var2 <- maihda_stratum_variance_lme4(boot_model2)

  # A draw whose NULL variance lands on the zero boundary has no defined PCV and is
  # tracked separately from a refit failure. The boundary test uses lme4's relative
  # singularity tolerance, not var1 > 0: an effectively singular refit reports a strictly
  # positive variance like 1e-12, which would pass a strict-zero check and blow up the
  # ratio (and with it the percentile interval).
  defined <- is.finite(var1) && var1 > 0 &&
    !isTRUE(maihda_stratum_at_boundary_lme4(boot_model1))
  list(pcv = if (defined) (var1 - var2) / var1 else NA_real_,
       boundary = !defined && is.finite(var1),
       failed = defined && (maihda_lme4_optimizer_failed(boot_model1) ||
                              maihda_lme4_optimizer_failed(boot_model2)))
}

#' Print method for PCV results
#'
#' @param x A pcv_result object from \code{\link{calculate_pcv}}
#' @param ... Additional arguments
#' @return No return value, called for side effects.
#' @export
print.pcv_result <- function(x, ...) {
  # An object saved by a pre-rename version of the package carries only 'pvc'.
  pcv <- if (is.null(x$pcv)) x$pvc else x$pcv
  pal <- maihda_palette()
  cat(pal$bold("Proportional Change in Variance (PCV)"), "\n", sep = "")
  cat("=====================================\n\n")

  if (x$bootstrap) {
    conf_pct <- if (!is.null(x$conf_level)) x$conf_level * 100 else 95
    cat(sprintf("PCV: %s [%.4f, %.4f]\n",
                pal$accent(sprintf("%.4f", pcv)), x$ci_lower, x$ci_upper))
    cat(pal$muted(sprintf("(Bootstrap %.0f%% CI)\n", conf_pct)))
    if (!is.null(x$mc_se) && is.finite(x$mc_se)) {
      cat(pal$muted(sprintf(
        "(%d successful bootstrap draws; Monte Carlo SE of the bootstrap mean %.4f)\n",
        as.integer(x$n_boot_ok), x$mc_se)))
    }
    if (!is.null(x$n_boot_boundary) && is.finite(x$n_boot_boundary) &&
        x$n_boot_boundary > 0) {
      cat(pal$warn(sprintf(paste0(
        "(%d draw(s) hit the zero null-variance boundary and were excluded;\n",
        " the interval is conditional on a positive null variance.)\n"),
        as.integer(x$n_boot_boundary))))
    }
    if (!is.null(x$n_boot_nonconverged) && is.finite(x$n_boot_nonconverged) &&
        x$n_boot_nonconverged > 0) {
      cat(pal$muted(sprintf(paste0(
        "(%d contributing draw(s) had an optimiser that did not converge and were\n",
        " retained; n_boot_ok counts them alongside converged refits.)\n"),
        as.integer(x$n_boot_nonconverged))))
    }
    if (isFALSE(x$interval_reliable)) {
      cat(pal$warn(paste0(
        "(Interval flagged UNRELIABLE: more than half the contributing draws did not\n",
        " converge. Treat it as indicative only and check for singular/failing fits.)\n")))
    }
    cat("\n")
  } else {
    cat(sprintf("PCV: %s\n\n", pal$accent(sprintf("%.4f", pcv))))
  }

  if (!is.null(x$estimation)) {
    cat(pal$muted(sprintf("Variance basis: %s\n\n", maihda_pcv_result_basis_label(x))))
  }

  cat(pal$bold("Between-stratum variance:"), "\n", sep = "")
  cat(sprintf("  Model 1: %.6f\n", x$var_model1))
  cat(sprintf("  Model 2: %.6f\n", x$var_model2))
  cat(sprintf("  Change:  %.6f (%.2f%%)\n",
              x$var_model1 - x$var_model2,
              pcv * 100))
  if (!is.null(x$var_model1_fitted) && !is.null(x$var_model2_fitted)) {
    cat(pal$muted(sprintf("  %s\n", maihda_pcv_fitted_line(x))))
  }

  cat(pal$muted("\nInterpretation (PCV is the proportional change in between-stratum\nvariance between the models):\n"))
  if (pcv > 0) {
    cat(sprintf("  Between-stratum variance is %.1f%% lower in Model 2 than in Model 1.\n",
                pcv * 100))
  } else if (pcv < 0) {
    cat(sprintf("  Between-stratum variance is %.1f%% higher in Model 2 than in Model 1.\n",
                abs(pcv) * 100))
  } else {
    cat("  No change in between-stratum variance between models.\n")
  }

  if (isTRUE(x$adjusted_at_boundary)) {
    cat(pal$muted(maihda_pcv_boundary_note("Model 2")))
  }
  if (isTRUE(x$dispersion_fixed)) {
    cat(pal$warn(maihda_pcv_dispersion_note()))
  }
  if (maihda_pcv_show_ml_note(x)) {
    # estimation = "REML" gives no bootstrap interval for a glmer pair, so a result
    # that carries one is not pointed to it.
    cat(pal$muted(maihda_pcv_ml_note(isTRUE(x$reml_available) && !isTRUE(x$bootstrap))))
  }

  invisible(x)
}

# The maximum-likelihood values kept on a REML-type PCV result, as one line. Shared by
# print.pcv_result() and the two-model branch of print.maihda_analysis().
maihda_pcv_fitted_line <- function(x) {
  sprintf("As fitted (maximum likelihood): %.6f -> %.6f, PCV %s",
          x$var_model1_fitted, x$var_model2_fitted,
          if (is.null(x$pcv_fitted) || !is.finite(x$pcv_fitted)) {
            "NA"
          } else {
            sprintf("%.4f", x$pcv_fitted)
          })
}

# TRUE when a PCV result should carry the maximum-likelihood note: the default basis,
# on fits whose variances are maximum-likelihood estimates. An explicit
# estimation = "ML" is labelled as such on the basis line instead. Variances estimated with
# the dispersion held at 1 can be off by far more than the bias the note describes, and in
# either direction: maihda_pcv_dispersion_note() takes its place.
maihda_pcv_show_ml_note <- function(x) {
  isTRUE(x$ml_variances) && identical(x$estimation, "fitted") &&
    !isTRUE(x$dispersion_fixed)
}

# The maximum-likelihood caveat. Shared by print.pcv_result() and the two-model branch
# of print.maihda_analysis(); it names estimation = "REML" only where that option
# applies to the fits (`reml_available`).
maihda_pcv_ml_note <- function(reml_available = FALSE, width = 84) {
  # The argument is wrapped as one word, so a line never breaks inside it.
  arg <- "estimation = \"REML\""
  arg_word <- gsub(" ", "_", arg, fixed = TRUE)
  txt <- paste0(
    "Note: these are maximum-likelihood variances. With few or small strata they run ",
    "low, and lower the more fixed effects a model has, so the PCV runs high",
    if (isTRUE(reml_available)) {
      paste0("; ", arg_word, " compares REML-type variances instead (see ",
             "?calculate_pcv).")
    } else {
      " (see ?calculate_pcv)."
    })
  lines <- gsub(arg_word, arg, strwrap(txt, width = width), fixed = TRUE)
  paste0("\n", paste(lines, collapse = "\n"), "\n")
}

# The caveat on variances that lme4 estimated with the dispersion held at 1
# (maihda_glmer_dispersion_fixed()): the one warning of calculate_pcv(), stepwise_pcv() and
# pcv_importance(), which their print methods repeat as a note, and, with another `lead`, the
# end of the error where they stop on a variance of zero. The last two fit the models
# themselves with the lme4 loaded, so they name the call to repeat (`rerun`).
maihda_pcv_dispersion_text <- function(rerun = NULL, lead = "The PCV can be far off") {
  paste0(lead, ": lme4 estimated the between-stratum variance with the model's dispersion ",
         "held at 1, as versions before 2.1-0 do. ",
         if (is.null(rerun)) {
           "Refit the models with lme4 2.1-0 or later."
         } else {
           paste0("Update lme4 to 2.1-0 or later and run ", rerun, "() again.")
         })
}

maihda_pcv_dispersion_note <- function(rerun = NULL, width = 84) {
  txt <- paste("Note:", maihda_pcv_dispersion_text(rerun))
  paste0("\n", paste(strwrap(txt, width = width), collapse = "\n"), "\n")
}

# How the error on a between-stratum variance of zero ends: with `reading`, what a zero says
# about the strata, or, where lme4 misestimated that variance, with the caveat in its place.
maihda_pcv_zero_variance_text <- function(dispersion_fixed, reading, rerun = NULL) {
  if (dispersion_fixed) {
    maihda_pcv_dispersion_text(rerun, lead = "The strata may still vary")
  } else {
    reading
  }
}

# The "adjusted fit is at the singularity boundary" caveat. Shared by
# print.pcv_result() and the two-model branch of print.maihda_analysis() so the two
# cannot drift apart: the analysis print formats its PCV inline rather than calling
# print(x$pcv), so before this helper existed the note reached a bare
# calculate_pcv() result but NEVER the default maihda() output -- a "100% additive"
# headline off a singular fit, with no caveat anywhere the reader looks.
#
# `subject` names the model in the caller's vocabulary ("Model 2" for a bare
# calculate_pcv() result, "the adjusted model" inside an analysis). Wrapped with
# strwrap() rather than hand-broken lines so both subjects, of different lengths,
# come out evenly filled.
maihda_pcv_boundary_note <- function(subject, width = 84) {
  txt <- paste0(
    "Note: ", subject, "'s between-stratum variance is at the singularity boundary, ",
    "so the PCV is pinned near 100% and its interval/SE are unreliable. A ",
    "near-complete PCV is consistent with genuinely additive strata (no interaction ",
    "beyond the main effects) as well as a degenerate fit; the two cannot be told ",
    "apart from this fit.")
  paste0("\n", paste(strwrap(txt, width = width), collapse = "\n"), "\n")
}

# Objects saved by a pre-rename version of the package carry only the "pvc_result"
# class, so the legacy S3 method must stay registered for them to print.
#' @rdname print.pcv_result
#' @export
print.pvc_result <- print.pcv_result

# Total between-context variance held in a stepwise model (the crossed contextual
# random intercept(s) added by fit_maihda(context = )). Reads the per-group intercept
# variances and sums the context component(s), so multiple context columns collapse to
# one total -- the share reported alongside the net-of-context stratum PCV. Reads from
# the same fitted object stepwise_pcv() uses for the stratum variance (the ML-refit fit
# for a REML lmer model), keeping the two variances on one scale. Returns NA for an
# engine without a recoverable per-group split (wemix/ordinal never reach here: they
# reject context up front).
maihda_stepwise_context_variance <- function(mod, context) {
  v <- switch(mod$engine,
    lme4 = tryCatch(maihda_random_variances_lme4(mod$model),
                    error = function(e) NULL),
    brms = tryCatch(maihda_random_variances_brms(mod$model),
                    error = function(e) NULL),
    NULL)
  if (is.null(v)) {
    return(NA_real_)
  }
  present <- intersect(context, names(v))
  if (length(present) == 0) {
    return(NA_real_)
  }
  sum(v[present], na.rm = TRUE)
}

# The `covariates` of stepwise_pcv() and pcv_importance(): columns held as fixed effects
# in the null model and in every step, subset and bootstrap refit, so the attribution
# splits the PCV beyond them. The one refusal behind both entry points (the Shiny app
# reaches it through stepwise_pcv()). NULL or an empty vector means no covariates and
# returns NULL. A stratum dimension is refused: maihda() never holds one in its null
# model, and an auto-binned dimension would enter as a raw number instead of the tertile
# factor that defines the strata.
maihda_validate_pcv_covariates <- function(covariates, vars, outcome, context,
                                           strata_vars, fn) {
  if (is.null(covariates) || (is.character(covariates) && length(covariates) == 0L)) {
    return(NULL)
  }
  if (!is.character(covariates) || anyNA(covariates) || !all(nzchar(covariates))) {
    stop(fn, "(): 'covariates' must be a character vector of column names.",
         call. = FALSE)
  }
  if (anyDuplicated(covariates)) {
    stop(fn, "(): 'covariates' contains duplicated names: ",
         paste(unique(covariates[duplicated(covariates)]), collapse = ", "), ".",
         call. = FALSE)
  }
  in_vars <- intersect(covariates, vars)
  if (length(in_vars) > 0) {
    stop(fn, "(): ", paste(in_vars, collapse = ", "), " is in both 'vars' and ",
         "'covariates'. A variable is either attributed ('vars') or held in every ",
         "model ('covariates').", call. = FALSE)
  }
  if (outcome %in% covariates) {
    stop(fn, "(): the outcome ", outcome, " cannot be a covariate.", call. = FALSE)
  }
  if ("stratum" %in% covariates) {
    stop(fn, "(): 'stratum' cannot be a covariate; it is the random-effect grouping.",
         call. = FALSE)
  }
  in_context <- intersect(covariates, context)
  if (length(in_context) > 0) {
    stop(fn, "(): ", paste(in_context, collapse = ", "), " is a context column, a ",
         "random intercept in every model, and cannot also be a covariate.",
         call. = FALSE)
  }
  in_dims <- intersect(covariates, strata_vars)
  if (length(in_dims) > 0) {
    stop(fn, "(): ", paste(in_dims, collapse = ", "), " defines the strata and cannot ",
         "be a covariate. List it in 'vars' to attribute its share of the PCV.",
         call. = FALSE)
  }
  covariates
}

# Shared preamble for the model-series PCV attributions -- stepwise_pcv() and
# pcv_importance() -- extracted verbatim from stepwise_pcv() so the two entry
# points cannot drift on any of these semantics: input validation, the
# engine/family handshakes (sampling weights -> wemix, binary/ordered-factor
# auto-detection, ordinal -> clmm, the context x engine guard), the ONE shared
# complete-case analytic sample across every fit, and the reconstruction of
# auto-binned stratum dimensions so a dimension enters as its tertile factor
# rather than a raw linear term.
#
# `engine_missing`/`family_missing` carry the caller's missing() state (the
# auto-switch rules act only on unspecified arguments, and missing() cannot be
# forwarded through an ordinary argument); `fn` prefixes the messages/errors
# with the calling function's name and `what` names the statistic in the
# family auto-detection warnings ("the stepwise PCV" / "the PCV attribution").
#
# Returns list(data, model_terms, engine, family, context, sampling_weights,
# covariates): the filtered/augmented analytic data, the model terms aligned with
# `vars` (identical except that an auto-binned dimension is replaced by its
# reconstructed .maihda_dim_* factor), the resolved engine/family/context/weights to
# forward to every fit_maihda() call, and the covariates every model holds (NULL for
# none).
maihda_pcv_attribution_setup <- function(data, outcome, vars, engine, family,
                                         context, sampling_weights,
                                         engine_missing, family_missing,
                                         fn = "stepwise_pcv",
                                         what = "the stepwise PCV",
                                         covariates = NULL) {
  if (!"stratum" %in% names(data)) {
    stop("Variable 'stratum' not found in data. Please run make_strata() first.")
  }
  # Validate the higher-level context column(s) up front, mirroring fit_maihda()
  # (which each fit calls). The clash-with-stratum-dimension and
  # clash-with-fixed-part checks fire per-fit inside fit_maihda(); here we only
  # normalise and confirm existence so the context columns can join the shared
  # complete-case filter below (and every fit then holds the (1 | context) effect).
  context <- maihda_validate_context(context, data)
  covariates <- maihda_validate_pcv_covariates(covariates, vars, outcome, context,
                                               attr(data, "strata_vars"), fn)
  # Not evaluated when it was left out: the caller may have been given no engine either.
  if (!engine_missing) {
    engine <- maihda_plain_engine(engine)
  }
  # Sampling weights select the design-weighted engine, mirroring fit_maihda();
  # the weight column joins the complete-case filter below so all fits share one
  # analytic sample.
  if (!is.null(sampling_weights)) {
    sampling_weights <- maihda_validate_sampling_weights(sampling_weights, data)
    if (engine_missing) {
      engine <- "wemix"
      message(fn, "(): 'sampling_weights' supplied; using engine = \"wemix\" ",
              "(design-weighted pseudo-maximum-likelihood via WeMix).")
    } else if (identical(engine, "lme4")) {
      stop("Sampling weights are not supported by engine = \"lme4\" (lme4's ",
           "weights are precision weights, not sampling weights). Use ",
           "engine = \"wemix\" or \"brms\".", call. = FALSE)
    }
  }
  # An explicit NA level of the outcome, the stratum column, a context or a stratum
  # dimension is a missing value, as in fit_maihda(), so the complete-case filter
  # below drops those rows. A covariate keeps R's own coding.
  data <- maihda_na_levels_as_missing(
    data, c(outcome, "stratum", context, attr(data, "strata_vars")),
    paste0(fn, "()"))$data
  required_vars <- unique(c(outcome, "stratum", vars, covariates, context,
                            sampling_weights))
  missing_vars <- setdiff(required_vars, names(data))
  if (length(missing_vars) > 0) {
    stop("Variables not found in data: ", paste(missing_vars, collapse = ", "))
  }

  strata_info <- attr(data, "strata_info")
  strata_vars <- attr(data, "strata_vars")
  strata_sep <- attr(data, "strata_sep")
  strata_autobin_info <- attr(data, "strata_autobin_info")

  complete_idx <- stats::complete.cases(data[, required_vars, drop = FALSE])
  # The design-weighted (wemix) engine drops rows whose sampling weight is
  # non-finite or <= 0, not just NA (complete.cases only catches NA, so a 0, a
  # negative, or an Inf weight slips through). Exclude those rows from the ONE
  # shared analytic sample too, so family auto-detection and n_obs see exactly the
  # rows every fit will use -- otherwise a single zero-weight row carrying an
  # out-of-sample outcome value (e.g. a 2 in an otherwise binary column) flips the
  # detected family to Gaussian, and n_obs is inflated by rows no fit uses.
  if (!is.null(sampling_weights)) {
    complete_idx <- complete_idx &
      !is.na(maihda_sampling_weight_mask(data[[sampling_weights]]))
  }
  if (!any(complete_idx)) {
    stop("No complete cases remain after filtering outcome, stratum, and stepwise variables.")
  }
  if (!all(complete_idx)) {
    data <- data[complete_idx, , drop = FALSE]
    attr(data, "strata_info") <- strata_info
    attr(data, "strata_vars") <- strata_vars
    attr(data, "strata_sep") <- strata_sep
    attr(data, "strata_autobin_info") <- strata_autobin_info
  }
  # With no family given, an outcome with one value on these rows is refused before one
  # is chosen, as in fit_maihda().
  if (family_missing) {
    constant <- maihda_constant_value(data[[outcome]])
    if (!is.null(constant)) {
      stop(maihda_constant_outcome_message(outcome, constant), call. = FALSE)
    }
  }

  # Reconstruct auto-binned stratum dimensions so each fit enters the SAME tertile
  # factor that defines the strata (matching the adjusted model and core maihda()),
  # rather than a raw linear term for an auto-binned numeric dimension. The displayed
  # variable name stays the original; only the model term changes.
  model_terms <- vars
  if (length(vars) > 0 && !is.null(strata_autobin_info) &&
      length(strata_autobin_info) > 0 && any(vars %in% names(strata_autobin_info))) {
    adj <- maihda_adjusted_terms(vars, strata_autobin_info, data)
    data <- adj$data
    attr(data, "strata_info") <- strata_info
    attr(data, "strata_vars") <- strata_vars
    attr(data, "strata_sep") <- strata_sep
    attr(data, "strata_autobin_info") <- strata_autobin_info
    model_terms <- adj$terms
  }

  # Warn once, here in the shared preamble, if a numeric stratum dimension among
  # the attributed 'vars' will enter the (subset/step) models as a raw linear term
  # rather than categorical main effects -- the same guardrail maihda() emits at
  # its single entry point (see maihda_warn_linear_strata_dims()). Without this,
  # pcv_importance()/stepwise_pcv() built the same linear-term models silently,
  # while maihda() warned. Restricted to intersect(strata_vars, vars): a numeric
  # dimension that is not being attributed never enters a fixed term, and a numeric
  # covariate that is not a stratum dimension is expected to be continuous. Auto-
  # binned dimensions are excluded by the helper (they enter as the tertile factor).
  maihda_warn_linear_strata_dims(intersect(strata_vars, vars), strata_autobin_info,
                                 data, fn = fn)

  # Auto-detect a binary outcome when family is left at the default, mirroring
  # fit_maihda()/maihda(). Otherwise a binary outcome would silently be fit on the
  # Gaussian (linear) scale for numeric 0/1, or error for a factor. An ordered
  # factor likewise selects the cumulative (ordinal) model.
  if (family_missing && maihda_is_binary_vector(data[[outcome]])) {
    warning("The outcome variable appears to be binary. Using family = 'binomial' ",
            "for ", what, ". Specify family = 'gaussian' explicitly for a ",
            "linear probability model.", call. = FALSE)
    family <- "binomial"
  } else if (family_missing && is.ordered(data[[outcome]]) &&
             nlevels(droplevels(data[[outcome]])) >= 3) {
    warning("The outcome variable is an ordered factor. Using the cumulative ",
            "(ordinal) model, family = 'ordinal', for ", what, ".",
            call. = FALSE)
    family <- "ordinal"
  }

  # Ordinal family <-> engine handshake, mirroring fit_maihda(): the per-fit
  # calls receive 'engine' explicitly, so fit_maihda()'s own auto-switch could
  # never fire through them.
  if (maihda_family_is_ordinal(
    if (is.function(family)) tryCatch(family(), error = function(e) NULL) else family
  )) {
    if (engine_missing && is.null(sampling_weights)) {
      engine <- "ordinal"
      message(fn, "(): ordinal (cumulative) family; using engine = ",
              "\"ordinal\" (ordinal::clmm).")
    } else if (identical(engine, "lme4")) {
      stop("lme4 cannot fit a cumulative (ordinal) model. Use engine = ",
           "\"ordinal\" (ordinal::clmm, the default for this family) or ",
           "engine = \"brms\" (brms::cumulative).", call. = FALSE)
    }
  }

  # Context is a crossed random effect, which the design-weighted (wemix) and
  # cumulative (ordinal) engines cannot fit -- mirroring fit_maihda()'s guards
  # (which each fit would otherwise hit at the null model). Checked on the RESOLVED
  # engine, so a valid context + sampling_weights + engine = "brms" still passes.
  if (!is.null(context) && engine %in% c("wemix", "ordinal")) {
    stop(fn, "(): engine = \"", engine, "\" does not support 'context' ",
         "(it fits no crossed random effects). Use engine = \"lme4\" or ",
         "\"brms\" for a contextual cross-classified analysis.", call. = FALSE)
  }

  list(data = data, model_terms = model_terms, engine = engine, family = family,
       context = context, sampling_weights = sampling_weights,
       covariates = covariates)
}

# The subject of the degenerate-null stop: the null model holds the covariates, which
# may be what absorbed the between-stratum variance.
maihda_pcv_null_subject <- function(covariates) {
  if (length(covariates) == 0L) {
    return("the null model")
  }
  paste0("the null model (with the covariates ", paste(covariates, collapse = ", "), ")")
}

#' Stepwise Proportional Change in Variance (PCV)
#'
#' @description
#' Estimates the proportional change in variance (PCV) sequentially by fitting
#' intermediate (partially-adjusted) models, adding each predictor one-by-one. The
#' step-specific PCV is the change in between-stratum variance contributed by a
#' predictor \emph{given the variables already in the model}. Because the steps are
#' sequential it is order-dependent: it reflects each variable's marginal,
#' model-dependent change, not an order-invariant \dQuote{unique} contribution.
#'
#' @param data Data frame with observations. Ensure \code{\link{make_strata}} was
#'   run first so the \code{stratum} variable exists. An explicit \code{NA} level of
#'   the outcome, \code{stratum}, a stratum dimension or \code{context} is a missing
#'   value, as in \code{\link{fit_maihda}}.
#' @param outcome Character string; the dependent variable.
#' @param vars Character vector; predictors (strata groupings & covariates) to
#'   add sequentially to the model.
#' @param engine Modeling engine ("lme4", "brms", "wemix", or "ordinal"). Default
#'   is "lme4"; switches to "wemix" automatically when \code{sampling_weights} is
#'   supplied, and to "ordinal" for an ordinal family or ordered-factor outcome.
#' @param family Error distribution and link function. Default is "gaussian". Left
#'   unspecified, it is chosen from the outcome as in \code{\link{fit_maihda}}, and an
#'   outcome with one value on every row the models fit is an error: no model of it
#'   can be estimated.
#' @param context Optional character vector naming one or more higher-level
#'   \emph{context} columns in \code{data} (e.g. \code{"school"}, \code{"region"}),
#'   forwarded to every step's \code{\link{fit_maihda}} call so that each model
#'   carries a crossed contextual random intercept, \code{(1 | context)}, alongside
#'   the intersectional stratum effect -- the stepwise analogue of
#'   \code{maihda(context = )} (the literature's contextual cross-classified MAIHDA).
#'   The reported \code{Step_PCV} / \code{Total_PCV} are then the between-stratum PCV
#'   \strong{net of} the context (the context intercept is held in the null model and
#'   every step, so the stratum variance is isolated from it), and an extra
#'   \code{Context_Variance} column reports the between-context variance held at each
#'   step. Context columns join the complete-case filter so every step shares one
#'   analytic sample. A context variable may not be a stratum dimension, \code{"stratum"}
#'   itself, or one of \code{vars}. Supported by the \code{lme4} and \code{brms} engines
#'   only (\code{wemix} and \code{ordinal} fit no crossed random effects). See
#'   \code{\link{fit_maihda}} for the full contextual-model semantics. Default
#'   \code{NULL} (no context).
#' @param sampling_weights Optional name of a sampling-weight column for
#'   design-weighted stepwise fits; see \code{\link{fit_maihda}}. The weight
#'   column joins the complete-case filter so every step uses the same analytic
#'   sample.
#' @param estimation Variance-estimation basis for the between-stratum variances
#'   compared across steps, \code{"fitted"} (default) or \code{"ML"}; see
#'   \code{\link{calculate_pcv}}. Affects Gaussian \code{lmer} fits only.
#' @param covariates Optional character vector of columns held as fixed effects in the
#'   null model and in every step, such as survey country and sector in a pooled
#'   analysis. They are never added as steps: \code{Step_PCV} and \code{Total_PCV} are
#'   then changes in the between-stratum variance left after the covariates. With the
#'   stratum dimensions as \code{vars} and the covariates of a \code{\link{maihda}}
#'   formula here (and the same \code{context}, \code{sampling_weights} and
#'   \code{estimation}), the last \code{Total_PCV} is the PCV that \code{maihda()}
#'   reports (on brms, up to the Monte Carlo error of separate Stan runs). A covariate
#'   may not be one of \code{vars}, the outcome, a \code{context} column or one of the
#'   dimensions \code{\link{make_strata}} built the strata from. Default \code{NULL}
#'   (none).
#'
#' @return A data.frame (class \code{maihda_stepwise}) showing the sequential
#'   models, the between-stratum variance at each step, and both the step-specific
#'   and total PCV. For a \strong{binary} (binomial/Bernoulli) outcome it also carries
#'   the discriminatory-accuracy trajectory: \code{AUC} (the C-statistic of each
#'   step's model -- step 0 is the strata-only discriminatory accuracy),
#'   \code{Step_AUC} and \code{Total_AUC} (the \emph{absolute} change in AUC,
#'   delta-AUC, versus the previous step and versus the null), and \code{MOR} (the
#'   Median Odds Ratio, logit link only). These columns are absent for non-binary
#'   outcomes. When \code{context} is supplied, a \code{Context_Variance} column
#'   reports the between-context variance held at each step (for a \code{brms} fit the
#'   posterior median of each context's variance, summed over the contexts;
#'   \code{Variance} is a posterior median too). For a binary
#'   outcome the discriminatory-accuracy trajectory is still reported alongside it: the
#'   \code{AUC} and \code{MOR} are the intersectional-scope (between-stratum)
#'   quantities -- the concordance of the fixed effects plus the stratum interaction,
#'   \emph{excluding} the context random effect -- so they carry the same
#'   net-of-context scope as the \code{Step_PCV} / \code{Total_PCV} columns, exactly
#'   as \code{\link{summary.maihda_model}} reports the intersectional-scope AUC for a
#'   contextual fit.
#'
#'   The variance-estimation basis chosen by \code{estimation} is recorded as an
#'   \code{"estimation"} attribute on the returned table; the basis actually used is
#'   recorded as \code{"estimation_used"} (\code{"mixed"} when \code{estimation = "ML"}
#'   but a step's ML refit was skipped at the boundary, leaving it on REML). Both are
#'   shown by \code{print()}. An \code{"ml_variances"} attribute is \code{TRUE} when the
#'   compared variances are maximum-likelihood estimates (\code{glmer}, wemix or
#'   ordinal fits, or \code{lmer} fits refitted by maximum likelihood); \code{print()}
#'   notes it under the default \code{estimation}, as \code{\link{calculate_pcv}} does.
#'   With \code{engine = "lme4"} and an \pkg{lme4} older than 2.1-0, a Gamma, an inverse
#'   Gaussian or a non-identity Gaussian model gives a warning that the PCV can be far off
#'   (see \code{\link{calculate_pcv}}), which \code{print()} repeats, and a
#'   \code{"dispersion_fixed"} attribute that is \code{TRUE}.
#'
#'   \code{Step_PCV} is \code{NA} for any step whose \emph{preceding} model has a
#'   between-stratum variance at the singularity boundary: that variance is the step's
#'   denominator, and at the boundary it carries only optimizer noise, so the ratio is
#'   undefined rather than small. Those steps are listed in an
#'   \code{"undefined_step_pcv"} attribute and noted by \code{print()}. \code{Total_PCV}
#'   is unaffected, since it divides by the null model's variance.
#'
#'   With \code{covariates}, every model holds them, step 0 included: its
#'   \code{Added_Variable} reads \code{"None (covariates: ...)"} and, for a binary
#'   outcome, its \code{AUC} is that of the covariates and the strata together. A
#'   \code{"covariates"} attribute names them, and \code{print()} lists them.
#'
#' @details
#' All models are fit on the complete cases for \code{outcome}, \code{stratum}, all
#' variables in \code{vars} and \code{covariates}, any \code{context} column and the
#' \code{sampling_weights} column, so that each sequential variance comparison uses
#' the same analytic sample.
#'
#' For a binary (or ordinal) outcome the sequential between-stratum variances
#' live on the latent scale, whose level-1 variance is fixed by the link: a step
#' that adds an \emph{individual-level} variable (one varying within strata)
#' rescales the latent metric itself, so its \code{Step_PCV} mixes explained
#' variance with rescaling and can be understated or negative on that account --
#' see the \dQuote{Latent-scale families and rescaling} note in
#' \code{\link{calculate_pcv}}. Steps that add a stratum-constant dimension are
#' largely unaffected.
#'
#' For a binary outcome the table additionally tracks discriminatory accuracy
#' (Merlo et al. 2016): \code{AUC} is each model's C-statistic and \code{Step_AUC} /
#' \code{Total_AUC} are its \emph{absolute} change (delta-AUC), in contrast to the
#' \emph{proportional} \code{Step_PCV} / \code{Total_PCV}. The \code{MOR} is reported
#' for the logit link (\code{NA} otherwise) and is a monotone transform of the
#' between-stratum variance already in \code{Variance}. For a
#' design-weighted fit (\code{sampling_weights}) the AUC is the design-weighted
#' (population) C-statistic.
#' Reuses \code{\link{maihda_discriminatory_accuracy}} on each step's fitted model, so
#' no additional models are fit. Note that adding a \emph{stratum-defining} dimension
#' (one already encoded by the strata) typically leaves the AUC essentially unchanged:
#' it re-partitions the between-stratum variance (so the PCV and MOR move) but not the
#' per-stratum predicted ranking the rank-based AUC depends on. The AUC trajectory is
#' therefore most informative for individual-level covariates that vary \emph{within}
#' strata.
#'
#' @references
#' Merlo, J., Wagner, P., Ghith, N., & Leckie, G. (2016). An original stepwise
#' multilevel logistic regression analysis of discriminatory accuracy: the case of
#' neighbourhoods and health. \emph{PLOS ONE}, 11(4), e0153778.
#'
#' @examples
#' \donttest{
#' strata_result <- make_strata(maihda_sim_data, c("gender", "race"))
#' stepwise_pcv(strata_result$data, "health_outcome", c("gender", "race", "age"))
#'
#' # Age held in every model: the steps add the dimensions only, and the last
#' # Total_PCV is the PCV of maihda(health_outcome ~ age + (1 | gender:race), ...)
#' stepwise_pcv(strata_result$data, "health_outcome", c("gender", "race"),
#'              covariates = "age")
#'
#' # Contextual cross-classified stepwise PCV: strata crossed with a higher-level
#' # context (country). Step_PCV / Total_PCV are then net of the country intercept,
#' # and a Context_Variance column reports the between-country variance per step.
#' cc <- make_strata(maihda_country_data, c("gender", "ses"))
#' stepwise_pcv(cc$data, "math", c("gender", "ses"), context = "country")
#' }
#'
#' @export
stepwise_pcv <- function(data, outcome, vars, engine = "lme4", family = "gaussian",
                         context = NULL, sampling_weights = NULL,
                         estimation = c("fitted", "ML"), covariates = NULL) {
  estimation <- match.arg(estimation)

  setup <- maihda_pcv_attribution_setup(
    data, outcome, vars, engine = engine, family = family, context = context,
    sampling_weights = sampling_weights,
    engine_missing = missing(engine), family_missing = missing(family),
    fn = "stepwise_pcv", what = "the stepwise PCV", covariates = covariates
  )
  data <- setup$data
  model_terms <- setup$model_terms
  engine <- setup$engine
  family <- setup$family
  context <- setup$context
  sampling_weights <- setup$sampling_weights
  # Held as fixed effects in the null model and every step, ahead of the steps' terms
  # (the order maihda() writes its adjusted model in).
  covariates <- setup$covariates

  results <- data.frame(
    Step = integer(length(vars) + 1),
    Model = character(length(vars) + 1),
    Added_Variable = character(length(vars) + 1),
    Variance = numeric(length(vars) + 1),
    Step_PCV = numeric(length(vars) + 1),
    Total_PCV = numeric(length(vars) + 1),
    stringsAsFactors = FALSE
  )

  # Model 0: Null Model. Each step compares the stratum variance across models that
  # differ in fixed effects, so apply the requested variance-estimation basis first
  # (estimation = "ML" refits a REML lmer fit with ML; "fitted", the default, keeps
  # it -- see calculate_pcv()); a no-op for glmer/wemix/ordinal binary fits used for
  # the DA trajectory below. The PCV reads no level-1 variance, so fit_maihda()'s note
  # that a family has no VPC is left out.
  null_fmla <- maihda_formula_with_stratum(outcome, as.character(covariates))
  null_mod <- maihda_pcv_apply_estimation(
    maihda_without_vpc_note(
      fit_maihda(null_fmla, data, engine = engine,
                 family = family, context = context,
                 sampling_weights = sampling_weights)), estimation)
  null_var <- maihda_pcv_between_variance(null_mod)
  # Track whether any model kept its REML fit because an ML refit was skipped at the
  # boundary or FAILED (see maihda_pcv_refit_ml()); under estimation = "ML" either makes
  # the series' basis "mixed", not pure ML. (A boundary NULL hard-stops just below, so in
  # practice this is driven by the step models.)
  ml_refit_skipped <- isTRUE(null_mod$ml_refit_skipped_boundary)
  ml_refit_failed_any <- isTRUE(null_mod$ml_refit_failed)
  # Whether the compared variances are maximum-likelihood estimates, as calculate_pcv()
  # records it, so print() can say so.
  ml_variances <- maihda_pcv_ml_variances(null_mod)
  # Every model here is fitted by the lme4 loaded, under one family, so the null model tells
  # whether their variances were estimated with the dispersion held at 1.
  dispersion_fixed <- maihda_glmer_dispersion_fixed(null_mod$model)

  # Every Total_PCV divides by null_var and the first Step_PCV divides by it too,
  # so a boundary-level (effectively singular) null variance -- a strictly
  # positive value like 1.56e-17 that passes a plain > 0 test -- makes those
  # ratios meaningless (e.g. a spurious 100% or a huge negative PCV). Reject it
  # up front with the same lme4 singularity guard calculate_pcv() applies to its
  # reference model, rather than tabulating a degenerate denominator.
  if (maihda_pcv_null_at_boundary(null_mod)) {
    maihda_pcv_degenerate_null_stop(maihda_pcv_null_subject(covariates), dispersion_fixed,
                                    "stepwise_pcv")
  }

  # Discriminatory-accuracy trajectory (binary outcomes only): read the AUC and MOR
  # off each step's already-fitted model, so no extra fits are needed. Whether it
  # applies is decided once from the null fit's resolved family; the vectors stay NA
  # (and the columns are dropped) for any other family, so the non-binomial table is
  # byte-for-byte unchanged. maihda_discriminatory_accuracy() already handles
  # aggregated-binomial, design-weighted (wemix) AUC and the logit-only MOR gate, so a
  # design-weighted stepwise yields the design-weighted AUC here too.
  #
  # Reported for a CONTEXTUAL fit (context = ) too, matching summary.maihda_model():
  # maihda_discriminatory_accuracy()'s headline AUC is the intersectional-SCOPE
  # concordance (fixed effects + the stratum interaction, EXCLUDING the context
  # random effect), and the MOR is likewise the between-stratum quantity, so both
  # share the scope of the net-of-context Step_PCV/Total_PCV columns here. (An
  # earlier AUC implementation used the full, context-including predictions, which
  # this branch was gated to suppress; that gate is now obsolete.)
  da_applies <- isTRUE(maihda_model_family_name(null_mod) %in%
                       c("binomial", "bernoulli"))
  auc_vec <- rep(NA_real_, length(vars) + 1)
  mor_vec <- rep(NA_real_, length(vars) + 1)
  read_da <- function(m) {
    da <- tryCatch(maihda_discriminatory_accuracy(m), error = function(e) NULL)
    if (is.null(da)) c(NA_real_, NA_real_) else c(da$auc, da$mor)
  }
  if (da_applies) {
    da0 <- read_da(null_mod)
    auc_vec[1] <- da0[1]
    mor_vec[1] <- da0[2]
  }

  # Between-context variance trajectory (only when context = is supplied): the
  # crossed contextual random intercept held in every model, read from the same
  # (ML-refit, for lme4) fit used for the stratum variance. Surfaced as the
  # Context_Variance column so the context share is visible alongside the
  # net-of-context stratum PCV. NA (and the column dropped) otherwise, so the
  # non-contextual table is byte-for-byte unchanged.
  ctx_var_vec <- rep(NA_real_, length(vars) + 1)
  if (!is.null(context)) {
    ctx_var_vec[1] <- maihda_stepwise_context_variance(null_mod, context)
  }

  results[1, ] <- list(
    Step = 0,
    Model = "Null Model",
    Added_Variable = if (length(covariates) > 0) {
      paste0("None (covariates: ", paste(covariates, collapse = ", "), ")")
    } else {
      "None (Intercept only)"
    },
    Variance = null_var,
    Step_PCV = 0,
    Total_PCV = 0
  )

  prev_var <- null_var

  # Sequentially add variables (using the reconstructed model term for any auto-binned
  # dimension, while reporting the original variable name in the table).
  current_terms <- character(0)
  # Steps whose adjusted between-stratum variance sits on the singularity boundary:
  # their Total_PCV saturates near 100% as an artefact of a singular fit, not genuine
  # attenuation (the same status calculate_pcv() flags for its adjusted model2).
  boundary_steps <- character(0)
  # Steps whose Step_PCV is left NA because the PREVIOUS model -- their denominator --
  # was itself at the boundary (see the gate below).
  undefined_step_pcv <- character(0)
  # The null model is hard-stopped at the boundary above, so the first step always
  # divides by a healthy denominator; only a later step can inherit a degenerate one.
  prev_at_boundary <- FALSE

  for (i in seq_along(vars)) {
    current_terms <- c(current_terms, model_terms[i])

    fmla <- maihda_formula_with_stratum(outcome, c(covariates, current_terms))
    mod <- maihda_pcv_apply_estimation(
      maihda_without_vpc_note(
        fit_maihda(fmla, data, engine = engine,
                   family = family, context = context,
                   sampling_weights = sampling_weights)), estimation)

    curr_var <- maihda_pcv_between_variance(mod)
    if (isTRUE(mod$ml_refit_skipped_boundary)) ml_refit_skipped <- TRUE
    if (isTRUE(mod$ml_refit_failed)) ml_refit_failed_any <- TRUE
    if (maihda_pcv_ml_variances(mod)) ml_variances <- TRUE
    curr_at_boundary <- maihda_pcv_null_at_boundary(mod)
    if (curr_at_boundary) {
      boundary_steps <- c(boundary_steps, vars[i])
    }

    if (da_applies) {
      dai <- read_da(mod)
      auc_vec[i + 1] <- dai[1]
      mor_vec[i + 1] <- dai[2]
    }

    if (!is.null(context)) {
      ctx_var_vec[i + 1] <- maihda_stepwise_context_variance(mod, context)
    }

    # Step_PCV divides by the PREVIOUS step's variance, so once that model sits on the
    # singularity boundary the ratio is built from two optimizer artefacts rather than
    # from any attenuation. lme4 usually returns an exact zero there (which prev_var > 0
    # already catches), but the wemix and ordinal optimizers return a tiny POSITIVE
    # value that passes it -- a 1.4e-21 -> 4.0e-16 wemix pair reports a Step_PCV of
    # -276564 (-27656406%) -- so the boundary flag, not the sign, has to gate this.
    # Total_PCV is unaffected: its denominator is the null variance, kept healthy by
    # the hard stop above, so it stays available for every step.
    if (prev_at_boundary) undefined_step_pcv <- c(undefined_step_pcv, vars[i])
    step_pcv <- if (!prev_at_boundary && prev_var > 0) {
      (prev_var - curr_var) / prev_var
    } else {
      NA_real_
    }
    total_pcv <- if (null_var > 0) (null_var - curr_var) / null_var else NA

    results[i + 1, ] <- list(
      Step = i,
      Model = sprintf("Model %d", i),
      Added_Variable = vars[i],
      Variance = curr_var,
      Step_PCV = step_pcv,
      Total_PCV = total_pcv
    )

    prev_var <- curr_var
    prev_at_boundary <- curr_at_boundary
  }

  # A singular (boundary) adjusted fit at some step makes that step's Total_PCV read as
  # ~100% explained though it is a boundary artefact, not genuine attenuation. This is
  # the COMMON case for additive strata (the full additive model leaves ~0 interaction
  # variance), so it is recorded as a silent status attribute (boundary_steps, set at
  # the end -- after the column edits below, which use `[` and would drop it) for
  # programmatic inspection and the print method, NOT raised as a per-call warning.

  # Attach the discriminatory-accuracy trajectory as extra columns only for a binary
  # outcome (so the gaussian/poisson/ordinal table is unchanged). Step_AUC / Total_AUC
  # are ABSOLUTE changes in AUC (delta-AUC) -- versus the previous step and versus the
  # null -- unlike the PROPORTIONAL Step_PCV / Total_PCV; the null row anchors both at 0.
  if (da_applies) {
    results$AUC <- auc_vec
    results$Step_AUC <- c(0, diff(auc_vec))
    results$Total_AUC <- auc_vec - auc_vec[1]
    results$MOR <- mor_vec
  }

  # Attach the between-context variance held in every model as an extra column, only
  # when context = was supplied (so the non-contextual table is unchanged). Placed
  # next to the net-of-context stratum Variance so the partition reads together.
  # A contextual fit never carries the AUC columns above (da_applies is FALSE when
  # context is set), so the column set here is exactly the PCV trajectory plus this.
  if (!is.null(context)) {
    results$Context_Variance <- ctx_var_vec
    base_cols <- setdiff(names(results), "Context_Variance")
    results <- results[append(base_cols, "Context_Variance",
                              after = match("Variance", base_cols))]
  }

  # Record the variance-estimation basis used for every step's PCV so a serialized
  # table keeps this (statistically material) provenance, mirroring the
  # $estimation element on a calculate_pcv() result.
  attr(results, "estimation") <- estimation
  attr(results, "estimation_used") <- maihda_pcv_estimation_used(
    estimation, ml_refit_skipped || ml_refit_failed_any, engine = engine)
  attr(results, "ml_variances") <- ml_variances
  attr(results, "boundary_steps") <- boundary_steps
  attr(results, "undefined_step_pcv") <- undefined_step_pcv
  # Set only when covariates are held, so a table without them carries no such attribute.
  attr(results, "covariates") <- covariates
  # Likewise set only where it holds.
  if (dispersion_fixed) {
    attr(results, "dispersion_fixed") <- TRUE
    warning(maihda_pcv_dispersion_text("stepwise_pcv"), call. = FALSE)
  }
  class(results) <- c("maihda_stepwise", "data.frame")
  return(results)
}

#' Print a stepwise MAIHDA table
#'
#' @param x A \code{maihda_stepwise} object from \code{\link{stepwise_pcv}}.
#' @param ... Additional arguments (not used).
#' @return Invisibly, \code{x}.
#' @export
print.maihda_stepwise <- function(x, ...) {
  print(as.data.frame(x), row.names = FALSE, digits = 4)
  covs <- attr(x, "covariates")
  if (length(covs) > 0) {
    cat(maihda_palette()$muted(sprintf(paste0(
        "\nCovariates held in every model, the null included: %s.\n",
        "Step_PCV / Total_PCV are changes in the between-stratum variance left after them.\n"),
        paste(covs, collapse = ", "))))
  }
  if (all(c("AUC", "Step_AUC", "Total_AUC") %in% names(x))) {
    cat(maihda_palette()$muted(paste0(
        "\nStep_PCV / Total_PCV are proportional changes in between-stratum variance;\n",
        "Step_AUC / Total_AUC are absolute changes in AUC (delta-AUC). MOR is the\n",
        "median odds ratio (logit link only).\n")))
  }
  if ("Context_Variance" %in% names(x)) {
    cat(maihda_palette()$muted(paste0(
        "\nStep_PCV / Total_PCV are the between-stratum PCV NET OF the context random\n",
        "intercept held in every model; Context_Variance is that (summed)\n",
        "between-context variance at each step.\n")))
  }
  basis <- maihda_pcv_series_basis(x)
  if (!is.null(basis)) {
    cat(maihda_palette()$muted(sprintf("\nVariance basis: %s\n",
      maihda_pcv_result_basis_label(basis))))
    # stepwise_pcv() takes no estimation = "REML", so the note does not name it.
    if (maihda_pcv_show_ml_note(basis)) {
      cat(maihda_palette()$muted(maihda_pcv_ml_note()))
    }
  }
  if (isTRUE(attr(x, "dispersion_fixed"))) {
    cat(maihda_palette()$warn(maihda_pcv_dispersion_note("stepwise_pcv")))
  }
  bstep <- attr(x, "boundary_steps")
  if (length(bstep) > 0) {
    cat(maihda_palette()$muted(sprintf(paste0(
      "\nNote: the between-stratum variance is at the singularity boundary (a singular\n",
      "fit) after adding: %s, so the corresponding Total_PCV is pinned near 100%%. This is\n",
      "consistent with genuinely additive strata (no interaction beyond the main effects)\n",
      "as well as a degenerate fit; the two cannot be told apart.\n"),
      paste(bstep, collapse = ", "))))
  }
  ustep <- attr(x, "undefined_step_pcv")
  if (length(ustep) > 0) {
    cat(maihda_palette()$muted(sprintf(paste0(
      "\nNote: Step_PCV is NA after adding: %s. Each of these steps is measured against\n",
      "a preceding model whose between-stratum variance is at the singularity boundary,\n",
      "so the denominator carries only optimizer noise and the step ratio is undefined.\n",
      "Total_PCV is unaffected -- it divides by the null model's variance.\n"),
      paste(ustep, collapse = ", "))))
  }
  invisible(x)
}
