# Information criteria for MAIHDA models, for comparing model structures.
#
# The VPC/PCV answer "how much intersectional inequality is there", but choosing
# between alternative model STRUCTURES (which covariates, which strata dimensions,
# Gaussian vs ordinal, ...) is a relative-fit question that the variance summaries
# do not address. This file surfaces the standard fit criteria for each engine:
# AIC / BIC for the likelihood engines (lme4, ordinal::clmm) and the Bayesian
# WAIC / LOOIC for brms. They are wired into compare_maihda() and available
# directly via maihda_ic().

#' Information criteria for MAIHDA models
#'
#' @description
#' Reports the relative-fit information criteria for one or more MAIHDA models, to
#' help choose between model \emph{structures} (different covariate sets, strata
#' definitions, or families) -- a question the VPC/ICC and PCV do not address. The
#' criteria reported depend on the engine: \strong{AIC} and \strong{BIC} for the
#' likelihood engines (\code{lme4}, and \code{ordinal::clmm}), and the Bayesian
#' \strong{WAIC} and \strong{LOOIC} (leave-one-out information criterion) for
#' \code{brms}. Lower is better for all four.
#'
#' @details
#' \strong{REML vs ML.} \code{lmer} fits Gaussian models by REML by default, and a
#' REML log-likelihood (hence its AIC/BIC) is \emph{not} comparable across models
#' with different fixed effects -- exactly the canonical MAIHDA null-vs-adjusted
#' comparison. When more than one model is supplied, \code{maihda_ic()} therefore
#' refits any REML \code{lmer} model with maximum likelihood
#' (\code{\link[lme4]{refitML}}) before computing AIC/BIC, matching the behaviour of
#' \code{anova()} on \code{lme4} models; the \code{estimator} column records when
#' this happened. Where \code{lme4}'s optimiser ends that refit with an exit code,
#' as it can at a between-stratum variance of zero while standing at the maximum,
#' the model is refitted once more by \code{lmer}'s default optimiser, and that
#' refit is used when its deviance is lower by more than 1e-4; \code{lme4}'s
#' warning is passed on only when the second refit ends with a code as well or
#' fails. A model with a random slope, a longitudinal model included, is also
#' fitted by maximum likelihood from its own call, as \code{\link{fit_maihda}}
#' fits it, and that fit is used when its deviance is lower than the refit's by
#' more than 1e-4: with a slope on a covariate far from zero or in large units,
#' such as an age, a calendar year or an income, \code{lme4}'s refit can end far
#' above the maximum without a warning. This takes about as long as fitting the
#' model did. For a single model the criterion is reported as fitted (the
#' \code{estimator} column then reads \code{"REML"}).
#'
#' \strong{Comparability.} Like the VPC, information criteria are only comparable
#' across models fitted to the \emph{same} analytic sample (same rows and outcome)
#' with the \emph{same} weights -- prior (precision) weights and sampling
#' (design) weights each change which likelihood, or pseudo-likelihood, is being
#' maximised, so the criteria of a weighted and an unweighted fit of the identical
#' model are not on a common scale. Unlike the VPC and PCV, they do not always need
#' the same family: a criterion compares log-likelihoods of the same observations,
#' so Poisson and negative-binomial fits of the same counts are comparable, as are
#' binomial or cumulative (ordinal) fits that differ in their link, and a delta is
#' reported for them. Any other change of family or link withholds it -- a Gaussian
#' vs a Poisson fit compares a density with a probability, and the continuous
#' families are compared only within the same family and link. Criteria are never
#' comparable between the likelihood engines and \code{brms} (AIC/BIC vs
#' WAIC/LOOIC are different scales). When the supplied models differ in any of
#' these respects \code{maihda_ic()} warns and omits the \code{delta} column,
#' still reporting each model's own criteria.
#'
#' \strong{Parameter count.} \code{df} counts the estimated parameters. A
#' negative-binomial \code{lme4} fit with a fixed \code{theta}
#' (\code{family = MASS::negative.binomial(theta)}) therefore has one fewer than
#' \code{lme4}'s own count, which includes theta for every negative-binomial
#' family, so its \code{AIC} is 2 and its \code{BIC} \code{log(n)} below
#' \code{AIC()} and \code{BIC()} on the fitted model; \code{glm()} counts that
#' family the same way. A \code{family = "negbinomial"} fit estimates theta and
#' counts it.
#'
#' \strong{lme4 GLMM likelihoods.} The criteria of a quadrature fit (\code{nAGQ > 1})
#' are the complete likelihood and compare with a Laplace fit's: where \code{lme4}'s
#' \code{logLik()} of such a fit leaves out the saturated log-likelihood,
#' \code{maihda_ic()} adds it back. A \code{glmer} fit of a family with a scale
#' parameter -- a Gaussian with a non-identity link, Gamma, inverse Gaussian -- reports
#' \code{NA} criteria (estimator \code{"ML (glmer scale family: no likelihood)"}):
#' \code{lme4}'s \code{logLik()} for those families is not the marginal likelihood, and
#' on test fits it exceeded the largest value that likelihood attains.
#'
#' \strong{Predictive target of the Bayesian criteria.} \code{brms::waic()} and
#' \code{brms::loo()} are computed from pointwise log-likelihoods
#' \emph{conditional on the fitted random effects}, so WAIC/LOOIC assess
#' prediction of new observations \emph{within the strata (and persons or
#' contexts) already represented in the data} -- not performance for a new,
#' unseen intersectional stratum. Choosing between strata definitions on LOOIC
#' therefore compares conditional predictive fit; generalisation to new strata
#' is a leave-one-group-out cross-validation question (e.g.
#' \code{brms::kfold()} with \code{group = "stratum"}), which this package does
#' not wrap. AIC/BIC for the likelihood engines are instead computed from the
#' \emph{marginal} likelihood (random effects integrated out) -- a further
#' reason the likelihood and Bayesian criteria are never comparable with each
#' other.
#'
#' \strong{Design-weighted fits.} For the \code{wemix} (design-weighted) engine the
#' criteria are reported as \code{NA}: a pseudo-likelihood with sampling weights does
#' not define a standard AIC/BIC. A \code{brms} fit with \code{sampling_weights} is
#' treated the same way: its sampling weights enter as likelihood weights, giving a
#' pseudo-posterior whose weighted pointwise log-likelihoods are not log predictive
#' densities, so WAIC/LOOIC are likewise reported as \code{NA} (the
#' \code{estimator} column reads \code{"Bayesian (weighted pseudo-posterior)"}).
#'
#' \strong{Criteria that brms cannot compute.} \code{brms::waic()} and
#' \code{brms::loo()} need the \code{digest} package, which \code{brms} suggests
#' and does not require, so a library can hold \code{brms} without it. When
#' \code{brms} stops on a criterion, for that or any other reason, the criterion is
#' \code{NA} for that model and \code{maihda_ic()} issues one warning that names
#' the criteria and the models concerned and quotes the error.
#'
#' @param ... One or more \code{maihda_model} objects (from \code{\link{fit_maihda}})
#'   or \code{maihda_analysis} objects (from \code{\link{maihda}}). A
#'   \code{maihda_analysis} contributes its null model and, when present, its
#'   adjusted model as separate rows.
#' @param model_names Optional character vector of names, one per \code{...}
#'   argument. A \code{maihda_analysis} argument's null/adjusted rows are suffixed
#'   from its name.
#'
#' @return A \code{data.frame} of class \code{maihda_ic} with one row per model and
#'   the columns that apply: \code{model}, \code{n} (analytic sample size),
#'   \code{estimator}, \code{df} (number of parameters; likelihood engines),
#'   \code{logLik}, \code{AIC}, \code{BIC} (likelihood engines), \code{WAIC},
#'   \code{LOOIC} (brms), and -- when more than one model is supplied -- \code{delta}
#'   (the difference from the best model on the primary criterion: AIC for the
#'   likelihood engines, LOOIC for brms). Columns that are entirely \code{NA} across
#'   the supplied models are dropped.
#'
#' @seealso \code{\link{compare_maihda}}, which reports these criteria alongside the
#'   VPC/ICC, and \code{\link{calculate_pcv}} for the variance decomposition.
#'
#' @examples
#' \donttest{
#' strata <- make_strata(maihda_sim_data, vars = c("gender", "race"))
#' null_model <- fit_maihda(health_outcome ~ 1 + (1 | stratum), data = strata$data)
#' adj_model  <- fit_maihda(health_outcome ~ age + (1 | stratum), data = strata$data)
#'
#' # AIC/BIC for two nested structures (REML lmer fits are ML-refitted first)
#' maihda_ic(null_model, adj_model, model_names = c("Null", "Adjusted"))
#'
#' # Or straight from a one-call maihda() analysis (null + adjusted rows)
#' a <- maihda(health_outcome ~ age + gender + race + (1 | gender:race),
#'             data = maihda_sim_data)
#' maihda_ic(a)
#' }
#'
#' @export
#' @importFrom stats AIC BIC logLik
maihda_ic <- function(..., model_names = NULL) {
  args <- list(...)
  if (length(args) == 0) {
    stop("maihda_ic() needs at least one maihda_model or maihda_analysis object.",
         call. = FALSE)
  }

  # Default per-argument names; a maihda_analysis expands to Null/Adjusted rows
  # below, suffixed from the argument's name.
  if (is.null(model_names)) {
    model_names <- paste0("Model", seq_along(args))
  } else if (length(model_names) != length(args)) {
    stop("Length of 'model_names' (", length(model_names), ") must match the number ",
         "of model arguments (", length(args), ").", call. = FALSE)
  }

  # Flatten the arguments into a list of (name, maihda_model) pairs.
  named_models <- list()
  for (i in seq_along(args)) {
    a <- args[[i]]
    base <- model_names[i]
    if (inherits(a, "maihda_analysis")) {
      named_models[[length(named_models) + 1L]] <-
        list(name = paste0(base, " (Null)"), model = a$model)
      if (!is.null(a$model_adjusted)) {
        named_models[[length(named_models) + 1L]] <-
          list(name = paste0(base, " (Adjusted)"), model = a$model_adjusted)
      }
    } else if (inherits(a, "maihda_model")) {
      named_models[[length(named_models) + 1L]] <- list(name = base, model = a)
    } else {
      stop("maihda_ic() arguments must be maihda_model or maihda_analysis objects; ",
           "argument ", i, " is of class '", paste(class(a), collapse = "/"), "'.",
           call. = FALSE)
    }
  }

  # With more than one model the table IS a comparison, so refit REML lmer fits
  # with ML (see Details) before reading AIC/BIC.
  ml <- length(named_models) > 1L

  ones <- lapply(named_models, function(nm) maihda_ic_one(nm$model, ml = ml))
  rows <- lapply(seq_along(ones), function(i) {
    data.frame(model = named_models[[i]]$name, ones[[i]], stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)

  # A criterion brms stopped on is missing from the table: say so once, with the
  # models it is missing for and the error.
  maihda_ic_warn_unavailable(ones, vapply(named_models, function(nm) {
    as.character(nm$name)
  }, character(1)), "maihda_ic")

  # Primary criterion for the delta column: AIC where the likelihood engines are
  # used, otherwise the Bayesian LOOIC (then WAIC). Only meaningful with >1 row.
  primary <- maihda_ic_primary(out)
  if (nrow(out) > 1L && !is.na(primary)) {
    # A delta is only meaningful across models fitted to the SAME analytic sample
    # whose likelihoods are on a common response scale (see Details): the same
    # family and link, or families / links within one response class
    # (maihda_ic_response_class: Poisson vs negative binomial, a binomial or
    # cumulative link) -- and it is never meaningful across the likelihood/Bayesian
    # divide (AIC/BIC and WAIC/LOOIC are different scales). maihda_ic() does not
    # otherwise enforce this, so a direct call could rank a Gaussian against a
    # Poisson fit, fits on different rows, or an lme4 fit against a brms fit -- each
    # with a seemingly meaningful delta (the cross-scale case picking AIC as the
    # primary criterion and leaving the Bayesian row a bare NA). Withhold the delta
    # (and say why) when the supplied models are not mutually comparable; the
    # per-model criteria are still reported. The canonical null-vs-adjusted
    # comparison (same outcome/sample/family, differing only in fixed effects) is
    # comparable, so its delta is unaffected.
    delta_issues <- maihda_ic_delta_issues(lapply(named_models, function(x) x$model))
    # Whether the POPULATED criterion columns span both scales -- the same guard
    # compare_maihda() applies, which the outcome/family/sample check above does NOT
    # catch (a same-family lme4-vs-brms comparison agrees on all three). Test only the
    # columns that carry a finite value: `out` still has all four IC columns here,
    # most of them all-NA, so an all-lme4 table is not misread as mixed.
    populated_ic <- Filter(function(col) any(is.finite(out[[col]])),
                           intersect(c("AIC", "BIC", "WAIC", "LOOIC"), names(out)))
    if (maihda_ic_spans_scales(populated_ic)) {
      delta_issues <- c(delta_issues,
                        "scale (likelihood AIC/BIC vs Bayesian WAIC/LOOIC)")
    }
    # An intended ML refit (ml = TRUE whenever there is >1 model) that FELL BACK to
    # REML leaves that row's estimator at "REML" -- a successful refit reads "ML
    # (refit from REML)", a glmer fit "ML", so a "REML" row here means refitML() failed.
    # AIC/BIC then mix REML and ML bases, and a delta across the differing fixed effects
    # is not comparable; withhold it rather than rank on a mixed basis.
    if (isTRUE(ml) && any(out$estimator == "REML", na.rm = TRUE)) {
      delta_issues <- c(delta_issues,
                        "estimation basis (an ML refit failed, leaving a REML fit)")
    }
    if (length(delta_issues) > 0) {
      warning("maihda_ic(): the models differ in ",
              paste(delta_issues, collapse = " and "),
              ", so a delta is not meaningful and is omitted -- information ",
              "criteria are only comparable across models fitted to the same ",
              "analytic sample with the same weights, and the same family and link ",
              "unless all are count (Poisson / negative binomial), all binomial or ",
              "all cumulative fits; they are never comparable across the ",
              "likelihood/Bayesian divide. The per-model criteria are still ",
              "reported.", call. = FALSE)
    } else {
      vals <- out[[primary]]
      if (any(is.finite(vals))) {
        out$delta <- vals - min(vals, na.rm = TRUE)
      }
    }
  }

  # Drop value columns that are entirely NA (e.g. no WAIC column for an all-lme4
  # comparison), keeping the bookkeeping columns.
  keep_always <- c("model", "n", "estimator", "delta")
  value_cols <- setdiff(names(out), keep_always)
  for (col in value_cols) {
    if (all(is.na(out[[col]]))) out[[col]] <- NULL
  }
  rownames(out) <- NULL

  attr(out, "ic_primary") <- primary
  class(out) <- c("maihda_ic", "data.frame")
  out
}

# Evaluate a brms IC call (waic/loo) keeping brms's progress MESSAGES quiet, but
# CAPTURING its warnings and re-emitting them as a single branded summary. brms's
# own reliability warnings -- high Pareto-k for PSIS-LOO, low effective sample
# size, large p_waic -- are exactly the signal that a criterion (and therefore any
# model ranking built on it) may be untrustworthy, so they must be surfaced, not
# swallowed. `what` names the criterion for the message.
maihda_ic_quiet_but_warn <- function(expr, what) {
  warns <- character(0)
  val <- withCallingHandlers(
    suppressMessages(expr),
    warning = function(w) {
      warns <<- c(warns, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  if (length(warns) > 0) {
    warning(sprintf("%s reliability diagnostics flagged this fit: %s", what,
                    paste(unique(trimws(warns)), collapse = " | ")),
            call. = FALSE)
  }
  val
}

#' Information criteria for a single MAIHDA model
#'
#' Internal worker for \code{\link{maihda_ic}}: returns a one-row data frame of the
#' fit criteria for one \code{maihda_model}, dispatched on the fitted object's class
#' (mirroring \code{maihda_fit_diagnostics}).
#'
#' @param model A \code{maihda_model}.
#' @param ml Logical; for a REML \code{lmer} fit, read AIC/BIC from its
#'   maximum-likelihood fit (\code{maihda_lmer_refit_ml()}; used when comparing
#'   models that may differ in fixed effects).
#' @return A one-row data frame with \code{n}, \code{estimator}, \code{df},
#'   \code{logLik}, \code{AIC}, \code{BIC}, \code{WAIC}, \code{LOOIC} (NA where not
#'   applicable to the engine). A criterion that \code{brms} stopped on is NA, and
#'   the row's \code{"ic_unavailable"} attribute holds the error, named by criterion.
#' @keywords internal
maihda_ic_one <- function(model, ml = FALSE) {
  if (!inherits(model, "maihda_model")) {
    stop("'model' must be a maihda_model object from fit_maihda().", call. = FALSE)
  }
  fm <- model$model
  na_real <- NA_real_
  # The error of each criterion brms stopped on, named by criterion.
  stopped <- character(0)
  row <- list(
    n = NA_integer_, estimator = NA_character_, df = na_real,
    logLik = na_real, AIC = na_real, BIC = na_real,
    WAIC = na_real, LOOIC = na_real
  )
  # maihda_wrapper_nobs() falls back to nrow(model$data) for engines whose fitted
  # object has no nobs() method (WeMixResults), so the IC table reports the
  # analytic n rather than NA (glance() already reports it via the same frame).
  n <- maihda_wrapper_nobs(model)
  row$n <- if (is.finite(n)) as.integer(n) else NA_integer_

  if (inherits(fm, "merMod")) {
    ml_used <- FALSE
    reml <- tryCatch(isTRUE(lme4::isREML(fm)), error = function(e) FALSE)
    fit_for_ic <- fm
    if (isTRUE(ml) && reml) {
      fit_for_ic <- tryCatch(
        maihda_lmer_refit_ml(fm, longitudinal = model$longitudinal_info),
        error = function(e) fm)
      ml_used <- !identical(fit_for_ic, fm)
    }
    row$estimator <- if (ml_used) "ML (refit from REML)" else if (reml) "REML" else "ML"
    if (maihda_glmer_has_scale(fit_for_ic)) {
      # No criteria for a glmer family with a scale parameter (see
      # maihda_glmer_has_scale): lme4's logLik() for it is not the likelihood.
      row$estimator <- "ML (glmer scale family: no likelihood)"
      return(as.data.frame(row, stringsAsFactors = FALSE))
    }
    ll <- tryCatch(stats::logLik(fit_for_ic), error = function(e) NULL)
    if (!is.null(ll)) {
      row$logLik <- as.numeric(ll)
      row$df <- attr(ll, "df")
    }
    row$AIC <- tryCatch(as.numeric(stats::AIC(fit_for_ic)), error = function(e) na_real)
    row$BIC <- tryCatch(as.numeric(stats::BIC(fit_for_ic)), error = function(e) na_real)
    completed <- FALSE
    # Under adaptive quadrature (nAGQ > 1) the logLik() of a glmer fit that lme4 made
    # without the normalising constants leaves out the saturated log-likelihood (see
    # maihda_glmer_saturated_loglik); add it back so the criteria are the complete
    # likelihood that a Laplace fit, and every other engine, reports.
    nagq <- tryCatch(lme4::getME(fit_for_ic, "devcomp")$dims[["nAGQ"]],
                     error = function(e) NA_integer_)
    if (!is.null(ll) && isTRUE(lme4::isGLMM(fit_for_ic)) && isTRUE(nagq > 1) &&
        !maihda_glmer_quadrature_complete(fit_for_ic)) {
      saturated <- maihda_glmer_saturated_loglik(fit_for_ic)
      if (is.na(saturated)) {
        row$logLik <- row$df <- row$AIC <- row$BIC <- na_real
        row$estimator <- "ML (nAGQ > 1: incomplete likelihood)"
        return(as.data.frame(row, stringsAsFactors = FALSE))
      }
      if (saturated != 0) {
        ll_attributes <- attributes(ll)
        ll <- as.numeric(ll) + saturated
        attributes(ll) <- ll_attributes
        completed <- TRUE
      }
    }
    # lme4's parameter count adds one for ANY "Negative Binomial" family, for the
    # theta glmer.nb() estimates. A MASS::negative.binomial(theta) family passed to
    # glmer() estimates no theta, so count only the estimated parameters, as glm()
    # does for that family (MASS::glm.nb() counts its estimated theta). Applied only
    # when lme4's count is exactly one above them, so a corrected lme4 is left alone.
    if (!is.null(ll) && maihda_negbin_theta_is_fixed(model)) {
      n_estimated <- tryCatch(
        length(lme4::getME(fit_for_ic, "beta")) + length(lme4::getME(fit_for_ic, "theta")) +
          lme4::getME(fit_for_ic, "devcomp")$dims[["useSc"]],
        error = function(e) NA_real_)
      if (isTRUE(attr(ll, "df") == n_estimated + 1)) {
        attr(ll, "df") <- attr(ll, "df") - 1
        completed <- TRUE
      }
    }
    if (completed) {
      row$logLik <- as.numeric(ll)
      row$df <- attr(ll, "df")
      row$AIC <- as.numeric(stats::AIC(ll))
      row$BIC <- as.numeric(stats::BIC(ll))
    }
    # A REML log-likelihood depends on how the fixed-effect columns are scaled: a growth
    # fit on internally scaled time (maihda_lng_time_scale()) has each column of time to
    # the power d divided by scale^d, which adds d * log(scale) per column. Report the
    # REML log-likelihood of the model in the user's time, as before the scaling; an ML
    # log-likelihood does not depend on it.
    lng <- model$longitudinal_info
    sc <- maihda_lng_time_scale(lng)
    if (!is.null(lng) && sc != 1 && reml && !ml_used && is.finite(row$logLik)) {
      shift <- sum(maihda_lng_coef_time_power(colnames(lme4::getME(fit_for_ic, "X")), lng)) *
        log(sc)
      row$logLik <- row$logLik - shift
      row$AIC <- row$AIC + 2 * shift
      row$BIC <- row$BIC + 2 * shift
    }

  } else if (inherits(fm, "clmm")) {
    # ordinal::clmm is maximum-likelihood; AIC/BIC dispatch through the stats
    # generics on its logLik method.
    ll <- tryCatch(stats::logLik(fm), error = function(e) NULL)
    if (!is.null(ll)) {
      row$logLik <- as.numeric(ll)
      row$df <- attr(ll, "df")
    }
    row$AIC <- tryCatch(as.numeric(stats::AIC(fm)), error = function(e) na_real)
    row$BIC <- tryCatch(as.numeric(stats::BIC(fm)), error = function(e) na_real)
    row$estimator <- "ML"

  } else if (inherits(fm, "brmsfit")) {
    if (!is.null(model$sampling_weights)) {
      # Sampling weights enter brms as likelihood weights, giving a
      # PSEUDO-posterior (see fit_maihda): the weighted pointwise
      # log-likelihood terms are not log predictive densities for any
      # observation process, so they define no standard WAIC/LOOIC -- exactly
      # as the wemix pseudo-likelihood defines no standard AIC/BIC. Report NA
      # (silently, matching the wemix branch below; fit_maihda already
      # messaged the pseudo-posterior caveat at fit time).
      row$estimator <- "Bayesian (weighted pseudo-posterior)"
    } else {
      # Bayesian analogues: WAIC and the leave-one-out IC (LOOIC). brms emits
      # progress messages (kept quiet) alongside genuine reliability warnings (high
      # Pareto-k, low ESS); the latter are surfaced via maihda_ic_quiet_but_warn
      # rather than suppressed, so a criterion is never reported as if reliable when
      # its own diagnostics say otherwise. A criterion brms stops on stays NA, and
      # its error is kept for the one warning the caller raises
      # (maihda_ic_warn_unavailable()).
      row$estimator <- "Bayesian"
      if (requireNamespace("brms", quietly = TRUE)) {
        stopped_on <- function(criterion) {
          function(e) {
            stopped[[criterion]] <<- paste(conditionMessage(e), collapse = " ")
            na_real
          }
        }
        row$WAIC <- tryCatch({
          w <- maihda_ic_quiet_but_warn(brms::waic(fm), "WAIC")
          as.numeric(w$estimates["waic", "Estimate"])
        }, error = stopped_on("WAIC"))
        row$LOOIC <- tryCatch({
          l <- maihda_ic_quiet_but_warn(brms::loo(fm), "PSIS-LOO")
          as.numeric(l$estimates["looic", "Estimate"])
        }, error = stopped_on("LOOIC"))
      }
    }

  } else if (inherits(fm, "WeMixResults")) {
    # Design-weighted pseudo-maximum-likelihood does not define a standard AIC/BIC;
    # report NA (silently -- a wemix comparison must not add a warning).
    row$estimator <- "pseudo-ML (weighted)"
  }

  out <- as.data.frame(row, stringsAsFactors = FALSE)
  if (length(stopped) > 0L) {
    attr(out, "ic_unavailable") <- stopped
  }
  out
}

# The maximum-likelihood fit of the REML lmer fit `fit` that AIC and BIC (maihda_ic_one()) and
# the PCVs of estimation = "ML" (maihda_pcv_refit_ml(), maihda_longitudinal_refit_ml()) are
# read from: lme4's refit (maihda_lmer_checked_refit()), or, for a fit with a random-effect
# term other than an intercept (maihda_lme4_has_slope()), the model fitted by maximum
# likelihood from its own call (maihda_lmer_ml_from_call(); `longitudinal` is the object's
# $longitudinal_info) when that is a fit of the same model (maihda_lmer_same_model()) whose
# deviance is lower by more than `tol` (maihda_pick_lowest()).
#
# lme4::refitML() refits by minqa's bobyqa from the REML estimates. bobyqa takes one first
# step for all parameters, min(0.95, 0.2 * max|theta|), and before it starts it moves every
# parameter that lies closer to its bound than that step up to the step. With a random slope
# on a covariate far from zero or in large units (an age, a birth or calendar year, an income)
# the intercept's entry of theta is large and the slopes' are 1e-4 to 1e-2, so the refit
# starts with the slope variances at 0.95, hundreds of deviance units above the REML estimates
# it was given, and ends with "Normal exit" and no warning: above those estimates in 57 of 60
# fits with slopes on an age and a birth year, up to 165 above the maximum, where AIC or BIC
# then preferred the other model in 15 of 30 pairs. Its last step, 1e-6 of the first, is
# coarse for such entries as well: 159 of 160 fits with a slope on a birth year, a calendar
# year or an income ended 1e-4 to 1.5 above the maximum. Growth models, fitted on a time of
# span 1 to 10, are rarely affected (8 of 224 fits, by up to 0.40), but there the refit can
# leave the adjusted model's stratum intercept variance at zero, which is a PCV of exactly 1
# (5 of 72 pairs; the maximum-likelihood fits gave 0.9997 to -0.18). Of 786 fits without such
# a slope (intercepts only, a context, crossed dimensions, a slope on a covariate on a scale
# of about 1, a slope block without an intercept) none ended more than 1e-4 above the maximum.
#
# The model's own call, fitted through the fitter fit_maihda() used, comes far closer: the
# lower of the two was within 1e-4 of the maximum in all of those 1,290 fits. It is as good as
# that fitter: on a design with slope SDs of 0.005 on an age and a birth year, where most fits
# are singular, it was within 1e-4 in 82 of 90 fits; 7 of 30 null models without the
# covariates' fixed slopes (theta's intercept entry near 400) stayed 0.0002 to 0.028 above the
# maximum and 1 of 60 other fits 0.0006, where lme4's refit was 0.02 to 177 above in all 90.
# Neither is the lower one throughout (two growth fits made from the call ended 0.0003 and
# 0.025 above lme4's refit), and a refit within `tol` of the model's own fit is returned as
# lme4 made it. The model's own fit goes through lme4's convergence and singularity checks,
# which lme4::refitML() does not run, and lme4 raises for it what it raised for the REML fit
# when that was made; of this only an optimiser's exit code is signalled.
maihda_lmer_refit_ml <- function(fit, tol = 1e-4, longitudinal = NULL) {
  kept <- maihda_lmer_checked_refit(fit, tol)
  own <- if (isTRUE(tryCatch(maihda_lme4_has_slope(fit), error = function(e) FALSE))) {
    tryCatch(
      maihda_eval_holding_conditions(quote(maihda_lmer_ml_from_call(fit, longitudinal)),
                                     environment()),
      error = function(e) NULL)
  }
  if (!is.null(own) && maihda_lmer_same_model(own$value, kept$value)) {
    deviances <- vapply(list(kept, own), function(made) {
      tryCatch(maihda_lmer_criterion(made$value), error = function(e) NA_real_)
    }, numeric(1))
    if (maihda_pick_lowest(deviances, tol) == 2L) {
      kept <- list(value = own$value,
                   conditions = Filter(maihda_is_optimiser_code_warning, own$conditions))
    }
  }
  maihda_signal_conditions(kept$conditions)
  kept$value
}

# lme4::refitML() of the REML lmer fit `fit`, checked when its optimiser reports a code: a
# list of the refit kept (`value`) and of the warnings and messages to signal for it
# (`conditions`), which the caller signals.
# lme4::refitML() refits by minqa's bobyqa from the REML estimates, and at a variance of zero
# or near it that optimiser can stop at the maximum with an exit code ("a trust region step
# failed to reduce q"): in 2 to 6% of fits with a zero or small between-stratum variance, and
# each of 56 such refits was within 5e-13 of the maximum-likelihood deviance, on builds of
# lme4 and minqa with and without fused multiply-adds. A refit whose optimiser reports a code
# (maihda_lme4_optimizer_failed()) is therefore made once more by lmer()'s default optimiser,
# lme4::nloptwrap(), from the same estimates, and the refit with the lower deviance is kept:
# the first unless the second is lower by more than `tol` (maihda_pick_lowest()). Its
# conditions are those it raised, without an optimiser's exit code when the second refit ended
# without one. An error of the first refit passes through, after what the refit had raised
# until then; a second refit that fails leaves the first as lme4 returned it. Neither
# optimiser is the better one throughout: nloptwrap alone does not move from a variance just
# above zero (0.06 and 0.22 above the maximum on a model with a context and on one with
# crossed dimensions, both of which bobyqa fits to 1e-10), and with a slope on a birth year it
# ended up to 1.04 above it.
maihda_lmer_checked_refit <- function(fit, tol = 1e-4) {
  held <- list()
  hold <- function(restart) {
    function(cnd) {
      held[[length(held) + 1L]] <<- cnd
      invokeRestart(restart)
    }
  }
  refit <- withCallingHandlers(
    lme4::refitML(fit),
    warning = hold("muffleWarning"),
    message = hold("muffleMessage"),
    error = function(e) maihda_signal_conditions(held))
  first <- list(value = refit, conditions = held)
  if (!maihda_lme4_optimizer_failed(first$value)) {
    return(first)
  }
  second <- tryCatch(
    maihda_eval_holding_conditions(quote(lme4::refitML(fit, optimizer = "nloptwrap")),
                                   environment()),
    error = function(e) NULL)
  if (is.null(second)) {
    return(first)
  }
  refits <- list(first, second)
  deviances <- vapply(refits, function(refit) {
    tryCatch(maihda_lmer_criterion(refit$value), error = function(e) NA_real_)
  }, numeric(1))
  kept <- refits[[maihda_pick_lowest(deviances, tol)]]
  conditions <- kept$conditions
  if (!maihda_lme4_optimizer_failed(second$value)) {
    conditions <- Filter(Negate(maihda_is_optimiser_code_warning), conditions)
  }
  list(value = kept$value, conditions = conditions)
}

# The model of the REML lmer fit `fit` fitted by maximum likelihood from the fit's own call,
# in the environment fit_maihda() evaluated it in and through the fitter fit_maihda() used: a
# growth model (`longitudinal`, the object's $longitudinal_info) from lme4's starting values
# with the restarts that apply to it (maihda_refit_growth_call()), any other model with the
# refits of maihda_fit_lmer_slopes(). A numeric start in the call is that of the refit
# fit_maihda() kept and is dropped; a model fitted from starting values of the user's own (a
# name in the call), which fit_maihda() does not refit, is fitted from them alone. The fit's
# warnings and messages are signalled as its fitter signals them, and its errors pass through.
maihda_lmer_ml_from_call <- function(fit, longitudinal = NULL) {
  call <- stats::getCall(fit)
  env <- environment(stats::formula(fit))
  call$REML <- FALSE
  spec <- maihda_lme4_growth_spec(fit, longitudinal)
  if (!is.null(spec)) {
    return(maihda_refit_growth_call(fit, maihda_growth_fresh_call(call, env), env, spec))
  }
  if (is.numeric(call$start)) {
    call$start <- NULL
  }
  if (is.null(longitudinal) && is.null(call$start)) {
    maihda_fit_lmer_slopes(call, env)
  } else {
    eval(call, env)
  }
}

# Whether `own`, a fit made from a call, is a maximum-likelihood lmer fit of the model of
# `refit`: the same response, offset and prior weights, and the same fixed-effect and
# random-effect design matrices. A call is evaluated on what it names at the time: when a
# vector outside the data that an offset() term reads has changed since the model was fitted,
# the call gives another model under the same formula, with a deviance of its own, while
# lme4's refit carries the fit's own response, weights, offset and designs.
maihda_lmer_same_model <- function(own, refit) {
  same <- function(a, b) {
    identical(dim(a), dim(b)) && length(a) == length(b) && isTRUE(all(a == b))
  }
  same_part <- function(what) same(lme4::getME(own, what), lme4::getME(refit, what))
  # The rows, columns and positions of the non-zero entries of a sparse matrix.
  pattern <- function(m) list(dim(m), m@i, m@p)
  isTRUE(tryCatch({
    Zt_own <- lme4::getME(own, "Zt")
    Zt_refit <- lme4::getME(refit, "Zt")
    inherits(own, "lmerMod") && !lme4::isREML(own) &&
      same_part("y") && same_part("offset") &&
      same(stats::weights(own), stats::weights(refit)) && same_part("X") &&
      identical(pattern(Zt_own), pattern(Zt_refit)) && same(Zt_own@x, Zt_refit@x)
  }, error = function(e) FALSE))
}

# Whether the condition `cnd` is the warning lme4 raises for an optimiser's exit code:
# "convergence code <code> from <optimiser>", with the optimiser's own message after it.
maihda_is_optimiser_code_warning <- function(cnd) {
  inherits(cnd, "warning") &&
    grepl("^convergence code -?[0-9]+ from ", conditionMessage(cnd))
}

# One warning for the criteria brms could not compute. `rows` are the one-row frames
# of maihda_ic_one(), in the order of `model_names`: a row whose criteria brms
# stopped on carries the errors in its "ic_unavailable" attribute, named by
# criterion. Models stopped on the same criteria by the same error are listed
# together, so a cause every model shares -- a package brms needs and does not find
# -- reads as one sentence. `caller` is the function that reports. Returns,
# invisibly, whether it warned.
maihda_ic_warn_unavailable <- function(rows, model_names, caller) {
  stopped <- lapply(rows, function(row) attr(row, "ic_unavailable", exact = TRUE))
  what <- character(0)
  why <- character(0)
  who <- list()
  for (i in which(lengths(stopped) > 0L)) {
    errors <- gsub("\\s+", " ", trimws(stopped[[i]]))
    errors[!nzchar(errors)] <- "an error without a message"
    for (error in unique(errors)) {
      criteria <- maihda_and_list(names(stopped[[i]])[errors == error])
      at <- which(what == criteria & why == error)
      if (length(at) == 0L) {
        what <- c(what, criteria)
        why <- c(why, error)
        who[[length(what)]] <- model_names[i]
      } else {
        who[[at]] <- c(who[[at]], model_names[i])
      }
    }
  }
  if (length(what) == 0L) {
    return(invisible(FALSE))
  }
  models <- vapply(who, function(m) maihda_and_list(sprintf("'%s'", m)), character(1))
  one_error <- length(unique(why)) == 1L
  warning(caller, "(): brms could not compute ",
          paste(sprintf("%s for %s", what, models), collapse = "; "),
          " (missing from the table). ",
          if (one_error) "The error was: " else "The errors were, in that order: ",
          paste(if (one_error) why[1] else why, collapse = " | "), call. = FALSE)
  invisible(TRUE)
}

# TRUE for a glmer fit of a family with a scale parameter -- a Gaussian with a
# non-identity link, Gamma, inverse Gaussian -- which lme4 flags with useSc in a GLMM.
# glmer's objective for these builds on the family's aic(), which plugs in the moment
# estimate dev / n for the dispersion and adds 2, and the logLik() it reports is not
# the marginal likelihood: against a direct integration maximised over every
# parameter, it was above the achievable maximum by 15.4 (Gaussian, log link), 6.4
# (Gamma) and 12.8 (inverse Gaussian), and nested AIC differences were off by 45.2,
# 4.2 and 4.0. lme4's help pages do not mention this. lmer() fits (useSc, but not a
# GLMM) and the families without a scale parameter are unaffected.
maihda_glmer_has_scale <- function(fit) {
  isTRUE(tryCatch(
    lme4::isGLMM(fit) && isTRUE(lme4::getME(fit, "devcomp")$dims[["useSc"]] == 1),
    error = function(e) FALSE))
}

# TRUE when lme4 estimated the random-effect variances of `fit`, a glmer fit of such a family,
# with the dispersion held at 1: any fit by an lme4 before 2.1-0, and one by a later lme4 under
# glmerControl(disp_method = "old/buggy"). The further the dispersion is from 1, the further off
# those variances can be. A later lme4 records a dispersion it estimated as dispProfile = 1 in
# the fit's devcomp$dims. A fit holds the estimate it was made with (theta), so this depends on
# the lme4 that made it, not on the one loaded.
maihda_glmer_dispersion_fixed <- function(fit) {
  maihda_glmer_has_scale(fit) &&
    !isTRUE(tryCatch(fit@devcomp$dims[["dispProfile"]] == 1, error = function(e) FALSE))
}

# TRUE when the lme4 loaded, given `family` and `control`, estimates a dispersion together with
# the variances: what the two functions above read from a fit, known before there is one.
# gaussian() with the identity link is no such model: lmer() fits it. Where lme4 does not know
# the name of a family, it holds the dispersion that the family object gives as a number and
# estimates any other. The weights of a model without a dispersion count rows, so that their
# unit matters.
maihda_glmer_estimates_dispersion <- function(family, control = NULL) {
  name <- family$family
  estimated <- if (name %in% c("Gamma", "inverse.gaussian", "gaussian")) {
    name != "gaussian" || !identical(family$link, "identity")
  } else {
    !name %in% c("binomial", "poisson") && !grepl("^neg.*bin", name, ignore.case = TRUE) &&
      !isTRUE(is.finite(family$dispersion))
  }
  method <- if (is.list(control)) control$disp_method
  estimated && "disp_method" %in% names(formals(lme4::glmerControl)) &&
    (is.null(method) || identical(method, "moment"))
}

# What the factors of an lme4 fit (L, RZX and RX of lme4::getME()) are multiplied by to give
# standard errors: sigma or, for a glmer fit with a dispersion that lme4 estimated together with
# the variances (2.1-0 and later), 1. The working weights of such a fit are divided by the
# dispersion, so its factors hold it already.
maihda_lme4_factor_scale <- function(fit) {
  if (maihda_glmer_has_scale(fit) && !maihda_glmer_dispersion_fixed(fit)) {
    return(1)
  }
  stats::sigma(fit)
}

# TRUE when the glmer fit `fit` was made by an lme4 that includes the normalising
# constants in the deviance under adaptive quadrature (nAGQ > 1), so that its logLik() is
# the complete likelihood. lme4 2.1-0 and later do, and they write dispProfile into a
# fit's devcomp$dims, which lme4 before 2.1-0 does not; lme4's own refit() tells the two
# apart by that entry. The deviance is stored when the model is fitted, so this depends
# on the lme4 that made the fit, not on the one loaded.
maihda_glmer_quadrature_complete <- function(fit) {
  isTRUE(tryCatch("dispProfile" %in% names(fit@devcomp$dims), error = function(e) FALSE))
}

# The saturated log-likelihood sum(log p(y | mu = y)) that glmer's logLik() leaves out
# under adaptive quadrature for a fit made by lme4 before 2.1-0 (see
# maihda_glmer_quadrature_complete()): with nAGQ > 1 such a fit's likelihood is relative to
# the saturated model (?merMod: "only proportional" to the likelihood), and the gap to
# a direct integration equals this term to 2e-4 for Poisson, aggregated binomial and
# negative-binomial fits. It does not depend on mu, and lme4's own response module
# gives it at the fitted state as (sum(devResid) - aic) / 2 -- equal to the explicit
# dpois / dbinom / dnbinom sums at mu = y to 1e-12, with prior weights too, except those
# of a negative binomial (see maihda_refuse_negbin_weights()). Exactly 0 for Bernoulli
# outcomes, whose saturated likelihood is 1 (the difference is only rounding there, so it
# is snapped to 0). NA when it cannot be read.
maihda_glmer_saturated_loglik <- function(fit) {
  tryCatch({
    aic <- fit@resp$aic()
    saturated <- (sum(fit@resp$devResid()) - aic) / 2
    if (length(saturated) != 1L || !is.finite(saturated)) {
      NA_real_
    } else if (abs(saturated) <= 1e-10 * max(1, abs(aic))) {
      0
    } else {
      saturated
    }
  }, error = function(e) NA_real_)
}

# Choose the criterion the delta column is computed on: AIC for the likelihood
# engines, else the Bayesian LOOIC, else WAIC, else BIC. Returns NA when no
# criterion column is populated.
maihda_ic_primary <- function(df) {
  has <- function(col) col %in% names(df) && any(is.finite(df[[col]]))
  if (has("AIC")) return("AIC")
  if (has("LOOIC")) return("LOOIC")
  if (has("WAIC")) return("WAIC")
  if (has("BIC")) return("BIC")
  NA_character_
}

# The outcome a family's likelihood is a probability mass function of, for the
# families whose criteria stay comparable when the family or link differs: counts
# (Poisson, negative binomial -- estimated or fixed theta), binomial / Bernoulli
# outcomes, and ordered categories (cumulative). A criterion compares
# log-likelihoods of the same observations, so it needs a common response measure
# and complete normalising constants, not a common parametric family; lme4,
# ordinal and brms evaluate each of these as the full mass function (lme4 under
# adaptive quadrature with the saturated term, which maihda_ic_one() restores where a
# fit leaves it out). NA for every other family, which keeps the strict family/link
# equality: a density is not
# comparable with a probability, and the continuous families are not checked for a
# common normalisation (lme4 reports no likelihood for its glmer scale families at
# all; see maihda_glmer_has_scale()).
maihda_ic_response_class <- function(model) {
  fam <- maihda_model_family(model)
  name <- if (is.list(fam)) fam$family else NULL
  if (!is.character(name) || length(name) != 1L || is.na(name)) {
    return(NA_character_)
  }
  switch(name,
         poisson = , negbinomial = "count",
         binomial = , bernoulli = "binomial",
         cumulative = "ordered categories",
         NA_character_)
}

# The ways a set of models differ that make a delta between their information
# criteria meaningless: a differing outcome, analytic sample, or set of weights,
# or a family/link difference outside one response class
# (maihda_ic_response_class). A delta is a difference of criteria, so it inherits
# exactly the comparability requirements the criteria themselves have -- the
# caveat spelled out in the maihda_ic Details. Returns the human-readable list of
# differences (empty when the models are mutually comparable). Uses the same
# response/family/sample/weight fingerprints as compare_maihda(), and deliberately
# does NOT compare fixed effects: the canonical null-vs-adjusted comparison differs
# only there and must keep its delta. Nor does it require the strict family/link
# equality that the VPC and PCV need: their level-1 variance depends on the family
# and link, a likelihood criterion does not.
maihda_ic_delta_issues <- function(models) {
  if (length(models) < 2L) {
    return(character(0))
  }
  responses <- vapply(models, function(m) {
    paste(deparse(m$formula[[2]]), collapse = "")
  }, character(1))
  fam_keys <- vapply(models, maihda_model_family_key, character(1))
  nobs_vec <- vapply(models, function(m) {
    n <- maihda_wrapper_nobs(m)
    if (is.finite(n)) as.integer(n) else NA_integer_
  }, integer(1))
  # Sort the id set so a reordered-but-identical sample is not read as a different
  # one; the response fingerprint is likewise row-order independent.
  row_keys <- vapply(models, function(m) {
    rid <- maihda_wrapper_row_ids(m)
    if (is.null(rid)) NA_character_ else paste(sort(rid), collapse = "\r")
  }, character(1))
  response_keys <- vapply(models, maihda_wrapper_response_fingerprint, character(1))
  # Weights define WHICH likelihood is being maximised, so criteria built on
  # different weights are not on a common scale at all -- an unweighted fit and a
  # weighted fit of the identical model report different AICs, and their
  # difference measures the weighting, not the models. The same two fingerprints
  # calculate_pcv() hard-errors on and compare_maihda() warns about; PRIOR
  # (precision) weights live on the fitted object, SAMPLING (design) weights on
  # the maihda_model wrapper.
  weight_keys <- maihda_weight_fingerprints(models)
  sampling_keys <- vapply(models, maihda_sampling_weight_fingerprint, character(1))

  issues <- character(0)
  if (length(unique(responses)) > 1L) {
    issues <- c(issues, paste0("outcomes (", paste(unique(responses), collapse = ", "), ")"))
  }
  if (length(unique(fam_keys)) > 1L) {
    classes <- vapply(models, maihda_ic_response_class, character(1))
    if (anyNA(classes) || length(unique(classes)) > 1L) {
      issues <- c(issues, paste0("families/links (", paste(unique(fam_keys), collapse = ", "), ")"))
    }
  }
  if (length(unique(stats::na.omit(weight_keys))) > 1L) {
    issues <- c(issues, "prior weights")
  }
  if (length(unique(stats::na.omit(sampling_keys))) > 1L) {
    issues <- c(issues, "sampling weights")
  }
  sample_differs <- length(unique(stats::na.omit(nobs_vec))) > 1L ||
    length(unique(stats::na.omit(row_keys))) > 1L ||
    length(unique(stats::na.omit(response_keys))) > 1L
  if (sample_differs) {
    issues <- c(issues, paste0("analytic sample (n = ", paste(nobs_vec, collapse = ", "), ")"))
  }
  issues
}

# TRUE when a set of information-criterion column names spans BOTH the likelihood
# scale (AIC/BIC, from lme4/ordinal) and the Bayesian scale (WAIC/LOOIC, from
# brms). Such a table puts criteria from different scales side by side, which are
# not comparable to each other (see the maihda_ic Details). This happens for a
# same-family lme4-vs-brms comparison -- a case the family/link check in
# compare_maihda() does not flag -- so compare_maihda() uses this to warn.
maihda_ic_spans_scales <- function(cols) {
  any(c("AIC", "BIC") %in% cols) && any(c("WAIC", "LOOIC") %in% cols)
}

#' Print MAIHDA information criteria
#'
#' @param x A \code{maihda_ic} object from \code{\link{maihda_ic}}.
#' @param ... Additional arguments (not used).
#' @return No return value, called for side effects.
#' @export
print.maihda_ic <- function(x, ...) {
  pal <- maihda_palette()
  cat(pal$bold("MAIHDA Information Criteria"), "\n", sep = "")
  cat("===========================\n\n")
  print(as.data.frame(x), row.names = FALSE, digits = 4)

  # `primary` is NULL when a subset dropped the ic_primary attribute (older objects,
  # or a `[` that did not preserve it); guard the length so the `if` never tests a
  # zero-length `!is.na()` (which errors after the table has already printed).
  primary <- attr(x, "ic_primary")
  if ("delta" %in% names(x) && length(primary) == 1L && !is.na(primary)) {
    cat(pal$muted(sprintf("\ndelta = difference from the best model on %s (lower is better).\n",
                primary)))
  }
  if (!is.null(x$estimator) && any(grepl("refit from REML", x$estimator))) {
    cat(pal$muted(paste0("REML lmer fit(s) were refitted with ML so AIC/BIC are comparable across ",
        "different fixed effects.\n")))
  }
  if (any(c("AIC", "BIC", "WAIC", "LOOIC") %in% names(x))) {
    cat(pal$muted(paste0("Information criteria are only comparable across models fitted to the same ",
        "analytic sample with the same weights,\nand the same family and link unless all are count ",
        "(Poisson / negative binomial), all binomial or all cumulative fits.\n")))
  }
  invisible(x)
}

#' Subset MAIHDA information criteria
#'
#' Indexing method for \code{\link{maihda_ic}} results that preserves the
#' \code{ic_primary} metadata attribute (which names the criterion the
#' \code{delta} column is computed on) after a row/column subset. Plain
#' \code{[.data.frame} keeps the \code{maihda_ic} class but drops that attribute,
#' which would leave \code{print.maihda_ic()} testing a dropped (\code{NULL})
#' attribute as a scalar condition and erroring after the table prints.
#'
#' @param x A \code{maihda_ic} object.
#' @param ... Row/column indices forwarded to \code{[.data.frame}.
#' @return A \code{maihda_ic} with \code{ic_primary} carried over, or a bare vector
#'   when the selection drops to a single column.
#' @keywords internal
#' @export
`[.maihda_ic` <- function(x, ...) {
  out <- NextMethod()
  # A single-column selection with drop = TRUE returns a bare vector; leave it
  # unclassed. Otherwise restore the class and the ic_primary attribute the print
  # method relies on.
  if (is.data.frame(out)) {
    attr(out, "ic_primary") <- attr(x, "ic_primary")
    class(out) <- class(x)
  }
  out
}
