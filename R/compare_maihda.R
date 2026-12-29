#' Compare MAIHDA Models
#'
#' Compares variance partition coefficients (VPC/ICC) across multiple MAIHDA models,
#' with optional bootstrap confidence intervals.
#'
#' @param ... Multiple maihda_model objects to compare.
#' @param model_names Optional character vector of names for the models.
#' @param bootstrap Logical; for \strong{lme4} models, compute parametric-bootstrap
#'   VPC confidence intervals. Default FALSE. It does not apply to \strong{brms}
#'   models, which always return a posterior credible interval (so passing
#'   \code{bootstrap = TRUE} with brms models errors) -- their interval is included
#'   regardless.
#' @param n_boot Number of bootstrap samples if bootstrap = TRUE. Default is 1000. The
#'   refits can run in parallel; see \code{\link{maihda_parallel}}.
#' @param conf_level Confidence level for the VPC interval (lme4 bootstrap CI or
#'   brms credible interval). Default is 0.95.
#' @param ic Logical; append relative-fit information criteria to the table for
#'   comparing model \emph{structures}: \code{AIC}/\code{BIC} for the likelihood
#'   engines (lme4, ordinal) and \code{WAIC}/\code{LOOIC} for brms (see
#'   \code{\link{maihda_ic}}). Default TRUE. REML \code{lmer} fits are refitted with
#'   ML so AIC/BIC are comparable across different fixed effects. A criterion that
#'   brms cannot compute, for instance without the \code{digest} package, is left
#'   out with a warning. Set FALSE for the lean VPC-only table.
#'
#' @return A \code{maihda_comparison} data frame of VPC/ICC by model. Interval
#'   columns (\code{ci_lower}/\code{ci_upper}) are included when any model supplies
#'   an interval -- an lme4 bootstrap CI or a brms posterior credible interval. When
#'   \code{ic = TRUE}, information-criteria columns (\code{AIC}/\code{BIC} or
#'   \code{WAIC}/\code{LOOIC}, whichever apply) are appended.
#'
#' @details
#' VPCs are only directly comparable when the models share an outcome,
#' family/link, analytic sample, and strata -- the canonical use is nested models
#' (e.g. null vs covariate-adjusted) on the \emph{same} data and strata, to show
#' how the VPC attenuates. If the supplied models differ in any of these,
#' \code{compare_maihda()} still returns the table but issues a single warning,
#' because the VPCs are then not directly comparable. The appended information
#' criteria follow the rules of \code{\link{maihda_ic}} instead: they need the same
#' outcome, analytic sample and weights but not the same strata, and Poisson and
#' negative-binomial fits of the same counts, or binomial or cumulative fits
#' differing in their link, have comparable criteria although their VPCs are not
#' comparable. In
#' addition, when the appended criteria mix scales -- likelihood \code{AIC}/\code{BIC}
#' (lme4/ordinal) shown alongside Bayesian \code{WAIC}/\code{LOOIC} (brms), which can
#' happen for a same-family lme4-vs-brms comparison that the family/link check does
#' not flag -- \code{compare_maihda()} warns, because those criteria are on different
#' scales and are not comparable to each other.
#'
#' @examples
#' \donttest{
#' # Canonical use: nested models on the SAME data and strata (null vs adjusted)
#' strata <- make_strata(maihda_sim_data, vars = c("gender", "race"))
#'
#' null_model <- fit_maihda(health_outcome ~ 1 + (1 | stratum), data = strata$data)
#' adj_model  <- fit_maihda(health_outcome ~ age + (1 | stratum), data = strata$data)
#'
#' # Compare without bootstrap
#' comparison <- compare_maihda(null_model, adj_model,
#'                             model_names = c("Null", "Adjusted"))
#'
#' # Compare with bootstrap CI
#' comparison_boot <- compare_maihda(null_model, adj_model,
#'                                  model_names = c("Null", "Adjusted"),
#'                                  bootstrap = TRUE, n_boot = 500)
#' }
#'
#' @export
compare_maihda <- function(..., model_names = NULL, bootstrap = FALSE,
                          n_boot = 1000, conf_level = 0.95, ic = TRUE) {
  models <- list(...)

  # Validate inputs
  if (length(models) == 0) {
    stop("At least one model must be provided")
  }

  for (i in seq_along(models)) {
    if (!inherits(models[[i]], "maihda_model")) {
      stop("All arguments must be maihda_model objects")
    }
  }

  # A longitudinal fit has a time-varying VPC; compare_maihda() reports the single
  # reference-time (baseline) value, which is not the whole picture. Warn so the
  # comparison is not read as if the VPC were a scalar.
  if (any(vapply(models, function(m) !is.null(m$longitudinal_info), logical(1)))) {
    warning("One or more models are longitudinal (growth-curve) fits whose VPC is ",
            "time-varying; compare_maihda() compares only the reference-time ",
            "(baseline) VPC. Use summary()/plot(type = \"vpc_trajectory\") for the ",
            "full trajectory.", call. = FALSE)
  }

  # VPCs are only comparable on a shared outcome and family/link. Warn (rather
  # than error, to keep the function flexible) when they differ.
  if (length(models) > 1) {
    responses <- vapply(models, function(m) {
      paste(deparse(m$formula[[2]]), collapse = "")
    }, character(1))
    # Canonical "family(link)" keys; the helper falls back to the wrapper-recorded
    # family for engines where stats::family() is undefined (previously a wemix
    # model compared as "NA(NA)") and normalises engine-specific labels such as
    # lme4's theta-embedding "Negative Binomial(<theta>)".
    fam_keys <- vapply(models, maihda_model_family_key, character(1))
    # Wrapper helpers fall back to the stored analytic $data for engines whose
    # fitted object exposes no model frame (WeMixResults), so the n, row-identity
    # and response checks below apply to those engines too instead of degrading to
    # a silent NA pass (the same checks calculate_pcv() makes).
    nobs_vec <- vapply(models, function(m) {
      n <- maihda_wrapper_nobs(m)
      if (is.finite(n)) as.integer(n) else NA_integer_
    }, integer(1))
    # Row identity of the analytic sample and the row-wise stratum assignment, so
    # disjoint samples of the SAME size and strata are still flagged. Both keys are
    # made order-invariant (the id set is sorted; the stratum vector is aligned to
    # the row names) so a reordered-but-identical fit is NOT reported as a different
    # sample.
    row_keys <- vapply(models, function(m) {
      rid <- maihda_wrapper_row_ids(m)
      if (is.null(rid)) NA_character_ else paste(sort(rid), collapse = "\r")
    }, character(1))
    row_stratum_keys <- vapply(models, function(m) {
      if (!is.null(m$data) && "stratum" %in% names(m$data)) {
        paste(maihda_stratum_partition_key(m$data$stratum, rownames(m$data)),
              collapse = "\r")
      } else {
        NA_character_
      }
    }, character(1))
    # Content fingerprint of the analytic response, so unrelated datasets that
    # happen to share n, default 1:n row names and stratum ids are still caught.
    response_keys <- vapply(models, function(m) {
      maihda_wrapper_response_fingerprint(m)
    }, character(1))
    # Key the strata by their DEFINITIONS (the grouping variables and the stratum
    # labels), not just the integer IDs: two models can both number their strata
    # 1..k while defining them from different variables (e.g. a:b vs a:c).
    strata_keys <- vapply(models, function(m) {
      vars_key <- if (!is.null(m$strata_vars)) {
        paste(m$strata_vars, collapse = ",")
      } else {
        ""
      }
      info <- m$strata_info
      if (!is.null(info) && "label" %in% names(info)) {
        paste0(vars_key, "::",
               paste(sort(unique(as.character(info$label))), collapse = "|"))
      } else if (!is.null(m$data) && "stratum" %in% names(m$data)) {
        paste0(vars_key, "::",
               paste(sort(unique(as.character(stats::na.omit(m$data$stratum)))), collapse = "|"))
      } else {
        NA_character_
      }
    }, character(1))
    # Prior weights change the variance estimates, so VPCs from differently
    # weighted fits are not comparable even on the same rows/strata. (Unweighted
    # and explicit unit-weight fits map to the same "unit" key.)
    weight_keys <- maihda_weight_fingerprints(models)
    # Likewise for SAMPLING weights (design-weighted fits): the prior-weight
    # fingerprint above does not see them (it degrades to "unit" for wemix and
    # leaves brms's weights(.maihda_sw) to this key), so differing design weights
    # -- or a weighted vs. unweighted mix -- get their own key, mirroring the
    # calculate_pcv() guard.
    sampling_keys <- vapply(models, function(m) {
      maihda_sampling_weight_fingerprint(m)
    }, character(1))
    # Random-effects grouping structure beyond the stratum: an added, dropped, or
    # relabelled grouping (e.g. (1 | stratum) vs (1 | stratum) + (1 | site)) changes
    # the variance decomposition, so the between-stratum VPCs are not directly
    # comparable even on the same sample and strata. Mirrors the calculate_pcv()
    # guard, as a warning to keep compare_maihda() flexible.
    re_struct_keys <- vapply(models, function(m) {
      bars <- tryCatch(reformulas::findbars(m$formula), error = function(e) NULL)
      if (is.null(bars)) return(NA_character_)
      paste(sort(vapply(bars, function(b) paste(deparse(b[[3]]), collapse = ""),
                        character(1))), collapse = "|")
    }, character(1))

    issues <- character(0)
    if (length(unique(responses)) > 1) {
      issues <- c(issues, paste0("outcomes (", paste(unique(responses), collapse = ", "), ")"))
    }
    if (length(unique(stats::na.omit(weight_keys))) > 1) {
      issues <- c(issues, "prior weights")
    }
    if (length(unique(stats::na.omit(sampling_keys))) > 1) {
      issues <- c(issues, "sampling weights")
    }
    if (length(unique(fam_keys)) > 1) {
      issues <- c(issues, paste0("families/links (", paste(unique(fam_keys), collapse = ", "), ")"))
    }
    sample_differs <- length(unique(stats::na.omit(nobs_vec))) > 1 ||
      length(unique(stats::na.omit(row_keys))) > 1 ||
      length(unique(stats::na.omit(row_stratum_keys))) > 1 ||
      length(unique(stats::na.omit(response_keys))) > 1
    if (sample_differs) {
      issues <- c(issues, paste0("analytic sample (n = ", paste(nobs_vec, collapse = ", "), ")"))
    }
    if (length(unique(stats::na.omit(strata_keys))) > 1) {
      issues <- c(issues, "stratum definitions")
    }
    if (length(unique(stats::na.omit(re_struct_keys))) > 1) {
      issues <- c(issues, "random-effects structure")
    }
    if (length(issues) > 0) {
      # Single aggregated warning even when several aspects differ.
      warning("compare_maihda(): models differ in ", paste(issues, collapse = " and "),
              ". VPCs are only directly comparable across models that share an ",
              "outcome, family/link, analytic sample, strata, and random-effects ",
              "structure.", call. = FALSE)
    }
  }

  # Create model names if not provided
  if (is.null(model_names)) {
    model_names <- paste0("Model", seq_along(models))
  } else {
    if (length(model_names) != length(models)) {
      stop("Length of model_names must match number of models")
    }
  }

  # Calculate VPC for each model. Include an interval whenever the summary
  # provides one -- an lme4 bootstrap CI (bootstrap = TRUE) or a brms posterior
  # credible interval (always available) -- rather than keying off the bootstrap
  # flag, which dropped brms intervals.
  comparison_list <- lapply(seq_along(models), function(i) {
    summary_obj <- maihda_without_separation_warning(
      summary(models[[i]], bootstrap = bootstrap, n_boot = n_boot, conf_level = conf_level))
    vpc <- summary_obj$vpc
    has_ci <- maihda_vpc_has_interval(vpc)
    data.frame(
      model = model_names[i],
      vpc = vpc$estimate,
      ci_lower = if (has_ci) vpc$ci_lower else NA_real_,
      ci_upper = if (has_ci) vpc$ci_upper else NA_real_,
      stringsAsFactors = FALSE
    )
  })

  # Combine results
  comparison_df <- do.call(rbind, comparison_list)
  # Drop the interval columns only if no model supplied one, preserving the
  # plain two-column output for unbootstrapped lme4 comparisons.
  if (all(is.na(comparison_df$ci_lower)) && all(is.na(comparison_df$ci_upper))) {
    comparison_df$ci_lower <- NULL
    comparison_df$ci_upper <- NULL
  }

  # Append relative-fit information criteria (AIC/BIC for the likelihood engines,
  # WAIC/LOOIC for brms) for comparing model structures. ml = TRUE refits any REML
  # lmer fit with ML so AIC/BIC are comparable across different fixed effects. The
  # whole block is guarded so an IC failure on an exotic fit never breaks the VPC
  # comparison, and only the populated criterion columns are appended.
  if (!is.logical(ic) || length(ic) != 1 || is.na(ic)) {
    stop("'ic' must be TRUE or FALSE.", call. = FALSE)
  }
  if (isTRUE(ic)) {
    ic_rows <- NULL
    ic_cols <- tryCatch({
      ic_rows <- lapply(models, function(m) maihda_ic_one(m, ml = TRUE))
      ic_df <- do.call(rbind, ic_rows)
      ic_df[, c("AIC", "BIC", "WAIC", "LOOIC"), drop = FALSE]
    }, error = function(e) NULL)
    # A criterion brms stopped on is missing from the table: say so once, with the
    # models it is missing for and the error. Raised outside the guard above, which
    # would swallow it under options(warn = 2).
    maihda_ic_warn_unavailable(ic_rows, model_names, "compare_maihda")
    if (!is.null(ic_cols)) {
      ic_cols <- ic_cols[, vapply(ic_cols, function(col) !all(is.na(col)),
                                  logical(1)), drop = FALSE]
      if (ncol(ic_cols) > 0) {
        # The likelihood engines (lme4/ordinal) report AIC/BIC and brms reports
        # WAIC/LOOIC; when both kinds of column survive (a same-family lme4 vs
        # brms comparison, which the family/link check above does NOT flag) the
        # appended columns place criteria from different scales side by side.
        # AIC/BIC are not comparable to WAIC/LOOIC (see maihda_ic Details), so
        # warn -- the differences block does not catch this, since the models can
        # agree on outcome, family, sample and strata.
        if (maihda_ic_spans_scales(names(ic_cols))) {
          warning("compare_maihda(): the appended information criteria mix scales ",
                  "-- likelihood AIC/BIC (lme4/ordinal) and Bayesian WAIC/LOOIC ",
                  "(brms) are on different scales and are not comparable to each ",
                  "other. Compare a model to another on the same criterion (AIC with ",
                  "AIC, WAIC/LOOIC within brms), not across the likelihood/Bayesian ",
                  "divide.", call. = FALSE)
        }
        comparison_df <- cbind(comparison_df, ic_cols, stringsAsFactors = FALSE)
      }
    }
  }

  # Class the result so plot() dispatches to plot.maihda_comparison(). It remains
  # a data.frame, so existing column access and printing are unaffected.
  class(comparison_df) <- c("maihda_comparison", "data.frame")
  return(comparison_df)
}

#' Plot a MAIHDA Model Comparison
#'
#' Plots VPC/ICC across the models compared by \code{\link{compare_maihda}}.
#' Dispatched via \code{plot()} on the classed result.
#'
#' @param x A \code{maihda_comparison} object from \code{\link{compare_maihda}}.
#' @param ... Additional arguments (not used).
#'
#' @return A ggplot2 object.
#'
#' @examples
#' \donttest{
#' strata <- make_strata(maihda_sim_data, vars = c("gender", "race"))
#'
#' null_model <- fit_maihda(health_outcome ~ 1 + (1 | stratum), data = strata$data)
#' adj_model  <- fit_maihda(health_outcome ~ age + (1 | stratum), data = strata$data)
#'
#' comparison <- compare_maihda(null_model, adj_model, bootstrap = TRUE)
#' plot(comparison)
#' }
#'
#' @export
#' @import ggplot2
#' @importFrom rlang .data
plot.maihda_comparison <- function(x, ...) {
  required_cols <- c("model", "vpc")
  if (!is.data.frame(x) || !all(required_cols %in% names(x))) {
    stop("A maihda_comparison must be a data frame with 'model' and 'vpc' columns.",
         call. = FALSE)
  }

  has_ci <- all(c("ci_lower", "ci_upper") %in% names(x))

  p <- ggplot(x, aes(x = .data$model, y = .data$vpc)) +
    geom_point(size = 4, color = "#0072B2") +
    labs(
      title = "Comparison of Variance Partition Coefficients",
      x = "Model",
      y = "VPC (ICC)"
    ) +
    theme_maihda() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      axis.text.x = element_text(angle = 45, hjust = 1)
    ) +
    coord_cartesian(ylim = c(0, 1))

  if (has_ci) {
    p <- p + geom_errorbar(aes(ymin = .data$ci_lower, ymax = .data$ci_upper),
                          width = 0.2, color = "#0072B2")
  }

  return(p)
}

#' Compare MAIHDA Metrics Across Levels of a Grouping Variable
#'
#' Fits a separate random-intercept MAIHDA model (intercept-only \emph{random}
#' effects; any fixed-effect covariates in \code{formula} are still used) within
#' each level of a higher-level grouping variable (for example country, region, or
#' survey wave) and reports how the variance partition coefficient (VPC/ICC) and
#' the between-/within-stratum variance components differ across those groups. When
#' the strata are defined by at least two dimensions it also fits the adjusted model
#' (the dimensions' additive main effects) within each group and reports the per-group
#' \code{pcv} -- the proportional change in between-stratum variance, i.e. the additive
#' share of that group's intersectional inequality.
#'
#' It estimates one VPC per group as a stratified analysis: each group is modelled
#' independently -- the grouping variable itself is not modelled as a crossed
#' random effect, and the strata are not adjusted for it. (A \code{context}
#' argument, if supplied, does add a crossed contextual random intercept
#' \emph{within} each group's model, making each per-group fit contextual
#' cross-classified; the groups themselves remain independently fitted.)
#'
#' The VPC is the \emph{share} of the unexplained variance that lies between strata,
#' not the absolute magnitude of intersectional inequality. Because it is a ratio,
#' a group's VPC can differ from another's because the between-stratum variance
#' differs, because the within-stratum (residual) variance differs, or both -- two
#' groups with the same between-stratum variance can have very different VPCs. To
#' compare the absolute amount of between-stratum (intersectional) variation across
#' groups, read the returned \code{var_between} column, with its interval when there is
#' one, alongside the VPC rather than treating a higher VPC as "more inequality".
#'
#' It is \strong{descriptive}: it reports each group's VPC and between-stratum variance
#' (with intervals when available -- lme4 bootstrap or brms credible intervals) for
#' side-by-side comparison, but does not test whether they differ between groups. The
#' per-group intervals describe each group's own uncertainty; whether two intervals
#' overlap is \emph{not} a valid test of the difference between two groups' VPCs or
#' variances, which would require modelling that difference directly.
#'
#' With few strata in a group, or few levels in a dimension of a crossed-dimensions
#' comparison, the bootstrap interval of a between-stratum variance clearly above zero is
#' too narrow, as is the VPC's: it covers the true value less often than
#' \code{conf_level} says, and mostly lies below it when it misses (see the section
#' Intervals for the variance components of \code{\link{summary.maihda_model}}).
#'
#' @param formula A model formula. Either the shorthand intersectional form
#'   \code{outcome ~ covars + (1 | var1:var2)} (strata are built automatically)
#'   or \code{outcome ~ covars + (1 | stratum)} when \code{data} already contains
#'   a \code{stratum} column from \code{\link{make_strata}}.
#'   Any dimension main effect listed must be written as its bare column name: a
#'   transformed term such as \code{factor(edu)} is rejected, because only a bare
#'   name is recognised as a dimension's main effect and the transform would
#'   otherwise survive into the derived null model. Transform the column in
#'   \code{data} instead (\code{data$edu <- factor(data$edu)}).
#' @param data A data frame containing the variables in \code{formula} and the
#'   grouping variable. An explicit \code{NA} level of the outcome, a grouping column,
#'   \code{context} or \code{group} is a missing value, as in \code{\link{fit_maihda}}.
#' @param group Character string naming the grouping variable in \code{data}
#'   (e.g. \code{"country"}). A separate model is fitted for each non-missing
#'   level.
#' @param engine Modeling engine, "lme4" (default), "brms", "wemix" (the
#'   design-weighted fit; requires \code{sampling_weights} and is selected
#'   automatically when they are supplied with the default engine), or "ordinal"
#'   (cumulative link mixed model via \code{ordinal::clmm()}; selected
#'   automatically for an ordinal family or an ordered-factor outcome).
#' @param family Model family. Default "gaussian". As in \code{\link{fit_maihda}},
#'   a binary outcome is auto-detected once, over the rows of all groups together,
#'   and switched to "binomial" (with a warning) so every group uses the same family.
#'   A family or link without a VPC, such as \code{Gamma(link = "log")}, is an error
#'   before any group is fitted (\code{\link{fit_maihda}} lists those that have one).
#' @param shared_strata Logical. When TRUE (default) intersectional strata are
#'   defined once on the full data so that a stratum denotes the same combination
#'   in every group; this makes the stratum \emph{definitions} comparable across
#'   groups. The cut-points of an auto-binned numeric dimension come from the
#'   analytic rows (see \code{min_group_n}) of all groups together, those of a group
#'   that is skipped or whose fit fails included; to leave a group out, drop its rows
#'   from \code{data}. Note that a group may still not contain every stratum, so two
#'   groups' VPCs can be estimated over different sets of populated strata -- they are
#'   then not strictly directly comparable, and the function warns when this happens.
#'   When FALSE, strata are rebuilt independently within each group (stratum
#'   identities are then not comparable across groups at all).
#' @param min_group_n Minimum size of the \emph{analytic} sample a group must have
#'   to be modelled: the rows its model can use, with covariate transformations
#'   applied and rows with a missing outcome, covariate, stratum dimension or
#'   \code{context} dropped. With \code{engine = "brms"} a missing value in any column
#'   of the formula drops the row, also under a term that gives the row a value, such as
#'   \code{is.na(x)}. Groups with a smaller usable sample are skipped with a warning,
#'   even if they have more raw rows. Default 30.
#' @param bootstrap Logical; compute per-group parametric-bootstrap intervals of the
#'   VPC and, from the same refits, of the between-stratum variance. lme4 engine only.
#'   Default FALSE.
#' @param n_boot Number of bootstrap samples when \code{bootstrap = TRUE}.
#'   Default 1000. The refits can run in parallel; see \code{\link{maihda_parallel}}.
#' @param conf_level Confidence level for the intervals: the lme4 bootstrap intervals,
#'   or the credible intervals a brms comparison always has. Default 0.95. Recorded as
#'   a \code{"conf_level"} attribute on a comparison with intervals.
#' @param autobin Logical passed to \code{\link{make_strata}} controlling tertile
#'   binning of numeric grouping variables. Default TRUE.
#' @param decomposition Per-group additive-vs-interaction decomposition: the two-model
#'   null -> adjusted PCV (\code{"two-model"}, default) or the single crossed-dimensions
#'   model (\code{"crossed-dimensions"}). The crossed-dimensions form requires
#'   \code{shared_strata = TRUE} and at least two stratum dimensions, and adds the
#'   \code{var_additive}, \code{var_interaction}, \code{additive_share} and
#'   \code{interaction_share} columns (in place of \code{pcv} /
#'   \code{var_between_adjusted}); \code{var_between} is then the total between-strata
#'   variance (additive + interaction). See \code{\link{maihda}} for the underlying
#'   model and its caveats.
#' @param context Optional character vector naming higher-level \emph{context}
#'   column(s) in \code{data} (e.g. \code{"school"}, \code{"region"}). Each
#'   per-group fit then becomes a contextual cross-classified model --
#'   \code{outcome ~ covars + (1 | stratum) + (1 | context)} -- so within every
#'   group the stratum random intercept is crossed with the context random
#'   intercept(s). \code{vpc}/\code{var_between} are then the between-stratum
#'   quantities \emph{net of} the context, and two columns report the per-group
#'   context partition: \code{var_context} (the between-context variance, summed
#'   over contexts) and \code{vpc_context} (the contexts' share of the group's
#'   unexplained variance). The per-context split is kept on the
#'   \code{"context_per"} attribute. A per-group subset shrinks each context's
#'   level count, so groups with too few context levels (< 10) to identify the
#'   context variance are named in a single warning. Forwarded to
#'   \code{\link{fit_maihda}}; not available for the \code{wemix}/\code{ordinal}
#'   engines (they fit no crossed random effect), and the \code{context} may not
#'   name the \code{group} variable itself.
#' @param sampling_weights Optional name of a sampling-weight column in
#'   \code{data} for design-weighted per-group fits; see \code{\link{fit_maihda}}.
#'   The column is sliced with each group's rows, so every group is fitted with
#'   its own members' weights. Not compatible with \code{engine = "lme4"},
#'   \code{bootstrap = TRUE}, or (under the wemix engine)
#'   \code{decomposition = "crossed-dimensions"}.
#' @param warn_linear Logical; when \code{TRUE} (default) a one-time warning is
#'   emitted if a numeric stratum-defining dimension enters the per-group
#'   \emph{adjusted} models as a raw linear slope rather than as categorical main
#'   effects, which silently changes the PCV/decomposition interpretation (see
#'   \code{\link{maihda_adjusted_terms}}). Set to \code{FALSE} internally when
#'   \code{\link{maihda}} delegates here, because it has already warned on the same
#'   data.
#' @param estimation Variance-estimation basis for each group's per-group PCV,
#'   \code{"fitted"} (default) or \code{"ML"}; see \code{\link{calculate_pcv}}.
#'   Affects Gaussian \code{lmer} fits only. Recorded as an \code{"estimation"}
#'   attribute on the returned comparison; the basis actually used is recorded as
#'   \code{"estimation_used"} (\code{"mixed"} when a group's ML refit was skipped at
#'   the boundary, leaving it on REML). Both are shown by \code{print()}. An
#'   \code{"ml_variances"} attribute is \code{TRUE} when the groups' fits estimate their
#'   variances by maximum likelihood (\code{glmer}, wemix or ordinal fits, or
#'   \code{lmer} fits made with \code{REML = FALSE}) or the PCVs compare
#'   maximum-likelihood refits (\code{estimation = "ML"}); under the default
#'   \code{estimation} \code{print()} notes it below a table with PCVs, as
#'   \code{\link{calculate_pcv}} does.
#' @param ... Additional arguments passed to \code{\link{fit_maihda}} (and on to
#'   \code{lmer}/\code{glmer}). \code{weights}, \code{subset} and \code{offset} are
#'   an error on the \code{wemix}, \code{brms} and \code{ordinal} engines.
#'
#' @return A \code{data.frame} of class \code{maihda_group_comparison} with one
#'   row per group and columns \code{group}, \code{n}, \code{n_strata},
#'   \code{vpc}, \code{var_between}, \code{var_other}, \code{var_residual} and
#'   \code{status}. When a group's summary supplies intervals -- lme4 percentile
#'   bootstrap intervals with \code{bootstrap = TRUE}, or brms posterior credible
#'   intervals, which need no bootstrapping -- \code{ci_lower}/\code{ci_upper} hold the
#'   interval of the VPC and \code{var_between_lower}/\code{var_between_upper} that of
#'   \code{var_between} (for a crossed-dimensions comparison, of the additive and
#'   interaction variances summed within each refit or draw). When the strata are
#'   defined by at least two dimensions, two further columns report the per-group
#'   null -> adjusted decomposition: \code{pcv} (proportional change in between-stratum
#'   variance when the dimensions' additive main effects are added; computed on the
#'   variance basis set by \code{estimation} -- see \code{\link{calculate_pcv}}),
#'   \code{var_between_adjusted} (a \emph{derived} coherence quantity, reported as
#'   \code{var_between * (1 - pcv)} so it shares the scale of the REML
#'   \code{var_between}/\code{vpc} and the table satisfies
#'   \code{pcv = (var_between - var_between_adjusted) / var_between} exactly -- it is
#'   \strong{not} the adjusted fit's own variance), and
#'   \code{var_between_adjusted_ml} (the adjusted model's \emph{actual}
#'   between-stratum variance, read straight off the adjusted fit on the same basis as
#'   the PCV; under the default \code{estimation = "fitted"} this is the REML variance,
#'   coinciding with \code{var_between_adjusted}, and under \code{estimation = "ML"} it
#'   is the ML variance, differing from \code{var_between_adjusted} only by the small
#'   REML-vs-ML gap in the null variance; despite its name it is not always a
#'   maximum-likelihood estimate; for a \code{brms} fit it is the posterior median of
#'   the adjusted variance, which \code{var_between_adjusted} equals as well). All
#'   three are
#'   \code{NA} for a group whose adjusted fit failed. A fourth column,
#'   \code{pcv_status}, records the decomposition outcome per group:
#'   \code{"ok"} when the PCV was computed, \code{"failed"} when the adjusted model
#'   or PCV errored (\code{pcv} is then \code{NA} and the group is named in a
#'   warning -- the group's own \code{status} can still be \code{"ok"} because its
#'   null VPC model succeeded), and \code{"singular"} when the adjusted fit was
#'   singular and the PCV saturated near 100\% -- \emph{not} warned about, since a
#'   singular adjusted fit is indistinguishable from genuinely additive strata (a
#'   legitimate, common result), so it is flagged only in this column.
#'   These four columns are omitted entirely when the strata have a single
#'   dimension. When \code{context}
#'   is supplied, two further columns report each group's contextual partition:
#'   \code{var_context} (the between-context variance, summed over contexts) and
#'   \code{vpc_context} (the contexts' share of the group's unexplained variance);
#'   the per-context split is on the \code{"context_per"} attribute and the
#'   context name(s) on \code{"context_var"}. These are dropped when no context is
#'   supplied. \code{n} is the size of the group's analytic sample (see
#'   \code{min_group_n}), also for a group that was skipped or whose fit failed.
#'   \code{var_other} is the variance of any additional
#'   random effects and is 0 for the canonical single-stratum model. Groups that
#'   were skipped or failed have \code{NA} metrics and an explanatory
#'   \code{status}; for a failed fit it is \code{"fit failed: "} followed by the
#'   first line of the error, whose whole message is in a warning.
#'
#' @details
#' Robustness: a group whose \emph{analytic} sample has fewer than
#' \code{min_group_n} observations is always skipped with a warning. A group whose
#' analytic sample has fewer than two populated strata is also skipped
#' (VPC is undefined with a single stratum) when the stratum membership is known
#' before fitting -- that is, when \code{shared_strata = TRUE} or \code{data}
#' already carries a \code{stratum} column. Under \code{shared_strata = FALSE}
#' strata are rebuilt inside each group, so a degenerate single-stratum group is
#' instead reported with a "fit failed" status rather than a pre-fit skip. With
#' \code{engine = "brms"} or \code{"wemix"} and a binomial family, a group whose
#' outcome, if it is not \code{cbind()}, \code{trials()} or a proportion, has one value
#' on every analytic row, such as a 0/1 outcome without a 1, is skipped with a warning,
#' since no model of it can be estimated, and so, under \code{brms::bernoulli()}, is a
#' group with any outcome of one value; under lme4, \code{glmer()} refuses such a group
#' by default, and it is reported as a failed fit. With \code{family} left unspecified,
#' an outcome with one value on the analytic rows of all groups together is an error, and
#' a group whose outcome has one value on its own analytic rows is skipped with a
#' warning on every engine, unless the outcome is binary: the family is then binomial
#' and the rules above hold. A
#' singular fit yields a VPC of 0 rather than an error (unlike
#' \code{\link{calculate_pcv}}). A hard fit failure in one group records \code{NA}
#' and a status note without aborting the whole comparison; one warning names the
#' groups whose fit failed and gives each distinct reason once.
#'
#' Fit-quality diagnostics: on every engine, one warning names the groups with a fit
#' problem, and such a group keeps a \code{status} of \code{"ok"} (the fit did
#' complete). A group is named for a singular fit when its between-stratum variance
#' is estimated at zero, so that \code{var_between} and the VPC are 0. A zero in
#' another variance component -- a context, a further random effect, the interaction
#' or a dimension of the crossed-dimensions model -- leaves them as estimated and does
#' not name the group. A group is also named when its model did not converge and, in
#' a two-model decomposition, when its adjusted model did not. The warning says
#' which: an adjusted model affects the group's PCV, not its VPC, and
#' \code{pcv_status} does not record it. A \code{brms} model is named when its
#' largest R-hat is above 1.01 or its sampler had a divergent transition, and is never
#' reported as singular.
#'
#' @examples
#' \donttest{
#' data(maihda_country_data)
#' # How does gender x SES inequality in PISA math scores differ across countries?
#' cmp <- compare_maihda_groups(
#'   math ~ 1 + (1 | gender:ses),
#'   data = maihda_country_data,
#'   group = "country"
#' )
#' print(cmp)
#' plot(cmp, type = "vpc")
#' }
#'
#' @seealso \code{\link{compare_maihda}} for comparing different models on the
#'   same data; \code{\link{plot.maihda_group_comparison}} for visualising the result.
#' @export
#' @importFrom reformulas findbars nobars
#' @importFrom stats update na.omit
compare_maihda_groups <- function(formula, data, group, engine = "lme4",
                                  family = "gaussian", shared_strata = TRUE,
                                  min_group_n = 30, bootstrap = FALSE,
                                  n_boot = 1000, conf_level = 0.95,
                                  autobin = TRUE,
                                  decomposition = c("two-model", "crossed-dimensions"),
                                  context = NULL,
                                  sampling_weights = NULL,
                                  warn_linear = TRUE,
                                  estimation = c("fitted", "ML"),
                                  ...) {
  decomposition <- maihda_resolve_decomposition(decomposition)
  estimation <- match.arg(estimation)
  if (identical(decomposition, "longitudinal")) {
    stop("compare_maihda_groups() does not support decomposition = ",
         "\"longitudinal\" (a per-group longitudinal comparison is out of scope). ",
         "Use maihda(decomposition = \"longitudinal\") on the pooled data.",
         call. = FALSE)
  }
  # ---- input validation ----
  if (!inherits(formula, "formula")) {
    stop("'formula' must be a formula object", call. = FALSE)
  }
  if (decomposition == "crossed-dimensions" && !isTRUE(shared_strata)) {
    stop("decomposition = \"crossed-dimensions\" requires shared_strata = TRUE so the ",
         "stratum dimensions are recorded once on the full data and the crossed-dimensions ",
         "model can be built per group.", call. = FALSE)
  }
  if (!is.data.frame(data)) {
    stop("'data' must be a data frame", call. = FALSE)
  }
  if (!is.character(group) || length(group) != 1 || is.na(group)) {
    stop("'group' must be a single column name.", call. = FALSE)
  }
  if (!group %in% names(data)) {
    stop("Group variable not found in data: ", group, call. = FALSE)
  }

  # Contextual cross-classified comparison: each per-group fit carries the
  # higher-level context random intercept(s). Validate the names/collisions once
  # on the full data (mirrors fit_maihda()); the columns then ride along in each
  # per-group slice and only the name(s) are forwarded to each fit. The
  # wemix/ordinal engines fit no crossed context random effect, so they reject it
  # up front (below) instead of failing every per-group fit.
  context <- maihda_validate_context(context, data)
  if (!is.null(context) && any(context %in% group)) {
    stop("'context' cannot include the group variable '", group, "': it defines ",
         "the stratified comparison (one independent fit per level), not a ",
         "within-group crossed context. Drop it from 'context'.", call. = FALSE)
  }
  # An explicit NA level of the outcome, a grouping column, the context or the group is
  # a missing value in every group's model, as in fit_maihda().
  data <- maihda_na_levels_as_missing(
    data, maihda_na_level_columns(formula, data, context, group),
    "compare_maihda_groups()")$data

  # Not assigned when it is left out: missing(engine) is asked below.
  if (!missing(engine)) {
    engine <- maihda_plain_engine(engine)
  }

  # Sampling weights select the design-weighted engine, mirroring fit_maihda().
  # The weights are a data COLUMN, so the per-group slicing below carries them
  # automatically; only the name is forwarded to each group's fit.
  if (!is.null(sampling_weights)) {
    sampling_weights <- maihda_validate_sampling_weights(sampling_weights, data)
    if (missing(engine)) {
      engine <- "wemix"
      message("compare_maihda_groups(): 'sampling_weights' supplied; using ",
              "engine = \"wemix\" (design-weighted pseudo-maximum-likelihood via ",
              "WeMix). Set 'engine' explicitly to silence this message or to ",
              "choose engine = \"brms\".")
    } else if (identical(engine, "lme4")) {
      stop("Sampling weights are not supported by engine = \"lme4\" (lme4's ",
           "weights are precision weights, not sampling weights). Use ",
           "engine = \"wemix\" or \"brms\".", call. = FALSE)
    }
  }
  # A variable taken out with `-` drops no row, as in fit_maihda().
  if (!identical(engine, "brms")) {
    formula <- maihda_drop_removed_terms(formula)
  }

  # Evaluate the forwarded engine arguments (e.g. weights=/subset=) once, with the
  # data mask, as fit_maihda() does. Capturing them as quosures keeps them working
  # when compare_maihda_groups() is itself called through maihda(). The resulting
  # full-length values are then SLICED per group before both the min_group_n guard
  # and the per-group fit, so an external `weights = w` / `subset = keep` vector
  # (one not stored as a data column) lines up with each group's rows instead of
  # being passed at full length (which fails with a length mismatch or, for a
  # subset, silently recycles onto the wrong rows). Resolved here, BEFORE the
  # engine handshake, so the ordinal pre-check detects the cumulative outcome on
  # the same analytic sample the per-group family resolution uses.
  dot_quos <- rlang::enquos(...)
  # The family is automatic when none is given, or when maihda(group = ) passes the
  # family its own automatic choice resolved, or the app passes its default family,
  # saying so with the internal flag .auto_family. The flag is taken out before the
  # engine arguments are evaluated, so no fit sees it.
  auto_family <- missing(family) || isTRUE(tryCatch(
    rlang::eval_tidy(dot_quos[[".auto_family"]]), error = function(e) FALSE))
  dot_quos[[".auto_family"]] <- NULL
  dot_vals <- lapply(dot_quos, function(q) rlang::eval_tidy(q, data = data))
  # A partial spelling (subse = keep) reaches the engine as subset: rename it before
  # the reads below (see maihda_resolve_engine_dots()).
  dot_vals <- maihda_resolve_engine_dots(dot_vals, engine, family)
  n_full <- nrow(data)
  # A numeric `subset` (e.g. subset = c(1:10, 31:40)) holds GLOBAL row indices into
  # `data`, a recycled logical mask is likewise positional over the full data, and a
  # character subset names rows of the full data. Resolve ALL THREE to a full-length
  # logical mask (character names via rownames(data), by exact %in%) BEFORE the
  # per-group slicing below; otherwise the same vector is reinterpreted relative to
  # each subgroup (numeric index k picks the k-th row of the group, not global row k;
  # a character name is re-matched against the group's de-duplicated row names), so
  # the min_group_n guard and the per-group fit end up selecting different, wrong
  # rows. A character subset was previously left as-is, so slice_full() dropped it
  # from the guard (length != n_full -> NULL) while slice_dots_for_group() still
  # forwarded the whole vector to the fit: the guard ignored the subset (undersized
  # groups slipped through) and lme4's base `[` character indexing partial-matched
  # per group. Store the normalized value back into dot_vals so the per-group fit
  # (slice_dots_for_group) slices it too, not just the row-count guard.
  subset_value <- maihda_normalize_subset(dot_vals[["subset"]], n_full,
                                          rownames(data))
  dot_vals[["subset"]] <- subset_value
  weights_value <- dot_vals[["weights"]]
  # Design weights beside precision weights: refused here, before the normalization
  # below, exactly where fit_maihda() refuses it -- otherwise a zero precision weight
  # would first warn about a sample this call is never going to fit.
  maihda_check_weights_conflict(sampling_weights, dot_vals)
  # Read lme4 precision weights as numbers and normalize invalid ones (zero / negative /
  # non-finite -> NA, the rows lme4 drops) BEFORE family/engine detection, the shared-strata
  # binning, the per-group analytic-size guard (min_group_n), and the per-group fits -- so all
  # of them key off the same analytic sample the engine fits, exactly as fit_maihda()
  # does. Without it a zero-weight row carrying an out-of-sample outcome value flipped
  # the detected family (e.g. gaussian instead of binomial) and inflated a group's
  # analytic n past min_group_n. Updates both `weights_value` (feeding detect_weights
  # and the size guard's slice) and dot_vals$weights (sliced to each per-group fit).
  # Text that is no number is an error of its group's fit, not of the comparison, so it is left
  # for the loop over the groups (`rows` holds no row here). Its row counts until then.
  text_weights <- if (is.character(weights_value)) weights_value
  if (!is.null(weights_value)) {
    weights_value <- maihda_normalize_precision_weights(
      weights_value, n_full, engine, "compare_maihda_groups()", rows = rep(FALSE, n_full))
    dot_vals[["weights"]] <- weights_value
  }
  if (!is.null(text_weights)) {
    weights_value[maihda_weights_no_number(text_weights)] <- 1
  }
  # The rest of the refusals fit_maihda() makes before it fits, made ONCE here
  # instead: per-group, each becomes a "fit failed" status row and a warning, so a
  # call that cannot work at all returned a table of failures rather than saying so.
  # The engine is already final for wemix/brms (the sampling_weights switch above);
  # the ordinal engine can still be selected by the handshake below, so its dots are
  # refused there.
  if (engine %in% c("wemix", "brms")) {
    maihda_refuse_engine_dots(engine, dot_vals)
  }
  # The external offset= (lme4 only) is dropped by na.omit for offset-NA rows, so it
  # must inform family detection and the analytic row count exactly as it does in
  # fit_maihda(); otherwise an offset-NA row carrying an out-of-sample outcome value
  # flips the detected family, or overstates a group's analytic n. It is full-length
  # here and sliced per group below (slice_dots_for_group already slices it for the
  # per-group fit).
  offset_value <- dot_vals[["offset"]]
  # Family detection and the analytic row-count must see the same sample the engine
  # fits. Sampling weights drop non-finite/<= 0 rows (mapped to NA here so the shared
  # row mask drops them); precision weights only drop NA. Mirrors fit_maihda().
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
  # The rows of the groups: `subset`, less the rows without a group, which no group's
  # model fits. The groups are formed below from as.character(), so a row in an explicit
  # NA level has no group either, while NaN makes one. The engine and the family are
  # chosen, and shared strata cut, on these rows.
  grouped_rows <- maihda_row_mask(data, subset = subset_value) &
    !is.na(as.character(data[[group]]))

  # Ordinal (cumulative) family <-> engine handshake, mirroring fit_maihda():
  # the per-group fits receive 'engine' explicitly, so fit_maihda()'s own
  # missing(engine) auto-switch could never fire through them. An ordered-factor
  # outcome under all-default family/engine likewise selects the ordinal engine
  # here (the per-group family resolution below then picks up the family). Detect
  # on the analytic sample (subset/weights applied), not the raw outcome column,
  # so the engine choice cannot contradict the analytic family (e.g. an ordered
  # factor subset to two observed levels resolves binomial, not ordinal, and
  # would otherwise fail every group with an engine/family contradiction). A row
  # without a context or a group is not looked at: no group's model fits it.
  if (missing(family) && missing(engine) && is.null(sampling_weights) &&
      isTRUE(tryCatch(maihda_response_is_ordinal(formula, data,
                                                 subset = grouped_rows,
                                                 weights = detect_weights,
                                                 offset = offset_value,
                                                 extra_vars = context,
                                                 engine = engine),
                      error = function(e) FALSE))) {
    engine <- "ordinal"
    message("compare_maihda_groups(): the outcome is an ordered factor; using ",
            "the cumulative (ordinal) model with engine = \"ordinal\" ",
            "(ordinal::clmm). Specify 'family'/'engine' explicitly to override.")
  }
  if (maihda_family_is_ordinal(
    if (is.function(family)) tryCatch(family(), error = function(e) NULL) else family
  )) {
    if (missing(engine) && is.null(sampling_weights)) {
      engine <- "ordinal"
      message("compare_maihda_groups(): ordinal (cumulative) family; using ",
              "engine = \"ordinal\" (ordinal::clmm). Set 'engine' explicitly to ",
              "silence this message or to choose engine = \"brms\".")
    } else if (identical(engine, "lme4")) {
      stop("lme4 cannot fit a cumulative (ordinal) model. Use engine = ",
           "\"ordinal\" (ordinal::clmm, the default for this family) or ",
           "engine = \"brms\" (brms::cumulative).", call. = FALSE)
    }
  }

  if (!is.character(engine) || length(engine) != 1 ||
      !engine %in% c("lme4", "brms", "wemix", "ordinal")) {
    stop("'engine' should be one of: lme4, brms, wemix, ordinal", call. = FALSE)
  }
  if (identical(engine, "wemix")) {
    if (is.null(sampling_weights)) {
      stop("engine = \"wemix\" is the design-weighted MAIHDA fit and requires ",
           "'sampling_weights' (the sampling-weight column). For an unweighted ",
           "fit use engine = \"lme4\" or \"brms\".", call. = FALSE)
    }
    if (decomposition == "crossed-dimensions") {
      stop("decomposition = \"crossed-dimensions\" needs crossed random effects, ",
           "which WeMix does not fit. Use the default two-model decomposition with ",
           "engine = \"wemix\", or engine = \"brms\" for the crossed-dimensions form.",
           call. = FALSE)
    }
    if (!is.null(context)) {
      stop("engine = \"wemix\" does not support 'context' (WeMix fits no crossed ",
           "random effects). Use engine = \"lme4\" or \"brms\" for a contextual ",
           "cross-classified model.", call. = FALSE)
    }
    # Refused once, here, rather than as a failed fit in every group.
    maihda_wemix_check_offset(formula)
  }
  if (identical(engine, "ordinal")) {
    if (!is.null(sampling_weights)) {
      stop("engine = \"ordinal\" does not support 'sampling_weights'. Use ",
           "engine = \"brms\" for a sampling-weighted cumulative model ",
           "(pseudo-posterior).", call. = FALSE)
    }
    if (decomposition == "crossed-dimensions") {
      stop("decomposition = \"crossed-dimensions\" needs crossed random effects, ",
           "which the ordinal (clmm) engine does not fit. Use the default ",
           "two-model decomposition, or engine = \"brms\" for the ",
           "crossed-dimensions form.", call. = FALSE)
    }
    if (isTRUE(bootstrap)) {
      stop("Bootstrap intervals are not available for engine = \"ordinal\" ",
           "(ordinal::clmm has no simulate()/refit() machinery). Set ",
           "bootstrap = FALSE, or use engine = \"brms\" for posterior credible ",
           "intervals.", call. = FALSE)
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
  # A brms response addition term fit_maihda() refuses (se(), rate(), cens(), ...):
  # refused once, here, rather than as a failed fit in every group.
  if (identical(engine, "brms") && !maihda_family_is_ordinal(
    if (is.function(family)) tryCatch(family(), error = function(e) NULL) else family)) {
    maihda_brms_check_addition_terms(formula)
  }
  if (!is.logical(shared_strata) || length(shared_strata) != 1 || is.na(shared_strata)) {
    stop("'shared_strata' must be TRUE or FALSE.", call. = FALSE)
  }
  if (!is.numeric(min_group_n) || length(min_group_n) != 1 ||
      is.na(min_group_n) || !is.finite(min_group_n) || min_group_n < 1) {
    stop("'min_group_n' must be a single positive number.", call. = FALSE)
  }
  if (!is.logical(bootstrap) || length(bootstrap) != 1 || is.na(bootstrap)) {
    stop("'bootstrap' must be TRUE or FALSE.", call. = FALSE)
  }
  if (bootstrap) {
    if (engine != "lme4") {
      stop("Bootstrap VPC confidence intervals are only supported for the lme4 engine.",
           call. = FALSE)
    }
    bootstrap_args <- maihda_validate_bootstrap_args(n_boot, conf_level)
    n_boot <- bootstrap_args$n_boot
    conf_level <- bootstrap_args$conf_level
  }
  # Without a bootstrap too: each group's summary() refuses an impossible level, but
  # only once the group's model is fitted, which would report every group as a failed fit.
  conf_level <- maihda_validate_conf_level(conf_level)

  # `dot_vals`, `n_full`, `subset_value`, `weights_value` and `detect_weights`
  # were resolved above (before the engine handshake) so the ordinal pre-check and
  # the family resolution below both see the same analytic sample. Define the
  # per-group slicers that consume them.
  # Per-group slice of a single full-length value (used for the row-count guard).
  slice_full <- function(val, idx) {
    if (is.null(val) || length(val) != n_full) return(NULL)
    val[idx]
  }
  # Per-group view of all forwarded dots: full-length atomic vectors (weights,
  # subset, offset, ...) are sliced to the group's rows; scalars and objects
  # (control, REML, nAGQ, ...) are passed through unchanged.
  slice_dots_for_group <- function(idx) {
    lapply(dot_vals, function(v) {
      if (is.atomic(v) && is.null(dim(v)) && length(v) == n_full) v[idx] else v
    })
  }

  # ---- resolve family once for every group (mirrors fit_maihda) ----
  # Detect on the analytic rows of all groups together (transformations, subset and
  # weight-NA applied, rows without a context or a group left out), not the raw outcome
  # column. Under the automatic family, an outcome with one value on those rows is
  # refused before a family is chosen, as in fit_maihda().
  if (auto_family) {
    maihda_stop_constant_outcome(formula, data, subset = grouped_rows,
                                 weights = detect_weights, offset = offset_value,
                                 extra_vars = context, engine = engine)
  }
  if (missing(family)) {
    is_binary <- tryCatch(
      maihda_response_is_binary(formula, data, subset = grouped_rows,
                                weights = detect_weights, offset = offset_value,
                                extra_vars = context, engine = engine),
      error = function(e) FALSE)
    if (isTRUE(is_binary)) {
      warning("The outcome variable appears to be binary. Using family = 'binomial' ",
              "for every group. To fit linear probability models, specify ",
              "family = 'gaussian' explicitly.", call. = FALSE)
      family <- "binomial"
    } else if (isTRUE(tryCatch(
      maihda_response_is_ordinal(formula, data, subset = grouped_rows,
                                 weights = detect_weights, offset = offset_value,
                                 extra_vars = context, engine = engine),
      error = function(e) FALSE))) {
      warning("The outcome variable is an ordered factor. Using the cumulative ",
              "(ordinal) model, family = 'ordinal', for every group. Specify a ",
              "family explicitly to override.", call. = FALSE)
      family <- "ordinal"
    }
  }

  # `family` may be supplied as a (possibly uncalled) family function such as
  # stats::gaussian -- a documented form that fit_maihda accepts. Evaluate it to a
  # family object now so the per-group fits and the family metadata recorded on the
  # result (attr "family", read below as family$family) treat it identically to a
  # family object, rather than erroring on the closure.
  if (is.function(family)) {
    family <- family()
  }

  # The remaining family <-> engine refusals fit_maihda() makes, applied once on the
  # resolved family rather than per group (see the block above). `family` itself is
  # left as given, so the per-group fits resolve it exactly as they did before.
  fam_obj <- maihda_resolve_family_spec(family)
  if (identical(engine, "ordinal") && !maihda_family_is_ordinal(fam_obj)) {
    stop("engine = \"ordinal\" fits cumulative (ordinal) models; supply ",
         "family = \"ordinal\" / maihda_cumulative() (or let an ordered-factor ",
         "outcome select it automatically).", call. = FALSE)
  }
  if (identical(engine, "wemix")) {
    maihda_wemix_check_family(fam_obj)
  }
  # A group's row is its VPC, so a family without one is refused here: met inside the
  # per-group fits it would report every group as a failed fit.
  maihda_check_vpc_family(fam_obj, engine, "compare_maihda_groups()")
  # So are weights that lme4 cannot apply, on the rows of any group.
  maihda_refuse_negbin_weights(engine, fam_obj, weights_value, rows = grouped_rows)
  # The model a group whose outcome has one value is skipped for, or NULL.
  constant_binary_model <- maihda_constant_binary_model(engine, fam_obj)
  # Under the automatic family, a group whose outcome has one value is skipped
  # whatever the engine, unless the family taken is binomial: then brms and WeMix skip
  # such a group under constant_binary_model, and glmer refuses it itself.
  skip_constant_group <- auto_family && !identical(fam_obj$family, "binomial")

  # ---- build shared strata (or defer to per-group) and the fitting formula ----
  # Shared numeric strata must be auto-binned on the pooled ANALYTIC sample -- the
  # analytic rows of every group -- not on every raw input row. Otherwise a
  # row excluded by subset=, a missing/zero weight, a missing offset, missingness, a
  # missing context or a missing group still shifts the tertile cut-points, silently
  # redefining OTHER rows' strata, so compare_maihda_groups(data, subset = keep)
  # disagrees with fitting the pre-filtered data (different bins -> different VPCs).
  # The analytic rows of a group that is skipped below, or whose fit fails, do count:
  # the strata are defined over the groups in the data, so min_group_n decides which
  # groups are modelled and never moves another group's estimates. maihda(group = )'s
  # overall model fits those rows too, so its cut-points and the comparison's agree
  # unless a row has no group.
  # The same rows as fit_maihda()'s strata_bin_rows, less those without a group
  # (grouped_rows above). Per-group (non-shared) strata are binned inside each
  # fit_maihda() call on that group's rows, so they need no pooled mask here.
  bin_rows <- NULL
  if (isTRUE(shared_strata)) {
    bin_rows <- maihda_strata_bin_rows(formula, data, subset = grouped_rows,
                                       weights = detect_weights, offset = offset_value,
                                       extra_vars = context, engine = engine)
  }
  prepared <- maihda_prepare_group_strata(formula, data, shared_strata, autobin,
                                          bin_rows = bin_rows)
  data <- prepared$data
  fit_formula <- prepared$formula

  # Whether to run a per-group additive-vs-interaction decomposition. Both forms need
  # at least two stratum dimensions (with one dimension there is no intersection to
  # decompose). do_decomp = the two-model null -> adjusted PCV; do_cc = the single
  # crossed-dimensions model. When neither runs the decomposition columns are dropped.
  decomp_vars <- prepared$strata_vars
  has_two_dims <- !is.null(decomp_vars) && length(decomp_vars) >= 2
  if (decomposition == "crossed-dimensions" && !has_two_dims) {
    stop("decomposition = \"crossed-dimensions\" needs at least two stratum dimensions, ",
         "but the strata are defined by a single dimension (",
         paste(decomp_vars, collapse = ", "), ").", call. = FALSE)
  }
  do_cc <- decomposition == "crossed-dimensions" && has_two_dims
  do_decomp <- decomposition == "two-model" && has_two_dims

  strata_attr_names <- c("strata_info", "strata_vars", "strata_sep", "strata_autobin_info")
  carried_attrs <- stats::setNames(
    lapply(strata_attr_names, function(a) attr(data, a)),
    strata_attr_names
  )

  # When a per-group decomposition will run, the BASE model fitted below must be the
  # NULL (covariates only): the two-model PCV compares it against an adjusted model
  # that ADDS the dimensions' additive main effects, and the crossed-dimensions form
  # enters those dimensions as random effects. If the supplied formula already lists
  # the dimension main effects (e.g. math ~ gender + ses + (1 | gender:ses)), strip
  # them here -- exactly as maihda() does before it delegates -- so the adjusted model
  # does not re-add the same terms (collapsing PCV to 0/NA and pinning the stratum
  # variance to a singular boundary) and the crossed-dimensions model does not enter a
  # dimension as both a fixed and a random effect. Idempotent when maihda() already
  # stripped them, and a no-op for the bare shorthand (1 | a:b) that carries no main
  # effects. An auto-binned numeric dimension is reconstructed as its tertile factor
  # (.maihda_dim_*) for the comparison, which a user formula never names, so it is
  # left in place -- matching maihda()'s quoted-term presence test.
  if (do_decomp || do_cc) {
    dim_terms <- maihda_adjusted_terms(decomp_vars,
                                       carried_attrs[["strata_autobin_info"]],
                                       data)$terms
    # Reject a stratum dimension written in transformed form (e.g. `factor(gender)`):
    # the main-effect stripping below matches bare column names only, so the transform
    # would stay in every group's null model and corrupt that group's PCV. (maihda()
    # catches this earlier; this guards a direct call.)
    maihda_check_no_transformed_dimension(fit_formula, decomp_vars, dim_terms,
                                          fn = "compare_maihda_groups")
    # Reject a fixed interaction involving a stratum dimension (`gender * ses`, or
    # `age * gender` with a covariate). Stripping only the main effects below would
    # leave the interaction in place: among dimensions it duplicates the (1 | stratum)
    # random intercept and drives every group's PCV to NA; with a covariate it survives
    # into every group's null model, which then already adjusts for that dimension.
    # (maihda() catches this earlier; this guards a direct call.)
    maihda_check_no_dimension_interaction(fit_formula, decomp_vars, dim_terms,
                                          fn = "compare_maihda_groups")
    # Warn once about any numeric stratum dimension entering the per-group adjusted
    # models as a raw linear term. Suppressed (warn_linear = FALSE) when maihda()
    # delegates here, because it already warned on the same overall data.
    if (isTRUE(warn_linear)) {
      maihda_warn_linear_strata_dims(decomp_vars,
                                     carried_attrs[["strata_autobin_info"]], data,
                                     fn = "compare_maihda_groups")
    }
    supplied_fixed <- attr(stats::terms(maihda_nobars(fit_formula)),
                           "term.labels")
    present_terms <- dim_terms[
      vapply(dim_terms, maihda_quote_name, character(1)) %in% supplied_fixed]
    # maihda_drop_fixed_terms() quotes each term through maihda_quote_name() -- the
    # same path used to DETECT them against supplied_fixed, so a name containing a
    # backtick cannot make the two disagree -- and keeps the grand mean that a
    # no-intercept spelling of the same model would otherwise lose with the
    # dimensions. (maihda() does this before delegating here; this guards a direct
    # call, where every group's var_between would otherwise absorb the outcome mean.)
    fit_formula <- maihda_drop_fixed_terms(fit_formula, present_terms, data,
                                           notify = TRUE,
                                           fn = "compare_maihda_groups")
  }

  group_values <- as.character(data[[group]])
  group_levels <- sort(unique(group_values[!is.na(group_values)]))
  if (length(group_levels) == 0) {
    stop("Group variable '", group, "' has no non-missing levels.", call. = FALSE)
  }

  rows <- vector("list", length(group_levels))
  # Groups to name, on any engine, in one aggregated fit-quality warning after the
  # loop. singular_groups: the fit is singular and the zero is the between-stratum
  # variance (maihda_between_variance_singular()); a zero in another variance
  # component names no group. nonconverged_groups: the group's own model did not
  # converge. adjusted_nonconverged_groups: the adjusted model of its two-model
  # decomposition did not, and a PCV was computed from it. A brms fit is never
  # recorded as singular, and counts as not converged when its largest R-hat is above
  # 1.01 or its sampler had a divergent transition (maihda_fit_diagnostics()).
  singular_groups <- character(0)
  nonconverged_groups <- character(0)
  adjusted_nonconverged_groups <- character(0)
  # Set of strata actually populated in each successfully fitted group, used to
  # warn when shared strata still leave groups with different stratum support
  # (their VPCs are then estimated over different level sets).
  populated_strata <- list()
  # For a contextual comparison: the per-context between-context variances of each
  # fitted group (a named numeric vector), stashed on the "context_per" attribute
  # so the summed table columns keep the per-context split available. And the
  # group x context cells whose context level count is too small to identify the
  # context variance, aggregated into a single weak-identification warning below.
  context_per <- list()
  weak_context_cells <- character(0)
  # Groups whose own model could not be fitted, with the whole error message, for one
  # aggregated warning after the loop (the status cell keeps the message's first line).
  fit_failed_groups <- list()
  # Per-group PCV decomposition (two-model mode) can fail even when the group's null
  # VPC model succeeds -- e.g. a stratum dimension that is constant within the group
  # makes the adjusted model's main effect a one-level factor no engine can fit. Those
  # failures are genuine and must not be silent: collect the reason per group
  # (pcv_failed_groups) for an aggregated warning, and, for a group whose error is that
  # one-level factor, the dimensions concerned (pcv_single_level_dims), so the warning
  # names that cause where it applies and nowhere else. A group whose adjusted fit is
  # merely SINGULAR (PCV saturated near 100%) is NOT an error and NOT warned about -- a
  # singular adjusted fit is indistinguishable from genuinely additive strata (the
  # common, legitimate MAIHDA result), so it is recorded only in the pcv_status column
  # ("singular") for the analyst to read, not surfaced as a caution.
  pcv_failed_groups <- list()
  pcv_single_level_dims <- list()
  # Set when any group's per-group calculate_pcv() reports a "mixed" basis (estimation =
  # "ML" but a boundary model kept its REML fit), so the header does not claim a pure ML
  # comparison for the whole table when one group's comparison was partly REML.
  any_mixed_basis <- FALSE
  # Set when any group's variances are maximum-likelihood estimates (its own fit, or
  # the pair its PCV compares), as calculate_pcv() records it, so print() can say so.
  any_ml_variances <- FALSE

  for (gi in seq_along(group_levels)) {
    g <- group_levels[gi]
    idx <- which(as.character(data[[group]]) == g)
    sub <- data[idx, , drop = FALSE]
    # base `[` drops custom attributes; re-attach so fit_maihda sees the strata
    for (a in strata_attr_names) {
      attr(sub, a) <- carried_attrs[[a]]
    }

    # The analytic sample the model will actually fit: the rows surviving the model
    # frame (covariate transformations applied; rows missing, excluded by `subset`, or
    # carrying a missing weight dropped) that have a value of every `context`, which
    # fit_maihda() adds to the formula only when it fits. These are the rows the shared
    # cut-points are taken from, here selected on this group alone, as its fit will do.
    # min_group_n guards their number, not the raw group row count, so a group with
    # enough raw rows but a tiny usable sample is still skipped.
    analytic_rows <- maihda_strata_bin_rows(
      fit_formula, sub,
      subset = slice_full(subset_value, idx),
      # Rows with a non-finite or <= 0 sampling weight are dropped by the weighted
      # engines, so count the analytic sample the same way: mask those weights to NA
      # (the weight column is part of `sub`, already sliced to this group's rows).
      weights = if (!is.null(sampling_weights)) {
        maihda_sampling_weight_mask(sub[[sampling_weights]])
      } else {
        slice_full(weights_value, idx)
      },
      # An offset-NA row is dropped by na.omit too, so exclude it from the analytic
      # row count / min_group_n guard just as the engine's fit will (offset sliced to
      # this group's rows).
      offset = slice_full(offset_value, idx),
      extra_vars = context, engine = engine
    )
    n_g <- sum(analytic_rows)
    row <- data.frame(
      group = g, n = n_g, n_strata = NA_integer_,
      vpc = NA_real_, var_between = NA_real_, var_other = NA_real_,
      var_residual = NA_real_,
      pcv = NA_real_, var_between_adjusted = NA_real_,
      var_between_adjusted_ml = NA_real_, pcv_status = NA_character_,
      var_additive = NA_real_, var_interaction = NA_real_,
      additive_share = NA_real_, interaction_share = NA_real_,
      var_context = NA_real_, vpc_context = NA_real_,
      ci_lower = NA_real_, ci_upper = NA_real_,
      var_between_lower = NA_real_, var_between_upper = NA_real_,
      status = NA_character_, stringsAsFactors = FALSE
    )

    # pre-fit guards (only when a stratum column is already present, i.e. shared).
    # Count populated strata on the ANALYTIC rows (the rows the model actually
    # fits), not the raw subgroup: a group with >= 2 raw strata but only one stratum
    # left after missing-row removal must be skipped as VPC-undefined here, otherwise
    # lme4 fails later with "grouping factors must have > 1 sampled level".
    if ("stratum" %in% names(sub)) {
      row$n_strata <- length(unique(stats::na.omit(sub$stratum[analytic_rows])))
    }
    if (n_g < min_group_n) {
      row$status <- sprintf("skipped: analytic n = %d < min_group_n = %g", n_g, min_group_n)
      warning(sprintf("Group '%s' has %d analytic rows (< min_group_n = %g); skipped.",
                      g, n_g, min_group_n), call. = FALSE)
      rows[[gi]] <- row
      next
    }
    if (!is.na(row$n_strata) && row$n_strata < 2) {
      row$status <- sprintf("skipped: %d populated stratum (VPC undefined)", row$n_strata)
      warning(sprintf("Group '%s' has %d populated stratum; VPC is undefined, skipped.",
                      g, row$n_strata), call. = FALSE)
      rows[[gi]] <- row
      next
    }
    # A binomial or Bernoulli outcome with one value on every analytic row of the group
    # (no event, or nothing but events) has no model under brms or WeMix, which
    # fit_maihda() refuses (maihda_stop_constant_binary()); glmer refuses it itself.
    if (!is.null(constant_binary_model)) {
      constant <- maihda_constant_binary_response(fit_formula, sub,
                                                  model = constant_binary_model,
                                                  subset = analytic_rows, engine = engine)
      if (!is.null(constant)) {
        value_text <- maihda_constant_value_text(constant$value)
        row$status <- sprintf("skipped: outcome is %s on all %d rows (no %s model)",
                              value_text, constant$n, constant_binary_model)
        warning(sprintf(paste0("Group '%s': the outcome '%s' is %s on all %d analytic ",
                               "rows, so a %s model of it cannot be estimated; skipped."),
                        g, maihda_constant_outcome_label(fit_formula), value_text,
                        constant$n, constant_binary_model), call. = FALSE)
        rows[[gi]] <- row
        next
      }
    }
    if (skip_constant_group) {
      constant <- maihda_constant_response(fit_formula, sub, subset = analytic_rows,
                                           engine = engine)
      if (!is.null(constant)) {
        value_text <- maihda_constant_value_text(constant$value)
        row$status <- sprintf("skipped: outcome is %s on all %d rows (no model)",
                              value_text, constant$n)
        warning(sprintf(paste0("Group '%s': the outcome '%s' is %s on all %d analytic ",
                               "rows, so no model of it can be estimated; skipped."),
                        g, maihda_constant_outcome_label(fit_formula), value_text,
                        constant$n), call. = FALSE)
        rows[[gi]] <- row
        next
      }
    }

    # Fit the per-group model. In crossed-dimensions mode this is the single
    # crossed-dimensions model (dimension REs + intersection RE); otherwise the
    # canonical single-stratum model. Both share the fit/summary/error plumbing.
    fit_obj <- tryCatch(
      {
        # The fit gets numbers, so a weight that is no number is refused for it here.
        if (!is.null(text_weights)) {
          maihda_weights_as_numbers(
            text_weights[idx], "fit_maihda()",
            rows = maihda_lme4_rows(fit_formula, sub, subset = slice_full(subset_value, idx),
                                    offset = slice_full(offset_value, idx),
                                    extra_vars = context))
        }
        # Pass the per-group SLICED dot values (not the raw full-length `...`) so
        # weights/subset/offset align with this group's rows.
        if (do_cc) {
          cc <- maihda_cross_classified_formula(
            fit_formula, decomp_vars, carried_attrs[["strata_autobin_info"]], sub,
            context = context)
          model <- do.call(
            fit_maihda,
            c(list(cc$formula, cc$data, engine = engine, family = family,
                   context = context, sampling_weights = sampling_weights),
              slice_dots_for_group(idx))
          )
          model$cc_info <- list(dim_groups = cc$dim_groups,
                                interaction_group = cc$interaction_group,
                                dim_labels = decomp_vars)
        } else {
          model <- do.call(
            fit_maihda,
            c(list(fit_formula, sub, engine = engine, family = family,
                   context = context, sampling_weights = sampling_weights),
              slice_dots_for_group(idx))
          )
        }
        summ <- maihda_without_separation_warning(
          summary(model, bootstrap = bootstrap, n_boot = n_boot, conf_level = conf_level))
        list(model = model, summ = summ, error = NULL)
      },
      error = function(e) list(model = NULL, summ = NULL, error = maihda_error_text(e))
    )

    if (!is.null(fit_obj$error)) {
      # The cell holds the first line of the message; the aggregated warning raised
      # after the loop gives all of it.
      row$status <- paste0("fit failed: ", maihda_first_line(fit_obj$error))
      fit_failed_groups[[g]] <- fit_obj$error
      rows[[gi]] <- row
      next
    }

    row$vpc <- fit_obj$summ$vpc$estimate
    # Report the analytic sample size actually used by the model (lme4 drops rows
    # with missing outcome/covariates), not the raw group row count.
    analytic_n <- maihda_nobs(fit_obj$model$model)
    if (is.finite(analytic_n)) row$n <- as.integer(analytic_n)
    group_strata <- sort(unique(stats::na.omit(as.character(fit_obj$model$data$stratum))))
    row$n_strata <- length(group_strata)
    populated_strata[[g]] <- group_strata
    row$status <- "ok"
    if (maihda_pcv_ml_variances(fit_obj$model)) any_ml_variances <- TRUE

    # Contextual partition (when context = ): summary()$context carries the summed
    # between-context variance and the contexts' total share of the unexplained
    # variance; row$vpc above is already the between-stratum share NET of the
    # context. Read the same way in both the two-model and crossed-dimensions
    # branches (all four summary builders expose these fields). The per-context
    # split is stashed for the "context_per" attribute so the summed table columns
    # do not lose it. A per-group subset shrinks each context's level count, so
    # flag the group x context cells whose analytic sample holds too few context
    # levels (< 10, the documented weak-identification threshold) for one
    # aggregated warning after the loop.
    if (!is.null(context) && !is.null(fit_obj$summ$context)) {
      cs <- fit_obj$summ$context
      row$var_context <- cs$context_var_total
      row$vpc_context <- cs$vpc_context_total
      if (!is.null(cs$per_context)) context_per[[g]] <- cs$per_context
      for (cv in context) {
        n_lvl <- length(unique(stats::na.omit(fit_obj$model$data[[cv]])))
        if (is.finite(n_lvl) && n_lvl < .maihda_context_few_levels) {
          weak_context_cells <- c(weak_context_cells,
                                  sprintf("%s x %s (%d level%s)", g, cv, n_lvl,
                                          if (n_lvl == 1) "" else "s"))
        }
      }
    }

    if (do_cc) {
      # Crossed-dimensions partition read from the single fit: var_between is the total
      # between-strata variance (additive + interaction); the additive share is the
      # crossed-dimensions analogue of the PCV.
      dcmp <- fit_obj$summ$decomposition
      row$var_between <- dcmp$between_var
      row$var_residual <- dcmp$within_var
      row$var_other <- 0
      row$var_additive <- dcmp$additive_var
      row$var_interaction <- dcmp$interaction_var
      row$additive_share <- dcmp$additive_share
      row$interaction_share <- dcmp$interaction_share
    } else {
      vc <- fit_obj$summ$variance_components
      row$var_between <- vc$variance[vc$component == "Between-stratum (random)"][1]
      row$var_residual <- vc$variance[vc$component == "Within-stratum (residual)"][1]
      # Variance of any additional random effects (0 for the canonical single
      # stratum model). Captured so the VPC, the variance columns, and the
      # components plot stay mutually consistent when extra random effects exist.
      other_var <- vc$variance[vc$component == "Other random effects"]
      row$var_other <- if (length(other_var) > 0) sum(other_var) else 0

      # Per-group PCV decomposition: fit the adjusted model (null + the dimensions'
      # additive main effects) on this group's same sample/strata and record the
      # proportional change in between-stratum variance. The adjusted formula uses the
      # global (shared) auto-bin recipe carried on the fitted model, so binned factors
      # match across groups. A failure here (a singular adjusted fit, or zero null
      # between-variance) leaves pcv as NA without aborting the comparison.
      if (do_decomp) {
        af <- maihda_adjusted_formula(fit_obj$model$formula, fit_obj$model$strata_vars,
                                      fit_obj$model$strata_autobin_info,
                                      fit_obj$model$original_data)
        if (!is.null(af)) {
          # Optimistic default, overwritten to "failed"/"singular" below. The adjusted
          # fit and calculate_pcv() are the only steps here that can fail while the
          # group's null VPC model already succeeded, so isolate their error, record
          # it, and surface it: a NULL pcv_obj must not read as a successful (but
          # empty) decomposition with status still "ok".
          row$pcv_status <- "ok"
          adj_model <- NULL
          pcv_err <- NULL
          pcv_one_level <- FALSE
          pcv_obj <- tryCatch({
            adj_model <- do.call(
              fit_maihda,
              c(list(af$formula, af$data, engine = engine, family = family,
                     context = context, sampling_weights = sampling_weights),
                slice_dots_for_group(idx))
            )
            calculate_pcv(fit_obj$model, adj_model, estimation = estimation)
          }, error = function(e) {
            pcv_err <<- maihda_error_text(e)
            pcv_one_level <<- maihda_one_level_factor_error(e)
            NULL
          })
          if (!is.null(pcv_obj)) {
            if (identical(pcv_obj$estimation_used, "mixed")) any_mixed_basis <- TRUE
            if (isTRUE(pcv_obj$ml_variances)) any_ml_variances <- TRUE
            row$pcv <- pcv_obj$pcv
            # Report the adjusted between-stratum variance on the SAME scale as
            # var_between / vpc (the REML single-model VPC variance), so the table stays
            # internally coherent: PCV = (var_between - var_between_adjusted) /
            # var_between. The PCV itself is calculate_pcv()'s value on the requested
            # `estimation` basis: with the default "fitted" it uses the REML variances
            # (so this derived value coincides with the adjusted fit's own REML
            # variance below), and with "ML" the small REML-vs-ML gap in the null
            # variance is absorbed here rather than left as an apparent inconsistency
            # between the columns. NOTE: this is a derived bookkeeping value, NOT the
            # adjusted fit's own variance.
            row$var_between_adjusted <- row$var_between * (1 - pcv_obj$pcv)
            # The adjusted MODEL's actual between-stratum variance, read straight off
            # the adjusted fit on the SAME basis the PCV was computed on (var_model2
            # from calculate_pcv() -- REML for the default estimation = "fitted", ML for
            # estimation = "ML"). Unlike var_between_adjusted above, this is the literal
            # "adjusted between-stratum variance"; it differs from var_between_adjusted
            # only by any REML-vs-ML gap in the null variance (zero under "fitted"). The
            # "_ml" suffix is retained for output-schema continuity.
            row$var_between_adjusted_ml <- pcv_obj$var_model2
            # A singular adjusted fit pins the adjusted between-stratum variance at the
            # boundary (~0), so the PCV saturates near 100%. Record it in pcv_status
            # (separately from an outright failure) so the near-100% value can be read
            # with the right caveat -- but do NOT warn: a singular adjusted fit cannot be
            # distinguished from genuinely additive strata, which is a legitimate (and
            # common) MAIHDA result, so a caution would misfire on the normal case.
            adj_singular <- isTRUE(tryCatch(adj_model$diagnostics$singular,
                                            error = function(e) FALSE))
            if (adj_singular && is.finite(pcv_obj$pcv) && pcv_obj$pcv >= 0.999) {
              row$pcv_status <- "singular"
            }
            # A PCV computed from an adjusted model that did not converge is reported
            # like any other, so the group is named for that model in the fit-quality
            # warning. pcv_status does not record it, as status does not for a group
            # whose own model did not converge.
            if (isFALSE(adj_model$diagnostics$converged)) {
              adjusted_nonconverged_groups <- c(adjusted_nonconverged_groups, g)
            }
          } else {
            # Adjusted fit or PCV computation failed: pcv stays NA, but record WHY and
            # mark this group's decomposition failed, so it is not reported as a silent
            # success. An aggregated warning naming the groups is raised after the loop.
            row$pcv_status <- "failed"
            pcv_failed_groups[[g]] <- if (is.null(pcv_err) || !nzchar(pcv_err)) {
              "unknown error"
            } else {
              pcv_err
            }
            # maihda_one_level_factor_error() tells a one-level factor; the strata the
            # group's null fit populated tell which dimension it is.
            if (pcv_one_level) {
              pcv_single_level_dims[[g]] <- maihda_single_level_dims(fit_obj$model)
            }
          }
        }
      }
    }

    # Flag fit-quality problems (singular / non-converged) for an aggregated
    # warning. The fit still "succeeded" (status stays "ok"). A singular fit names
    # the group only when the zero is the between-stratum variance, so that
    # var_between and the VPC are 0: the stratum variance, or in the
    # crossed-dimensions model every dimension and the interaction together. On lme4 a
    # fit is also singular for a zero in one of those terms alone, in a context or in a
    # further random effect, which leaves var_between and the VPC as estimated.
    diag <- fit_obj$model$diagnostics
    between_blocks <- if (do_cc) {
      c(unname(fit_obj$model$cc_info$dim_groups),
        fit_obj$model$cc_info$interaction_group)
    } else {
      "stratum"
    }
    if (maihda_between_variance_singular(diag, between_blocks)) {
      singular_groups <- c(singular_groups, g)
    }
    if (isFALSE(diag$converged)) nonconverged_groups <- c(nonconverged_groups, g)

    # Keep whatever interval the summary provides -- an lme4 bootstrap CI or a
    # brms posterior credible interval -- rather than only the bootstrap flag,
    # which dropped brms intervals.
    if (maihda_vpc_has_interval(fit_obj$summ$vpc)) {
      row$ci_lower <- fit_obj$summ$vpc$ci_lower
      row$ci_upper <- fit_obj$summ$vpc$ci_upper
    }
    # The interval of var_between, from the refits or draws that gave the VPC's.
    between_ci <- maihda_between_stratum_variance_ci(fit_obj$summ)
    row$var_between_lower <- between_ci[1]
    row$var_between_upper <- between_ci[2]

    rows[[gi]] <- row
  }

  # One warning for the groups whose own model could not be fitted (NA estimates and a
  # "fit failed" status), giving each distinct reason once with the groups it applies
  # to: the same error in every group is one message, not one per group.
  if (length(fit_failed_groups) > 0) {
    warning("compare_maihda_groups(): the model fit failed for group(s) ",
            paste(names(fit_failed_groups), collapse = ", "),
            ". Their estimates are NA and status gives the first line of the reason.\n",
            paste(maihda_failure_entries(fit_failed_groups), collapse = "\n"),
            call. = FALSE)
  }

  # Even with shared/global strata, groups can end up with different *populated*
  # strata (some combinations are simply absent in a given group). Each group's VPC
  # is then estimated over a different set of strata, so the VPCs are not strictly
  # directly comparable; warn (this does not apply to shared_strata = FALSE, where
  # the strata are explicitly per-group and already documented as non-comparable).
  if (isTRUE(shared_strata) && length(populated_strata) >= 2) {
    distinct_supports <- unique(populated_strata)
    if (length(distinct_supports) > 1) {
      support_sizes <- vapply(populated_strata, length, integer(1))
      warning("compare_maihda_groups(): groups have different populated strata (",
              paste(sprintf("%s: %d", names(populated_strata), support_sizes),
                    collapse = ", "),
              "). Even with shared_strata = TRUE each group's VPC is estimated over ",
              "the strata present in that group, so VPCs based on different stratum ",
              "support are not strictly directly comparable.", call. = FALSE)
    }
  }

  # Single aggregated warning naming the groups with a fit problem: a between-stratum
  # variance estimated at zero or a model that did not converge (their VPC is to be
  # read with caution), or an adjusted model that did not converge (their PCV is).
  fit_quality <- maihda_group_fit_quality_message(engine, singular_groups,
                                                  nonconverged_groups,
                                                  adjusted_nonconverged_groups)
  if (!is.null(fit_quality)) {
    warning(fit_quality, call. = FALSE)
  }

  # Contextual weak identification: stratifying by group shrinks each group x
  # context cell, so a context that identifies its variance on the pooled data can
  # have too few levels within a group. Name the offending cells in one warning so
  # the per-group context variances there are read with caution, worded for the
  # engine that fitted them (maihda_weak_context_message()).
  weak_context <- maihda_weak_context_message(engine, weak_context_cells)
  if (!is.null(weak_context)) {
    warning(weak_context, call. = FALSE)
  }

  # Aggregated warning for per-group PCV decompositions that FAILED even though the
  # group's null VPC model succeeded (pcv is NA, pcv_status = "failed"). Without this
  # the missing PCV is silent and the row still reads status = "ok"; name the groups
  # and their error so an incomplete decomposition is never mistaken for a successful
  # one. Each distinct reason is given once with the groups it applies to. A stratum
  # dimension with a single level in a group is named as the cause for the groups whose
  # error was that one-level factor, and for no other failure.
  if (length(pcv_failed_groups) > 0) {
    warning("compare_maihda_groups(): the per-group PCV decomposition failed for ",
            "group(s) ", paste(names(pcv_failed_groups), collapse = ", "),
            ". Their null VPC model succeeded (status = \"ok\") but the adjusted ",
            "model or PCV did not, so pcv is NA and pcv_status = \"failed\".\n",
            paste(maihda_failure_entries(pcv_failed_groups, pcv_single_level_dims),
                  collapse = "\n"),
            call. = FALSE)
  }
  # A singular adjusted fit (pcv_status = "singular", PCV saturated near 100%) is NOT
  # warned about: it is indistinguishable from genuinely additive strata, a legitimate
  # and common MAIHDA result, so it is signalled only through the pcv_status column
  # rather than a caution that would fire on every additive comparison.

  out <- do.call(rbind, rows)
  # Drop a pair of interval columns only when no group supplied one (e.g. unbootstrapped
  # lme4); brms groups carry posterior credible intervals without bootstrap.
  interval_level <- NULL
  for (pair in list(c("ci_lower", "ci_upper"), c("var_between_lower", "var_between_upper"))) {
    if (all(is.na(out[pair]))) out[pair] <- NULL else interval_level <- conf_level
  }
  # Keep only the decomposition columns for the mode that ran: the two-model PCV
  # columns (pcv, var_between_adjusted, var_between_adjusted_ml) in "two-model" mode,
  # the crossed-dimensions columns (var_additive, var_interaction, additive_share,
  # interaction_share) in "crossed-dimensions" mode; drop both when no decomposition
  # ran (single dimension).
  if (!do_decomp) {
    out$pcv <- NULL
    out$var_between_adjusted <- NULL
    out$var_between_adjusted_ml <- NULL
    out$pcv_status <- NULL
  }
  if (!do_cc) {
    out$var_additive <- NULL
    out$var_interaction <- NULL
    out$additive_share <- NULL
    out$interaction_share <- NULL
  }
  # The contextual columns only apply to a contextual comparison (context = );
  # drop them entirely otherwise, mirroring the decomposition columns above.
  if (is.null(context)) {
    out$var_context <- NULL
    out$vpc_context <- NULL
  }
  rownames(out) <- NULL

  attr(out, "group_var") <- group
  attr(out, "engine") <- engine
  attr(out, "family") <- if (is.character(family)) family else family$family
  attr(out, "shared_strata") <- shared_strata
  attr(out, "decomposition") <- decomposition
  # Variance-estimation basis behind every per-group PCV, recorded so a serialized
  # comparison keeps this provenance (mirrors calculate_pcv()'s $estimation).
  attr(out, "estimation") <- estimation
  # any_mixed_basis already folds in a failed refitML() per group (each group's PCV comes
  # from calculate_pcv(), which reports "mixed" for a boundary skip or a failed refit);
  # the engine steers a brms comparison to "posterior" (never an ML-refit).
  attr(out, "estimation_used") <- maihda_pcv_estimation_used(
    estimation, any_mixed_basis, engine = engine)
  attr(out, "ml_variances") <- any_ml_variances
  # The context variable name(s) and the per-group, per-context between-context
  # variances (a named list keyed by group). NULL when no context was supplied.
  attr(out, "context_var") <- context
  attr(out, "context_per") <- if (is.null(context)) NULL else context_per
  # The level of the intervals, for the print and the between-variance plot, which name
  # them. NULL (no attribute) for a comparison without an interval.
  attr(out, "conf_level") <- interval_level
  class(out) <- c("maihda_group_comparison", "data.frame")
  out
}

#' Resolve shared strata and the fitting formula for group comparison
#'
#' @param formula User formula.
#' @param data Full data frame.
#' @param shared_strata Logical; build strata once on the full data.
#' @param autobin Logical passed to make_strata.
#' @param bin_rows Optional logical mask (over rows of \code{data}) restricting the
#'   rows used to compute shared numeric auto-bin cut-points to the pooled analytic
#'   sample; forwarded to \code{make_strata()}. \code{NULL} bins on all rows.
#' @return list(data, formula, strata_vars).
#' @keywords internal
#' @importFrom reformulas findbars nobars
maihda_prepare_group_strata <- function(formula, data, shared_strata, autobin = TRUE,
                                        bin_rows = NULL) {
  re_terms <- reformulas::findbars(formula)
  if (length(re_terms) == 0) {
    stop("'formula' must include a random effect such as (1 | gender:race) or (1 | stratum).",
         call. = FALSE)
  }

  grouping_vars_by_term <- lapply(re_terms, function(x) all.vars(x[[3]]))
  has_stratum_group <- any(vapply(grouping_vars_by_term, function(v) {
    identical(v, "stratum")
  }, logical(1)))

  # Case 1: the formula explicitly references (1 | stratum) -> reuse the existing
  # column. The decision is driven by the formula, not by the incidental presence
  # of a 'stratum' column, so a shorthand formula is always handled in Case 2.
  if (has_stratum_group) {
    if (!"stratum" %in% names(data)) {
      stop("Formula references (1 | stratum) but 'data' has no 'stratum' column. ",
           "Run make_strata() first, or use the shorthand (1 | var1:var2).",
           call. = FALSE)
    }
    strata_vars <- attr(data, "strata_vars")
    if (is.null(strata_vars)) {
      strata_vars <- maihda_infer_strata_vars(attr(data, "strata_info"))
    }
    return(list(data = data, formula = formula, strata_vars = strata_vars))
  }

  # Case 2: shorthand intersectional term -> need a single intercept-only RE.
  if (length(re_terms) != 1) {
    stop("Group comparison with automatic strata supports a single intercept-only ",
         "random effect such as (1 | gender:race). Call make_strata() first for ",
         "more complex structures.", call. = FALSE)
  }
  random_lhs <- paste(deparse(re_terms[[1]][[2]]), collapse = " ")
  if (random_lhs != "1") {
    stop("Group comparison supports intercept-only random effects such as ",
         "(1 | gender:race).", call. = FALSE)
  }
  if (!maihda_is_colon_interaction(re_terms[[1]][[3]])) {
    stop("Automatic strata creation supports a single variable or a colon ",
         "interaction such as (1 | gender:race). For other grouping expressions ",
         "(e.g. interaction(), paste(), cut()), call make_strata() first and use ",
         "(1 | stratum).", call. = FALSE)
  }

  strata_vars <- grouping_vars_by_term[[1]]
  missing_vars <- setdiff(strata_vars, names(data))
  if (length(missing_vars) > 0) {
    stop("Grouping variables not found in data: ",
         paste(missing_vars, collapse = ", "), call. = FALSE)
  }
  if ("stratum" %in% names(data)) {
    stop("'data' already has a 'stratum' column but the formula uses the shorthand ",
         "(1 | ", paste(strata_vars, collapse = ":"), "). Use (1 | stratum) to reuse ",
         "the existing column, or remove it to rebuild strata from these variables.",
         call. = FALSE)
  }

  fixed_formula <- maihda_nobars(formula)
  fit_formula <- stats::update(fixed_formula, . ~ . + (1 | stratum))

  if (shared_strata) {
    strata_result <- make_strata(data, vars = strata_vars, autobin = autobin,
                                 bin_rows = bin_rows)
    return(list(data = strata_result$data, formula = fit_formula,
                strata_vars = strata_vars))
  }

  # Per-group strata: keep the shorthand so fit_maihda rebuilds strata in each
  # subset. Return data unchanged (no stratum column yet).
  list(data = data, formula = formula, strata_vars = strata_vars)
}

# TRUE when a fit's diagnostics record a singular fit whose zero is the between-stratum
# variance, which is what compare_maihda_groups() names a group for: var_between and
# the VPC are then 0. `between_blocks` holds the random-effect terms that add up to
# that variance, "stratum" or, for the crossed-dimensions model, every dimension and
# the interaction; all of them have to be at zero. An lme4 record lists the terms at
# zero (singular_terms), and a zero in a context, in a further random effect or in
# some of the crossed-dimensions terms only is not the between-stratum variance. A
# record without such a list is taken as one: wemix and ordinal flag the stratum
# variance itself, and an lme4 fit whose terms could not be read is not known to have
# its zero elsewhere.
maihda_between_variance_singular <- function(diagnostics, between_blocks = "stratum") {
  if (!isTRUE(diagnostics$singular)) {
    return(FALSE)
  }
  at_zero <- diagnostics$singular_terms
  if (length(at_zero) == 0L) {
    return(TRUE)
  }
  all(between_blocks %in% at_zero)
}

# The text of compare_maihda_groups()'s fit-quality warning: the groups whose fit is
# singular, those whose own model did not converge and those whose adjusted model did
# not, each followed by what its entry means; NULL when no group is listed. A group is
# listed as singular only for a between-stratum variance of zero
# (maihda_between_variance_singular()), so the sentence says that it is. The same
# words serve lme4, wemix and ordinal. On brms the convergence entries stand for what
# maihda_fit_diagnostics() checks there, a largest R-hat above 1.01 or a divergent
# transition, and are worded as that; no brms fit is recorded as singular. A group's
# own model gives its VPC and an adjusted model enters its PCV only, which is what the
# closing sentence points to.
maihda_group_fit_quality_message <- function(engine, singular_groups,
                                             nonconverged_groups,
                                             adjusted_nonconverged_groups = character(0)) {
  entries <- character(0)
  meaning <- character(0)
  if (length(singular_groups) > 0L) {
    entries <- c(entries,
                 paste0("singular fit: ", paste(singular_groups, collapse = ", ")))
    meaning <- c(meaning,
                 paste0("A singular fit listed here has its between-stratum variance ",
                        "estimated at zero, so var_between and the VPC are 0."))
  }
  own <- length(nonconverged_groups) > 0L
  adjusted <- length(adjusted_nonconverged_groups) > 0L
  if (own || adjusted) {
    who <- paste(nonconverged_groups, collapse = ", ")
    who_adjusted <- paste(adjusted_nonconverged_groups, collapse = ", ")
    if (identical(engine, "brms")) {
      flagged <- "largest R-hat above 1.01 or divergent transitions: "
      if (own) {
        entries <- c(entries, paste0(flagged, who))
      }
      if (adjusted) {
        entries <- c(entries, paste0("adjusted model, ", flagged, who_adjusted))
      }
      meaning <- c(meaning,
                   "The posterior summaries of these brms fits may be unreliable.")
    } else {
      if (own) {
        entries <- c(entries, paste0("did not converge: ", who))
      }
      if (adjusted) {
        entries <- c(entries,
                     paste0("adjusted model did not converge: ", who_adjusted))
      }
      meaning <- c(meaning, "A fit that did not converge may be unreliable.")
    }
  }
  if (length(entries) == 0L) {
    return(NULL)
  }
  own_listed <- length(singular_groups) > 0L || own
  closing <- if (!adjusted) {
    " Interpret these groups' VPC/ICC values with caution."
  } else if (own_listed) {
    paste0(" Interpret these groups' VPC/ICC values with caution; for an adjusted ",
           "model, the PCV instead.")
  } else {
    " Interpret these groups' PCV values with caution."
  }
  paste0("compare_maihda_groups(): fit problems (", paste(entries, collapse = "; "),
         "). ", paste(meaning, collapse = " "), closing)
}

# The text of compare_maihda_groups()'s warning on the group x context cells whose
# analytic sample holds fewer than .maihda_context_few_levels context levels, worded
# for the engine that fitted them: an lme4 variance from so few levels is imprecise
# and sits at zero when the levels differ little; a brms posterior depends on the
# prior on the context's standard deviation (see maihda_context_few_levels()). NULL
# when no cell is listed.
maihda_weak_context_message <- function(engine, cells) {
  if (length(cells) == 0L) {
    return(NULL)
  }
  why <- if (identical(engine, "brms")) {
    sprintf(paste0("With fewer than %d levels a context's variance depends on the prior ",
                   "on its standard deviation, and the context share with it"),
            .maihda_context_few_levels)
  } else {
    sprintf(paste0("A context variance estimated from fewer than %d levels is ",
                   "imprecise, and at zero (a singular fit) when the levels differ ",
                   "little"),
            .maihda_context_few_levels)
  }
  paste0("compare_maihda_groups(): few context levels within group(s) (",
         paste(cells, collapse = "; "), "). ", why,
         "; interpret those groups' context partition with caution.")
}

# The first line of an error message, which is what a "fit failed" status cell holds:
# a message of several lines would otherwise spread over the printed table. Blank
# leading lines are passed over. A message that is not valid text in its encoding
# cannot be split and stays whole.
maihda_first_line <- function(msg) {
  if (!isTRUE(validEnc(msg))) {
    return(msg)
  }
  lines <- trimws(strsplit(msg, "\r?\n")[[1L]])
  lines <- lines[is.na(lines) | nzchar(lines)]
  if (length(lines) == 0L) "" else lines[1L]
}

# TRUE when `e` is the error a design matrix stops with for a factor that has a single
# level among the rows being fitted. Every engine builds its fixed-effect design with
# model.matrix(), and the function that raises this error depends on the R version.
# In R 4.6 and earlier it is `contrasts<-`, called to set the factor's contrasts: the
# erroring CALL identifies the case, and its message, which is translated, is not read.
# Later versions stop in model.matrix.default() itself, with a message that names the
# variable and ends with the sentence `contrasts<-` gives. model.matrix.default() has
# other errors, so there the sentence is read as well, in the words R has for it now:
# gettext() in the stats message domain, since several locales translate it.
maihda_one_level_factor_error <- function(e) {
  cl <- conditionCall(e)
  if (!is.call(cl)) {
    return(FALSE)
  }
  fn <- cl[[1L]]
  # A namespace-qualified call names the same function.
  if (is.call(fn) && length(fn) == 3L &&
      (identical(fn[[1L]], as.name("::")) || identical(fn[[1L]], as.name(":::")))) {
    fn <- fn[[3L]]
  }
  if (identical(fn, as.name("contrasts<-"))) {
    return(TRUE)
  }
  if (!identical(fn, as.name("model.matrix.default"))) {
    return(FALSE)
  }
  msg <- conditionMessage(e)
  one_level <- gettext("contrasts can be applied only to factors with 2 or more levels",
                       domain = "R-stats")
  is.character(msg) && length(msg) == 1L && isTRUE(endsWith(msg, one_level))
}

# The stratum dimensions that take a single value among the rows a model was fitted to,
# read from the strata it populated: strata_info counts the analytic rows per stratum
# and holds an auto-binned dimension as its bins, which is how the adjusted model
# enters it.
maihda_single_level_dims <- function(model) {
  info <- model$strata_info
  dims <- intersect(model$strata_vars, names(info))
  if (length(dims) == 0L || !"n" %in% names(info)) {
    return(character(0))
  }
  populated <- info[!is.na(info$n) & info$n > 0L, , drop = FALSE]
  if (nrow(populated) == 0L) {
    return(character(0))
  }
  dims[vapply(dims, function(v) length(unique(as.character(populated[[v]]))) == 1L,
              logical(1))]
}

# The lines an aggregated failure warning lists under its opening sentence: one entry
# per distinct reason, "<groups>: <message>", so a reason several groups share is given
# once. `reasons` is a named list, group -> message, in the order the groups were
# fitted. `single_level` holds, for the groups whose failure was a one-level factor,
# the stratum dimensions with a single level there; their entry gains the sentence that
# says so, and groups differing in those dimensions get separate entries.
maihda_failure_entries <- function(reasons, single_level = list()) {
  groups <- names(reasons)
  msgs <- vapply(reasons, function(m) as.character(m)[1L], character(1),
                 USE.NAMES = FALSE)
  msgs[is.na(msgs) | !nzchar(msgs)] <- "unknown error"
  dims <- lapply(groups, function(g) single_level[[g]])
  key <- paste(msgs, vapply(dims, paste, character(1), collapse = "\r"), sep = "\r\r")
  vapply(unique(key), function(k) {
    same <- which(key == k)
    who <- paste(groups[same], collapse = ", ")
    entry <- paste0(who, ": ", msgs[same[1L]])
    d <- dims[[same[1L]]]
    if (length(d) == 1L) {
      entry <- paste0(entry, "\n  In ", who, " the stratum dimension '", d,
                      "' has a single level, so its main effect cannot be estimated ",
                      "there.")
    } else if (length(d) > 1L) {
      entry <- paste0(entry, "\n  In ", who, " the stratum dimensions ",
                      paste(sprintf("'%s'", d), collapse = ", "),
                      " have a single level each, so their main effects cannot be ",
                      "estimated there.")
    }
    entry
  }, character(1), USE.NAMES = FALSE)
}

#' Print method for MAIHDA group comparisons
#'
#' @param x A maihda_group_comparison object.
#' @param ... Additional arguments (not used).
#' @return No return value, called for side effects.
#' @export
print.maihda_group_comparison <- function(x, ...) {
  maihda_print_group_comparison(x)
}

# The body of print.maihda_group_comparison(). The two-model print of a maihda()
# analysis passes ml_note = FALSE when its PCV block has printed the
# maximum-likelihood note already.
maihda_print_group_comparison <- function(x, ml_note = TRUE) {
  cat(maihda_palette()$bold("MAIHDA Group Comparison"), "\n", sep = "")
  cat("=======================\n\n")
  # `[.maihda_group_comparison` re-attaches the metadata attributes after a row/column
  # subset, but degrade gracefully if they are missing anyway (e.g. an object built by
  # some other path): print the bare data frame rather than blank header fields.
  group_var <- attr(x, "group_var")
  basis <- maihda_pcv_series_basis(x)
  if (!is.null(group_var)) {
    cat("Group variable:", group_var, "\n")
    cat("Engine:", attr(x, "engine"),
        " | Family:", attr(x, "family"),
        " | Strata:", if (isTRUE(attr(x, "shared_strata"))) "shared/global" else "per-group",
        "\n")
    if (!is.null(basis)) {
      # The PCV's basis label. For a brms comparison it describes the variance columns
      # too: they are the posterior medians the PCV compares.
      cat("Variance basis:", maihda_pcv_result_basis_label(basis), "\n")
    }
    # Contextual comparison: each per-group fit is a contextual cross-classified
    # model, so vpc/var_between are the between-stratum share NET of the context and
    # var_context/vpc_context are the (summed) between-context partition.
    context_var <- attr(x, "context_var")
    if (!is.null(context_var)) {
      cat("Context: ", paste(context_var, collapse = ", "),
          " (per-group crossed contextual random intercept; vpc/var_between are ",
          "net of context)\n", sep = "")
    }
    # The intervals' level and kind, and which columns belong to which estimate.
    pairs <- c(if ("ci_lower" %in% names(x)) "ci_* for the VPC",
               if ("var_between_lower" %in% names(x)) {
                 "var_between_lower/_upper for var_between"
               })
    if (length(pairs) > 0) {
      cat("Intervals: ", paste(c(maihda_group_interval_label(x),
                                 paste(pairs, collapse = ", ")), collapse = "; "),
          "\n", sep = "")
    }
    cat("\n")
  }
  print(as.data.frame(x), row.names = FALSE, digits = 4)
  # The note is about the PCV, so it follows a table that has PCVs.
  # compare_maihda_groups() takes no estimation = "REML", so the note does not name it.
  if (ml_note && !is.null(group_var) && !is.null(basis) &&
      maihda_pcv_show_ml_note(basis) && any(is.finite(x[["pcv"]]))) {
    cat(maihda_palette()$muted(maihda_pcv_ml_note()))
  }
  invisible(x)
}

# The level and kind of a group comparison's intervals, "95% bootstrap" (lme4) or
# "95% credible" (brms), for its print and its between-variance plot. An object without
# one of the two attributes leaves that part out.
maihda_group_interval_label <- function(x) {
  level <- attr(x, "conf_level")
  engine <- attr(x, "engine")
  parts <- c(if (!is.null(level)) sprintf("%g%%", 100 * level),
             if (!is.null(engine)) {
               if (identical(engine, "brms")) "credible" else "bootstrap"
             })
  if (length(parts) > 0) paste(parts, collapse = " ")
}

#' Subset a MAIHDA group comparison
#'
#' Indexing method for \code{\link{compare_maihda_groups}} results that preserves the
#' comparison's metadata attributes (group variable, engine, family, ...) so the
#' \code{print()} header stays populated after a row/column subset. Plain
#' \code{[.data.frame} keeps the S3 class but drops those attributes, which would
#' otherwise blank the printed header.
#'
#' @param x A \code{maihda_group_comparison} object.
#' @param ... Row/column indices forwarded to \code{[.data.frame}.
#' @return A \code{maihda_group_comparison} with the metadata attributes carried over,
#'   or a bare vector when the selection drops to a single column.
#' @keywords internal
#' @export
`[.maihda_group_comparison` <- function(x, ...) {
  out <- NextMethod()
  # A single-column selection with drop = TRUE returns a bare vector; leave it
  # unclassed. Otherwise restore the class and the metadata attributes the print
  # method relies on.
  if (is.data.frame(out)) {
    for (a in c("group_var", "engine", "family", "shared_strata", "decomposition",
                "context_var", "context_per", "estimation", "estimation_used",
                "ml_variances", "conf_level")) {
      attr(out, a) <- attr(x, a)
    }
    class(out) <- class(x)
  }
  out
}

#' Join non-empty caption lines for a plot
#'
#' Pastes its arguments into a single newline-separated caption, dropping any that
#' are NULL, NA, or empty. Returns NULL when nothing remains, so a plot with no
#' caption content keeps a clean (caption-free) look.
#'
#' @param ... Character scalars (or NULL).
#' @return A single newline-joined string, or NULL.
#' @keywords internal
maihda_compose_caption <- function(...) {
  parts <- unlist(list(...), use.names = FALSE)
  parts <- parts[!is.na(parts) & nzchar(parts)]
  if (length(parts) == 0) {
    return(NULL)
  }
  paste(parts, collapse = "\n")
}

#' Plot a MAIHDA Group Comparison
#'
#' Visualises the output of \code{\link{compare_maihda_groups}} as a point/forest
#' plot of the VPC/ICC by group, as stacked variance-composition bars (between- vs
#' within-stratum share) by group, as bars of the absolute between-stratum
#' (intersectional) variance by group, or as bars of the additive share (PCV) by
#' group. Dispatched via \code{plot()} on the classed result.
#'
#' @param x A \code{maihda_group_comparison} object from
#'   \code{\link{compare_maihda_groups}}.
#' @param type One of "vpc" (default) for VPC by group with optional bootstrap
#'   confidence intervals, "components" for stacked variance proportions (additive /
#'   interaction / residual for a crossed-dimensions comparison, between / other /
#'   residual otherwise, with a separate context slice for a contextual comparison),
#'   "between_variance" for the absolute between-stratum variance
#'   by group, with error bars when the comparison has its intervals (the caption says
#'   which intervals they are, or that there are none),
#'   "pcv" for the two-model additive share (null -> adjusted proportional
#'   change in between-stratum variance) by group, or "additive_share" for the
#'   crossed-dimensions additive share by group. The VPC is a \emph{share} of the
#'   unexplained variance;
#'   "between_variance" shows the \emph{magnitude} the ratio cannot convey (two groups
#'   with very different VPCs can share a between-stratum variance, and vice versa);
#'   "pcv" requires strata defined by at least two dimensions.
#' @param ... Additional arguments (not used).
#'
#' @return A ggplot2 object.
#'
#' @examples
#' \donttest{
#' data(maihda_health_data)
#' cmp <- compare_maihda_groups(BMI ~ Age + (1 | Gender:Race),
#'                              data = maihda_health_data, group = "Education")
#' plot(cmp, type = "vpc")
#' plot(cmp, type = "components")
#' plot(cmp, type = "between_variance")
#' }
#'
#' @export
#' @import ggplot2
#' @importFrom rlang .data
plot.maihda_group_comparison <- function(x, type = c("vpc", "components", "between_variance", "pcv", "additive_share"), ...) {
  if (!inherits(x, "maihda_group_comparison")) {
    stop("'x' must be a maihda_group_comparison object from compare_maihda_groups().",
         call. = FALSE)
  }
  type <- match.arg(type)

  df_all <- as.data.frame(x)
  df <- df_all[!is.na(df_all$vpc), , drop = FALSE]
  if (nrow(df) == 0) {
    stop("No groups with an estimable VPC to plot.", call. = FALSE)
  }
  group_var <- attr(x, "group_var")

  # Groups skipped (small analytic n, a single populated stratum, a binomial outcome
  # with one value) or whose fit failed
  # carry an NA vpc and are dropped from every view. Note them on the plot rather than
  # letting them disappear silently (long lists are truncated past five names).
  name_groups <- function(groups) {
    if (length(groups) > 5) {
      groups <- c(groups[seq_len(5)], sprintf("(+%d more)", length(groups) - 5))
    }
    paste(groups, collapse = ", ")
  }
  omitted <- as.character(df_all$group[is.na(df_all$vpc)])
  omit_note <- if (length(omitted) > 0) {
    sprintf("%d group(s) omitted (no estimable VPC): %s.",
            length(omitted), name_groups(omitted))
  } else {
    NULL
  }

  if (type == "vpc") {
    df <- df[order(df$vpc), , drop = FALSE]
    df$group <- factor(df$group, levels = df$group)
    has_ci <- all(c("ci_lower", "ci_upper") %in% names(df)) &&
      any(is.finite(df$ci_lower) & is.finite(df$ci_upper))

    vpc_caption <- maihda_compose_caption(omit_note)

    p <- ggplot(df, aes(x = .data$group, y = .data$vpc)) +
      geom_point(size = 4, color = "#0072B2") +
      labs(
        title = "Intersectional VPC/ICC by Group",
        x = group_var,
        y = "VPC (ICC)",
        caption = vpc_caption
      ) +
      theme_maihda() +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.caption = element_text(hjust = 0.5, face = "italic", size = 9),
        axis.text.x = element_text(angle = 45, hjust = 1)
      ) +
      coord_cartesian(ylim = c(0, 1))

    if (has_ci) {
      p <- p + geom_errorbar(aes(ymin = .data$ci_lower, ymax = .data$ci_upper),
                             width = 0.2, color = "#0072B2")
    }
    return(p)
  }

  if (type == "between_variance") {
    # Absolute between-stratum variance -- the magnitude the VPC ratio cannot convey:
    # two groups with very different VPCs can share a var_between, and vice versa.
    # Singular groups (var_between pinned at the boundary) stay as an informative zero
    # bar; only NA (skipped/failed) groups are dropped, matching the "vpc" view.
    df <- df[order(df$var_between), , drop = FALSE]
    df$group <- factor(df$group, levels = df$group)

    # The caption says what the error bars are and which groups have none, so that a bar
    # without one does not read as a variance known exactly.
    has_ci <- if (all(c("var_between_lower", "var_between_upper") %in% names(df))) {
      is.finite(df$var_between_lower) & is.finite(df$var_between_upper)
    } else {
      rep(FALSE, nrow(df))
    }
    ci_note <- if (any(has_ci)) {
      c(sprintf("Error bars: %s.",
                paste(c(maihda_group_interval_label(x), "intervals"), collapse = " ")),
        if (!all(has_ci)) {
          sprintf("No interval: %s.", name_groups(as.character(df$group[!has_ci])))
        })
    } else {
      "Point estimates only (no intervals)."
    }

    p <- ggplot(df, aes(x = .data$group, y = .data$var_between)) +
      geom_col(fill = "#E69F00") +
      labs(
        title = "Between-stratum (intersectional) variance by group",
        x = group_var,
        y = "Between-stratum variance",
        caption = maihda_compose_caption(ci_note, omit_note)
      ) +
      theme_maihda() +
      theme(
        plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.caption = element_text(hjust = 0.5, face = "italic", size = 9),
        axis.text.x = element_text(angle = 45, hjust = 1)
      )
    if (any(has_ci)) {
      p <- p + geom_errorbar(aes(ymin = .data$var_between_lower,
                                 ymax = .data$var_between_upper),
                             data = df[has_ci, , drop = FALSE],
                             width = 0.2, color = "gray25")
    }
    return(p)
  }

  if (type == "pcv") {
    # Additive share by group: the proportional change in between-stratum variance
    # from the null to the adjusted (dimension main effects) model.
    if (!"pcv" %in% names(df)) {
      stop("No PCV available to plot: this comparison has fewer than two stratum ",
           "dimensions, so there is no additive-vs-intersectional decomposition.",
           call. = FALSE)
    }
    df_pcv <- df[is.finite(df$pcv), , drop = FALSE]
    if (nrow(df_pcv) == 0) {
      stop("No groups with an estimable PCV to plot.", call. = FALSE)
    }
    df_pcv <- df_pcv[order(df_pcv$pcv), , drop = FALSE]
    df_pcv$group <- factor(df_pcv$group, levels = df_pcv$group)

    pcv_caption <- maihda_compose_caption(omit_note)

    return(
      ggplot(df_pcv, aes(x = .data$group, y = .data$pcv)) +
        geom_col(fill = "#CC79A7") +
        geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
        labs(
          title = "Additive share (PCV) by group",
          x = group_var,
          y = "PCV (null -> adjusted)",
          caption = pcv_caption
        ) +
        theme_maihda() +
        theme(
          plot.title = element_text(hjust = 0.5, face = "bold"),
          plot.caption = element_text(hjust = 0.5, face = "italic", size = 9),
          axis.text.x = element_text(angle = 45, hjust = 1)
        )
    )
  }

  if (type == "additive_share") {
    # Crossed-dimensions additive share by group (parallel to the two-model "pcv").
    if (!"additive_share" %in% names(df)) {
      stop("No additive share to plot: this comparison was not run with ",
           "decomposition = \"crossed-dimensions\".", call. = FALSE)
    }
    df_as <- df[is.finite(df$additive_share), , drop = FALSE]
    if (nrow(df_as) == 0) {
      stop("No groups with an estimable additive share to plot.", call. = FALSE)
    }
    df_as <- df_as[order(df_as$additive_share), , drop = FALSE]
    df_as$group <- factor(df_as$group, levels = df_as$group)

    as_caption <- maihda_compose_caption(omit_note)

    return(
      ggplot(df_as, aes(x = .data$group, y = .data$additive_share)) +
        geom_col(fill = "#CC79A7") +
        labs(
          title = "Additive share by group (crossed-dimensions)",
          x = group_var,
          y = "Additive share of between-strata variance",
          caption = as_caption
        ) +
        theme_maihda() +
        theme(
          plot.title = element_text(hjust = 0.5, face = "bold"),
          plot.caption = element_text(hjust = 0.5, face = "italic", size = 9),
          axis.text.x = element_text(angle = 45, hjust = 1)
        ) +
        coord_cartesian(ylim = c(0, 1))
    )
  }

  # type == "components": stacked variance proportions per group. In crossed-dimensions
  # mode the between-strata variance is itself split into the additive (dimension main
  # effects) and intersectional interaction parts; otherwise it is the single
  # between-stratum component plus any "Other random effects" (0 for the canonical
  # single-stratum model). Either way the slices sum to the VPC denominator.
  if ("var_additive" %in% names(df) && "var_interaction" %in% names(df)) {
    var_add <- df$var_additive; var_add[is.na(var_add)] <- 0
    var_int <- df$var_interaction; var_int[is.na(var_int)] <- 0
    # A contextual crossed-dimensions comparison also carries a between-context
    # slice, which must enter the denominator alongside additive + interaction +
    # residual so the shares still sum to 1. 0/absent otherwise.
    var_context <- if ("var_context" %in% names(df)) df$var_context else rep(0, nrow(df))
    var_context[is.na(var_context)] <- 0
    has_context <- any(var_context > sqrt(.Machine$double.eps))
    totals <- var_add + var_int + var_context + df$var_residual
    comp_blocks <- list(
      data.frame(group = df$group, component = "Additive (dimension main effects)",
                 variance = var_add, stringsAsFactors = FALSE),
      data.frame(group = df$group, component = "Intersectional interaction",
                 variance = var_int, stringsAsFactors = FALSE)
    )
    if (has_context) {
      comp_blocks <- c(comp_blocks, list(
        data.frame(group = df$group, component = "Context (higher level)",
                   variance = var_context, stringsAsFactors = FALSE)))
    }
    comp_blocks <- c(comp_blocks, list(
      data.frame(group = df$group, component = "Within-stratum (residual)",
                 variance = df$var_residual, stringsAsFactors = FALSE)))
    comp <- do.call(rbind, comp_blocks)
    total_map <- stats::setNames(totals, as.character(df$group))
    comp$proportion <- comp$variance / total_map[as.character(comp$group)]
    comp$group <- factor(comp$group, levels = df$group[order(df$vpc)])
    comp$component <- factor(
      comp$component,
      levels = c("Additive (dimension main effects)", "Intersectional interaction",
                 "Context (higher level)", "Within-stratum (residual)")
    )
    cc_colors <- c(
      "Additive (dimension main effects)" = "#CC79A7",
      "Intersectional interaction" = "#E69F00",
      "Context (higher level)" = "#009E73",
      "Within-stratum (residual)" = "#56B4E9"
    )
    return(
      ggplot(comp, aes(x = .data$group, y = .data$proportion, fill = .data$component)) +
        geom_bar(stat = "identity", color = "white") +
        scale_fill_manual(values = cc_colors) +
        labs(
          title = "Variance Composition by Group (crossed-dimensions)",
          x = group_var,
          y = "Proportion of Variance",
          fill = "Component",
          caption = maihda_compose_caption(omit_note)
        ) +
        theme_maihda() +
        theme(
          plot.title = element_text(hjust = 0.5, face = "bold"),
          plot.caption = element_text(hjust = 0.5, face = "italic", size = 9),
          axis.text.x = element_text(angle = 45, hjust = 1)
        )
    )
  }

  var_other <- if ("var_other" %in% names(df)) df$var_other else rep(0, nrow(df))
  var_other[is.na(var_other)] <- 0
  # Contextual comparison: the (summed) between-context variance is its own slice
  # (the "general contextual effect"), so it must enter the VPC denominator too --
  # otherwise the between-stratum share would be overstated. 0/absent otherwise.
  var_context <- if ("var_context" %in% names(df)) df$var_context else rep(0, nrow(df))
  var_context[is.na(var_context)] <- 0
  has_context <- any(var_context > sqrt(.Machine$double.eps))
  totals <- df$var_between + var_context + var_other + df$var_residual

  comp_blocks <- list(
    data.frame(group = df$group, component = "Between-stratum (random)",
               variance = df$var_between, stringsAsFactors = FALSE)
  )
  if (has_context) {
    comp_blocks <- c(comp_blocks, list(
      data.frame(group = df$group, component = "Context (higher level)",
                 variance = var_context, stringsAsFactors = FALSE)
    ))
  }
  if (any(var_other > sqrt(.Machine$double.eps))) {
    comp_blocks <- c(comp_blocks, list(
      data.frame(group = df$group, component = "Other random effects",
                 variance = var_other, stringsAsFactors = FALSE)
    ))
  }
  comp_blocks <- c(comp_blocks, list(
    data.frame(group = df$group, component = "Within-stratum (residual)",
               variance = df$var_residual, stringsAsFactors = FALSE)
  ))
  comp <- do.call(rbind, comp_blocks)

  total_map <- stats::setNames(totals, as.character(df$group))
  comp$proportion <- comp$variance / total_map[as.character(comp$group)]
  comp$group <- factor(comp$group, levels = df$group[order(df$vpc)])
  comp$component <- factor(
    comp$component,
    levels = c("Between-stratum (random)", "Context (higher level)",
               "Other random effects", "Within-stratum (residual)")
  )
  component_colors <- c(
    "Between-stratum (random)" = "#E69F00",
    "Context (higher level)" = "#CC79A7",
    "Other random effects" = "#009E73",
    "Within-stratum (residual)" = "#56B4E9"
  )

  ggplot(comp, aes(x = .data$group, y = .data$proportion, fill = .data$component)) +
    geom_bar(stat = "identity", color = "white") +
    scale_fill_manual(values = component_colors) +
    labs(
      title = "Variance Composition by Group",
      x = group_var,
      y = "Proportion of Variance",
      fill = "Component",
      caption = maihda_compose_caption(omit_note)
    ) +
    theme_maihda() +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold"),
      plot.caption = element_text(hjust = 0.5, face = "italic", size = 9),
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
}
