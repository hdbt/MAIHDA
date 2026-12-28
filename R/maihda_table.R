# Publication-ready MAIHDA results tables.
#
# The canonical MAIHDA write-up (e.g. Evans et al. 2024's tutorial) reports two
# deliverables: (a) a model-comparison table -- the null (Model 1) and adjusted
# (Model 2) fits side by side, with the intercept, between-stratum SD, VPC/ICC,
# PCV, and (for a binary outcome) the AUC; and (b) a ranked table of the strata
# with the highest and lowest predicted outcomes (their Table 4). The package
# already computes every piece -- this file assembles them into one object so a
# single maihda_table() call produces both, ready to export or print. On request it
# adds the fixed-effect estimates of the models, which their Table 3 lists too.

#' Canonical MAIHDA results table and ranked-strata table
#'
#' @description
#' Assembles the two standard MAIHDA write-up deliverables from a fitted analysis
#' in one call: (a) a \strong{model-results table} contrasting the null and adjusted
#' models (intercept, between-stratum variance and SD, VPC/ICC, the PCV, and -- for a
#' binary outcome -- the AUC and Median Odds Ratio), and (b) a \strong{ranked-strata
#' table} ordering the intersectional strata by their predicted outcome, so the
#' best- and worst-off strata can be read directly. It introduces no new estimator:
#' the model-results table reuses the quantities from \code{summary()} (calling
#' \code{summary()} itself for a bare \code{\link{fit_maihda}} model), and the
#' ranked-strata table reuses the same stratum predictions as
#' \code{plot(type = "predicted")}, so the table agrees exactly with \code{summary()}
#' and \code{plot()}. \code{include_fixed = TRUE} adds the fixed-effect estimates of
#' the models, as \code{\link[=tidy.maihda_analysis]{tidy}} returns them.
#'
#' @details
#' The model-results table is mostly numeric and export-ready (e.g.
#' \code{write.csv(maihda_table(a)$models, ...)} or pass it to \code{knitr::kable()}):
#' statistics are rows, models are columns, and each estimate has accompanying
#' \code{*_lower}/\code{*_upper} columns that hold the confidence/credible interval
#' when one is available (the intercept's interval, the VPC bootstrap or posterior
#' interval, and the bootstrap PCV interval) and \code{NA} otherwise. The intercept
#' carries the same interval \code{summary()} reports for it -- a Wald interval
#' for the likelihood engines, a credible interval for brms. The between-stratum
#' variance carries the interval \code{summary()} reports for it -- a bootstrap
#' percentile interval when bootstrapped, a credible interval for brms -- and the
#' SD row the square roots of its bounds. The \code{print()} method renders the same table in the familiar
#' \dQuote{estimate [low, high]} layout.
#'
#' For a \code{"crossed-dimensions"} analysis (one model, no null/adjusted pair) the
#' results table has a single estimate column and gains \dQuote{Additive share} /
#' \dQuote{Interaction share} rows instead of the PCV. For a contextual
#' cross-classified analysis (\code{maihda(context = )}) it gains a
#' \dQuote{Context share (VPC)} row. A bare \code{\link{fit_maihda}} model is also
#' accepted and yields a single-model table (no PCV).
#'
#' With \code{include_fixed = TRUE}, \code{$fixed_effects} holds the rows of
#' \code{tidy(component = "fixed")} for the null and the adjusted model, one below the
#' other, with the level and the kind of each interval, and \code{print()} shows the
#' models side by side. \code{which} does not select among them. A longitudinal
#' analysis has both of its models there, while its model-results table shows the null
#' model; where \code{time} does not start at 0, its term is \code{.maihda_ctime}, the
#' time since the first one in the units of \code{time}. The estimates are on the scale
#' of the model's link: for a logit link they are log-odds, and \code{exp()} of
#' \code{estimate}, \code{conf.low} and \code{conf.high} gives odds ratios. An
#' \code{engine = "ordinal"} fit has cut points in place of an intercept; they are in
#' \code{summary()$thresholds}. The level is the one \code{\link{maihda}(conf_level = )}
#' was given. For bootstrap p-values and intervals, pass one fitted model:
#' \code{maihda_table(a$model_adjusted, df_method = "bootstrap", include_fixed = TRUE)}.
#'
#' The ranked-strata table ranks every stratum by its model-predicted outcome (on the
#' \code{scale} requested), using the same stratum predictions as
#' \code{plot(type = "predicted")}: the predicted value carries that view's 95\%
#' interval (for an lme4 or brms fit one for the predicted value itself, with the
#' fixed effects' and the stratum effect's uncertainty together, and the dimension
#' effects' on a crossed-dimensions fit; for a WeMix, ordinal or cumulative brms fit
#' the stratum effect's own interval around the fixed-effect prediction; see
#' \code{\link[=plot.maihda_model]{plot}}), and the stratum random effect (BLUP) of
#' the same model is reported alongside it. By default the ranking uses the
#' \strong{adjusted} model, as \code{plot()} on the analysis does: its predictions
#' draw a small stratum toward the value its dimensions' main effects imply, and its
#' stratum random effect is the stratum's departure from those additive effects. Set
#' \code{which = "null"} to rank by the null model instead, whose stratum random
#' effect is the stratum's total departure from the overall mean. The full ranked
#' table is returned in \code{$strata}; \code{print()} shows the top and bottom
#' \code{n_strata}.
#'
#' @param x A \code{maihda_analysis} from \code{\link{maihda}} (the usual input), or a
#'   single \code{maihda_model} from \code{\link{fit_maihda}}.
#' @param n_strata Number of strata to show at each end (top and bottom) in the
#'   printed ranked-strata table. The returned \code{$strata} holds all strata
#'   (\code{NULL} for a longitudinal fit, whose strata are trajectories rather than
#'   single ranked values -- see \code{$strata} in Value). Default 10.
#' @param scale Scale for the predicted stratum values: \code{"response"} (default)
#'   or \code{"link"}. For a cumulative (ordinal) model the response scale is the
#'   expected category score.
#' @param which For a two-model analysis, which model's predictions to rank the
#'   strata by: \code{"adjusted"} (default) or \code{"null"}. Ignored for a
#'   crossed-dimensions analysis or a single model.
#' @param digits Number of decimal places for the \code{print()} method. Default 3.
#' @param ... For a \code{maihda_model} input, additional arguments passed to
#'   \code{\link{summary.maihda_model}} (e.g. \code{bootstrap = TRUE}). For a
#'   \code{maihda_analysis} input any further argument is an error, since the table
#'   shows the summaries \code{\link{maihda}} computed: set \code{bootstrap},
#'   \code{n_boot} and \code{conf_level} there.
#' @param include_fixed If \code{TRUE}, return the coefficients of the null and the
#'   adjusted model, or of the one model there is, in \code{$fixed_effects} and print
#'   them. Has to be named in full. Default \code{FALSE}.
#'
#' @return An object of class \code{maihda_table}: a list with
#'   \item{models}{a data frame of the model-results table (statistics in rows; one
#'     estimate column per model, each with \code{*_lower}/\code{*_upper} interval
#'     columns)}
#'   \item{strata}{a data frame of all strata ranked by predicted outcome, with
#'     \code{rank}, \code{stratum}, \code{label}, \code{n}, the predicted value and
#'     its 95\% interval, and the stratum random effect and its interval
#'     (\code{random_effect}, \code{re_lower}, \code{re_upper}), all from the model
#'     the strata are ranked by (\code{ranked_by}).
#'     \code{NULL} when a single ranked value per stratum is not defined -- in
#'     particular for a longitudinal (growth-curve) fit, whose strata are
#'     trajectories (see \code{strata_note}) -- or if the stratum predictions could
#'     not otherwise be computed}
#'   \item{strata_interval}{which interval \code{strata}'s predicted values carry:
#'     \code{"joint"} (fixed effects and stratum effect together, for every
#'     stratum), \code{"effect"} (the stratum effect's own interval), or
#'     \code{"mixed"} (joint where available); \code{NULL} when \code{strata} is}
#'   \item{strata_crossed}{\code{TRUE} when the strata are ranked by a
#'     crossed-dimensions model, whose predictions and joint intervals also carry
#'     the dimension random effects}
#'   \item{strata_note}{a character note explaining why \code{strata} is \code{NULL}
#'     (e.g. a longitudinal fit), or \code{NULL} when a ranked-strata table was
#'     produced}
#'   \item{models_note}{a character note (or \code{NULL}) flagging that the PCV was
#'     computed from maximum-likelihood-refitted between-stratum variances while the
#'     variance/VPC rows are each model's own (REML) estimate -- or from REML-type
#'     variances (\code{estimation = "REML"}) while those rows are maximum-likelihood
#'     estimates -- so the PCV need not equal the reduction implied by the displayed
#'     variance rows; see \code{\link{calculate_pcv}}}
#'   \item{fixed_effects}{only with \code{include_fixed = TRUE}: a data frame with one
#'     row per model and coefficient, not rounded. \code{model} is \code{"null"} or
#'     \code{"adjusted"}, or \code{"crossed-dimensions"} or \code{"single"} where there
#'     is one model. \code{term}, \code{estimate}, \code{std.error}, \code{statistic},
#'     \code{df}, \code{p.value}, \code{conf.low} and \code{conf.high} are those of
#'     \code{tidy(component = "fixed")}. \code{conf.level} is the level of the interval
#'     and \code{conf.method} its kind: \code{"Wald"}, \code{"parametric bootstrap"} or
#'     \code{"posterior credible"}, \code{NA} for a row without an interval}
#'   \item{fixed_models, fixed_note}{only with \code{include_fixed = TRUE}: the
#'     \code{model} values with their display labels, and the note \code{print()} puts
#'     under the fixed effects (the intervals' level and kind, the link scale, and a
#'     factor level without events, see \code{\link{summary.maihda_model}})}
#'   \item{model_keys, model_labels}{the estimate-column keys and their display labels}
#'   \item{family, engine, mode, scale, ranked_by, n_obs, n_strata_total, context_vars}{
#'     metadata used by \code{print()}}
#'
#' @seealso \code{\link{maihda}}, \code{\link{summary.maihda_model}},
#'   \code{\link{calculate_pcv}}, \code{\link{maihda_discriminatory_accuracy}}.
#'
#' @examples
#' \donttest{
#' data(maihda_health_data)
#' a <- maihda(BMI ~ Age + Gender + Race + (1 | Gender:Race), data = maihda_health_data)
#'
#' tab <- maihda_table(a)
#' tab                 # printed: model-results table + top/bottom strata
#' tab$models          # the numeric, export-ready results table
#' tab$strata          # all strata ranked by predicted BMI
#'
#' # write.csv(tab$models, "results.csv", row.names = FALSE)
#'
#' # With the coefficients of both models
#' tab <- maihda_table(a, n_strata = 3, include_fixed = TRUE)
#' tab
#' tab$fixed_effects   # one row per model and coefficient, not rounded
#'
#' # Odds ratios for a binary outcome
#' b <- maihda(Obese ~ Age + Gender + Race + (1 | Gender:Race),
#'             data = maihda_health_data, family = "binomial")
#' fixed <- maihda_table(b, include_fixed = TRUE)$fixed_effects
#' cbind(fixed[c("model", "term")], exp(fixed[c("estimate", "conf.low", "conf.high")]))
#' }
#'
#' @export
#' @importFrom utils head tail
maihda_table <- function(x, n_strata = 10L, scale = c("response", "link"),
                         which = c("adjusted", "null"), digits = 3, ...,
                         include_fixed = FALSE) {
  scale <- match.arg(scale)
  # Both choices together, in either order (such as a wrapper forwarding its own
  # default), leave the choice to this function, as match.arg() reads its own default.
  if (length(which) > 1L && setequal(which, c("adjusted", "null"))) {
    which <- "adjusted"
  }
  which <- match.arg(which)
  # n_strata caps how many strata print() shows at each end; validate before it
  # is coerced (as.integer(NA) etc. would otherwise reach print() and error there
  # on `if (nrow(st) > 2 * n)`).
  if (!is.numeric(n_strata) || length(n_strata) != 1L ||
      !is.finite(n_strata) || n_strata < 1) {
    stop("'n_strata' must be a single positive number.", call. = FALSE)
  }
  if (!isTRUE(include_fixed) && !isFALSE(include_fixed)) {
    stop("'include_fixed' must be TRUE or FALSE.", call. = FALSE)
  }

  # Resolve the inputs to: the per-model summaries to tabulate, the PCV (if any),
  # the model/summary the strata are ranked from, and a little metadata. Two shapes
  # are accepted -- the usual maihda_analysis bundle, and a bare fitted model.
  if (inherits(x, "maihda_analysis")) {
    maihda_table_refuse_extra(as.list(substitute(list(...)))[-1L], x)
    maihda_warn_centred_analysis(x)
    mode <- x$mode
    null_summary <- x$summary
    adj_summary <- x$summary_adjusted
    pcv <- x$pcv
    context_vars <- x$context_vars
    if (identical(mode, "two-model") && !is.null(adj_summary)) {
      model_keys <- c("null", "adjusted")
      model_labels <- c(null = "Null (Model 1)", adjusted = "Adjusted (Model 2)")
      model_stats <- list(null = maihda_collect_model_stats(null_summary),
                          adjusted = maihda_collect_model_stats(adj_summary))
    } else {
      # crossed-dimensions (single fit) or any two-model fit lacking its adjusted
      # summary: one estimate column.
      model_keys <- "estimate"
      model_labels <- c(estimate = if (identical(mode, "crossed-dimensions"))
        "Crossed-dimensions" else "Estimate")
      model_stats <- list(estimate = maihda_collect_model_stats(null_summary))
      pcv <- NULL
    }
    primary_model <- x$model
    primary_summary <- x$summary
    if (identical(which, "adjusted") && !is.null(x$model_adjusted)) {
      rank_model <- x$model_adjusted
      rank_summary <- x$summary_adjusted
      ranked_by <- "adjusted"
    } else {
      rank_model <- x$model
      rank_summary <- x$summary
      ranked_by <- if (identical(mode, "two-model")) "null" else "model"
    }
  } else if (inherits(x, "maihda_model")) {
    mode <- "single"
    primary_summary <- summary(x, ...)
    null_summary <- primary_summary
    adj_summary <- NULL
    pcv <- NULL
    context_vars <- x$context_vars
    model_keys <- "estimate"
    model_labels <- c(estimate = "Estimate")
    model_stats <- list(estimate = maihda_collect_model_stats(primary_summary))
    primary_model <- x
    rank_model <- x
    rank_summary <- primary_summary
    ranked_by <- "model"
  } else {
    stop("'x' must be a maihda_analysis (from maihda()) or a maihda_model ",
         "(from fit_maihda()).", call. = FALSE)
  }

  models_df <- maihda_build_results_table(model_stats, pcv)
  # Flag a PCV computed on a different basis from the variance rows (an ML-refit or a
  # REML-type PCV on lme4) so a reader does not misread the PCV as inconsistent with
  # the variance rows.
  models_note <- maihda_table_pcv_note(model_stats, pcv, model_keys,
                                       primary_model$engine)

  # Ranked-strata table -- a bonus deliverable; never let it break the results
  # table (e.g. a brms predict failure on an exotic family): the note then gives the
  # reason. A longitudinal fit has no single ranked value per stratum (each stratum is
  # a trajectory), so its note points to the trajectory tools instead.
  strata_note <- if (!is.null(rank_model$longitudinal_info)) {
    paste0("Strata are trajectories (growth-curve model): a single ranked ",
           "value per stratum is not defined. Use predict(type = \"strata\") ",
           "for per-stratum intercept/slope, or plot(type = \"trajectories\").")
  } else {
    NULL
  }
  strata_df <- tryCatch(
    maihda_strata_ranking(rank_model, rank_summary, scale = scale),
    error = function(e) {
      if (is.null(strata_note)) {
        strata_note <<- paste("The strata could not be ranked:", conditionMessage(e))
      }
      NULL
    })
  strata_interval <- attr(strata_df, "predicted_interval")
  attr(strata_df, "predicted_interval") <- NULL
  # A crossed-dimensions model's stratum prediction carries the dimension random
  # effects, so its bars do too; print() says so.
  strata_crossed <- !is.null(rank_model$cc_info)

  fam_name <- tryCatch(maihda_model_family_name(primary_model),
                       error = function(e) NA_character_)
  n_obs <- tryCatch(nrow(primary_model$data), error = function(e) NA_integer_)
  n_strata_total <- if (!is.null(strata_df)) nrow(strata_df) else {
    se <- primary_summary$stratum_estimates
    if (!is.null(se)) nrow(se) else NA_integer_
  }

  out <- structure(
    list(
      models = models_df,
      strata = strata_df,
      model_keys = model_keys,
      model_labels = model_labels,
      family = fam_name,
      engine = primary_model$engine,
      mode = mode,
      scale = scale,
      ranked_by = ranked_by,
      models_note = models_note,
      strata_note = strata_note,
      strata_interval = strata_interval,
      strata_crossed = strata_crossed,
      n_obs = n_obs,
      n_strata_total = n_strata_total,
      context_vars = context_vars,
      n_strata = as.integer(n_strata),
      digits = digits,
      call = match.call()
    ),
    class = "maihda_table"
  )
  if (include_fixed) {
    # Every fitted model, whatever columns the results table has: a longitudinal
    # analysis is a null / adjusted pair too.
    summaries <- if (!is.null(adj_summary)) {
      list(null = null_summary, adjusted = adj_summary)
    } else {
      one <- if (mode %in% c("single", "crossed-dimensions")) mode else "null"
      stats::setNames(list(primary_summary), one)
    }
    out$fixed_effects <- maihda_table_fixed_effects(summaries)
    out$fixed_models <- c(null = "Null (Model 1)", adjusted = "Adjusted (Model 2)",
                          "crossed-dimensions" = "Crossed-dimensions",
                          single = "Estimate")[names(summaries)]
    out$fixed_note <- maihda_table_fixed_note(out$fixed_effects, summaries,
                                              maihda_model_link_name(primary_model))
  }
  out
}

# maihda_table() on an analysis lays out summaries that maihda() has computed, so no
# further argument can have an effect: refuse the options of summary(), any name the
# function does not have, and unnamed extras. `extra` is the unevaluated `...` of the
# call, where a trailing comma, a wrapper's too, leaves an empty argument, which is none.
maihda_table_refuse_extra <- function(extra, x) {
  empty <- vapply(seq_along(extra), function(i) identical(extra[[i]], quote(expr = )),
                  logical(1))
  extra <- extra[!empty]
  if (length(extra) == 0L) {
    return(invisible(NULL))
  }
  given <- names(extra)
  if (is.null(given)) {
    given <- rep("", length(extra))
  }
  refused <- maihda_summary_options(given)
  if (length(refused) > 0L) {
    # Unlike the summaries, the table shows nothing that response_vpc or seed sets.
    response_vpc <- any(c("response_vpc", "seed") %in% refused)
    stop("maihda_table() on a maihda_analysis shows the summaries maihda() already ",
         "computed, so it cannot apply ", paste0("'", refused, "'", collapse = ", "),
         ". Set conf_level (with lme4 also bootstrap / n_boot) on maihda() itself, and ",
         "for a different fixed-effect reference (lme4 only) pass one fitted model, ",
         "e.g. maihda_table(", maihda_reference_example(x), ", include_fixed = TRUE).",
         if (response_vpc) {
           " The table has no response-scale VPC: see maihda_vpc_response()."
         }, call. = FALSE)
  }
  unknown <- unique(given[nzchar(given)])
  if (length(unknown) > 0L) {
    stop("maihda_table() on a maihda_analysis has no argument ",
         paste0("'", unknown, "'", collapse = " or "), ". It takes 'n_strata', ",
         "'scale', 'which', 'digits' and 'include_fixed' (named in full).",
         call. = FALSE)
  }
  stop("maihda_table() on a maihda_analysis takes no unnamed argument after 'digits'.",
       call. = FALSE)
}

# Canonical order of the statistics in the model-results table. A statistic only
# becomes a row if at least one model supplies it (e.g. AUC only for a binary
# outcome, the share rows only for a crossed-dimensions fit).
maihda_table_stat_order <- c(
  "Intercept",
  "Between-stratum variance",
  "Between-stratum SD",
  "VPC/ICC",
  "Context share (VPC)",
  "Additive share",
  "Interaction share",
  "AUC",
  "MOR"
)

# Pull the statistics for one model out of its maihda_summary, as a named list of
# length-3 numeric vectors c(estimate, lower, upper) (lower/upper NA when the
# package does not supply an interval for that quantity).
maihda_collect_model_stats <- function(s) {
  triple <- function(est, lo = NA_real_, hi = NA_real_) {
    c(as.numeric(est)[1], as.numeric(lo)[1], as.numeric(hi)[1])
  }
  st <- list()
  st[["Intercept"]] <- maihda_extract_intercept(s)

  bv <- maihda_between_stratum_variance(s)
  bv_ci <- maihda_between_stratum_variance_ci(s)
  root <- function(v) if (isTRUE(is.finite(v) && v >= 0)) sqrt(v) else NA_real_
  st[["Between-stratum variance"]] <- triple(bv, bv_ci[1], bv_ci[2])
  st[["Between-stratum SD"]] <- triple(root(bv), root(bv_ci[1]), root(bv_ci[2]))

  v <- s$vpc
  if (!is.null(v)) {
    st[["VPC/ICC"]] <- triple(v$estimate,
                              if (!is.null(v$ci_lower)) v$ci_lower else NA_real_,
                              if (!is.null(v$ci_upper)) v$ci_upper else NA_real_)
  }

  if (!is.null(s$context)) {
    cx <- s$context
    ci <- cx$vpc_context_total_ci
    st[["Context share (VPC)"]] <- triple(
      cx$vpc_context_total,
      if (!is.null(ci) && length(ci) == 2) ci[1] else NA_real_,
      if (!is.null(ci) && length(ci) == 2) ci[2] else NA_real_)
  }

  if (!is.null(s$decomposition)) {
    d <- s$decomposition
    aci <- d$additive_share_ci
    ici <- d$interaction_share_ci
    st[["Additive share"]] <- triple(
      d$additive_share,
      if (!is.null(aci) && length(aci) == 2) aci[1] else NA_real_,
      if (!is.null(aci) && length(aci) == 2) aci[2] else NA_real_)
    st[["Interaction share"]] <- triple(
      d$interaction_share,
      if (!is.null(ici) && length(ici) == 2) ici[1] else NA_real_,
      if (!is.null(ici) && length(ici) == 2) ici[2] else NA_real_)
  }

  da <- s$discriminatory_accuracy
  if (!is.null(da)) {
    st[["AUC"]] <- triple(da$auc)
    st[["MOR"]] <- triple(da$mor)
  }
  st
}

# The intercept (grand mean, beta0) from a summary's fixed_effects, as
# c(est, lower, upper). Handles the lme4/wemix/ordinal data-frame form
# (term/estimate plus the Wald interval in lower/upper) and the brms matrix form
# (rownames + an "Estimate" column and two quantile columns). The interval is
# whatever the summary computed at its conf_level; NA when the summary carries
# none (a pre-0.2.2 object). A cumulative (ordinal) model has thresholds rather
# than a single intercept, so it returns NA -- the thresholds are reported by
# summary()$thresholds.
maihda_extract_intercept <- function(s) {
  na3 <- c(NA_real_, NA_real_, NA_real_)
  fe <- s$fixed_effects
  if (is.null(fe)) return(na3)

  if (is.matrix(fe)) {
    cn <- colnames(fe)
    i <- which(rownames(fe) %in% c("Intercept", "(Intercept)"))
    if (length(i) == 0) return(na3)
    est_col <- if ("Estimate" %in% cn) "Estimate" else 1L
    # Credible interval = the two extreme quantile columns, at whatever level the
    # fit was summarised (Q2.5/Q97.5 at the 95% default).
    qcol <- grep("^Q[0-9.]+$", cn, value = TRUE)
    qval <- suppressWarnings(as.numeric(sub("^Q", "", qcol)))
    if (length(qcol) < 2L || anyNA(qval)) {
      return(c(as.numeric(fe[i[1], est_col]), NA_real_, NA_real_))
    }
    return(c(as.numeric(fe[i[1], est_col]),
             as.numeric(fe[i[1], qcol[which.min(qval)]]),
             as.numeric(fe[i[1], qcol[which.max(qval)]])))
  }

  if (!all(c("term", "estimate") %in% names(fe))) return(na3)
  i <- which(fe$term %in% c("(Intercept)", "Intercept"))
  if (length(i) == 0) return(na3)
  c(as.numeric(fe$estimate[i[1]]),
    if ("lower" %in% names(fe)) as.numeric(fe$lower[i[1]]) else NA_real_,
    if ("upper" %in% names(fe)) as.numeric(fe$upper[i[1]]) else NA_real_)
}

# The between-stratum (intersectional) variance from a summary, regardless of fit
# type: the total between-strata variance for a crossed-dimensions fit
# (additive + interaction), the stratum component for a contextual fit, the
# baseline (ref_time) between-stratum variance for a longitudinal fit (it is
# time-varying, so there is no single scalar -- report it at the reference time
# the VPC is anchored to), otherwise the "Between-stratum (random)" row of the
# variance-components table.
maihda_between_stratum_variance <- function(s) {
  if (!is.null(s$decomposition) && !is.null(s$decomposition$between_var)) {
    return(as.numeric(s$decomposition$between_var))
  }
  if (!is.null(s$context) && !is.null(s$context$var_stratum)) {
    return(as.numeric(s$context$var_stratum))
  }
  if (!is.null(s$longitudinal)) {
    lng <- s$longitudinal
    if (!is.null(lng$Sigma_stratum) && !is.null(lng$ref_time)) {
      # The covariance block is in the model's (possibly centered) coefficient
      # coordinates; evaluate at ref_time - center (see maihda_var_at_time()).
      ref_c <- lng$ref_time - maihda_lng_time_center(lng)
      return(as.numeric(maihda_var_at_time(lng$Sigma_stratum, ref_c)))
    }
    return(NA_real_)
  }
  vc <- s$variance_components
  if (!is.null(vc) && "component" %in% names(vc)) {
    row <- which(vc$component == "Between-stratum (random)")
    if (length(row) >= 1) return(as.numeric(vc$variance[row[1]]))
  }
  NA_real_
}

# The interval of maihda_between_stratum_variance(s), c(lower, upper): the
# decomposition's between_var_ci for a crossed-dimensions fit, the longitudinal
# summary's var_stratum_ref_ci for a growth fit, and otherwise the
# "Between-stratum (random)" row's lower / upper. NA when the summary has none.
maihda_between_stratum_variance_ci <- function(s) {
  pick <- function(ci) {
    if (is.numeric(ci) && length(ci) == 2L) as.numeric(ci) else c(NA_real_, NA_real_)
  }
  if (!is.null(s$decomposition) && !is.null(s$decomposition$between_var)) {
    return(pick(s$decomposition$between_var_ci))
  }
  if (!is.null(s$longitudinal)) {
    return(pick(s$longitudinal$var_stratum_ref_ci))
  }
  vc <- s$variance_components
  if (is.data.frame(vc) && all(c("component", "lower", "upper") %in% names(vc))) {
    row <- which(vc$component == "Between-stratum (random)")
    if (length(row) >= 1) return(c(vc$lower[row[1]], vc$upper[row[1]]))
  }
  c(NA_real_, NA_real_)
}

# Assemble the wide model-results data frame from per-model statistics. Columns:
# statistic, then for each model key k the triple k / k_lower / k_upper. The PCV
# (a null -> adjusted quantity) is added as its own row under the adjusted column
# when a two-model PCV is supplied.
maihda_build_results_table <- function(model_stats, pcv = NULL) {
  keys <- names(model_stats)
  present <- character(0)
  for (k in keys) present <- union(present, names(model_stats[[k]]))
  stats_present <- maihda_table_stat_order[maihda_table_stat_order %in% present]

  empty <- c(NA_real_, NA_real_, NA_real_)
  rows <- lapply(stats_present, function(stat) {
    row <- list(statistic = stat)
    for (k in keys) {
      tri <- model_stats[[k]][[stat]]
      if (is.null(tri)) tri <- empty
      row[[k]] <- tri[1]
      row[[paste0(k, "_lower")]] <- tri[2]
      row[[paste0(k, "_upper")]] <- tri[3]
    }
    as.data.frame(row, stringsAsFactors = FALSE)
  })
  df <- do.call(rbind, rows)

  # PCV row: only meaningful for a two-model fit (null + adjusted). It sits under
  # the adjusted column (it is the null -> adjusted change); the null column is NA.
  if (!is.null(pcv) && all(c("null", "adjusted") %in% keys)) {
    has_ci <- isTRUE(pcv$bootstrap) && !is.null(pcv$ci_lower) && !is.null(pcv$ci_upper)
    pcv_row <- data.frame(statistic = "PCV (null -> adjusted)",
                          null = NA_real_, null_lower = NA_real_, null_upper = NA_real_,
                          adjusted = as.numeric(pcv$pcv),
                          adjusted_lower = if (has_ci) as.numeric(pcv$ci_lower) else NA_real_,
                          adjusted_upper = if (has_ci) as.numeric(pcv$ci_upper) else NA_real_,
                          stringsAsFactors = FALSE)
    pos <- which(df$statistic == "VPC/ICC")
    if (length(pos) == 1 && pos < nrow(df)) {
      df <- rbind(df[seq_len(pos), , drop = FALSE], pcv_row,
                  df[(pos + 1):nrow(df), , drop = FALSE])
    } else {
      df <- rbind(df, pcv_row)
    }
  }

  rownames(df) <- NULL
  df
}

# Note flagging that a two-model PCV was computed on a different variance basis than
# the displayed single-model variance rows. Two cases. With estimation = "ML",
# calculate_pcv() refits a Gaussian lme4 fit to ML before differencing the
# between-stratum variances (see ?calculate_pcv), whereas the "Between-stratum
# variance"/SD and VPC/ICC rows are read from each model's own (REML) fit -- the same
# quantities summary() reports. With estimation = "REML" on a glmer pair the PCV
# compares REML-type variances, whereas those rows are the fits' own
# maximum-likelihood estimates. When the two
# bases differ, the displayed PCV
# does not equal (var_null - var_adj)/var_null read off the table, which reads as an
# inconsistency unless explained. Returns NULL (no note) when the bases coincide: the
# default estimation = "fitted" on lme4 (the PCV then uses the same variances shown,
# REML for an lmer fit and maximum likelihood for a glmer fit), the wemix/ordinal
# engines, a brms analysis (the variance rows are the posterior medians the PCV
# compares), or a boundary null where the ML refit
# was skipped -- detected directly by comparing the PCV's own between-stratum variances
# to the displayed ones rather than proxying on isREML() or the estimation argument.
maihda_table_pcv_note <- function(model_stats, pcv, model_keys, engine) {
  if (is.null(pcv) || !identical(engine, "lme4") ||
      !all(c("null", "adjusted") %in% model_keys)) {
    return(NULL)
  }
  v1 <- suppressWarnings(as.numeric(pcv$var_model1)[1])
  v2 <- suppressWarnings(as.numeric(pcv$var_model2)[1])
  disp1 <- model_stats[["null"]][["Between-stratum variance"]][1]
  disp2 <- model_stats[["adjusted"]][["Between-stratum variance"]][1]
  if (any(is.na(c(v1, v2, disp1, disp2)))) return(NULL)
  differs <- function(a, b) isTRUE(abs(a - b) > 1e-8 + 1e-6 * max(abs(a), abs(b)))
  if (!differs(disp1, v1) && !differs(disp2, v2)) return(NULL)
  # A boundary model keeps its REML fit even under estimation = "ML" (the refit is
  # skipped), so the comparison is then on a MIXED basis, not a pure ML one -- say so
  # rather than present it as the pure ML comparison that was requested.
  basis <- pcv$estimation_used
  if (is.null(basis)) basis <- pcv$estimation
  # estimation = "REML" on a glmer pair: REML-type variances against rows that are the
  # fits' own maximum-likelihood estimates.
  if (identical(basis, "REML")) {
    return(paste0(
      "The PCV is computed from REML-type between-stratum variances (estimation = ",
      "\"REML\"; see ?calculate_pcv), while the Between-stratum variance/SD and ",
      "VPC/ICC rows are each model's own maximum-likelihood estimate. The PCV ",
      "therefore need not equal the variance reduction implied by the displayed ",
      "variance rows."))
  }
  ml_desc <- if (identical(basis, "mixed")) {
    paste0("maximum-likelihood-refitted between-stratum variances (estimation = ",
           "\"ML\"; a between-stratum variance at the boundary kept its REML fit, so ",
           "this is a mixed, not a pure ML, comparison")
  } else {
    paste0("maximum-likelihood-refitted between-stratum variances (estimation = ",
           "\"ML\"")
  }
  paste0("The PCV is computed from ", ml_desc, "; see ?calculate_pcv), while the ",
         "Between-stratum variance/SD and VPC/ICC rows are each model's own REML ",
         "estimate. The PCV therefore need not equal the variance reduction implied ",
         "by the displayed variance rows.")
}

# The fixed effects of the models in `summaries` (a named list of maihda_summary
# objects): the rows of tidy(component = "fixed") for each, stacked under a `model`
# column that holds the list's names, with the level and the kind of the interval in
# conf.low / conf.high. A row without an interval has no kind.
maihda_table_fixed_effects <- function(summaries) {
  rows <- lapply(names(summaries), function(k) {
    s <- summaries[[k]]
    fe <- as.data.frame(tidy(s, component = "fixed"))
    kind <- if (identical(s$engine, "brms")) {
      "posterior credible"
    } else if (identical(s$df_method, "bootstrap")) {
      "parametric bootstrap"
    } else {
      "Wald"
    }
    method <- rep(kind, nrow(fe))
    method[is.na(fe$conf.low) | is.na(fe$conf.high)] <- NA_character_
    level <- if (is.null(s$conf_level)) 0.95 else s$conf_level
    data.frame(model = rep(k, nrow(fe)), fe, conf.level = rep(level, nrow(fe)),
               conf.method = method, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

# The note under the printed fixed effects: the level and kind of their intervals, the
# scale of a link other than the identity, where an ordinal fit has its cut points,
# whether summary() flagged the bootstrap behind the intervals, and the levels that leave
# coefficients without a finite estimate.
maihda_table_fixed_note <- function(fe, summaries, link) {
  scale <- if (length(link) != 1L || is.na(link) || identical(link, "identity")) {
    NULL
  } else {
    paste("on the", switch(link, logit = "log-odds", cloglog = "complementary log-log", link),
          "scale")
  }
  kinds <- unique(fe$conf.method[!is.na(fe$conf.method)])
  txt <- if (nrow(fe) == 0L) {
    "The model has no coefficients."
  } else {
    intervals <- if (length(kinds) > 0L) {
      sprintf("%s%% %s intervals", format(100 * fe$conf.level[1]), kinds)
    } else {
      "No intervals"
    }
    paste0(paste(c(intervals, scale), collapse = ", "), ".")
  }
  if (identical(kinds, "parametric bootstrap") &&
      any(is.na(fe$conf.method) & fe$term == "(Intercept)")) {
    txt <- c(txt, "The intercept has none.")
  }
  if (any(vapply(summaries, function(s) !is.null(s$thresholds), logical(1)))) {
    txt <- c(txt, "The cut points, in place of an intercept, are in summary()$thresholds.")
  }
  if (any(vapply(summaries, function(s) {
    isFALSE(attr(s$fixed_effects, "interval_reliable"))
  }, logical(1)))) {
    txt <- c(txt, paste0("More than half of the refits did not converge: treat the ",
                         "intervals as indicative only."))
  }
  # The last model, the adjusted one of a pair, has every coefficient of the others.
  separation <- summaries[[length(summaries)]]$separation
  if (!is.null(separation)) {
    txt <- c(txt, maihda_separation_text(separation, help = FALSE))
  }
  paste(txt, collapse = " ")
}

# The fixed effects as print() shows them: one row per coefficient, one column per
# model, blank where a model does not have the coefficient. A name that one model holds
# twice, such as q12 for level 2 of a factor q1 and for a covariate q12, does not say
# which coefficient of the other model it belongs to, so each of its coefficients has a
# row of its own.
maihda_table_fixed_display <- function(fe, models, digits = 3) {
  twice <- fe$term %in% fe$term[duplicated(fe[c("model", "term")])]
  key <- ifelse(twice, paste(fe$term, seq_along(fe$term), sep = "\r"), fe$term)
  first <- !duplicated(key)
  disp <- data.frame(Term = fe$term[first], stringsAsFactors = FALSE)
  for (k in names(models)) {
    rows <- match(key[first], ifelse(fe$model == k, key, NA))
    disp[[models[[k]]]] <- vapply(rows, function(i) {
      maihda_table_fmt(fe$estimate[i], fe$conf.low[i], fe$conf.high[i], digits = digits)
    }, character(1))
  }
  disp
}

# Rank every stratum by its model-predicted outcome, reusing the same per-stratum
# predictions as plot(type = "predicted") so the table matches the figure. Returns
# a data frame ordered from highest to lowest predicted value, with the predicted
# value (and the 95% interval the predicted view draws), the stratum size, and the stratum random
# effect (BLUP, and its interval).
maihda_strata_ranking <- function(object, summary_obj, scale = c("response", "link")) {
  scale <- match.arg(scale)
  if (!is.null(object$longitudinal_info)) {
    maihda_stop_longitudinal_scalar(
      "A ranked-strata table",
      stratum_slope = maihda_object_stratum_slope(object))
  }
  pred <- switch(object$engine,
    lme4 = maihda_stratum_predictions_lme4(object, summary_obj, scale = scale),
    brms = maihda_stratum_predictions_brms(object, summary_obj, scale = scale),
    wemix = maihda_stratum_predictions_wemix(object, summary_obj, scale = scale),
    ordinal = maihda_stratum_predictions_ordinal(object, summary_obj, scale = scale),
    stop("Unsupported engine: ", object$engine, call. = FALSE))

  se <- summary_obj$stratum_estimates
  if (is.null(se) || nrow(se) == 0) {
    stop("No stratum estimates available to rank.", call. = FALSE)
  }

  idx <- match(as.character(se$stratum), as.character(pred$stratum))
  bounds <- maihda_prediction_bounds(pred)
  out <- data.frame(
    stratum = as.character(se$stratum),
    label = if ("label" %in% names(se)) as.character(se$label) else NA_character_,
    n = pred$n[idx],
    predicted = pred$predicted_row[idx],
    predicted_lower = bounds$lower[idx],
    predicted_upper = bounds$upper[idx],
    random_effect = se$random_effect,
    re_lower = if ("lower_95" %in% names(se)) se$lower_95 else NA_real_,
    re_upper = if ("upper_95" %in% names(se)) se$upper_95 else NA_real_,
    stringsAsFactors = FALSE
  )

  out <- out[order(-out$predicted), , drop = FALSE]
  out <- data.frame(rank = seq_len(nrow(out)), out, row.names = NULL,
                    stringsAsFactors = FALSE)
  # Which interval the predicted values carry, for the printed footer: the joint one
  # for every stratum, the stratum effect's own for every stratum, or some of each.
  # A summary stratum with no prediction row carries no interval and is left out.
  joint <- bounds$joint[idx[!is.na(idx)]]
  attr(out, "predicted_interval") <-
    if (length(joint) > 0L && all(joint)) "joint" else if (!any(joint)) "effect" else "mixed"
  out
}

# Format one estimate (+ optional interval) for printing.
maihda_table_fmt <- function(est, lo = NA_real_, hi = NA_real_, digits = 3) {
  if (length(est) == 0 || is.na(est)) return("")
  s <- formatC(est, format = "f", digits = digits)
  if (!is.na(lo) && !is.na(hi)) {
    s <- sprintf("%s [%s, %s]", s,
                 formatC(lo, format = "f", digits = digits),
                 formatC(hi, format = "f", digits = digits))
  }
  s
}

# The footer print() puts under the tables: which estimates carry an interval and of
# what kind, read from the intervals the results table holds. Every brms interval is a
# posterior credible interval. On the likelihood engines the intercept's is the Wald
# interval summary() reports and the others come from the parametric bootstrap, which
# only the lme4 engine runs. Returns the lines, wrapped to `width`.
maihda_table_interval_note <- function(x, width = 76) {
  m <- x$models
  has_interval <- function(stats) {
    i <- which(m$statistic %in% stats)
    any(vapply(x$model_keys, function(k) {
      any(!is.na(m[[paste0(k, "_lower")]][i]) & !is.na(m[[paste0(k, "_upper")]][i]))
    }, logical(1)))
  }
  intercept_ci <- has_interval("Intercept")
  other_ci <- has_interval(setdiff(m$statistic, "Intercept"))
  variance_ci <- has_interval(c("Between-stratum variance", "Between-stratum SD", "VPC/ICC"))

  txt <- "Estimates are point values unless a [low, high] interval is shown."
  if (identical(x$engine, "brms")) {
    if (intercept_ci || other_ci) {
      txt <- c(txt, "In the model results, every interval is a posterior credible interval.")
    }
  } else {
    wald <- "the intercept interval is the Wald one summary() reports"
    boot <- "parametric bootstrap percentile intervals"
    if (intercept_ci && other_ci) {
      txt <- c(txt, sprintf("In the model results, %s and the others are %s.", wald, boot))
    } else if (intercept_ci) {
      txt <- c(txt, sprintf("In the model results, %s.", wald))
    } else if (other_ci) {
      txt <- c(txt, sprintf("In the model results, the intervals are %s.", boot))
    }
    if (!variance_ci) {
      txt <- c(txt, if (identical(x$engine, "lme4")) {
        sprintf("With bootstrap = TRUE the variance, SD and VPC rows get %s.", boot)
      } else {
        sprintf("The %s engine gives the variance, SD and VPC rows no interval.", x$engine)
      })
    }
  }
  strwrap(paste(txt, collapse = " "), width = width)
}

#' Print a MAIHDA results table
#'
#' @param x A \code{maihda_table} object from \code{\link{maihda_table}}.
#' @param digits Decimal places (defaults to the value stored on \code{x}).
#' @param ... Additional arguments (not used).
#' @return Invisibly, \code{x}.
#' @export
print.maihda_table <- function(x, digits = x$digits, ...) {
  pal <- maihda_palette()
  cat(pal$bold("MAIHDA Results Table"), "\n", sep = "")
  cat("====================\n\n")

  cat(sprintf("Engine: %s | Family: %s | Mode: %s\n",
              x$engine, x$family, x$mode))
  cat(sprintf("Observations: %s | Strata: %s\n",
              format(x$n_obs), format(x$n_strata_total)))
  if (!is.null(x$context_vars)) {
    cat(sprintf("Context: %s (crossed contextual random intercept)\n",
                paste(x$context_vars, collapse = ", ")))
  }

  # --- Model-results table ---------------------------------------------------
  disp <- data.frame(Statistic = x$models$statistic,
                     check.names = FALSE, stringsAsFactors = FALSE)
  for (k in x$model_keys) {
    vals <- vapply(seq_len(nrow(x$models)), function(i) {
      maihda_table_fmt(x$models[[k]][i], x$models[[paste0(k, "_lower")]][i],
                       x$models[[paste0(k, "_upper")]][i], digits = digits)
    }, character(1))
    disp[[x$model_labels[[k]]]] <- vals
  }
  cat("\n", pal$bold("Model results:"), "\n", sep = "")
  print(disp, row.names = FALSE)
  if (!is.null(x$models_note)) {
    cat("\n", pal$muted(paste0("Note: ", x$models_note)), "\n", sep = "")
  }

  # --- Fixed effects (include_fixed = TRUE) ----------------------------------
  if (!is.null(x$fixed_effects)) {
    cat("\n", pal$bold("Fixed effects:"), "\n", sep = "")
    if (nrow(x$fixed_effects) > 0) {
      print(maihda_table_fixed_display(x$fixed_effects, x$fixed_models, digits),
            row.names = FALSE)
    }
    cat(paste0("  ", strwrap(x$fixed_note, width = 74)), sep = "\n")
  }

  # --- Ranked-strata table ---------------------------------------------------
  if (!is.null(x$strata) && nrow(x$strata) > 0) {
    st <- x$strata
    scale_lab <- if (identical(x$scale, "response")) "predicted value" else "predicted (link scale)"
    by_lab <- switch(x$ranked_by, null = "null model", adjusted = "adjusted model", "model")
    cat("\n", pal$bold(sprintf("Strata ranked by %s (%s):", scale_lab, by_lab)), "\n", sep = "")

    fmt_row <- function(rows) {
      data.frame(
        Rank = as.character(rows$rank),
        Stratum = ifelse(!is.na(rows$label), rows$label, rows$stratum),
        N = as.character(rows$n),
        Predicted = vapply(seq_len(nrow(rows)), function(i)
          maihda_table_fmt(rows$predicted[i], rows$predicted_lower[i],
                           rows$predicted_upper[i], digits = digits), character(1)),
        `Stratum RE` = vapply(seq_len(nrow(rows)), function(i)
          maihda_table_fmt(rows$random_effect[i], rows$re_lower[i],
                           rows$re_upper[i], digits = digits), character(1)),
        check.names = FALSE, stringsAsFactors = FALSE)
    }

    n <- x$n_strata
    if (nrow(st) > 2 * n) {
      top <- fmt_row(utils::head(st, n))
      bottom <- fmt_row(utils::tail(st, n))
      sep <- top[1, ]
      sep[] <- "..."
      combined <- rbind(top, sep, bottom)
      print(combined, row.names = FALSE)
      cat(sprintf("  (%d strata between ranks %d and %d not shown; see $strata)\n",
                  nrow(st) - 2 * n, n + 1, nrow(st) - n))
    } else {
      print(fmt_row(st), row.names = FALSE)
    }
    # What the predicted intervals cover: brms bars are posterior intervals, lme4 bars
    # take the variance estimates as known; a crossed-dimensions prediction also
    # carries the dimension random effects.
    covered <- paste0("the fixed effects",
                      if (isTRUE(x$strata_crossed)) ", the dimension effects" else "",
                      " and the stratum effect together")
    joint_txt <- if (identical(x$engine, "brms")) {
      paste0("are posterior intervals over ", covered)
    } else {
      paste0("cover ", covered, ", given the variance estimates")
    }
    re_txt <- switch(if (is.null(x$ranked_by)) "" else x$ranked_by,
      adjusted = paste0("Stratum RE is the adjusted model's stratum BLUP, the departure ",
                        "from the dimensions' additive effects."),
      null = "Stratum RE is the null model's stratum BLUP, the stratum's total departure.",
      if (isTRUE(x$strata_crossed)) {
        paste0("Stratum RE is the interaction BLUP, the departure from the ",
               "dimensions' additive effects.")
      } else {
        "Stratum RE is the stratum BLUP."
      })
    cat(switch(
      if (is.null(x$strata_interval)) "effect" else x$strata_interval,
      joint = paste0("  Predicted intervals ", joint_txt, "; "),
      mixed = paste0("  Predicted intervals ", joint_txt, " where available, ",
                     "otherwise the stratum effect only; "),
      "  Predicted intervals are conditional (random-effect) only; "),
      re_txt, "\n", sep = "")
  } else if (!is.null(x$strata_note)) {
    cat("\nRanked strata: ", x$strata_note, "\n", sep = "")
  }

  cat("\n", paste(maihda_table_interval_note(x), collapse = "\n"), "\n", sep = "")
  invisible(x)
}
