# Pre-model MAIHDA sample description.
#
# The natural counterpart to the post-model maihda_table(): where maihda_table()
# reports the fitted null/adjusted results and ranked strata, maihda_describe()
# reports the sample the model is about to see -- the "Table 1" of an applied
# MAIHDA write-up (total N, the complete-case analytic sample, observed vs.
# expected intersectional strata, dimension distributions, per-stratum outcome
# summaries, missingness accounting, and context units). It introduces no new
# machinery: the strata come from make_strata() via the same shorthand
# resolution as fit_maihda() (maihda_resolve_strata_formula), the auto-bin cut-points
# and the analytic sample from the rows the engines keep (maihda_strata_bin_rows), the
# family from the same auto-detection as the fitters, and the outcome values coded over
# the levels the model fits (maihda_describe_code_outcome) and read by the same
# family-aware extraction as the plots (maihda_observed_outcome_for_plot) -- so the
# description matches a subsequent fit_maihda() / maihda(), except where only brms drops
# a row (Missing data, below).

# Documented thresholds for the data-quality flags in $warnings.
.maihda_describe_high_missing <- 10     # % outcome missingness that trips the overall flag
.maihda_describe_conc_floor <- 10       # % floor for the per-stratum concentration flag
.maihda_describe_context_levels <- 10   # fewer context levels weakly identify the variance
.maihda_describe_small_unit <- 5        # a context unit with fewer obs is "small"
.maihda_describe_id_levels <- 50        # a dimension with >= this many levels looks like an ID
.maihda_describe_id_ratio <- 0.5        # ... or with more unique levels than half the rows
.maihda_describe_max_enum <- 100000     # cap on Cartesian enumeration of empty strata

#' Describe the MAIHDA sample before fitting
#'
#' @description
#' Builds the standard \dQuote{Table 1} descriptives of a MAIHDA analytic sample
#' \emph{before} any model is fitted: the total and complete-case sample sizes,
#' the observed vs. expected intersectional strata (and which are empty or
#' small), the distribution of each stratum-defining dimension, family-aware
#' outcome summaries per stratum and per dimension level, missing-data
#' accounting, and -- for a contextual cross-classified design -- the context
#' units. It is the pre-model counterpart of \code{\link{maihda_table}}.
#'
#' The description comes from the \emph{same machinery} as the model: the strata
#' are built by \code{\link{make_strata}} via the same formula-shorthand
#' resolution as \code{\link{fit_maihda}}, with the cut-points of an auto-binned
#' numeric dimension taken from the rows the fit uses, the analytic sample
#' reproduces the engines' own row selection (missing outcome, covariates, stratum
#' dimensions, context, and -- for a weighted design -- missing/non-positive
#' sampling weights), and the outcome family uses the same auto-detection as the
#' fitters. Stratum IDs, labels, and counts therefore match a subsequent
#' \code{fit_maihda()} / \code{\link{maihda}} on the same formula and data, except where
#' only \code{brms} drops a row (see Missing data).
#' \code{make_strata()} on its own takes the cut-points from every row, so its
#' strata are the same when the model drops no row.
#'
#' @details
#' \strong{Family-aware outcome summaries.} The outcome summaries per stratum,
#' per dimension level and overall depend on the resolved family, and the
#' applied summary type is recorded in \code{$outcome_summary} -- a 0/1 outcome
#' is never described with a Gaussian mean/SD as if continuous:
#' \itemize{
#'   \item gaussian (and other continuous families): mean, SD, median, min, max;
#'   \item binomial (including an aggregated outcome written either as
#'     \code{cbind(success, failure)} or, for \code{brms}, as
#'     \code{success | trials(n)}): event count, trials, and the observed
#'     proportion. The second level of a two-level outcome is the event, whatever
#'     its coding (0/1, 1/2, a factor or text). Under \code{brms::bernoulli()} two
#'     values that are not whole numbers are coded 0/1 as well, and a single value
#'     is 1 unless it is 0, as brms codes them. Trials are the binomial
#'     denominator, so a row with a missing or non-positive trial count has no
#'     observed outcome. Any other numeric outcome is read as proportions; a
#'     value outside 0 to 1 in a row the model fits is an error, because no
#'     binomial model takes it;
#'   \item poisson / negative binomial: the same numeric summaries, read as the
#'     observed count mean (rate);
#'   \item cumulative (ordinal): the mean and (lower) median category score
#'     (the categories among the rows the model fits, scored 1..K in level order,
#'     the same convention as the package's plots), with the full category
#'     distribution in \code{$outcome_levels}.
#' }
#'
#' \strong{Rows behind each summary.} \code{$strata} and
#' \code{$outcome_overall} summarise every row with an observed outcome, which
#' can include rows a model drops, for example for a missing covariate. If such a
#' row holds a value of a two-level or ordered outcome that none of the fitted rows
#' has, the value counts as a missing outcome; \code{$warnings} names it, unless
#' the fit being described already stores it as missing.
#' \code{$dimensions} summarises each level over its rows in the analytic
#' sample, the rows a model fits, pooling the strata that share the level row by
#' row: a level's mean is the mean of its rows, not of its stratum means. Its
#' \code{n} and \code{n_missing_outcome} count every row with the level. For a
#' fitted model the analytic rows are found through the row names of its stored
#' analytic frame, and are used only when the rows these point to hold the
#' frame's own strata, model variables and weights. Otherwise, as can happen for
#' a \code{brms} fit with \code{sampling_weights} that dropped rows of a tibble,
#' \code{n_analytic} and the level summaries are \code{NA}, and describing the
#' formula and data gives them.
#'
#' \strong{Intersectional sparsity.} \code{$overview} contrasts
#' \code{n_strata_observed} with \code{n_strata_expected} (the full Cartesian
#' product of the observed dimension levels) and \code{n_empty_strata}; with
#' \code{include_empty_strata = TRUE} the empty combinations are enumerated as
#' rows of \code{$strata} (with \code{stratum = NA}, so real stratum IDs stay
#' identical to a subsequent fit). With many small strata the stratum effects are
#' shrunk toward the mean and the variance components are imprecise with either
#' engine.
#'
#' \strong{Missing data.} \code{$overview} separates the rows outside every
#' stratum -- with a missing stratum dimension (\code{make_strata()} routes them to
#' the NA stratum), with a value of an auto-binned dimension outside its
#' cut-points, which only a row the model drops can have, or with every dimension
#' observed but no stratum, as when \code{make_strata()} drops a combination with
#' fewer rows than \code{min_n} -- from rows with a missing outcome, and reports
#' the resulting complete-case \code{n_analytic} -- computed with the same row mask
#' the engines apply, so it equals \code{nrow(fit_maihda(...)$data)}, except that
#' without \code{sampling_weights} a row with a missing value under a term that
#' gives it a value, such as \code{is.na(x)}, is
#' counted although \code{engine = "brms"} drops it; describing that fit leaves it out.
#' An explicit \code{NA} level of a factor (\code{addNA()}) is a missing value in the
#' outcome, a stratum dimension, a grouping column of the formula and a context, as in
#' the fit, and \code{$warnings} names those columns.
#'
#' \strong{Weights.} With \code{sampling_weights}, weighted counts and weighted
#' outcome means/proportions are reported alongside the unweighted ones, and
#' rows with a missing or non-positive weight are excluded from the analytic
#' sample (as the weighted engines do). As elsewhere in the package, these are
#' population-weighted \emph{point} summaries -- not a complex survey design; no
#' design-based variances are computed.
#'
#' \strong{Units.} \code{maihda_describe()} treats rows as the unit of
#' description. For longitudinal (long-format) data a row is a measurement
#' occasion, not a person; describing a fitted longitudinal model
#' (\code{fit_maihda(id =, time =)}) additionally reports \code{n_individuals}
#' and the median occasions per individual in \code{$overview}.
#'
#' \strong{Fitted-model input.} A \code{maihda_model} (or the
#' \code{maihda_analysis} bundle from \code{\link{maihda}}) can be described
#' post hoc; the formula, data, family, context, and sampling weights are taken
#' from the fit, so the description covers the exact analytic sample the model
#' used. For the \code{wemix}/\code{ordinal} engines the stored data already
#' \emph{is} the pre-filtered analytic sample, so total and analytic counts
#' coincide there.
#'
#' @param x A model formula (with the intersectional shorthand
#'   \code{outcome ~ covars + (1 | var1:var2)} or \code{... + (1 | stratum)}
#'   after \code{\link{make_strata}}), or a fitted \code{maihda_model} /
#'   \code{maihda_analysis} to describe post hoc.
#' @param data A data frame with the model variables; required when \code{x} is
#'   a formula, and must be omitted for a fitted-model input.
#' @param context Optional character vector naming higher-level context
#'   column(s), exactly as in \code{\link{fit_maihda}}; adds the per-unit
#'   \code{$context} table and the contextual identification checks. Must be
#'   omitted for a fitted-model input (taken from the fit).
#' @param family \code{NULL} (default) auto-detects the family the same way the
#'   fitters do -- a binary outcome becomes \code{"binomial"}, an ordered factor
#'   with 3+ levels becomes the cumulative (ordinal) model, anything else is
#'   described as \code{"gaussian"}. An outcome with one value on every row the model
#'   fits, which the fitters refuse, is then described with a
#'   \code{"constant_outcome"} row in \code{$warnings} when it is a number or a
#'   logical, and is an error when it is a label or a factor level. Otherwise any
#'   family specification \code{\link{fit_maihda}} accepts (e.g. \code{"poisson"},
#'   \code{"negbinomial"}, a family object). Must be omitted for a fitted-model
#'   input.
#' @param sampling_weights Optional single character string naming a numeric
#'   column of \code{data} with individual sampling (design) weights, as in
#'   \code{\link{fit_maihda}}; adds weighted counts and outcome summaries. Must
#'   be omitted for a fitted-model input.
#' @param flag_stratum_n Strata with \code{n} at or below this threshold are
#'   \emph{flagged} as small (column \code{small} of \code{$strata} and a
#'   \code{$warnings} entry) -- never dropped. This deliberately differs from
#'   \code{make_strata()}'s \code{min_n}, which drops. Default 20.
#' @param include_empty_strata Logical; when \code{TRUE} (default) the
#'   zero-count combinations of the observed dimension levels are appended to
#'   \code{$strata} with \code{stratum = NA} and \code{n = 0}.
#' @param autobin Passed to \code{\link{make_strata}} when the formula shorthand
#'   builds the strata, with the cut-points taken from the rows the fit uses, so
#'   the description matches a fit with the same \code{autobin} setting. Ignored
#'   for a fitted-model input (the strata are already built). Default \code{TRUE}.
#' @param digits Decimal places used by the \code{print()} method. Default 3.
#' @param weights Optional precision weights, given as a bare column name of
#'   \code{data} exactly as in \code{\link{fit_maihda}}, so the same call
#'   describes and fits the same sample. Rows whose weight is missing, zero,
#'   negative or non-finite are excluded from the analytic sample, as the engines
#'   exclude them. For a \strong{binomial} model the weights also supply the
#'   denominator of R's second aggregated-binomial idiom (see \code{?glm}), in
#'   which the trial counts ride in \code{weights} rather than in a
#'   \code{cbind(successes, failures)} response; the outcome is then summarised
#'   as events out of trials instead of one trial per row. That reading applies
#'   when the weights are non-unit whole numbers -- the same rule
#'   \code{\link{maihda_discriminatory_accuracy}} uses, so the two never report
#'   different sample sizes for one model -- and it covers a proportion response
#'   and a two-level frequency-cell response alike. Non-integral weights are not
#'   trial counts and are left alone. The \code{binomial_weights} overrides
#'   available on the AUC have no counterpart here: they select an estimand for the
#'   concordance, not a way to count a sample. Mutually exclusive with
#'   \code{sampling_weights}, which are design weights and mean something
#'   different. Must be omitted for a fitted-model input (the fit already carries
#'   its weights). Supply it by name.
#'
#' @return An object of class \code{maihda_describe}: a list of export-ready
#'   data frames (pass to \code{write.csv()} or \code{knitr::kable()}) plus
#'   metadata:
#'   \item{overview}{one row: \code{n_total}, \code{n_missing_outcome},
#'     \code{pct_missing_outcome}, \code{n_rows_missing_dimensions} (rows
#'     outside every stratum), \code{n_analytic}, \code{n_strata_observed},
#'     \code{n_strata_expected}, \code{n_empty_strata}; plus
#'     \code{n_invalid_weights}/\code{sum_weights} for a weighted description
#'     and \code{n_individuals}/\code{median_occasions_per_individual} for a
#'     fitted longitudinal model}
#'   \item{dimensions}{one row per level of each MAIHDA dimension:
#'     \code{dimension}, \code{level}, \code{n}, \code{pct}, and
#'     \code{n_weighted}/\code{pct_weighted} for a weighted description; then
#'     \code{n_analytic} (the level's rows in the analytic sample),
#'     \code{n_missing_outcome} and \code{pct_missing_outcome} (out of
#'     \code{n}), and the family-aware outcome summary columns over the level's
#'     analytic rows, pooled over the other dimensions (\code{NULL} when the
#'     dimensions are unknown, e.g. a hand-built \code{stratum} column)}
#'   \item{strata}{one row per stratum: \code{stratum}, \code{label}, the
#'     dimension values, \code{n}, \code{n_analytic}, \code{n_missing_outcome},
#'     \code{pct_missing_outcome}, the family-aware outcome summary columns over
#'     the stratum's rows with an observed outcome, and the
#'     \code{small}/\code{empty} flags}
#'   \item{outcome_overall}{the same family-aware outcome summary over every row
#'     with an observed outcome}
#'   \item{outcome_levels}{the outcome's category distribution (binomial /
#'     ordinal outcomes; \code{NULL} otherwise), under the labels in the data: 0
#'     and 1 for a fit that recoded a two-level outcome}
#'   \item{context}{one row per context unit: \code{context}, \code{level},
#'     \code{n}, \code{n_analytic}, \code{pct} (\code{NULL} without a context)}
#'   \item{missingness}{per variable (outcome, each dimension, each context,
#'     the weight column): \code{n_missing} and \code{pct_missing}}
#'   \item{warnings}{data-quality flags as a data frame of \code{check} /
#'     \code{message} rows (zero rows when clean): an outcome with one value on every
#'     row the model fits, columns whose explicit \code{NA}
#'     level counts as a missing value, auto-binned or ID-like or
#'     linear-numeric dimensions, empty/small strata, rows outside every
#'     stratum, outcome values the model does not fit, high or concentrated
#'     outcome missingness, and weakly identified contexts}
#'   \item{observations}{a slim per-row frame (stratum and the outcome
#'     numerator/denominator on the summary scale) kept so \code{plot()} is
#'     self-contained}
#'   \item{outcome, family, family_detected, outcome_summary, event_level,
#'     strata_vars, context_vars, sampling_weights, source, engine,
#'     longitudinal, response_recoding, call, ...}{metadata used by
#'     \code{print()}}
#'
#' @seealso \code{\link{maihda_table}} for the post-model tables,
#'   \code{\link{make_strata}}, \code{\link{fit_maihda}},
#'   \code{\link[=plot.maihda_describe]{plot}} for the descriptive plots.
#'
#' @examples
#' data(maihda_health_data)
#' desc <- maihda_describe(BMI ~ Age + (1 | Gender:Race:Education),
#'                         data = maihda_health_data, flag_stratum_n = 20)
#' desc
#' desc$overview
#' head(desc$strata)
#'
#' # Binary outcome: auto-detected binomial, proportions instead of means
#' desc_bin <- maihda_describe(Obese ~ (1 | Gender:Race:Education),
#'                             data = maihda_health_data)
#' desc_bin$outcome_levels
#'
#' # Contextual cross-classified design (country as context)
#' data(maihda_country_data)
#' desc_ctx <- maihda_describe(math ~ escs + (1 | gender:ses),
#'                             data = maihda_country_data, context = "country")
#' desc_ctx$context
#'
#' # Export-ready tables
#' # write.csv(desc$strata, "table1_strata.csv", row.names = FALSE)
#'
#' @export
#' @importFrom stats median quantile sd complete.cases setNames
maihda_describe <- function(x, data = NULL, context = NULL, family = NULL,
                            sampling_weights = NULL, flag_stratum_n = 20,
                            include_empty_strata = TRUE, autobin = TRUE,
                            digits = 3, weights = NULL) {
  # `weights` is deliberately the LAST formal rather than sitting beside
  # `sampling_weights` where it reads better: inserting it mid-signature would shift
  # every positional argument after it in code written against 0.2.1.
  # Non-standard evaluation, as in fit_maihda(weights = ), so the same call works for
  # both; captured before any use because on the fitted-model branch there is no
  # `data` to evaluate it against, only a request to reject it.
  weights_quo <- rlang::enquo(weights)
  weights_supplied <- !rlang::quo_is_null(weights_quo)
  if (!is.numeric(flag_stratum_n) || length(flag_stratum_n) != 1 ||
      !is.finite(flag_stratum_n) || flag_stratum_n < 0) {
    stop("'flag_stratum_n' must be a single non-negative number.", call. = FALSE)
  }
  if (!isTRUE(include_empty_strata) && !isFALSE(include_empty_strata)) {
    stop("'include_empty_strata' must be TRUE or FALSE.", call. = FALSE)
  }
  call <- match.call()

  # --- Fitted-model input: describe the exact sample the fit used -------------
  if (inherits(x, "maihda_analysis") || inherits(x, "maihda_model")) {
    if (!is.null(data) || !is.null(context) || !is.null(family) ||
        !is.null(sampling_weights) || weights_supplied) {
      stop("'x' is a fitted MAIHDA object and already carries its data, ",
           "context, family, and weights; do not also supply 'data', ",
           "'context', 'family', 'sampling_weights', or 'weights'.", call. = FALSE)
    }
    source <- if (inherits(x, "maihda_analysis")) "maihda_analysis" else "maihda_model"
    model <- if (inherits(x, "maihda_analysis")) x$model else x
    if (!inherits(model, "maihda_model")) {
      stop("The maihda_analysis object carries no fitted model to describe.",
           call. = FALSE)
    }
    return(maihda_describe_from_model(model, source = source,
                                      flag_stratum_n = flag_stratum_n,
                                      include_empty_strata = include_empty_strata,
                                      digits = digits, call = call))
  }

  # --- Formula + data input ----------------------------------------------------
  if (!inherits(x, "formula")) {
    stop("'x' must be a model formula, a maihda_model (from fit_maihda()), or ",
         "a maihda_analysis (from maihda()).", call. = FALSE)
  }
  if (is.null(data)) {
    stop("'data' is required when 'x' is a formula.", call. = FALSE)
  }
  if (!is.data.frame(data)) {
    stop("'data' must be a data frame.", call. = FALSE)
  }
  # A variable taken out with `-` drops no row in any engine (fit_maihda()).
  x <- maihda_drop_removed_terms(x)
  context <- maihda_validate_context(context, data)
  if (!is.null(sampling_weights)) {
    sampling_weights <- maihda_validate_sampling_weights(sampling_weights, data)
  }
  # An explicit NA level of the outcome, a grouping column or the context is a missing
  # value, as in fit_maihda(); $warnings names the columns.
  na_read <- maihda_na_levels_as_missing(data, maihda_na_level_columns(x, data, context))
  data <- na_read$data
  na_levels <- na_read$na_levels
  # Precision weights, resolved against `data` exactly as fit_maihda() resolves its
  # own: the same column name gives the same rows and the same binomial denominator
  # in both calls. They are mutually exclusive with design weights there, so they are
  # here -- the two mean different things and only one can be `weights =`.
  weights_value <- NULL
  if (weights_supplied) {
    if (!is.null(sampling_weights)) {
      stop("Supply either 'sampling_weights' (design weights) or 'weights' ",
           "(precision weights), not both.", call. = FALSE)
    }
    weights_value <- tryCatch(
      rlang::eval_tidy(weights_quo, data = data),
      error = function(e) stop("maihda_describe(): could not evaluate 'weights' ",
                               "in the data: ", conditionMessage(e), call. = FALSE))
    if (length(weights_value) != nrow(data)) {
      stop("'weights' must be a numeric vector with one value per row of 'data'.",
           call. = FALSE)
    }
    # Read as numbers, and zero / negative / non-finite -> NA, the rows lme4 actually drops.
    # Shared with the fitters, so the analytic sample described here is the one that would be
    # fit.
    weights_value <- maihda_normalize_precision_weights(
      weights_value, nrow(data), "lme4", "maihda_describe()",
      rows = maihda_strata_bin_rows(x, data, extra_vars = context))
  }

  # The weights that decide which rows an engine fits: the sampling-weight mask
  # (missing / non-positive -> NA), or NULL when no `weights` was given and otherwise
  # the NA-normalised precision weights, whose NA rows maihda_row_mask() drops as the
  # engines drop them.
  detect_weights <- if (!is.null(sampling_weights)) {
    maihda_sampling_weight_mask(data[[sampling_weights]])
  } else {
    weights_value
  }
  # Both weighted engines also leave out every row with a missing value in a column the
  # formula names (maihda_wemix_named_rows()), even under is.na(x).
  if (!is.null(sampling_weights)) {
    detect_weights[!maihda_wemix_named_rows(x, data)] <- NA
  }

  # Resolve the strata exactly as fit_maihda() would: the shared helper parses
  # the shorthand, calls make_strata() with the auto-bin cut-points taken from the
  # rows the fit uses, and rewrites the grouping to (1 | stratum) -- identical IDs,
  # labels, counts, and validation errors.
  bin_rows <- maihda_strata_bin_rows(x, data, weights = detect_weights,
                                     extra_vars = context)
  strata_res <- maihda_resolve_strata_formula(x, data, autobin, bin_rows = bin_rows)
  formula <- strata_res$formula
  data <- strata_res$data
  if (!"stratum" %in% names(data)) {
    stop("The formula has no intersectional stratum term. Use the shorthand ",
         "(1 | var1:var2), or build the strata with make_strata() and include ",
         "(1 | stratum).", call. = FALSE)
  }

  # Family: auto-detect with the fitters' own detection (on the same analytic
  # sample, incl. the weighted engines' weight-based row drops and the rows with a
  # missing context, which enters the formula only below), or resolve an explicit
  # specification with the fitters' own resolver.
  family_detected <- FALSE
  constant_outcome <- NULL
  if (is.null(family)) {
    # An outcome with one value on the rows the model fits, which the fitters refuse:
    # a number or a logical is described with a warning row, while a label or a
    # factor level has no description under the Gaussian family taken here.
    constant <- maihda_constant_response(formula, data, weights = detect_weights,
                                         extra_vars = context)
    if (!is.null(constant)) {
      constant_outcome <- maihda_constant_outcome_message(
        maihda_constant_outcome_label(formula), constant)
      if (is.character(constant$value) || is.factor(constant$value)) {
        stop(constant_outcome, call. = FALSE)
      }
    }
    if (isTRUE(tryCatch(
      maihda_response_is_binary(formula, data, weights = detect_weights,
                                extra_vars = context),
      error = function(e) FALSE))) {
      fam_obj <- stats::binomial()
      family_detected <- TRUE
    } else if (isTRUE(tryCatch(
      maihda_response_is_ordinal(formula, data, weights = detect_weights,
                                 extra_vars = context),
      error = function(e) FALSE))) {
      fam_obj <- maihda_cumulative("logit")
      family_detected <- TRUE
    } else {
      fam_obj <- stats::gaussian()
    }
  } else {
    fam_obj <- maihda_resolve_family_spec(family)
  }

  # Contextual design: same validation + formula append as fit_maihda(), so the
  # analytic row mask below also drops rows with a missing context.
  if (!is.null(context)) {
    formula <- maihda_apply_context_formula(formula, context,
                                            strata_res$strata_vars)
  }

  # The analytic (complete-case) sample: exactly the rows an engine would fit --
  # transformed terms honoured, NA stratum (a row outside every stratum) /
  # missing outcome / covariates / context dropped, and missing/non-positive
  # sampling weights excluded the way the weighted engines exclude them.
  keep <- maihda_strata_bin_rows(formula, data, weights = detect_weights)

  maihda_describe_build(
    formula = formula, data = data, analytic_data = data[keep, , drop = FALSE],
    model_agg = maihda_describe_formula_agg(formula, data, keep, fam_obj,
                                            weights_value),
    fam_obj = fam_obj, family_detected = family_detected,
    strata_info = strata_res$strata_info, strata_vars = strata_res$strata_vars,
    sep = strata_res$strata_sep, autobin_info = strata_res$autobin_info,
    context_vars = context, sampling_weights = sampling_weights,
    flag_stratum_n = flag_stratum_n,
    include_empty_strata = include_empty_strata,
    source = "formula", engine = NULL, longitudinal_info = NULL,
    response_recoding = NULL, digits = digits, call = call,
    analytic_rows = keep, na_levels = na_levels, constant_outcome = constant_outcome
  )
}

# Describe a fitted maihda_model post hoc: formula/data/family/context/weights
# come from the fit, per-stratum analytic counts from the stored analytic frame
# (model$data, the rows the engine actually used), and totals from the pre-fit
# data (model$original_data). For the wemix/ordinal engines original_data
# already IS the pre-filtered analytic sample, so totals == analytic there.
maihda_describe_from_model <- function(model, source, flag_stratum_n,
                                       include_empty_strata, digits, call) {
  data <- model$original_data
  if (!is.data.frame(data)) {
    stop("The fitted model carries no original data to describe.", call. = FALSE)
  }
  maihda_describe_build(
    formula = model$formula, data = data, analytic_data = model$data,
    model_agg = maihda_describe_model_agg(model, data),
    fam_obj = model$family, family_detected = FALSE,
    strata_info = model$strata_info, strata_vars = model$strata_vars,
    sep = model$strata_sep, autobin_info = model$strata_autobin_info,
    context_vars = model$context_vars,
    sampling_weights = model$sampling_weights,
    flag_stratum_n = flag_stratum_n,
    include_empty_strata = include_empty_strata,
    source = source, engine = model$engine,
    longitudinal_info = model$longitudinal_info,
    response_recoding = model$response_recoding,
    digits = digits, call = call, na_levels = model$na_levels
  )
}

# Per-row aggregated-binomial success / trial counts implied by a PRE-FIT
# `weights =` argument, aligned to all of `data`'s rows, or NULL when the response
# and weights are not an aggregated binomial. The formula-path counterpart of
# maihda_describe_model_agg(); both defer to maihda_agg_counts_from_weights(), so
# maihda_describe(f, d, weights = n) and maihda_describe(fit_maihda(f, d, weights = n))
# report the same events and trials.
#
# The rule is applied to the ANALYTIC rows (`keep`) rather than to all of `data`, for
# the same reason the fitted-model path reads it off the analytic frame: those are the
# rows an engine would see, and a single NA-weight or NA-covariate row would otherwise
# decide for the whole sample whether the weights look like trial counts at all. Rows
# outside the mask get NA trials and are counted as having no observed outcome, as on
# the fitted-model path.
maihda_describe_formula_agg <- function(formula, data, keep, fam_obj, weights_value) {
  n_total <- nrow(data)
  if (is.null(weights_value) || length(weights_value) != n_total ||
      !is.logical(keep) || length(keep) != n_total || !any(keep)) {
    return(NULL)
  }
  # Gate on the family before the detector runs, so a Gaussian proportion outcome
  # with integral precision weights is never warned about as "successes".
  fam_name <- tryCatch(maihda_normalize_family_name(fam_obj$family),
                       error = function(e) NA_character_)
  if (!isTRUE(fam_name %in% c("binomial", "quasibinomial"))) {
    return(NULL)
  }
  y <- tryCatch(eval(maihda_describe_response_expr(formula), envir = data,
                     enclos = environment(formula)),
                error = function(e) NULL)
  # A cbind() matrix response carries its own denominator; it is summarised row-wise
  # upstream and must not be routed through the weights rule.
  if (is.null(y) || !is.null(dim(y)) || length(y) != n_total) {
    return(NULL)
  }
  # The rule reads the outcome the engine gets, 0/1 for a two-level one of any coding.
  y <- maihda_describe_code_outcome(y, y[keep], "binomial")$values
  if (!is.numeric(y)) {
    return(NULL)
  }
  agg <- maihda_agg_counts_from_weights(y[keep], weights_value[keep],
                                        context = "Aggregated-binomial outcome")
  if (is.null(agg)) {
    return(NULL)
  }
  successes <- rep(NA_real_, n_total)
  trials <- rep(NA_real_, n_total)
  successes[keep] <- agg$successes
  trials[keep] <- agg$trials
  list(successes = successes, trials = trials)
}

# Per-row aggregated-binomial success / trial counts of a FITTED model, aligned to
# its pre-fit `data` (model$original_data) rows, or NULL when the fit is not an
# aggregated binomial that only the fitted object can reveal.
#
# R has two spellings of an aggregated binomial, and only one of them is visible in
# the formula: cbind(successes, failures) (a matrix response, which
# maihda_describe_build() already summarises row-wise) and -- per ?glm -- a
# PROPORTION response whose trial counts are supplied as `weights =`. The second
# leaves no trace on the formula, so maihda_trials_from_formula() cannot see it and
# describe took the denominator to be 1 per ROW: a 12-row, 340-of-617 sample was
# reported as "6.42 events / 12 trials (53.5%)" -- a fractional event count over a
# row count -- while maihda_discriminatory_accuracy() read the same fit as 340 cases
# / 277 controls. Two numbers for one model.
#
# The rule is not re-implemented here: maihda_da_aggregated_counts() IS the rule, so
# describe and the AUC cannot drift apart -- including through changes to the rule.
# It currently reads any non-unit integral prior weights as trial counts whatever the
# response, so the frequency-cell spelling (a 0/1 response whose counts ride in
# `weights =`) reports the same events and trials here as cbind(successes, failures)
# does. describe always takes that "auto" reading; the AUC's binomial_weights =
# "trials" / "analytic" overrides are estimand choices for the concordance and have no
# counterpart in a sample description. Non-lme4 engines return NULL: brms trials come
# off the formula's trials() term, and the wemix/ordinal engines carry no aggregated
# response.
#
# ROW ALIGNMENT: the counts live on the analytic frame (model$data, the rows the
# engine kept), while describe evaluates the outcome on the pre-fit frame, so the two
# differ in length whenever a row was dropped for a missing covariate. model$data is
# a model frame and therefore carries the pre-fit row NAMES; map through them, and
# return NULL rather than guess if that mapping is not exact -- reporting counts
# against the wrong rows would be worse than the row-denominator this fixes.
#
# A pre-fit row that is NOT in the analytic frame gets NA trials, which the caller
# then counts as a missing outcome. That is a real cost of this spelling and is
# stated rather than hidden: the trial counts ARE the response's denominator here and
# are only recoverable from the fit, so an excluded row has no summarisable outcome
# left -- unlike cbind(successes, failures), whose denominator sits in the pre-fit
# data and is summarised for every row. The alternative, totals that silently cover
# fewer rows than the "non-missing" count beside them, would not reconcile.
maihda_describe_model_agg <- function(model, data) {
  if (!identical(model$engine, "lme4") || !is.data.frame(model$data)) {
    return(NULL)
  }
  # Gate on the family BEFORE running the detector, not just on its result. The
  # detector's rule -- a response inside [0, 1] with non-unit integral weights -- is
  # a perfectly ordinary Gaussian fit too (a proportion outcome with precision
  # weights), and while describe would discard the counts a few lines later under
  # `outcome_kind != "binomial"`, the detector would already have warned about
  # "successes" at a model that has no successes in it.
  if (!isTRUE(maihda_model_family_name(model) %in%
              c("binomial", "quasibinomial"))) {
    return(NULL)
  }
  agg <- tryCatch(
    maihda_da_aggregated_counts(model, context = "Aggregated-binomial outcome"),
    error = function(e) NULL)
  if (is.null(agg) || length(agg$trials) != nrow(model$data)) {
    return(NULL)
  }
  n_total <- nrow(data)
  idx <- if (nrow(model$data) == n_total) {
    # No row was dropped, so the analytic frame IS the pre-fit frame, in order.
    seq_len(n_total)
  } else {
    rn <- rownames(model$data)
    dn <- rownames(data)
    m <- if (is.null(rn) || is.null(dn)) NULL else match(rn, dn)
    if (is.null(m) || anyNA(m) || anyDuplicated(m)) return(NULL)
    m
  }
  successes <- rep(NA_real_, n_total)
  trials <- rep(NA_real_, n_total)
  successes[idx] <- as.numeric(agg$successes)
  trials[idx] <- as.numeric(agg$trials)
  list(successes = successes, trials = trials)
}

# Which rows of the pre-fit `data` form the analytic sample, as a logical vector, or
# NULL when they cannot be identified. The formula path passes its keep mask. The
# model path maps the analytic frame (model$data) to `data` through the row names the
# frame keeps from it -- lme4 and brms model frames keep them, and the wemix / ordinal
# frames are `data` itself -- as maihda_describe_model_agg() does. A frame with as many
# rows as `data` dropped none of them. The mapping is used only if the rows it points
# to hold the frame's own values: its strata, every plain column the two share (the
# raw outcome, trials and covariates; the package's derived .maihda_* columns, which a
# fit may recompute, are left out) and, beside the .maihda_sw column of a brms fit
# with sampling weights, design weights `w` proportional to it. A subset of a tibble
# is renumbered 1..m, so the names of a brms frame pruned for its sampling weights can
# point to other rows. A brms frame stores the raw model variables, so once its values
# match, every per-row input of the level summaries is the frame's own.
maihda_describe_analytic_rows <- function(data, analytic_data, keep = NULL, w = NULL) {
  n_total <- nrow(data)
  if (is.logical(keep) && length(keep) == n_total) {
    return(!is.na(keep) & keep)
  }
  if (!is.data.frame(analytic_data)) {
    return(NULL)
  }
  if (nrow(analytic_data) == n_total) {
    return(rep(TRUE, n_total))
  }
  rn <- rownames(analytic_data)
  dn <- rownames(data)
  m <- if (is.null(rn) || is.null(dn)) NULL else match(rn, dn)
  if (is.null(m) || anyNA(m) || anyDuplicated(m) ||
      !"stratum" %in% names(analytic_data) || !"stratum" %in% names(data) ||
      !identical(as.character(analytic_data$stratum), as.character(data$stratum[m]))) {
    return(NULL)
  }
  is_label <- function(x) is.factor(x) || is.character(x) || is.logical(x)
  shared <- setdiff(intersect(names(analytic_data), names(data)), "stratum")
  for (v in shared[!startsWith(shared, ".maihda_")]) {
    a <- analytic_data[[v]]
    b <- data[[v]]
    if (!is.null(dim(a)) || !is.null(dim(b))) next
    same <- if (is.numeric(a) && is.numeric(b)) {
      identical(as.numeric(a), as.numeric(b[m]))
    } else if (is_label(a) && is_label(b)) {
      identical(as.character(a), as.character(b[m]))
    } else {
      TRUE
    }
    if (!same) return(NULL)
  }
  sw <- analytic_data[[.maihda_brms_weights_col]]
  if (!is.null(w) && is.numeric(sw) && is.null(dim(sw))) {
    ratio <- as.numeric(sw) / w[m]
    if (!all(is.finite(ratio)) ||
        diff(range(ratio)) > sqrt(.Machine$double.eps) * max(abs(ratio))) {
      return(NULL)
    }
  }
  out <- logical(n_total)
  out[m] <- TRUE
  out
}

# The outcome expression of a resolved MAIHDA formula. brms addition terms
# (y | weights(w), y | trials(n)) wrap the response in `|` calls; the outcome is
# the leftmost leaf.
maihda_describe_response_expr <- function(formula) {
  if (length(formula) != 3L) {
    stop("The formula must have an outcome on its left-hand side.", call. = FALSE)
  }
  resp <- formula[[2]]
  while (is.call(resp) && identical(resp[[1]], as.name("|"))) {
    resp <- resp[[2]]
  }
  resp
}

# The position of each value of `x` among the labels `lv`, NA for a missing value. An
# explicit NA level of a factor has the label NA and is found like any other.
maihda_describe_level_index <- function(x, lv) {
  index <- match(as.character(x), lv)
  index[is.na(x)] <- NA_integer_
  index
}

# The outcome `y`, one value per row of the data, coded as the model codes it. `fitted`
# holds the outcome of the rows the model fits and gives the levels; every row gives
# them only when no fitted value can be read. A two-level outcome is 0/1, whatever its
# coding, with the second level as the event. Under brms::bernoulli() (`bernoulli`),
# brms's own rule adds two values that are not whole numbers, coded 0/1 in order, and a
# single value, coded 1 unless it is 0. An ordered outcome is scored 1..K over the
# categories of the fitted rows; an unordered factor is made ordered first, as the
# cumulative engines make it (maihda_ordinal_prepare_response()), which turns an
# explicit NA level into a missing value. Any other outcome stands as it is. Returns
# the `values`, the `levels` of a coded outcome, and `other`, TRUE for a value that is
# not one of them and so is NA in `values`. Only a row the model drops can hold one.
maihda_describe_code_outcome <- function(y, fitted, outcome_kind, bernoulli = FALSE) {
  if (outcome_kind == "ordinal" && is.factor(y) && !is.ordered(y)) {
    y <- factor(y, levels = levels(y))
    if (is.factor(fitted)) fitted <- factor(fitted, levels = levels(fitted))
  }
  if (length(fitted) == 0 || all(is.na(fitted))) fitted <- y
  observed <- fitted[!is.na(fitted)]
  lv <- NULL
  if (outcome_kind == "ordinal") {
    if (is.factor(observed) && length(observed) > 0) lv <- maihda_dim_levels(observed)
  } else if (outcome_kind == "binomial") {
    u <- unique(observed)
    if (maihda_is_binary_vector(observed)) {
      lv <- maihda_dim_levels(observed)
    } else if (bernoulli && is.numeric(u) && length(u) %in% 1:2) {
      lv <- if (length(u) == 2) sort(u) else c(0, if (u == 0) 1 else u)
    }
  }
  if (is.null(lv)) {
    return(list(values = y, levels = NULL, other = rep(FALSE, length(y))))
  }
  lv <- as.character(lv)
  index <- maihda_describe_level_index(y, lv)
  list(values = if (outcome_kind == "binomial") index - 1L else index,
       levels = lv, other = is.na(index) & !is.na(y))
}

# Assemble the maihda_describe object from resolved pieces. `data` is the full
# pre-model data (with the stratum column; NA stratum = outside every stratum),
# `analytic_data` the complete-case rows an engine fits (formula path: the
# keep-mask rows; model path: the stored analytic frame), and `analytic_rows` the
# formula path's keep mask over the rows of `data`.
maihda_describe_build <- function(formula, data, analytic_data, fam_obj,
                                  family_detected, strata_info, strata_vars,
                                  sep, autobin_info, context_vars,
                                  sampling_weights, flag_stratum_n,
                                  include_empty_strata, source, engine,
                                  longitudinal_info, response_recoding,
                                  digits, call, model_agg = NULL,
                                  analytic_rows = NULL, na_levels = NULL,
                                  constant_outcome = NULL) {
  if (is.null(sep)) sep <- " \u00d7 "
  n_total <- nrow(data)

  # --- Outcome values and missingness ----------------------------------------
  resp_expr <- maihda_describe_response_expr(formula)
  outcome_name <- paste(deparse(resp_expr), collapse = " ")
  outcome_vals <- tryCatch(
    eval(resp_expr, envir = data, enclos = environment(formula)),
    error = function(e) stop("maihda_describe(): could not evaluate the outcome '",
                             outcome_name, "' in the data: ",
                             conditionMessage(e), call. = FALSE))
  fam_name <- maihda_normalize_family_name(fam_obj$family)
  outcome_kind <- if (fam_name %in% c("binomial", "quasibinomial", "bernoulli")) {
    "binomial"
  } else if (identical(fam_name, "cumulative")) {
    "ordinal"
  } else if (fam_name %in% c("poisson", "negbinomial")) {
    "count"
  } else {
    "continuous"
  }
  # The outcome as the model takes it. Successes out of trials, a cbind() matrix or the
  # counts of `y | trials(n)`, are not coded.
  coded <- list(values = outcome_vals, levels = NULL, other = FALSE)
  if (is.null(dim(outcome_vals)) &&
      is.null(maihda_brms_addition_arg(formula, "trials"))) {
    fitted_vals <- if (is.null(analytic_rows)) {
      maihda_response_from_frame(analytic_data, formula)
    } else {
      outcome_vals[analytic_rows]
    }
    coded <- maihda_describe_code_outcome(outcome_vals, fitted_vals, outcome_kind,
                                          bernoulli = identical(fam_name, "bernoulli"))
    # On a formula, a row whose outcome the coding makes missing is one the model drops.
    if (!is.null(analytic_rows)) {
      lost <- analytic_rows & is.na(coded$values) & !is.na(outcome_vals)
      if (any(lost)) {
        analytic_data <- analytic_data[!lost[analytic_rows], , drop = FALSE]
        analytic_rows <- analytic_rows & !lost
      }
    }
    # On a formula: no engine fits a numeric outcome that the coding leaves with a value
    # outside 0 to 1, so there is no model whose sample could be described.
    if (!is.null(analytic_rows) && outcome_kind == "binomial" &&
        is.null(coded$levels) && is.numeric(fitted_vals)) {
      outside <- which(fitted_vals < 0 | fitted_vals > 1)
      if (length(outside) > 0) {
        stop("maihda_describe(): the outcome '", outcome_name, "' is not binary and ",
             "has values outside 0 to 1 (such as ", format(fitted_vals[outside[1]]),
             "), so no binomial model fits it.", call. = FALSE)
      }
    }
  }
  # An aggregated-binomial brms response keeps its denominator in a `trials()`
  # addition term (`y | trials(n)`), which the leftmost-leaf extraction above
  # strips off with the rest of the `|` expression. Recover the trial counts from
  # the same formula so the denominator is the trials, not 1 -- otherwise the
  # "proportion" is a mean success COUNT (26 events / 4 trials = 6.5 for a
  # four-row 26-of-62 sample) and $observations feeds the outcome histogram raw
  # counts. NULL for every other response, which then takes the branches below
  # unchanged.
  outcome_trials <- maihda_trials_from_formula(formula, data, n = n_total)
  # The other aggregated-binomial spelling, which the formula cannot show: a
  # proportion response with the trial counts passed as `weights =` (?glm). Only a
  # fitted model can reveal it (maihda_describe_model_agg(), which defers to the same
  # detector the AUC uses), and only when the formula carries no trials() term and the
  # response is not already a cbind() matrix -- both of those are exact and take
  # precedence. `outcome_for_extract` then holds SUCCESS COUNTS, which is what the
  # extractor's trials branch expects; the missingness and category-level reporting
  # below stay on the outcome itself.
  outcome_for_extract <- coded$values
  if (is.null(outcome_trials) && !is.null(model_agg) &&
      !is.matrix(outcome_vals) && !is.data.frame(outcome_vals) &&
      length(model_agg$trials) == n_total) {
    outcome_trials <- model_agg$trials
    outcome_for_extract <- model_agg$successes
  }
  if (is.matrix(outcome_vals) || is.data.frame(outcome_vals)) {
    if (nrow(outcome_vals) != n_total) {
      stop("The outcome '", outcome_name, "' does not have one row per data row.",
           call. = FALSE)
    }
    totals <- rowSums(as.matrix(outcome_vals))
    # The same per-row validity rule the plots apply to a matrix binomial
    # outcome: no finite trials (or zero trials) means no observed outcome.
    outcome_missing <- !is.finite(totals) | totals <= 0
  } else {
    if (length(outcome_vals) != n_total) {
      stop("The outcome '", outcome_name, "' does not have one value per data row.",
           call. = FALSE)
    }
    outcome_missing <- is.na(coded$values)
  }

  # --- The family-aware numerator/denominator ---------------------------------
  # brms spells Bernoulli "bernoulli"; hand the extractor the canonical binomial
  # family so factor/character/matrix outcomes take the binomial branches.
  fam_for_extract <- if (outcome_kind == "binomial") {
    list(family = "binomial", link = fam_obj$link)
  } else {
    fam_obj
  }
  # The trial counts are the binomial denominator and nothing else; a trials()
  # term under some other family is not a denominator, so it is dropped rather
  # than allowed to redefine the outcome (or its missingness) there.
  if (outcome_kind != "binomial") {
    outcome_trials <- NULL
    outcome_for_extract <- coded$values
  }
  # A row with no finite, positive trial count has no observed outcome -- the same
  # rule the matrix branch applies to a zero/NA row total.
  if (!is.null(outcome_trials)) {
    outcome_missing <- outcome_missing |
      !is.finite(outcome_trials) | outcome_trials <= 0
  }
  od <- tryCatch(
    maihda_observed_outcome_for_plot(outcome_for_extract, fam_for_extract,
                                     trials = outcome_trials),
    error = function(e) stop("maihda_describe(): cannot summarise the outcome '",
                             outcome_name, "' under family '", fam_name, "': ",
                             conditionMessage(e), call. = FALSE))
  num <- od$numerator
  den <- od$denominator
  complete <- maihda_observed_complete(num, den)
  # On the trials path the extractor can also reject a row the checks above
  # accepted -- successes outside [0, trials], which it warns about and drops.
  # Fold that back into the missingness accounting, or the report would not
  # reconcile: "23 events / 52 trials" over "4 non-missing" rows and 0 missing
  # outcomes, when only 3 rows contributed. Restricted to the trials path so no
  # other family's missingness rule moves (the matrix branch already derives
  # outcome_missing from the same row totals the extractor uses).
  if (!is.null(outcome_trials)) {
    outcome_missing <- outcome_missing | !complete
  }

  # Category levels (binomial / ordinal vector outcomes), under the labels of the
  # data, for $outcome_levels and the event-level report; the second binary level is
  # the modeled event, the same convention as the fitters' 0/1 recoding.
  lv_out <- coded$levels
  if (is.null(lv_out) && outcome_kind == "binomial" && is.null(dim(outcome_vals)) &&
      maihda_is_binary_vector(outcome_vals)) {
    # Two distinct success counts out of trials().
    lv_out <- as.character(maihda_binary_levels(outcome_vals))
  }
  event_level <- if (outcome_kind == "binomial" && length(lv_out) == 2) {
    lv_out[2]
  } else {
    NULL
  }
  outcome_levels <- NULL
  if (!is.null(lv_out)) {
    cnt <- tabulate(maihda_describe_level_index(outcome_vals, lv_out)[!outcome_missing],
                    length(lv_out))
    outcome_levels <- data.frame(
      level = lv_out,
      n = cnt,
      pct = if (sum(cnt) > 0) 100 * cnt / sum(cnt) else NA_real_,
      stringsAsFactors = FALSE
    )
  }
  outcome_summary_label <- switch(outcome_kind,
    binomial = "events/proportion (binomial)",
    ordinal = sprintf("category scores 1..%d (cumulative)",
                      if (!is.null(lv_out)) length(lv_out) else NA_integer_),
    count = sprintf("count mean/rate (%s)", fam_name),
    sprintf("mean/SD (%s)", fam_name))

  # --- Sampling weights --------------------------------------------------------
  w <- NULL
  if (!is.null(sampling_weights) && sampling_weights %in% names(data)) {
    # Missing/non-positive weights -> NA, the weighted engines' exclusion rule.
    w <- maihda_sampling_weight_mask(data[[sampling_weights]])
  }

  # --- Strata table ------------------------------------------------------------
  # make_strata() takes an explicit NA level of a dimension as a missing value.
  for (v in intersect(strata_vars, names(data))) {
    if (is.factor(data[[v]]) && anyNA(levels(data[[v]]))) data[[v]] <- factor(data[[v]])
  }
  grp <- as.character(data$stratum)
  valid <- !is.na(data$stratum)
  have_dims <- !is.null(strata_vars) && length(strata_vars) > 0 &&
    all(strata_vars %in% names(data)) && !is.null(strata_info)

  if (have_dims) {
    ids <- as.character(strata_info$stratum)
    labels <- as.character(strata_info$label)
    dim_cols <- lapply(strata_vars, function(v) as.character(strata_info[[v]]))
    names(dim_cols) <- strata_vars
  } else {
    # Hand-built stratum column with no recorded dimensions: describe the strata
    # by their IDs; the dimension tables and the expected-strata Cartesian are
    # not defined.
    ids <- as.character(sort(unique(data$stratum[valid])))
    labels <- ids
    dim_cols <- list()
  }
  n_obs_strata <- length(ids)

  count_by <- function(g) {
    tab <- table(g)
    out <- as.integer(tab[match(ids, names(tab))])
    out[is.na(out)] <- 0L
    out
  }
  st_n <- count_by(grp[valid])
  st_analytic <- count_by(as.character(analytic_data$stratum))
  miss_by <- tapply(outcome_missing[valid], grp[valid], sum)
  st_missing <- as.integer(miss_by[match(ids, names(miss_by))])
  st_missing[is.na(st_missing)] <- 0L

  # Family-aware per-stratum outcome summaries over the complete-outcome rows.
  rows_by <- split(which(valid), factor(grp[valid], levels = ids))
  summ <- maihda_describe_outcome_summaries(rows_by, num, den, complete,
                                            outcome_kind, lv_out, w)

  strata <- data.frame(
    stratum = if (have_dims) strata_info$stratum else ids,
    label = labels, stringsAsFactors = FALSE)
  for (v in names(dim_cols)) strata[[v]] <- dim_cols[[v]]
  strata$n <- st_n
  strata$n_analytic <- st_analytic
  strata$n_missing_outcome <- st_missing
  strata$pct_missing_outcome <- ifelse(st_n > 0, 100 * st_missing / st_n, NA_real_)
  if (!is.null(w)) {
    wn <- vapply(rows_by, function(r) sum(w[r], na.rm = TRUE), numeric(1))
    strata$n_weighted <- as.numeric(wn)
  }
  for (cl in names(summ)) strata[[cl]] <- summ[[cl]]
  strata$small <- strata$n > 0 & strata$n <= flag_stratum_n
  strata$empty <- strata$n == 0L

  # --- Overall outcome summary --------------------------------------------------
  all_rows <- seq_len(n_total)
  overall <- maihda_describe_outcome_summaries(list(all = all_rows), num, den,
                                               complete, outcome_kind, lv_out, w)
  outcome_overall <- data.frame(n_nonmissing = sum(!outcome_missing))
  for (cl in names(overall)) outcome_overall[[cl]] <- overall[[cl]]

  # --- Dimensions, expected strata, empty enumeration ---------------------------
  dimensions <- NULL
  n_expected <- NA_real_
  n_empty <- NA_real_
  binned_dims <- NULL
  if (have_dims) {
    # The strata-building columns: numeric dimensions that make_strata()
    # auto-binned are rebuilt from the stored breaks so the levels match the
    # strata exactly.
    binned_dims <- maihda_apply_autobin_info(
      data[, strata_vars, drop = FALSE], autobin_info)
    levels_by_var <- lapply(strata_vars, function(v)
      as.character(maihda_dim_levels(binned_dims[[v]])))
    names(levels_by_var) <- strata_vars
    # The per-level outcome columns: missingness over every row with the level, and
    # the family-aware summaries over its analytic rows, pooled over the other
    # dimensions row by row (never averaged over stratum means).
    in_analytic <- maihda_describe_analytic_rows(data, analytic_data, analytic_rows,
                                                 w = w)

    dim_rows <- lapply(strata_vars, function(v) {
      col <- binned_dims[[v]]
      lv <- levels_by_var[[v]]
      cnt <- table(factor(as.character(col), levels = lv))
      out <- data.frame(dimension = v, level = lv, n = as.integer(cnt),
                        pct = if (sum(cnt) > 0) 100 * as.integer(cnt) / sum(cnt)
                              else NA_real_,
                        stringsAsFactors = FALSE)
      if (!is.null(w)) {
        wsum <- tapply(w[!is.na(col)], factor(as.character(col[!is.na(col)]),
                                              levels = lv), sum, na.rm = TRUE)
        wsum <- as.numeric(wsum)
        wsum[is.na(wsum)] <- 0
        out$n_weighted <- wsum
        tot <- sum(wsum)
        out$pct_weighted <- if (tot > 0) 100 * wsum / tot else NA_real_
      }
      rows_lv <- split(seq_len(n_total), factor(as.character(col), levels = lv))
      analytic_lv <- lapply(rows_lv, function(r)
        if (is.null(in_analytic)) integer(0) else r[in_analytic[r]])
      out$n_analytic <- if (is.null(in_analytic)) {
        rep(NA_integer_, length(lv))
      } else {
        unname(lengths(analytic_lv))
      }
      out$n_missing_outcome <- unname(vapply(rows_lv, function(r)
        sum(outcome_missing[r]), integer(1)))
      out$pct_missing_outcome <- ifelse(out$n > 0, 100 * out$n_missing_outcome / out$n,
                                        NA_real_)
      summ_lv <- maihda_describe_outcome_summaries(analytic_lv, num, den, complete,
                                                   outcome_kind, lv_out, w)
      # Without an identified analytic sample the summaries are unknown, not empty
      # (0 events out of 0 trials).
      if (is.null(in_analytic)) {
        summ_lv <- lapply(summ_lv, function(s) s[rep(NA_integer_, length(s))])
      }
      for (cl in names(summ_lv)) out[[cl]] <- summ_lv[[cl]]
      out
    })
    dimensions <- do.call(rbind, dim_rows)
    rownames(dimensions) <- NULL

    n_expected <- prod(vapply(levels_by_var, length, numeric(1)))
    n_empty <- n_expected - n_obs_strata
    if (include_empty_strata && is.finite(n_expected) && n_empty > 0 &&
        n_expected <= .maihda_describe_max_enum) {
      grid <- expand.grid(levels_by_var, stringsAsFactors = FALSE,
                          KEEP.OUT.ATTRS = FALSE)
      # Anti-join against the observed strata with the same matcher the
      # prediction machinery uses, so "observed" means exactly make_strata()'s
      # combinations.
      matched <- maihda_match_strata_rows(grid, strata_info, strata_vars)
      empty_grid <- grid[is.na(matched), , drop = FALSE]
      if (nrow(empty_grid) > 0) {
        empty_rows <- strata[0, , drop = FALSE][seq_len(nrow(empty_grid)), , drop = FALSE]
        empty_rows$stratum <- NA
        empty_rows$label <- maihda_paste_label_rows(empty_grid, sep)
        for (v in strata_vars) empty_rows[[v]] <- as.character(empty_grid[[v]])
        empty_rows$n <- 0L
        empty_rows$n_analytic <- 0L
        empty_rows$n_missing_outcome <- 0L
        empty_rows$pct_missing_outcome <- NA_real_
        if (!is.null(w)) empty_rows$n_weighted <- 0
        empty_rows$small <- FALSE
        empty_rows$empty <- TRUE
        strata <- rbind(strata, empty_rows)
        rownames(strata) <- NULL
      }
    }
  }

  # --- Context units -------------------------------------------------------------
  context_df <- NULL
  if (!is.null(context_vars) && length(context_vars) > 0) {
    ctx_rows <- lapply(context_vars, function(cv) {
      col <- data[[cv]]
      lv <- as.character(maihda_dim_levels(col))
      count <- function(x) tabulate(maihda_describe_level_index(x, lv), length(lv))
      cnt <- count(col)
      data.frame(context = cv, level = lv, n = cnt,
                 n_analytic = count(analytic_data[[cv]]),
                 pct = if (sum(cnt) > 0) 100 * cnt / sum(cnt) else NA_real_,
                 stringsAsFactors = FALSE)
    })
    context_df <- do.call(rbind, ctx_rows)
    rownames(context_df) <- NULL
  }

  # --- Missingness by variable -----------------------------------------------------
  miss_rows <- list(data.frame(variable = outcome_name, role = "outcome",
                               n_missing = sum(outcome_missing),
                               stringsAsFactors = FALSE))
  if (have_dims) {
    miss_rows <- c(miss_rows, lapply(strata_vars, function(v) {
      data.frame(variable = v, role = "dimension",
                 n_missing = sum(is.na(data[[v]])), stringsAsFactors = FALSE)
    }))
  }
  if (!is.null(context_vars)) {
    miss_rows <- c(miss_rows, lapply(context_vars, function(cv) {
      data.frame(variable = cv, role = "context",
                 n_missing = sum(is.na(data[[cv]])), stringsAsFactors = FALSE)
    }))
  }
  if (!is.null(w)) {
    miss_rows <- c(miss_rows, list(data.frame(
      variable = sampling_weights, role = "sampling_weights",
      n_missing = sum(is.na(w)), stringsAsFactors = FALSE)))
  }
  missingness <- do.call(rbind, miss_rows)
  missingness$pct_missing <- if (n_total > 0) {
    100 * missingness$n_missing / n_total
  } else {
    NA_real_
  }
  rownames(missingness) <- NULL

  # --- Overview ------------------------------------------------------------------
  n_analytic <- nrow(analytic_data)
  overview <- data.frame(
    n_total = n_total,
    n_missing_outcome = sum(outcome_missing),
    pct_missing_outcome = if (n_total > 0) 100 * sum(outcome_missing) / n_total
                          else NA_real_,
    n_rows_missing_dimensions = sum(!valid),
    n_analytic = n_analytic,
    n_strata_observed = n_obs_strata,
    n_strata_expected = n_expected,
    n_empty_strata = n_empty
  )
  if (!is.null(w)) {
    overview$n_invalid_weights <- sum(is.na(w))
    overview$sum_weights <- sum(w, na.rm = TRUE)
  }
  longitudinal_meta <- NULL
  if (!is.null(longitudinal_info) && !is.null(longitudinal_info$id) &&
      longitudinal_info$id %in% names(analytic_data)) {
    occ <- table(as.character(analytic_data[[longitudinal_info$id]]))
    longitudinal_meta <- list(id = longitudinal_info$id,
                              time = longitudinal_info$time,
                              n_individuals = length(occ),
                              median_occasions = stats::median(as.integer(occ)))
    overview$n_individuals <- longitudinal_meta$n_individuals
    overview$median_occasions_per_individual <- longitudinal_meta$median_occasions
  }

  # --- Data-quality flags -----------------------------------------------------------
  warnings_df <- maihda_describe_warnings(
    data = data, strata = strata, strata_vars = strata_vars,
    have_dims = have_dims, autobin_info = autobin_info,
    outcome_name = outcome_name, outcome_missing = outcome_missing,
    outcome_other = outcome_vals[coded$other],
    n_total = n_total, n_expected = n_expected, n_empty = n_empty,
    flag_stratum_n = flag_stratum_n, context_df = context_df,
    n_rows_missing_dimensions = sum(!valid), binned_dims = binned_dims,
    na_levels = na_levels, constant_outcome = constant_outcome)

  # Slim per-row frame (complete-outcome rows) so plot() needs no re-derivation.
  observations <- data.frame(stratum = grp[complete],
                             numerator = num[complete],
                             denominator = den[complete],
                             stringsAsFactors = FALSE)

  structure(
    list(
      overview = overview,
      dimensions = dimensions,
      strata = strata,
      outcome_overall = outcome_overall,
      outcome_levels = outcome_levels,
      context = context_df,
      missingness = missingness,
      warnings = warnings_df,
      observations = observations,
      outcome = outcome_name,
      family = fam_name,
      family_link = fam_obj$link,
      family_detected = family_detected,
      outcome_kind = outcome_kind,
      outcome_summary = outcome_summary_label,
      event_level = event_level,
      strata_vars = if (have_dims) strata_vars else NULL,
      sep = sep,
      context_vars = context_vars,
      sampling_weights = sampling_weights,
      flag_stratum_n = flag_stratum_n,
      include_empty_strata = include_empty_strata,
      source = source,
      engine = engine,
      longitudinal = longitudinal_meta,
      response_recoding = response_recoding,
      digits = digits,
      call = call
    ),
    class = "maihda_describe"
  )
}

# Family-aware outcome summaries for a list of row-index groups. Returns a named
# list of equal-length column vectors (one value per group, in the groups'
# order): numeric summaries for continuous/count outcomes, event counts and
# proportions for binomial ones, and category scores for ordinal ones -- plus
# the weighted mean/proportion when weights are supplied.
maihda_describe_outcome_summaries <- function(rows_by, num, den, complete,
                                              outcome_kind, lv_out, w = NULL) {
  cc_by <- lapply(rows_by, function(r) r[complete[r]])
  out <- list()
  if (outcome_kind == "binomial") {
    ev <- vapply(cc_by, function(r) sum(num[r]), numeric(1))
    tr <- vapply(cc_by, function(r) sum(den[r]), numeric(1))
    out$outcome_events <- ev
    out$outcome_trials <- tr
    out$outcome_proportion <- ifelse(tr > 0, ev / tr, NA_real_)
    if (!is.null(w)) {
      out$outcome_proportion_weighted <- vapply(cc_by, function(r) {
        r <- r[!is.na(w[r])]
        d <- sum(w[r] * den[r])
        if (d > 0) sum(w[r] * num[r]) / d else NA_real_
      }, numeric(1))
    }
  } else if (outcome_kind == "ordinal") {
    out$outcome_mean_score <- vapply(cc_by, function(r)
      if (length(r)) mean(num[r]) else NA_real_, numeric(1))
    med_idx <- vapply(cc_by, function(r)
      if (length(r)) as.integer(stats::quantile(num[r], 0.5, type = 1))
      else NA_integer_, integer(1))
    out$outcome_median_score <- as.numeric(med_idx)
    # The lower-median category label (quantile type 1 always returns an
    # observed score, so the label is a real category). An ordinal outcome
    # supplied as raw integer scores (possible on the brms cumulative path)
    # carries no level labels; the label column is then NA.
    out$outcome_median_category <- if (is.null(lv_out)) {
      rep(NA_character_, length(med_idx))
    } else {
      ifelse(!is.na(med_idx) & med_idx >= 1 & med_idx <= length(lv_out),
             lv_out[pmax(med_idx, 1L)], NA_character_)
    }
    if (!is.null(w)) {
      out$outcome_mean_score_weighted <- vapply(cc_by, function(r) {
        r <- r[!is.na(w[r])]
        d <- sum(w[r])
        if (d > 0) sum(w[r] * num[r]) / d else NA_real_
      }, numeric(1))
    }
  } else {
    # continuous and count outcomes share the numeric summary; for counts the
    # mean is the observed rate.
    out$outcome_mean <- vapply(cc_by, function(r)
      if (length(r)) mean(num[r]) else NA_real_, numeric(1))
    out$outcome_sd <- vapply(cc_by, function(r)
      if (length(r) > 1) stats::sd(num[r]) else NA_real_, numeric(1))
    out$outcome_median <- vapply(cc_by, function(r)
      if (length(r)) stats::median(num[r]) else NA_real_, numeric(1))
    out$outcome_min <- vapply(cc_by, function(r)
      if (length(r)) min(num[r]) else NA_real_, numeric(1))
    out$outcome_max <- vapply(cc_by, function(r)
      if (length(r)) max(num[r]) else NA_real_, numeric(1))
    if (!is.null(w)) {
      out$outcome_mean_weighted <- vapply(cc_by, function(r) {
        r <- r[!is.na(w[r])]
        d <- sum(w[r])
        if (d > 0) sum(w[r] * num[r]) / d else NA_real_
      }, numeric(1))
    }
  }
  lapply(out, unname)
}

# The data-quality flags of $warnings. Each check is a concrete,
# package-grounded rule (thresholds are the .maihda_describe_* constants at the
# top of this file); a clean sample returns a zero-row frame.
maihda_describe_warnings <- function(data, strata, strata_vars, have_dims,
                                     autobin_info, outcome_name,
                                     outcome_missing, outcome_other,
                                     n_total, n_expected,
                                     n_empty, flag_stratum_n, context_df,
                                     n_rows_missing_dimensions,
                                     binned_dims = NULL, na_levels = NULL,
                                     constant_outcome = NULL) {
  rows <- list()
  add <- function(check, message) {
    rows[[length(rows) + 1]] <<- data.frame(check = check, message = message,
                                            stringsAsFactors = FALSE)
  }

  # An outcome with one value on every row the model fits (the fitters' refusal).
  if (!is.null(constant_outcome)) {
    add("constant_outcome", constant_outcome)
  }

  # The columns whose explicit NA level counts as a missing value, with its rows.
  if (length(na_levels) > 0) {
    text <- maihda_na_levels_text(na_levels)
    add("explicit_na_level", paste0(toupper(substr(text, 1, 1)), substring(text, 2)))
  }

  if (have_dims) {
    # Auto-binned numeric dimensions: the strata are data-dependent.
    for (v in intersect(names(autobin_info), strata_vars)) {
      add("autobinned_dimension", sprintf(
        "Numeric dimension '%s' was auto-binned into 3 groups by make_strata(); the cut-points are data-dependent. Convert it to a factor (or bin it yourself) for explicit, reproducible strata.",
        v))
    }
    for (v in strata_vars) {
      col <- data[[v]]
      if (!is.numeric(col)) next
      k <- length(unique(col[!is.na(col)]))
      if (v %in% names(autobin_info) || k < 3) next
      # Raw numeric dimension: strata by distinct value, but an adjusted model
      # would take it as one linear fixed effect (see ?make_strata).
      add("linear_numeric_dimension", sprintf(
        "Numeric dimension '%s' has %d distinct values; distinct values define distinct strata, but in an adjusted model (maihda()) it would enter as a single linear fixed effect. Wrap it in factor() to treat it categorically.",
        v, k))
    }
    # ID-like dimension: far too many levels to be an intersectional dimension.
    for (v in strata_vars) {
      col <- data[[v]]
      nn <- sum(!is.na(col))
      k <- length(unique(col[!is.na(col)]))
      if (nn >= 20 && (k >= .maihda_describe_id_levels ||
                       k > .maihda_describe_id_ratio * nn)) {
        add("id_like_dimension", sprintf(
          "Dimension '%s' has %d levels (%.0f%% of its non-missing rows are unique); it looks like an identifier rather than an intersectional dimension.",
          v, k, 100 * k / nn))
      }
    }
  }

  if (is.finite(n_empty) && n_empty > 0) {
    add("empty_strata", sprintf(
      "%d of %s expected strata are empty (no observations): the strata space is sparse; small strata are shrunk toward the mean and their effects are imprecise with either engine.",
      as.integer(n_empty), format(n_expected, big.mark = ",", trim = TRUE)))
  }
  small <- strata[strata$small, , drop = FALSE]
  if (nrow(small) > 0) {
    small <- small[order(small$n), , drop = FALSE]
    shown <- utils::head(small, 3)
    add("small_strata", sprintf(
      "%d strata have n <= %g; smallest: %s. Partial pooling shrinks small-stratum estimates toward the mean; expect wide intervals for these cells.",
      nrow(small), flag_stratum_n,
      paste(sprintf("'%s' (n=%d)", shown$label, shown$n), collapse = ", ")))
  }

  if (n_rows_missing_dimensions > 0) {
    pct_outside <- 100 * n_rows_missing_dimensions / n_total
    if (!have_dims) {
      # A hand-built stratum column: no dimension is recorded to look for a cause in.
      add("missing_dimensions", sprintf(
        "%d rows (%.1f%%) have no value in the stratum column and fall outside every stratum. They are excluded from the model's analytic sample.",
        n_rows_missing_dimensions, pct_outside))
    } else {
      # The rows outside every stratum, each counted under one cause: a missing
      # dimension, whatever its other values; else a value outside the stored
      # cut-points of an auto-binned dimension, which span the rows the model fits;
      # else none that the dimensions show, as for a combination make_strata()
      # dropped below its min_n (the data does not record min_n).
      outside <- is.na(data$stratum)
      miss_row <- outside &
        !stats::complete.cases(data[, strata_vars, drop = FALSE])
      cnts <- vapply(strata_vars, function(v) sum(miss_row & is.na(data[[v]])),
                     integer(1))
      cnts <- cnts[cnts > 0]
      per_dim <- paste(sprintf("%s %d", names(cnts), cnts), collapse = ", ")
      out_row <- rep(FALSE, nrow(data))
      out_txt <- character(0)
      for (v in intersect(intersect(names(autobin_info), strata_vars),
                          names(binned_dims))) {
        out_v <- outside & !miss_row & is.na(binned_dims[[v]])
        if (any(out_v)) {
          lim <- range(autobin_info[[v]]$breaks, na.rm = TRUE)
          out_txt <- c(out_txt, sprintf("%s %d, outside [%s, %s]", v, sum(out_v),
                                        signif(lim[1], 6), signif(lim[2], 6)))
          out_row <- out_row | out_v
        }
      }
      n_miss <- sum(miss_row)
      n_out <- sum(out_row)
      n_other <- n_rows_missing_dimensions - n_miss - n_out
      if (n_miss == n_rows_missing_dimensions) {
        add("missing_dimensions", sprintf(
          "%d rows (%.1f%%) have a missing stratum dimension and fall outside every stratum (per dimension: %s). They are excluded from the model's analytic sample.",
          n_rows_missing_dimensions, pct_outside, per_dim))
      } else {
        parts <- character(0)
        if (n_miss > 0) {
          parts <- c(parts, sprintf("%d have a missing stratum dimension (%s)",
                                    n_miss, per_dim))
        }
        if (n_out > 0) {
          parts <- c(parts, sprintf(
            "%d have a value outside the cut-points of an auto-binned dimension, which span the rows the model fits (%s)",
            n_out, paste(out_txt, collapse = "; ")))
        }
        if (n_other > 0) {
          parts <- c(parts, sprintf(
            "%d have every stratum dimension observed but no stratum, as when make_strata() drops a combination with fewer rows than min_n",
            n_other))
        }
        add("missing_dimensions", sprintf(
          "%d rows (%.1f%%) fall outside every stratum: %s. They are excluded from the model's analytic sample.",
          n_rows_missing_dimensions, pct_outside, paste(parts, collapse = "; ")))
      }
    }
  }

  # An observed value in a missing outcome's place: say so, and which.
  k <- length(outcome_other)
  if (k > 0) {
    shown <- unique(as.character(sort(outcome_other)))
    if (length(shown) > 3) shown <- c(shown[1:3], "...")
    add("outcome_other_values", sprintf(
      "%d %s a value of '%s' that is not one of the levels the model fits (%s); %s.",
      k, if (k == 1) "row has" else "rows have", outcome_name,
      paste(shown, collapse = ", "),
      if (k == 1) "it counts as a missing outcome" else "they count as missing outcomes"))
  }
  overall_pct <- if (n_total > 0) 100 * sum(outcome_missing) / n_total else 0
  if (overall_pct > .maihda_describe_high_missing) {
    add("outcome_missingness", sprintf(
      "The outcome '%s' is missing for %d rows (%.1f%%).",
      outcome_name, sum(outcome_missing), overall_pct))
  }
  # Missingness concentrated in particular strata: at least twice the overall
  # rate (with an absolute floor), in cells large enough to mean something.
  conc <- strata[!strata$empty & strata$n >= 10 & strata$n_missing_outcome >= 5 &
                   !is.na(strata$pct_missing_outcome) &
                   strata$pct_missing_outcome >= pmax(2 * overall_pct,
                                                      .maihda_describe_conc_floor), ,
                 drop = FALSE]
  if (nrow(conc) > 0) {
    conc <- conc[order(-conc$pct_missing_outcome), , drop = FALSE]
    shown <- utils::head(conc, 3)
    add("outcome_missingness_concentrated", sprintf(
      "Outcome missingness is concentrated in particular strata (overall %.1f%%): %s.",
      overall_pct,
      paste(sprintf("'%s' %.1f%% (n=%d)", shown$label,
                    shown$pct_missing_outcome, shown$n), collapse = ", ")))
  }

  if (!is.null(context_df)) {
    for (cv in unique(context_df$context)) {
      units <- context_df[context_df$context == cv, , drop = FALSE]
      k <- nrow(units)
      if (k < .maihda_describe_context_levels) {
        add("context_few_levels", sprintf(
          "Context '%s' has %d levels; with fewer than ~%d levels the context variance is imprecise: lme4 may estimate it at zero (a singular fit), and a brms fit's posterior depends on the prior on its standard deviation.",
          cv, k, .maihda_describe_context_levels))
      }
      n_small <- sum(units$n < .maihda_describe_small_unit)
      if (n_small > 0) {
        add("context_small_units", sprintf(
          "%d of %d '%s' context units have fewer than %d observations (median %s obs/unit).",
          n_small, k, cv, .maihda_describe_small_unit,
          format(stats::median(units$n))))
      }
    }
  }

  if (length(rows) == 0) {
    return(data.frame(check = character(), message = character(),
                      stringsAsFactors = FALSE))
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

#' Print a MAIHDA sample description
#'
#' @param x A \code{maihda_describe} object from \code{\link{maihda_describe}}.
#' @param digits Decimal places (defaults to the value stored on \code{x}).
#' @param ... Additional arguments (not used).
#' @return Invisibly, \code{x}.
#' @export
print.maihda_describe <- function(x, digits = x$digits, ...) {
  pal <- maihda_palette()
  fnum <- function(v, d = digits) formatC(v, format = "f", digits = d)
  fpct <- function(v) sprintf("%.1f%%", v)
  fint <- function(v) format(v, big.mark = ",", trim = TRUE)

  cat(pal$bold("MAIHDA Sample Description"), "\n", sep = "")
  cat("=========================\n\n")

  cat(sprintf("Outcome: %s | Family: %s%s | Summary: %s\n",
              x$outcome, x$family,
              if (isTRUE(x$family_detected)) " (auto-detected)" else "",
              x$outcome_summary))
  if (!is.null(x$strata_vars)) {
    cat("Dimensions: ", paste(x$strata_vars, collapse = ", "), "\n", sep = "")
  } else {
    cat("Dimensions: (not recorded; strata described by their IDs)\n")
  }
  if (!is.null(x$context_vars)) {
    cat("Context: ", paste(x$context_vars, collapse = ", "), "\n", sep = "")
  }
  if (!identical(x$source, "formula")) {
    cat(sprintf("Described from a fitted %s (engine %s): counts refer to the data supplied to that fit.\n",
                x$source, if (!is.null(x$engine)) x$engine else "?"))
  }
  if (!is.null(x$response_recoding)) {
    rr <- x$response_recoding
    cat(sprintf("Binary outcome recoded at fit time: '%s' = 0 (reference), '%s' = 1 (event).\n",
                rr$level[rr$value == 0][1], rr$level[rr$value == 1][1]))
  }
  if (!is.null(x$longitudinal)) {
    cat(sprintf("Longitudinal fit: rows are measurement occasions; %s individuals, median %s occasions each.\n",
                fint(x$longitudinal$n_individuals),
                format(x$longitudinal$median_occasions)))
  }

  ov <- x$overview
  cat("\n", pal$bold("Sample:"), "\n", sep = "")
  cat(sprintf("  Rows (total):                    %s\n", fint(ov$n_total)))
  cat(sprintf("  Missing outcome:                 %s (%s)\n",
              fint(ov$n_missing_outcome), fpct(ov$pct_missing_outcome)))
  cat(sprintf("  Outside every stratum:           %s\n",
              fint(ov$n_rows_missing_dimensions)))
  cat(sprintf("  Analytic sample (complete case): %s\n", fint(ov$n_analytic)))
  if (!is.null(x$sampling_weights)) {
    cat(sprintf("  Sampling weights: '%s' (sum %s; %s rows with missing/non-positive weights excluded).\n",
                x$sampling_weights, format(ov$sum_weights, big.mark = ","),
                fint(ov$n_invalid_weights)))
    cat("  Weighted summaries are population-weighted point estimates; no design-based variances.\n")
  }

  oo <- x$outcome_overall
  cat("\n", pal$bold("Observed outcome"),
      sprintf(" (%s non-missing): ", fint(oo$n_nonmissing)), sep = "")
  if (x$outcome_kind == "binomial") {
    cat(sprintf("%s events / %s trials (%s%s)\n",
                fint(oo$outcome_events), fint(oo$outcome_trials),
                fpct(100 * oo$outcome_proportion),
                if (!is.null(x$event_level)) paste0(" '", x$event_level, "'")
                else ""))
  } else if (x$outcome_kind == "ordinal") {
    lv_txt <- if (!is.null(x$outcome_levels)) {
      paste(sprintf("%s %s", x$outcome_levels$level,
                    fpct(x$outcome_levels$pct)), collapse = ", ")
    } else {
      ""
    }
    cat(sprintf("mean score %s (%s)\n", fnum(oo$outcome_mean_score), lv_txt))
  } else {
    cat(sprintf("mean %s (SD %s), median %s, range %s to %s\n",
                fnum(oo$outcome_mean), fnum(oo$outcome_sd),
                fnum(oo$outcome_median), fnum(oo$outcome_min),
                fnum(oo$outcome_max)))
  }

  st <- x$strata
  obs <- st[!st$empty, , drop = FALSE]
  cat("\n", pal$bold("Strata"), sep = "")
  if (is.finite(ov$n_strata_expected)) {
    cat(sprintf(" (%s observed / %s expected, %s empty):\n",
                fint(ov$n_strata_observed), fint(ov$n_strata_expected),
                fint(ov$n_empty_strata)))
  } else {
    cat(sprintf(" (%s observed):\n", fint(ov$n_strata_observed)))
  }
  if (nrow(obs) > 0) {
    cat(sprintf("  Cell sizes: min %s, median %s, max %s; %s strata at/below n = %g%s\n",
                fint(min(obs$n)), format(stats::median(obs$n)), fint(max(obs$n)),
                fint(sum(obs$small)), x$flag_stratum_n,
                if (any(obs$small)) " (flagged)" else ""))
    smallest <- utils::head(obs[order(obs$n), , drop = FALSE], 5)
    if (any(obs$small)) {
      cat("  Smallest strata:\n")
      for (i in seq_len(nrow(smallest))) {
        cat(sprintf("    %-40s n = %s\n", smallest$label[i], fint(smallest$n[i])))
      }
    }
    cat("  (full table in $strata)\n")
  }

  if (!is.null(x$dimensions)) {
    cat("\n", pal$bold("Dimensions:"), "\n", sep = "")
    for (v in unique(x$dimensions$dimension)) {
      d <- x$dimensions[x$dimensions$dimension == v, , drop = FALSE]
      if (nrow(d) > 8) {
        shown <- utils::head(d, 6)
        lv_txt <- paste0(paste(sprintf("%s %s (%s)", shown$level,
                                       fint(shown$n), fpct(shown$pct)),
                               collapse = ", "),
                         sprintf(", ... (%d levels)", nrow(d)))
      } else {
        lv_txt <- paste(sprintf("%s %s (%s)", d$level, fint(d$n), fpct(d$pct)),
                        collapse = ", ")
      }
      cat(strwrap(sprintf("%s: %s", v, lv_txt), width = 78, indent = 2,
                  exdent = 4), sep = "\n")
    }
  }

  if (!is.null(x$context)) {
    cat("\n", pal$bold("Context:"), "\n", sep = "")
    for (cv in unique(x$context$context)) {
      u <- x$context[x$context$context == cv, , drop = FALSE]
      cat(sprintf("  %s: %s units; obs/unit min %s, median %s, max %s (per-unit table in $context)\n",
                  cv, fint(nrow(u)), fint(min(u$n)), format(stats::median(u$n)),
                  fint(max(u$n))))
    }
  }

  if (nrow(x$warnings) > 0) {
    cat("\n", pal$bold("Warnings:"), "\n", sep = "")
    for (i in seq_len(nrow(x$warnings))) {
      msg <- strwrap(x$warnings$message[i], width = 76, exdent = 4)
      cat(pal$warn(paste0("  ! ", msg[1])), "\n", sep = "")
      if (length(msg) > 1) {
        for (m in msg[-1]) cat(pal$warn(m), "\n", sep = "")
      }
    }
  } else {
    cat("\n", pal$muted("No data-quality warnings."), "\n", sep = "")
  }
  invisible(x)
}

#' Plot a MAIHDA sample description
#'
#' Descriptive plots for a \code{\link{maihda_describe}} object: the
#' stratum-size distribution (the sparsity of the strata space), the
#' family-aware outcome distribution, and per-variable missingness.
#'
#' @param x A \code{maihda_describe} object.
#' @param type One of \code{"stratum_size"} (default; histogram of stratum
#'   sizes with the small-stratum threshold marked, empty strata included as
#'   zeros when they were enumerated), \code{"outcome"} (histogram of a
#'   continuous/count outcome, or category bars for a binomial/ordinal one), or
#'   \code{"missingness"} (percent missing per variable).
#' @param ... Additional arguments (not used).
#' @return A \pkg{ggplot2} object, extendable with the usual \code{+} grammar.
#' @examples
#' desc <- maihda_describe(BMI ~ Age + (1 | Gender:Race:Education),
#'                         data = maihda_health_data)
#' plot(desc, type = "stratum_size")
#' plot(desc, type = "outcome")
#' plot(desc, type = "missingness")
#' @export
plot.maihda_describe <- function(x, type = c("stratum_size", "outcome",
                                             "missingness"), ...) {
  type <- match.arg(type)
  switch(type,
         stratum_size = maihda_describe_plot_sizes(x),
         outcome = maihda_describe_plot_outcome(x),
         missingness = maihda_describe_plot_missingness(x))
}

maihda_describe_plot_sizes <- function(x) {
  st <- x$strata
  ov <- x$overview
  subtitle <- if (is.finite(ov$n_strata_expected)) {
    sprintf("%d observed of %s expected strata; %s empty; %d at/below n = %g",
            ov$n_strata_observed, format(ov$n_strata_expected, trim = TRUE),
            format(ov$n_empty_strata, trim = TRUE),
            sum(st$small), x$flag_stratum_n)
  } else {
    sprintf("%d observed strata; %d at/below n = %g",
            ov$n_strata_observed, sum(st$small), x$flag_stratum_n)
  }
  ggplot2::ggplot(st, ggplot2::aes(x = .data$n)) +
    ggplot2::geom_histogram(bins = min(30L, max(5L, length(unique(st$n)))),
                            fill = "#0072B2", colour = "white") +
    ggplot2::geom_vline(xintercept = x$flag_stratum_n, colour = "#D55E00",
                        linetype = "dashed") +
    ggplot2::labs(title = "Stratum sizes", subtitle = subtitle,
                  x = "Individuals per stratum", y = "Strata") +
    theme_maihda()
}

maihda_describe_plot_outcome <- function(x) {
  if (!is.null(x$outcome_levels)) {
    d <- x$outcome_levels
    d$level <- factor(d$level, levels = d$level)
    return(
      ggplot2::ggplot(d, ggplot2::aes(x = .data$level, y = .data$pct)) +
        ggplot2::geom_col(fill = "#0072B2") +
        ggplot2::labs(title = sprintf("Observed outcome: %s", x$outcome),
                      subtitle = sprintf("Family: %s", x$family),
                      x = x$outcome, y = "% of non-missing") +
        theme_maihda()
    )
  }
  obs <- x$observations
  vals <- data.frame(value = obs$numerator / obs$denominator)
  ggplot2::ggplot(vals, ggplot2::aes(x = .data$value)) +
    ggplot2::geom_histogram(bins = 30, fill = "#0072B2", colour = "white") +
    ggplot2::labs(title = sprintf("Observed outcome: %s", x$outcome),
                  subtitle = sprintf("Family: %s", x$family),
                  x = x$outcome, y = "Observations") +
    theme_maihda()
}

maihda_describe_plot_missingness <- function(x) {
  m <- x$missingness
  m$variable <- stats::reorder(m$variable, m$pct_missing)
  all_zero <- all(m$n_missing == 0)
  ggplot2::ggplot(m, ggplot2::aes(x = .data$pct_missing, y = .data$variable)) +
    ggplot2::geom_col(fill = "#0072B2") +
    # Anchor the axis at 0 (and give it some span) so a fully complete sample
    # shows flat zero bars instead of an empty panel around 0.
    ggplot2::expand_limits(x = c(0, 1)) +
    ggplot2::labs(title = "Missingness by variable",
                  subtitle = if (all_zero) {
                    "No missing values"
                  } else {
                    sprintf("Of %s rows",
                            format(x$overview$n_total, big.mark = ","))
                  },
                  x = "% of rows missing", y = NULL) +
    theme_maihda()
}
