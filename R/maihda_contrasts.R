# Linear combinations of predicted stratum means, with the joint uncertainty of the
# predictions. maihda_table() ranks the strata by their predicted means and gives each
# its own interval; a difference between strata, a difference-in-differences or an
# average also needs the covariance the predictions share through the fixed effects
# (and through the dimension effects of a crossed-dimensions fit). The combinations here
# take the same predictions as maihda_table() and the joint covariance of the fixed and
# random effects its intervals come from (maihda_lme4_combination_var()).

#' Contrasts of predicted stratum means
#'
#' @description
#' Estimates differences, differences-in-differences and other linear combinations of
#' the predicted stratum means that \code{\link{maihda_table}()} ranks, with standard
#' errors and intervals from the joint uncertainty of all the predictions. The
#' covariance the strata share through the fixed effects is counted, so each
#' combination gets its own interval rather than one assembled from the strata's
#' separate intervals.
#'
#' @details
#' \strong{What is combined.} The predicted mean of a stratum is the value
#' \code{maihda_table()} reports in \code{$strata$predicted}: the mean over the
#' stratum's rows of the fixed part of the model plus the stratum's random effect (plus
#' the dimension random effects on a crossed-dimensions fit), weighted by the prior
#' weights when the fit has them. Context random effects are left out. For a contrast
#' with weights \eqn{k} and predicted means \eqn{m} the estimate is
#' \eqn{k^\top m}{k'm}, so a single stratum with weight 1 returns its table value and
#' interval.
#'
#' \strong{Uncertainty.} The standard error is
#' \eqn{\sqrt{k^\top D C D^\top k}}{sqrt(k' D C D' k)}, where \eqn{D} maps the fixed
#' and random effects to the predicted means and \eqn{C} is their joint covariance from
#' Henderson's mixed-model equations, so the interval covers the realised stratum
#' effects as well as the fixed effects. The variance parameters are taken as known (a
#' plug-in): the intervals make no allowance for the uncertainty of the variance
#' estimates (Kackar and Harville 1984), and with few strata, or a stratum variance
#' estimated near zero, they run short of their nominal level. They are pointwise
#' Wald intervals, one per contrast, with no adjustment for multiplicity; the
#' contrasts' joint covariance matrix is returned in \code{attr(, "vcov")} for
#' simultaneous inference.
#'
#' \strong{Weights.} Each contrast is a numeric vector named by stratum ID, the
#' \code{stratum} column of \code{maihda_table(fit)$strata}; strata it does not name
#' get weight 0. The IDs are assigned when the strata are built, so take them from the
#' fit at hand: a fit to other data can number the same strata differently. Any finite
#' weights are allowed: \code{c("3" = -1, "48" = 1)} is
#' stratum 48 minus stratum 3, \code{c("3" = 1, "48" = -1, "6" = -1, "2" = 1)} a
#' difference-in-differences, \code{c("48" = 1)} the predicted mean of stratum 48 and
#' \code{c("3" = 0.5, "48" = 0.5)} the average of two strata. The intercept cancels
#' only when the weights sum to zero. In a difference-in-differences across a 2 x 2
#' of two dimensions, the main effects of those dimensions cancel as well, leaving the
#' stratum effects and the covariates whose means differ between the four strata.
#'
#' \strong{Boundary fits.} When a random-effect variance the predictions use (the
#' stratum variance, or a dimension variance on a crossed-dimensions fit) is estimated
#' at zero, the intervals take those effects as exactly zero, with no uncertainty. With
#' the stratum variance at zero, a contrast in which the fixed effects cancel, such as
#' a difference-in-differences on an adjusted model, has a standard error at or near
#' zero. Such fits are flagged in \code{boundary} and warned about.
#'
#' \strong{Supported fits.} Gaussian models fitted with lme4: the null and adjusted
#' models of a two-model \code{\link{maihda}()} analysis, with or without
#' \code{context}, crossed-dimensions analyses, and single
#' \code{\link{fit_maihda}()} models. Other engines and families, and growth
#' (longitudinal) models, are refused with an error.
#'
#' @param fit A \code{maihda_analysis} from \code{\link{maihda}} or a
#'   \code{maihda_model} from \code{\link{fit_maihda}}, fitted with
#'   \code{engine = "lme4"} and \code{family = "gaussian"}.
#' @param contrasts A named list of contrasts, each a numeric vector of weights named
#'   by stratum ID (see Details). A single named numeric vector is taken as one
#'   contrast. Unnamed contrasts are named \code{contrast_1}, \code{contrast_2}, and so
#'   on.
#' @param which For a two-model analysis, the model whose predicted means are
#'   combined: \code{"adjusted"} (default) or \code{"null"}. Ignored for a
#'   crossed-dimensions analysis or a single model.
#' @param conf_level Confidence level of the intervals. Default 0.95.
#'
#' @return A data frame of class \code{maihda_contrasts} with one row per contrast:
#'   \item{contrast}{the contrast's name}
#'   \item{estimate}{the linear combination of the predicted stratum means}
#'   \item{std_error}{its standard error}
#'   \item{lower, upper}{the interval bounds}
#'   \item{conf_level}{the confidence level}
#'   \item{model}{the model whose predictions were combined: \code{"adjusted"},
#'     \code{"null"}, \code{"crossed-dimensions"} or \code{"model"} (a single
#'     \code{fit_maihda()} model)}
#'   \item{method}{\code{"joint Wald"}: a Wald interval from the joint covariance of
#'     the fixed and random effects, with the variance parameters taken as known}
#'   \item{interval}{\code{"pointwise"}: each interval holds for its own contrast}
#'   \item{boundary}{\code{TRUE} when a random-effect variance the predictions use is
#'     estimated at zero}
#'   The attribute \code{weights} holds the contrasts-by-strata weight matrix (columns
#'   named by stratum ID), \code{vcov} the contrasts' covariance matrix and
#'   \code{boundary_terms} the random-effect terms the predictions use whose variance
#'   is estimated at zero.
#'
#' @references
#' Henderson, C. R. (1975). Best linear unbiased estimation and prediction under a
#' selection model. \emph{Biometrics}, 31(2), 423-447. \doi{10.2307/2529430}
#'
#' Bates, D., Maechler, M., Bolker, B., & Walker, S. (2015). Fitting linear
#' mixed-effects models using lme4. \emph{Journal of Statistical Software}, 67(1),
#' 1-48. \doi{10.18637/jss.v067.i01}
#'
#' Kackar, R. N., & Harville, D. A. (1984). Approximations for standard errors of
#' estimators of fixed and random effects in mixed linear models. \emph{Journal of the
#' American Statistical Association}, 79(388), 853-862.
#' \doi{10.1080/01621459.1984.10477102}
#'
#' @seealso \code{\link{maihda_table}} for the predicted stratum means and their IDs,
#'   \code{\link{maihda}}.
#'
#' @examples
#' \donttest{
#' data(maihda_health_data)
#' a <- maihda(BMI ~ Age + (1 | Gender:Race:Education), data = maihda_health_data)
#'
#' # Stratum IDs of a 2 x 2 of Gender and Race among college graduates
#' si <- a$model_adjusted$strata_info
#' id <- function(gender, race) {
#'   as.character(si$stratum[si$Gender == gender & si$Race == race &
#'                             si$Education == "College Grad"])
#' }
#' A <- id("female", "White"); B <- id("female", "Black")
#' C <- id("male", "White");   D <- id("male", "Black")
#'
#' maihda_contrasts(a, list(
#'   black_vs_white_women = setNames(c(-1, 1), c(A, B)),
#'   gender_gap_difference = setNames(c(1, -1, -1, 1), c(A, B, C, D))
#' ))
#' }
#'
#' @export
maihda_contrasts <- function(fit, contrasts, which = c("adjusted", "null"),
                             conf_level = 0.95) {
  # Both choices together, in either order, leave the choice to this function, as
  # maihda_table() reads them.
  if (length(which) > 1L && setequal(which, c("adjusted", "null"))) {
    which <- "adjusted"
  }
  which <- match.arg(which)
  if (!is.numeric(conf_level) || length(conf_level) != 1L || !is.finite(conf_level) ||
      conf_level <= 0 || conf_level >= 1) {
    stop("'conf_level' must be a single number between 0 and 1.", call. = FALSE)
  }
  if (missing(contrasts)) {
    stop("'contrasts' is required: a named list of numeric vectors named by stratum ID, ",
         "such as list(difference = c(\"3\" = -1, \"48\" = 1)).", call. = FALSE)
  }
  target <- maihda_contrasts_target(fit, which)
  object <- target$object
  maihda_contrasts_check_fit(object)

  stratum_est <- if (!is.null(target$summary$stratum_estimates)) {
    target$summary$stratum_estimates
  } else {
    group <- if (!is.null(object$cc_info)) object$cc_info$interaction_group else "stratum"
    add_stratum_labels(maihda_stratum_ranef_lme4(object$model, group = group),
                       object$strata_info)
  }
  directions <- maihda_lme4_stratum_mean_directions(object, stratum_est)
  K <- maihda_contrast_matrix(contrasts, directions$strata)

  Kt <- t(K)
  Db <- directions$Db %*% Kt
  Dbeta <- directions$Dbeta %*% Kt
  v <- maihda_lme4_combination_var(object$model, Db, Dbeta)
  vc <- maihda_contrast_vcov(object$model, Db, Dbeta, v)
  dimnames(vc) <- list(rownames(K), rownames(K))
  est <- as.numeric(K %*% directions$mean)
  se <- sqrt(pmax(v, 0))
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  boundary_terms <- intersect(directions$terms, maihda_singular_terms_lme4(object$model))
  boundary <- length(boundary_terms) > 0L

  out <- data.frame(contrast = rownames(K), estimate = est, std_error = se,
                    lower = est - z * se, upper = est + z * se,
                    conf_level = conf_level, model = target$model,
                    method = "joint Wald", interval = "pointwise", boundary = boundary,
                    stringsAsFactors = FALSE, row.names = NULL)
  attr(out, "weights") <- K
  attr(out, "vcov") <- vc
  attr(out, "boundary_terms") <- boundary_terms
  attr(out, "boundary_note") <- if (boundary) {
    maihda_contrasts_boundary_text(boundary_terms, directions$group)
  }
  class(out) <- c("maihda_contrasts", "data.frame")
  if (boundary) {
    warning(attr(out, "boundary_note"), call. = FALSE)
  }
  out
}

# The model maihda_contrasts() combines the predictions of, as maihda_table() picks the
# model it ranks: the adjusted model of a two-model analysis unless which = "null", the
# single model of a crossed-dimensions analysis, or a bare fitted model. Returns the
# model, its stored summary (NULL for a bare model) and the label of the `model` column.
maihda_contrasts_target <- function(fit, which) {
  if (inherits(fit, "maihda_analysis")) {
    two_model <- identical(fit$mode, "two-model")
    if (identical(which, "adjusted") && !is.null(fit$model_adjusted)) {
      return(list(object = fit$model_adjusted, summary = fit$summary_adjusted,
                  model = "adjusted"))
    }
    label <- if (two_model) {
      "null"
    } else if (identical(fit$mode, "crossed-dimensions")) {
      "crossed-dimensions"
    } else {
      "model"
    }
    return(list(object = fit$model, summary = fit$summary, model = label))
  }
  if (inherits(fit, "maihda_model")) {
    return(list(object = fit, summary = NULL, model = "model"))
  }
  stop("'fit' must be a maihda_analysis (from maihda()) or a maihda_model ",
       "(from fit_maihda()).", call. = FALSE)
}

# The one gate of maihda_contrasts(): a Gaussian lme4 fit whose strata have a random
# intercept only, and not a growth model. Errors name what is supported.
maihda_contrasts_check_fit <- function(object) {
  what <- "maihda_contrasts() supports Gaussian models fitted with lme4"
  engine <- if (is.null(object$engine)) "unknown" else as.character(object$engine)[1]
  if (!identical(engine, "lme4")) {
    stop(sprintf("%s; this model was fitted with engine = \"%s\".", what, engine),
         call. = FALSE)
  }
  if (!is.null(object$longitudinal_info)) {
    stop(what, ", not growth (longitudinal) models, whose strata are trajectories; ",
         "use predict(type = \"strata\") or plot(type = \"trajectories\").", call. = FALSE)
  }
  model <- object$model
  if (!inherits(model, "lmerMod")) {
    fam <- tryCatch(maihda_family(model), error = function(e) NULL)
    desc <- if (is.null(fam)) {
      "this model is not a linear mixed model"
    } else {
      sprintf("this model has family \"%s\" with link \"%s\"", fam$family, fam$link)
    }
    stop(sprintf("%s; %s.", what, desc), call. = FALSE)
  }
  group <- if (!is.null(object$cc_info)) object$cc_info$interaction_group else "stratum"
  cnms <- lme4::getME(model, "cnms")
  term_group <- gsub("`", "", names(cnms), fixed = TRUE)
  hit <- which(term_group == group)
  if (length(hit) == 0L) {
    stop(sprintf("%s with a random intercept for the strata ('%s'); this model has none.",
                 what, group), call. = FALSE)
  }
  if (length(hit) > 1L || !identical(cnms[[hit]], "(Intercept)")) {
    stop(sprintf(paste0("%s whose strata ('%s') have a random intercept only; this ",
                        "model gives them further random-effect terms."), what, group),
         call. = FALSE)
  }
  invisible(TRUE)
}

# Predicted stratum means of an lme4 fit and their derivatives in the random and fixed
# effects. A stratum's mean is the prior-weighted mean over its rows of eta_i, the fixed
# part (with any offset) plus the stratum intercept effect, plus the dimension effects of
# a crossed-dimensions fit; for the Gaussian identity link that is the response-scale
# value maihda_table() ranks (maihda_stratum_predictions_lme4()). Column j of `Db` (the
# random effects, in lme4's order) and of `Dbeta` (the fixed effects) is the derivative
# of stratum j's mean, which keeps exactly the random effects the mean adds, as
# maihda_lme4_stratum_joint_interval() does for the bars. Returns the strata in the
# prediction table's order, their means (taken from that table), `Db`, `Dbeta` and the
# random-effect terms the means use.
maihda_lme4_stratum_mean_directions <- function(object, stratum_est) {
  model <- object$model
  pred <- maihda_stratum_predictions_lme4(object, list(stratum_estimates = stratum_est),
                                          scale = "response", joint = FALSE)
  key <- as.character(object$data$stratum)
  idx <- match(key, as.character(stratum_est$stratum))
  cc <- object$cc_info
  re_form <- if (is.null(cc)) {
    NA
  } else {
    maihda_re_form_for_groups(stats::formula(model), unname(cc$dim_groups))
  }
  eta <- as.numeric(maihda_fit_rows_predict(model, re.form = re_form, type = "link"))
  value <- eta + stratum_est$random_effect[idx]
  weight <- as.numeric(maihda_prediction_weights(object))
  X <- lme4::getME(model, "X")
  Z <- lme4::getME(model, "Z")
  if (nrow(X) != length(key) || length(value) != length(key) ||
      length(weight) != length(key)) {
    stop("Internal error: the fitted rows and the model data do not align.", call. = FALSE)
  }
  ok <- is.finite(value)
  sm <- maihda_stratum_mean_weights(key, weight, ok)
  group <- if (!is.null(cc)) cc$interaction_group else "stratum"
  dims <- if (!is.null(cc)) gsub("`", "", unname(cc$dim_groups), fixed = TRUE) else character()
  cnms <- lme4::getME(model, "cnms")
  Gp <- lme4::getME(model, "Gp")
  term_group <- gsub("`", "", names(cnms), fixed = TRUE)
  keep <- numeric(ncol(Z))
  for (t in seq_along(cnms)) {
    if (term_group[t] %in% c(dims, group)) {
      keep[seq.int(Gp[t] + 1L, Gp[t + 1L])] <- 1
    }
  }

  # The means the derivatives belong to must be the table's: the same rows, weights and
  # effects. A mismatch would mean the two definitions have drifted apart.
  centre <- as.numeric(Matrix::crossprod(sm$A, ifelse(ok, value, 0)))
  mean <- pred$predicted_row[match(sm$groups, as.character(pred$stratum))]
  if (length(mean) != length(centre) ||
      any(!is.finite(mean)) || any(abs(centre - mean) > 1e-8 * (1 + abs(mean)))) {
    stop("Internal error: the predicted stratum means could not be matched to their ",
         "derivatives.", call. = FALSE)
  }
  list(strata = sm$groups, mean = mean,
       Db = Matrix::Diagonal(x = keep) %*% Matrix::crossprod(Z, sm$A),
       Dbeta = as.matrix(Matrix::crossprod(X, sm$A)),
       terms = unique(term_group[term_group %in% c(dims, group)]), group = group)
}

# The contrasts-by-strata weight matrix from the `contrasts` argument: one row per
# contrast, one column per stratum ID in `ids`, weight 0 for a stratum a contrast does not
# name. A single named numeric vector is one contrast. Refuses an empty or malformed
# list, duplicated contrast names, weights that are not finite or not named by stratum
# ID, a stratum named twice, all-zero weights and IDs not in `ids`.
maihda_contrast_matrix <- function(contrasts, ids) {
  example <- "such as list(difference = c(\"3\" = -1, \"48\" = 1))"
  if (is.numeric(contrasts) && !is.null(names(contrasts))) {
    contrasts <- list(contrasts)
  }
  if (!is.list(contrasts) || is.data.frame(contrasts) || length(contrasts) == 0L) {
    stop("'contrasts' must be a non-empty list of numeric vectors named by stratum ID, ",
         example, ".", call. = FALSE)
  }
  nm <- names(contrasts)
  if (is.null(nm)) {
    nm <- rep("", length(contrasts))
  }
  blank <- is.na(nm) | !nzchar(nm)
  nm[blank] <- paste0("contrast_", seq_along(contrasts))[blank]
  if (anyDuplicated(nm)) {
    stop("Contrast names must be unique; repeated: ",
         paste0("'", unique(nm[duplicated(nm)]), "'", collapse = ", "), ".", call. = FALSE)
  }
  quote_ids <- function(x) {
    shown <- utils::head(x, 5L)
    paste0(paste0("\"", shown, "\"", collapse = ", "),
           if (length(x) > 5L) sprintf(" and %d more", length(x) - 5L) else "")
  }
  K <- matrix(0, length(contrasts), length(ids), dimnames = list(nm, ids))
  for (h in seq_along(contrasts)) {
    k <- contrasts[[h]]
    label <- sprintf("Contrast '%s'", nm[h])
    if (!is.numeric(k) || length(k) == 0L) {
      stop(label, " must be a non-empty numeric vector of weights named by stratum ID, ",
           example, ".", call. = FALSE)
    }
    s <- names(k)
    if (is.null(s) || anyNA(s) || any(!nzchar(s))) {
      stop(label, " must name every weight by a stratum ID, ", example, ".", call. = FALSE)
    }
    if (anyDuplicated(s)) {
      stop(label, " names stratum ", quote_ids(unique(s[duplicated(s)])),
           " more than once.", call. = FALSE)
    }
    if (any(!is.finite(k))) {
      stop(label, " has a weight that is not a finite number.", call. = FALSE)
    }
    if (all(k == 0)) {
      stop(label, " has no non-zero weight.", call. = FALSE)
    }
    unknown <- setdiff(s, ids)
    if (length(unknown) > 0L) {
      stop(label, " names stratum ID ", quote_ids(unknown), " not in the fitted model. ",
           "The IDs are the 'stratum' column of maihda_table(fit)$strata.", call. = FALSE)
    }
    K[h, s] <- as.numeric(k)
  }
  K
}

# Covariance matrix of the contrasts whose derivative columns are `Db` / `Dbeta` and
# whose variances are `v`, by polarisation: Cov(h, l) = (Var(h + l) - Var(h) - Var(l)) / 2,
# the pair sums' variances again from maihda_lme4_combination_var().
maihda_contrast_vcov <- function(model, Db, Dbeta, v) {
  h <- length(v)
  out <- diag(v, h)
  if (h > 1L) {
    pairs <- utils::combn(h, 2L)
    vs <- maihda_lme4_combination_var(
      model,
      Db[, pairs[1L, ], drop = FALSE] + Db[, pairs[2L, ], drop = FALSE],
      Dbeta[, pairs[1L, ], drop = FALSE] + Dbeta[, pairs[2L, ], drop = FALSE])
    cv <- (vs - v[pairs[1L, ]] - v[pairs[2L, ]]) / 2
    out[t(pairs)] <- cv
    out[t(pairs[2:1, , drop = FALSE])] <- cv
  }
  out
}

# The warning (and print note) for a boundary fit, naming the random-effect terms whose
# variance is estimated at zero. When the stratum term (`group`) is among them, a
# contrast in which the fixed effects cancel is left with no uncertainty, which the
# text says.
maihda_contrasts_boundary_text <- function(terms, group = "stratum") {
  out <- paste0("The random-effect variance of ", paste(terms, collapse = ", "),
                " is estimated at zero (a boundary fit). The intervals take those ",
                "effects as exactly zero, with no uncertainty.")
  if (group %in% terms) {
    out <- paste0(out, " A contrast in which the fixed effects cancel, such as a ",
                  "difference-in-differences on an adjusted model, has a standard ",
                  "error at or near zero.")
  }
  out
}

#' Print contrasts of predicted stratum means
#'
#' @param x A \code{maihda_contrasts} object from \code{\link{maihda_contrasts}}.
#' @param digits Number of decimal places. Default 3.
#' @param ... Not used.
#' @return Invisibly, \code{x}.
#' @export
print.maihda_contrasts <- function(x, digits = 3, ...) {
  pal <- maihda_palette()
  cat(pal$bold("Contrasts of predicted stratum means"), "\n", sep = "")
  model <- if (nrow(x) > 0L) x$model[1] else NA_character_
  label <- switch(if (is.na(model)) "" else model,
                  adjusted = "adjusted model", null = "null model",
                  `crossed-dimensions` = "crossed-dimensions model", "model")
  level <- if (nrow(x) > 0L) x$conf_level[1] else NA_real_
  cat(sprintf("Model: %s | Intervals: %s%% pointwise\n\n", label,
              format(100 * level)))
  # Rounding first, then adding zero, prints a value that rounds to zero as 0.000 and
  # not -0.000.
  fmt <- function(v) formatC(round(v, digits) + 0, format = "f", digits = digits)
  disp <- data.frame(Contrast = x$contrast, Estimate = fmt(x$estimate),
                     SE = fmt(x$std_error),
                     Interval = sprintf("[%s, %s]", fmt(x$lower), fmt(x$upper)),
                     check.names = FALSE, stringsAsFactors = FALSE)
  print(disp, row.names = FALSE)
  note <- paste0("Wald intervals from the joint covariance of the fixed and random ",
                 "effects, taking the variance estimates as known.")
  if (any(x$boundary)) {
    boundary_note <- attr(x, "boundary_note")
    note <- c(note, if (length(boundary_note) == 1L) {
      boundary_note
    } else {
      "A random-effect variance the predictions use is estimated at zero (a boundary fit)."
    })
  }
  cat("\n", paste(strwrap(paste(note, collapse = " "), width = 76), collapse = "\n"),
      "\n", sep = "")
  invisible(x)
}
