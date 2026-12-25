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
#' separate intervals. The intervals of two or more contrasts are simultaneous by
#' default: they are widened so that all of them hold at once with probability
#' \code{conf_level}.
#'
#' @details
#' \strong{What is combined.} The predicted mean of a stratum is the value
#' \code{maihda_table()} reports in \code{$strata$predicted}: the mean over the
#' stratum's rows of the fixed part of the model plus the stratum's random effect (plus
#' the dimension random effects on a crossed-dimensions fit), weighted by the prior
#' weights when the fit has them. Context random effects are left out. For a contrast
#' with weights \eqn{k} and predicted means \eqn{m} the estimate is
#' \eqn{k^\top m}{k'm}, so a single stratum with weight 1 returns its table value, and
#' its pointwise interval is the table's. All the strata come from one fit: to compare the
#' same strata between groups, such as two countries, make the group one of the stratum
#' dimensions.
#'
#' \strong{Uncertainty.} The standard error is
#' \eqn{\sqrt{k^\top D C D^\top k}}{sqrt(k' D C D' k)}, where \eqn{D} maps the fixed
#' and random effects to the predicted means and \eqn{C} is their joint covariance from
#' Henderson's mixed-model equations, so the interval covers the realised stratum
#' effects as well as the fixed effects. The variance parameters are taken as known (a
#' plug-in): the standard error makes no allowance for the uncertainty of the variance
#' estimates (Kackar and Harville 1984). Every interval is the estimate plus or minus a
#' multiplier times the standard error, and \code{interval} and \code{bootstrap} choose
#' the multiplier.
#'
#' \strong{Simultaneous or pointwise.} With separate 95\% intervals the chance that at
#' least one of them misses its true contrast grows with their number. Simultaneous
#' intervals (the default) share one larger multiplier, set so that all of them hold at
#' once with probability \code{conf_level}; the dependence between contrasts, such as a
#' reference stratum they share, is counted (Hothorn, Bretz and Westfall 2008). All the
#' contrasts of one call are adjusted together, and those of another call are a separate
#' set: put the comparisons a conclusion rests on in one call. \code{interval =
#' "pointwise"} gives each contrast the interval it would have alone. One contrast has the
#' same interval either way.
#'
#' \strong{Without the bootstrap} the multiplier comes from the contrasts' joint normal
#' distribution with the variance estimates taken as known, by numerical integration
#' accurate to about 0.01 at the 95\% level. The intervals fall short of their nominal level
#' when the stratum variance is poorly estimated: when the predicted means have low
#' reliability (few rows per stratum, or little variance between strata), or when there are
#' few strata. The reliability of a stratum's mean is
#' \eqn{\tau^2 / (\tau^2 + \sigma^2 / n)}{tau^2 / (tau^2 + sigma^2 / n)}, with
#' \eqn{\tau^2}{tau^2} the stratum variance (the interaction variance on a
#' crossed-dimensions fit), \eqn{\sigma^2}{sigma^2} the residual variance and \eqn{n} the
#' stratum's rows, or the sum of their prior weights. When its average over the strata in
#' a simultaneous set is below 0.5, a message says so and suggests
#' \code{bootstrap = TRUE}, unless the stratum variance is estimated at zero (see Boundary
#' fits).
#'
#' \strong{With \code{bootstrap = TRUE}} the multiplier also carries the uncertainty of the
#' variance estimates. Each of \code{n_boot} draws simulates new random effects and
#' responses from the fit, refits the model, and measures how far the refit's contrasts are
#' from the draw's true ones, in the refit's own standard errors (Chatterjee, Lahiri and Li
#' 2008); the multiplier is the critical value of the largest such distance in each draw,
#' or of each contrast's own when \code{interval = "pointwise"}. In a refit with the
#' stratum variance at or near zero, a contrast in which the fixed effects cancel has
#' almost no standard error, so a refit's standard error counts as at least half that of the
#' fit. The bootstrap intervals are approximate too: they rest on the fitted model and its
#' normal random effects and residuals, and they still fall short when the stratum variance
#' is estimated close to zero (a reliability below about 0.2). Set a seed with
#' \code{set.seed()} to reproduce them.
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
#' zero, with or without the bootstrap. Such fits are flagged in \code{boundary} and warned
#' about.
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
#' @param interval \code{"simultaneous"} (default): the intervals of all the contrasts
#'   hold together at \code{conf_level}. \code{"pointwise"}: each interval holds for its
#'   own contrast. A single contrast has the same interval either way.
#' @param bootstrap If \code{TRUE}, take the multiplier of the intervals from a parametric
#'   bootstrap that refits the model \code{n_boot} times, which allows for the
#'   uncertainty of the variance estimates (see Details). Default \code{FALSE}.
#' @param n_boot Number of bootstrap draws if \code{bootstrap = TRUE}. Default 1000. The
#'   refits can run in parallel; see \code{\link{maihda_parallel}}.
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
#'   \item{method}{\code{"joint Wald"}: an interval from the joint covariance of the
#'     fixed and random effects, with the variance parameters taken as known; or
#'     \code{"parametric bootstrap"}}
#'   \item{interval}{\code{"simultaneous"}: the intervals of all the rows hold together;
#'     or \code{"pointwise"}: each interval holds for its own contrast}
#'   \item{boundary}{\code{TRUE} when a random-effect variance the predictions use is
#'     estimated at zero}
#'   The attribute \code{weights} holds the contrasts-by-strata weight matrix (columns
#'   named by stratum ID), \code{vcov} the contrasts' covariance matrix,
#'   \code{multiplier} the number of standard errors on either side of each estimate,
#'   \code{reliability} the average reliability of the strata in the contrasts (see
#'   Details) and \code{boundary_terms} the random-effect terms the predictions use whose
#'   variance is estimated at zero. With \code{bootstrap = TRUE}, \code{n_boot} holds the
#'   number of draws, \code{n_boot_ok} those whose refit succeeded, \code{n_boot_singular}
#'   those among them with a random-effect variance of the predictions estimated at zero,
#'   \code{n_boot_nonconverged} those whose optimiser did not converge (they are kept) and
#'   \code{interval_reliable} whether at most half did not.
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
#' Hothorn, T., Bretz, F., & Westfall, P. (2008). Simultaneous inference in general
#' parametric models. \emph{Biometrical Journal}, 50(3), 346-363.
#' \doi{10.1002/bimj.200810425}
#'
#' Chatterjee, S., Lahiri, P., & Li, H. (2008). Parametric bootstrap approximation to the
#' distribution of EBLUP and related prediction intervals in linear mixed models.
#' \emph{The Annals of Statistics}, 36(3), 1221-1245. \doi{10.1214/07-AOS512}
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
#'
#' # Every other stratum of women against one reference, as one set
#' women <- setdiff(as.character(si$stratum[si$Gender == "female"]), A)
#' vs_reference <- setNames(lapply(women, function(k) setNames(c(1, -1), c(k, A))),
#'                          si$label[match(women, si$stratum)])
#' maihda_contrasts(a, vs_reference)
#'
#' # The same set with bootstrap intervals (refits the model 1000 times)
#' # maihda_contrasts(a, vs_reference, bootstrap = TRUE)
#' }
#'
#' @export
maihda_contrasts <- function(fit, contrasts, which = c("adjusted", "null"),
                             conf_level = 0.95,
                             interval = c("simultaneous", "pointwise"),
                             bootstrap = FALSE, n_boot = 1000) {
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
  interval <- match.arg(interval)
  if (!is.logical(bootstrap) || length(bootstrap) != 1L || is.na(bootstrap)) {
    stop("'bootstrap' must be TRUE or FALSE.", call. = FALSE)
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
  A <- maihda_contrasts_factor(object$model, Db, Dbeta)
  vc <- stats::sigma(object$model)^2 * crossprod(A)
  diag(vc) <- v
  dimnames(vc) <- list(rownames(K), rownames(K))
  est <- as.numeric(K %*% directions$mean)
  se <- sqrt(pmax(v, 0))
  boundary_terms <- intersect(directions$terms, maihda_singular_terms_lme4(object$model))
  boundary <- length(boundary_terms) > 0L

  # Every interval is estimate -/+ multiplier * std_error. A contrast left with no
  # uncertainty by a variance at zero has the same interval whatever the multiplier, so it
  # keeps the pointwise one and takes no part in the set's. The set is sorted by its weights
  # for the numerical integral, whose last digits would follow the order it is given in.
  joint <- identical(interval, "simultaneous") && nrow(K) > 1L
  live <- maihda_contrasts_uncertain(object$model, directions, K, boundary_terms)
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  wald <- if (joint && sum(live) > 1L) {
    set <- which(live)[do.call(order, unname(as.data.frame(K[live, , drop = FALSE])))]
    maihda_max_abs_normal_point(A[, set, drop = FALSE], conf_level)
  } else {
    z
  }
  multiplier <- stats::setNames(rep(z, nrow(K)), rownames(K))
  multiplier[live] <- wald
  boot <- if (bootstrap && any(live)) {
    maihda_contrasts_bootstrap(object$model, Db[, live, drop = FALSE],
                               Dbeta[, live, drop = FALSE], se[live], directions,
                               conf_level = conf_level, n_boot = n_boot, joint = joint)
  }
  if (!is.null(boot)) {
    multiplier[live] <- boot$multiplier
  }
  half <- as.numeric(multiplier) * se
  # A variance estimated at zero has a warning of its own.
  reliability <- maihda_contrasts_reliability(object, directions, K)
  low <- joint && !bootstrap && !directions$group %in% boundary_terms &&
    reliability < .maihda_contrasts_low_reliability

  out <- data.frame(contrast = rownames(K), estimate = est, std_error = se,
                    lower = est - half, upper = est + half,
                    conf_level = conf_level, model = target$model,
                    method = if (is.null(boot)) "joint Wald" else "parametric bootstrap",
                    interval = if (joint) "simultaneous" else "pointwise",
                    boundary = boundary,
                    stringsAsFactors = FALSE, row.names = NULL)
  attr(out, "weights") <- K
  attr(out, "vcov") <- vc
  attr(out, "multiplier") <- multiplier
  for (nm in c("n_boot", "n_boot_ok", "n_boot_singular", "n_boot_nonconverged",
               "interval_reliable")) {
    attr(out, nm) <- boot[[nm]]
  }
  attr(out, "reliability") <- reliability
  attr(out, "reliability_note") <- if (low) {
    maihda_contrasts_reliability_text(reliability, conf_level)
  }
  attr(out, "boundary_terms") <- boundary_terms
  attr(out, "boundary_note") <- if (boundary) {
    maihda_contrasts_boundary_text(boundary_terms, directions$group)
  }
  class(out) <- c("maihda_contrasts", "data.frame")
  if (boundary) {
    warning(attr(out, "boundary_note"), call. = FALSE)
  }
  if (low) {
    message(attr(out, "reliability_note"))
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
# prediction table's order, their means (taken from that table), `Db`, `Dbeta`, the
# random-effect terms the means use (`terms`) and the term of each random effect
# (`b_term`).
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
       terms = unique(term_group[term_group %in% c(dims, group)]), group = group,
       b_term = rep(term_group, diff(Gp)))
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

# The factor A of the joint covariance sigma^2 A'A of the combinations with derivative
# columns `Db` / `Dbeta` (one column each): the matrix M of
# maihda_lme4_combination_var(), whose C = sigma^2 M'M is the joint covariance of the
# random and fixed effects given the variance parameters, times the derivatives.
maihda_contrasts_factor <- function(model, Db, Dbeta) {
  L <- lme4::getME(model, "L")
  U <- Matrix::solve(L, Matrix::solve(L, lme4::getME(model, "Lambdat") %*% Db,
                                      system = "P"), system = "L")
  V <- backsolve(lme4::getME(model, "RX"),
                 as.matrix(Dbeta - Matrix::crossprod(lme4::getME(model, "RZX"), U)),
                 transpose = TRUE)
  rbind(as.matrix(U), V)
}

# `Db` with the rows of the random-effect terms `zero` set to zero: the derivatives once
# those terms, whose variance is estimated at zero, are taken as exactly zero.
maihda_contrasts_without_terms <- function(Db, b_term, zero) {
  if (length(zero) == 0L) {
    return(Db)
  }
  Matrix::Diagonal(x = as.numeric(!b_term %in% zero)) %*% Db
}

# TRUE for each contrast (row of `K`) that has a standard error once the terms
# `zero` are taken as exactly zero. One in which the fixed effects cancel has none when
# the stratum variance is at zero; what is left of its standard error is rounding or an
# optimiser's stop short of the bound, so it is measured against the strata's own
# standard errors.
maihda_contrasts_uncertain <- function(model, directions, K, zero) {
  if (length(zero) == 0L) {
    return(rep(TRUE, nrow(K)))
  }
  A <- maihda_contrasts_factor(
    model, maihda_contrasts_without_terms(directions$Db, directions$b_term, zero),
    directions$Dbeta)
  sqrt(colSums((A %*% t(K))^2)) > 1e-6 * sqrt(as.numeric(K^2 %*% colSums(A^2)))
}

# A set of Wald intervals gets a note below this mean reliability
# (maihda_contrasts_reliability()).
.maihda_contrasts_low_reliability <- 0.5

# Mean reliability of the strata that the contrasts (rows of `K`) give a weight to:
# tau^2 / (tau^2 + sigma^2 / w_j) for stratum j, tau^2 the stratum variance (the
# interaction variance of a crossed-dimensions fit), sigma^2 the residual variance and w_j
# the sum of the prior weights of its rows, their number on an unweighted fit. Where it is
# low the intervals hang on the estimate of tau^2, and the Wald multiplier leaves out how
# uncertain that is.
maihda_contrasts_reliability <- function(object, directions, K) {
  model <- object$model
  key <- as.character(object$data$stratum)
  w <- maihda_lme4_simulation_weights(model)
  if (is.null(w)) {
    w <- rep(1, length(key))
  }
  size <- as.numeric(tapply(w, key, sum)[colnames(K)[colSums(K != 0) > 0]])
  term <- match(directions$group,
                gsub("`", "", names(lme4::getME(model, "cnms")), fixed = TRUE))
  tau2 <- lme4::VarCorr(model)[[term]][1L]
  mean(tau2 * size / (tau2 * size + stats::sigma(model)^2))
}

# The message (and print note) for a set of Wald intervals of strata with low reliability.
maihda_contrasts_reliability_text <- function(reliability, conf_level) {
  sprintf(paste0("The stratum means in these contrasts have low reliability (%.2f on ",
                 "average), so the intervals are likely too narrow to hold together at ",
                 "%s%%. bootstrap = TRUE allows for the uncertainty of the variance ",
                 "estimates."), reliability, format(100 * conf_level))
}

# The point c with P(max_h |Z_h| <= c) = conf_level for Z normal with the correlation
# matrix of the columns of `A` (that of the covariance A'A): the number of standard errors
# at which the Wald intervals of contrasts with factor A hold together (Hothorn, Bretz and
# Westfall 2008, section 3.2). Write that matrix as L'L with L of rank q rows and Z = L'u;
# u = r w has a radius, r^2 ~ chi-squared on q degrees of freedom, and an independent
# direction w uniform on the sphere, so
#   P(max_h |Z_h| <= c) = E_w[ P(r^2 <= (c / max_h |l_h' w|)^2) ],
# an average of a smooth function over directions. The directions come from a fixed
# sequence (|2 x - 1| for the fractional parts x of i sqrt(p_k), p_k the k-th prime) mapped
# to normals: the value is the same on every call and the random-number stream is left as
# it is. L comes from a QR decomposition, which changes little when A does; eigenvectors
# have arbitrary signs, which would let rounding move the value. At the 95% level the value
# is within about 0.01 of the exact one for a reference against up to 200 others and for all
# pairs of 50 means; it lies between the pointwise one and that of independent contrasts
# (Sidak's inequality).
maihda_max_abs_normal_point <- function(A, conf_level, n_dir = 32768L, block = 4096L) {
  z <- stats::qnorm(1 - (1 - conf_level) / 2)
  factor <- qr(sweep(A, 2L, sqrt(colSums(A^2)), "/"))
  q <- factor$rank
  if (q < 2L) {
    return(z)
  }
  L <- qr.R(factor)[seq_len(q), , drop = FALSE]
  root_p <- sqrt(maihda_first_primes(q))
  reach <- unlist(lapply(seq(1L, n_dir, by = block), function(start) {
    i <- seq.int(start, min(n_dir, start + block - 1L))
    x <- abs(2 * (outer(i, root_p) %% 1) - 1)
    u <- stats::qnorm(pmin(pmax(x, 1e-12), 1 - 1e-12))
    size <- abs(u %*% L)
    size[cbind(seq_along(i), max.col(size, "first"))] / sqrt(rowSums(u^2))
  }))
  sidak <- stats::qnorm(1 - (1 - conf_level^(1 / ncol(A))) / 2)
  gap <- function(c) mean(stats::pchisq((c / reach)^2, q)) - conf_level
  c <- stats::uniroot(gap, c(0.9 * z, 1.1 * sidak), tol = 1e-7)$root
  min(max(c, z), sidak)
}

# The first `n` prime numbers.
maihda_first_primes <- function(n) {
  top <- max(15, ceiling(n * (log(n + 1) + log(log(n + 3)) + 1)))
  prime <- c(FALSE, rep(TRUE, top - 1))
  for (i in seq_len(floor(sqrt(top)))) {
    if (prime[i]) {
      prime[seq(i * i, top, by = i)] <- FALSE
    }
  }
  which(prime)[seq_len(n)]
}

# In the bootstrap a refit's standard error counts as at least this share of the fit's
# (maihda_contrasts_bootstrap()).
.maihda_contrasts_se_floor <- 0.5

# Parametric-bootstrap multipliers for contrasts with derivative columns `Db` / `Dbeta`
# and standard errors `se`: one for the whole set when `joint`, else one per contrast.
#
# Each draw takes new random effects b* and residuals from the fit, forms y*, refits the
# model and measures how far the refit's prediction is from the draw's own true contrast
# in the refit's own standard errors,
#   T_h = |k_h'(m* - m(b*))| / SE*_h,
# which carries the uncertainty of the variance estimates (Chatterjee, Lahiri and Li 2008,
# section 3). A set takes the largest T_h of each draw, which keeps the dependence between
# its contrasts, and the multiplier is the draws' critical value at `conf_level`
# (maihda_boot_critical_rank()).
#
# That theory takes the variance estimates as positive. In a refit with the stratum variance
# at or near zero SE*_h collapses when the fixed effects cancel in the contrast, or nearly
# do, and T_h grows without limit, so SE*_h counts as at least `.maihda_contrasts_se_floor`
# times `se`. The statistic of a draw depends on neither the level nor the other contrasts:
# a higher level, or a larger set, never has a smaller multiplier.
maihda_contrasts_bootstrap <- function(model, Db, Dbeta, se, directions, conf_level,
                                       n_boot, joint) {
  n_boot <- maihda_validate_bootstrap_args(n_boot, conf_level, interval = "studentized",
                                           what = "contrast")$n_boot
  X <- lme4::getME(model, "X")
  Z <- lme4::getME(model, "Z")
  Lambdat <- lme4::getME(model, "Lambdat")
  beta <- lme4::fixef(model)
  sigma <- stats::sigma(model)
  w <- maihda_lme4_simulation_weights(model)
  if (is.null(w)) {
    w <- rep(1, nrow(X))
  }
  sd <- sigma / sqrt(w)
  fixed <- as.numeric(lme4::getME(model, "offset")) + as.numeric(X %*% beta)

  studentized <- matrix(NA_real_, n_boot, length(se))
  singular <- failed <- logical(n_boot)
  simulate <- function(i) {
    b <- sigma * as.numeric(Matrix::crossprod(Lambdat, stats::rnorm(ncol(Z))))
    list(b = b, y = fixed + as.numeric(Z %*% b) + sd * stats::rnorm(nrow(X)))
  }
  draws <- maihda_map_draws(n_boot, simulate, maihda_contrasts_draw, model = model, Db = Db,
                            Dbeta = Dbeta, beta = beta, se = se, terms = directions$terms)
  for (i in which(lengths(draws) > 0L)) {
    studentized[i, ] <- draws[[i]]$studentized
    singular[i] <- draws[[i]]$singular
    failed[i] <- draws[[i]]$failed
  }
  ok <- rowSums(is.na(studentized)) == 0L
  # The bootstraps' shared rule on how many refits must succeed; its interval is not used.
  maihda_bootstrap_ci(ifelse(ok, 0, NA_real_), n_boot, conf_level, "contrast")
  reliable <- maihda_report_nonconvergence(sum(failed[ok]), sum(ok), "contrast")

  # With too few draws for the level no critical value exists, and the intervals are
  # unbounded, which maihda_validate_bootstrap_args() has warned of.
  draws <- studentized[ok, , drop = FALSE]
  if (joint) {
    draws <- matrix(apply(draws, 1L, max))
  }
  rank <- maihda_boot_critical_rank(sum(ok), conf_level)
  multiplier <- if (rank < 1L) {
    rep(Inf, ncol(draws))
  } else {
    apply(draws, 2L, function(t) sort(t, decreasing = TRUE)[rank])
  }
  list(multiplier = multiplier, n_boot = n_boot, n_boot_ok = sum(ok),
       n_boot_singular = sum(singular[ok]), n_boot_nonconverged = sum(failed[ok]),
       interval_reliable = reliable)
}

# One draw of maihda_contrasts_bootstrap(): `draw` holds random effects `b` and the response
# `y` formed from them.
maihda_contrasts_draw <- function(draw, model, Db, Dbeta, beta, se, terms) {
  # lme4 announces every singular refit in a message; they are counted instead.
  refit <- suppressMessages(maihda_refit_draw(model, draw$y))
  error <- as.numeric(Matrix::crossprod(Db, lme4::getME(refit, "b") - draw$b)) +
    as.numeric(crossprod(Dbeta, lme4::fixef(refit) - beta))
  se_star <- sqrt(pmax(maihda_lme4_combination_var(refit, Db, Dbeta), 0))
  list(studentized = abs(error) / pmax(se_star, .maihda_contrasts_se_floor * se),
       singular = any(terms %in% maihda_singular_terms_lme4(refit)),
       failed = maihda_lme4_optimizer_failed(refit))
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

# `x` without its attributes unless they describe its rows, which they do when the
# multiplier they hold gives every interval. Some rows of one call pass; rbind() keeps the
# attributes of its first table, whose set, refits and notes are not those of the other rows.
maihda_contrasts_described <- function(x) {
  reach <- as.numeric(attr(x, "multiplier")[x$contrast]) * x$std_error
  half <- (x$upper - x$lower) / 2
  if (length(reach) == nrow(x) && !anyDuplicated(x$contrast) &&
      isTRUE(all(half == reach | abs(half - reach) <= 0.005 * x$std_error))) {
    return(x)
  }
  attributes(x) <- attributes(x)[c("names", "row.names", "class")]
  x
}

# The sentences under the printed table that say how the intervals were formed: the
# refits behind a bootstrap, the set adjusted together and its multiplier, and what makes
# the intervals doubtful. A table without its attributes is described without the numbers
# they hold.
maihda_contrasts_interval_text <- function(x) {
  boot <- any(x$method == "parametric bootstrap")
  count <- function(nm) as.integer(attr(x, nm))
  out <- if (any(x$method == "joint Wald")) {
    paste0("Wald intervals from the joint covariance of the fixed and random effects, ",
           "taking the variance estimates as known.")
  }
  if (boot) {
    out <- c(out, if (is.null(attr(x, "n_boot"))) {
      "Parametric-bootstrap intervals."
    } else {
      sprintf(paste0("Parametric-bootstrap intervals from %d refits (%d successful, %d with ",
                     "a random-effect variance of the predictions estimated at zero%s)."),
              count("n_boot"), count("n_boot_ok"), count("n_boot_singular"),
              if (count("n_boot_nonconverged") > 0L) {
                sprintf(", %d whose optimiser did not converge", count("n_boot_nonconverged"))
              } else {
                ""
              })
    })
  }
  multiplier <- attr(x, "multiplier")
  if (length(multiplier) > 0L) {
    if (!all(is.finite(multiplier))) {
      out <- c(out, "Too few refits for this confidence level: the intervals are unbounded.")
    } else if (identical(x$interval[1], "simultaneous")) {
      out <- c(out, sprintf(paste0(
        "The %d contrasts are adjusted together: each interval is the estimate -/+ %.2f ",
        "standard errors, so that all of them hold at once with %s%% confidence. ",
        "Contrasts from another call are a separate set."),
        length(multiplier), max(multiplier), format(100 * x$conf_level[1])))
    } else if (boot) {
      reach <- unique(sprintf("%.2f", range(multiplier)))
      out <- c(out, sprintf("Each interval is the estimate -/+ %s standard errors%s.",
                            paste(reach, collapse = " to "),
                            if (length(multiplier) > 1L) {
                              ", with a multiplier of its own for each contrast"
                            } else {
                              ""
                            }))
    }
  } else if (any(x$interval == "simultaneous")) {
    out <- c(out, "Contrasts from another call are a separate set.")
  }
  out <- c(out, attr(x, "reliability_note"))
  if (isFALSE(attr(x, "interval_reliable"))) {
    out <- c(out, paste0("More than half of the refits did not converge: treat the ",
                         "intervals as indicative only."))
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
  columns <- c("contrast", "estimate", "std_error", "lower", "upper", "conf_level", "model",
               "method", "interval", "boundary")
  # Some columns, or no rows, of a result print as the data frame they are.
  if (nrow(x) == 0L || !all(columns %in% names(x))) {
    print(as.data.frame(x))
    return(invisible(x))
  }
  shown <- x
  x <- maihda_contrasts_described(x)
  pal <- maihda_palette()
  cat(pal$bold("Contrasts of predicted stratum means"), "\n", sep = "")
  each <- function(v) paste(unique(v), collapse = ", ")
  label <- c(adjusted = "adjusted model", null = "null model",
             `crossed-dimensions` = "crossed-dimensions model", model = "model")
  set <- length(attr(x, "multiplier"))
  cat(sprintf("Model: %s | Intervals: %s%% %s%s\n\n", each(label[x$model]),
              each(vapply(100 * x$conf_level, format, "")), each(x$interval),
              if (set > 1L && identical(x$interval[1], "simultaneous")) {
                sprintf(", %d contrasts", set)
              } else {
                ""
              }))
  # Rounding first, then adding zero, prints a value that rounds to zero as 0.000 and
  # not -0.000.
  fmt <- function(v) formatC(round(v, digits) + 0, format = "f", digits = digits)
  disp <- data.frame(Contrast = x$contrast, Estimate = fmt(x$estimate),
                     SE = fmt(x$std_error),
                     Interval = sprintf("[%s, %s]", fmt(x$lower), fmt(x$upper)),
                     check.names = FALSE, stringsAsFactors = FALSE)
  print(disp, row.names = FALSE)
  note <- maihda_contrasts_interval_text(x)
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
  invisible(shown)
}
