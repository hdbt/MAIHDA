# Tidy / glance methods (broom interface) for the MAIHDA classes.
#
# These import the generics from the lightweight `generics` package -- the same
# generics broom/broom.mixed re-export -- so `tidy()` / `glance()` dispatch to the
# methods below whether the user loads broom, generics, or just MAIHDA. We do NOT
# depend on broom itself.
#
# Design: the methods only repackage quantities summary() computes; they add no new
# statistics and fit no models. One exception: the limits of a stratum's effect at a
# level other than 95%, which summary() does not give (maihda_strata_limits()).
#
# The unique, non-redundant content is the one-row `glance()` of the MAIHDA headline
# (VPC + PCV + AUC/MOR + additive/interaction shares), uniform across all engines --
# nothing in broom.mixed/easystats produces it from the underlying fit. The raw
# fixed-effect / per-row tidying that broom.mixed already does on the underlying model
# is intentionally NOT reimplemented.

#' @importFrom generics tidy
#' @export
generics::tidy

#' @importFrom generics glance
#' @export
generics::glance

# NA-safe scalar extractor: NULL/empty -> NA_real_, else the first value as numeric.
maihda_num <- function(v) {
  if (is.null(v) || length(v) == 0L) return(NA_real_)
  as.numeric(v)[1]
}

# NA-safe scalar character extractor.
maihda_chr <- function(v) {
  if (is.null(v) || length(v) == 0L) return(NA_character_)
  as.character(v)[1]
}

# Normalise the engine-specific fixed_effects slot to a broom-shaped tibble:
#   term / estimate / std.error / statistic / p.value / conf.low / conf.high
# The lme4, wemix and ordinal summaries store the full Wald table (term / estimate /
# se / statistic / p_value / lower / upper) built by maihda_fixed_effects_table();
# brms::fixef() gives a matrix with Estimate / Est.Error and two quantile columns
# (named for the quantiles themselves, e.g. Q2.5 / Q97.5), and a posterior summary
# carries no test statistic or p-value, so those are NA there.
#
# The estimate/se fallbacks below cover a summary built before those columns existed
# (a stored maihda_summary object from an older version).
maihda_tidy_fixed <- function(fe) {
  if (is.null(fe)) return(tibble::tibble())

  if (is.matrix(fe)) {
    cn <- colnames(fe)
    # Interval columns are the two extreme quantile columns, whatever level the
    # fit was summarised at (Q2.5/Q97.5 at the 95% default).
    qcol <- grep("^Q[0-9.]+$", cn, value = TRUE)
    qval <- suppressWarnings(as.numeric(sub("^Q", "", qcol)))
    has_q <- length(qcol) >= 2L && !anyNA(qval)
    return(tibble::tibble(
      term      = rownames(fe),
      estimate  = if ("Estimate" %in% cn) fe[, "Estimate"] else fe[, 1],
      std.error = if ("Est.Error" %in% cn) fe[, "Est.Error"] else NA_real_,
      statistic = NA_real_,
      df        = NA_real_,
      p.value   = NA_real_,
      conf.low  = if (has_q) fe[, qcol[which.min(qval)]] else NA_real_,
      conf.high = if (has_q) fe[, qcol[which.max(qval)]] else NA_real_
    ))
  }

  est <- as.numeric(fe$estimate)
  se  <- if ("se" %in% names(fe)) as.numeric(fe$se) else NA_real_
  se[!is.na(se) & se <= 0] <- NA_real_
  z <- stats::qnorm(0.975)

  tibble::tibble(
    term      = as.character(fe$term),
    estimate  = est,
    std.error = se,
    statistic = if ("statistic" %in% names(fe)) as.numeric(fe$statistic) else est / se,
    # NA on every engine but the Gaussian lme4 one, which reports containment
    # (between-within) denominator degrees of freedom; broom's lmerTest tidier
    # carries the same column.
    df        = if ("df" %in% names(fe)) as.numeric(fe$df) else NA_real_,
    p.value   = if ("p_value" %in% names(fe)) {
      as.numeric(fe$p_value)
    } else {
      2 * stats::pnorm(-abs(est / se))
    },
    conf.low  = if ("lower" %in% names(fe)) as.numeric(fe$lower) else est - z * se,
    conf.high = if ("upper" %in% names(fe)) as.numeric(fe$upper) else est + z * se
  )
}

# The options of summary.maihda_model() among the further arguments of tidy() and
# glance(), evaluated and under their full names. A shortened name counts where R would
# bind it there, and a dot counts as an underscore, as in broom's `conf.level`. NULL
# stands for an option not given. Any other argument is neither read nor evaluated:
# functions that build tables hand over their own on every call (modelsummary: conf.int,
# vcov, coef_rename, gof_map).
maihda_tidy_options <- function(...) {
  given <- as.list(substitute(list(...)))[-1L]
  options <- list()
  for (i in which(nzchar(names(given)))) {
    option <- maihda_summary_options(chartr(".", "_", names(given)[i]))
    if (length(option) == 0L || identical(given[[i]], quote(expr = ))) next
    value <- ...elt(i)
    if (is.null(value)) next
    if (option %in% names(options)) {
      stop("'", option, "' is given more than once.", call. = FALSE)
    }
    options[[option]] <- value
  }
  options
}

# The options of summary() that act on a table of tidy(), or on the row of glance(). n_boot
# acts with refits only, which lme4 fits alone can have, and so does the level on the
# variance components. The limits of a brms fit are quantiles of the posterior draws: there
# the level acts without refits, and df_method does not act on the fixed effects (summary()
# stops on "bootstrap").
maihda_acting_options <- function(what, engine, refits = identical(engine, "lme4")) {
  draws <- identical(engine, "brms")
  switch(what,
    strata = "conf_level",
    fixed = c("conf_level", if (refits || !draws) "df_method", if (refits) "n_boot"),
    c("bootstrap", if (refits) "n_boot", if (refits || draws) "conf_level"))
}

# How messages name what is returned: `what` is a component of tidy(), or "glance".
maihda_tidy_table <- function(what) {
  if (what == "glance") "this row" else paste0("the \"", what, "\" table")
}

# The options tidy() and glance() hand summary() for a fitted model: those that act on what
# is returned. The others are left out with a warning: the refits of bootstrap = TRUE, for
# one, would run and return the same strata. An option at its default asks for nothing.
maihda_applied_tidy_options <- function(options, what, engine) {
  if (!is.null(options$conf_level)) {
    maihda_validate_conf_level(options$conf_level)
  }
  # As summary() reads it, shortened or not. A name it does not know stays as given.
  methods <- eval(formals(summary.maihda_model)$df_method)
  method <- pmatch(options$df_method, methods)
  if (length(method) == 1L && !is.na(method)) {
    options$df_method <- methods[method]
  }
  asks <- function(option) {
    value <- options[[option]]
    default <- eval(formals(summary.maihda_model)[[option]])
    !(is.null(value) || identical(value, default) ||
        isTRUE(all.equal(value, default[1L], check.attributes = FALSE)))
  }
  # Whether the table is made with refits.
  refits <- switch(what,
    strata = FALSE,
    fixed = asks("df_method") && !identical(options$df_method, "normal"),
    asks("bootstrap"))
  acting <- maihda_acting_options(what, engine, refits)
  idle <- Filter(asks, setdiff(names(options), acting))
  # Those of them that would act on a table made with refits.
  waiting <- intersect(idle, maihda_acting_options(what, engine))
  report <- function(ignored, unless = NULL) {
    if (length(ignored) == 0L) {
      return(invisible(NULL))
    }
    warning(if (what == "glance") "glance()" else "tidy()", " ignored ",
            paste0("'", ignored, "'", collapse = ", "), ": ", unless,
            if (length(ignored) > 1L) "they change" else "it changes", " nothing in ",
            maihda_tidy_table(what), ".", call. = FALSE)
  }
  report(setdiff(idle, waiting))
  report(waiting, paste0("without ", if (what == "fixed") "df_method = \"bootstrap\"" else
    "bootstrap = TRUE", " "))
  options[names(options) %in% acting]
}

# Stop on options that would change estimates which are already computed. `what` is the
# component tidy() is about to return, or "glance", `engine` the engine of the fit, and
# `level` the level of the limits: a request for that level changes nothing, and functions
# that build tables send `conf.level = 0.95` of their own accord. `remedy` says where an
# option can be given, its %s standing for the option. One that does not act on this table
# there either, such as bootstrap for the strata, is not sent there: the message says so
# instead.
maihda_refuse_tidy_options <- function(options, what, engine, level, computed, remedy) {
  if (!is.null(options$conf_level)) {
    asked <- maihda_validate_conf_level(options$conf_level)
    if (isTRUE(all.equal(asked, if (is.null(level)) 0.95 else level))) {
      options$conf_level <- NULL
    }
  }
  if (length(options) == 0L) {
    return(invisible(NULL))
  }
  quoted <- function(x) paste0("'", x, "'", collapse = ", ")
  used <- intersect(names(options), maihda_acting_options(what, engine))
  idle <- setdiff(names(options), used)
  advice <- NULL
  if (length(used) > 0L) {
    them <- if (length(idle) > 0L) quoted(used) else if (length(used) > 1L) "them" else "it"
    advice <- sub("%s", them, remedy, fixed = TRUE)
  }
  if (length(idle) > 0L) {
    advice <- c(advice, paste0("Nothing in ", maihda_tidy_table(what), " depends on ",
                               quoted(idle), "."))
  }
  if ("response_vpc" %in% idle) {
    advice <- c(advice, "For the response-scale VPC see maihda_vpc_response().")
  }
  stop(computed, " already computed, so it cannot apply ", quoted(names(options)), ". ",
       paste(advice, collapse = " "), call. = FALSE)
}

# The level of the interval glance() returns. A VPC without an interval has no level of its
# own: the summary's counts then.
maihda_glance_level <- function(s) {
  if (is.null(s$vpc$conf_level)) s$conf_level else s$vpc$conf_level
}

# Stop on exponentiate = TRUE, broom's request for odds or rate ratios: tidy() returns
# estimates on the scale of the model's link, which would then be read as ratios.
maihda_refuse_exponentiate <- function(...) {
  given <- as.list(substitute(list(...)))[-1L]
  named <- pmatch(names(given), "exponentiate", nomatch = 0L, duplicates.ok = TRUE)
  for (i in which(named > 0L)) {
    if (!identical(given[[i]], quote(expr = )) && isTRUE(...elt(i))) {
      stop("tidy() cannot apply 'exponentiate': its estimates are on the scale of the ",
           "model's link. Take exp() of 'estimate', 'conf.low' and 'conf.high' of the ",
           "strata or the fixed effects.", call. = FALSE)
    }
  }
  invisible(NULL)
}

# The strata of tidy() with limits at `level`. summary() gives a stratum's effect 95%
# limits whatever its conf_level. Other levels are made as those are: normal limits from
# the conditional standard error, for brms the quantiles of the posterior draws.
maihda_strata_limits <- function(strata, level, model) {
  if (is.null(level) || nrow(strata) == 0L) {
    return(strata)
  }
  level <- maihda_validate_conf_level(level)
  if (isTRUE(all.equal(level, 0.95))) {
    return(strata)
  }
  if (identical(model$engine, "brms")) {
    draws <- maihda_interaction_brms_tail(model$model, maihda_interaction_group(model),
                                          level)
    idx <- match(strata$stratum, draws$stratum)
    strata$conf.low <- draws$lower[idx]
    strata$conf.high <- draws$upper[idx]
  } else {
    half <- stats::qnorm((1 + level) / 2) * strata$std.error
    strata$conf.low <- strata$estimate - half
    strata$conf.high <- strata$estimate + half
  }
  strata
}

#' Tidy a MAIHDA summary, model, or analysis
#'
#' \code{\link[generics]{tidy}} methods that return the MAIHDA estimates as a tidy
#' \code{tibble}, ready for downstream tables (\code{gt}, \code{flextable}) and
#' \code{ggplot2}. The estimates are those of \code{\link{summary.maihda_model}}, which
#' \code{tidy()} calls first for a fitted model.
#'
#' @param x A \code{maihda_summary} (from \code{\link[=summary.maihda_model]{summary}}),
#'   a \code{maihda_model} (from \code{\link{fit_maihda}}), or a
#'   \code{maihda_analysis} (from \code{\link{maihda}}).
#' @param component Which estimates to return:
#'   \describe{
#'     \item{\code{"strata"}}{(default) the stratum (intersection) random-effect
#'       estimates -- one row per stratum, with \code{estimate}, \code{std.error}
#'       and \code{conf.low}/\code{conf.high}, plus the human-readable intersectional
#'       \code{label} when available. The limits are 95\% limits, unless
#'       \code{conf_level} is given for a fitted model.}
#'     \item{\code{"variance"}}{the variance-components table (between-stratum, any
#'       other random effects, residual, and total) with each component's variance,
#'       SD and proportion, and the interval of the variance in
#'       \code{conf.low}/\code{conf.high}: a parametric-bootstrap percentile interval
#'       for an \pkg{lme4} summary made with \code{bootstrap = TRUE}, a posterior
#'       credible interval for \pkg{brms}, at the summary's \code{conf_level}.
#'       \code{NA} without one (an \pkg{lme4} summary without the bootstrap, the
#'       WeMix and ordinal engines), for the total, and for a level-1 variance the
#'       model does not estimate (the latent \eqn{\pi^2/3} of a logit link, a count
#'       model's approximation). Take square roots for an interval of the SD.}
#'     \item{\code{"fixed"}}{the fixed-effect estimates in broom's
#'       \code{term}/\code{estimate}/\code{std.error}/\code{statistic}/
#'       \code{p.value}/\code{conf.low}/\code{conf.high} shape.}
#'   }
#' @param which For a \code{maihda_analysis}, whether to tidy the \code{"null"}
#'   (default) or \code{"adjusted"} model's summary.
#' @param ... For a fitted model, the options of \code{\link{summary.maihda_model}}:
#'   \code{conf_level} (or \code{conf.level}, its name in broom) for all limits,
#'   \code{df_method} for the fixed effects, \code{bootstrap} for the intervals of the
#'   variance components, and \code{n_boot} for the number of refits. An option that does
#'   not apply to the table asked for is left out with a warning, and one the engine does
#'   not support there is an error (only \pkg{lme4} fits have the bootstraps). The
#'   estimates of a \code{maihda_summary} or a \code{maihda_analysis} are computed
#'   already, so these options are an error there, except the \code{conf_level} the limits
#'   have: give them to \code{tidy()} on the fitted model. Table functions may ask for 95\%
#'   limits themselves, as \code{modelsummary()} does with \code{statistic = "conf.int"}:
#'   for an analysis made with \code{conf_level = 0.9}, give them \code{conf_level = 0.9}
#'   too.
#'   \code{exponentiate = TRUE} is always an error, as the estimates are on the scale of
#'   the model's link. Any other argument is ignored.
#'
#' @return A \code{tibble}. For \code{component = "strata"}: columns
#'   \code{stratum}, \code{label}, \code{estimate}, \code{std.error},
#'   \code{conf.low}, \code{conf.high}. For \code{"variance"}: \code{component},
#'   \code{variance}, \code{sd}, \code{proportion}, \code{conf.low},
#'   \code{conf.high} (a longitudinal fit's table has no \code{proportion}: its
#'   variances change with time). For \code{"fixed"}: \code{term},
#'   \code{estimate}, \code{std.error}, \code{statistic}, \code{df}, \code{p.value},
#'   \code{conf.low}, \code{conf.high}.
#'
#' @section Fixed-effect statistics: For the lme4, WeMix and ordinal engines
#'   \code{statistic} is the Wald statistic (\code{estimate / std.error}),
#'   \code{p.value} its two-sided p-value, \code{conf.low}/\code{conf.high} the
#'   matching Wald interval at the summary's \code{conf_level}, and \code{df}
#'   the denominator degrees of freedom they were built on.
#'
#'   A Gaussian \pkg{lme4} fit reports containment (between-within) \code{df}
#'   and a \eqn{t}; every other engine leaves \code{df} \code{NA} and uses a z.
#'   Under \code{summary(df_method = "bootstrap")} \code{p.value} and the
#'   interval come from the parametric bootstrap and \code{df} is \code{NA}.
#'   See \code{\link{summary.maihda_model}}. For brms the estimate is the
#'   posterior mean with its \code{Est.Error} and credible interval, and
#'   \code{statistic}/\code{df}/\code{p.value} are \code{NA}. Standard errors
#'   are \code{NA} where they are undefined (a boundary fit).
#'
#' @seealso \code{\link{glance.maihda_analysis}} for the one-row model summary.
#'
#' @examples
#' data("maihda_health_data")
#' m <- fit_maihda(BMI ~ Age + (1 | Gender:Race:Education), data = maihda_health_data)
#' tidy(m)                       # stratum estimates
#' tidy(m, component = "variance")
#' tidy(m, component = "fixed")
#'
#' @name maihda_tidiers
#' @method tidy maihda_summary
#' @export
tidy.maihda_summary <- function(x, component = c("strata", "variance", "fixed"), ...) {
  component <- match.arg(component)
  maihda_refuse_exponentiate(...)
  maihda_refuse_tidy_options(
    maihda_tidy_options(...), component, x$engine,
    if (component == "strata") 0.95 else x$conf_level,
    "tidy() on a maihda_summary returns the estimates summary()",
    "Give %s to tidy() on the fitted model.")

  if (component == "variance") {
    vc <- x$variance_components
    if (is.null(vc)) return(tibble::tibble())
    # The interval columns are there only when summary() computed an interval; the
    # tidy shape always carries them. `$<-` keeps the table's attributes (its kind).
    none <- rep(NA_real_, nrow(vc))
    vc$conf.low <- if ("lower" %in% names(vc)) as.numeric(vc$lower) else none
    vc$conf.high <- if ("upper" %in% names(vc)) as.numeric(vc$upper) else none
    vc$lower <- NULL
    vc$upper <- NULL
    return(tibble::as_tibble(vc))
  }

  if (component == "fixed") {
    return(maihda_tidy_fixed(x$fixed_effects))
  }

  # component == "strata"
  se <- x$stratum_estimates
  if (is.null(se) || nrow(se) == 0L) return(tibble::tibble())
  tibble::tibble(
    stratum   = as.character(se$stratum),
    label     = if ("label" %in% names(se)) as.character(se$label) else NA_character_,
    estimate  = as.numeric(se$random_effect),
    std.error = if ("se" %in% names(se)) as.numeric(se$se) else NA_real_,
    conf.low  = if ("lower_95" %in% names(se)) as.numeric(se$lower_95) else NA_real_,
    conf.high = if ("upper_95" %in% names(se)) as.numeric(se$upper_95) else NA_real_
  )
}

#' @rdname maihda_tidiers
#' @method tidy maihda_model
#' @export
tidy.maihda_model <- function(x, component = c("strata", "variance", "fixed"), ...) {
  maihda_refuse_exponentiate(...)
  options <- maihda_tidy_options(...)
  if (length(options) > 0L) {
    component <- match.arg(component)
    options <- maihda_applied_tidy_options(options, component, x$engine)
  }
  component <- match.arg(component)
  s <- if (component == "fixed") {
    do.call("summary", c(list(quote(x)), options))
  } else {
    maihda_without_separation_warning(do.call("summary", c(list(quote(x)), options)))
  }
  out <- tidy(s, component = component)
  if (component == "strata") {
    out <- maihda_strata_limits(out, options$conf_level, x)
  }
  out
}

#' @rdname maihda_tidiers
#' @method tidy maihda_analysis
#' @export
tidy.maihda_analysis <- function(x, component = c("strata", "variance", "fixed"),
                                 which = c("null", "adjusted"), ...) {
  component <- match.arg(component)
  which <- match.arg(which)
  s <- if (which == "adjusted") x$summary_adjusted else x$summary
  if (is.null(s)) {
    stop("No '", which, "' summary is available on this maihda_analysis (mode = '",
         maihda_chr(x$mode), "').", call. = FALSE)
  }
  maihda_refuse_exponentiate(...)
  maihda_refuse_tidy_options(
    maihda_tidy_options(...), component, s$engine,
    if (component == "strata") 0.95 else s$conf_level,
    "tidy() on a maihda_analysis returns the estimates maihda()",
    paste0("Give %s to tidy() on the fitted model, x$",
           if (which == "adjusted") "model_adjusted." else "model."))
  maihda_warn_centred_analysis(x)
  tidy(s, component = component)
}

#' Glance at a MAIHDA model or analysis
#'
#' \code{\link[generics]{glance}} methods that return the MAIHDA headline as a
#' one-row \code{tibble}: the variance partition coefficient (VPC/ICC), and -- for a
#' \code{maihda_analysis} -- the proportional change in variance (PCV), plus the
#' additive/interaction shares and the discriminatory accuracy (AUC, MOR) for a
#' binomial outcome. The layout is uniform across the lme4, brms, WeMix and ordinal
#' engines. No other package emits this row from the underlying fit, because PCV
#' needs the null+adjusted pair that only a \code{maihda_analysis} holds.
#'
#' @param x A \code{maihda_summary}, \code{maihda_model}, or \code{maihda_analysis}.
#' @param ... For a fitted model, the options of \code{\link{summary.maihda_model}}:
#'   \code{bootstrap = TRUE} and \code{n_boot} give the VPC of an \pkg{lme4} fit its
#'   interval, and \code{conf_level} (or \code{conf.level}, its name in broom) sets the
#'   level. An option that does not apply to this row is left out with a warning, and
#'   \code{bootstrap = TRUE} is an error for the other engines. The row of a
#'   \code{maihda_summary} or a \code{maihda_analysis} is computed already, so these
#'   options are an error there, except the \code{conf_level} it was computed with: give
#'   \code{bootstrap}, \code{n_boot} and \code{conf_level}, by these names, to
#'   \code{\link[=summary.maihda_model]{summary}} or \code{\link{maihda}}. Any other
#'   argument is ignored.
#'
#' @return A one-row \code{tibble}. \code{glance.maihda_analysis} adds \code{pcv}
#'   (with \code{pcv.conf.low}/\code{pcv.conf.high} when bootstrapped; a \code{brms}
#'   PCV is a point estimate), the adjusted-model \code{auc.adjusted}, \code{nobs},
#'   \code{family} and \code{mode} to the columns produced for a single summary.
#'
#' @seealso \code{\link{maihda_tidiers}} for the per-estimate \code{tidy()} methods.
#'
#' @examples
#' data("maihda_health_data")
#' a <- maihda(BMI ~ Age + Gender + Race + Education + (1 | Gender:Race:Education),
#'             data = maihda_health_data)
#' glance(a)
#'
#' @name maihda_glance
#' @method glance maihda_summary
#' @export
glance.maihda_summary <- function(x, ...) {
  # Locals must not share a name with any output column: tibble() exposes
  # already-built columns to later expressions, so a local `vpc` would be shadowed
  # by the numeric `vpc` column (turning `vpc$ci_lower` into a `$`-on-atomic error).
  vp  <- x$vpc
  dec <- x$decomposition
  da  <- x$discriminatory_accuracy
  maihda_refuse_tidy_options(
    maihda_tidy_options(...), "glance", x$engine, maihda_glance_level(x),
    "glance() on a maihda_summary returns what summary()",
    "Give %s to summary(), or to glance() on the fitted model.")
  tibble::tibble(
    vpc               = maihda_num(vp$estimate),
    vpc.conf.low      = maihda_num(vp$ci_lower),
    vpc.conf.high     = maihda_num(vp$ci_upper),
    additive.share    = maihda_num(dec$additive_share),
    interaction.share = maihda_num(dec$interaction_share),
    auc               = maihda_num(da$auc),
    mor               = maihda_num(da$mor),
    n_strata          = if (is.null(x$stratum_estimates)) NA_integer_ else nrow(x$stratum_estimates),
    engine            = maihda_chr(x$engine)
  )
}

#' @rdname maihda_glance
#' @method glance maihda_model
#' @export
glance.maihda_model <- function(x, ...) {
  options <- maihda_tidy_options(...)
  if (length(options) > 0L) {
    options <- maihda_applied_tidy_options(options, "glance", x$engine)
  }
  g <- glance(maihda_without_separation_warning(
    do.call("summary", c(list(quote(x)), options))))
  g$nobs <- tryCatch(nrow(x$data), error = function(e) NA_integer_)
  g$family <- tryCatch(maihda_chr(x$family$family), error = function(e) NA_character_)
  g[, c("vpc", "vpc.conf.low", "vpc.conf.high", "additive.share", "interaction.share",
        "auc", "mor", "n_strata", "nobs", "engine", "family")]
}

#' @rdname maihda_glance
#' @method glance maihda_analysis
#' @export
glance.maihda_analysis <- function(x, ...) {
  maihda_refuse_tidy_options(
    maihda_tidy_options(...), "glance", x$summary$engine, maihda_glance_level(x$summary),
    "glance() on a maihda_analysis returns what maihda()",
    "Set conf_level (with lme4 also bootstrap / n_boot) on maihda() itself.")
  maihda_warn_centred_analysis(x)
  g <- glance(x$summary)

  pcv <- x$pcv
  g$pcv          <- maihda_num(pcv$pcv)
  g$pcv.conf.low <- maihda_num(pcv$ci_lower)
  g$pcv.conf.high <- maihda_num(pcv$ci_upper)

  da_adj <- x$summary_adjusted$discriminatory_accuracy
  g$auc.adjusted <- maihda_num(da_adj$auc)

  g$nobs   <- tryCatch(nrow(x$model$data), error = function(e) NA_integer_)
  g$family <- tryCatch(maihda_chr(x$model$family$family), error = function(e) NA_character_)
  g$mode   <- maihda_chr(x$mode)

  g[, c("vpc", "vpc.conf.low", "vpc.conf.high",
        "pcv", "pcv.conf.low", "pcv.conf.high",
        "additive.share", "interaction.share",
        "auc", "auc.adjusted", "mor",
        "n_strata", "nobs", "engine", "family", "mode")]
}
