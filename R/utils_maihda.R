# Internal helpers shared across model summaries, PCV, predictions, and plots.

# Map engine-specific family labels onto the package's canonical names so every
# downstream `fam$family ==` / `%in%` comparison sees one spelling per family.
# The one label that genuinely needs this is lme4's negative binomial: a
# glmer.nb() fit reports family "Negative Binomial(<theta>)" with the estimated
# theta embedded in the STRING, so the label differs between any two fits (e.g.
# a null and an adjusted model) and never matches a fixed name. brms already
# reports "negbinomial", which is adopted as the canonical name. "ordinal" is
# accepted as an alias of brms's "cumulative". Unknown names pass through.
maihda_normalize_family_name <- function(name) {
  if (is.null(name) || !is.character(name) || length(name) != 1 || is.na(name)) {
    return(name)
  }
  if (grepl("^Negative Binomial\\(", name)) {
    return("negbinomial")
  }
  if (name == "ordinal") {
    return("cumulative")
  }
  name
}

maihda_family <- function(model) {
  fam <- tryCatch(stats::family(model), error = function(e) NULL)
  if (is.null(fam) && inherits(model, "brmsfit")) {
    fam <- tryCatch(model$family, error = function(e) NULL)
  }
  # WeMix::mix() returns a WeMixResults, which has no stats::family() method, but
  # the fit DOES carry the family object it was fitted with on its response
  # component -- attr(, "resp")$family, a real stats family for both the LM
  # (WeMixLMResp, gaussian/identity) and the GLM (WeMixGLMResp, binomial/logit)
  # paths. It is the same object WeMix's own predict.WeMixResults() reads to
  # invert the link, so it is the fit's family, not a guess.
  #
  # Without it every caller saw NULL and silently took whatever its no-family
  # default was: plot_prediction_deviation_panels(type = "auto") routed a
  # design-weighted BINOMIAL fit through the Gaussian branch and plotted stratum
  # log-odds -- negative numbers -- under "Fitted Value", where every other
  # engine plotted probabilities. Resolving it here rather than at that one call
  # site also gets the family -- and so the branch -- right for a bare WeMixResults
  # passed in WITHOUT its maihda_model wrapper, which maihda_model_family() cannot
  # reach. Only the family: such a bare fit still aggregates its strata with UNIT
  # weights, because the sampling weights live on the wrapper, so its panel is an
  # unweighted mean of the same row probabilities (measured; unchanged here).
  if (is.null(fam) && inherits(model, "WeMixResults")) {
    cand <- tryCatch(attr(model, "resp")$family, error = function(e) NULL)
    if (inherits(cand, "family")) {
      fam <- cand
    }
  }
  # Canonicalise the family name (see maihda_normalize_family_name) so callers
  # can compare against fixed names; the link and linkinv are left untouched.
  if (!is.null(fam) && !is.null(fam$family)) {
    fam$family <- maihda_normalize_family_name(fam$family)
  }
  fam
}

# TRUE when the model's negative-binomial dispersion theta was FIXED by the user
# (a MASS::negative.binomial(theta) family object passed to glmer), rather than
# ESTIMATED (lme4::glmer.nb or the brms 'shape' parameter). The wrapper records
# the family exactly as it resolved it at fit time: an estimated fit carries the
# canonical "negbinomial" marker, while a fixed-theta fit carries MASS's
# "Negative Binomial(<theta>)" label with theta embedded in the string. The
# fitted object's family reads "Negative Binomial(<theta>)" in BOTH cases, so the
# wrapper-recorded family is the only reliable signal of which one it was.
maihda_negbin_theta_is_fixed <- function(model) {
  fam <- model$family
  if (!is.list(fam) || is.null(fam$family) || !is.character(fam$family) ||
      length(fam$family) != 1 || is.na(fam$family)) {
    return(FALSE)
  }
  grepl("^Negative Binomial\\(", fam$family)
}

# The family of a maihda_model with a canonical name: the fitted object's own,
# else the family the wrapper recorded at fit time -- stats::family() is
# undefined for the ordinal engine (clmm), which carries a link but no family
# object at all. (wemix used to need this fallback too; maihda_family() now
# reads a WeMixResults' own family, so the two agree there.) NULL when neither
# exists.
maihda_model_family <- function(model) {
  fam <- maihda_family(model$model)
  if (is.null(fam) && is.list(model$family)) {
    fam <- model$family
    if (!is.null(fam$family)) {
      fam$family <- maihda_normalize_family_name(fam$family)
    }
  }
  fam
}

# "family(link)" key for a maihda_model, used to decide whether two models are
# comparable (same family and link), as the VPC and PCV require; maihda_ic()
# relaxes it within a response class (maihda_ic_response_class). Prefers the
# fitted object's family and falls back to the family the wrapper recorded at
# fit time -- stats::family() is undefined for the ordinal engine (clmm). Names
# are canonical via
# maihda_family()/maihda_normalize_family_name(), so e.g. two glmer.nb() fits
# with different ESTIMATED thetas still compare equal.
#
# The negative binomial needs special care: a FIXED, user-specified theta
# (MASS::negative.binomial(theta)) is part of the model SPECIFICATION -- two such
# fits with different thetas assume different dispersion, so their VPCs are NOT
# comparable -- and theta is kept in the key. An estimated theta differs between
# fits only by estimation noise and is normalized away (to plain "negbinomial").
maihda_model_family_key <- function(model) {
  fam <- maihda_model_family(model)
  fam_name <- if (!is.null(fam$family)) fam$family else NA_character_
  link <- if (!is.null(fam$link)) fam$link else NA_character_
  if (identical(fam_name, "negbinomial") && maihda_negbin_theta_is_fixed(model)) {
    # Restore the user's fixed-theta label ("Negative Binomial(<theta>)") so two
    # different fixed thetas yield different keys and fail the comparability check.
    fam_name <- model$family$family
  }
  paste0(fam_name, "(", link, ")")
}

maihda_linkinv <- function(fam) {
  if (!is.null(fam) && !is.null(fam$linkinv)) {
    return(fam$linkinv)
  }

  link <- if (!is.null(fam) && !is.null(fam$link)) fam$link else "identity"
  switch(link,
         identity = function(eta) eta,
         log = exp,
         logit = stats::plogis,
         probit = stats::pnorm,
         cloglog = function(eta) 1 - exp(-exp(eta)),
         inverse = function(eta) 1 / eta,
         stop("Unsupported link function for response-scale transformation: ", link, call. = FALSE))
}

# What theta, the random-effect factors of the lme4 fit `model`, is divided by before it is
# tested for a variance at zero. 1, which leaves the test lme4's, for an lmer fit, whose theta is
# relative to the level-1 standard deviation already, and for a glmer family without a
# dispersion. The theta of a glmer fit with one (maihda_glmer_has_scale()) holds standard
# deviations on the scale of the link, in the unit the outcome gives that scale (1 / outcome
# under an inverse link, none under a log link), so lme4's test of it against 1e-4 depends on
# that unit. There this is the level-1 standard deviation on the same scale
# (maihda_boundary_residual_variance_lme4()), or 1 where that cannot be read or is zero.
maihda_lme4_theta_unit <- function(model) {
  if (!maihda_glmer_has_scale(model)) {
    return(1)
  }
  unit <- sqrt(maihda_boundary_residual_variance_lme4(model))
  if (is.finite(unit) && unit > 0) unit else 1
}

# lme4's singular-fit test (lme4::isSingular()) of the lme4 fit `model` as a whole, whatever its
# random-effect blocks are held as, with its standard deviations relative to the level-1 one
# (maihda_lme4_theta_unit()): TRUE when a parameter bounded by zero, which is a standard
# deviation or a diagonal entry of a Cholesky factor, is below `tol`, or a correlation, which
# cs() and ar1() blocks hold and which has no unit, is within `tol` of a bound. NA when the
# parameters cannot be read.
maihda_lme4_singular_relative <- function(model, tol = 1e-4) {
  tryCatch({
    par <- maihda_lme4_parameters(model)
    bound <- unname(lme4::getME(model, "lower"))
    correlation <- is.finite(bound) & bound < 0
    any(par[bound == 0] / maihda_lme4_theta_unit(model) < tol) ||
      any(pmin(par[correlation] - bound[correlation], 1 - par[correlation]) < tol)
  }, error = function(e) NA)
}

# Grouping factors whose random-effects block sits at (or near) the singularity
# boundary, in model order. This is lme4::isSingular()'s own test applied PER
# RANDOM-EFFECT TERM rather than over the whole theta vector: theta holds each
# term's relative covariance Cholesky factor, and `lower` is 0 exactly on that
# factor's diagonal, so a diagonal element below `tol` means that term's block
# has lost a dimension -- a zero variance OR a rank-deficient block (a perfect
# intercept-slope correlation, the dominant failure mode of a longitudinal growth
# fit, which a variances-only test misses because every variance is nonzero).
# For a glmer fit with a dispersion, theta is first taken relative to the level-1
# standard deviation (maihda_lme4_theta_unit()), which lme4 leaves out.
#
# Knowing WHICH block is degenerate is what makes the singular-fit report
# actionable: a boundary (time | id) block leaves the between-stratum variance --
# and hence the VPC/PCV -- perfectly well estimated, while a boundary
# (time | stratum) block does not. calculate_pcv() already refuses to read the
# global isSingular() flag for exactly this reason.
#
# Returns character(0) when the model is not an lme4 fit or theta cannot be read;
# callers then fall back to the global flag.
# Per-COMPONENT boundary flags for every random-effects term: a named list, one
# entry per term (named by its grouping factor), each a logical vector named by the
# term's components -- "(Intercept)", the time slope, and so on. TRUE means that
# component's Cholesky diagonal is below `tol`, i.e. its variance CONDITIONAL on the
# earlier components in the block is zero and the block has lost that dimension.
#
# Working per component rather than per block matters: a 3x3 quadratic growth block
# that loses only its I(time^2) dimension still estimates the linear slope variance
# perfectly well, so a block-level "is anything at the boundary" verdict would
# condemn a sound quantity. Returns NULL when theta cannot be read.
maihda_re_boundary_components_lme4 <- function(model, tol = 1e-4) {
  tryCatch({
    th <- lme4::getME(model, "theta") / maihda_lme4_theta_unit(model)
    lo <- lme4::getME(model, "lower")
    cnms <- lme4::getME(model, "cnms")
    sizes <- vapply(cnms, function(cn) as.integer(length(cn) * (length(cn) + 1) / 2),
                    integer(1))
    if (length(th) == 0 || length(th) != length(lo) || sum(sizes) != length(th)) {
      NULL
    } else {
      end <- cumsum(sizes)
      start <- end - sizes + 1L
      res <- lapply(seq_along(sizes), function(i) {
        # `lower == 0` selects the Cholesky diagonal within this term's slice, in
        # component order; off-diagonals carry -Inf and are unconstrained.
        dg <- seq.int(start[i], end[i])
        dg <- dg[is.finite(lo[dg]) & lo[dg] == 0]
        if (length(dg) != length(cnms[[i]])) return(NULL)
        stats::setNames(abs(th[dg]) < tol, cnms[[i]])
      })
      if (any(vapply(res, is.null, logical(1)))) NULL else stats::setNames(res, names(cnms))
    }
  }, error = function(e) NULL)
}

maihda_singular_terms_lme4 <- function(model, tol = 1e-4) {
  comps <- maihda_re_boundary_components_lme4(model, tol = tol)
  if (is.null(comps)) {
    return(character(0))
  }
  unique(names(comps)[vapply(comps, any, logical(1))])
}

# A diagonal entry of a random-effect block's factor with its terms centred and scaled
# (maihda_re_boundary_components_scaled_lme4()) below this puts the block at the boundary.
# lme4's line, 1e-4, is narrower than where its optimisers stop at a boundary optimum in those
# terms: on the screens such stops sat up to 6.1e-3 off the bound (glmer; 9.3e-4 for lmer),
# and interior optima at 0.0265 or more.
.maihda_scaled_singular_within <- 0.01

# TRUE when the theta of the lme4 fit `model` holds every random-effect block as a full
# Cholesky factor, read from its bounds (lme4::getME(, "lower")): 0 on each diagonal entry and
# none (-Inf) on the entries below. Not so for a block lme4 holds otherwise, as for diag(),
# cs() or ar1(), whose theta holds standard deviations and, for cs() and ar1(), a correlation.
maihda_lme4_full_factors <- function(model) {
  isTRUE(tryCatch({
    full <- unlist(lapply(lme4::getME(model, "cnms"), function(terms) {
      bound <- matrix(-Inf, length(terms), length(terms))
      diag(bound) <- 0
      bound[lower.tri(bound, diag = TRUE)]
    }), use.names = FALSE)
    identical(unname(as.numeric(lme4::getME(model, "lower"))), full)
  }, error = function(e) FALSE))
}

# The per-component flags of maihda_re_boundary_components_lme4() with each random-effect
# block that holds a slope re-expressed first, as maihda_lmer_stationary_distance()
# re-expresses it (maihda_lmer_block_scales(): in a block with an intercept every other term
# centred at its mean and divided by its standard deviation, in one without divided by its
# root mean square), and that block's factor in those terms tested against `scaled_tol`. lme4
# takes its test in theta as the formula has it, where the entry of a slope's column is the
# slope's standard deviation given the earlier terms at zero, per unit of its covariate: for a
# covariate far from zero, such as a birth year, the intercept at zero makes the entry tiny
# though the block is not at the boundary, and in large units it is small by the unit alone.
# A block that holds no such term keeps lme4's entries at `tol`. NULL when no block holds one,
# a block is held as other than a full Cholesky factor (maihda_lme4_full_factors()), or theta
# or the term columns cannot be read.
maihda_re_boundary_components_scaled_lme4 <- function(model, tol = 1e-4,
                                                       scaled_tol = .maihda_scaled_singular_within) {
  cnms <- tryCatch(lme4::getME(model, "cnms"), error = function(e) NULL)
  if (!length(cnms) || all(unlist(cnms, use.names = FALSE) == "(Intercept)") ||
      !maihda_lme4_full_factors(model)) {
    return(NULL)
  }
  comps <- maihda_re_boundary_components_lme4(model, tol = tol)
  if (is.null(comps)) {
    return(NULL)
  }
  tryCatch({
    scales <- maihda_lmer_block_scales(maihda_lme4_block_columns(model), cnms)
    if (is.null(scales)) {
      return(NULL)
    }
    moved <- !vapply(seq_along(cnms), function(k) {
      identical(scales[[k]], diag(1, length(cnms[[k]])))
    }, logical(1))
    if (!any(moved)) {
      return(NULL)
    }
    theta <- unname(lme4::getME(model, "theta")) / maihda_lme4_theta_unit(model)
    sizes <- lengths(cnms) * (lengths(cnms) + 1) / 2
    end <- cumsum(sizes)
    for (k in which(moved)) {
      L <- matrix(0, length(cnms[[k]]), length(cnms[[k]]))
      L[lower.tri(L, diag = TRUE)] <- theta[seq.int(end[k] - sizes[k] + 1, end[k])]
      factor <- maihda_reexpress_block_factor(L, solve(scales[[k]]))
      comps[[k]] <- stats::setNames(abs(diag(factor)) < scaled_tol, names(comps[[k]]))
    }
    comps
  }, error = function(e) NULL)
}

# A lower-triangular factor, with a non-negative diagonal, of the covariance of M b for random
# effects b whose covariance has the lower-triangular factor L: from an unpivoted QR
# decomposition of (M L)', without forming the covariance. Factoring the covariance again
# leaves an error of the order of the square root of machine precision times the block's
# scale in the later diagonal entries, which for a covariate far from zero can lift an entry
# that is exactly zero above lme4's line of 1e-4; here a block of lower rank keeps a diagonal
# entry at zero to within rounding of its entries.
maihda_reexpress_block_factor <- function(L, M) {
  R <- qr.R(qr(t(M %*% L), tol = 0))
  t(R * ifelse(diag(R) < 0, -1, 1))
}

# A glmer or lmer fit counts as at a stationary point of its likelihood when it is less
# than this many standard errors from one (maihda_lme4_stationary_distance(),
# maihda_lmer_stationary_distance()), the line ordinal fits are judged by.
.maihda_lme4_stationary_within <- 0.1

# The matrix A with beta = A %*% gamma, where beta are the coefficients of the
# fixed-effects design `X` and gamma those of the same design with every column but the
# intercept centred and scaled to a standard deviation of 1. Without an intercept column
# the columns are only scaled; a constant column is left as it is.
maihda_centre_scale_map <- function(X) {
  X <- as.matrix(X)
  p <- ncol(X)
  A <- diag(1, p)
  intercept <- unname(which(apply(X, 2L, function(v) all(v == 1))))[1L]
  for (j in seq_len(p)) {
    if (!is.na(intercept) && j == intercept) next
    s <- stats::sd(X[, j])
    if (!is.finite(s) || s <= 0) next
    A[j, j] <- 1 / s
    if (!is.na(intercept)) A[intercept, j] <- -mean(X[, j]) / s
  }
  A
}

# The gradient and Hessian of `fun` at `x` by central differences with a step of `step`
# in every coordinate, the scheme lme4 takes its convergence checks with. NULL when a
# lower bound lies within a step of `x`.
maihda_central_derivatives <- function(fun, x, lower = rep(-Inf, length(x)),
                                       step = 1e-4, fx = fun(x)) {
  n <- length(x)
  if (any(x - step < lower)) {
    return(NULL)
  }
  at <- function(i, si, j = NULL, sj = 0) {
    y <- x
    y[i] <- y[i] + si * step
    if (!is.null(j)) y[j] <- y[j] + sj * step
    fun(y)
  }
  gradient <- numeric(n)
  hessian <- matrix(NA_real_, n, n)
  for (j in seq_len(n)) {
    up <- at(j, 1)
    down <- at(j, -1)
    gradient[j] <- (up - down) / (2 * step)
    hessian[j, j] <- (up - 2 * fx + down) / step^2
    for (i in seq_len(j - 1L)) {
      hessian[i, j] <- hessian[j, i] <-
        (at(i, 1, j, 1) - at(i, 1, j, -1) - at(i, -1, j, 1) + at(i, -1, j, -1)) /
        (4 * step^2)
    }
  }
  list(gradient = gradient, hessian = hessian)
}

# How far a glmer fit is from a stationary point of its likelihood, in standard errors:
# sqrt(g' H^-1 g / 2) for the gradient g and the Hessian H of its deviance (-2
# log-likelihood, Laplace or quadrature as fitted), taken by
# maihda_central_derivatives() with the fixed effects as the coefficients of centred
# and scaled columns (maihda_centre_scale_map()) and each random-effect block's terms
# centred and scaled (maihda_lmer_block_scales()), only scaled in a block held as a
# diagonal, as for diag(1 + x | g) (maihda_lme4_diagonal_blocks()), the variance parameters
# those of the blocks so re-expressed (maihda_lmer_transform_theta()). Half its square is the
# log-likelihood the fit is short of that point by. The distance is the same in any
# linear parametrisation; the differences it is computed from are not. lme4 takes them
# in the parameters as the formula has them, where a step along the coefficient of a
# covariate far from zero or in large units moves every observation's linear predictor
# by the step times the covariate, and a step along a random slope's entry moves each
# observation's random-effect variance by an amount that grows with the square of its
# covariate, so that its checks can fire at the maximum itself. The deviance depends on
# the variance parameters through the blocks' covariance matrices alone, which exist on
# either side of a variance bound, so the differences may cross one. A fit with a block
# that lme4 holds as neither a full Cholesky factor nor a diagonal is measured in theta as
# fitted, without crossing a bound. The deviance function, rebuilt from a copy of the fit,
# starts its penalised least squares from the same point at every evaluation and runs them to
# a relative tolerance of 1e-10, as the searches of maihda_glmer_reexpressed() do: before lme4
# 2.1-0, which takes the Laplace deviance at the converged step, its value at lme4's 1e-7 lies
# up to about 1e-4 relative above the converged deviance, by amounts that differ between nearby
# points. NA when the fit cannot say: not a glmer fit whose fixed effects were optimised with
# the variances (nAGQ = 0), a deviance function that does not reproduce the fit's
# log-likelihood at theta (maihda_lme4_distance_with(); as for cs() and ar1(), whose deviance
# function takes other parameters than theta), a variance parameter of a fit measured in theta
# as fitted within a step of its bound, or a Hessian that is not positive definite.
maihda_lme4_stationary_distance <- function(model) {
  if (!inherits(model, "glmerMod") ||
      !isTRUE(tryCatch(model@devcomp$dims[["nAGQ"]] >= 1, error = function(e) FALSE))) {
    return(NA_real_)
  }
  # lme4 maps vectors of a fit into the deviance function it rebuilds from it and writes
  # into some of them at every evaluation (the covariance factor; an offset given as an
  # argument), so the function is rebuilt from a copy and the fit is never touched.
  deviance <- tryCatch(lme4::getME(maihda_lme4_detached_copy(model), "devfun"),
                       error = function(e) NULL)
  if (!is.function(deviance)) {
    return(NA_real_)
  }
  environment(deviance)$tolPwrss <- 1e-10
  tryCatch(maihda_lme4_distance_with(model, deviance), error = function(e) NA_real_)
}

# A copy of the merMod `model` that shares no memory with it, for
# maihda_lme4_stationary_distance(). The call and the formulas of its model frame are
# made to carry no environment of the fit, which may hold whatever the frame the fit was
# made in held; lme4 rebuilds the deviance function from the frame and the fitted
# matrices alone.
maihda_lme4_detached_copy <- function(model) {
  frame <- model@frame
  for (a in c("terms", "formula")) {
    formula <- attr(frame, a)
    if (inherits(formula, "formula")) {
      environment(formula) <- baseenv()
      attr(frame, a) <- formula
    }
  }
  model@frame <- frame
  model@call <- call("glmer")
  unserialize(serialize(model, NULL))
}

# The variance parameters the deviance function of the lme4 fit `model` takes, at the fit
# (lme4::getME(, "par")): theta, except for a block lme4 holds in other parameters, as cs() and
# ar1() hold a correlation among theirs. theta where lme4 does not report them.
maihda_lme4_parameters <- function(model) {
  par <- tryCatch(unname(lme4::getME(model, "par")), error = function(e) NULL)
  if (is.numeric(par) && length(par) == length(lme4::getME(model, "lower"))) {
    par
  } else {
    unname(lme4::getME(model, "theta"))
  }
}

# A glmer or lmer fit is at a boundary trap when the deviance falls by more than this across
# the bound in maihda_lme4_boundary_traps(). Measured by the reflection of the entries
# below, 0 of 631 growth fits at the maximum and 164 of 250 more than 0.01 below it fell by
# more (Poisson and Bernoulli growth designs), and of cross-sectional lmer fits stopped at
# such a bound, 0 of 15 within 0.01 of the REML optimum and 56 of 68 more than 0.01 above
# it; measured by the larger of that fall and the fall along the first-order direction
# (maihda_lme4_column_drop()), 0 of 8 of lme4's own glmer fits at the maximum and 66 of 70
# more than 0.01 below it (60 by the reflection alone), on cross-sectional blocks of two to
# four terms and quadratic growth blocks. Measured by the largest of those falls at steps of
# 0.001, 0.01 and 0.1 and the fall of a Newton step in the block
# (maihda_lme4_block_newton_fall()), 296 of 298 fits stopped at such a bound more than 0.01
# below the maximum fell by more (213 by the two falls at 0.001 alone), most of the
# difference with a slope covariate in large units, and none of 30 fits at the maximum, on
# cross-sectional lmer and glmer designs with age in years, an income or a covariate in
# thousands, and glmer growth in days. A fit within 0.0005 of the maximum (or of the REML
# optimum) cannot fall by more: no step across the bound gains more than the fit is short of
# it.
.maihda_lme4_trap_drop <- 1e-3

# Every column of an lme4 fit's random-effect Cholesky factors that has entries below its
# diagonal, in the order of theta (each block's lower triangle by column): the block's
# name, the column's term, the theta index of the diagonal entry and the indices of the
# entries below it.
maihda_lme4_theta_columns <- function(cnms) {
  out <- list()
  pos <- 0L
  for (b in seq_along(cnms)) {
    q <- length(cnms[[b]])
    for (j in seq_len(q)) {
      idx <- pos + seq_len(q - j + 1L)
      if (length(idx) > 1L) {
        out[[length(out) + 1L]] <- list(block = names(cnms)[b], term = cnms[[b]][j],
                                        index = idx[1L], below = idx[-1L])
      }
      pos <- pos + length(idx)
    }
  }
  out
}

# The term names of the random-effect block of an lme4 fit whose Cholesky factor holds
# theta index `index` (`cnms`: lme4::getME(, "cnms"), whose names can repeat).
maihda_lme4_block_terms <- function(cnms, index) {
  ends <- cumsum(lengths(cnms) * (lengths(cnms) + 1) / 2)
  cnms[[which(index <= ends)[1L]]]
}

# The columns of maihda_lme4_theta_columns() that sit where a boundary trap can: the
# diagonal entry at the bound of 0 (below `entry_tol`) and an entry below it not 0. None
# when theta does not hold a full Cholesky factor per block, as for lme4's structured
# covariance terms such as diag().
maihda_lme4_trap_columns <- function(theta, cnms, entry_tol = 1e-4) {
  if (length(theta) != sum(lengths(cnms) * (lengths(cnms) + 1) / 2)) {
    return(list())
  }
  Filter(function(cl) abs(theta[cl$index]) < entry_tol && any(theta[cl$below] != 0),
         maihda_lme4_theta_columns(cnms))
}

# `theta` with each column whose diagonal entry has a theta index in `index` taken to the
# other side of its bound: the diagonal entry set to `value`, the entries below negated.
maihda_lme4_mirror_theta <- function(theta, cnms, index, value) {
  for (cl in maihda_lme4_theta_columns(cnms)) {
    if (cl$index %in% index) {
      theta[cl$index] <- value
      theta[cl$below] <- -theta[cl$below]
    }
  }
  theta
}

# A lower-triangular M with M M' = S for a symmetric positive semi-definite S: Cholesky
# without pivoting, a column whose pivot is not positive (relative to the largest diagonal
# entry) left at 0.
maihda_lower_chol_psd <- function(S) {
  n <- nrow(S)
  M <- matrix(0, n, n)
  tiny <- 1e-12 * max(abs(diag(S)), .Machine$double.xmin)
  for (j in seq_len(n)) {
    k <- seq_len(j - 1L)
    d <- S[j, j] - sum(M[j, k]^2)
    if (d <= tiny) {
      next
    }
    M[j, j] <- sqrt(d)
    i <- seq.int(j + 1L, length.out = n - j)
    M[i, j] <- (S[i, j] - drop(M[i, k, drop = FALSE] %*% M[j, k])) / M[j, j]
  }
  M
}

# `theta` with the column whose diagonal entry has theta index `index` rebuilt from the
# vector `q` (|q| <= 1): the diagonal entry set to `value`, the entries below set to R q and
# the columns after it to a lower factor of R R' - (R q)(R q)' (maihda_lower_chol_psd()),
# with R the block's rows below that column, from that column on. With the diagonal entry
# at 0 every unit q gives the same covariance matrix, as every re-factoring L Q of the block
# with Q orthogonal does; moving the diagonal entry off 0 then changes that term's
# covariances with the later terms in the direction R q. q = (-1, 0, ...) is the reflection
# of maihda_lme4_mirror_theta(). A unit q in the span of R's rows leaves R R' - (R q)(R q)'
# singular; a shorter q does not.
maihda_lme4_refactor_theta <- function(theta, cnms, index, q, value) {
  sizes <- lengths(cnms) * (lengths(cnms) + 1) / 2
  b <- which(index <= cumsum(sizes))[1L]
  n <- length(cnms[[b]])
  at <- sum(sizes[seq_len(b - 1L)]) + seq_len(sizes[b])
  L <- matrix(0, n, n)
  L[lower.tri(L, diag = TRUE)] <- theta[at]
  # The block's diagonal entries sit at 1, 1 + n, 1 + n + (n - 1), ... of its entries.
  j <- match(index - at[1L] + 1L, cumsum(c(1L, rev(seq_len(n))[-n])))
  rows <- seq.int(j + 1L, length.out = n - j)
  R <- L[rows, j:n, drop = FALSE]
  m <- drop(R %*% q)
  L[j, j] <- value
  L[rows, j] <- m
  L[rows, rows] <- maihda_lower_chol_psd(tcrossprod(R) - tcrossprod(m))
  theta[at] <- L[lower.tri(L, diag = TRUE)]
  theta
}

# `theta` with the column whose diagonal entry has theta index `index` (at its bound of 0)
# taken across the bound to diagonal entry `value` along the direction in which
# `deviance`, a function of theta, falls fastest at first order: q = -fraction * h / |h|
# (maihda_lme4_refactor_theta()), h_i the central difference of `deviance` between q = e_i
# and q = -e_i with the diagonal entry at `step`, two evaluations per entry of the column.
# `fraction` is the share of the length the block allows; at 1 the later terms' block is
# left singular. For a column with one entry below this is the reflection's side whenever
# the likelihood rises across the bound at all; with two or more it can be any direction.
# NULL when a difference is not finite or all are 0.
maihda_lme4_first_order_theta <- function(theta, cnms, index, value, deviance, step = 1e-3,
                                          fraction = 1) {
  col <- Filter(function(cl) cl$index == index, maihda_lme4_theta_columns(cnms))
  if (length(col) != 1L) {
    return(NULL)
  }
  k <- length(col[[1L]]$below) + 1L
  h <- vapply(seq_len(k), function(i) {
    e <- numeric(k)
    e[i] <- 1
    (deviance(maihda_lme4_refactor_theta(theta, cnms, index, e, step)) -
       deviance(maihda_lme4_refactor_theta(theta, cnms, index, -e, step))) / (2 * step)
  }, numeric(1))
  if (!all(is.finite(h)) || all(h == 0)) {
    return(NULL)
  }
  maihda_lme4_refactor_theta(theta, cnms, index, -fraction * h / sqrt(sum(h^2)), value)
}

# The deviance of the glmer or lmer fit `model` as a function of its variance parameters
# theta: -2 log-likelihood at its fixed effects for a glmer fit; for an lmer fit, whose
# deviance function takes theta alone with the fixed effects profiled out, its REML
# criterion (the deviance when fitted by maximum likelihood). NA where it cannot be
# evaluated. Rebuilt from a copy: lme4 writes into vectors the deviance function shares
# with the fit. A glmer fit's function starts its penalised least squares from the same point
# at every evaluation and runs them to a relative tolerance of 1e-10, as that of
# maihda_lme4_stationary_distance() does. NULL when it cannot be built or does not give the
# fit's own criterion at its estimates: for an lmer fit its REML criterion (deviance) within
# 1e-5 relative; for a glmer fit the function at theta within 1e-5 relative of the function at
# the fit's own variance parameters (maihda_lme4_parameters()), and that within 1e-3 relative of
# lme4's -2 log-likelihood, which comes from the last step of lme4's own penalised least squares.
maihda_lme4_theta_deviance <- function(model) {
  deviance <- tryCatch(lme4::getME(maihda_lme4_detached_copy(model), "devfun"),
                       error = function(e) NULL)
  if (!is.function(deviance)) {
    return(NULL)
  }
  lmm <- inherits(model, "lmerMod")
  if (!lmm) {
    environment(deviance)$tolPwrss <- 1e-10
  }
  beta <- if (lmm) NULL else unname(lme4::fixef(model))
  at <- function(th) tryCatch(deviance(c(unname(th), beta)), error = function(e) NA_real_)
  d0 <- at(lme4::getME(model, "theta"))
  if (lmm) {
    target <- maihda_lmer_criterion(model)
    if (!is.finite(d0) || abs(d0 - target) > 1e-5 * max(1, abs(target))) {
      return(NULL)
    }
    return(at)
  }
  own <- at(maihda_lme4_parameters(model))
  target <- -2 * as.numeric(stats::logLik(model))
  if (!is.finite(d0) || !is.finite(own) || abs(d0 - own) > 1e-5 * max(1, abs(own)) ||
      abs(own - target) > 1e-3 * max(1, abs(target))) {
    return(NULL)
  }
  at
}

# The boundary traps of a glmer or lmer fit: columns of its random-effect Cholesky factors
# whose diagonal entry is at the bound of 0 (below `entry_tol`) while an entry below it is
# not, such as a growth block's intercept SD at 0 beside a non-zero intercept-slope entry.
# The covariance matrix there is the same for every re-factoring of the block's rows below
# that column (maihda_lme4_refactor_theta()); moving the diagonal entry off 0 changes the
# covariances of that term with the later ones to first order, in a direction that
# depends on the factoring, so unless the likelihood is flat in them it rises in some
# direction, which lme4's optimisers cannot reach across the bound. With one later term
# the directions are the two signs of its covariance; with two or more they are many, and
# the reflection of the entries below can miss the one where the likelihood rises. glmer's
# first stage (nAGQ = 0) often stops a fit there and the second stops with it; lmer stops
# a block with a slope there too. Each fall is of the deviance (maihda_lme4_theta_deviance():
# for an lmer fit its REML criterion) from the fit, positive where the likelihood rises
# (.maihda_lme4_trap_drop says how much counts). `reflected` is the largest fall across the
# bound by the reflection with the diagonal entry at each of `step`, `across` the largest by
# the reflection or along the direction in which the deviance falls fastest at first order
# (maihda_lme4_column_falls()), and `drop` the larger of `across` and the fall of a Newton
# step in the block's entries with its terms centred and scaled
# (maihda_lme4_block_newton_fall()). A fixed step of 0.001 can be far too long: next to the
# entries of a slope on age in years, an income or a covariate in thousands the deviance
# falls only over a much shorter step and has risen above the fit's by 0.001. And the fall
# along one column's entries can be small where the likelihood rises by much more as the
# block's other entries move with them. The Newton step is taken in units that do not depend
# on the covariates' and lets every entry of the block move. A deviance that falls only
# further across (a saddle, where it falls with the square of the step) is left to the steps
# of 0.01 and 0.1. Where the blocks cannot be re-expressed (maihda_lmer_block_scales() NULL)
# only the falls at the steps count. A slope's entry can lie below `entry_tol` at its
# natural size, with its covariate in large units; `at_bound` says whether the column is at
# its bound in units that do not depend on its term's (maihda_lme4_column_at_bound()). A
# data frame with a row per such column (block, term, index of the diagonal entry in theta,
# drop, across, reflected, at_bound, the number of terms of the block); no rows for a fit
# with none, or that is neither an lmer fit nor a glmer fit with its fixed effects among the
# optimised parameters (nAGQ 0); the falls NA when the deviance function does not reproduce
# the fit's criterion.
maihda_lme4_boundary_traps <- function(model, entry_tol = 1e-4, step = c(1e-3, 0.01, 0.1)) {
  none <- data.frame(block = character(0), term = character(0), index = integer(0),
                     drop = numeric(0), across = numeric(0), reflected = numeric(0),
                     at_bound = logical(0), n_terms = integer(0), stringsAsFactors = FALSE)
  lmm <- inherits(model, "lmerMod")
  if (!lmm && (!inherits(model, "glmerMod") ||
      !isTRUE(tryCatch(model@devcomp$dims[["nAGQ"]] >= 1, error = function(e) FALSE)))) {
    return(none)
  }
  theta <- lme4::getME(model, "theta")
  cnms <- lme4::getME(model, "cnms")
  cols <- maihda_lme4_trap_columns(theta, cnms, entry_tol)
  if (!length(cols)) {
    return(none)
  }
  scales <- maihda_lmer_block_scales(maihda_lme4_block_columns(model), cnms)
  out <- data.frame(block = vapply(cols, `[[`, character(1), "block"),
                    term = vapply(cols, `[[`, character(1), "term"),
                    index = vapply(cols, `[[`, integer(1), "index"),
                    drop = NA_real_, across = NA_real_, reflected = NA_real_,
                    stringsAsFactors = FALSE)
  out$at_bound <- vapply(out$index, function(i) {
    maihda_lme4_column_at_bound(theta, cnms, i, scales)
  }, logical(1))
  out$n_terms <- unname(lengths(cnms)[out$block])
  at <- maihda_lme4_theta_deviance(model)
  if (is.null(at)) {
    return(out)
  }
  largest <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)
  falls <- lapply(out$index, function(i) {
    vapply(step, function(s) maihda_lme4_column_falls(theta, cnms, i, at, s), numeric(2))
  })
  out$reflected <- vapply(falls, function(f) largest(f["reflection", ]), numeric(1))
  out$across <- vapply(falls, largest, numeric(1))
  out$drop <- out$across
  if (is.null(scales)) {
    return(out)
  }
  ends <- cumsum(lengths(cnms) * (lengths(cnms) + 1) / 2)
  blocks <- vapply(out$index, function(i) which(i <= ends)[1L], integer(1))
  for (b in unique(blocks)) {
    fall <- tryCatch(maihda_lme4_block_newton_fall(theta, cnms, b, at, scales),
                     error = function(e) NA_real_)
    if (!is.na(fall)) {
      out$drop[blocks == b] <- pmax(out$drop[blocks == b], fall, na.rm = TRUE)
    }
  }
  out
}

# The fall of `deviance` (a function of theta) from `theta` along a Newton step in the entries
# of random-effect block `block`, its terms re-expressed by the block's matrix in `scales`
# (one per block, from maihda_lmer_block_scales()), the other blocks held: the gradient and
# Hessian of the deviance in the re-expressed entries by maihda_central_derivatives(), the
# step taken with the Hessian's eigenvalues replaced by their absolute values, and the fall
# the largest of those at the step and at its halvings down to 2^-20 of it. The deviance
# depends on theta through the blocks' covariance matrices alone, which exist on either side
# of a bound, so the step may take a diagonal entry across one. A block with a diagonal entry
# at its bound has a covariance matrix of lower rank; re-expressed, its zero diagonal entry
# usually falls in the last column, beside no entry below. NA when the deviance or a
# derivative is not finite or the Hessian is 0.
maihda_lme4_block_newton_fall <- function(theta, cnms, block, deviance, scales) {
  sizes <- lengths(cnms) * (lengths(cnms) + 1) / 2
  at <- sum(sizes[seq_len(block - 1L)]) + seq_len(sizes[block])
  Ts <- lapply(seq_along(cnms), function(k) {
    if (k == block) scales[[k]] else diag(1, length(cnms[[k]]))
  })
  phi <- maihda_lmer_transform_theta(theta, cnms, lapply(Ts, solve))
  if (is.null(phi)) {
    return(NA_real_)
  }
  f <- function(p) {
    x <- phi
    x[at] <- p
    deviance(maihda_lmer_transform_theta(x, cnms, Ts))
  }
  p0 <- phi[at]
  f0 <- f(p0)
  if (!is.finite(f0)) {
    return(NA_real_)
  }
  d <- maihda_central_derivatives(f, p0, fx = f0)
  if (!all(is.finite(d$gradient)) || !all(is.finite(d$hessian))) {
    return(NA_real_)
  }
  e <- eigen(d$hessian, symmetric = TRUE)
  size <- max(abs(e$values))
  if (!is.finite(size) || size == 0) {
    return(NA_real_)
  }
  newton <- -drop(e$vectors %*% (drop(crossprod(e$vectors, d$gradient)) /
                                   pmax(abs(e$values), 1e-8 * size)))
  falls <- vapply(2^-(0:20), function(a) f0 - f(p0 + a * newton), numeric(1))
  if (all(is.na(falls))) NA_real_ else max(falls, na.rm = TRUE)
}

# Whether the column of a random-effect Cholesky factor whose diagonal entry has theta index
# `index` is at its bound in units that do not depend on its term's: a later column when that
# entry carries no more than 1e-4 of its term's variance (the sum of squares of the term's row
# of the block's factor), the block's first column when the entry times its term's scale is
# below lme4's 1e-4 (1 for an intercept; in a block without one the root mean square of the
# term's column, from the block's matrix in `scales`, maihda_lmer_block_scales(); 1 without
# `scales`). With a covariate in large units, as a covariate in thousands is, a slope's entry
# lies below lme4's 1e-4 at its natural size.
maihda_lme4_column_at_bound <- function(theta, cnms, index, scales = NULL) {
  sizes <- lengths(cnms) * (lengths(cnms) + 1) / 2
  b <- which(index <= cumsum(sizes))[1L]
  n <- length(cnms[[b]])
  at <- sum(sizes[seq_len(b - 1L)]) + seq_len(sizes[b])
  L <- matrix(0, n, n)
  L[lower.tri(L, diag = TRUE)] <- theta[at]
  j <- match(index - at[1L] + 1L, cumsum(c(1L, rev(seq_len(n))[-n])))
  if (j > 1L) {
    return(L[j, j]^2 <= 1e-4 * sum(L[j, seq_len(j)]^2))
  }
  scale <- if (is.null(scales)) 1 else 1 / scales[[b]][1L, 1L]
  abs(L[1L, 1L]) * scale < 1e-4
}

# The fall of `deviance` (a function of theta) across the bound of the column whose
# diagonal entry has theta index `index`, with that entry at `step`: the larger of the falls
# along the first-order direction (maihda_lme4_first_order_theta()) and by the reflection
# (maihda_lme4_mirror_theta()), from maihda_lme4_column_falls(). The first-order direction at
# its full length can overshoot where the deviance curves fast in it, as with a covariate in
# large units, and the reflection can then fall further. NA when neither can be evaluated.
maihda_lme4_column_drop <- function(theta, cnms, index, deviance, step = 1e-3) {
  falls <- maihda_lme4_column_falls(theta, cnms, index, deviance, step)
  if (all(is.na(falls))) NA_real_ else max(falls, na.rm = TRUE)
}

# The two falls of maihda_lme4_column_drop(), by the reflection and along the first-order
# direction (named so), each NA where it cannot be evaluated.
maihda_lme4_column_falls <- function(theta, cnms, index, deviance, step = 1e-3) {
  d0 <- deviance(theta)
  across <- maihda_lme4_first_order_theta(theta, cnms, index, step, deviance, step)
  c(reflection = d0 - deviance(maihda_lme4_mirror_theta(theta, cnms, index, step)),
    first_order = if (is.null(across)) NA_real_ else d0 - deviance(across))
}

# The record's sentence for a boundary trap (a row of maihda_lme4_boundary_traps()): with
# `terms`, the block's term names in order, that of any block; without them, that of a
# growth block with `n_terms` terms (its intercept column, or the linear one of a curve).
# `shown` says what showed the likelihood rising: "reflection", the reflection across the
# bound, which for one later term is the sign of their covariance reversed; "across", a step
# across the bound along the first-order direction, a direction of the term's covariances
# that need not reverse their signs; "newton", only the Newton step in the block's entries,
# which moves its other variances and covariances as well. "interior" is for a column that
# is not at its bound (maihda_lme4_column_at_bound()): the sentence names no bound.
maihda_lme4_trap_message <- function(block, term, n_terms, terms = NULL, shown = "reflection") {
  if (identical(shown, "interior")) {
    return(sprintf(paste0("The '%s' block is not at the maximum: the likelihood still rises as ",
                          "its variances and covariances move."), block))
  }
  tail <- paste0(": the fit stopped at a bound of lme4's parametrisation, not at the maximum.")
  moved <- "and the likelihood still rises as the block's variances and covariances move"
  at <- match(term, terms)
  if (!is.na(at) && at < length(terms)) {
    named <- function(x) ifelse(x == "(Intercept)", "the intercept", x)
    later <- terms[-seq_len(at)]
    rises <- if (identical(shown, "newton")) {
      moved
    } else if (length(later) > 1 || identical(shown, "across")) {
      sprintf(paste0("where the likelihood still rises when that variance and its ",
                     "%s with %s move off zero"),
              if (length(later) > 1) "covariances" else "covariance", maihda_and_list(named(later)))
    } else {
      sprintf("where the likelihood still rises with the sign of its covariance with %s reversed",
              named(later))
    }
    if (at == 1L) {
      what <- if (identical(term, "(Intercept)")) {
        sprintf("The intercept variance of the '%s' block", block)
      } else {
        sprintf("The variance of %s in the '%s' block", term, block)
      }
      return(paste0(what, " is at zero, ", rises, tail))
    }
    # A later column at its bound: what is left of that term's variance after the terms
    # before it is zero, not its variance.
    return(sprintf("In the '%s' block the variance of %s left after %s is zero, %s%s", block,
                   term, maihda_and_list(named(terms[seq_len(at - 1L)])), rises, tail))
  }
  if (identical(term, "(Intercept)")) {
    rises <- if (identical(shown, "newton")) {
      moved
    } else if (n_terms > 2) {
      paste0("where the likelihood still rises when that variance and its covariances with the ",
             "time terms move off zero")
    } else if (identical(shown, "across")) {
      paste0("where the likelihood still rises when that variance and its covariance with the ",
             "slope move off zero")
    } else {
      "where the likelihood still rises with the sign of its covariance with the slope reversed"
    }
    return(sprintf("The intercept variance of the '%s' block is at zero, %s%s", block, rises,
                   tail))
  }
  # A later column at its bound: that term is a multiple of the earlier ones, not zero.
  rises <- if (identical(shown, "newton")) {
    moved
  } else if (identical(shown, "across")) {
    paste0("where the likelihood still rises when what is left of its variance and its ",
           "covariance with the curvature move off zero")
  } else {
    paste0("where the likelihood still rises with the sign of its covariance with the ",
           "curvature reversed")
  }
  sprintf("In the '%s' block the slope is perfectly correlated with the intercept, %s%s", block,
          rises, tail)
}

# The work of maihda_lme4_stationary_distance(), with `deviance` the fit's deviance as a
# function of its variance parameters and fixed effects (lme4::getME(, "devfun")). NA when the
# deviance at the fit's estimates re-expressed and carried back differs from `deviance` at the
# fit's own variance parameters (maihda_lme4_parameters()) and fixed effects by more than 1e-5
# relative, as it does for a block whose function takes other parameters than theta, or that
# differs from lme4's -2 log-likelihood by more than 1e-3 relative (a function that is not the
# fit's, such as one rebuilt without its offset or weights). lme4's -2 log-likelihood comes
# from the last step of its own penalised least squares and before lme4 2.1-0 can lie more than
# 1e-5 relative from the deviance function at the same estimates.
maihda_lme4_distance_with <- function(model, deviance) {
  if (!isTRUE(model@devcomp$dims[["nAGQ"]] >= 1)) {
    return(NA_real_)
  }
  beta <- lme4::fixef(model)
  X <- lme4::getME(model, "X")
  if (length(beta) == 0L || ncol(X) != length(beta)) {
    return(NA_real_)
  }
  A <- maihda_centre_scale_map(X)
  theta <- maihda_lme4_reexpressed_theta(model)
  k <- length(theta$at)
  f <- function(p) deviance(c(theta$as_fitted(p[seq_len(k)]), drop(A %*% p[-seq_len(k)])))
  at <- c(theta$at, solve(A, beta))
  f_at <- f(at)
  if (!maihda_lme4_reproduces_fit(model, deviance, f_at)) {
    return(NA_real_)
  }
  lower <- c(theta$lower, rep(-Inf, length(beta)))
  maihda_newton_distance(maihda_central_derivatives(f, at, lower = lower, fx = f_at))
}

# The variance parameters of the lme4 fit `model` in the terms its derivatives are taken in, as
# a list: `at`, theta with each random-effect block's terms re-expressed
# (maihda_lmer_block_scales()); `as_fitted`, which carries such parameters back to theta; and
# `lower`, their bounds, none. theta as fitted, kept on its side of the bounds, when a block is
# held as neither a full Cholesky factor nor a diagonal.
maihda_lme4_reexpressed_theta <- function(model) {
  theta <- lme4::getME(model, "theta")
  lower <- lme4::getME(model, "lower")
  cnms <- lme4::getME(model, "cnms")
  diagonal <- maihda_lme4_diagonal_blocks(cnms, lower)
  values <- maihda_lme4_block_columns(model)
  scales <- if (!is.null(diagonal)) maihda_lmer_block_scales(values, cnms, diagonal)
  phi <- if (!is.null(scales)) {
    maihda_lmer_transform_theta(theta, cnms, lapply(scales, solve), diagonal)
  }
  if (is.null(phi)) {
    return(list(at = theta, as_fitted = function(p) p, lower = lower))
  }
  list(at = phi,
       as_fitted = function(p) maihda_lmer_transform_theta(p, cnms, scales, diagonal),
       lower = rep(-Inf, length(phi)))
}

# Whether `deviance`, a deviance function for the glmer fit `model`, is the fit's own, and `f_at`
# its value at the fit's estimates re-expressed and carried back: within 1e-5 relative of its
# value at the estimates as fitted, which lies within 1e-3 relative of lme4's -2 log-likelihood.
maihda_lme4_reproduces_fit <- function(model, deviance, f_at) {
  own <- deviance(c(maihda_lme4_parameters(model), unname(lme4::fixef(model))))
  target <- -2 * as.numeric(stats::logLik(model))
  is.finite(f_at) && is.finite(own) && abs(f_at - own) <= 1e-5 * max(1, abs(own)) &&
    abs(own - target) <= 1e-3 * max(1, abs(target))
}

# sqrt(g' H^-1 g / 2) for `d`, the gradient g and Hessian H of a deviance from
# maihda_central_derivatives(): the distance in standard errors from the stationary point
# of the deviance's quadratic at the fit. NA without derivatives, with a value that is not
# finite, or with a Hessian that is not positive definite.
maihda_newton_distance <- function(d) {
  if (is.null(d) || !all(is.finite(d$gradient)) || !all(is.finite(d$hessian))) {
    return(NA_real_)
  }
  curvature <- eigen(d$hessian, symmetric = TRUE, only.values = TRUE)$values
  if (!all(is.finite(curvature)) || min(curvature) <= 0) {
    return(NA_real_)
  }
  squared <- sum(d$gradient * solve(d$hessian, d$gradient)) / 2
  if (is.finite(squared) && squared >= 0) sqrt(squared) else NA_real_
}

# lme4 takes a glmer fit's standard errors from the second derivatives of its deviance, by
# central differences with this step in every parameter, whatever the units of the covariates.
.maihda_lme4_derivative_step <- 1e-4

# The largest error, relative to the information on the fixed effects, that those differences
# may have (maihda_glmer_step_error()) for lme4's standard errors to stand.
.maihda_glmer_step_tolerance <- 0.01

# The standard errors of the fixed effects of the lme4 fit `model`, in the order of
# lme4::fixef(): those of its vcov(), except for a glmer fit whose covariates lme4's derivatives
# do not suit (maihda_glmer_step_unsuited()). That fit's come from the same derivatives taken
# with steps that do (maihda_glmer_vcov()) and, where they give no covariance matrix, from
# lme4's formula without derivatives (vcov(, use.hessian = FALSE)), which `warn` says.
maihda_fixef_se <- function(model, warn = TRUE) {
  if (!maihda_glmer_step_unsuited(model)) {
    return(sqrt(diag(as.matrix(stats::vcov(model)))))
  }
  V <- tryCatch(maihda_glmer_vcov(model), error = maihda_no_refit)
  if (is.null(V)) {
    if (warn) {
      warning("The standard errors of the fixed effects are approximate: the second ",
              "derivatives of the likelihood give none at this fit, so they come from lme4's ",
              "formula without derivatives, vcov(fit$model, use.hessian = FALSE).",
              call. = FALSE)
    }
    V <- stats::sigma(model)^2 * as.matrix(model@pp$unsc())
  }
  stats::setNames(sqrt(diag(V)), names(lme4::fixef(model)))
}

# Whether the standard errors lme4's vcov() gives the fixed effects of the lme4 fit `model` come
# from derivatives whose step does not suit its covariates. FALSE where vcov() uses none: for an
# lmer fit, and for a glmer fit without derivatives in the fixed effects (nAGQ = 0 or
# calc.derivs = FALSE and, from lme4 2.0 on, a singular fit or one of 10,000 rows).
maihda_glmer_step_unsuited <- function(model) {
  if (!maihda_glmer_quadrature(model)) {
    return(FALSE)
  }
  hessian <- model@optinfo$derivs$Hessian
  if (is.null(hessian) || nrow(hessian) <= length(maihda_lme4_parameters(model))) {
    return(FALSE)
  }
  error <- tryCatch(maihda_glmer_step_error(model),
                    error = function(e) maihda_no_refit(e, NA_real_))
  isTRUE(error > .maihda_glmer_step_tolerance)
}

# How far off the information on the fixed effects of the glmer fit `model` can be that vcov()
# takes from lme4's second derivatives of the deviance, relative to it, in the direction where
# it is worst. A central difference with step h misses the next term of the deviance's
# expansion, its fourth derivatives times h^2 / 12 (h^2 / 6 for a mixed one). For the fixed
# effects and under a logit or log link these are at most sum(w * x^4) for the rows' working
# weights w, where the information is sum(w * x^2): large for a covariate in large units, and
# for one far from zero, such as a calendar year, whose information is what is left of that sum
# beside the intercept. And the deviance is computed to about 1e-14 of its size (its penalised
# least squares stop at a tolerance), an error the difference divides by h^2: large for a
# covariate in small units. What the variance parameters take from that information has an
# error of its own (maihda_glmer_mixed_error()).
maihda_glmer_step_error <- function(model, step = .maihda_lme4_derivative_step) {
  X <- unname(lme4::getME(model, "X"))
  B <- maihda_glmer_directions(model)
  missed <- mean(maihda_fit_rows_weights(model, "working")) * crossprod(X^3, X)
  missed <- (missed + t(missed)) / 6
  diag(missed) <- diag(missed) / 4
  noise <- 1e-14 * abs(2 * as.numeric(stats::logLik(model)))
  step^2 * norm(crossprod(B, missed %*% B), "2") + noise / step^2 * sum(B^2) +
    maihda_glmer_mixed_error(model, B, step)
}

# The part of maihda_glmer_step_error() in the mixed derivatives, those in a variance parameter
# and a coefficient, for `B` the fixed effects' directions. The deviance's derivative in a
# variance parameter is a square of the random effects' scores Z'(y - mu). Its third derivative
# in a coefficient, of which the difference misses h^2 / 6, is therefore led by the product of
# the scores' first and second derivatives, both sums over the rows of a group (the second
# taken at its largest under a logit or log link), and grows with the square of the groups'
# information: in data aggregated over many thousands of events, with little variance between
# the strata, lme4's mixed derivatives can be several times the right ones, or have the other
# sign, where those in the fixed effects are right. The information that the variances leave is
# 1 - r^2 for mixed derivatives of size r relative to both blocks, so an error e in them moves
# it by up to 2 * r * e + e^2. Zero where lme4's second derivatives in the variance parameters
# are not positive definite, and for a block it holds in other parameters than its Cholesky
# factor (cs(), ar1()).
maihda_glmer_mixed_error <- function(model, B, step) {
  own <- seq_along(maihda_lme4_parameters(model))
  hessian <- model@optinfo$derivs$Hessian
  R <- tryCatch(chol(2 * hessian[own, own, drop = FALSE]), error = function(e) NULL)
  if (is.null(R) || !all(is.finite(hessian)) ||
      is.null(maihda_lme4_diagonal_blocks(lme4::getME(model, "cnms"),
                                          lme4::getME(model, "lower")))) {
    return(0)
  }
  X <- unname(lme4::getME(model, "X"))
  Zt <- lme4::getME(model, "Zt")
  Lambdat <- lme4::getME(model, "Lambdat")
  Lind <- lme4::getME(model, "Lind")
  w <- maihda_fit_rows_weights(model, "working")
  U <- Lambdat %*% Zt
  inner <- Matrix::Diagonal(nrow(U)) + Matrix::tcrossprod(U %*% Matrix::Diagonal(x = sqrt(w)))
  # A change of the linear predictor less what the random effects take up of it.
  left <- function(v) v - as.matrix(Matrix::crossprod(U, Matrix::solve(inner, U %*% (w * v))))
  x <- left(X)
  first <- Zt %*% (w * x)
  second <- Zt %*% (w * left(x^2))
  missed <- vapply(own, function(k) {
    turned <- Lambdat
    turned@x <- as.numeric(Lind == k)
    Matrix::colSums((turned %*% first) * (Lambdat %*% second) +
                      (Lambdat %*% first) * (turned %*% second))
  }, numeric(ncol(X)))
  size <- function(mixed) norm(backsolve(R, mixed %*% B, transpose = TRUE), "2")
  r <- size(hessian[own, -own, drop = FALSE])
  e <- step^2 * size(matrix(missed, nrow = length(own), byrow = TRUE))
  2 * r * e + e^2
}

# The fixed effects' directions in the design of the glmer fit `model`: the matrix B with
# B' M B = I for M the information on the fixed effects, the random effects integrated out at
# the fitted variances, if every row had the mean of the rows' working weights. A step of s
# along a column of B moves the fixed effects by about s standard errors. With the rows' own
# weights (lme4's RX, taken where M has no Cholesky factor) a factor level without events would
# have next to no information, whatever the units of the covariates.
maihda_glmer_directions <- function(model) {
  X <- unname(lme4::getME(model, "X"))
  w <- mean(maihda_fit_rows_weights(model, "working"))
  U <- lme4::getME(model, "Lambdat") %*% lme4::getME(model, "Zt")
  UX <- as.matrix(U %*% X)
  inner <- Matrix::Diagonal(nrow(U)) + w * Matrix::tcrossprod(U)
  M <- w * crossprod(X) - w^2 * crossprod(UX, as.matrix(Matrix::solve(inner, UX)))
  R <- tryCatch(chol(M), error = function(e) lme4::getME(model, "RX"))
  backsolve(R, diag(ncol(X)))
}

# The covariance matrix of the fixed effects of the glmer fit `model` as lme4's vcov() has it,
# twice their block of the inverse Hessian of the deviance in the variance parameters and the
# fixed effects, with steps that suit the covariates: 0.01 standard errors along each of the
# design's directions (maihda_glmer_directions()), the random-effect blocks' terms re-expressed
# and the deviance function that of maihda_lme4_stationary_distance(). NULL when that function
# is not the fit's (maihda_lme4_reproduces_fit()), a variance parameter kept on its side of a
# bound lies within a step of it, or, as for lme4, the block is not positive definite.
maihda_glmer_vcov <- function(model) {
  # The copy rebuilds its response, whose warnings were given when the model was fitted.
  deviance <- suppressWarnings(lme4::getME(maihda_lme4_detached_copy(model), "devfun"))
  environment(deviance)$tolPwrss <- 1e-10
  theta <- maihda_lme4_reexpressed_theta(model)
  beta <- unname(lme4::fixef(model))
  k <- length(theta$at)
  step <- .maihda_lme4_derivative_step
  A <- maihda_glmer_directions(model) * (0.01 / step)
  f <- function(p) deviance(c(theta$as_fitted(p[seq_len(k)]), beta + drop(A %*% p[-seq_len(k)])))
  at <- c(theta$at, numeric(length(beta)))
  f_at <- f(at)
  if (!maihda_lme4_reproduces_fit(model, deviance, f_at)) {
    return(NULL)
  }
  lower <- c(theta$lower, rep(-Inf, length(beta)))
  d <- maihda_central_derivatives(f, at, lower = lower, step = step, fx = f_at)
  if (is.null(d) || !all(is.finite(d$hessian))) {
    return(NULL)
  }
  V <- 2 * solve(d$hessian)[-seq_len(k), -seq_len(k), drop = FALSE]
  V <- (V + t(V)) / 2
  if (min(eigen(V, symmetric = TRUE, only.values = TRUE)$values) <= 0) {
    return(NULL)
  }
  A %*% V %*% t(A)
}

# How far an lmer fit is from a stationary point of its REML criterion (its deviance when
# fitted by maximum likelihood), in standard errors: sqrt(g' H^-1 g / 2) for the gradient g
# and the Hessian H of the criterion in the variance parameters, the fixed effects and the
# residual variance profiled out as lmer() has them. They are taken by
# maihda_central_derivatives() with each random-effect block's terms centred and scaled
# (maihda_lmer_block_scales()), only scaled in a block held as a diagonal, as for
# diag(1 + x | g) (maihda_lme4_diagonal_blocks()): the same model with its random effects
# re-expressed, whose criterion at a theta is the fit's own deviance function at that theta
# carried back (maihda_lmer_transform_theta()). lme4 takes its checks in theta as the formula
# has it, where a step along a slope's entry moves the random-effect variance of each
# observation by an amount that grows with the square of its covariate, so that for a
# covariate far from zero or in large units, such as a birth year, its checks can fire at the
# optimum itself.
# The criterion depends on theta through the blocks' covariance matrices alone, which exist
# on either side of a variance bound, so the differences may cross one. NA when the fit
# cannot say: not an lmer fit, a block held as neither a full Cholesky factor nor a diagonal
# (cs(), ar1()), a deviance function that does not reproduce the fit's criterion, or a
# Hessian that is not positive definite.
maihda_lmer_stationary_distance <- function(model) {
  if (!inherits(model, "lmerMod")) {
    return(NA_real_)
  }
  # Rebuilt from a copy: lme4 writes into vectors the deviance function shares with the fit.
  deviance <- tryCatch(lme4::getME(maihda_lme4_detached_copy(model), "devfun"),
                       error = maihda_no_refit)
  if (!is.function(deviance)) {
    return(NA_real_)
  }
  tryCatch(maihda_lmer_distance_with(model, deviance),
           error = function(e) maihda_no_refit(e, NA_real_))
}

# The work of maihda_lmer_stationary_distance(), with `deviance` the fit's criterion as a
# function of theta (lme4::getME(, "devfun") of an lmer fit).
maihda_lmer_distance_with <- function(model, deviance) {
  theta <- unname(lme4::getME(model, "theta"))
  cnms <- lme4::getME(model, "cnms")
  diagonal <- maihda_lme4_diagonal_blocks(cnms, lme4::getME(model, "lower"))
  scales <- if (!is.null(diagonal)) {
    maihda_lmer_block_scales(maihda_lme4_block_columns(model), cnms, diagonal)
  }
  if (is.null(scales)) {
    return(NA_real_)
  }
  # theta of the re-expressed blocks, and the criterion as a function of it.
  phi <- maihda_lmer_transform_theta(theta, cnms, lapply(scales, solve), diagonal)
  if (is.null(phi)) {
    return(NA_real_)
  }
  criterion <- function(p) deviance(maihda_lmer_transform_theta(p, cnms, scales, diagonal))
  at <- criterion(phi)
  target <- maihda_lmer_criterion(model)
  if (!is.finite(at) || abs(at - target) > 1e-5 * max(1, abs(target))) {
    return(NA_real_)
  }
  maihda_newton_distance(maihda_central_derivatives(criterion, phi, fx = at))
}

# Which random-effect blocks of an lme4 fit theta holds as a diagonal, as for diag(1 + x | g):
# a logical per block of `cnms`, read from `lower`, the fit's bounds on theta
# (lme4::getME(, "lower")). A block held as a full Cholesky factor has a bound of 0 on each
# diagonal entry and none (-Inf) on the entries below; a diagonal block holds its terms'
# standard deviations, each bounded at 0. NULL when some block is held in neither form, as
# for cs() or ar1(), which bound a correlation below zero.
maihda_lme4_diagonal_blocks <- function(cnms, lower) {
  lower <- unname(as.numeric(lower))
  diagonal <- logical(length(cnms))
  at <- 0L
  for (k in seq_along(cnms)) {
    q <- length(cnms[[k]])
    full <- matrix(-Inf, q, q)
    diag(full) <- 0
    full <- full[lower.tri(full, diag = TRUE)]
    if (identical(lower[at + seq_along(full)], full)) {
      at <- at + length(full)
    } else if (q > 1L && identical(lower[at + seq_len(q)], numeric(q))) {
      diagonal[k] <- TRUE
      at <- at + q
    } else {
      return(NULL)
    }
  }
  if (at != length(lower)) NULL else diagonal
}

# The term columns of each random-effect block of the lme4 fit `model` over its fitted rows,
# one matrix per block in the order of lme4::getME(model, "cnms"). lme4::getME(model,
# "mmList") holds them in an order of its own, which differs from cnms's where lme4 sorts the
# blocks by their number of levels (a block written after one with fewer) and two of them have
# as many levels: lme4 keeps such tied blocks in the formula's order and reformulas, which
# orders cnms, reverses them. Each block is therefore
# found by its grouping factor (the right-hand side of the bar mmList names it by) and its
# terms (maihda_lme4_match_blocks()). NULL when a block cannot be found.
maihda_lme4_block_columns <- function(model) {
  values <- tryCatch(lme4::getME(model, "mmList"), error = function(e) NULL)
  maihda_lme4_match_blocks(values, lme4::getME(model, "cnms"))
}

# `values`, term-column matrices named by their random-effect bars as lme4's mmList names them
# ("1 + x | g"), put in the order of `cnms` (named by grouping factor): each block of cnms takes
# the first unused matrix with its grouping factor and its terms as column names. `values` as
# given when it carries no such names; NULL when a block finds no matrix or the counts differ.
maihda_lme4_match_blocks <- function(values, cnms) {
  if (!is.list(values) || length(values) != length(cnms)) {
    return(NULL)
  }
  factor_of <- vapply(names(values), function(nm) {
    bar <- tryCatch(str2lang(nm), error = function(e) NULL)
    if (is.call(bar) && identical(bar[[1L]], as.name("|")) && length(bar) == 3L) {
      deparse1(bar[[3L]])
    } else {
      NA_character_
    }
  }, character(1))
  if (is.null(names(values)) || anyNA(factor_of)) {
    return(values)
  }
  used <- logical(length(values))
  out <- vector("list", length(cnms))
  for (k in seq_along(cnms)) {
    terms <- unname(as.character(cnms[[k]]))
    hit <- which(!used & factor_of == names(cnms)[k] & vapply(values, function(X) {
      is.matrix(X) && identical(unname(colnames(X)), terms)
    }, logical(1)))
    if (!length(hit)) {
      return(NULL)
    }
    used[hit[1L]] <- TRUE
    out[[k]] <- values[[hit[1L]]]
  }
  names(out) <- names(cnms)
  out
}

# How maihda_lmer_stationary_distance() and maihda_lme4_stationary_distance() re-express each
# random-effect block of an lme4 fit, from `values`, the term columns of each block over the
# fitted rows in the order of `cnms` (maihda_lme4_block_columns()): a matrix T per block,
# with b = T a for the block's random effects b on its columns as given and a on the
# re-expressed ones. In a block with an intercept every other term that is not constant is
# centred at its mean and divided by its standard deviation; in a block without one, and in a
# block that `diagonal` marks as held as a diagonal (maihda_lme4_diagonal_blocks()), it is
# divided by its root mean square, which leaves that block the same model where centring would
# not. A term in several blocks is re-expressed in each by that block's rule. NULL when
# `values` does not match `cnms`.
maihda_lmer_block_scales <- function(values, cnms, diagonal = NULL) {
  if (!is.list(values) || length(values) != length(cnms)) {
    return(NULL)
  }
  out <- vector("list", length(cnms))
  for (k in seq_along(cnms)) {
    terms <- unname(as.character(cnms[[k]]))
    X <- values[[k]]
    if (!is.matrix(X) || !identical(unname(colnames(X)), terms)) {
      return(NULL)
    }
    Tm <- diag(1, length(terms))
    # A diagonal block cannot hold the covariances centring adds: its terms are only scaled.
    int <- if (isTRUE(diagonal[k])) NA_integer_ else match("(Intercept)", terms)
    for (j in seq_along(terms)) {
      if (!is.na(int) && j == int) {
        next
      }
      v <- X[, j]
      v <- v[is.finite(v)]
      s <- if (length(v) < 2L) NA_real_ else if (is.na(int)) sqrt(mean(v^2)) else stats::sd(v)
      if (!is.finite(s) || s <= 0) {
        next
      }
      Tm[j, j] <- 1 / s
      if (!is.na(int)) {
        Tm[int, j] <- -mean(v) / s
      }
    }
    out[[k]] <- Tm
  }
  out
}

# `theta` with the covariance matrix of each random-effect block k carried to
# T_k Sigma_k T_k' and factored again (maihda_chol_psd()), for `Ts`, one matrix per block of
# `cnms`. A block that `diagonal` marks as held as a diagonal (maihda_lme4_diagonal_blocks())
# holds its terms' standard deviations, carried by the diagonal of its T. NULL when theta does
# not hold a full Cholesky factor or, where marked, a diagonal per block, or when a diagonal
# block's T is not diagonal.
maihda_lmer_transform_theta <- function(theta, cnms, Ts, diagonal = NULL) {
  if (is.null(diagonal)) {
    diagonal <- logical(length(cnms))
  }
  n_terms <- lengths(cnms)
  sizes <- ifelse(diagonal, n_terms, n_terms * (n_terms + 1) / 2)
  if (!is.numeric(theta) || length(theta) != sum(sizes) || length(Ts) != length(cnms) ||
      length(diagonal) != length(cnms)) {
    return(NULL)
  }
  end <- cumsum(sizes)
  beg <- end - sizes + 1
  for (k in seq_along(cnms)) {
    q <- length(cnms[[k]])
    idx <- seq.int(beg[k], end[k])
    if (diagonal[k]) {
      Tk <- Ts[[k]]
      if (any(Tk[row(Tk) != col(Tk)] != 0)) {
        return(NULL)
      }
      theta[idx] <- abs(diag(Tk) * theta[idx])
      next
    }
    L <- matrix(0, q, q)
    L[lower.tri(L, diag = TRUE)] <- theta[idx]
    L <- maihda_chol_psd(Ts[[k]] %*% tcrossprod(L) %*% t(Ts[[k]]))
    theta[idx] <- L[lower.tri(L, diag = TRUE)]
  }
  theta
}

# An lmer fit outside a growth model that lme4 takes no convergence check on -- one it calls
# singular, or one with a random slope that it leaves without a check (maihda_lme4_unchecked()) --
# counts as not converged when a search of the same model reaches a criterion this far below its
# own (maihda_lmer_search_gain()): 0.01 in the REML criterion (the deviance for a fit by maximum
# likelihood) is what a fit 0.1 standard errors from the optimum is short of it
# (.maihda_lme4_stationary_within).
.maihda_lmer_search_within <- 0.01

# How far below the criterion of the lmer fit `model` (its REML criterion; the deviance for a
# fit by maximum likelihood) the searches that maihda_fit_lmer_slopes() refits from reach: from
# lme4's starting values with each random-effect block's terms re-expressed
# (maihda_lmer_standardised_start()), and from a variance at zero where the criterion falls as
# it moves off zero (maihda_lmer_zero_column_start()), each end evaluated by the fit's own
# deviance function. No search ends below the optimum, so the value is at most what the fit is
# short of it, and 0 or less where the searches reach nothing lower. NA when neither search can
# be made.
maihda_lmer_search_gain <- function(model) {
  ends <- c(tryCatch(maihda_lmer_standardised_start(model), error = function(e) list()),
            tryCatch(maihda_lmer_zero_column_start(model), error = function(e) list()))
  deviance <- if (length(ends)) maihda_lme4_theta_deviance(model)
  if (is.null(deviance)) {
    return(NA_real_)
  }
  reached <- vapply(ends, deviance, numeric(1))
  if (!any(is.finite(reached))) {
    return(NA_real_)
  }
  deviance(lme4::getME(model, "theta")) - min(reached, na.rm = TRUE)
}

# The record's sentence for the lmer fit `model`, which lme4 calls singular or did not check
# (maihda_lme4_unchecked()) and which a search reaches `gain` below (maihda_lmer_search_gain()).
maihda_lmer_search_message <- function(model, gain) {
  what <- if (isFALSE(tryCatch(lme4::isREML(model), error = function(e) TRUE))) {
    "deviance"
  } else {
    "REML criterion"
  }
  why <- if (isTRUE(tryCatch(lme4::isSingular(model), error = function(e) FALSE))) {
    "lme4 runs no convergence check on a singular fit"
  } else {
    maihda_lme4_unchecked_clause(model)
  }
  sprintf(paste0("%s, and a search of the same model with each random-effect block's terms ",
                 "centred and scaled reaches a %s %s lower: the fit stopped short of the optimum."),
          why, what, trimws(formatC(signif(gain, 2), format = "fg", digits = 2)))
}

# What the record says of an lme4 fit that lme4 ran no convergence check on
# (maihda_lme4_unchecked()), with lme4's default limits for the kind of fit it is.
maihda_lme4_unchecked_clause <- function(model) {
  limit <- if (inherits(model, "glmerMod")) {
    "20 parameters on, fixed effects included"
  } else {
    "10 variance parameters on"
  }
  sprintf(paste0("lme4 ran no convergence check on this fit (by default it runs none from 10,000 ",
                 "rows or %s)"), limit)
}

# Whether lme4 ran no convergence check on the lmer or glmer fit `model`. A fit lme4 checked, or
# called singular within its limits, carries a convergence entry. lme4 leaves none on a fit it
# computes no derivatives for because of its size -- by default one of 10,000 rows or more (the
# controls' check.conv.nobsmax), or with as many parameters as check.conv.nparmax: 10 variance
# parameters for lmer(), 20 parameters for glmer(), which counts the fixed effects with them and
# then skips its singular test too, so a singular glmer fit can carry none -- nor on one whose
# derivatives it was told not to compute (calc.derivs = FALSE), nor, with the derivatives computed
# all the same (calc.derivs = TRUE), on a fit with more rows or parameters than those. A fit whose
# checks the user turned off (check.conv.grad and check.conv.hess "ignore") carries an empty entry
# and is not counted here.
maihda_lme4_unchecked <- function(model) {
  inherits(model, "merMod") &&
    is.null(tryCatch(model@optinfo$conv$lme4, error = function(e) NA))
}

# TRUE for a glmer fit whose fixed effects are among the optimised parameters (nAGQ of 1 or
# more), the fits maihda_glmer_search_gain() can search and whose singular verdict is taken in
# each random-effect block's centred and scaled terms (maihda_fit_diagnostics()).
maihda_glmer_quadrature <- function(model) {
  inherits(model, "glmerMod") &&
    isTRUE(tryCatch(model@devcomp$dims[["nAGQ"]] >= 1, error = function(e) FALSE))
}

# `theta` with each random-effect block's factor carried to the terms M_k b of `Ms`, one
# matrix per block of `cnms` (maihda_reexpress_block_factor()).
maihda_reexpress_theta <- function(theta, cnms, Ms) {
  sizes <- lengths(cnms) * (lengths(cnms) + 1) / 2
  end <- cumsum(sizes)
  for (k in seq_along(cnms)) {
    idx <- seq.int(end[k] - sizes[k] + 1, end[k])
    L <- matrix(0, length(cnms[[k]]), length(cnms[[k]]))
    L[lower.tri(L, diag = TRUE)] <- theta[idx]
    factor <- maihda_reexpress_block_factor(L, Ms[[k]])
    theta[idx] <- factor[lower.tri(factor, diag = TRUE)]
  }
  theta
}

# How far below the deviance of the glmer fit `model` (nAGQ of 1 or more) a search of the same
# model reaches: bobyqa (lme4::nloptwrap()) with each random-effect block's
# terms re-expressed (maihda_lmer_block_scales(), the factors carried by
# maihda_reexpress_theta()) and the fixed effects centred and scaled (maihda_centre_scale_map()),
# from the fit with each diagonal entry of those factors raised to at least 0.05, stopped once it
# is `within` below. The deviance is the fit's own deviance function, from a detached copy, whose
# warnings (such as the binomial family's on non-integer successes, as the copy rebuilds its
# response) were given when the model was fitted; it starts its penalised least squares from the
# same point at every evaluation and runs them to a relative tolerance of 1e-10, as the searches
# of maihda_glmer_reexpressed() do. No search ends below the maximum, so the value
# is at most what the fit is short of it, and 0 where the search reaches nothing lower. NA when
# the search cannot be made, as for a block held as other than a full Cholesky factor
# (maihda_lme4_full_factors()), or the deviance function at the fit's estimates lies more than
# 1e-3 relative from lme4's -2 log-likelihood (a function that is not the fit's).
maihda_glmer_search_gain <- function(model, within = .maihda_lmer_search_within) {
  if (!maihda_glmer_quadrature(model) || !maihda_lme4_full_factors(model)) {
    return(NA_real_)
  }
  deviance <- tryCatch(suppressWarnings(lme4::getME(maihda_lme4_detached_copy(model), "devfun")),
                       error = function(e) NULL)
  if (!is.function(deviance)) {
    return(NA_real_)
  }
  environment(deviance)$tolPwrss <- 1e-10
  tryCatch(suppressWarnings(maihda_glmer_search_with(model, deviance, within)),
           error = function(e) NA_real_)
}

# The work of maihda_glmer_search_gain(), with `deviance` the fit's deviance as a function of its
# variance parameters and fixed effects (lme4::getME(, "devfun")).
maihda_glmer_search_with <- function(model, deviance, within) {
  theta <- unname(lme4::getME(model, "theta"))
  beta <- unname(lme4::fixef(model))
  cnms <- lme4::getME(model, "cnms")
  X <- lme4::getME(model, "X")
  scales <- maihda_lmer_block_scales(maihda_lme4_block_columns(model), cnms)
  if (is.null(scales) || length(beta) == 0L || ncol(X) != length(beta)) {
    return(NA_real_)
  }
  d0 <- deviance(c(theta, beta))
  # lme4's -2 log-likelihood comes from the last step of its own penalised least squares and can
  # lie more than 1e-5 relative from the deviance function at the same estimates.
  target <- -2 * as.numeric(stats::logLik(model))
  if (!is.finite(d0) || abs(d0 - target) > 1e-3 * max(1, abs(target))) {
    return(NA_real_)
  }
  k <- length(theta)
  A <- maihda_centre_scale_map(X)
  lower <- c(unname(lme4::getME(model, "lower")), rep(-Inf, length(beta)))
  start <- c(maihda_reexpress_theta(theta, cnms, lapply(scales, solve)), solve(A, beta))
  diagonal <- which(is.finite(lower) & lower == 0)
  start[diagonal] <- pmax(start[diagonal], 0.05)
  best <- d0
  criterion <- function(p) {
    value <- tryCatch(deviance(c(maihda_reexpress_theta(p[seq_len(k)], cnms, scales),
                                 drop(A %*% p[-seq_len(k)]))), error = function(e) NA_real_)
    if (!is.finite(value)) {
      return(d0 + 1e6)
    }
    best <<- min(best, value)
    value
  }
  tryCatch(lme4::nloptwrap(start, criterion, lower = lower, upper = rep(Inf, length(lower)),
                           control = list(stopval = d0 - within, ftol_abs = 1e-5,
                                          xtol_abs = 1e-7, maxeval = 1000)),
           error = function(e) NULL)
  d0 - best
}

# The record's sentence for a glmer fit lme4 calls singular, or did not check (`why`:
# maihda_lme4_unchecked_clause()), which a search reaches `gain` below
# (maihda_glmer_search_gain()).
maihda_glmer_search_message <- function(gain,
                                        why = "lme4 runs no convergence check on a singular fit") {
  sprintf(paste0("%s, and a search of the same model with its random-effect terms and fixed ",
                 "effects centred and scaled reaches a deviance %s lower: the fit stopped short of ",
                 "the maximum."),
          why, trimws(formatC(signif(gain, 2), format = "fg", digits = 2)))
}

# Capture fit-quality diagnostics (singular fit, non-convergence) so they can be
# surfaced on demand. lme4 returns singular fits silently and only warns about
# convergence once, at fit time, so we re-read both from the fitted object for
# reporting in print()/summary(). A brmsfit is never recorded as singular; its
# `converged` is FALSE for a largest Rhat above 1.01 or a divergent transition, TRUE
# for a finite Rhat with neither, and NA when Rhat cannot be read. `searched`: the lmer fit
# was kept by maihda_fit_lmer_slopes(), or the glmer fit with a random slope by
# maihda_fit_glmer_bound(), which refit from searches of the kind a singular or unchecked fit is
# otherwise checked by. `made`: the fit to the outcome divided by its mean that the glmer fit
# `model` was made from (maihda_fit_outcome_unit()); its convergence is read from that fit,
# whether it is singular from the model as in any other.
maihda_fit_diagnostics <- function(model, longitudinal_info = NULL, searched = FALSE,
                                   made = NULL) {
  diagnostics <- list(
    engine = NA_character_,
    singular = NA,
    singular_terms = character(0),
    stratum_singular = NA,
    converged = NA,
    messages = character(0),
    adequacy = NULL
  )
  returned <- model

  if (inherits(model, "merMod")) {
    diagnostics$engine <- "lme4"
    lme4_singular <- tryCatch(isTRUE(lme4::isSingular(model)), error = function(e) NA)
    diagnostics$singular <- lme4_singular
    # An lmer fit, or a glmer fit with nAGQ of 1 or more, outside a growth model whose random
    # effects hold a slope is judged with each block's terms centred and scaled
    # (maihda_re_boundary_components_scaled_lme4()): lme4's test in the formula's units fires on
    # blocks that are not at the boundary when a covariate is far from zero or in large units.
    # A growth fit's time is centred and scaled by fit_maihda() already, and a glmer fit with
    # nAGQ 0 is not searched below.
    scaled <- if ((inherits(model, "lmerMod") || maihda_glmer_quadrature(model)) &&
                  is.null(longitudinal_info)) {
      maihda_re_boundary_components_scaled_lme4(model)
    }
    # For a glmer family with a dispersion either test is taken relative to the level-1 standard
    # deviation, which lme4 leaves out (maihda_lme4_theta_unit()).
    dispersion <- maihda_glmer_has_scale(model)
    if (is.null(scaled) && dispersion) {
      relative <- maihda_lme4_singular_relative(model)
      if (!is.na(relative)) {
        diagnostics$singular <- relative
      }
    }
    if (!is.null(scaled)) {
      terms <- unique(names(scaled)[vapply(scaled, any, logical(1))])
      diagnostics$singular <- length(terms) > 0
      if (diagnostics$singular) {
        diagnostics$singular_terms <- terms
        diagnostics$stratum_singular <- "stratum" %in% terms
      }
    } else if (isTRUE(diagnostics$singular)) {
      # WHICH random-effects block is at the boundary. Only meaningful when the fit is
      # singular at all; a per-term scan of a healthy fit returns character(0) anyway,
      # but skipping it keeps the common path free of the getME() round-trip.
      diagnostics$singular_terms <- maihda_singular_terms_lme4(model)
      # NA (not FALSE) when the per-term scan could not read theta: "not known to be
      # the stratum block" is not the same as "known not to be", and the report must
      # fall back to the conservative wording rather than silently clearing the
      # VPC/PCV caveat. Same standard the WeMix/brms verdicts apply below.
      diagnostics$stratum_singular <- if (length(diagnostics$singular_terms) == 0) {
        NA
      } else {
        "stratum" %in% diagnostics$singular_terms
      }
    }
    # lme4's own verdict is kept in `lme4_singular` where the package's differs, for a family
    # with a dispersion beside what its test depends on and the package's does not
    # (`lme4_singular_units`), and lme4's message is then not passed on
    # (maihda_lme4_conditions_passed_on()).
    if (!identical(diagnostics$singular, lme4_singular)) {
      diagnostics$lme4_singular <- lme4_singular
      if (dispersion) {
        # On the scale of a log link the outcome's unit is gone, and an outcome under a link for
        # shares has none.
        diagnostics$lme4_singular_units <- c(
          character(0),
          if (!maihda_family(model)$link %in%
              c("log", "logit", "probit", "cauchit", "cloglog")) "outcome",
          if (!is.null(scaled)) "covariates")
      }
    }
    # The rest of the record is that of the fit as it was made.
    if (!is.null(made)) {
      model <- made
      lme4_singular <- tryCatch(isTRUE(lme4::isSingular(made)), error = function(e) NA)
    }
    # lme4 records (non-)convergence in TWO independent places, and a fit can fail
    # one while passing the other: (a) conv$lme4$messages holds lme4's post-hoc
    # relative-gradient / Hessian checks, and (b) conv$opt holds the OPTIMISER's own
    # return code (0 = converged for every optimiser lme4 wraps), with
    # optinfo$message its wording. An optimiser that stops early -- e.g. bobyqa
    # hitting maxfun (code 1, "maximum number of function evaluations exceeded") --
    # can land at a point whose gradient still passes lme4's check, leaving
    # conv$lme4$messages EMPTY; reading only (a) then reports that non-converged fit
    # as converged. Consult both, so `converged` is TRUE only when neither flags a
    # problem or, for a glmer fit, when the fit itself answers (a) (below).
    lme4_msgs <- tryCatch(model@optinfo$conv$lme4$messages, error = function(e) NULL)
    lme4_msgs <- as.character(lme4_msgs)
    lme4_msgs <- lme4_msgs[nzchar(lme4_msgs)]
    # A SINGULAR FIT IS NOT A CONVERGENCE FAILURE. lme4 files "boundary (singular)
    # fit" in conv$lme4$messages alongside its genuine relative-gradient/Hessian
    # warnings, so treating that list as the convergence verdict reported a fit whose
    # optimizer returned code 0 as non-converged, and printed the one condition twice
    # -- once correctly as "Singular fit", once under a "Convergence warnings"
    # header (which is also what led users to diagnose a boundary estimate as an
    # optimizer problem and go looking for the wrong fix). Drop it here: it is already
    # carried, with the right wording, by `singular`/`singular_terms`, or by
    # `lme4_singular` where the package's verdict differs. Only when lme4's own test
    # fired, so a stray message is never silently swallowed.
    if (isTRUE(lme4_singular)) {
      lme4_msgs <- lme4_msgs[!grepl("boundary (singular)", lme4_msgs, fixed = TRUE)]
    }
    opt_code <- tryCatch(model@optinfo$conv$opt, error = function(e) NA_integer_)
    opt_failed <- is.numeric(opt_code) && length(opt_code) == 1 &&
      !is.na(opt_code) && opt_code != 0
    opt_msg <- character(0)
    if (opt_failed) {
      om <- tryCatch(as.character(model@optinfo$message), error = function(e) character(0))
      om <- om[nzchar(om)]
      opt_msg <- if (length(om) > 0) om else
        sprintf("optimizer did not converge (return code %d).", as.integer(opt_code))
    }
    msgs <- unique(c(lme4_msgs, opt_msg))
    diagnostics$messages <- msgs
    diagnostics$converged <- length(msgs) == 0
    # lme4 takes its checks in the parameters as the formula has them: a glmer fit's
    # fixed effects among them, and the variance parameters of either fit, whose entries
    # for a random slope are in the units of its covariate. They can fire at the maximum when
    # a covariate is far from zero or in large units (maihda_lme4_stationary_distance(),
    # maihda_lmer_stationary_distance()). When they fire on a fit whose optimiser
    # reported no failure, the fit is measured in centred and scaled units: less than
    # .maihda_lme4_stationary_within standard errors from a stationary point it counts
    # as converged, and lme4's messages are kept for the report.
    if (!opt_failed && length(lme4_msgs) > 0) {
      distance <- if (inherits(model, "lmerMod")) {
        maihda_lmer_stationary_distance(model)
      } else {
        maihda_lme4_stationary_distance(model)
      }
      if (!is.na(distance)) {
        diagnostics$stationary_distance <- distance
        if (distance < .maihda_lme4_stationary_within) {
          diagnostics$converged <- TRUE
          diagnostics$messages <- character(0)
          diagnostics$lme4_overruled <- lme4_msgs
        }
      }
    }
    # A glmer fit with nAGQ of 1 or more outside a growth model, with a random slope, that lme4
    # ran no check on (maihda_lme4_unchecked(): by default from 10,000 rows or 20 parameters,
    # fixed effects included, on) and does not call singular, whose optimiser reported no failure,
    # is measured as one whose checks fired: .maihda_lme4_stationary_within standard errors or
    # more from a stationary point it counts as not converged, recorded in `lme4_unchecked`. Far
    # from a stationary point the measure cannot be taken; such a fit is searched as a singular
    # one is (below).
    unmeasured <- FALSE
    if (!opt_failed && maihda_glmer_quadrature(model) && is.null(longitudinal_info) &&
        maihda_lme4_unchecked(model) && maihda_lme4_has_slope(model) && isFALSE(lme4_singular)) {
      distance <- maihda_lme4_stationary_distance(model)
      unmeasured <- is.na(distance)
      if (!unmeasured && distance >= .maihda_lme4_stationary_within) {
        diagnostics$converged <- FALSE
        diagnostics$stationary_distance <- distance
        diagnostics$lme4_unchecked <- TRUE
        diagnostics$messages <- c(diagnostics$messages,
                                  paste0(maihda_lme4_unchecked_clause(model), "."))
      }
    }
    # A glmer fit, or an lmer fit outside a growth model, stopped at a boundary trap is not at
    # the maximum, whatever lme4 recorded: lme4 takes no derivatives at a bound, so it
    # records such a fit as converged.
    traps <- if (inherits(model, "lmerMod") && !is.null(longitudinal_info)) {
      NULL
    } else {
      tryCatch(maihda_lme4_boundary_traps(model), error = function(e) NULL)
    }
    if (!is.null(traps)) {
      traps <- traps[!is.na(traps$drop) & traps$drop > .maihda_lme4_trap_drop, , drop = FALSE]
      if (nrow(traps) > 0) {
        diagnostics$converged <- FALSE
        diagnostics$boundary_traps <- traps
        # A growth block's sentence speaks of its time terms; any other block's names its
        # terms.
        terms <- if (is.null(longitudinal_info)) {
          cnms <- lme4::getME(model, "cnms")
          lapply(traps$index, function(i) maihda_lme4_block_terms(cnms, i))
        } else {
          vector("list", nrow(traps))
        }
        # The sentence says what showed the likelihood rising (maihda_lme4_trap_message()),
        # and names a bound only for a column at one. A record without those columns reads
        # as one where the reflection showed it at a bound.
        column <- function(name, default) {
          if (is.null(traps[[name]])) rep(default, nrow(traps)) else traps[[name]]
        }
        shows <- function(x) !is.na(x) & x > .maihda_lme4_trap_drop
        at_bound <- column("at_bound", TRUE)
        shown <- ifelse(!is.na(at_bound) & !at_bound, "interior",
                        ifelse(shows(column("reflected", Inf)), "reflection",
                               ifelse(shows(column("across", Inf)), "across", "newton")))
        diagnostics$messages <- c(diagnostics$messages,
                                  unique(unlist(Map(maihda_lme4_trap_message, traps$block,
                                                    traps$term, traps$n_terms, terms, shown),
                                                use.names = FALSE)))
      }
    }
    # lme4 takes no convergence check on a fit it calls singular, nor on one it leaves without a
    # check for its size (maihda_lme4_unchecked(): by default from 10,000 rows or 10 variance
    # parameters on). Such an lmer fit outside a growth model -- one lme4 did not check only with
    # a random slope -- not found short above, is searched (maihda_lmer_search_gain()) unless
    # fit_maihda() kept it from refits from the same searches (`searched`): a search that reaches
    # .maihda_lmer_search_within below it shows that it stopped short of the optimum.
    if (inherits(model, "lmerMod") && is.null(longitudinal_info) && !isTRUE(searched) &&
        isTRUE(diagnostics$converged) &&
        (isTRUE(tryCatch(lme4::isSingular(model), error = function(e) FALSE)) ||
         (maihda_lme4_unchecked(model) && maihda_lme4_has_slope(model)))) {
      gain <- tryCatch(maihda_lmer_search_gain(model), error = function(e) NA_real_)
      if (is.finite(gain) && gain >= .maihda_lmer_search_within) {
        diagnostics$converged <- FALSE
        diagnostics$search_gain <- gain
        diagnostics$messages <- c(diagnostics$messages, maihda_lmer_search_message(model, gain))
      }
    }
    # The same for a glmer fit with nAGQ of 1 or more outside a growth model whose random
    # effects hold a slope (maihda_glmer_search_gain()), and for such a fit lme4 did not check that
    # the measure above could not judge (`unmeasured`), unless fit_maihda() kept it from refits
    # from its own searches (maihda_fit_glmer_bound(), `searched`). A glmer fit whose random
    # effects are intercepts only is not searched: a screen found none of them short, and a
    # search takes seconds on large data.
    if (maihda_glmer_quadrature(model) && is.null(longitudinal_info) && !isTRUE(searched) &&
        isTRUE(diagnostics$converged) && (isTRUE(lme4_singular) || unmeasured) &&
        !all(unlist(lme4::getME(model, "cnms"), use.names = FALSE) == "(Intercept)")) {
      gain <- maihda_glmer_search_gain(model)
      if (is.finite(gain) && gain >= .maihda_lmer_search_within) {
        diagnostics$converged <- FALSE
        diagnostics$search_gain <- gain
        sentence <- if (unmeasured) {
          diagnostics$lme4_unchecked <- TRUE
          maihda_glmer_search_message(gain, maihda_lme4_unchecked_clause(model))
        } else {
          maihda_glmer_search_message(gain)
        }
        diagnostics$messages <- c(diagnostics$messages, sentence)
      }
    }
  } else if (inherits(model, "WeMixResults")) {
    diagnostics$engine <- "wemix"
    # Flag a boundary (zero between-stratum variance) fit the same way lme4's
    # isSingular() does, since it makes the VPC unreliable in exactly the same way.
    diagnostics$singular <- tryCatch({
      vd <- model$varDF
      s <- as.numeric(vd$vcov[vd$grp == "stratum"][1])
      is.finite(s) && s < 1e-8
    }, error = function(e) NA)
    # WeMix does NOT raise an error when its optimisation fails: it abandons the
    # Newton loop at 'max_iteration' and discards its bobyqa return code, then
    # returns the last iterate with no convergence field, no iteration count and no
    # warning. Reporting every returned fit as converged therefore rested on a false
    # premise. Re-derive the evidence from the likelihood function the fit carries,
    # and where that is unreadable leave the verdict NA -- "not known to have
    # failed" is not the same as converged (the standard this file already applies
    # to a brms fit whose Rhat is unavailable).
    conv <- maihda_wemix_convergence(model, singular = diagnostics$singular)
    diagnostics$converged <- conv$converged
    diagnostics$messages <- conv$messages
  } else if (inherits(model, "clmm")) {
    diagnostics$engine <- "ordinal"
    # A boundary (zero between-stratum variance) fit is flagged like lme4's
    # isSingular().
    diagnostics$singular <- tryCatch({
      vc <- ordinal::VarCorr(model)
      s <- as.numeric(vc[["stratum"]][1, 1])
      is.finite(s) && s < 1e-8
    }, error = function(e) NA)
    # clmm stores the optimiser's return: maihda_clmm_converged() reads its verdict by
    # the rules of the optimiser that made it, and maihda_clmm_optimiser_message()
    # gives what the record says of a fit that optimiser did not vouch for.
    diagnostics$converged <- maihda_clmm_converged(model)
    if (isFALSE(diagnostics$converged)) {
      diagnostics$messages <- maihda_clmm_optimiser_message(model)
    }
    # Stratum effects returned at exactly zero beside a between-stratum SD that is not
    # zero: that SD was never estimated (maihda_clmm_effects_at_start()). fit_maihda()
    # makes such a fit again by clmm()'s general routine, so this is a fit that routine
    # did not take over -- a quadrature fit, or one whose second fit was not kept.
    if (maihda_clmm_effects_at_start(model) && !isTRUE(diagnostics$singular)) {
      diagnostics$converged <- FALSE
      diagnostics$messages <- c(diagnostics$messages,
                                maihda_clmm_effects_at_start_message(model))
    }
  } else if (inherits(model, "brmsfit")) {
    diagnostics$engine <- "brms"
    # Stan/brms convergence is not flagged at fit time the way lme4 surfaces
    # singular/convergence warnings, so check the standard HMC diagnostics here:
    # the maximum Rhat (chain mixing; > 1.01 is the common threshold) and the
    # number of divergent transitions (a divergence signals the sampler could not
    # explore the posterior, so estimates may be biased). Both are wrapped so a
    # missing brms or an unusual fit degrades to "no diagnostics" rather than error.
    if (requireNamespace("brms", quietly = TRUE)) {
      msgs <- character(0)
      max_rhat <- tryCatch(suppressWarnings(max(brms::rhat(model), na.rm = TRUE)),
                           error = function(e) NA_real_)
      if (is.finite(max_rhat) && max_rhat > 1.01) {
        msgs <- c(msgs, sprintf(
          "Max Rhat = %.3f (> 1.01): the chains may not have converged.", max_rhat))
      }
      n_div <- tryCatch({
        np <- brms::nuts_params(model)
        v <- np$Value[np$Parameter == "divergent__"]
        # sum(na.rm = TRUE) of an absent or all-NA divergence column is 0, which
        # would read as "no divergences observed" when in fact none were REPORTED;
        # distinguish the two so the verdict below cannot rest on a missing value.
        if (length(v) == 0 || all(is.na(v))) NA_real_ else sum(v, na.rm = TRUE)
      }, error = function(e) NA_real_)
      if (is.finite(n_div) && n_div > 0) {
        msgs <- c(msgs, sprintf(
          "%d divergent transition(s): the posterior may be biased; consider increasing adapt_delta.",
          as.integer(n_div)))
      }
      diagnostics$messages <- msgs
      # Only Rhat can support a POSITIVE verdict. The divergence count is a check on
      # the sampler's geometry, not on whether the chains mixed: zero divergences
      # says a pathology was not detected, never that the fit converged. So a clean
      # divergence count alone leaves converged = NA (no evidence either way) rather
      # than reporting a clean fit -- as for a variational/approximate algorithm or
      # an unusual object, where Rhat is unavailable. A diagnostic that DID flag a
      # problem still yields FALSE.
      diagnostics$converged <- if (length(msgs) > 0) {
        FALSE
      } else if (is.finite(max_rhat)) {
        TRUE
      } else {
        NA
      }
    }
  }

  # Likelihood-adequacy checks (overdispersion / zero inflation / random-effect
  # normality / longitudinal autocorrelation / proportional-odds proxy). Wrapped so an
  # adequacy probe can never break a fit that otherwise succeeded; NULL for a
  # family/engine with no applicable check or when nothing is flagged. Warnings and
  # messages are suppressed because the internal refits (e.g. the ordinal clm() for
  # the proportional-odds proxy) can emit convergence chatter that is not the user's
  # to act on and must never leak into a fit the caller wrapped in expect_silent().
  diagnostics$adequacy <- tryCatch(
    suppressWarnings(suppressMessages(
      maihda_adequacy_checks(returned, longitudinal_info))),
    error = function(e) NULL
  )

  structure(diagnostics, class = "maihda_fit_diagnostics")
}

# ---- Model-adequacy diagnostics ---------------------------------------------
# The diagnostics above check COMPUTATIONAL adequacy (a singular or non-converged
# fit). The helpers below check whether the chosen LIKELIHOOD is adequate, because
# the VPC/PCV and interaction estimates are all conditional on it: an overdispersed
# or zero-inflated count, a non-normal stratum random effect and autocorrelated
# longitudinal residuals each make the reported variance partition misleading even
# when the optimiser converged cleanly. Each check is a pure function of
# already-computed ingredients so it can be unit-tested on synthetic inputs, and the
# orchestrator wraps every check in tryCatch so a fragile probe degrades to "no
# signal" rather than an error. EVERY FLAGGING CHECK BELOW IS lme4-ONLY (gated on
# merMod/glmerMod); the ordinal proportional-odds entry is the sole DESCRIPTIVE
# member, computed and stored but never flagged because the fixed-only statistic
# cannot separate non-proportional odds from stratum heterogeneity (see
# maihda_ordinal_po_stat). A clmm fit therefore raises no adequacy caveat -- if a
# genuinely clmm-applicable check is ever added, it must carry its own $flag.

# Thresholds are deliberately conservative: these surface as automatic caveats on
# every print()/summary(), so a well-specified model must stay silent.
maihda_adequacy_thresholds <- function() {
  list(
    overdispersion_ratio = 1.5,   # Pearson chisq / resid df; Bolker's concern level
    overdispersion_p     = 0.05,
    zeroinflation_ratio  = 0.9,   # expected/observed zeros; < 0.9 => underpredicts zeros
    zeroinflation_min    = 10L,   # need at least this many observed zeros to judge
    re_min_levels        = 20L,   # too few groups to judge a distribution
    re_shapiro_p         = 0.01,
    re_abs_skew          = 0.75,
    re_excess_kurtosis   = 1.5,
    autocorr_min         = 0.3,   # POSITIVE lag-1 residual autocorrelation only:
                                  # subtracting estimated per-id trajectories biases
                                  # the estimate negative on a CORRECT model (to
                                  # about -0.5 at 3-4 waves), so a negative value is
                                  # never treated as evidence of misspecification
    autocorr_min_pairs   = 30L
  )
}

# Pearson overdispersion statistic for a count GLMM (Bolker GLMM FAQ): the Pearson
# chi-square over the residual df. ratio ~ 1 under a well-specified Poisson; ratio
# >> 1 signals extra-Poisson variation. Pure in (pearson_resid, rdf).
maihda_overdispersion_stat <- function(pearson_resid, rdf) {
  pearson_resid <- pearson_resid[is.finite(pearson_resid)]
  if (length(pearson_resid) == 0 || !is.finite(rdf) || rdf <= 0) {
    return(NULL)
  }
  chisq <- sum(pearson_resid^2)
  list(chisq = chisq, rdf = rdf, ratio = chisq / rdf,
       p = stats::pchisq(chisq, df = rdf, lower.tail = FALSE))
}

# Zero-inflation statistic: observed zeros vs the count expected under the fitted
# marginal mass at 0 (performance::check_zeroinflation logic). ratio < 1 means the
# likelihood underpredicts zeros. Pure in (observed_zeros, expected_zeros, n).
maihda_zeroinflation_stat <- function(observed_zeros, expected_zeros, n) {
  if (!is.finite(observed_zeros) || !is.finite(expected_zeros) ||
      observed_zeros <= 0) {
    return(NULL)
  }
  list(observed = observed_zeros, expected = expected_zeros, n = n,
       ratio = expected_zeros / observed_zeros)
}

# Standardize a BLUP vector by its model-implied marginal sd before any shape test.
# Raw BLUPs are NOT exchangeable across groups: u_j = u_hat_j + (u_j - u_hat_j)
# splits the random effect into its posterior mean and an independent posterior
# deviation, so Var(u_hat_j) = tau2 - v_j with v_j the group's conditional (condVar)
# variance -- a quantity that grows with the group's information (cell size). With
# unequal strata the pooled raw-BLUP distribution is therefore a scale MIXTURE of
# normals: leptokurtic and Shapiro-rejecting even when the true effects are exactly
# Gaussian (16/100 correct fits false-flagged at tiny-vs-huge stratum sizes).
# z_j = u_hat_j / sqrt(tau2 - v_j) is approx iid N(0,1) under a correct model
# whatever the cell sizes. Groups whose marginal variance is not clearly positive
# (boundary tau2, degenerate condVar) are dropped. Pure in (blups, condvar, tau2).
maihda_re_standardize <- function(blups, condvar, tau2) {
  if (!is.numeric(blups) || !is.numeric(condvar) ||
      length(blups) != length(condvar) ||
      !is.numeric(tau2) || length(tau2) != 1 || !is.finite(tau2) || tau2 <= 0) {
    return(numeric(0))
  }
  mvar <- tau2 - condvar
  keep <- is.finite(blups) & is.finite(mvar) & mvar > 1e-6 * tau2
  blups[keep] / sqrt(mvar[keep])
}

# Distribution shape of a (standardized) random-effect vector: sample skew, excess
# kurtosis, and a Shapiro-Wilk p-value. The stratum BLUPs are the empirical
# realisation of the assumed-normal random effect the VPC rests on; feed them
# through maihda_re_standardize() first, or the unequal-information mixture above
# masquerades as non-normality. Shrinkage pulls BLUPs toward normal, so this is
# CONSERVATIVE -- a rejection is meaningful, a pass is weak. Pure in the vector.
maihda_re_normality_stat <- function(re_values) {
  re_values <- re_values[is.finite(re_values)]
  n <- length(re_values)
  if (n < 4L) {
    return(NULL)
  }
  m <- mean(re_values)
  s2 <- mean((re_values - m)^2)
  if (s2 <= 0) {
    return(NULL)
  }
  skew <- mean((re_values - m)^3) / s2^1.5
  kurt <- mean((re_values - m)^4) / s2^2 - 3
  sh_p <- tryCatch(stats::shapiro.test(re_values)$p.value,
                   error = function(e) NA_real_)
  list(n = n, skew = skew, excess_kurtosis = kurt, shapiro_p = sh_p)
}

# Lag-1 residual autocorrelation for a longitudinal fit: within each id, order the
# residuals by time and correlate each with its predecessor, pooling the consecutive
# pairs across ids. Only pairs at the MODAL within-id time gap are used (ties break
# to the smallest gap), so "lag 1" is one well-defined spacing rather than a mix of
# short and long gaps whose serial correlation differs; on a regular panel every
# consecutive pair qualifies and nothing changes. Pure in (resid, id, time).
#
# The estimate is biased NEGATIVE on a correctly specified model: the conditional
# residuals have the per-id (and per-stratum) intercept+slope BLUPs subtracted, and
# projecting a T-point series onto its own fitted line induces negative serial
# correlation in what remains -- about -0.2 at T = 4-5 under typical shrinkage and
# approaching -0.5 at T = 3-4 when the random effects are well resolved, with no
# misspecification at all. The caller must therefore treat only POSITIVE values as
# evidence of unmodelled serial dependence (see maihda_adequacy_checks); the value
# itself is still reported so the negative bias is visible, not hidden.
maihda_resid_autocorr_stat <- function(resid, id, time) {
  ok <- is.finite(resid) & !is.na(id) & is.finite(time)
  resid <- resid[ok]
  id <- id[ok]
  time <- time[ok]
  if (length(resid) < 3L) {
    return(NULL)
  }
  prev <- numeric(0)
  cur <- numeric(0)
  gap <- numeric(0)
  for (g in split(seq_along(resid), id)) {
    if (length(g) < 2L) next
    gi <- g[order(time[g])]
    r <- resid[gi]
    prev <- c(prev, r[-length(r)])
    cur <- c(cur, r[-1])
    gap <- c(gap, diff(time[gi]))
  }
  if (length(prev) < 2L) {
    return(NULL)
  }
  # Modal gap over all consecutive pairs; float-safe via signif() keys, ties to the
  # smallest gap. Then keep only the pairs at that spacing.
  gap_key <- signif(gap, 8)
  tab <- table(gap_key)
  modal_keys <- names(tab)[tab == max(tab)]
  g0 <- min(as.numeric(modal_keys))
  keep <- gap_key == signif(g0, 8)
  prev <- prev[keep]
  cur <- cur[keep]
  if (length(prev) < 2L || stats::sd(prev) == 0 || stats::sd(cur) == 0) {
    return(NULL)
  }
  list(n_pairs = length(prev), acf1 = stats::cor(prev, cur), gap = g0)
}

# Refit design for the nominal-effects statistic below: the FITTED fixed-effects
# columns of a cumulative model, under generated syntactic names, paired with the
# response. Returns list(data, resp, terms, n_terms), or NULL when the model has no
# covariate at all (a null MAIHDA fit, whose statistic is undefined).
#
# The obvious construction -- reformulate the original term labels and hand them
# the clmm model frame -- is WRONG, because a model frame stores each variable
# already EVALUATED under its deparsed name: a fit written y ~ log(x) + (1 |
# stratum) leaves a column literally named "log(x)" and no column x at all. Asking
# clm() to fit y ~ log(x) against that frame makes R look up the symbol x, which is
# absent from the frame, so evaluation escapes into the formula's enclosing
# environment. That failed two ways at once. Usually x was nowhere to be found, the
# refit errored, the statistic silently became NULL, and a fit that satisfies
# proportional odds perfectly well simply lost the check -- the SAME model written
# y ~ lx + (1 | stratum) with lx <- log(x) precomputed, an identical fit to the last
# digit, kept it. And when a same-named object of the same length did happen to be
# reachable (the chain from this namespace runs through imports and base to the
# global environment), the statistic was computed from THAT object instead of from
# the data the model was fitted to, and returned without complaint. The scope was
# every term that is not a bare column name: log(x), I(x^2), scale(x), poly(x, 2)
# and -- most commonly of all -- factor(g).
#
# Taking the columns from stats::model.matrix() against the model frame avoids the
# re-evaluation entirely: given a frame (a data.frame carrying a "terms" attribute)
# model.matrix matches each variable by its deparsed NAME rather than evaluating it,
# so the "log(x)" column is found and used as fitted. That attribute is what selects
# the name-matching branch, so its absence is checked rather than assumed -- handed a
# plain data.frame, model.matrix would call model.frame() on it and re-evaluate every
# term, which is the very failure this helper exists to avoid. Renaming the columns
# to generated names is then what lets a formula carry them: "log(x)" in a formula
# would be parsed as a CALL and evaluated again, whatever it is a column name of.
# The intercept is dropped because a cumulative model absorbs it into the thresholds.
#
# The statistic is unchanged by this: it is a likelihood ratio between a
# proportional and a nominal-effects fit, and both are invariant to any full-rank
# recoding of the same column space. A factor entered as one term and the same
# factor entered as its own dummy columns give the same log-likelihood and the same
# df in BOTH models (measured: -523.124518874 / df 6 either way), and the observed
# statistic is identical to twelve digits on every spelling that worked before
# (bare columns, factors, interactions). The fitted contrasts are passed through
# anyway, restricted to variables the frame actually holds so model.matrix cannot
# warn about an absent one; measured, they do not move the statistic (treatment,
# sum, helmert and poly coding all give 0.798031345793). That invariance is also why
# the character-contrast name resolution maihda_engine_fixed_coding() has to be
# careful about cannot bite here: any full-rank coding the name resolves to spans the
# same space, and a contrast supplied as a MATRIX is passed through unresolved.
maihda_po_refit_design <- function(model) {
  tryCatch({
    fr <- tryCatch(stats::model.frame(model), error = function(e) model$model)
    tt <- stats::terms(model)
    labs <- attr(tt, "term.labels")
    labs <- labs[!grepl("\\|", labs)]
    ri <- attr(tt, "response")
    # No "terms" attribute means model.matrix() below would re-evaluate instead of
    # matching by name, so there is no safe design to build from this object.
    if (is.null(fr) || is.null(attr(fr, "terms")) || length(labs) == 0L ||
        !isTRUE(ri >= 1L) || ri > length(names(fr))) {
      return(NULL)
    }
    y <- fr[[ri]]
    # The response column sits at the terms' response index by construction, but a
    # cumulative response is always a factor -- refuse anything else rather than
    # refit a statistic on a column that is not the outcome.
    if (!is.factor(y)) {
      return(NULL)
    }
    ctr <- model$contrasts
    if (length(ctr)) {
      ctr <- ctr[names(ctr) %in% names(fr)]
    }
    if (!length(ctr)) {
      ctr <- NULL
    }
    ff <- stats::terms(stats::reformulate(labs), data = fr)
    X <- stats::model.matrix(ff, data = fr, contrasts.arg = ctr)
    X <- X[, colnames(X) != "(Intercept)", drop = FALSE]
    if (ncol(X) == 0L || nrow(X) != length(y)) {
      return(NULL)
    }
    # Reduce the design to full rank before handing it on. clm() performs this
    # rescue itself for a FORMULA -- it drops an aliased factor TERM and warns --
    # but the columns below are plain numeric, where it does not: a fit written
    # y ~ g + factor(g) (the same variable twice) produced a statistic through the
    # old formula route and lost it here until this step was added. The intercept
    # joins the rank decision because a factor's dummies are only aliased once it
    # is present, and the thresholds supply it. Rank-deficiency is decided on the
    # design alone, so this cannot depend on the response.
    qx <- qr(cbind(`(Intercept)` = rep(1, nrow(X)), X))
    keep <- sort(qx$pivot[seq_len(qx$rank)])
    keep <- keep[keep > 1L] - 1L
    if (length(keep) == 0L) {
      return(NULL)   # every covariate column is aliased with the intercept
    }
    X <- X[, keep, drop = FALSE]
    nms <- paste0(".po_v", seq_len(ncol(X)))
    dat <- as.data.frame(X)
    names(dat) <- nms
    dat[[".po_y"]] <- y
    list(data = dat, resp = ".po_y", terms = nms, n_terms = length(labs))
  }, error = function(e) NULL)
}

# Omnibus nominal-effects likelihood-ratio statistic for a FIXED-ONLY cumulative
# model. Pure in (data, response name, fixed terms): fits the all-proportional
# ordinal::clm() and the model where every covariate enters as a threshold-specific
# (nominal) effect, and returns the LRT and its df. The two models are fit DIRECTLY
# (rather than via ordinal::nominal_test(), whose internal update() re-resolves the
# data symbol in the wrong environment and silently returns NA LRTs when called from
# inside a function). Returns NULL on any failure so a fragile refit never breaks a
# fit. Shared by the descriptive proxy below and by the calibrated bootstrap test in
# maihda_proportional_odds_test(), so both statistics are computed identically.
maihda_po_lrt <- function(dat, resp, fixed_terms) {
  tryCatch({
    m_po <- ordinal::clm(stats::reformulate(fixed_terms, response = resp), data = dat)
    m_nom <- ordinal::clm(stats::reformulate("1", response = resp),
                          nominal = stats::reformulate(fixed_terms), data = dat)
    ll_po <- stats::logLik(m_po)
    ll_nom <- stats::logLik(m_nom)
    df <- attr(ll_nom, "df") - attr(ll_po, "df")
    lrt <- 2 * (as.numeric(ll_nom) - as.numeric(ll_po))
    if (!is.finite(lrt) || !is.finite(df) || df <= 0 || lrt < 0) {
      return(NULL)
    }
    list(lrt = lrt, df = df)
  }, error = maihda_no_refit)
}

# Descriptive fixed-only proportional-odds PROXY for a cumulative (clmm) fit: the
# nominal-effects LRT computed after DROPPING the stratum random effect.
#
# This is deliberately NOT a test of the fitted clmm and carries no p-value. A
# conditional cumulative model with a normal random intercept does not in general
# stay an ordinary proportional-odds model once the random effect is marginalised
# away: the implied marginal cumulative-logit slopes generally differ across
# thresholds once the stratum variance is non-zero. Referring the statistic below to
# a chi-squared distribution therefore tests a null that is false in general under
# the correctly specified model, and its rejection rate grows with n -- at a stratum
# VPC of 7%, roughly a realistic MAIHDA value, a correct model is "rejected" about a
# quarter of the time at n = 96,000 (four categories cut at -1.5, 0 and 1.5 -- a
# symmetric configuration -- with 12 strata; 23.5% of 600 datasets when re-measured
# on 2026-09-13). That reference also treats the observations as independent, and
# observations sharing a stratum share its random effect.
#
# There is NO symmetric-threshold exception; one was claimed here until the
# 2026-09-13 audit. logit(E[plogis(eta - u)]) is odd for symmetric u, so its
# derivative is even, but that equates the slopes at cut points -c and +c only where
# the location x'beta is 0: with c = 1, a unit coefficient and tau = 1 they are
# -0.8817 and -0.8265 at x = 1. Symmetric-looking cut points are also an artefact
# of coding -- adding s to a covariate adds beta * s to every cut point and leaves
# the fit and this statistic unchanged. Symmetry gives something narrower: if
# reversing the categories and reflecting the covariates through a point whose
# location is the cut points' midpoint leaves the whole design unchanged --
# symmetric cut points, a covariate distribution that reflection maps onto itself,
# and the random effect integrated over its normal law rather than realised in
# finitely many strata -- then the best-fitting nominal slopes at MIRRORED
# thresholds coincide, which ties all of them together only with three categories
# (at (-1.5, 0, 1.5) the middle slope stays apart). Symmetric LOCATIONS are not
# enough once there are two covariates: with cut points -1/+1 and tau = 1,
# locations -1/0/1 at 25/50/25%, built from covariate values the reflection does
# not map onto themselves, leave a gap of 3.4e-05 per observation. Real strata are
# finite: with 12 of them, cut points -1/+1, a standard normal covariate with
# coefficient 0.8 and tau = 0.5, data simulated from the correctly specified model
# were still rejected 10% of the time at a nominal 5% with n = 96,000.
#
# The statistic is retained because it still describes how far the MARGINAL fit
# departs from proportional odds, but nothing is flagged from it; for an actual test
# of the fitted model, use maihda_proportional_odds_test(), which calibrates this
# same statistic by parametric bootstrap under the fitted clmm.
#
# Only meaningful with >= 1 fixed-effect covariate.
maihda_ordinal_po_stat <- function(model) {
  if (!inherits(model, "clmm") || !requireNamespace("ordinal", quietly = TRUE)) {
    return(NULL)
  }
  tryCatch({
    design <- maihda_po_refit_design(model)
    if (is.null(design)) {
      return(NULL)   # null model: no covariate slopes to test
    }
    stat <- maihda_po_lrt(design$data, design$resp, design$terms)
    if (is.null(stat)) {
      return(NULL)
    }
    list(lrt = stat$lrt, df = stat$df, n_terms = design$n_terms)
  }, error = function(e) NULL)
}

# Orchestrate the applicable adequacy checks for a fitted model, returning a named
# list (one entry per flagged-or-computed check, each carrying its stats and a
# logical $flag) or NULL when no check applies. lme4 (merMod) and ordinal (clmm)
# only: brms carries its own posterior-predictive checks and the design-weighted
# WeMix estimator is out of scope. Never errors -- each probe is self-contained.
maihda_adequacy_checks <- function(model, longitudinal_info = NULL) {
  th <- maihda_adequacy_thresholds()
  out <- list()

  # ---- count-family checks: overdispersion + zero inflation (lme4) ----
  if (inherits(model, "glmerMod")) {
    fam <- tryCatch(stats::family(model)$family, error = function(e) NA_character_)
    is_poisson <- identical(fam, "poisson")
    is_negbin <- is.character(fam) && length(fam) == 1 &&
      grepl("^Negative Binomial", fam)
    if (is_poisson || is_negbin) {
      od <- tryCatch(
        maihda_overdispersion_stat(maihda_fit_rows_residuals(model, type = "pearson"),
                                   stats::df.residual(model)),
        error = function(e) NULL)
      if (!is.null(od)) {
        od$family <- if (is_negbin) "negbinomial" else "poisson"
        od$flag <- isTRUE(od$ratio > th$overdispersion_ratio &&
                            od$p < th$overdispersion_p)
        out$overdispersion <- od
      }
      zi <- tryCatch({
        y <- as.numeric(lme4::getME(model, "y"))
        # getME(model, "y") is NOT padded by na.exclude but fitted() IS, so the two
        # are only comparable once the padding is stripped (an unstripped mu made
        # every expected-zero count NA and dropped the whole check silently).
        mu <- as.numeric(maihda_fit_rows_fitted(model))
        obs0 <- sum(y == 0)
        exp0 <- if (is_negbin) {
          theta <- maihda_negbin_theta_lme4(model)
          if (is.null(theta) || !is.finite(theta)) NA_real_ else
            sum(stats::dnbinom(0, size = theta, mu = mu))
        } else {
          sum(stats::dpois(0, lambda = mu))
        }
        if (is.na(exp0)) NULL else maihda_zeroinflation_stat(obs0, exp0, length(y))
      }, error = function(e) NULL)
      if (!is.null(zi)) {
        zi$flag <- isTRUE(is.finite(zi$ratio) && zi$ratio < th$zeroinflation_ratio &&
                            zi$observed >= th$zeroinflation_min)
        out$zeroinflation <- zi
      }
    }
  }

  # ---- random-effect distribution adequacy (lme4) ----
  # Each random-effect column (intercepts AND any slopes) is screened marginally on
  # its condVar-STANDARDIZED BLUPs -- see maihda_re_standardize() for why raw BLUPs
  # false-flag correct models with unequal stratum sizes. The joint (multivariate)
  # distribution is not examined; this is a marginal screen only.
  if (inherits(model, "merMod")) {
    re_res <- tryCatch(lme4::ranef(model, condVar = TRUE), error = function(e) NULL)
    vc_all <- tryCatch(lme4::VarCorr(model), error = function(e) NULL)
    for (grp in names(re_res)) {
      df_g <- re_res[[grp]]
      pv <- tryCatch(maihda_lme4_ranef_var(model, re_res, grp), error = function(e) NULL)
      vc_g <- if (is.null(vc_all)) NULL else vc_all[[grp]]
      if (is.null(pv) || is.null(vc_g)) next
      found <- NULL
      for (ki in seq_along(colnames(df_g))) {
        term <- colnames(df_g)[ki]
        kv <- match(term, rownames(vc_g))
        if (is.na(kv)) next
        z <- maihda_re_standardize(df_g[[ki]], pv[, ki], as.numeric(vc_g[kv, kv]))
        if (length(z) < th$re_min_levels) next
        st <- maihda_re_normality_stat(z)
        if (is.null(st)) next
        flag <- is.finite(st$shapiro_p) && st$shapiro_p < th$re_shapiro_p &&
          (abs(st$skew) > th$re_abs_skew ||
             abs(st$excess_kurtosis) > th$re_excess_kurtosis)
        if (isTRUE(flag)) {
          st$group <- grp
          st$term <- term
          st$flag <- TRUE
          found <- st
          break
        }
      }
      if (!is.null(found)) {
        out$re_normality <- found
        break   # one flagged grouping is enough to caveat
      }
    }
  }

  # ---- longitudinal residual autocorrelation (lme4) ----
  if (!is.null(longitudinal_info) && inherits(model, "merMod")) {
    ac <- tryCatch({
      mf <- stats::model.frame(model)
      id_col <- longitudinal_info$id
      time_col <- longitudinal_info$time_term
      if (is.null(time_col)) time_col <- longitudinal_info$time
      if (is.null(id_col) || is.null(time_col) ||
          !id_col %in% names(mf) || !time_col %in% names(mf)) {
        NULL
      } else {
        stat <- maihda_resid_autocorr_stat(maihda_fit_rows_residuals(model, type = "pearson"),
                                           mf[[id_col]], as.numeric(mf[[time_col]]))
        # The time term of a scaled growth fit is the user's time divided by its scale
        # (maihda_lng_time_scale()); the gap is reported in the user's units, to the
        # eight significant digits the statistic keys its gaps on.
        sc <- maihda_lng_time_scale(longitudinal_info)
        if (!is.null(stat) && sc != 1) stat$gap <- signif(stat$gap * sc, 8)
        stat
      }
    }, error = function(e) NULL)
    if (!is.null(ac)) {
      # One-sided on purpose: only POSITIVE lag-1 correlation flags. The negative
      # side is dominated by the detrending artifact of the fitted trajectories
      # (see maihda_resid_autocorr_stat) and false-flags correct short panels.
      ac$flag <- isTRUE(is.finite(ac$acf1) && ac$acf1 > th$autocorr_min &&
                          ac$n_pairs >= th$autocorr_min_pairs)
      out$autocorrelation <- ac
    }
  }

  # ---- ordinal proportional-odds proxy, DESCRIPTIVE ONLY (clmm) ----
  # Stored under a name that says what it is, and carries no $flag: the fixed-only
  # statistic is confounded with the stratum random effect (see
  # maihda_ordinal_po_stat), so it must never raise an automatic caveat. The
  # calibrated test lives in maihda_proportional_odds_test(). The key deliberately
  # does NOT start with "proportional_odds": R's $ partial matching would otherwise
  # let stale code reading $proportional_odds keep resolving to this object instead
  # of returning NULL.
  if (inherits(model, "clmm")) {
    po <- maihda_ordinal_po_stat(model)
    if (!is.null(po)) {
      out$marginal_po_proxy <- po
    }
  }

  if (length(out) == 0) NULL else out
}

# "a", "a and b", "a, b and c" -- for listing grouping factors in a report line.
maihda_and_list <- function(x) {
  n <- length(x)
  if (n <= 1) return(paste(x, collapse = ""))
  paste(paste(x[-n], collapse = ", "), "and", x[n])
}

# The sentences that close the "Singular fit" block of a crossed-dimensions fit, or
# NULL when the block's usual sentences apply. In that model the between-stratum
# variance is the sum of the dimension terms and the interaction term (`cc_info`:
# dim_groups, interaction_group), so a zero in some of them says something about the
# additive / interaction split and leaves the rest of the between-stratum variance in
# place: a zero interaction is strata estimated as additive, a zero dimension an
# additive variance without that dimension. NULL for a fit that is not a
# crossed-dimensions one, for a zero in none of these terms (a context) and for a zero
# in all of them, which is a between-stratum variance of zero
# (maihda_between_variance_singular()). Terms are named as the block's first line
# names them, each sentence starts a line, and no line is longer than the block's
# second one.
maihda_crossed_singular_lines <- function(diagnostics, cc_info, width = 88) {
  if (is.null(cc_info)) {
    return(NULL)
  }
  terms <- diagnostics$singular_terms
  dims <- unname(cc_info$dim_groups)
  crossed <- c(dims, cc_info$interaction_group)
  if (!any(crossed %in% terms) ||
      maihda_between_variance_singular(diagnostics, crossed)) {
    return(NULL)
  }
  model <- " of this crossed-dimensions model"
  sentences <- character(0)
  if (isTRUE(cc_info$interaction_group %in% terms)) {
    sentences <- c(sentences, sprintf(
      paste0("'%s' is the interaction term%s: the strata are estimated as additive ",
             "(interaction share 0%%)."),
      cc_info$interaction_group, model))
    model <- ""
  }
  dims_zero <- terms[terms %in% dims]
  if (length(dims_zero) > 0L) {
    one <- length(dims_zero) == 1L
    sentences <- c(sentences, sprintf(
      paste0("%s %s%s: the additive variance has nothing from %s, so read the ",
             "additive and interaction shares with caution."),
      maihda_and_list(sprintf("'%s'", dims_zero)),
      if (one) "is a stratum dimension" else "are stratum dimensions",
      model, if (one) "it" else "them"))
  }
  sentences <- c(sentences, paste0("The between-stratum variance and the VPC come from ",
                                   "the terms not at the boundary."))
  paste0("  ", unlist(lapply(sentences, strwrap, width = width), use.names = FALSE))
}

# A distance from maihda_lme4_stationary_distance() or maihda_lmer_stationary_distance()
# as printed: with two decimals from a tenth of a standard error up; below that to two
# significant digits rounded down, so that a distance under the line never prints as the
# line; "less than 0.0001" below 0.0001.
maihda_format_stationary_distance <- function(distance) {
  if (distance >= 0.1) {
    return(format(round(distance, 2), nsmall = 2))
  }
  if (distance < 1e-4) {
    return("less than 0.0001")
  }
  unit <- 10^(floor(log10(distance)) - 1)
  formatC(floor(distance / unit + 1e-9) * unit, format = "fg", digits = 2)
}

# The report lines of an lme4 fit measured by maihda_lme4_stationary_distance() or
# maihda_lmer_stationary_distance() because lme4's checks fired: for a fit that converged
# by that measure, what lme4 warned of and how far the fit is from the maximum; for one
# that did not, how far its gradient and Hessian put it from a stationary point, to
# follow lme4's messages. Each sentence starts a line and goes on indented by two spaces.
# Empty for a fit that was not measured.
maihda_lme4_distance_lines <- function(diagnostics, width = 80) {
  distance <- diagnostics$stationary_distance
  if (!identical(diagnostics$engine, "lme4") || !is.numeric(distance) ||
      length(distance) != 1L || !is.finite(distance)) {
    return(character(0))
  }
  shown <- maihda_format_stationary_distance(distance)
  sentence <- if (isTRUE(diagnostics$converged)) {
    said <- diagnostics$lme4_overruled
    warned <- if (any(grepl("failed to converge", said, fixed = TRUE))) {
      "lme4 warned that the model failed to converge"
    } else if (any(grepl("unidentifiable", said, fixed = TRUE))) {
      "lme4 warned that the model is nearly unidentifiable"
    } else {
      "lme4's convergence checks raised a warning"
    }
    sprintf("%s; in centred and scaled units the fit is %s standard errors from the maximum.",
            warned, shown)
  } else {
    # Far from a stationary point the gradient and Hessian at the fit overstate the
    # distance, so the number is theirs.
    sprintf(paste0("In centred and scaled units the fit's gradient and Hessian put it %s ",
                   "standard errors from a stationary point."), shown)
  }
  strwrap(sentence, width = width, exdent = 2)
}

# Format fit diagnostics as a character vector of report lines (empty when the fit
# looks clean), shared by the maihda_model and maihda_summary print methods.
#
# suppress_stratum_singular: drop the "Singular fit" block when the degenerate block
#   is the STRATUM one. For the ADJUSTED model of a cross-sectional two-model
#   decomposition that state is the expected, desirable outcome -- it is what "the
#   strata are additive" looks like -- so banner-warning about it on nearly every
#   healthy analysis would train readers to ignore the banner. The information is not
#   lost: the caller emits maihda_pcv_boundary_note() instead, which says the useful
#   thing (the PCV is pinned near 100% by this fit). Deliberately scoped to the
#   stratum block: a boundary in a CONTEXT or other non-stratum block is never
#   expected and still prints.
# include_adequacy: keep the likelihood-adequacy caveats (overdispersion, zero
#   inflation, random-effect non-normality, residual autocorrelation). Suppressed for
#   the adjusted model of a two-model decomposition, where both fits sit on the same
#   data and would report the same caveat twice.
# cc_info: the crossed-dimensions tag of the fit (dim_groups, interaction_group); NULL
#   for every other fit. With it, a zero in some of the dimension and interaction
#   terms is reported as what it is in that model (maihda_crossed_singular_lines()).
maihda_format_fit_diagnostics <- function(diagnostics,
                                          suppress_stratum_singular = FALSE,
                                          include_adequacy = TRUE,
                                          cc_info = NULL) {
  if (is.null(diagnostics)) {
    return(character(0))
  }

  show_singular <- isTRUE(diagnostics$singular) &&
    !(isTRUE(suppress_stratum_singular) && isTRUE(diagnostics$stratum_singular))
  out <- character(0)
  if (show_singular) {
    # Name the offending random-effects block(s) where we could identify them, and
    # scope the VPC/PCV caveat to whether the STRATUM block is one of them. The old
    # wording asserted that the between-stratum variance "may be unreliable" for
    # every singular fit, which is simply false when the boundary sits in a
    # non-stratum block -- routinely the case in a longitudinal fit, where a
    # (time | id) block with no person-level slope variation goes to the boundary
    # while the stratum block is comfortably estimated. Sending the analyst after the
    # wrong variance component is worse than saying nothing.
    terms <- diagnostics$singular_terms
    if (length(terms) > 0) {
      which_blocks <- sprintf("the random-effects block for %s is",
                              maihda_and_list(sprintf("'%s'", terms)))
      if (length(terms) > 1) {
        which_blocks <- sprintf("the random-effects blocks for %s are",
                                maihda_and_list(sprintf("'%s'", terms)))
      }
      out <- c(out, sprintf("Singular fit: %s at (or near) the boundary", which_blocks),
               paste0("  (a variance estimated at ~0, or a perfect correlation between ",
                      "an intercept and a slope)."))
      # A crossed-dimensions fit with a zero in some of its dimension and interaction
      # terms has sentences of its own; the two below serve every other case.
      crossed_lines <- maihda_crossed_singular_lines(diagnostics, cc_info)
      if (!is.null(crossed_lines)) {
        out <- c(out, crossed_lines)
      } else if (isTRUE(diagnostics$stratum_singular)) {
        out <- c(out, paste0("  The between-stratum variance and any VPC/PCV derived ",
                             "from it may be unreliable."))
      } else if (isFALSE(diagnostics$stratum_singular) &&
                 NROW(diagnostics$boundary_traps) == 0 && is.null(diagnostics$search_gain)) {
        # Not said of a fit stopped at a boundary trap or found short by a search: that fit is
        # not at the maximum, so every variance in it can be off, the between-stratum one
        # included.
        out <- c(out, paste0("  The 'stratum' block is NOT at the boundary, so the ",
                             "between-stratum variance and"),
                 "  the VPC/PCV are unaffected by this.")
      }
    } else {
      # Per-term scan unavailable (non-lme4 engine, or theta unreadable): keep the
      # original conservative wording.
      out <- c(
        out,
        "Singular fit: at least one variance component is estimated at (or near) zero.",
        "  The between-stratum variance and any VPC/PCV derived from it may be unreliable."
      )
    }
  }
  # lme4's own test fired on a fit the package does not judge singular (see
  # maihda_fit_diagnostics()); lme4's message reached the console at fit time, unless the fit
  # has a dispersion (`lme4_singular_units`).
  if (!isTRUE(diagnostics$singular) && isTRUE(diagnostics$lme4_singular)) {
    units <- diagnostics$lme4_singular_units
    sentence <- if (is.null(units)) {
      paste0("lme4 reports a singular fit, taking its test in the units of the formula; with each ",
             "random-effects block's terms scaled, and centred where the block has an intercept, no ",
             "block is at the boundary.")
    } else {
      paste0("lme4 reports a singular fit",
             if (length(units) > 0L) {
               paste0(", by a test that depends on the ",
                      if (identical(units, "outcome")) "unit" else "units", " of the ",
                      maihda_and_list(units))
             },
             "; relative to the level-1 standard deviation on the link scale, no random-effects ",
             "block is at the boundary.")
    }
    out <- c(out, strwrap(sentence, width = 80, exdent = 2))
  }
  if (isFALSE(diagnostics$converged) && length(diagnostics$messages) > 0) {
    header <- switch(
      as.character(diagnostics$engine),
      brms = "MCMC convergence diagnostics (brms):",
      ordinal = "Convergence problems of the ordinal::clmm fit:",
      # A boundary trap or a search's finding is the package's, not one of lme4's warnings.
      lme4 = if (NROW(diagnostics$boundary_traps) > 0 || !is.null(diagnostics$search_gain) ||
                 isTRUE(diagnostics$lme4_unchecked)) {
        "Convergence problems of the lme4 fit:"
      } else {
        "Convergence warnings reported by lme4:"
      },
      "Convergence warnings:"
    )
    out <- c(out, header, paste0("  - ", diagnostics$messages),
             maihda_lme4_distance_lines(diagnostics))
  } else if (isTRUE(diagnostics$converged)) {
    out <- c(out, maihda_lme4_distance_lines(diagnostics))
  }
  if (isTRUE(include_adequacy)) {
    out <- c(out, maihda_format_adequacy(diagnostics$adequacy))
  }
  out
}

# Turn a maihda_adequacy_checks() result into report lines, one caveat per FLAGGED
# check (nothing for an unflagged or absent check). Pure in the adequacy list so it
# can be tested on synthetic flags without a live fit. Kept separate from the fit
# diagnostics above because the two answer different questions (did the optimiser
# succeed vs. is the likelihood adequate) and are formatted independently.
maihda_format_adequacy <- function(adequacy) {
  if (is.null(adequacy)) {
    return(character(0))
  }
  fp <- function(p) format.pval(p, digits = 2, eps = 1e-4)
  out <- character(0)

  od <- adequacy$overdispersion
  if (isTRUE(od$flag)) {
    out <- c(out,
      sprintf("Overdispersion: Pearson dispersion ratio %.2f (p %s) for the %s model.",
              od$ratio, fp(od$p), od$family),
      if (identical(od$family, "poisson")) {
        "  The Poisson VPC/PCV overstate precision; consider family = \"negbinomial\"."
      } else {
        "  Variation remains beyond the negative binomial; the VPC/PCV may be unreliable."
      })
  }

  zi <- adequacy$zeroinflation
  if (isTRUE(zi$flag)) {
    out <- c(out,
      sprintf("Zero inflation: %d observed zeros vs %.0f expected (ratio %.2f).",
              as.integer(zi$observed), zi$expected, zi$ratio),
      "  The likelihood underpredicts zeros; the VPC/PCV may be misleading.")
  }

  re <- adequacy$re_normality
  if (isTRUE(re$flag)) {
    what <- if (is.null(re$term) || identical(re$term, "(Intercept)")) {
      sprintf("'%s' intercepts", re$group)
    } else {
      sprintf("'%s' random '%s' slopes", re$group, re$term)
    }
    out <- c(out,
      sprintf(paste0("Random-effect distribution: %s depart from normal ",
                     "(standardized BLUPs: skew %.2f, excess kurtosis %.2f, Shapiro p %s)."),
              what, re$skew, re$excess_kurtosis, fp(re$shapiro_p)),
      "  Shrinkage makes this conservative; the normal random-effect assumption behind the VPC may not hold.")
  }

  ac <- adequacy$autocorrelation
  if (isTRUE(ac$flag)) {
    gap_txt <- if (is.null(ac$gap) || !is.finite(ac$gap)) "" else
      sprintf(" at time gap %g", ac$gap)
    out <- c(out,
      sprintf("Residual autocorrelation: lag-1 within-unit correlation %.2f over %d pairs%s.",
              ac$acf1, as.integer(ac$n_pairs), gap_txt),
      "  Longitudinal residuals are serially dependent; consider a richer growth or error structure.")
  }

  out
}

# Print the fit-diagnostics block (nothing is printed for a clean fit).
maihda_print_fit_diagnostics <- function(diagnostics, label = NULL,
                                        suppress_stratum_singular = FALSE,
                                        include_adequacy = TRUE,
                                        cc_info = NULL) {
  diag_lines <- maihda_format_fit_diagnostics(
    diagnostics, suppress_stratum_singular = suppress_stratum_singular,
    include_adequacy = include_adequacy, cc_info = cc_info)
  if (length(diag_lines) == 0) {
    return(invisible(NULL))
  }
  pal <- maihda_palette()
  # `label` names which fit these belong to, for the two-model decompositions that
  # report a null and an adjusted fit side by side; a single-fit caller omits it and
  # keeps the plain header.
  header <- if (is.null(label)) "Fit diagnostics:" else
    sprintf("Fit diagnostics (%s):", label)
  cat(pal$warn(header), "\n", sep = "")                    # genuine caveat -> warn
  cat(pal$warn(paste0("  ", diag_lines)), sep = "\n")
  cat("\n\n")
  invisible(NULL)
}

# Print the auto-binned dimensions block: which numeric stratum dimensions
# make_strata() discretised, and the cut-points it used. Nothing is printed when
# nothing was binned. The cut-points are quantiles of the analytic sample, so the
# stratum definitions -- and therefore the estimand -- are data-dependent.
# make_strata() announces them once via message() at fit time, but that is lost to
# a model reloaded in a later session or fitted inside a script whose messages went
# to a log, leaving them readable only from $strata_autobin_info. Reporting them in
# the printed output keeps the binning recipe on the page with the numbers it
# produced. The stored breaks remain the authoritative (full-precision) copy.
maihda_print_autobin_info <- function(autobin_info, indent = "") {
  if (!is.list(autobin_info) || length(autobin_info) == 0 ||
      is.null(names(autobin_info))) {
    return(invisible(NULL))
  }
  lines <- character(0)
  for (v in names(autobin_info)) {
    info <- autobin_info[[v]]
    if (!is.list(info)) next
    brk <- suppressWarnings(as.numeric(info$breaks))
    if (length(brk) == 0 || anyNA(brk)) next
    # Format each cut-point on its own so a wide range does not pad the small
    # values with trailing zeros the way a vector-wide format() would.
    brk_txt <- vapply(brk, function(b) format(b, digits = 6, trim = TRUE),
                      character(1))
    lines <- c(lines, sprintf("  %s: %s -> %s", v,
                              paste(brk_txt, collapse = ", "),
                              paste(as.character(info$labels), collapse = ", ")))
  }
  if (length(lines) == 0) {
    return(invisible(NULL))
  }
  pal <- maihda_palette()
  cat(indent, pal$muted("Auto-binned dimensions (data-dependent cut-points):"),
      "\n", sep = "")
  cat(paste0(indent, lines), sep = "\n")
  cat("\n")
  invisible(NULL)
}

# Run `expr`, returning its value; on error return NULL but re-emit the failure
# as a warning carrying the ORIGINAL condition's message, so an output a caller
# asked for is never dropped without a trace. `what` names the output for the
# message. Used for the optional summary / plot companions that must not break
# the core result but also must not fail silently (a bare tryCatch(., NULL)
# hides the reason a requested calculation is missing).
maihda_try_optional <- function(expr, what) {
  tryCatch(
    expr,
    error = function(e) {
      warning(sprintf("%s could not be computed and was omitted: %s",
                      what, conditionMessage(e)), call. = FALSE)
      NULL
    }
  )
}

maihda_validate_conf_level <- function(conf_level) {
  if (!is.numeric(conf_level) || length(conf_level) != 1 ||
      is.na(conf_level) || !is.finite(conf_level) ||
      conf_level <= 0 || conf_level >= 1) {
    stop("'conf_level' must be a single number between 0 and 1.", call. = FALSE)
  }

  as.numeric(conf_level)
}

# TRUE when a fitted lme4 (merMod) model's OPTIMISER reported non-convergence
# (model@optinfo$conv$opt != 0 -- e.g. bobyqa exceeding maxfun), FALSE when it
# converged and for a non-lme4 / unreadable object (no evidence of failure). This is
# the low-false-positive convergence signal: lme4's post-hoc relative-gradient check
# (conv$lme4$messages) fires spuriously on a large fraction of simulated bootstrap
# refits, so it is NOT used here, whereas the optimiser's own return code flags a
# genuine failure to reach an optimum. Used to COUNT (not exclude) bootstrap refits
# that did not converge, so a reported n_boot_ok never silently implies convergence
# that was never checked. maihda_fit_diagnostics() consults both sources because it
# reports a single user fit, where a spurious caveat is cheap; a bootstrap counts
# across hundreds of refits, where false positives would be misleading.
maihda_lme4_optimizer_failed <- function(model) {
  if (!inherits(model, "merMod")) {
    return(FALSE)
  }
  opt_code <- tryCatch(model@optinfo$conv$opt, error = function(e) NA_integer_)
  is.numeric(opt_code) && length(opt_code) == 1L && !is.na(opt_code) && opt_code != 0
}

# Reduce successful bootstrap draws to a central interval. An interval is refused
# unless the successful refits clear BOTH an absolute floor (never form an interval
# from a handful of draws) AND a majority of the ELIGIBLE draws (so an extreme
# failure rate makes the interval unavailable, not merely warned about). Draws that
# were legitimately EXCLUDED rather than failed -- e.g. a PCV draw whose null model
# hit the zero-variance boundary, where the statistic is undefined -- are passed via
# n_excluded so they do not count against the success fraction; callers that make no
# such exclusion leave it at 0.
maihda_bootstrap_ci <- function(values, n_boot, conf_level, what = "VPC",
                                n_excluded = 0L) {
  values <- values[is.finite(values)]
  n_ok <- length(values)
  n_excluded <- suppressWarnings(as.integer(n_excluded))
  if (length(n_excluded) != 1L || is.na(n_excluded) || n_excluded < 0L) {
    n_excluded <- 0L
  }
  # Eligible = the draws that could have yielded a value (requested minus the
  # legitimately excluded). n_failed is then a GENUINE failure count.
  n_eligible <- max(n_ok, n_boot - n_excluded)
  n_failed <- n_eligible - n_ok
  min_ok <- 10L
  # A percentile interval is trustworthy only when most refits succeed: the
  # survivors of a mostly-failed bootstrap are the draws that happened to converge,
  # a biased subset. Require a majority of the eligible draws (this is what makes
  # "10 of 1000 succeeded" unavailable rather than returned-with-a-warning).
  min_frac <- 0.5

  if (n_ok == 0) {
    stop("All ", what, " bootstrap refits failed; no interval can be computed.",
         call. = FALSE)
  }
  if (n_ok < min_ok) {
    stop(sprintf(paste0("Only %d of %d %s bootstrap refits succeeded; at least %d ",
                        "are required to form an interval. Increase n_boot or check ",
                        "for singular/failing fits."),
                 n_ok, n_boot, what, min_ok), call. = FALSE)
  }
  min_frac_ok <- as.integer(ceiling(min_frac * n_eligible))
  if (n_ok < min_frac_ok) {
    stop(sprintf(paste0("Only %d of %d eligible %s bootstrap refits succeeded (%.0f%%); ",
                        "at least %.0f%% must succeed to form a dependable interval. ",
                        "Increase n_boot or check for singular/failing fits."),
                 n_ok, n_eligible, what, 100 * n_ok / n_eligible, 100 * min_frac),
         call. = FALSE)
  }
  if (n_failed > n_eligible * 0.25) {
    warning(sprintf(paste0("%d of %d eligible %s bootstrap refits failed (%.0f%%); ",
                           "the interval may be unreliable."),
                    n_failed, n_eligible, what, 100 * n_failed / n_eligible),
            call. = FALSE)
  }

  alpha <- 1 - conf_level
  ci <- stats::quantile(values, probs = c(alpha / 2, 1 - alpha / 2), names = FALSE)
  # n_ok is the effective number of successful refits; mc_se is the Monte Carlo
  # standard error OF THE BOOTSTRAP MEAN (sd / sqrt(n_ok)) -- a coarse gauge of
  # bootstrap noise, NOT the uncertainty of the percentile interval's endpoints,
  # which is a different (larger) order-statistic quantity. The print methods
  # label it accordingly.
  attr(ci, "n_ok") <- n_ok
  attr(ci, "mc_se") <- if (n_ok > 1) stats::sd(values) / sqrt(n_ok) else NA_real_
  ci
}

# Report retained non-converged bootstrap refits and rate the interval's
# reliability. The parametric bootstrap RETAINS draws whose refit optimiser did not
# converge (optinfo$conv$opt != 0) -- lme4's post-hoc relative-gradient flag is a
# frequent false positive on simulated refits, and the optimiser's own return code
# fires on well under 1% of refits even for deliberately hard fits -- but the count
# is always surfaced so n_boot_ok is not read as implying convergence that was never
# checked. `n_nonconv` of `n_contrib` contributing (finite) draws did not converge.
# At or below `threshold` of the contributing draws the standard "retained; interpret
# accordingly" note is emitted and the interval is rated reliable; ABOVE it the
# interval is STILL returned (the retained draws still carry information, unlike an
# undefined boundary draw) but flagged UNRELIABLE with an escalated warning. That
# documented ceiling mirrors the boundary path's surface-and-condition idiom and
# closes the gap whereby a mostly-non-converged bootstrap could clear
# maihda_bootstrap_ci()'s failure-fraction gate unremarked (non-converged draws are
# finite, so that gate counts them as successes). Returns the reliability logical for
# the caller to attach to its result as `interval_reliable`.
maihda_report_nonconvergence <- function(n_nonconv, n_contrib, label = "VPC",
                                         threshold = 0.5) {
  if (!is.numeric(n_nonconv) || length(n_nonconv) != 1L || is.na(n_nonconv) ||
      n_nonconv <= 0L || !is.numeric(n_contrib) || length(n_contrib) != 1L ||
      is.na(n_contrib) || n_contrib <= 0L) {
    return(TRUE)
  }
  share <- n_nonconv / n_contrib
  reliable <- share <= threshold
  if (reliable) {
    warning(sprintf(paste0(
      "%d of %d contributing %s bootstrap draw(s) had an lme4 optimiser that did ",
      "not converge; they are retained in the interval. n_boot_ok counts converged ",
      "and non-converged refits alike -- interpret the interval accordingly."),
      n_nonconv, n_contrib, label), call. = FALSE)
  } else {
    warning(sprintf(paste0(
      "%d of %d contributing %s bootstrap draw(s) (%.0f%%) had an lme4 optimiser ",
      "that did not converge -- above the %.0f%% reliability threshold. The interval ",
      "is still returned but flagged unreliable (interval_reliable = FALSE); treat ",
      "it as indicative only and check for singular or failing fits."),
      n_nonconv, n_contrib, label, 100 * share, 100 * threshold), call. = FALSE)
  }
  reliable
}

# `interval` names the kind(s) of interval the caller is about to form, because
# the two the package builds are unstable for different reasons and at different
# replicate counts. A percentile interval (the VPC, PCV and importance
# bootstraps) reads two tail quantiles; a studentized one (the fixed-effect
# bootstrap behind summary(df_method = "bootstrap")) is symmetric about the
# estimate at a critical value taken from a single |t*| order statistic. Callers
# forming both pass both. `what` names the studentized interval in its warnings: a
# fixed effect's, or a contrast of predicted stratum means' (maihda_contrasts()).
maihda_validate_bootstrap_args <- function(n_boot, conf_level,
                                           interval = "percentile",
                                           what = "fixed-effect") {
  interval <- match.arg(interval, c("percentile", "studentized"),
                        several.ok = TRUE)
  # Forming an interval needs at least maihda_bootstrap_ci()'s minimum number of
  # successful refits, so reject n_boot below that floor here -- failing fast with
  # a clear message rather than only erroring later, after the bootstrap has run.
  min_boot <- 10L
  if (!is.numeric(n_boot) || length(n_boot) != 1 ||
      is.na(n_boot) || !is.finite(n_boot) ||
      n_boot < min_boot || n_boot != floor(n_boot)) {
    stop("'n_boot' must be a single whole number >= ", min_boot,
         " (at least ", min_boot, " successful refits are required to form an interval).",
         call. = FALSE)
  }

  conf_level <- maihda_validate_conf_level(conf_level)

  # The hard floor above (10) exists so the test suite can bootstrap quickly; the
  # default is 1000. Between the two, a percentile interval's tail endpoints are
  # order statistics estimated from very few draws, so they are unstable -- warn
  # (without blocking) when n_boot is well below the count needed for a dependable
  # 2.5/97.5% interval. Published guidance uses hundreds to ~1000+ replications.
  if ("percentile" %in% interval) {
    rec_boot <- 200L
    if (n_boot < rec_boot) {
      warning(sprintf(paste0("n_boot = %d is low for a %g%% percentile interval: the ",
                             "tail endpoints are order statistics from few draws and are ",
                             "unstable below ~%d replications. Increase n_boot (the ",
                             "default, 1000, is dependable) or read the interval as ",
                             "indicative only."),
                      as.integer(n_boot), 100 * conf_level, rec_boot),
              call. = FALSE)
    }
  }

  # A studentized interval has no tail quantile to estimate: its critical value is
  # one order statistic of |t*|, at the rank maihda_boot_critical_rank() returns.
  # What makes that cut-off unsteady is therefore not n_boot on its own but how
  # few draws lie at or beyond it, which depends on the level -- 199 draws put ten
  # of them beyond the 95% cut-off but only two beyond the 99% one. Ten is the
  # threshold here, and the conventional 99, 199 and 999 are exactly the smallest
  # counts that reach it at the 10%, 5% and 1% levels.
  if ("studentized" %in% interval) {
    min_rank <- 10L
    alpha <- 1 - conf_level
    r <- maihda_boot_critical_rank(n_boot, conf_level)
    if (r < min_rank) {
      # Smallest n_boot whose rank reaches min_rank: floor(alpha * (n + 1)) >= 10
      # means n + 1 >= 10 / alpha. The tolerance mirrors the rank helper's own, so
      # that a whole-number quotient is not pushed one draw higher by the way
      # alpha is stored. Left as a double and printed with %.0f: a conf_level
      # within about 5e-9 of 1 needs more draws than an integer can hold, and
      # as.integer() would then warn on its own and advise "NA draws".
      need <- ceiling(min_rank / alpha - 1 - 1e-9)
      if (r < 1L) {
        warning(sprintf(paste0("n_boot = %d cannot resolve a %g%% %s interval ",
                               "at all: no attainable p-value reaches %g, so the interval ",
                               "is unbounded. Use at least %.0f draws at this level."),
                        as.integer(n_boot), 100 * conf_level, what, alpha, need),
                call. = FALSE)
      } else {
        warning(sprintf(paste0("n_boot = %d puts the %g%% %s interval's critical ",
                               "value at rank %d of the %d |t*| draws, counted from the ",
                               "largest: too few beyond it for a dependable cut-off. Use at ",
                               "least %.0f draws at this level, or read the interval as ",
                               "indicative only."),
                        as.integer(n_boot), 100 * conf_level, what, r, as.integer(n_boot),
                        need),
                call. = FALSE)
      }
    }
  }

  list(n_boot = as.integer(n_boot), conf_level = conf_level)
}

maihda_quote_name <- function(name) {
  if (!is.character(name) || length(name) != 1 || is.na(name) || name == "") {
    stop("Variable names must be non-empty character strings.", call. = FALSE)
  }

  paste(deparse(as.name(name), backtick = TRUE), collapse = "")
}

# Drop random-effect bar terms from a formula, keeping the response intact.
# reformulas::nobars() descends into the LEFT-hand side too, so a brms
# addition-term response such as `y | trials(n)` is itself treated as a bar
# term and stripped -- `y | trials(n) ~ x + (1 | g)` becomes `x ~ 1`, silently
# promoting a predictor to the response. Stripping only the right-hand side
# preserves the response expression exactly (also covering call-valued
# responses like cbind(successes, failures), for which nobars() on a bars-only
# RHS returns a bare call rather than a formula).
maihda_nobars <- function(formula) {
  if (!inherits(formula, "formula")) {
    return(reformulas::nobars(formula))
  }
  out <- formula
  rhs <- reformulas::nobars(formula[[length(formula)]])
  if (is.null(rhs)) rhs <- 1
  out[[length(out)]] <- rhs
  out
}

# `formula` without the variables it lists in no term of the model, as pid of
# y ~ x - pid + (1 | stratum): terms() still lists pid, so model.frame(), and with it
# lmer(), clmm() and WeMix::mix(), would drop the rows where pid is missing although no
# term uses it. Each `- term` goes whose removal leaves the model's terms, intercept and
# offset as they are, and the rest of the formula stays as written (`- x:z` of
# x * z - x:z, `- 1` and `- offset(q)` stay). Where such a variable is still listed, as
# in x - pid - pid or x * pid - pid - x:pid, the formula is rewritten by stats::update(),
# as on the strata shorthand route, unless it holds an offset(): terms() leaves out a
# term with an offset inside, as z:offset(q), which the fit refuses and update() would
# turn into + offset(q). A formula that base R cannot read without the data, such as one
# with a `.`, comes back as it is.
maihda_drop_removed_terms <- function(formula) {
  if (!inherits(formula, "formula") || length(formula) != 3L) {
    return(formula)
  }
  # The right-hand side as signed parts, in order: x - pid + (1 | g) gives +x, -pid and
  # +(1 | g). A part in parentheses is not opened.
  parts <- function(e, sign = 1) {
    if (is.call(e) && (identical(e[[1]], as.name("+")) || identical(e[[1]], as.name("-")))) {
      flip <- if (identical(e[[1]], as.name("-"))) -1 else 1
      if (length(e) == 2L) {
        return(parts(e[[2]], sign * flip))
      }
      return(c(parts(e[[2]], sign), parts(e[[3]], sign * flip)))
    }
    list(list(sign = sign, expr = e))
  }
  join <- function(p) {
    if (length(p) == 0L) {
      return(1)
    }
    out <- if (p[[1]]$sign > 0) p[[1]]$expr else call("-", p[[1]]$expr)
    for (q in p[-1]) {
      out <- call(if (q$sign > 0) "+" else "-", out, q$expr)
    }
    out
  }
  fixed_part <- function(rhs) {
    f <- formula
    f[[3]] <- rhs
    tt <- stats::terms(maihda_nobars(f))
    vars <- vapply(as.list(attr(tt, "variables"))[-1], deparse1, character(1))
    in_term <- which(rowSums(as.matrix(attr(tt, "factors"))) > 0)
    unused <- setdiff(seq_along(vars), c(attr(tt, "response"), attr(tt, "offset"), in_term))
    list(labels = attr(tt, "term.labels"), intercept = attr(tt, "intercept"),
         offset = vars[attr(tt, "offset")], vars = vars, unused = vars[unused])
  }
  same <- c("labels", "intercept", "offset")
  tryCatch({
    orig <- fixed_part(formula[[3]])
    if (length(orig$unused) == 0L) {
      return(formula)
    }
    p <- parts(formula[[3]])
    current <- orig
    dropped <- FALSE
    i <- 1L
    while (i <= length(p)) {
      if (p[[i]]$sign < 0 && !any(all.names(p[[i]]$expr) %in% c("|", "||"))) {
        without <- fixed_part(join(p[-i]))
        if (identical(without[same], orig[same]) &&
            length(without$vars) < length(current$vars)) {
          p <- p[-i]
          current <- without
          dropped <- TRUE
          next
        }
      }
      i <- i + 1L
    }
    if (length(current$unused) > 0L && length(orig$offset) == 0L) {
      out <- stats::update(formula, . ~ .)
      environment(out) <- environment(formula)
      after <- fixed_part(out[[3]])
      if (identical(after[same], orig[same]) && length(after$unused) == 0L) {
        return(out)
      }
    }
    if (!dropped) {
      return(formula)
    }
    out <- formula
    out[[3]] <- join(p)
    out
  }, error = function(e) formula)
}

# TRUE when a variable label from terms() is a CALL that involves at least one stratum
# dimension -- a TRANSFORMED appearance such as factor(a), as.factor(a), relevel(a, ...),
# scale(a), I(a > 2), poly(a, 2) or ns(a, 3). A bare variable name is FALSE, including a
# backtick-quoted non-syntactic name (`gender var` parses to a name, not a call), and so
# is a call over covariates only (log(age) with `age` a covariate). Detection is by
# expression inspection plus all.vars(), so it holds for any nesting depth.
maihda_is_transformed_dim <- function(var_label, dim_names) {
  expr <- tryCatch(str2lang(var_label), error = function(e) NULL)
  if (is.null(expr) || is.name(expr) || is.atomic(expr)) {
    return(FALSE)
  }
  any(all.vars(expr) %in% dim_names)
}

# Detect stratum dimensions that appear in a formula's fixed part only in TRANSFORMED
# form -- the second way a MAIHDA decomposition goes silently wrong. A dimension's
# additive main effect is recognised only when it is written as its bare column name
# (see the dim_terms presence tests in maihda() and compare_maihda_groups()), so a term
# like `factor(a)` is not stripped when the NULL model is derived: the null then already
# adjusts for the dimension, its between-stratum variance is deflated, and the PCV is
# computed against the wrong baseline. The adjusted model meanwhile ADDS the bare `a`
# alongside the transform, so the two spellings of one dimension collide. In
# crossed-dimensions mode the transform survives as a fixed effect while the same
# dimension also enters as a random intercept, absorbing that dimension's additive
# variance; in longitudinal mode the transform contaminates the null growth model.
#
# Returns the offending VARIABLE labels (character(0) when there are none) -- the
# transformed spellings themselves, which is what the user has to rewrite. Only
# variables that enter a fixed-effect term are considered: the response row and any
# offset() row are all-zero in the terms() factors matrix and are skipped, so
# `cbind(s, f) ~ .` and `offset(log(exposure))` are never flagged.
maihda_transformed_dimension_terms <- function(formula, strata_vars,
                                               dim_terms = character(0)) {
  if (is.null(strata_vars) || length(strata_vars) == 0) {
    return(character(0))
  }
  tt <- tryCatch(stats::terms(maihda_nobars(formula)),
                 error = function(e) NULL)
  if (is.null(tt)) return(character(0))
  factors <- attr(tt, "factors")
  if (is.null(factors) || length(factors) == 0) return(character(0))
  var_labels <- rownames(factors)
  if (is.null(var_labels) || length(var_labels) == 0) return(character(0))

  dim_names <- unique(c(strata_vars, dim_terms))
  in_a_term <- rowSums(factors != 0) > 0
  transformed <- vapply(var_labels, maihda_is_transformed_dim, logical(1),
                        dim_names = dim_names)
  unique(unname(var_labels[in_a_term & transformed]))
}

# The stratum dimension name(s) involved in a set of flagged transformed variable
# labels, in strata_vars order -- what the message must point at, since `factor(a)` in a
# three-dimension design implicates `a` alone. Falls back to the raw dimension name when
# an auto-binned dimension is implicated through its .maihda_dim_* reconstruction.
maihda_transformed_dimension_vars <- function(flagged, strata_vars,
                                              dim_terms = character(0)) {
  involved <- unique(unlist(lapply(flagged, function(v) {
    expr <- tryCatch(str2lang(v), error = function(e) NULL)
    if (is.null(expr)) character(0) else all.vars(expr)
  })))
  hit <- vapply(seq_along(strata_vars), function(i) {
    strata_vars[i] %in% involved ||
      (length(dim_terms) >= i && dim_terms[i] %in% involved)
  }, logical(1))
  out <- strata_vars[hit]
  if (length(out) == 0) strata_vars else out
}

# Stop with a single, actionable message when a formula's fixed part names a stratum
# dimension only in transformed form (see maihda_transformed_dimension_terms()). Called
# by the workflow entry points (maihda(), compare_maihda_groups()) BEFORE the
# interaction guard, so `factor(a) * b` -- which the interaction guard alone would have
# to unpick -- is rejected with the more specific message. Rejection rather than silent
# normalisation matches maihda_check_no_dimension_interaction(): a transform is not
# guaranteed to span the dimension's additive main effect (`scale(a)` and `I(a^2)` do
# not), and normalising `factor(a, levels = ...)` would silently drop levels and change
# the analytic sample. Transforming the COLUMN keeps the strata and the main effect in
# step.
maihda_check_no_transformed_dimension <- function(formula, strata_vars,
                                                  dim_terms = character(0),
                                                  fn = "maihda") {
  flagged <- maihda_transformed_dimension_terms(formula, strata_vars, dim_terms)
  if (length(flagged) == 0) {
    return(invisible(NULL))
  }
  # Name the dimension(s) actually transformed, not the whole stratum set: with three
  # dimensions and one `factor()` the message must point at the term to rewrite.
  offenders <- maihda_transformed_dimension_vars(flagged, strata_vars, dim_terms)
  stop(fn, "(): the formula's fixed part contains ", paste(flagged, collapse = ", "),
       " -- a transformed appearance of the stratum-defining dimension(s) ",
       paste(offenders, collapse = ", "), ". A dimension's additive main effect is ",
       "recognised only when it is written as its bare column name, so a transformed ",
       "term is NOT removed when the null model is derived: the null would already ",
       "adjust for that dimension, its between-stratum variance would be deflated and ",
       "the PCV computed against the wrong baseline (in crossed-dimensions mode the ",
       "dimension would enter as a fixed effect AND a random intercept). Apply the ",
       "transformation to the column in the data before fitting and write the bare ",
       "name -- e.g. data$", offenders[1], " <- factor(data$", offenders[1],
       "), then `", paste(strata_vars, collapse = " + "), "` -- or omit the term and ",
       "let ", fn, "() add the dimensions' main effects itself.", call. = FALSE)
}

# Detect fixed-effect interaction term(s) among the stratum dimensions in a formula's
# fixed part -- the bug behind a corrupt MAIHDA decomposition. The shorthand
# `var1 * var2` expands to `var1 + var2 + var1:var2`, so the dimensions' main-effect
# detection (which only looks for the additive terms) classifies the formula as
# fully-specified and strips ONLY the main effects, leaving the fixed `var1:var2`
# interaction in both the derived null and adjusted formulas. That fixed cell-means
# term duplicates the intersectional stratum random intercept (1 | var1:var2): it
# absorbs the between-stratum variance into fixed effects, pinning the stratum RE at a
# singular boundary and collapsing the PCV (and the pure-interaction BLUP diagnostic).
#
# A dimension-by-COVARIATE interaction (e.g. age:gender) is a different but equally
# fatal case, and `scope` selects which one is wanted. The main-effect stripping
# removes only the bare `gender` term, so `age:gender` survives into the derived NULL
# model -- which therefore ALREADY adjusts for gender. The null's between-stratum
# variance is deflated and the PCV is computed against the wrong baseline, exactly as
# for a transformed dimension (see maihda_check_no_transformed_dimension()). Worse, the
# surviving term is not even a fixed feature of the data: with `gender` absent
# marginally, `age:gender` is a gender contrast SCALED BY age, so how much gender the
# null absorbs depends on the arbitrary origin of age, and re-centering the covariate
# moves the PCV by percentage points. For a CATEGORICAL covariate R gives the dimension
# full dummy coding inside the term, and the null's column space then spans the
# dimension's main effect exactly -- the null adjusts for a whole stratum dimension.
#
# Returns the offending fixed-effect term labels (character(0) when there are none).
# Detection uses the terms() factors matrix (rows = variables, columns = terms) rather
# than string-splitting the ":"-joined labels, so it is robust to non-syntactic names
# (e.g. `gender var`) and to variable order within the interaction. A term is flagged
# when its interaction order is >= 2 and, for `scope = "all"` (the default), EVERY
# variable it involves is a stratum dimension, or, for `scope = "any"`, AT LEAST ONE
# is. `strata_vars` are the raw dimension names and `dim_terms` (optional) the
# adjusted-model main-effect terms -- the reconstructed `.maihda_dim_*` factor for an
# auto-binned numeric dimension -- both matched in raw and backtick-quoted form
# (terms() quotes non-syntactic variable labels).
maihda_dimension_interaction_terms <- function(formula, strata_vars,
                                               dim_terms = character(0),
                                               scope = c("all", "any")) {
  scope <- match.arg(scope)
  if (is.null(strata_vars) || length(strata_vars) < 2) {
    return(character(0))
  }
  tt <- tryCatch(stats::terms(maihda_nobars(formula)),
                 error = function(e) NULL)
  if (is.null(tt)) return(character(0))
  factors <- attr(tt, "factors")
  if (is.null(factors) || length(factors) == 0) return(character(0))
  ord <- attr(tt, "order")
  term_labels <- colnames(factors)
  var_labels <- rownames(factors)

  dim_names <- unique(c(strata_vars, dim_terms))
  dim_quoted <- vapply(dim_names, maihda_quote_name, character(1))
  # A TRANSFORMED appearance (factor(a):b) counts as the dimension too -- otherwise the
  # guard reads `factor(a)` as an ordinary covariate, the term is not all-dimension, and
  # a fixed cell-means interaction walks straight past into both derived formulas. The
  # entry points reject transformed dimensions outright before this runs; keeping the
  # match here makes the guard correct on its own for any other caller.
  is_dim_var <- var_labels %in% dim_names | var_labels %in% dim_quoted |
    vapply(var_labels, maihda_is_transformed_dim, logical(1), dim_names = dim_names)

  hit <- if (identical(scope, "any")) any else all
  flagged <- character(0)
  for (j in seq_along(term_labels)) {
    if (ord[j] < 2L) next
    involved <- factors[, j] != 0
    if (any(involved) && hit(is_dim_var[involved])) {
      flagged <- c(flagged, term_labels[j])
    }
  }
  flagged
}

# Stop with a single, actionable message when a formula carries a fixed interaction
# involving a stratum dimension -- either among the dimensions (gender * race) or
# between a dimension and a covariate (age * gender); see
# maihda_dimension_interaction_terms(). Called by the workflow entry points (maihda(),
# compare_maihda_groups()) before they derive the null/adjusted formulas, so the user
# is rejected up front rather than handed a silently corrupt PCV. Rejection -- not
# silent stripping -- is the safe choice: the MAIHDA adjusted model is defined to carry
# only the dimensions' ADDITIVE main effects, with the intersection estimated by the
# stratum random effect, and stripping the covariate interaction would redefine the
# PCV's estimand without telling the user.
# `time` (optional) is the longitudinal time variable. A dimension-by-TIME interaction
# is the one case where the offending term belongs in the adjusted model -- but
# maihda(decomposition = "longitudinal") builds `dim:time` itself, and a user-written
# copy survives the stripping into the NULL growth model, where it corrupts the very
# slope PCV it was meant to inform. Naming `time` only changes the remedy sentence.
maihda_check_no_dimension_interaction <- function(formula, strata_vars,
                                                  dim_terms = character(0),
                                                  fn = "maihda", time = NULL) {
  flagged <- maihda_dimension_interaction_terms(formula, strata_vars, dim_terms)
  if (length(flagged) == 0) {
    # No all-dimension cell-means term, but a dimension-by-COVARIATE interaction
    # (age:gender) breaks the decomposition too: only the bare main effects are
    # stripped, so the term survives into the derived NULL model and the null already
    # adjusts for that dimension. Reported second because the all-dimension case above
    # is the more specific diagnosis for a formula that has both.
    mixed <- maihda_dimension_interaction_terms(formula, strata_vars, dim_terms,
                                                scope = "any")
    if (length(mixed) == 0) {
      return(invisible(NULL))
    }
    involved_dims <- maihda_transformed_dimension_vars(mixed, strata_vars, dim_terms)
    # The covariate half of the flagged term(s), so the message can spell out the
    # additive form to write instead. all.vars() on each parsed label sees through a
    # transform (factor(a):age -> a, age) and through backtick-quoted names.
    involved_vars <- unique(unlist(lapply(mixed, function(v) {
      expr <- tryCatch(str2lang(v), error = function(e) NULL)
      if (is.null(expr)) character(0) else all.vars(expr)
    })))
    covars <- setdiff(involved_vars, c(strata_vars, dim_terms))
    stop(fn, "(): the formula's fixed part contains the interaction term(s) ",
         paste(mixed, collapse = ", "), " between a covariate and the ",
         "stratum-defining dimension(s) ", paste(involved_dims, collapse = ", "),
         ". Only a dimension's bare main effect is removed when the null model is ",
         "derived, so this term survives into the null: the null would already adjust ",
         "for that dimension, its between-stratum variance would be deflated and the ",
         "PCV computed against the wrong baseline. The null model is not even ",
         "well-defined -- with the main effect gone the surviving term is a dimension ",
         "contrast scaled by the covariate, so the PCV depends on the covariate's ",
         "arbitrary origin (re-centring it moves the PCV by percentage points), and ",
         "for a categorical covariate the null's fixed part spans the dimension's ",
         "main effect exactly. Write the additive form (`",
         paste(c(covars, involved_dims), collapse = " + "), "`; a `*` also expands ",
         "to this interaction)",
         if (is.character(time) && length(time) == 1L && time %in% covars) {
           paste0(" -- ", fn, "() adds the dimension-by-time interactions to the ",
                  "ADJUSTED growth model itself, so writing `", involved_dims[1], ":",
                  time, "` yourself puts it in the null model too and corrupts the ",
                  "slope PCV.")
         } else {
           paste0(", or estimate the covariate-varying slopes in a separate model ",
                  "outside the decomposition.")
         },
         call. = FALSE)
  }
  stop(fn, "(): the formula's fixed part contains the interaction term(s) ",
       paste(flagged, collapse = ", "), " between the stratum-defining dimensions (",
       paste(strata_vars, collapse = ", "), "). A fixed interaction among the ",
       "stratum dimensions duplicates the intersectional stratum random intercept ",
       "(1 | ", paste(strata_vars, collapse = ":"), "): it absorbs the ",
       "between-stratum variance into fixed cell means, which pins the stratum ",
       "variance at a singular boundary and makes the PCV invalid. The MAIHDA ",
       "adjusted model takes only the dimensions' ADDITIVE main effects -- write ",
       "`", paste(strata_vars, collapse = " + "), "` (a `*` expands to the additive ",
       "terms PLUS this interaction). The intersection itself is estimated by the ",
       "stratum random effect; use decomposition = \"crossed-dimensions\" or ",
       "maihda_interactions() to quantify it.", call. = FALSE)
}

maihda_formula_with_stratum <- function(outcome, vars = character()) {
  if (!is.character(vars)) {
    stop("'vars' must be a character vector.", call. = FALSE)
  }

  fixed_terms <- vapply(vars, maihda_quote_name, character(1))
  random_term <- paste0("(1 | ", maihda_quote_name("stratum"), ")")
  rhs <- c(if (length(fixed_terms) > 0) fixed_terms else "1", random_term)

  stats::reformulate(rhs, response = maihda_quote_name(outcome))
}

maihda_is_binary_vector <- function(x) {
  if (!is.null(dim(x))) {
    return(FALSE)
  }

  x <- x[!is.na(x)]
  u <- unique(x)
  if (length(u) != 2L) {
    return(FALSE)
  }
  # A NUMERIC two-level response counts as Bernoulli only when both values are
  # whole numbers (0/1, or a 1/2-style coding recoded to 0/1). A numeric response
  # taking two NON-integer values -- e.g. the proportions 0.25 and 0.5 -- is a
  # PROPORTION of successes, the aggregated-binomial form glm()/glmer() fit with
  # weights = trial counts (documented at ?maihda_discriminatory_accuracy), NOT a
  # Bernoulli outcome. Treating it as Bernoulli would recode 0.25 -> 0 and 0.5 -> 1
  # and silently fit a different (wrong) model, so exclude it here. A response of
  # exactly 0/1 stays Bernoulli (an all-success/all-failure aggregated fit is
  # indistinguishable from Bernoulli -- write cbind(successes, failures) for it).
  # Factors, logicals and characters are categorical two-level outcomes and remain
  # binary.
  if (is.numeric(u)) {
    return(all(is.finite(u)) && all(abs(u - round(u)) < 1e-8))
  }
  TRUE
}

maihda_binary_levels <- function(x) {
  x <- x[!is.na(x)]

  if (is.factor(x)) {
    return(levels(droplevels(x)))
  }
  if (is.logical(x)) {
    return(c(FALSE, TRUE))
  }
  if (is.numeric(x)) {
    return(sort(unique(x)))
  }

  levels(factor(x))
}

maihda_binary_to_01 <- function(x) {
  levels_x <- maihda_binary_levels(x)
  key <- as.character(levels_x)
  out <- match(as.character(x), key) - 1L
  out[is.na(x)] <- NA_integer_
  as.integer(out)
}

# All levels present in a stratum dimension, in display order (factor order,
# FALSE/TRUE for logical, sorted unique for numeric). Generalises
# maihda_binary_levels() to multi-level factors so the upset matrix can lay out
# one row per level.
maihda_dim_levels <- function(x) {
  x <- x[!is.na(x)]
  if (is.factor(x)) {
    return(levels(droplevels(x)))
  }
  if (is.logical(x)) {
    return(c(FALSE, TRUE))
  }
  if (is.numeric(x)) {
    return(sort(unique(x)))
  }
  levels(factor(x))
}

# TRUE when a dimension is a clean present/absent indicator -- logical, or numeric
# coded exactly {0, 1} -- so the upset matrix can collapse it to a single
# present/absent row (the classic UpSet look). Factors (including two-level ones,
# where neither level is an "absence") and other codings get one row per level.
maihda_dim_is_indicator <- function(x) {
  if (is.logical(x)) {
    return(length(maihda_dim_levels(x)) == 2)
  }
  if (is.numeric(x)) {
    lv <- maihda_dim_levels(x)
    return(length(lv) == 2 && all(as.character(lv) %in% c("0", "1")))
  }
  FALSE
}

# Sampling/design weights are dropped by the weighted engines (WeMix, the brms
# pseudo-likelihood) whenever they are non-finite or non-positive -- the
# is.finite(w) & w > 0 rule in maihda_fit_wemix() / maihda_prepare_brms_sampling_weights().
# lme4 PRIOR weights, by contrast, only drop NA. The shared analytic-frame row mask
# (maihda_row_mask) implements the NA-only rule, so to make binary/ordinal detection
# and 0/1 recoding see exactly the rows a weighted engine fits, map the engine-excluded
# weights (non-finite or <= 0) to NA here before handing the vector to the detection
# chain. Without this a zero-weight row carrying an out-of-sample outcome value could
# flip detection (e.g. fit gaussian instead of binomial) relative to the fitted rows.
maihda_sampling_weight_mask <- function(w) {
  w <- as.numeric(w)
  w[!is.finite(w) | w <= 0] <- NA_real_
  w
}

# `...` values about to reach `fun`, renamed to the formals `fun` binds them to. R binds
# a supplied argument by exact name, then by unique PARTIAL name (to a formal before
# any `...`), then by position, so an argument the package reads or refuses by its
# exact name reaches the engine under a shorter spelling -- subs = keep becomes
# clmm()'s subset, max_iter = 0 WeMix::mix()'s max_iteration -- past every such check.
# match.call() applies R's own binding to a call carrying the same argument names with
# placeholder values, so nothing is evaluated; `supplied` are the names the caller
# passes to `fun` itself. When one name binds to nothing (a `fun` without `...`) or to
# several formals, the whole match fails, so the others are then resolved one at a
# time and cannot be hidden by it; such a name is left as given for R to refuse at the
# real call. `watch`, if given, limits renaming to those formals, for callers whose
# arguments still pass through another function (fit_maihda()) before the engine.
maihda_resolve_dot_names <- function(dot_vals, fun, supplied, watch = NULL) {
  if (length(dot_vals) == 0L) {
    return(dot_vals)
  }
  tags <- names(dot_vals)
  if (is.null(tags)) {
    tags <- rep("", length(dot_vals))
  }
  bind <- function(these) {
    probe <- as.call(c(list(quote(f)),
                       stats::setNames(as.list(seq_len(length(supplied) + length(these))),
                                       c(supplied, these))))
    matched <- tryCatch(match.call(fun, probe), error = function(e) NULL)
    if (is.null(matched)) {
      return(NULL)
    }
    bound <- as.list(matched)[-1L]
    position <- vapply(bound, as.integer, integer(1))
    names(bound)[match(length(supplied) + seq_along(these), position)]
  }
  resolved <- bind(tags)
  if (is.null(resolved)) {
    resolved <- vapply(seq_along(tags), function(i) {
      one <- if (nzchar(tags[i])) bind(tags[i])
      if (is.null(one)) tags[i] else one
    }, character(1))
  }
  if (!is.null(watch)) {
    resolved <- ifelse(resolved %in% watch, resolved, tags)
  }
  names(dot_vals) <- resolved
  dot_vals
}

# Rename forwarded `...` values that the engine would bind to subset, weights, offset or
# nAGQ -- the arguments fit_maihda(), maihda() and compare_maihda_groups() read by exact
# name for family detection, strata binning, the analytic row mask and the per-engine
# refusals -- so those reads and refusals see a partial spelling too. Resolved against
# the engine function the values will reach, with the argument names the package
# passes it; the engine may still change afterwards (an ordered outcome switches to
# "ordinal", a binary one to glmer()), which is harmless because lmer(), glmer() and
# clmm() bind subset, weights and offset alike. nAGQ is a formal of glmer() and clmm()
# but not lmer(), so a partial spelling on a Gaussian target is left as given; the
# only refusal that reads it, the estimated-theta negative binomial, always targets
# glmer(). Every other name is left for R to bind at the engine call, where
# maihda_fit_clmm() and maihda_fit_wemix() resolve them in full. One of the watched
# names supplied more than once, under any spellings, is an error. A no-op for an
# engine whose package is not installed; its own check reports that.
maihda_resolve_engine_dots <- function(dot_vals, engine, family) {
  if (length(dot_vals) == 0L || !is.character(engine) || length(engine) != 1L) {
    return(dot_vals)
  }
  binomial <- (is.character(family) && identical(family[1], "binomial")) ||
    (inherits(family, "family") && identical(family$family, "binomial"))
  target <- switch(
    engine,
    lme4 = {
      gaussian_identity <- (is.character(family) && identical(family[1], "gaussian")) ||
        (inherits(family, "family") && identical(family$family, "gaussian") &&
           identical(family$link, "identity"))
      if (gaussian_identity) {
        list(fun = lme4::lmer, supplied = c("formula", "data"))
      } else {
        list(fun = lme4::glmer, supplied = c("formula", "data", "family"))
      }
    },
    ordinal = if (requireNamespace("ordinal", quietly = TRUE)) {
      list(fun = ordinal::clmm, supplied = c("formula", "data", "link", "Hess"))
    },
    wemix = if (requireNamespace("WeMix", quietly = TRUE)) {
      list(fun = WeMix::mix,
           supplied = c("formula", "data", "weights", if (binomial) "family"))
    },
    brms = if (requireNamespace("brms", quietly = TRUE)) {
      list(fun = brms::brm, supplied = c("formula", "data", "family"))
    },
    NULL)
  if (is.null(target)) {
    return(dot_vals)
  }
  watch <- c("subset", "weights", "offset", "nAGQ")
  tags <- names(dot_vals)
  dot_vals <- maihda_resolve_dot_names(dot_vals, target$fun, target$supplied, watch = watch)
  # A partial spelling the ENGINE cannot bind at all still means the lme4-only
  # argument it abbreviates; rename it so the refusals below see it too.
  dot_vals <- maihda_resolve_unbound_lme4_dots(dot_vals, engine, target)
  # Two spellings of one argument met R's own "matched by multiple actual arguments"
  # error at the engine call; renamed alike, fit_maihda() would build that call with
  # only the first, silently -- as it already did for a name given twice. Refuse both.
  for (arg in watch) {
    hits <- which(names(dot_vals) == arg)
    if (length(hits) > 1L) {
      stop("'", arg, "' is supplied more than once (as ",
           paste0("'", tags[hits], "'", collapse = " and "), "). Supply it once.",
           call. = FALSE)
    }
  }
  dot_vals
}

# The lme4-only fitting arguments: honoured by lmer()/glmer(), refused by every
# other engine (see maihda_refuse_engine_dots()).
.maihda_lme4_only_dots <- c("weights", "subset", "offset")

# Rename a forwarded name that the NON-lme4 engine's fitting function cannot bind
# but that abbreviates one of the lme4-only arguments, so the refusals read it under
# that name. Resolving against the engine alone leaves such a name untouched --
# WeMix::mix() and brms::brm() have no subset/offset argument (and mix()'s weights is
# already supplied by the package), and clmm() has no offset -- and the engines then
# treat it very differently: mix() stops with "unused argument" and the whole vector
# deparsed into the message, brm() passes it to the sampler, which stops only after
# compiling ("passing unknown arguments: subs."), and clmm() FITS, silently without
# the offset, warning only that it ignored an "unknown control element". A name the
# engine DOES bind keeps its binding (brms `w = 500` is warmup, not weights), and an
# exact formal name is left alone. lmer() is the reference because it takes all three
# and has no `...`, so only a genuine abbreviation of them resolves.
maihda_resolve_unbound_lme4_dots <- function(dot_vals, engine, target) {
  tags <- names(dot_vals)
  if (identical(engine, "lme4") || is.null(tags)) {
    return(dot_vals)
  }
  engine_formals <- names(formals(target$fun))
  resolves_to <- function(tag, fun, supplied, watch = NULL) {
    names(maihda_resolve_dot_names(stats::setNames(list(NULL), tag), fun, supplied,
                                   watch = watch))
  }
  for (i in seq_along(tags)) {
    tag <- tags[i]
    if (!nzchar(tag) || tag %in% .maihda_lme4_only_dots || tag %in% engine_formals) {
      next
    }
    if (!identical(resolves_to(tag, target$fun, target$supplied), tag)) {
      next                                  # the engine binds it: leave it alone
    }
    as_lme4 <- resolves_to(tag, lme4::lmer, c("formula", "data"),
                           watch = .maihda_lme4_only_dots)
    if (as_lme4 %in% .maihda_lme4_only_dots) {
      names(dot_vals)[i] <- as_lme4
    }
  }
  dot_vals
}

# Refuse the lme4-only fitting arguments on an engine that does not take them, with
# the engine's own guidance. Shared by fit_maihda() -- which refuses them before the
# fit -- and compare_maihda_groups(), which would otherwise turn one refusal into a
# failed fit, and a warning, for every group. A no-op for lme4 and for dots carrying
# none of them.
maihda_refuse_engine_dots <- function(engine, dot_vals) {
  unsupported <- intersect(.maihda_lme4_only_dots, names(dot_vals))
  if (length(unsupported) == 0L || !engine %in% c("wemix", "brms", "ordinal")) {
    return(invisible(TRUE))
  }
  advice <- if (identical(engine, "brms")) {
    paste0("brms takes weighting and offset information as formula addition ",
           "terms -- put offset(.) or weights(.) in the model formula, pass ",
           "design weights via 'sampling_weights', and prefilter 'data' instead ",
           "of using 'subset'.")
  } else {
    "Subset or transform the data before fitting."
  }
  stop("Argument(s) not supported by engine = \"", engine, "\": ",
       paste(unsupported, collapse = ", "), ". ", advice, call. = FALSE)
}

# Refuse the lme4 control settings that fit the model on scaled covariates: autoscale =
# TRUE and the values of check.scaleX that rescale. lme4 leaves such a fit on the scaled
# design and has only some of its methods convert to the units of the data, so whatever
# multiplies a design by the coefficients (predictions, contrasts, views, simulated outcomes,
# the marginal mean behind the VPC of a count model) would mix the two. Nor is the fit always
# the one asked for: autoscale centres the columns of a design without an intercept, which is
# another model, and glmer.nb() restarts its search at the converted coefficients and can miss
# the maximum. Shared by fit_maihda() and compare_maihda_groups(), as
# maihda_refuse_engine_dots() is. A no-op for the other engines, whose `control` is their own.
maihda_refuse_lme4_scaling <- function(engine, dot_vals) {
  if (!identical(engine, "lme4")) {
    return(invisible(TRUE))
  }
  control <- maihda_resolve_dot_names(dot_vals, lme4::lmer, c("formula", "data"),
                                      watch = "control")[["control"]]
  # lmer() takes a plain list as the arguments of lmerControl(). glmer() stops on any, with
  # an error that does not say why: read as those of glmerControl(), it gets the reason given
  # below. A list that neither function takes is left to lme4's own error.
  if (is.list(control) && !inherits(control, "merControl")) {
    read_by <- function(make) {
      tryCatch(suppressWarnings(do.call(make, control)), error = function(e) NULL)
    }
    as_lmer <- read_by(lme4::lmerControl)
    control <- if (is.null(as_lmer)) read_by(lme4::glmerControl) else as_lmer
  }
  checks <- if (is.list(control)) control$checkControl
  scale_x <- checks$check.scaleX
  setting <- if (isTRUE(as.logical(checks$autoscale))) {
    "autoscale = TRUE"
  } else if (isTRUE(scale_x %in% c("silent.rescale", "message+rescale", "warn+rescale"))) {
    paste0("check.scaleX = \"", scale_x, "\"")
  }
  if (is.null(setting)) {
    return(invisible(TRUE))
  }
  stop("lme4's ", setting, " is not supported: it leaves the fitted model on scaled ",
       "covariates, which predictions, contrasts and plots made from it do not allow for. ",
       "Rescale covariates in the formula or in 'data' instead, for example ",
       "scale(income) or I(income / 1000).", call. = FALSE)
}

# Refuse prior weights other than 1 on a negative-binomial lme4 model. lme4 multiplies only the
# first term of that family's log density by the weights (negativeBinomialDist::aic() in its
# src/glmFamily.cpp), so what glmer() and glmer.nb() maximise is no likelihood: the
# between-stratum variance often comes out as 0, and theta far off, with at most lme4's message
# on a singular fit. With a given theta and nAGQ > 1, lme4 before 2.1-0 has the estimates right,
# but not the term that completes the log-likelihood in maihda_ic()
# (maihda_glmer_saturated_loglik()). MASS::neg.bin() is not concerned: lme4 does not know its
# name, "Negative Binomial", and calls the family's own R functions. Every weight on `rows`
# counts, the rows the call selects (NULL for all), also where a missing value seems to drop the
# row: lme4 fits it beside is.na(x), or under na.action = na.pass. Shared by fit_maihda() and
# compare_maihda_groups(), as maihda_refuse_engine_dots() is.
maihda_refuse_negbin_weights <- function(engine, family, weights, rows = NULL) {
  # lme4 has an error of its own for a list.
  if (!identical(engine, "lme4") || is.null(weights) || !is.atomic(weights) ||
      !identical(maihda_normalize_family_name(family$family), "negbinomial")) {
    return(invisible(TRUE))
  }
  # lme4 reads TRUE / FALSE, text and the codes of a factor as numbers. A row without a weight
  # is not fitted.
  weights <- suppressWarnings(as.numeric(weights))
  if (!is.null(rows)) {
    weights <- weights[rows]
  }
  if (all(abs(weights - 1) <= sqrt(.Machine$double.eps), na.rm = TRUE)) {
    return(invisible(TRUE))
  }
  stop("engine = \"lme4\" cannot fit a negative-binomial model with 'weights' other than 1: ",
       "lme4 applies them to only one term of the log-likelihood and returns a wrong model, ",
       "often with a between-stratum variance of 0. If each weight is a number of rows, ",
       "repeat the rows instead, as in data[rep(seq_len(nrow(data)), w), ]. engine = \"brms\" ",
       "takes any weights, with family = \"negbinomial\" and the outcome written as ",
       "y | weights(w).", call. = FALSE)
}

# `text`, what an lme4 fit raises or prints, without the advice to set autoscale = TRUE that
# lme4's warning about covariates on very different scales ends with, which
# maihda_refuse_lme4_scaling() refuses. The advice to rescale them stays. Any other text
# comes back untouched, whatever its encoding.
maihda_drop_autoscale_advice <- function(text) {
  if (!isTRUE(grepl("autoscale = TRUE", text, fixed = TRUE, useBytes = TRUE))) {
    return(text)
  }
  sub("\\s*You may also use \\(g\\)lmerControl\\(autoscale = TRUE\\)[^\n]*", "", text)
}

# Design weights and lme4 PRECISION weights are different things and may not be
# combined. Shared by fit_maihda() and compare_maihda_groups() (whose per-group fits
# would otherwise each report this).
maihda_check_weights_conflict <- function(sampling_weights, dot_vals) {
  if (!is.null(sampling_weights) && "weights" %in% names(dot_vals)) {
    stop("Supply either 'sampling_weights' (design weights) or 'weights' ",
         "(precision weights), not both.", call. = FALSE)
  }
  invisible(TRUE)
}

# lme4 PRECISION weights (weights=) that are zero -- or negative / non-finite --
# carry no information, but lmer does NOT drop such a row: its criterion is then Inf
# whatever the variances are, and it returns its starting value, a raw spread of the
# outcome that ignores the weights and counts the row (logLik -Inf, NA gradient),
# while the residual-variance helper silently discards the zero weight and still
# reports a finite VPC. Map those weights to NA -- the case lme4 DOES drop,
# reproducing the row-removed fit exactly -- so binary/ordinal (family) detection,
# strata auto-binning, the analytic-size checks (min_group_n), and the fit all key off
# the SAME analytic sample. The weights are read as numbers first
# (maihda_weights_as_numbers(), which is given `rows`). Only the lme4 path takes
# precision weights; wemix and brms reject them, so this is a no-op there, and for a NULL
# value. Weights of the wrong length are left for lme4 to refuse. Returns the (possibly
# remapped) weights and warns once -- tagged with `fn` -- when any row is remapped.
# Shared by fit_maihda(), compare_maihda_groups(), maihda() and maihda_describe() so the
# four cannot drift apart: the high-level APIs had each re-derived the analytic sample
# WITHOUT this normalization, letting an invalid precision weight flip the detected
# family/engine and inflate a group's analytic n.
maihda_normalize_precision_weights <- function(weights_value, n, engine, fn, rows = NULL) {
  if (is.null(weights_value) || identical(engine, "wemix") || identical(engine, "brms")) {
    return(weights_value)
  }
  weights_value <- maihda_weights_as_numbers(weights_value, fn, rows)
  if (length(weights_value) != n) {
    return(weights_value)
  }
  bad_w <- !is.na(weights_value) & !(is.finite(weights_value) & weights_value > 0)
  if (any(bad_w)) {
    warning(sprintf(paste0("%s: dropped %d row(s) with a non-positive or ",
                           "non-finite precision weight ('weights') before ",
                           "fitting (a zero weight otherwise degenerates the ",
                           "lme4 fit)."), fn, sum(bad_w)), call. = FALSE)
    weights_value[bad_w] <- NA_real_
  }
  weights_value
}

# Precision weights as numbers. lme4 applies as.numeric() to weights of any type, so TRUE / FALSE
# (a row filter), a time span and text ("12") pass for weights there too. Numbers come back as
# they are. Blank text, "NA" and "NaN" are missing weights, as as.numeric() has them; lme4 itself
# stops on them. Other text that is no number, such as "1,234", would become a missing weight
# too, and its row would leave the fit without a word: it is an error, as are a factor, whose
# codes are no weights, and a list or anything else that holds no numbers. Only a row of the
# model counts for that: `rows` says which rows are in it whatever they weigh
# (maihda_lme4_rows()). It is evaluated where there is such text and nowhere else.
maihda_weights_as_numbers <- function(weights, fn, rows = NULL) {
  if (is.numeric(weights)) {
    return(weights)
  }
  if (!is.atomic(weights) || is.factor(weights) || is.complex(weights)) {
    stop(fn, ": 'weights' must be numbers, not an object of class \"", class(weights)[1L], "\".",
         if (is.factor(weights)) " Convert the factor with as.numeric(as.character(.)).",
         call. = FALSE)
  }
  no_number <- maihda_weights_no_number(weights)
  if (any(no_number) && length(rows) == length(weights)) {
    no_number <- no_number & rows
  }
  if (any(no_number)) {
    values <- unique(weights[no_number])
    stop(fn, ": 'weights' is text that is not a number: ",
         paste0("\"", utils::head(values, 3), "\"", collapse = ", "),
         if (length(values) > 3) ", ...", ". ",
         if (length(weights) == 1L) "Name a column without quotes."
         else "Convert the column to numbers first.", call. = FALSE)
  }
  suppressWarnings(as.numeric(weights))
}

# Which weights are text that is neither a number nor a missing value.
maihda_weights_no_number <- function(weights) {
  if (!is.character(weights)) {
    return(logical(length(weights)))
  }
  numbers <- suppressWarnings(as.numeric(weights))
  is.na(numbers) & !is.nan(numbers) & !is.na(weights) &
    !grepl("^\\s*(NA)?\\s*$", weights, useBytes = TRUE)
}

# The rows of `data` that an lme4 fit of `formula` takes whatever they weigh, and never fewer, so
# that maihda_weights_as_numbers() overlooks no text in them. As in lme4, the model frame is
# built on all rows, with a covariance structure such as us(1 | g) read as (1 | g), and `subset`
# chooses among its rows; where base R cannot build it, only `subset` and `offset` count.
# `extra_vars` are the context, id and time columns, which the formula does not carry yet.
maihda_lme4_rows <- function(formula, data, subset = NULL, offset = NULL, extra_vars = NULL) {
  rows <- maihda_row_mask(data, subset = subset, offset = offset)
  in_frame <- tryCatch(
    maihda_analytic_keep_mask(
      reformulas::noSpecials(formula, delete = FALSE, specials = c("us", "cs", "diag", "ar1")),
      data),
    error = function(e) NULL)
  if (!is.null(in_frame)) {
    rows <- rows & in_frame
  }
  extra_vars <- intersect(extra_vars, names(data))
  if (length(extra_vars) > 0) {
    rows <- rows & stats::complete.cases(data[, extra_vars, drop = FALSE])
  }
  rows
}

# The precision weights in `dot_vals`, the engine arguments of the lme4 fit that `fit_call` makes
# in `fit_env`, divided by their mean over the rows of the fit where lme4 estimates a dispersion
# with them (maihda_glmer_estimates_dispersion()). lme4 divides the deviance by the sum of the
# weights where the number of rows belongs (https://github.com/lme4/lme4/issues/1061). Weights
# that average c make the dispersion about c times too small and each row about c times too
# informative: the stratum variances and the PCV move, the standard errors of the strata shrink,
# and with a sum below the rank of the design the estimates break down. Weights that average 1
# add up to the number of rows. Only the ratios of precision weights say anything about the rows,
# so nothing is lost, and the dispersion becomes that of a row of average weight. Weights that
# average 1 already, and those of every other model, come back as they are. The weights are
# numbers above 0 or missing here (maihda_normalize_precision_weights()).
maihda_scale_precision_weights <- function(dot_vals, fit_call, fit_env, family) {
  weights <- dot_vals[["weights"]]
  control <- maihda_resolve_dot_names(dot_vals, lme4::glmer, c("formula", "data", "family"),
                                      watch = "control")[["control"]]
  if (!maihda_glmer_estimates_dispersion(family, control)) {
    return(weights)
  }
  # The rows are those of lme4's own model frame. What building it raises, the fit raises again.
  fit_call[[1L]] <- quote(lme4::glFormula)
  frame <- tryCatch(suppressMessages(suppressWarnings(eval(fit_call, fit_env)))$fr,
                    error = function(e) NULL)
  average <- mean(as.numeric(stats::model.weights(frame)))
  if (!is.finite(average) || abs(average - 1) <= sqrt(.Machine$double.eps)) {
    return(weights)
  }
  as.numeric(weights) / average
}

# Logical keep-mask over `n` rows reproducing the row selection lme4/brms apply
# before fitting: an (already-evaluated) `subset` value -- logical (recycled,
# NA -> drop), positive/negative numeric indices, or character row names -- the
# removal of rows whose (already-evaluated) prior `weights` is NA, and the removal
# of rows whose (already-evaluated) external `offset` is NA. lme4 puts the offset in
# its model frame, so na.omit drops offset-NA rows exactly as it drops weight-NA and
# response/covariate-NA rows; folding the offset in here keeps binary/ordinal family
# detection, 0/1 recoding, strata auto-binning and longitudinal centering keyed off
# the SAME analytic sample the engine fits. Without it an offset-NA row carrying an
# out-of-sample outcome value flips the family (e.g. gaussian instead of binomial),
# or an out-of-range occasion mis-anchors the growth time-centering. Subset, weights
# and offset arrive as VALUES (resolved with the data mask in fit_maihda) so this
# helper never needs to evaluate user expressions.
maihda_row_mask <- function(data, subset = NULL, weights = NULL, offset = NULL) {
  n <- nrow(data)
  keep <- rep(TRUE, n)
  if (!is.null(subset)) {
    if (is.logical(subset)) {
      s <- if (length(subset) == n) subset else rep_len(subset, n)
      keep <- keep & !is.na(s) & s
    } else if (is.numeric(subset)) {
      sel <- logical(n)
      idx <- tryCatch(seq_len(n)[subset], error = function(e) integer(0))
      idx <- idx[!is.na(idx) & idx >= 1L & idx <= n]
      sel[idx] <- TRUE
      keep <- keep & sel
    } else if (is.character(subset)) {
      keep <- keep & (rownames(data) %in% subset)
    }
  }
  if (!is.null(weights) && length(weights) == n) {
    keep <- keep & !is.na(weights)
  }
  if (!is.null(offset) && length(offset) == n) {
    keep <- keep & !is.na(offset)
  }
  keep
}

# Expand an (already-evaluated) `subset` value into a full-length logical mask over
# `n` rows. EVERY supported form -- numeric row indices (e.g. c(1:10, 31:40)), a
# recycled logical mask, and character row names -- is resolved to a positional mask
# GLOBAL to the data the subset was written against (index/name k means the k-th /
# name-matched row of that data). They must be turned into a full-length mask BEFORE
# being sliced per group, otherwise the same vector is silently reinterpreted
# relative to each subgroup and selects the wrong rows. Mirrors the subset handling
# in maihda_row_mask(). A character subset is resolved against `row_names` (the
# original data's row names) by exact %in%, exactly as maihda_row_mask() does, for
# two reasons: (1) it becomes positional like the others, so the per-group slicing
# (slice_full / slice_dots_for_group) and the min_group_n guard treat it identically
# to a numeric/logical subset -- previously a character vector's length != n made the
# guard drop it (slice_full -> NULL) while the whole vector was still forwarded to the
# fit, so guard and fit diverged; (2) lme4/brms then receive a plain logical rather
# than a raw character vector, avoiding base `[`'s character row-indexing, which
# partial-matches and inserts phantom NA rows once per-group slicing has de-duplicated
# row names (r40 -> r40.1), silently pulling in the wrong observations. `row_names` is
# NULL only when a caller cannot supply them, in which case the character vector is
# returned unchanged (prior behaviour). NULL subset stays NULL.
maihda_normalize_subset <- function(subset, n, row_names = NULL) {
  if (is.null(subset)) {
    return(NULL)
  }
  if (is.logical(subset)) {
    mask <- if (length(subset) == n) subset else rep_len(subset, n)
    mask[is.na(mask)] <- FALSE
    return(mask)
  }
  if (is.numeric(subset)) {
    mask <- logical(n)
    # Let base R validate the numeric subscripts rather than swallowing its error.
    # `seq_len(n)[subset]` only errors on a genuinely invalid subset -- mixing
    # positive and negative indices (e.g. c(-1, 2)), or mixing NA with negative
    # indices; out-of-range indices merely yield NA, which is filtered below. The old
    # tryCatch(..., error = integer(0)) collapsed those invalid subsets to an empty
    # mask, so compare_maihda_groups()/maihda() silently fit zero rows (every group
    # reported as skipped, n = 0) instead of erroring like base R and a bare fit do.
    idx <- tryCatch(
      seq_len(n)[subset],
      error = function(e) stop("invalid 'subset': ", conditionMessage(e),
                               call. = FALSE))
    idx <- idx[!is.na(idx) & idx >= 1L & idx <= n]
    mask[idx] <- TRUE
    return(mask)
  }
  if (is.character(subset)) {
    if (is.null(row_names) || length(row_names) != n) {
      return(subset)
    }
    return(row_names %in% subset)
  }
  subset
}

# The analytic model frame lme4/brms will actually fit: response and fixed-effect
# transformations are applied, the grouping variables are retained, any `subset` is
# honoured, rows with a missing prior weight are dropped, and rows missing after
# those transformations are dropped (na.omit). This is what the family
# auto-detection and the 0/1 recoding key off, so they see the rows `formula` leaves
# rather than the raw columns -- which ignore transformations (e.g. log(x) of a
# non-positive value), subsetting, and weight-based row removal. The family is chosen
# before a `context`, an id or a time enters the formula, so callers name those columns
# in `extra_vars`. Each joins the frame as a further term, as lme4 will see it: the
# response is evaluated first and na.omit then drops a row missing any of them, which
# matters for a response computed from its whole column, such as I(z > median(z)).
# With `value_rows = TRUE`, a frame that base R cannot build on those rows, as
# poly(x, 2) stops on a missing x, is built on the rows on which every variable of the
# frame has a value (maihda_frame_value_rows()), as maihda_analytic_keep_mask() builds
# it. Returns NULL when the frame cannot be built (callers fall back to a raw check).
maihda_analytic_model_frame <- function(formula, data, subset = NULL,
                                        weights = NULL, offset = NULL,
                                        extra_vars = NULL, value_rows = FALSE) {
  keep <- maihda_row_mask(data, subset = subset, weights = weights, offset = offset)
  data <- data[keep, , drop = FALSE]

  fr_form <- tryCatch(reformulas::subbars(formula), error = function(e) NULL)
  if (is.null(fr_form)) {
    return(NULL)
  }
  rhs <- length(fr_form)
  for (v in intersect(extra_vars, names(data))) {
    fr_form[[rhs]] <- call("+", fr_form[[rhs]], as.name(v))
  }
  environment(fr_form) <- environment(formula)
  frame_on <- function(d) {
    tryCatch(
      stats::model.frame(fr_form, data = d, na.action = stats::na.omit),
      error = function(e) NULL
    )
  }
  fr <- frame_on(data)
  if (is.null(fr) && value_rows) {
    rows <- tryCatch(maihda_frame_value_rows(fr_form, data), error = function(e) NULL)
    if (!is.null(rows) && any(rows)) {
      fr <- frame_on(data[rows, , drop = FALSE])
    }
  }
  fr
}

# Logical keep-mask (over the rows of `data`) selecting exactly the rows that survive
# into the analytic model frame above: rows kept by the subset / prior-weight row mask
# AND not dropped by na.omit once the formula's response and fixed-effect
# transformations are applied. This is maihda_analytic_model_frame()'s row selection
# exposed as a position-based mask (the na.action indices are mapped back to original
# rows, so it does not rely on rownames being preserved), letting the wemix/ordinal
# engines prefilter `data` to the rows their fit actually uses. A raw
# complete.cases() over the formula's columns misses NAs that only appear after a
# transformed term (e.g. log(x) of x <= 0), so the stored frame and the engine's
# fitted rows could disagree. Where base R cannot build the frame on those rows, as
# poly(x, 2) stops on a missing x, it is built on the rows on which every variable of
# the frame has a value (maihda_frame_value_rows()); given those rows, the engine's own
# frame drops no row. Returns NULL when the frame cannot be built even then (callers
# fall back to a raw complete.cases()).
maihda_analytic_keep_mask <- function(formula, data, subset = NULL, weights = NULL,
                                      offset = NULL) {
  premask <- maihda_row_mask(data, subset = subset, weights = weights, offset = offset)
  fr_form <- tryCatch(reformulas::subbars(formula), error = function(e) NULL)
  if (is.null(fr_form)) {
    return(NULL)
  }
  environment(fr_form) <- environment(formula)
  frame_on <- function(rows) {
    tryCatch(
      stats::model.frame(fr_form, data = data[rows, , drop = FALSE],
                         na.action = stats::na.omit),
      error = function(e) NULL
    )
  }
  mf <- frame_on(premask)
  if (is.null(mf)) {
    premask[premask] <- maihda_frame_value_rows(fr_form, data[premask, , drop = FALSE])
    mf <- frame_on(premask)
  }
  if (is.null(mf)) {
    return(NULL)
  }
  keep <- premask
  omit <- attr(mf, "na.action")
  if (!is.null(omit)) {
    # `omit` indexes rows WITHIN data[premask, ]; map those positions back to the
    # corresponding original rows before clearing them.
    kept_idx <- which(premask)
    keep[kept_idx[as.integer(omit)]] <- FALSE
  }
  keep
}

# The rows of `data` on which every variable of the model frame `fr_form` has a value,
# each variable evaluated by itself (maihda_rows_with_value()): over all rows, so that
# is.na(x) has a value in a row with a missing x, and over the rows with a value in each
# column the variable names, so that x / sd(x) has one there although sd(x) is NA over
# all rows.
maihda_frame_value_rows <- function(fr_form, data) {
  env <- environment(fr_form)
  vars <- tryCatch(as.list(attr(stats::terms(fr_form), "variables"))[-1],
                   error = function(e) list())
  ok <- rep(TRUE, nrow(data))
  for (v in vars) {
    # Only a probe: the frame built on the rows it finds, and the engine, warn as usual.
    has <- suppressWarnings(maihda_rows_with_value(list(v), data, env))
    cols <- intersect(all.vars(v), names(data))
    if (length(cols) > 0) {
      own <- stats::complete.cases(data[, cols, drop = FALSE])
      if (any(own) && !all(own)) {
        has[own] <- suppressWarnings(
          maihda_rows_with_value(list(v), data[own, , drop = FALSE], env))
      }
    }
    ok <- ok & has
  }
  ok
}

# The rows WeMix::mix() keeps before it evaluates a term: those with a value in every
# column the formula names, also one that only is.na(x) uses.
maihda_wemix_named_rows <- function(formula, data) {
  vars <- intersect(all.vars(formula), names(data))
  if (length(vars) == 0L) {
    return(rep(TRUE, nrow(data)))
  }
  stats::complete.cases(data[, vars, drop = FALSE])
}

# The rows whose values set the auto-bin cut-points of make_strata() (its `bin_rows`):
# the rows the fit uses, so fitting `data` bins exactly as fitting the analytic rows
# alone. That is the analytic keep mask of `formula` -- `subset`, a missing weight or
# offset, a missing value of a term, transformed terms such as log(x) included --
# less the rows with a missing value in `extra_vars`: the context, id and time
# columns, which the engines drop too but which the formula does not carry yet when
# the strata are built. WeMix::mix() first leaves out the rows with a missing value in a
# column the formula names (maihda_wemix_named_rows()), so for engine = "wemix" the mask
# is taken over the rest; where base R cannot build the frame there, those rows stand in
# for it. brms drops rows by a rule of its own
# (maihda_brms_complete_rows()), used for engine = "brms" and, without an `engine`
# (maihda_describe() on a formula), where base R cannot build the model frame, as with
# a brms term such as `y | trials(n)` or `s(x)`. For any other engine the complete
# cases of the formula's columns stand in for a frame that cannot be built. Shared by
# fit_maihda(), compare_maihda_groups() and maihda_describe(), so the three bin on the
# same rows; compare_maihda_groups() also counts each group's analytic rows with it,
# and the wemix engine takes its rows from it.
maihda_strata_bin_rows <- function(formula, data, subset = NULL, weights = NULL,
                                   offset = NULL, extra_vars = NULL, engine = NULL) {
  keep <- if (identical(engine, "wemix")) {
    named <- maihda_row_mask(data, subset = subset, weights = weights, offset = offset) &
      maihda_wemix_named_rows(formula, data)
    frame_rows <- tryCatch(maihda_analytic_keep_mask(formula, data, subset = named),
                           error = function(e) NULL)
    if (is.null(frame_rows)) named else frame_rows
  } else if (!identical(engine, "brms")) {
    tryCatch(
      maihda_analytic_keep_mask(formula, data, subset = subset, weights = weights,
                                offset = offset),
      error = function(e) NULL)
  }
  if (is.null(keep)) {
    keep <- maihda_row_mask(data, subset = subset, weights = weights, offset = offset)
    if (is.null(engine) || identical(engine, "brms")) {
      keep[keep] <- maihda_brms_complete_rows(formula, data[keep, , drop = FALSE])
    } else {
      vars <- intersect(all.vars(formula), names(data))
      if (length(vars) > 0) {
        keep <- keep & stats::complete.cases(data[, vars, drop = FALSE])
      }
    }
  }
  extra_vars <- intersect(extra_vars, names(data))
  if (length(extra_vars) > 0) {
    keep <- keep & stats::complete.cases(data[, extra_vars, drop = FALSE])
  }
  keep
}

# The model response over the analytic sample (post-transformation, post-NA,
# post-subset, post-weight-NA and post-offset-NA), less the rows missing one of
# `extra_vars` (see maihda_analytic_model_frame()).
#
# The response is EVALUATED, so an expression is classified by what it computes
# rather than refused for not being a bare column. It used to short-circuit on
# !is.symbol(formula[[2]]), which made every caller blind to an expression: the
# same Bernoulli outcome spelled I(ly > 0.9) instead of a precomputed column was
# reported by maihda_response_is_binary() as NOT binary, so fit_maihda()
# auto-detected gaussian for it, maihda_describe() called it continuous, and the
# wemix engine refused it with a message about AGGREGATED binomial responses --
# which it is not. An aggregated response is still excluded, but now because of
# what it evaluates to and not how it is written: cbind(s, f) is a matrix, which
# maihda_is_binary_vector() rejects on its dim(), and a proportion such as
# I(s / n) is non-integral, which it rejects on its values.
#
# For engine = "brms" the frame also leaves out the rows brms drops
# (maihda_strata_bin_rows()), such as one with a missing x beside is.na(x): they join it
# as one more term, so the frame can only lose rows, and where it loses none that brms
# keeps, the response is base R's. Where base R cannot build the frame, as beside s(x)
# or (1 |id| g) or for `y | weights(w)`, or where its frame loses rows brms keeps, as
# the rows with a missing x of y ~ z - x (x is in no term), the outcome left of `|` is
# evaluated by itself on the rows brms keeps, as brms evaluates it.
# Without an `engine` (maihda_describe() on a formula) the same
# holds, with the rows maihda_strata_bin_rows() gives for no engine. The successes of
# `y | trials(n)` are no outcome of their own and give NULL. For any other engine, a
# frame that base R cannot build on every row, as poly(x, 2) stops on a missing x, is
# built on the rows on which each of its variables has a value, the rows
# maihda_analytic_keep_mask() keeps and the ordinal and wemix engines fit; one that
# cannot be built even there gives NULL.
#
# NOTE for the binomial path: maihda_prepare_binomial_response() recodes
# data[[outcome]] BY NAME and so applies to bare columns only (y of a brms
# `y | weights(w)` is one). An expression therefore reaches the engine exactly as
# it evaluates -- fine for a logical, 0/1 or two-level factor, not for a character
# or a 1/2 coding, which fit_maihda() refuses explicitly rather than letting the
# engine raise a confusing error (see maihda_binomial_expression_is_engine_ready).
maihda_analytic_response <- function(formula, data, subset = NULL,
                                     weights = NULL, offset = NULL,
                                     extra_vars = NULL, engine = NULL) {
  if (length(formula) != 3L) {
    return(NULL)
  }
  keep <- NULL
  if (is.null(engine) || identical(engine, "brms")) {
    keep <- maihda_strata_bin_rows(formula, data, subset = subset, weights = weights,
                                   offset = offset, extra_vars = extra_vars,
                                   engine = engine)
    data[[".maihda_kept"]] <- ifelse(keep, TRUE, NA)
    extra_vars <- c(extra_vars, ".maihda_kept")
  }
  fr <- maihda_analytic_model_frame(formula, data, subset = subset,
                                    weights = weights, offset = offset,
                                    extra_vars = extra_vars,
                                    value_rows = is.null(keep))
  if (is.null(fr) && !is.null(keep) &&
      !"trials" %in% maihda_brms_addition_terms(formula)) {
    formula[[2]] <- maihda_describe_response_expr(formula)
    formula[[3]] <- 1
    fr <- maihda_analytic_model_frame(formula, data, subset = keep)
  }
  if (!is.null(fr) && !is.null(keep) && nrow(fr) < sum(keep)) {
    formula[[2]] <- maihda_describe_response_expr(formula)
    formula[[3]] <- 1
    fr <- maihda_analytic_model_frame(formula, data, subset = keep)
  }
  if (is.null(fr)) {
    return(NULL)
  }
  tryCatch(stats::model.response(fr), error = function(e) NULL)
}

# TRUE when a two-level response can go to glmer()/WeMix::mix() as it stands,
# i.e. without the 0/1 recoding that maihda_prepare_binomial_response() performs
# for a bare column. A logical, a 0/1 numeric and a two-level factor all qualify
# (base R's binomial families accept each). A CHARACTER vector does not -- both
# engines stop with "response must be numeric or factor" -- and neither does a
# two-value numeric that is not 0/1, such as a 1/2 coding, which stops with
# "y values must be 0 <= y <= 1". Only consulted for an EXPRESSION response,
# since a bare column is recoded before it gets here.
maihda_binomial_expression_is_engine_ready <- function(resp) {
  if (is.null(resp) || !is.null(dim(resp))) {
    return(FALSE)
  }
  if (is.logical(resp) || is.factor(resp)) {
    return(TRUE)
  }
  if (is.numeric(resp)) {
    u <- unique(resp[!is.na(resp)])
    return(all(u %in% c(0, 1)))
  }
  FALSE
}

# Recode a vector to 0/1 using exactly two reference levels: the first level
# becomes 0, the second becomes 1, and anything else (including NA) becomes NA.
maihda_recode_to_01 <- function(x, levels_2) {
  key <- as.character(levels_2)
  as.integer(match(as.character(x), key) - 1L)
}

maihda_prepare_binomial_response <- function(data, formula, subset = NULL,
                                             weights = NULL, offset = NULL,
                                             engine = NULL) {
  # The outcome column of a brms `y | weights(w)` is y.
  response <- if (identical(engine, "brms")) {
    maihda_describe_response_expr(formula)
  } else {
    formula[[2]]
  }
  if (!is.symbol(response)) {
    return(data)
  }

  outcome <- as.character(response)
  # Recode against the analytic sample lme4/glmer actually fits (transformations
  # applied; rows excluded by `subset`, a missing weight, a missing offset, or
  # missingness dropped), matching the binary detection in fit_maihda(). A
  # character/factor outcome whose
  # third value appears only on excluded rows is still recoded to 0/1; the
  # out-of-sample value becomes NA (and is dropped) rather than left as a stray
  # level that glmer() would reject.
  resp <- maihda_analytic_response(formula, data, subset = subset,
                                   weights = weights, offset = offset,
                                   engine = engine)
  if (!outcome %in% names(data) || is.null(resp) ||
      !maihda_is_binary_vector(resp)) {
    return(data)
  }

  analytic_levels <- maihda_binary_levels(resp)
  data[[outcome]] <- maihda_recode_to_01(data[[outcome]], analytic_levels)

  # Record (and surface) which level became the modeled event (= 1). The mapping
  # follows base glm/glmer convention -- for a character outcome the levels are
  # alphabetical, for a factor the declared level order -- so "case"/"control"
  # could map either way depending on the column type. That is easy to invert
  # silently, especially when family = "binomial" is passed explicitly (no
  # auto-detect warning fires), so we attach the mapping to the data (fit_maihda()
  # stores it on the model as $response_recoding) and emit one informational
  # message. A response already coded 0/1 is a no-op and stays silent.
  recoding <- data.frame(
    level = as.character(analytic_levels),
    value = c(0L, 1L),
    role = c("reference", "event"),
    stringsAsFactors = FALSE
  )
  attr(data, "response_recoding") <- recoding
  if (!identical(as.character(analytic_levels), c("0", "1"))) {
    message(sprintf(
      "Binary outcome '%s' recoded to 0/1: '%s' = 0 (reference), '%s' = 1 (modeled event). %s",
      outcome, analytic_levels[1], analytic_levels[2],
      "Set the factor levels (or supply a 0/1 outcome) to control which level is the event."
    ))
  }
  data
}

# TRUE only when the model response is a single two-level (Bernoulli) vector.
# Aggregated binomial responses such as cbind(success, failure) or `y | trials(n)`
# are not one, so they return FALSE and must remain a binomial() model.
#
# The check is evaluated on the analytic sample lme4/brms actually fits -- the
# model frame after transformations, missing-row dropping, any `subset`, and the
# removal of rows with a missing prior weight or a missing value in `extra_vars` (a
# context, id or time column the formula does not hold yet) -- so a response that is
# 0/1 only once excluded rows are removed is still recognised as Bernoulli. `engine`
# as in maihda_analytic_response().
maihda_response_is_binary <- function(formula, data, subset = NULL,
                                      weights = NULL, offset = NULL,
                                      extra_vars = NULL, engine = NULL) {
  resp <- maihda_analytic_response(formula, data, subset = subset,
                                   weights = weights, offset = offset,
                                   extra_vars = extra_vars, engine = engine)
  if (is.null(resp)) {
    return(FALSE)
  }
  maihda_is_binary_vector(resp)
}

# The model whose outcome may not take one value only: "binomial" for a binomial or
# quasibinomial family under engine = "brms" or "wemix", "Bernoulli" for
# brms::bernoulli() under engine = "brms", NULL otherwise. glmer() refuses a constant
# response itself (glmerControl(check.response.not.const = )).
maihda_constant_binary_model <- function(engine, family) {
  fam <- family$family
  if (engine %in% c("brms", "wemix") && fam %in% c("binomial", "quasibinomial")) {
    return("binomial")
  }
  if (identical(engine, "brms") && identical(fam, "bernoulli")) {
    return("Bernoulli")
  }
  NULL
}

# The one value and the number of rows of an outcome that has a single value on the
# analytic sample (no event, or nothing but events), or NULL. `model` is the answer of
# maihda_constant_binary_model(). A matrix (cbind()) is no such outcome, and
# `y | trials(n)` gives no response. Under "binomial", as in maihda_is_binary_vector(),
# neither is a numeric value that is not a finite whole number (a proportion); under
# "Bernoulli" any single value is one, as brms codes it 0 or 1. Other arguments as in
# maihda_response_is_binary().
maihda_constant_binary_response <- function(formula, data,
                                            model = c("binomial", "Bernoulli"),
                                            subset = NULL, weights = NULL, offset = NULL,
                                            extra_vars = NULL, engine = NULL) {
  model <- match.arg(model)
  resp <- maihda_analytic_response(formula, data, subset = subset,
                                   weights = weights, offset = offset,
                                   extra_vars = extra_vars, engine = engine)
  if (is.null(resp) || !is.null(dim(resp))) {
    return(NULL)
  }
  value <- unique(resp)
  if (length(value) != 1L) {
    return(NULL)
  }
  if (identical(model, "binomial") && is.numeric(value) &&
      !(is.finite(value) && abs(value - round(value)) < 1e-8)) {
    return(NULL)
  }
  list(value = value, n = length(resp))
}

# The value of maihda_constant_binary_response() as a message shows it: a label in
# quotes, a number or a logical as it prints.
maihda_constant_value_text <- function(value) {
  if (is.character(value) || is.factor(value)) {
    paste0("'", as.character(value), "'")
  } else {
    as.character(value)
  }
}

# The outcome of `formula` as a message names it: the response left of any brms `|`.
maihda_constant_outcome_label <- function(formula) {
  paste(deparse(maihda_describe_response_expr(formula), width.cutoff = 500L),
        collapse = " ")
}

# Stop, naming the outcome, its value and the number of rows, when the outcome of a
# binomial or Bernoulli model (maihda_constant_binary_model()) has one value on every
# row the model fits: the data do not identify such a model, and brms or WeMix would
# stop on another cause or, under brms::bernoulli(), sample a posterior that rests on
# its priors.
maihda_stop_constant_binary <- function(formula, data, engine, family, subset = NULL,
                                        weights = NULL, offset = NULL) {
  model <- maihda_constant_binary_model(engine, family)
  if (is.null(model)) {
    return(invisible(NULL))
  }
  constant <- maihda_constant_binary_response(formula, data, model = model,
                                              subset = subset, weights = weights,
                                              offset = offset, engine = engine)
  if (is.null(constant)) {
    return(invisible(NULL))
  }
  stop(sprintf(
    "The outcome '%s' is %s on all %d rows the model fits, so a %s model of it cannot be estimated.",
    maihda_constant_outcome_label(formula), maihda_constant_value_text(constant$value),
    constant$n, model), call. = FALSE)
}

# The one value and the number of rows of an outcome that has a single value of any
# kind on the analytic sample -- a number, a logical, a label or one observed factor
# level -- or NULL. A matrix (cbind()) is no such outcome, `y | trials(n)` gives no
# response, and a response that cannot be computed gives NULL, leaving it to the fit.
# The warnings of the read, such as log() of a negative value, are left to the family
# detection and the fit, which raise them too. Arguments as in
# maihda_response_is_binary().
maihda_constant_response <- function(formula, data, subset = NULL, weights = NULL,
                                     offset = NULL, extra_vars = NULL, engine = NULL) {
  resp <- tryCatch(
    suppressWarnings(
      maihda_analytic_response(formula, data, subset = subset, weights = weights,
                               offset = offset, extra_vars = extra_vars, engine = engine)),
    error = function(e) NULL)
  maihda_constant_value(resp)
}

# The one value and the length of a response vector with a single distinct value, or
# NULL (also for NULL, a matrix and a vector with no value).
maihda_constant_value <- function(resp) {
  if (is.null(resp) || !is.null(dim(resp))) {
    return(NULL)
  }
  value <- unique(resp)
  if (length(value) != 1L) {
    return(NULL)
  }
  list(value = value, n = length(resp))
}

# The refusal of an outcome with one value when no family is given: `outcome` is its
# label, `constant` the answer of maihda_constant_response().
maihda_constant_outcome_message <- function(outcome, constant) {
  sprintf("The outcome '%s' is %s on all %d rows the model fits, so no model of it can be estimated.",
          outcome, maihda_constant_value_text(constant$value), constant$n)
}

# Stop when the outcome has one value on every row the model fits and no family was
# given: the automatic family would take it as Gaussian, whose fit has a residual
# variance of 0 and no variance partition. Arguments as in maihda_response_is_binary().
maihda_stop_constant_outcome <- function(formula, data, subset = NULL, weights = NULL,
                                         offset = NULL, extra_vars = NULL,
                                         engine = NULL) {
  constant <- maihda_constant_response(formula, data, subset = subset,
                                       weights = weights, offset = offset,
                                       extra_vars = extra_vars, engine = engine)
  if (!is.null(constant)) {
    stop(maihda_constant_outcome_message(maihda_constant_outcome_label(formula),
                                         constant), call. = FALSE)
  }
  invisible(NULL)
}

# TRUE when the analytic response is an ORDERED factor with 3+ observed levels
# -- the signature of a cumulative (ordinal) outcome. Used by fit_maihda()'s
# default-family auto-detection, after the binary check (a 2-level ordered
# factor is a binomial model). An unordered factor stays FALSE: its level order
# is not declared meaningful, so silently treating it as ordinal would be wrong.
# `extra_vars` and `engine` as in maihda_response_is_binary().
maihda_response_is_ordinal <- function(formula, data, subset = NULL,
                                       weights = NULL, offset = NULL,
                                       extra_vars = NULL, engine = NULL) {
  resp <- maihda_analytic_response(formula, data, subset = subset,
                                   weights = weights, offset = offset,
                                   extra_vars = extra_vars, engine = engine)
  if (is.null(resp)) {
    return(FALSE)
  }
  is.ordered(resp) && nlevels(droplevels(resp)) >= 3
}

# TRUE if a random-effect grouping expression is a plain variable or a colon
# interaction of plain variables (e.g. a, a:b, a:b:c) -- the only forms automatic
# strata creation understands. Function-call terms such as interaction(a, b),
# paste(a, b) or cut(age, 3) are FALSE: their semantics would be silently ignored
# (all.vars() would just extract a and b), so they must go through make_strata().
maihda_is_colon_interaction <- function(expr) {
  if (is.symbol(expr)) {
    return(TRUE)
  }
  if (is.call(expr) && identical(expr[[1]], as.name(":"))) {
    return(all(vapply(as.list(expr)[-1], maihda_is_colon_interaction, logical(1))))
  }
  FALSE
}

maihda_model_frame <- function(model, fallback = NULL) {
  out <- tryCatch(stats::model.frame(model), error = function(e) NULL)
  if (is.null(out) && inherits(model, "merMod")) {
    out <- tryCatch(model@frame, error = function(e) NULL)
  }
  if (is.null(out)) {
    out <- fallback
  }
  out
}

# The response values a model was actually ESTIMATED on, read out of a stored frame.
#
# ONE implementation behind two readers: the discriminatory-accuracy reader
# (maihda_da_observed_response(), strict = FALSE) and the observed-vs-shrunken plot
# reader (maihda_observed_response_from_model_frame(), strict = TRUE). They were
# written as separate functions by two concurrent audit passes on 2026-09-26 that
# fixed the SAME defect independently, and drifted: one had the brmsformula
# unwrapping and the one-value-per-row check, the other the enclosure guard. Folding
# them is what stops a third pass fixing it in one copy again.
#
# Taking all.vars(formula)[1] instead -- the first variable NAMED in the formula --
# reads a RAW INPUT column, which for a transformed response is a different variable
# from the one that was fitted. A brms `round(raw) | trials(ntr) ~ ...` frame keeps
# BOTH "round(raw)" (the fitted response) and "raw" (the untransformed input), so the
# wrong column is silently available and every value is off by the transformation.
#
# `data` is a fitted model frame whenever the engine has one: fit_maihda() stores
# maihda_model_frame(model) for lme4 and brms, and both carry a "terms" attribute whose
# response is the EVALUATED outcome -- for brms, model.frame.brmsfit() returns the
# brmsfit's own `data` slot, whose terms are `round(raw) ~ raw + ntr + x + stratum`
# with response = 1, brms having already stripped the `| trials(n)` addition term. So
# model.response() is the engine's own answer to "what did I fit", not a re-derivation.
#
# The wemix and ordinal engines store the pre-built analytic data instead (a plain data
# frame, no terms attribute, so model.response() is NULL). Both refuse a non-symbol
# response at fit time, so the bare-symbol branch reads the same column the old
# all.vars() spelling did. The model.frame() rebuild is the remaining general case.
#
# `strict` picks the CONTRACT, not the logic. FALSE returns NULL when the response
# cannot be recovered, so the AUC caller keeps its own fallback (at the aggregated-
# counts site a NULL correctly means "not an aggregated binomial") rather than
# inheriting a wrong answer. TRUE raises the plot path's own errors, which a user
# reads directly and which its tests pin verbatim.
maihda_response_from_frame <- function(data, formula, strict = FALSE) {
  fail <- function(...) {
    if (strict) {
      stop(..., call. = FALSE)
    }
    NULL
  }

  y <- tryCatch(stats::model.response(data), error = function(e) NULL)
  if (!is.null(y)) {
    return(y)
  }

  # brms wraps a formula in a brmsformula. Unwrap it the way
  # maihda_trials_from_formula() unwraps the same object$formula at the plot call
  # site, so the outcome and its denominator cannot be taken from two different
  # places.
  if (inherits(formula, "brmsformula") && inherits(formula$formula, "formula")) {
    formula <- formula$formula
  }

  # Under `strict` the one-sided-formula refusal is maihda_describe_response_expr()'s
  # own message, which is more precise than anything this function would substitute.
  resp <- if (strict) {
    maihda_describe_response_expr(formula)
  } else {
    tryCatch(maihda_describe_response_expr(formula), error = function(e) NULL)
  }
  if (is.null(resp) || !is.data.frame(data)) {
    return(fail("Outcome variable not found in data"))
  }

  # A bare symbol keeps the column VERBATIM -- its class included, so a factor
  # outcome is not coerced on its way to the extractor -- and the names(data) check
  # keeps the pre-existing error rather than letting the rebuild below reach a
  # same-named object in the formula environment.
  if (is.name(resp)) {
    nm <- as.character(resp)
    if (nm %in% names(data)) {
      return(data[[nm]])
    }
    return(fail("Outcome variable not found in data"))
  }

  outcome_label <- paste(deparse(resp), collapse = " ")

  # Every VARIABLE the expression names must be a column, for the same reason the
  # bare-symbol branch checks names(data): model.frame() resolves a name it cannot
  # find in `data` against the enclosure, and environment(formula) chains out to
  # globalenv. Without this the rebuild answers from whatever same-named object
  # happens to be reachable -- measured on both readers, a frame with no `dcoy`
  # column plus a four-element `dcoy` in scope returned 100 200 300 400 as the
  # response. The one-value-per-row check below catches a namesake of the WRONG
  # length but not one of the right length, which is the dangerous case.
  #
  # all.vars() lists variables only, never the FUNCTIONS applied to them, so a
  # transformation the user defined beside the model still resolves from the
  # environment exactly as it did at fit time -- which is the point: the environment
  # supplies functions, never data.
  resp_vars <- all.vars(resp)
  if (length(resp_vars) == 0L || !all(resp_vars %in% names(data))) {
    return(fail("Could not evaluate the outcome '", outcome_label,
                "' in the model data: it names a variable that is not a column of ",
                "the model frame."))
  }

  # Evaluate the expression the way model.frame() would, rather than with a bare
  # eval(): that is what the lme4 route returns, so both routes agree on CLASS as
  # well as value (a bare eval() of I(y > 3) keeps the "AsIs" wrapper that
  # model.frame() drops). na.pass keeps one row per input row -- `data` is already
  # the analytic sample, and a second round of NA dropping would silently shorten
  # the result and misalign it against what the caller pairs it with.
  env <- environment(formula)
  if (is.null(env)) env <- baseenv()
  frame <- tryCatch(
    stats::model.frame(stats::as.formula(call("~", resp, 1), env = env),
                       data = data, na.action = stats::na.pass),
    error = function(e) {
      if (strict) {
        stop("Could not evaluate the outcome '", outcome_label,
             "' in the model data: ", conditionMessage(e), call. = FALSE)
      }
      NULL
    })
  if (is.null(frame)) {
    return(NULL)
  }
  response <- stats::model.response(frame)

  # A response that is not one value per row would otherwise be recycled into a
  # plausible-looking wrong answer. Refuse instead. A two-column cbind() response
  # is one ROW per row, so it passes and stays a matrix.
  n_resp <- if (is.matrix(response) || is.data.frame(response)) {
    nrow(response)
  } else {
    length(response)
  }
  if (n_resp != nrow(data)) {
    return(fail("The outcome '", outcome_label, "' did not evaluate to one value ",
                "per row of the model data (", n_resp, " vs ", nrow(data), ")."))
  }

  response
}

# --- na.exclude row padding -------------------------------------------------
#
# A fit made with na.action = na.exclude -- passed to fit_maihda() directly, under an
# abbreviated name, or inherited from options(na.action = "na.exclude") -- keeps an
# "exclude"-class na.action on its model frame, and base R then PADS every fitted-row
# accessor back out to the ORIGINAL input rows: napredict()/naresid() reinsert an NA at
# each dropped position, so stats::predict(), fitted(), residuals() and
# weights(type = "prior") all come back LONGER than the fit. `object$data` IS the
# analytic model frame, so a consumer pairing the two positionally is misaligned -- and
# R's recycling makes that SILENT whenever the analytic count divides the padded count
# (720 input rows with 360 analytic rows returned stratum predictions off by 0.016 with
# every stratum size doubled, no error and no warning). Every internal read of a
# fitted-row quantity therefore goes through the accessors below, which return the
# ANALYTIC rows. All of them are no-ops under the default na.omit.
maihda_na_exclude_rows <- function(model) {
  mf <- tryCatch(maihda_model_frame(model), error = function(e) NULL)
  if (is.null(mf)) {
    return(NULL)
  }
  na_act <- attr(mf, "na.action")
  # Only the "exclude" class pads. na.omit records the same dropped indices, but
  # napredict()/naresid() are then the identity, so those accessors already come back
  # on the analytic rows and there is nothing to strip.
  if (is.null(na_act) || !inherits(na_act, "exclude")) {
    return(NULL)
  }
  omit <- suppressWarnings(as.integer(na_act))
  if (length(omit) == 0 || anyNA(omit) || any(omit <= 0)) {
    return(NULL)
  }
  list(omit = omit, n_fit = nrow(mf))
}

# Drop the na.exclude padding from a fitted-row vector or matrix, returning the
# analytic rows. A no-op when the fit carries no "exclude" na.action, and when `x` is
# already the analytic length (an accessor that does not pad, such as
# lme4::getME(model, "y")).
#
# A length that is NEITHER the analytic nor the padded one cannot be aligned to the
# fitted rows by any rule, so it is an error naming both counts rather than a recycled
# -- and silently wrong -- result.
#
# That check guards values that REACH this function; it cannot see a call site that
# still uses stats::predict()/fitted()/residuals()/weights() directly, since such a
# site never gets here. What catches THOSE is the na.exclude-equals-na.omit
# equivalence test in test-audit-2026-09-20.R, which compares the two NA actions
# across the reported surface: the two fit identical rows, so any quantity that
# differs is an unrouted accessor.
maihda_unpad_fit_rows <- function(x, model, what = "fitted-row value") {
  if (is.null(x)) {
    return(x)
  }
  ex <- maihda_na_exclude_rows(model)
  if (is.null(ex)) {
    return(x)
  }
  len <- if (is.matrix(x) || is.data.frame(x)) nrow(x) else length(x)
  if (len == ex$n_fit) {
    return(x)
  }
  if (len != ex$n_fit + length(ex$omit)) {
    stop("Internal error: the ", what, " has ", len, " row(s), but the fit has ",
         ex$n_fit, " analytic row(s) (", ex$n_fit + length(ex$omit),
         " before na.action = na.exclude dropped ", length(ex$omit), ").",
         call. = FALSE)
  }
  if (is.matrix(x) || is.data.frame(x)) x[-ex$omit, , drop = FALSE] else x[-ex$omit]
}

# The fitted-row accessors, on the analytic rows. Use THESE -- never
# stats::predict()/fitted()/residuals()/weights() directly -- whenever the result is
# paired with object$data, the model frame, or another fitted-row quantity. Each
# forwards `...` unchanged, so they are drop-in replacements.
maihda_fit_rows_predict <- function(model, ...) {
  maihda_unpad_fit_rows(stats::predict(model, ...), model, "prediction")
}

maihda_fit_rows_fitted <- function(model, ...) {
  maihda_unpad_fit_rows(stats::fitted(model, ...), model, "fitted values")
}

maihda_fit_rows_residuals <- function(model, ...) {
  maihda_unpad_fit_rows(stats::residuals(model, ...), model, "residuals")
}

maihda_fit_rows_weights <- function(model, type = "prior") {
  maihda_unpad_fit_rows(stats::weights(model, type = type), model, "prior weights")
}

# The accessors above repair a padded value AFTER it is returned. That is enough for
# everything the package reads itself, but NOT for a routine that reads the fit's own
# accessors INSIDE a backend we do not control -- lme4:::.simulateFun() takes the prior
# weights off the model and feeds them to the family simulator, where the padding's NA
# aborts the call before any value comes back (see maihda_simulate_lme4()). Such a
# caller needs a fit that does not pad in the first place.
#
# This returns one: the same rows, response, parameters and weights, with only the
# model frame's "na.action" re-classed from "exclude" to "omit". That one bit is what
# makes napredict()/naresid() PAD rather than act as the identity, so every accessor
# read off the returned fit -- weights(), fitted(), predict(), model.frame() -- comes
# back on the ANALYTIC rows, and the fit behaves exactly as the same model fitted under
# na.action = na.omit. A fit that does not pad (na.omit, or no dropped row at all) is
# returned unchanged, so those paths stay bit-identical.
#
# A COPY is modified: S4 slot assignment does not reach the caller's object, which
# keeps its own na.exclude semantics for everything the user sees.
maihda_lme4_unpadded_fit <- function(model) {
  if (is.null(maihda_na_exclude_rows(model))) {
    return(model)
  }
  fr <- tryCatch(model@frame, error = function(e) NULL)
  if (is.null(fr)) {
    return(model)
  }
  na_act <- attr(fr, "na.action")
  if (is.null(na_act)) {
    return(model)
  }
  class(na_act) <- "omit"
  attr(fr, "na.action") <- na_act
  tryCatch({
    model@frame <- fr
    model
  }, error = function(e) model)
}

# Response-deleted fixed-effect terms for prediction, carrying the FITTED
# transformation basis. terms() rebuilt from a bare formula has NO "predvars" attribute,
# so a data-dependent term -- scale(x), poly(x, 2), splines::ns(x, 3) -- is
# RE-EVALUATED on whatever rows are handed to model.frame(): the centre, scale, knots or
# orthogonal basis then come from the
# PREDICTION batch instead of the fit. Predictions would depend on how rows are batched
# (predicting all rows and subsetting would disagree with predicting the subset), and a
# grid holding the transformed variable constant -- a single row, or the VPC(t) grid
# that fixes every row to one time -- has zero spread, so scale() divides by 0 and the
# whole prediction is NaN. Building the model frame on the FITTED data recomputes
# exactly the basis the fit used and records it in "predvars" (R's safe-prediction
# mechanism, ?makepredictcall), which model.frame() then reuses for newdata. `data` must
# be the analytic rows the engine fitted; the ordinal and WeMix engines both store
# exactly those in `object$data` (both subset to complete cases before fitting). An lme4
# fit needs none of this -- terms(model, fixed.only = TRUE) already carries predvars.
# With `newdata`, the rows to be predicted where these are not `data` itself, the constants
# that R leaves to be worked out again, as in I(scale(x)^2), are the fitted ones too
# (maihda_terms_for_rows()).
# The factor levels are deliberately NOT read off this frame: it keeps every level
# declared on the stored data, whereas the engines fit with unused levels dropped, and a
# factor's contrasts are set by whatever options were in force at fit time. Both come
# from the coding recorded with the fit (maihda_object_fixed_coding()).
maihda_fitted_predict_terms <- function(formula, data, newdata = NULL) {
  tt <- stats::delete.response(stats::terms(maihda_nobars(formula)))
  mf <- stats::model.frame(tt, data)
  tt <- stats::terms(mf)
  if (!is.null(newdata) && !identical(newdata, data)) {
    tt <- maihda_terms_for_rows(tt, newdata, data, mf)
  }
  list(terms = tt)
}

# The factor CODING of a fitted fixed-effect design -- the levels each factor was fitted
# with and the contrast matrix applied to it -- for the engines whose predictions rebuild
# the design by hand (clmm has no predict() method; WeMix's needs the grouping
# re-resolved). A design rebuilt without both is a different design under the same
# coefficients:
#   * levels: clmm and lme4 (which WeMix::mix() fits internally) build their frame with
#     drop.unused.levels = TRUE, so a level declared on the data but absent from the
#     fitted rows is not part of the fit. Keeping it re-derives every contr.poly /
#     contr.sum / contr.helmert column for one level more -- wrong under the DEFAULT
#     options for an ordered factor -- and admits a newdata row at a level the fit
#     cannot predict (under treatment coding, with the reference level's prediction).
#   * contrasts: model.matrix() codes a factor from the contrasts= argument, else the
#     factor's own "contrasts" attribute, else getOption("contrasts"), none of which need
#     still be in force when the design is rebuilt. A different scheme loses columns (a
#     loud "missing column(s)" error), but a custom matrix whose column names coincide
#     with the default coding's passes that name check with the wrong values.
# Returns list(xlev, contrasts): `xlev` as stats::.getXlevels() gives it, and every
# contrast as its NUMERIC matrix at the fitted levels. One named by a string (the default
# "contr.treatment", an options(contrasts = ) value, a name passed as contrasts =) is
# evaluated exactly as model.matrix() evaluates it, so the record holds whatever the
# options, or a contrast function's definition, are later. clmm's own $xlevels and
# $contrasts are used where present; clmm loses $contrasts when it drops an aliased
# column (ordinal's drop.coef() subsets the design matrix, taking the attribute with it)
# and WeMix returns neither, so those are rebuilt from the analytic rows the way the
# engines build the design. That rebuild reads the options and the contrasts argument in
# force, so a record must be taken at FIT time (maihda_fit_clmm(), maihda_fit_wemix()).
# `fixed` is the bar-free formula or a terms object; `data` the analytic rows.
maihda_engine_fixed_coding <- function(model, fixed, data, contrasts = NULL) {
  rebuilt <- tryCatch({
    # Response-free, so a record can be rebuilt from rows that lack it: the response
    # never enters the design's coding, and the analytic rows hold no missing one.
    tt <- stats::delete.response(stats::terms(fixed))
    # The engine has just raised whatever these calls warn about on the same frame
    # ("contrasts dropped ... due to missing levels", an absent contrasts= variable).
    mf <- suppressWarnings(stats::model.frame(tt, data, drop.unused.levels = TRUE))
    X <- suppressWarnings(stats::model.matrix(tt, mf, contrasts.arg = contrasts))
    list(xlev = stats::.getXlevels(tt, mf), contrasts = attr(X, "contrasts"))
  }, error = function(e) NULL)
  xlev <- rebuilt$xlev
  contr <- rebuilt$contrasts
  if (inherits(model, "clmm")) {
    if (!is.null(model$xlevels)) xlev <- model$xlevels
    if (!is.null(model$contrasts)) contr <- model$contrasts
  }
  for (v in names(contr)) {
    if (is.character(contr[[v]])) {
      # A logical variable has no xlevels entry: model.matrix() codes it as
      # factor(x, levels = c(FALSE, TRUE)).
      lev <- if (is.null(xlev[[v]])) c("FALSE", "TRUE") else xlev[[v]]
      fac <- factor(lev, levels = lev)
      stats::contrasts(fac) <- contr[[v]]
      # Resolve the name where model.matrix() resolves it, from a frame enclosed by the
      # stats namespace: stats' own contr.* then win over a same-named object in the
      # global environment, as they did in the fit, while a contrast defined only
      # there is still found.
      m <- eval(quote(contrasts(fac)),
                list2env(list(fac = fac), parent = asNamespace("stats")))
      # contr.poly() names no rows; label every matrix by the level it codes, as
      # contrasts<- labels a matrix supplied directly.
      rownames(m) <- lev
      contr[[v]] <- m
    }
  }
  list(xlev = xlev, contrasts = contr)
}

# The coding a maihda_model's prediction design is rebuilt with: the record taken when it
# was fitted, or -- for a model fitted before that record was kept (every 0.2.1 fit), or
# whose capture failed -- the best reconstruction left: clmm's own record, else the stored
# analytic rows coded with the contrasts argument clmm was called with (fit_maihda() puts
# the evaluated value in the call) and the options in force NOW. What such a model cannot
# recover is a coding set by options(contrasts = ) at fit time on an aliased clmm design
# or on WeMix: that errors if the column names differ from the current coding's, and is
# silently wrong if they coincide, so refit such a model.
maihda_object_fixed_coding <- function(object) {
  if (!is.null(object$fixed_coding)) {
    return(object$fixed_coding)
  }
  contrasts <- NULL
  if (inherits(object$model, "clmm") && is.list(object$model$call[["contrasts"]])) {
    contrasts <- object$model$call[["contrasts"]]
  }
  maihda_engine_fixed_coding(object$model, maihda_nobars(object$formula), object$data,
                             contrasts = contrasts)
}

# Fixed-effect model frame and design matrix of `newdata` under a fit's coding (see
# maihda_engine_fixed_coding()): factors re-levelled to the fitted levels -- a level the
# fit never saw is model.frame()'s "has new level" error, as in predict.lm() (lme4's
# predict() refuses such a row too, with a different message) -- and coded with the
# fitted contrast matrices, whatever options(contrasts = ) or a
# factor's own "contrasts" attribute says now. model.frame() warns "contrasts dropped from
# factor <v>" when it re-levels a factor carrying such an attribute (a column set with
# contrasts<-, a C() term); the fitted matrix is applied in its place, so that warning is
# muffled for the variables the record codes, and only that one. Its text is matched as
# model.frame.default() builds it -- gettextf() in the stats message domain -- because
# several locales translate it (it, pt_BR, ru), which an English literal would miss.
maihda_fixed_design <- function(tt, newdata, coding) {
  contr <- coding$contrasts
  if (length(contr) == 0) {
    # model.matrix() rejects an empty -- hence unnamed -- contrasts.arg list.
    contr <- NULL
  }
  superseded <- gettextf("contrasts dropped from factor %s", names(contr),
                         domain = "R-stats")
  mf <- withCallingHandlers(
    stats::model.frame(tt, newdata, xlev = coding$xlev, na.action = stats::na.pass),
    warning = function(w) {
      if (conditionMessage(w) %in% superseded) invokeRestart("muffleWarning")
    })
  list(frame = mf, X = stats::model.matrix(tt, mf, contrasts.arg = contr))
}

maihda_nobs <- function(model) {
  tryCatch(stats::nobs(model), error = function(e) {
    frame <- maihda_model_frame(model)
    if (is.null(frame)) NA_integer_ else nrow(frame)
  })
}

# Reorder `values` into a canonical sequence keyed on the stable per-row `ids`
# (row names), so a content fingerprint pasted from the result is INDEPENDENT of
# row order: two models fitted to the same rows in a different order produce the
# same sequence. `values` may be a vector (one element per row) or a MATRIX with
# one ROW per observation -- an aggregated-binomial cbind(success, failure)
# response is the latter -- and matrix rows are permuted with the dimensions
# preserved. Falls back to the given order -- the conservative, order-sensitive
# behaviour -- whenever a usable per-row key is unavailable (ids NULL, not 1-1 with
# the rows, containing NA, or duplicated), since none of those can align the two
# samples reliably. Row names from a model frame / data.frame are unique, so the
# fallback bites only for engines that expose no row identity at all.
maihda_order_by_ids <- function(values, ids) {
  n <- if (is.matrix(values)) nrow(values) else length(values)
  if (!is.null(ids) && length(ids) == n &&
      !anyNA(ids) && anyDuplicated(ids) == 0L) {
    ord <- order(ids)
    if (is.matrix(values)) {
      return(values[ord, , drop = FALSE])
    }
    return(values[ord])
  }
  values
}

# Canonical, label- and order-independent encoding of the PARTITION a stratum
# column induces over the analytic rows. fit_maihda() numbers strata by order of
# appearance, so two fits of the same data supplied in a different row order can
# give the SAME intersectional cell a different integer label; and the rows may be
# in a different order. Aligning the stratum vector to the row names and then
# renumbering by order of first appearance removes both, so two models that assign
# the same rows to the same strata produce identical keys regardless of labelling
# or row order. (When ids are unusable, maihda_order_by_ids() leaves the vector in
# its given order, degrading to the previous order-sensitive comparison.)
maihda_stratum_partition_key <- function(stratum, ids) {
  s <- maihda_order_by_ids(as.character(stratum), ids)
  as.integer(factor(s, levels = unique(s)))
}

# brms keeps a response's addition terms out of the terms of its model frame:
# model.response() on a `y | trials(n) ~ ...` fit returns the successes alone, and a
# brmsfit has no weights() method. So neither a brms fit's binomial trial counts nor
# its likelihood weights reached the comparability fingerprints below through the
# accessors every other engine answers, and two fits of the same successes out of 12
# and out of 24 trials -- or under different weights -- passed calculate_pcv(),
# compare_maihda() and maihda_ic() as one analytic sample. Both are part of the data
# a fit was estimated on: the trials fix the failures and the proportions, and the
# weights move the variance components as lme4 weights= do.
#
# The values of the response's `term(...)` addition term ("trials" or "weights"), one
# per row of the fit's frame, as brms passed them to Stan: brms::standata() is brms's
# own evaluation of the term, weights(scale = TRUE) applied. It costs 0.14 s on 300
# rows and 0.23 s on 200,000, and is only called for a term the response carries;
# evaluating the term on the frame (maihda_eval_brms_term()) stands in when it is
# unavailable (without the scale = TRUE rescaling, so two such fits compare their
# weights as supplied). NULL when the model is not a brms fit whose response carries
# the term, and for weights(.maihda_sw): those are the package's own SAMPLING weights,
# which maihda_sampling_weight_fingerprint() keys.
maihda_brms_addition_values <- function(model, term, frame) {
  if (!inherits(model, "brmsfit") || !is.data.frame(frame)) {
    return(NULL)
  }
  arg <- maihda_brms_addition_arg(model$formula, term)
  if (is.null(arg) ||
      (identical(term, "weights") && identical(arg, as.name(.maihda_brms_weights_col)))) {
    return(NULL)
  }
  n <- nrow(frame)
  vals <- NULL
  if (requireNamespace("brms", quietly = TRUE)) {
    vals <- tryCatch(suppressWarnings(suppressMessages(brms::standata(model)))[[term]],
                     error = function(e) NULL)
  }
  if (!is.numeric(vals) || length(vals) != n) {
    vals <- maihda_eval_brms_term(arg, frame)
    if (is.numeric(vals) && length(vals) == 1L) {
      vals <- rep(vals, n)
    }
  }
  if (!is.numeric(vals) || length(vals) != n) {
    return(NULL)
  }
  as.numeric(vals)
}

# Content fingerprint of a model's analytic response vector, aligned to the row
# names so it is independent of row order. Two models fitted to the same data
# share a fingerprint even if the rows were reordered or carry default 1:n names;
# models fitted to unrelated data do not. Used to catch comparisons/PCV across
# different datasets that happen to share n, row names and stratum ids.
#
# A brms `y | trials(n)` response is fingerprinted as successes and failures, the
# pair an lme4 cbind(successes, failures) response already is, so the two spellings
# of one dataset share a fingerprint and the same successes out of different trials
# do not.
maihda_response_fingerprint <- function(model) {
  frame <- maihda_model_frame(model)
  if (is.null(frame)) {
    return(NA_character_)
  }
  resp <- tryCatch(stats::model.response(frame), error = function(e) NULL)
  if (is.null(resp)) {
    return(NA_character_)
  }
  trials <- maihda_brms_addition_values(model, "trials", frame)
  if (!is.null(trials) && is.numeric(resp) && is.null(dim(resp)) &&
      length(trials) == length(resp)) {
    resp <- cbind(resp, trials - resp)
  }
  resp <- maihda_order_by_ids(unname(resp), row.names(frame))
  if (is.numeric(resp)) {
    paste(formatC(resp, format = "g", digits = 12), collapse = "\r")
  } else {
    paste(as.character(resp), collapse = "\r")
  }
}

# Fingerprint of a model's prior weights, so PCV / model comparisons do not
# silently combine fits that share an outcome, sample and strata but used DIFFERENT
# prior weights (which change the variance estimates). An unweighted fit and an
# explicit weights = rep(1, n) fit both map to "unit", so they compare as equal. A
# brms fit's weights are its response's weights() addition term (see
# maihda_brms_addition_values()); engines where prior weights are not recoverable
# (wemix) degrade to "unit" rather than erroring. `relative` takes the weights by their
# ratios (see maihda_weight_fingerprints()).
maihda_weight_fingerprint <- function(model, relative = FALSE, digits = 12) {
  w <- tryCatch(maihda_fit_rows_weights(model), error = function(e) NULL)
  if (is.null(w) || length(w) == 0) {
    w <- maihda_brms_addition_values(model, "weights", maihda_model_frame(model))
  }
  if (is.null(w) || length(w) == 0) {
    return("unit")
  }
  w <- as.numeric(w)
  if (relative) {
    w <- w / mean(w)
  }
  if (all(is.finite(w)) && isTRUE(all(abs(w - 1) < sqrt(.Machine$double.eps)))) {
    return("unit")
  }
  # Prior weights returned by weights() align to the model frame's rows; key the
  # fingerprint on those row names so a reordered-but-identical fit compares equal.
  w <- maihda_order_by_ids(w, maihda_row_ids(model))
  paste(formatC(w, format = "g", digits = digits), collapse = "\r")
}

# The fingerprints of the prior weights of several `models` (wrappers), to compare. A fit whose
# dispersion lme4 estimated holds its weights divided by their mean
# (maihda_scale_precision_weights()). Beside one of another kind -- an lmer fit, or one that
# held the dispersion at 1, such as a stored fit by an earlier lme4 -- the same weights are the
# same ratios. The division can move the last digits, so that the same weights in two units
# would now and then differ in the twelfth.
maihda_weight_fingerprints <- function(models) {
  scaled <- vapply(models, function(m) {
    maihda_glmer_has_scale(m$model) && !maihda_glmer_dispersion_fixed(m$model)
  }, logical(1))
  vapply(models, function(m) {
    maihda_weight_fingerprint(m$model, relative = any(scaled) && !all(scaled),
                              digits = if (any(scaled)) 8 else 12)
  }, character(1))
}

maihda_row_ids <- function(model) {
  frame <- maihda_model_frame(model)
  if (is.null(frame)) {
    return(NULL)
  }
  row.names(frame)
}

# ---- wrapper-level analytic-sample helpers ---------------------------------
# The nobs / row-id / response-fingerprint helpers above read the RAW fitted
# object's model frame, which is undefined for some engines -- notably
# WeMixResults, whose stats::nobs()/model.frame() are not implemented. These
# wrapper-level companions take the maihda_model and fall back to its stored
# analytic $data (the exact rows the engine fit) so the PCV and model-comparison
# sample-identity checks are NOT silently skipped for those engines (two WeMix
# fits with the same formula/n/strata but different outcome values must still be
# distinguished).

maihda_wrapper_nobs <- function(model) {
  n <- maihda_nobs(model$model)
  if (!is.finite(n) && is.data.frame(model$data)) {
    n <- nrow(model$data)
  }
  n
}

maihda_wrapper_row_ids <- function(model) {
  ids <- maihda_row_ids(model$model)
  if (!is.null(ids)) {
    return(ids)
  }
  if (is.data.frame(model$data)) {
    return(row.names(model$data))
  }
  NULL
}

maihda_wrapper_response_fingerprint <- function(model) {
  fp <- maihda_response_fingerprint(model$model)
  if (!is.na(fp)) {
    return(fp)
  }
  # Engine exposes no usable model frame (WeMixResults): fingerprint the response
  # from the wrapper's analytic $data via the (two-sided) formula instead. The
  # encoding matches maihda_response_fingerprint() exactly so a value computed
  # this way compares equal to one read from a model frame on the same data.
  if (is.data.frame(model$data) && !is.null(model$formula) &&
      length(model$formula) == 3L) {
    resp <- tryCatch(eval(model$formula[[2]], envir = model$data),
                     error = function(e) NULL)
    if (!is.null(resp)) {
      resp <- maihda_order_by_ids(unname(resp), row.names(model$data))
      return(if (is.numeric(resp)) {
        paste(formatC(resp, format = "g", digits = 12), collapse = "\r")
      } else {
        paste(as.character(resp), collapse = "\r")
      })
    }
  }
  NA_character_
}

maihda_infer_strata_vars <- function(strata_info) {
  if (is.null(strata_info)) {
    return(NULL)
  }

  vars <- setdiff(names(strata_info), c("stratum", "label", "n"))
  if (length(vars) == 0) {
    return(NULL)
  }

  vars
}

maihda_refresh_strata_counts <- function(strata_info, data) {
  if (is.null(strata_info) ||
      !"stratum" %in% names(strata_info) ||
      is.null(data) ||
      !"stratum" %in% names(data)) {
    return(strata_info)
  }

  counts <- table(as.character(data$stratum), useNA = "no")
  refreshed_n <- as.integer(counts[match(as.character(strata_info$stratum), names(counts))])
  refreshed_n[is.na(refreshed_n)] <- 0L
  strata_info$n <- refreshed_n

  strata_info
}

maihda_match_strata_rows <- function(data, lookup, vars) {
  if (length(vars) == 0) {
    return(rep(NA_integer_, nrow(data)))
  }
  if (nrow(data) == 0) {
    return(integer())
  }
  if (is.null(lookup) || nrow(lookup) == 0) {
    return(rep(NA_integer_, nrow(data)))
  }

  # Encode each row as a composite key built from per-column integer codes joined
  # by "\r". The codes come from a shared per-variable level table (the distinct
  # values seen in `lookup`), so a missing value, or a value not present in
  # `lookup`, gets no code and the row matches no stratum. Integer codes cannot
  # contain "\r", so distinct value combinations always produce distinct keys even
  # when the values themselves contain the display separator. This preserves the
  # exact semantics of the previous row-by-row matcher (first matching lookup row,
  # NA when nothing matches) while replacing its O(rows * strata * vars) scan with a
  # single vectorised match(), which scales to large survey data.
  levels_by_var <- lapply(vars, function(v) unique(as.character(lookup[[v]])))
  names(levels_by_var) <- vars

  encode <- function(df) {
    code_cols <- lapply(vars, function(v) {
      match(as.character(df[[v]]), levels_by_var[[v]])
    })
    any_missing <- Reduce(`|`, lapply(code_cols, is.na))
    keys <- do.call(paste, c(code_cols, list(sep = "\r")))
    keys[any_missing] <- NA_character_
    keys
  }

  match(encode(data), encode(lookup))
}

maihda_non_intercept_effects <- function(effect_names) {
  if (is.null(effect_names)) {
    return(character())
  }

  setdiff(effect_names, c("(Intercept)", "Intercept"))
}

maihda_stop_for_random_slopes <- function(offending, context) {
  if (length(offending) == 0) {
    return(invisible(TRUE))
  }

  details <- paste(
    sprintf(
      "%s (%s)",
      names(offending),
      vapply(offending, paste, collapse = ", ", FUN.VALUE = character(1))
    ),
    collapse = "; "
  )

  stop(
    context,
    " currently supports intercept-only random effects. Random slopes were found in: ",
    details,
    ". Fit random-intercept MAIHDA models for VPC/ICC summaries.",
    call. = FALSE
  )
}

maihda_validate_intercept_only_random_effects_lme4 <- function(model, context = "MAIHDA variance calculations") {
  vc <- lme4::VarCorr(model)
  offending <- list()

  for (group in names(vc)) {
    group_mat <- as.matrix(vc[[group]])
    non_intercepts <- maihda_non_intercept_effects(rownames(group_mat))
    if (length(non_intercepts) > 0) {
      offending[[group]] <- non_intercepts
    }
  }

  maihda_stop_for_random_slopes(offending, context)
  invisible(TRUE)
}

maihda_stratum_variance_lme4 <- function(model, group = "stratum") {
  vc <- lme4::VarCorr(model)
  if (!group %in% names(vc)) {
    stop("No '", group, "' random-effect variance found in the model.")
  }

  group_vc <- as.matrix(vc[[group]])
  effect_names <- rownames(group_vc)
  intercept_name <- intersect(c("(Intercept)", "Intercept"), effect_names)
  if (length(intercept_name) == 0) {
    stop("The '", group, "' random effect must include an intercept for MAIHDA variance calculations.")
  }

  as.numeric(group_vc[intercept_name[1], intercept_name[1]])
}

maihda_total_random_variance_lme4 <- function(model) {
  maihda_validate_intercept_only_random_effects_lme4(model)

  vc <- lme4::VarCorr(model)
  variances <- unlist(lapply(vc, function(group_vc) {
    group_mat <- as.matrix(group_vc)
    if (is.null(dim(group_mat))) {
      return(numeric())
    }
    vals <- as.numeric(diag(group_mat))
    vals[is.finite(vals)]
  }), use.names = FALSE)

  sum(variances, na.rm = TRUE)
}

# Point summary of a brms fit's between-stratum variance: the posterior MEDIAN of its
# variance draws (sd^2). A cross-sectional analysis reports that variance through this
# one summary -- the PCV, the MOR, the variance-components table of
# summary.maihda_model() and what is read from it -- so it shows a single
# between-stratum variance. (A longitudinal fit's covariance blocks have their own
# summary, maihda_re_block_brms().)
# The posterior of a variance is right-skewed when strata are few: its mean is set by
# an upper tail the sampler visits rarely, overstates the variance by more than the
# median does, and moves from one sampler seed to the next. A monotone transform of the
# variance (its SD, the MOR, the VPC of a model whose level-1 variance is fixed)
# evaluated at this median is the posterior median of that transform. Falls back to
# brms's own median SD (VarCorr with robust = TRUE) if draws are unavailable.
maihda_stratum_variance_brms <- function(model, group = "stratum") {
  if (!requireNamespace("brms", quietly = TRUE)) {
    stop("Package 'brms' is required to work with brms models. Please install it with: install.packages('brms')")
  }

  draws <- tryCatch(maihda_posterior_draws_brms(model), error = function(e) NULL)
  if (!is.null(draws)) {
    rv <- tryCatch(maihda_random_variance_draws_brms(draws, group = group),
                   error = function(e) NULL)
    if (!is.null(rv)) {
      return(stats::median(rv$stratum))
    }
  }

  # (median SD)^2 is the median variance, squaring being monotone on sd >= 0 (the two
  # differ only by the interpolation between two middle draws when their number is even).
  vc <- brms::VarCorr(model, robust = TRUE)
  if (!group %in% names(vc)) {
    stop("No '", group, "' random-effect variance found in the brms model.")
  }

  sd_tab <- vc[[group]]$sd
  if (is.null(dim(sd_tab))) {
    stop("Could not extract '", group, "' standard deviations from the brms model.")
  }

  effect_names <- rownames(sd_tab)
  idx <- match(TRUE, effect_names %in% c("(Intercept)", "Intercept"))
  if (is.na(idx)) {
    if (nrow(sd_tab) == 1) {
      idx <- 1
    } else {
      stop("The '", group, "' random effect must include an intercept for MAIHDA variance calculations.")
    }
  }

  as.numeric(sd_tab[idx, "Estimate"]^2)
}

maihda_validate_intercept_only_random_effects_brms <- function(vc, context = "MAIHDA variance calculations") {
  random_groups <- setdiff(names(vc), c("residual__", "sigma"))
  offending <- list()

  for (group in random_groups) {
    sd_tab <- vc[[group]]$sd
    if (is.null(dim(sd_tab))) {
      next
    }

    effect_names <- rownames(sd_tab)
    if (is.null(effect_names) && nrow(sd_tab) == 1) {
      next
    }

    non_intercepts <- maihda_non_intercept_effects(effect_names)
    if (length(non_intercepts) > 0) {
      offending[[group]] <- non_intercepts
    }
  }

  maihda_stop_for_random_slopes(offending, context)
  invisible(TRUE)
}

maihda_total_random_variance_brms <- function(model) {
  if (!requireNamespace("brms", quietly = TRUE)) {
    stop("Package 'brms' is required to work with brms models. Please install it with: install.packages('brms')")
  }

  vc <- brms::VarCorr(model)
  maihda_validate_intercept_only_random_effects_brms(vc)

  # Posterior-mean total random-effect variance E[sum sd^2] from the SD draws; falls
  # back to summary SDs.
  draws <- tryCatch(maihda_posterior_draws_brms(model), error = function(e) NULL)
  if (!is.null(draws)) {
    sd_cols <- grep("^sd_", names(draws), value = TRUE)
    if (length(sd_cols) > 0) {
      total_per_draw <- Reduce(`+`, lapply(sd_cols, function(cn) as.numeric(draws[[cn]])^2))
      return(mean(total_per_draw, na.rm = TRUE))
    }
  }

  random_groups <- setdiff(names(vc), c("residual__", "sigma"))
  variances <- unlist(lapply(random_groups, function(group) {
    sd_tab <- vc[[group]]$sd
    if (is.null(dim(sd_tab)) || !"Estimate" %in% colnames(sd_tab)) {
      return(numeric())
    }
    vals <- as.numeric(sd_tab[, "Estimate"])^2
    vals[is.finite(vals)]
  }), use.names = FALSE)

  sum(variances, na.rm = TRUE)
}

maihda_variance_components_table <- function(var_stratum, var_other_random, var_residual) {
  var_other_random <- max(0, var_other_random, na.rm = TRUE)
  total_variance <- var_stratum + var_other_random + var_residual

  components <- "Between-stratum (random)"
  variances <- var_stratum

  if (is.finite(var_other_random) && var_other_random > sqrt(.Machine$double.eps)) {
    components <- c(components, "Other random effects")
    variances <- c(variances, var_other_random)
  }

  components <- c(components, "Within-stratum (residual)")
  variances <- c(variances, var_residual)

  proportions <- if (is.finite(total_variance) && total_variance > 0) {
    variances / total_variance
  } else {
    rep(NA_real_, length(variances))
  }

  data.frame(
    component = c(components, "Total"),
    variance = c(variances, total_variance),
    sd = sqrt(c(variances, total_variance)),
    proportion = c(proportions, 1.0)
  )
}

# Central intervals of variance components from their replicates: the refits of a
# parametric bootstrap, or a brms fit's posterior draws. `draws` is a named list with one
# numeric vector per component, named by the row label of the variance-components table
# it belongs to; a length-1 element is recycled. Only the replicates that are finite in
# every element are used, which for a bootstrap are the refits that formed the VPC
# interval. Returns a data frame with component, lower and upper (the alpha / 2 and
# 1 - alpha / 2 quantiles, type 7, as for the VPC interval).
maihda_variance_draw_intervals <- function(draws, conf_level) {
  n <- max(lengths(draws))
  m <- matrix(vapply(draws, function(v) {
    v <- as.numeric(v)
    if (length(v) == 1L) rep(v, n) else v
  }, numeric(n)), nrow = n)
  ok <- rowSums(!is.finite(m)) == 0L
  a <- 1 - conf_level
  q <- vapply(seq_len(ncol(m)), function(j) {
    stats::quantile(m[ok, j], c(a / 2, 1 - a / 2), names = FALSE)
  }, numeric(2))
  data.frame(component = names(draws), lower = q[1, ], upper = q[2, ],
             stringsAsFactors = FALSE)
}

# Add the interval columns `lower` and `upper` to a variance-components table. A row
# named in `draws` (see maihda_variance_draw_intervals()) gets its interval at
# conf_level; every other row is NA: the Total, and a level-1 variance the caller left
# out because the link or the count approximation fixes it. The table keeps its
# attributes.
maihda_add_variance_intervals <- function(tab, draws, conf_level) {
  iv <- maihda_variance_draw_intervals(draws, conf_level)
  idx <- match(tab$component, iv$component)
  tab$lower <- iv$lower[idx]
  tab$upper <- iv$upper[idx]
  tab
}

# TRUE when a fit's level-1 variance is a parameter the model estimates, the Gaussian
# residual variance, and so has an interval. FALSE when the link fixes it (pi^2 / 3,
# 1, pi^2 / 6, a cumulative model's) and for a count family, whose level-1 variance is
# an approximation at the marginal expected count.
maihda_level1_is_estimated <- function(model) {
  fam <- tryCatch(maihda_family(model), error = function(e) NULL)
  !is.null(fam) && identical(fam$family, "gaussian")
}

# The replicates of a single-stratum variance-components table, named by its rows:
# the stratum, any other random effects, and the level-1 variance when the model
# estimates it.
maihda_standard_variance_draws <- function(stratum, other, residual, level1_estimated) {
  c(list(`Between-stratum (random)` = stratum, `Other random effects` = other),
    if (isTRUE(level1_estimated)) list(`Within-stratum (residual)` = residual))
}

# Component replicates -- a matrix with one column per row label of a
# variance-components table, or such a named list -- as the named list
# maihda_add_variance_intervals() takes, without the level-1 row (cross-sectional or
# longitudinal label) when the model does not estimate that variance.
maihda_component_draw_list <- function(component_draws, level1_estimated) {
  if (is.matrix(component_draws)) {
    component_draws <- stats::setNames(
      lapply(seq_len(ncol(component_draws)), function(j) component_draws[, j]),
      colnames(component_draws))
  }
  if (!isTRUE(level1_estimated)) {
    component_draws <- component_draws[!names(component_draws) %in%
                                         c("Within-stratum (residual)", "Within (residual)")]
  }
  component_draws
}

# ---- Cross-classified (group-aware) variance partition ---------------------
# These generalise the single-"stratum" extractors above to a model with several
# crossed intercept-only random effects, as fitted by the cross-classified MAIHDA
# decomposition: outcome ~ covars + (1 | dim1) + ... + (1 | stratum). Each dimension
# RE variance is that dimension's ADDITIVE main-effect variance; the intersection
# ("stratum") RE variance is the INTERACTION beyond additive. The default
# single-stratum path is untouched -- these are only reached when maihda() tags a
# model with $cc_info.

# Named numeric vector of every grouping factor's intercept variance (lme4). Unlike
# maihda_stratum_variance_lme4(), which returns only the "stratum" component, this
# returns one entry per random effect, keyed by the grouping-factor name.
#
# Intercept-only models only: the value read below is the intercept diagonal of each
# random-effect covariance block, so a random slope's variance and its covariance
# with the intercept would silently vanish from every partition built on this vector
# (the contextual and crossed-dimensions summaries, their bootstraps, the crossed
# MOR), and a slope-only term such as (0 + x | site) would surface as an all-NA
# partition. Enforce the same intercept-only contract as
# maihda_total_random_variance_lme4() -- the brms twin
# (maihda_group_variance_draws_brms) rejects slopes the same way.
maihda_random_variances_lme4 <- function(model) {
  maihda_validate_intercept_only_random_effects_lme4(model)
  vc <- lme4::VarCorr(model)
  vapply(names(vc), function(g) {
    group_mat <- as.matrix(vc[[g]])
    nm <- rownames(group_mat)
    icn <- intersect(c("(Intercept)", "Intercept"), nm)
    if (length(icn) == 0) NA_real_ else as.numeric(group_mat[icn[1], icn[1]])
  }, numeric(1))
}

# Per-draw intercept variances for every grouping factor (brms). Returns a named
# list of equal-length numeric vectors (one per random effect). brms names a
# group-level SD column sd_<group>__<coef>; the group name is the text before the
# first "__" (so dimension names containing "_" such as .maihda_dim_age are handled),
# and an intercept-only MAIHDA model contributes exactly one column per group.
maihda_group_variance_draws_brms <- function(draws) {
  if (!is.data.frame(draws)) {
    stop("'draws' must be a data frame of posterior draws.", call. = FALSE)
  }
  sd_cols <- grep("^sd_", names(draws), value = TRUE)
  if (length(sd_cols) == 0) {
    stop("No random-effect standard-deviation draws (sd_*) found in the brms posterior.")
  }
  bodies <- sub("^sd_", "", sd_cols)
  # brms names each group-level SD column sd_<group>__<coef>. The grouping-factor
  # name may itself contain "__" (e.g. a user context or dimension column literally
  # named site__id), so recover the group by splitting on the LAST "__": the group is
  # everything before it and the coefficient is the final segment. Splitting on the
  # FIRST "__" -- sub("__.*$", "", bodies) -- truncated site__id to site, so that
  # grouping was reported missing (the by-name lookups in maihda_cc_summary_brms())
  # or silently merged under the wrong key. brms coefficient names never contain
  # "__" (interactions use ":", powers use I()), so the last "__" is unambiguously
  # the group/coefficient separator, and two coefficients of one group still share a
  # group key -- preserving the random-slope rejection below.
  last_sep <- vapply(gregexpr("__", bodies, fixed = TRUE),
                     function(pos) if (pos[1L] == -1L) NA_integer_ else max(pos),
                     integer(1))
  groups <- ifelse(is.na(last_sep), bodies, substr(bodies, 1L, last_sep - 1L))
  out <- list()
  for (g in unique(groups)) {
    idx_g <- which(groups == g)
    cols_g <- sd_cols[idx_g]
    if (length(cols_g) > 1L) {
      stop("The '", g, "' random effect must include only an intercept for MAIHDA ",
           "variance calculations (found multiple sd_", g,
           "__* draws, suggesting random slopes).", call. = FALSE)
    }
    # A single non-Intercept coefficient is a slope-only term such as (0 + x | g):
    # its SD draws are the SLOPE's, and squaring them here would silently report a
    # covariate-dependent variance as the group's intercept variance. The coefficient
    # is the segment after the last "__" (see the group/coefficient split above); a
    # column with no "__" separator carries no coefficient name to check and keeps
    # the historical permissive fallback.
    coef_g <- if (is.na(last_sep[idx_g])) NA_character_ else
      substring(bodies[idx_g], last_sep[idx_g] + 2L)
    if (!is.na(coef_g) && coef_g != "Intercept") {
      stop("The '", g, "' random effect must include an intercept for MAIHDA ",
           "variance calculations (found only sd_", g, "__", coef_g,
           " draws, suggesting a slope-only random effect such as (0 + ", coef_g,
           " | ", g, ")).", call. = FALSE)
    }
    out[[g]] <- as.numeric(draws[[cols_g]])^2
  }
  out
}

# Named numeric vector of posterior-median intercept variances per group (brms),
# mirroring maihda_random_variances_lme4() for the point summary: the same summary of
# each variance as maihda_stratum_variance_brms() and the variance-components tables.
maihda_random_variances_brms <- function(model) {
  draws <- maihda_posterior_draws_brms(model)
  gv <- maihda_group_variance_draws_brms(draws)
  vapply(gv, stats::median, numeric(1))
}

# Split a named variance vector into additive (sum of the dimension REs), the
# interaction (the intersection RE), and the per-dimension vector relabelled by the
# human dimension name. dim_groups maps each strata_var to its RE grouping-factor
# name; interaction_group is the intersection RE name (usually "stratum"). Works on a
# named numeric vector (lme4 point) -- the per-draw brms path computes the same split
# directly from the draws list.
maihda_cc_variance_split <- function(var_named, dim_groups, interaction_group) {
  dim_re <- unname(dim_groups)
  needed <- c(dim_re, interaction_group)
  missing_re <- setdiff(needed, names(var_named))
  if (length(missing_re) > 0) {
    stop("Cross-classified variance partition is missing the random effect(s): ",
         paste(missing_re, collapse = ", "),
         ". Expected one intercept per dimension plus the intersection effect.",
         call. = FALSE)
  }
  per_dim <- var_named[dim_re]
  names(per_dim) <- names(dim_groups)
  list(
    per_dim = per_dim,
    additive = sum(per_dim),
    interaction = unname(var_named[interaction_group])
  )
}

# The crossed-dimensions partition arithmetic. Elementwise, so it serves the lme4
# point estimate (scalars), the lme4 bootstrap, and the brms posterior (per-draw
# vectors) identically. between = additive + interaction (total between-strata
# variance); vpc = between / (between + within + other); additive/interaction shares
# are the split of the between-strata variance (the crossed-dimensions analogue of
# the PCV). 'other' carries any random-effect variance outside the stratum structure
# -- e.g. a contextual (1 | school) intercept from fit_maihda(context = ) -- so the
# VPC stays the between-strata share of ALL unexplained variance, consistent with
# the single-stratum summary; it defaults to 0 for the plain decomposition.
maihda_cc_partition <- function(additive, interaction, within, other = 0) {
  between <- additive + interaction
  total <- between + within + other
  # The additive / interaction shares split the between-strata variance, so they are
  # undefined when there is no between-strata variance (between == 0): additive / 0
  # and interaction / 0 are 0 / 0 = NaN, a degenerate fit (every stratum's additive
  # and interaction variance estimated at exactly zero). Report NA rather than leaking
  # NaN to the public summary. Likewise the VPC is undefined when total variance is 0.
  safe_ratio <- function(num, den) ifelse(den > 0, num / den, NA_real_)
  list(
    additive = additive,
    interaction = interaction,
    between = between,
    within = within,
    other = other,
    total = total,
    vpc = safe_ratio(between, total),
    additive_share = safe_ratio(additive, between),
    interaction_share = safe_ratio(interaction, between)
  )
}

# Variance-components table for a crossed-dimensions summary: one (non-overlapping)
# row per dimension, then the intersection, any contextual random intercepts, the
# within-stratum (residual) term, and the total, so the proportions sum to 1 and
# plot_vpc() can read it directly. The additive subtotal and the shares live on the
# summary's $decomposition, not here, to avoid double counting. The table is tagged
# so plot_vpc() colours it as a crossed-dimensions split. (The attr value keeps the
# historical "cross_classified" spelling for compatibility with stored objects.)
maihda_cc_components_table <- function(per_dim, interaction_var, within_var,
                                       per_context = NULL) {
  components <- c(sprintf("Additive: %s", names(per_dim)),
                  "Intersectional interaction")
  variances <- c(unname(per_dim), interaction_var)
  if (!is.null(per_context) && length(per_context) > 0) {
    components <- c(components, sprintf("Context: %s", names(per_context)))
    variances <- c(variances, unname(per_context))
  }
  components <- c(components, "Within-stratum (residual)")
  variances <- c(variances, within_var)
  total_variance <- sum(variances)
  proportions <- if (is.finite(total_variance) && total_variance > 0) {
    variances / total_variance
  } else {
    rep(NA_real_, length(variances))
  }
  out <- data.frame(
    component = c(components, "Total"),
    variance = c(variances, total_variance),
    sd = sqrt(c(variances, total_variance)),
    proportion = c(proportions, 1.0),
    stringsAsFactors = FALSE
  )
  attr(out, "kind") <- "cross_classified"
  attr(out, "n_dimensions") <- length(per_dim)
  attr(out, "n_contexts") <- if (is.null(per_context)) 0L else length(per_context)
  out
}

# ---- Explicit NA levels ------------------------------------------------------
# A factor can hold NA as a level of its own (addNA()). is.na() is FALSE on its rows,
# so na.omit() and complete.cases() keep them, and each engine reads the level its own
# way: lme4 fits the rows with no random effect of that grouping, brms makes them a
# unit, glmer counts them as events of a two-level outcome. make_strata() reads it as a
# missing value. So does every column below that decides which rows a model fits.

# The columns of `data` in which an explicit NA level counts as a missing value: the
# variables of the outcome, the grouping variables of every random-effect term (the
# shorthand's dimensions, a stratum column, a context written in the formula), on the
# ready-made route the stratum dimensions make_strata() recorded, and the columns named
# in `...` (context, id, group). A covariate keeps R's own coding, a dummy for the
# level.
maihda_na_level_columns <- function(formula, data, ...) {
  vars <- character(0)
  if (inherits(formula, "formula")) {
    if (length(formula) == 3L) vars <- all.vars(formula[[2L]])
    grouping <- unlist(lapply(reformulas::findbars(formula),
                              function(b) all.vars(b[[3L]])), use.names = FALSE)
    vars <- c(vars, grouping)
    if ("stratum" %in% grouping && is.character(attr(data, "strata_vars"))) {
      vars <- c(vars, attr(data, "strata_vars"))
    }
  }
  vars <- c(vars, unlist(lapply(list(...), function(v) if (is.character(v)) v),
                         use.names = FALSE))
  intersect(unique(vars), names(data))
}

# Turns the explicit NA level of each factor column in `vars` into a missing value,
# so the engines, the family detection and the auto-bin cut-points leave those rows
# out as they leave out a plain NA. The other levels keep their order and the factor
# its class and attributes; a contrasts matrix, which spans the old levels, goes, as
# model.frame() drops it when levels go. Returns list(data, na_levels): the columns
# with rows in the level and their number (a named integer, empty when none), which
# one message from `fn` names (none when `fn` is NULL). Data already read this way
# have no such level left, so a fit from its $data or $original_data records none.
maihda_na_levels_as_missing <- function(data, vars, fn = NULL) {
  found <- integer(0)
  if (is.data.frame(data)) {
    for (v in intersect(vars, names(data))) {
      x <- data[[v]]
      lev <- levels(x)
      if (!is.factor(x) || !anyNA(lev)) next
      codes <- as.integer(x)
      y <- match(codes, which(!is.na(lev)))
      attributes(y) <- attributes(x)
      attr(y, "levels") <- lev[!is.na(lev)]
      if (is.matrix(attr(y, "contrasts"))) attr(y, "contrasts") <- NULL
      data[[v]] <- y
      n <- sum(!is.na(codes) & is.na(y))
      if (n > 0) found[[v]] <- n
    }
  }
  if (length(found) > 0 && !is.null(fn)) {
    message(fn, ": ", maihda_na_levels_text(found))
  }
  list(data = data, na_levels = found)
}

# The sentence naming the columns whose explicit NA level counts as a missing value,
# and the rows in it: the message of the fitting functions and maihda_describe()'s
# $warnings line.
maihda_na_levels_text <- function(counts) {
  paste0("an explicit NA level counts as a missing value: ",
         paste(sprintf("'%s' (%d %s)", names(counts), as.integer(counts),
                       ifelse(counts == 1, "row", "rows")), collapse = ", "),
         ".")
}

# ---- Contextual cross-classified MAIHDA (stratum x place/institution) -------
# These support fit_maihda(context = ): individuals cross-classified by their
# intersectional stratum AND one or more higher-level contexts (school, hospital,
# region, ...), outcome ~ covars + (1 | stratum) + (1 | context). This is the
# literature's "cross-classified MAIHDA" (e.g. hospitals in Wemrell & Merlo's AMI
# study; schools in Prior et al.'s London students study) -- distinct from the
# crossed-DIMENSIONS decomposition above, which crosses the stratum dimensions'
# own main effects. The partition splits the unexplained variance into
# between-stratum vs. between-context vs. residual.

# Validate the `context` argument against the data: a character vector of existing
# column names, none of which may be (or collide with) the stratum machinery.
# Returns the validated (de-duplicated) vector, or NULL.
maihda_validate_context <- function(context, data) {
  if (is.null(context)) {
    return(NULL)
  }
  if (!is.character(context) || length(context) == 0 || anyNA(context) ||
      any(!nzchar(context))) {
    stop("'context' must be a character vector of column names in 'data' (e.g. ",
         "context = \"school\").", call. = FALSE)
  }
  context <- unique(context)
  missing_cols <- setdiff(context, names(data))
  if (length(missing_cols) > 0) {
    stop("Context variable(s) not found in data: ",
         paste(missing_cols, collapse = ", "), call. = FALSE)
  }
  if ("stratum" %in% context) {
    stop("'context' cannot include \"stratum\": the stratum random intercept is the ",
         "intersectional effect itself. Name the higher-level context column(s) ",
         "(e.g. school, hospital, region) instead.", call. = FALSE)
  }
  context
}

# The contextual partition arithmetic. Elementwise like maihda_cc_partition(), so
# it serves the lme4 point estimate (scalars), the lme4 bootstrap, and the brms
# posterior (per-draw vectors) identically. var_context is a NAMED list (or vector)
# with one element per context variable; var_other carries any further random
# effects outside stratum/context so the total still spans all unexplained variance.
# vpc_stratum is the headline MAIHDA VPC/ICC (the between-stratum share);
# vpc_context_total is the contexts' share (the general contextual effect).
maihda_context_partition <- function(var_stratum, var_context, var_residual,
                                     var_other = 0) {
  context_list <- if (is.list(var_context)) var_context else as.list(var_context)
  context_total <- Reduce(`+`, context_list)
  total <- var_stratum + context_total + var_residual + var_other
  list(
    stratum = var_stratum,
    context = context_list,
    context_total = context_total,
    residual = var_residual,
    other = var_other,
    total = total,
    vpc_stratum = var_stratum / total,
    vpc_context = lapply(context_list, function(v) v / total),
    vpc_context_total = context_total / total
  )
}

# Variance-components table for a contextual summary: the between-stratum row, one
# "Context: <name>" row per context, any other random effects, the residual, and
# the total. Keeps the canonical "Between-stratum (random)" / "Within-stratum
# (residual)" labels so existing consumers (compare_maihda_groups, plot_vpc) that
# match on them keep working; tagged kind = "contextual" for the plot layer.
maihda_context_components_table <- function(var_stratum, per_context,
                                            var_other_random, var_residual) {
  var_other_random <- max(0, var_other_random, na.rm = TRUE)
  components <- c("Between-stratum (random)",
                  sprintf("Context: %s", names(per_context)))
  variances <- c(var_stratum, unname(per_context))
  if (is.finite(var_other_random) && var_other_random > sqrt(.Machine$double.eps)) {
    components <- c(components, "Other random effects")
    variances <- c(variances, var_other_random)
  }
  components <- c(components, "Within-stratum (residual)")
  variances <- c(variances, var_residual)
  total_variance <- sum(variances)
  proportions <- if (is.finite(total_variance) && total_variance > 0) {
    variances / total_variance
  } else {
    rep(NA_real_, length(variances))
  }
  out <- data.frame(
    component = c(components, "Total"),
    variance = c(variances, total_variance),
    sd = sqrt(c(variances, total_variance)),
    proportion = c(proportions, 1.0),
    stringsAsFactors = FALSE
  )
  attr(out, "kind") <- "contextual"
  attr(out, "n_contexts") <- length(per_context)
  out
}

# Normalize the user-facing `decomposition` argument shared by maihda(),
# compare_maihda_groups() and the app helpers. "cross-classified" can mean two
# designs: the crossed-dimensions decomposition, or the literature's cross-classified
# MAIHDA of strata crossed with places (fit_maihda(context = )). It is refused with an
# error that names both.
maihda_resolve_decomposition <- function(decomposition) {
  # A caller may pass its own multi-element formal default (e.g.
  # c("two-model", "crossed-dimensions")); take the first as the default, mirroring
  # match.arg()'s behaviour, so adding "longitudinal" to the choices below does not
  # break callers whose default vector no longer equals the full choice set.
  if (length(decomposition) > 1) {
    decomposition <- decomposition[1]
  }
  if (identical(decomposition, "cross-classified")) {
    stop("decomposition = \"cross-classified\" is not a decomposition. For the ",
         "model that crosses the stratum dimensions' main effects as random ",
         "intercepts, use decomposition = \"crossed-dimensions\"; for a ",
         "cross-classified MAIHDA of strata crossed with places or institutions ",
         "(e.g. schools, hospitals), use the 'context' argument.", call. = FALSE)
  }
  match.arg(decomposition, c("two-model", "crossed-dimensions", "longitudinal"))
}

# A stratum summarised by ONE number requires an intercept-only random-effect
# block: with a random slope the stratum effect is a line, not a point, and the
# intercept alone is that line evaluated where the slope variables are zero (an
# extrapolation for uncentered covariates -- rankings can invert). Shared by the
# lme4 and brms stratum extractors, which pass the requested group's
# non-intercept effect names.
maihda_stop_stratum_ranef_slopes <- function(group, offending) {
  if (length(offending) == 0) {
    return(invisible(TRUE))
  }
  stop("The '", group, "' random effects include random slopes (",
       paste(offending, collapse = ", "), "), so a stratum is not described ",
       "by a single random effect: the intercept alone is the stratum effect ",
       "only where the slope variables are zero. MAIHDA stratum estimates ",
       "support intercept-only random effects; for a growth-curve design fit ",
       "the model longitudinally (fit_maihda(id = , time = ) or ",
       "maihda(decomposition = \"longitudinal\")), whose stratum-level ",
       "predictions return the per-stratum trajectory.", call. = FALSE)
}

# Variances of the random effects of `group` in an lme4 fit given its fixed effects: a matrix
# with a row per level and a column per effect, like the data frame of `group` in `re`, the
# value of lme4::ranef(model, condVar = TRUE). NULL when several terms share the factor. They
# are the ones `re` holds, except for a fit whose factors hold the dispersion already
# (maihda_lme4_factor_scale()): lme4 2.1-0 multiplies by it once more
# (https://github.com/lme4/lme4/issues/1071), so there they are computed from the factors.
maihda_lme4_ranef_var <- function(model, re, group) {
  effects <- ncol(re[[group]])
  cond_var <- attr(re[[group]], "postVar")
  if (length(dim(cond_var)) != 3L) {
    return(NULL)
  }
  if (identical(maihda_lme4_factor_scale(model), stats::sigma(model))) {
    return(matrix(unlist(lapply(seq_len(effects), function(k) cond_var[k, k, ])),
                  ncol = effects))
  }
  flist <- lme4::getME(model, "flist")
  ends <- lme4::getME(model, "Gp")
  term <- which(attr(flist, "assign") == match(group, names(flist)))
  rows <- seq(ends[term] + 1L, ends[term + 1L])
  own <- Matrix::sparseMatrix(i = rows, j = seq_along(rows), x = 1,
                              dims = c(ends[length(ends)], length(rows)))
  matrix(maihda_lme4_combination_var(model, own), ncol = effects, byrow = TRUE)
}

# allow_slope_columns: the LONGITUDINAL summary legitimately reads the intercept
# column of a slope-carrying growth block (its trajectory table reports the
# slopes separately), so it opts out explicitly; every other caller -- notably
# predict_maihda(type = "strata") -- keeps the default and errors rather than
# silently reporting the intercept-only effect. Scoped to the REQUESTED group:
# a slope on some other random effect leaves this group's intercept BLUP a
# complete description of this group's effect.
maihda_stratum_ranef_lme4 <- function(model, group = "stratum",
                                      allow_slope_columns = FALSE) {
  re <- lme4::ranef(model, condVar = TRUE)
  if (!group %in% names(re)) {
    stop("No '", group, "' random effects found in the model.")
  }

  group_re <- re[[group]]
  effect_names <- colnames(group_re)
  if (!allow_slope_columns) {
    maihda_stop_stratum_ranef_slopes(group,
                                     maihda_non_intercept_effects(effect_names))
  }
  intercept_name <- intersect(c("(Intercept)", "Intercept"), effect_names)
  if (length(intercept_name) == 0) {
    stop("The '", group, "' random effect must include an intercept for MAIHDA stratum estimates.")
  }

  effect_idx <- match(intercept_name[1], effect_names)
  cond_var <- maihda_lme4_ranef_var(model, re, group)
  se <- if (is.null(cond_var)) {
    rep(NA_real_, nrow(group_re))
  } else {
    sqrt(cond_var[, effect_idx])
  }

  random_effect <- group_re[[effect_idx]]
  data.frame(
    stratum = rownames(group_re),
    stratum_id = suppressWarnings(as.integer(rownames(group_re))),
    random_effect = random_effect,
    se = se,
    lower_95 = random_effect - 1.96 * se,
    upper_95 = random_effect + 1.96 * se,
    stringsAsFactors = FALSE
  )
}

# allow_slope_columns: see maihda_stratum_ranef_lme4 -- same contract, and the
# default guard also retires the lone-effect fallback below for slope-only
# blocks (a (0 + x | stratum) fit no longer has its slope presented as THE
# stratum effect).
maihda_stratum_ranef_brms <- function(model, group = "stratum",
                                      allow_slope_columns = FALSE) {
  if (!requireNamespace("brms", quietly = TRUE)) {
    stop("Package 'brms' is required to work with brms models. Please install it with: install.packages('brms')")
  }

  re <- brms::ranef(model, summary = TRUE)
  if (!group %in% names(re)) {
    stop("No '", group, "' random effects found in the brms model.")
  }

  group_re <- re[[group]]
  if (length(dim(group_re)) != 3) {
    stop("Unexpected brms random-effects shape; expected levels x summaries x effects.")
  }

  effect_names <- dimnames(group_re)[[3]]
  if (!allow_slope_columns) {
    maihda_stop_stratum_ranef_slopes(group,
                                     maihda_non_intercept_effects(effect_names))
  }
  idx <- match(TRUE, effect_names %in% c("(Intercept)", "Intercept"))
  if (is.na(idx)) {
    if (length(effect_names) == 1) {
      idx <- 1
    } else {
      stop("The '", group, "' random effect must include an intercept for MAIHDA stratum estimates.")
    }
  }

  data.frame(
    stratum = dimnames(group_re)[[1]],
    stratum_id = suppressWarnings(as.integer(dimnames(group_re)[[1]])),
    random_effect = group_re[, "Estimate", idx],
    se = group_re[, "Est.Error", idx],
    lower_95 = group_re[, "Q2.5", idx],
    upper_95 = group_re[, "Q97.5", idx],
    stringsAsFactors = FALSE
  )
}

# Gaussian level-1 (residual) variance for VPC. For an unweighted lmer this is the
# usual sigma^2. With prior weights w_i the observation-level residual variance is
# sigma^2 / w_i, so there is no single residual variance; we report the mean
# conditional residual variance, mean_i(sigma^2 / w_i) = sigma^2 * mean(1 / w_i),
# as the level-1 variance (see the VPC note in summary.maihda_model()). Reduces to
# sigma^2 when all weights are 1.
maihda_gaussian_residual_variance_lme4 <- function(model, vc = lme4::VarCorr(model)) {
  sigma2 <- attr(vc, "sc")^2
  w <- tryCatch(maihda_fit_rows_weights(model), error = function(e) NULL)
  if (is.null(w) || length(w) == 0) {
    return(sigma2)
  }
  w <- as.numeric(w)
  w <- w[is.finite(w) & w > 0]
  if (length(w) == 0 || isTRUE(all(abs(w - 1) < sqrt(.Machine$double.eps)))) {
    return(sigma2)
  }
  sigma2 * mean(1 / w)
}

# Prior (precision) weights to use when SIMULATING responses from an lme4 fit, or
# NULL when lme4's own simulate() is to draw them. Returns a numeric vector for an
# inverse Gaussian fit, and for a Gaussian one, whatever its link, whose USABLE
# (finite, positive) prior weights are not all 1; any other fit, and one with no
# usable weight at all, yields NULL.
# The vector is returned verbatim, unusable entries included -- lmer does accept a
# zero weight, and dropping the whole correction because one row carries one would
# silently return that fit to the equal-variance bug. maihda_simulate_lme4() gives
# those rows lme4's own sigma; maihda_gaussian_residual_variance_lme4() likewise
# ignores them rather than the fit.
maihda_lme4_simulation_weights <- function(model) {
  if (!inherits(model, "merMod")) {
    return(NULL)
  }
  family <- stats::family(model)$family
  if (!family %in% c("gaussian", "inverse.gaussian")) {
    return(NULL)
  }
  w <- tryCatch(maihda_fit_rows_weights(model), error = function(e) NULL)
  if (is.null(w) || length(w) == 0) {
    return(NULL)
  }
  w <- as.numeric(w)
  usable <- is.finite(w) & w > 0
  if (!any(usable)) {
    return(NULL)
  }
  # Every usable weight is 1, so the residual sd is sigma on every row anyway
  # (unusable rows fall back to sigma too) -- lme4's Gaussian draws are already right.
  if (family == "gaussian" &&
      isTRUE(all(abs(w[usable] - 1) < sqrt(.Machine$double.eps)))) {
    return(NULL)
  }
  w
}

# Parametric-bootstrap response draws from an lme4 fit, honouring PRIOR (precision)
# weights. Every MAIHDA bootstrap (VPC, PCV, context, crossed dimensions,
# longitudinal, PCV importance) routes its simulation through here.
#
# lme4's simulate.merMod() draws the Gaussian conditional residual as
# sigma * rnorm(n) for EVERY row, ignoring the prior weights, even though an lmer
# fitted with weights w_i has conditional residual variance sigma^2 / w_i -- the
# semantics maihda_gaussian_residual_variance_lme4() encodes for the point VPC, and
# the semantics lme4::refit() keeps when it refits the draw. Simulating
# equal-variance noise and refitting under 1/w_i weights inflates the bootstrap
# residual variance by roughly mean(w) (a factor of ~12 for weights of 1 vs 25, and
# a factor of c even for a CONSTANT weight c != 1), so intervals built that way do
# not surround their own point estimate. It does the same, with a warning, for a glmer
# fit with a Gaussian outcome and another link. An inverse Gaussian outcome it draws
# with the variance mu^3 sigma / w_i in place of mu^3 sigma^2 / w_i, 7 times too large
# at a dispersion of 0.02 (https://github.com/lme4/lme4/issues/1059).
#
# For such a fit we therefore ask lme4 for the mean of every row given its random
# effects (cond.sim = FALSE) and draw the outcome around it ourselves, leaving lme4's
# random-effect simulation untouched. Every other fit takes the plain
# stats::simulate() path.
#
# simulate.merMod() both READS and WRITES on the ORIGINAL input rows under
# na.action = na.exclude, and only the writing half can be repaired afterwards.
#
# Writing: it passes its draws through napredict(), so they come back padded with an
# NA at each dropped position -- NOT the one-value-per-model-frame-row that
# maihda_refit_draw() below documents and that lme4::refit() needs.
#
# Reading: lme4:::.simulateFun() takes the fit's prior weights straight off the model
# ("weights <- weights(object)") and hands them to the family's simulator as `wts`,
# which under na.exclude is the PADDED vector -- longer than the n fitted values it is
# paired with, and NA-carrying. Every GLMM simulator opens with a scalar test on it
# (binomial any(wts %% 1 != 0), Poisson and negative binomial any(wts != 1)), and for
# an UNWEIGHTED fit those reduce to any(c(FALSE, ..., NA)) == NA, so the call dies
# inside lme4 with "missing value where TRUE/FALSE needed" BEFORE any draw is made --
# no result to post-process.
#
# any() short-circuits, and that decides exactly who broke (each measured on HEAD): a
# WEIGHTED Poisson or negative binomial survived, a real weight != 1 returning TRUE
# before the NA is reached, while the binomial had no such escape -- integer weights
# are all FALSE under `%% 1 != 0`, so the NA decided it weighted or not. So every
# bootstrap that simulates from the FITTED model -- the VPC, the PCV, the
# crossed-dimensions VPC and the longitudinal VPC(t) band -- was dead for any binomial
# and for an unweighted Poisson or negative binomial, and a cbind() binomial would
# have drawn rbinom(n, size = wts) from padded trial counts even without the NA.
# Gaussian survived throughout: the LMM branch never touches `weights`.
#
# Two bootstraps were NOT affected, both because they simulate from a fit that records
# no na.action of its own, so there is no padding to read (each MEASURED on HEAD, not
# assumed): df_method = "bootstrap", whose draws come from the restricted null fit --
# maihda_refit_reduced() refitting the reduced formula on the fit's own analytic frame,
# or failing that maihda_restrict_fixef()'s design-matrix refit, both complete-case --
# and pcv_importance(), whose shared preamble reduces to one complete-case sample
# before fitting, the reason maihda_refit_draw() gives below.
# maihda_lme4_unpadded_fit() is a no-op for all of these.
#
# So simulate from a fit whose accessors do not pad, and keep the unpadding of the
# RESULT as the guarantee it always was -- with lme4 now reading analytic rows the
# draw already has one value per model-frame row, so the strip is a no-op. The
# ORIGINAL model still governs that check and the later refit.
maihda_simulate_lme4 <- function(model, nsim) {
  sim_model <- maihda_lme4_unpadded_fit(model)
  simulate_rows <- function(...) {
    maihda_unpad_fit_rows(stats::simulate(sim_model, nsim = nsim, ...), model,
                          "simulated response")
  }
  w <- maihda_lme4_simulation_weights(model)
  if (is.null(w)) {
    return(simulate_rows())
  }
  sim <- simulate_rows(cond.sim = FALSE)
  # Fall back to lme4's own draws if the residual-free predictor is not the
  # one-value-per-row shape the weight vector describes (e.g. a matrix response).
  # NROW(), not nrow(): the latter is NULL for a non-matrix-like object, and a
  # guard that errors is worse than the shape it guards against.
  if (NROW(sim) != length(w)) {
    return(simulate_rows())
  }
  sigma_hat <- stats::sigma(model)
  # A row whose weight is zero (or non-finite) contributes nothing to the weighted
  # likelihood, so its drawn value cannot affect the refit -- but it must stay
  # finite, so give it lme4's own sigma instead of an infinite sd.
  usable <- is.finite(w) & w > 0
  sd_i <- rep(sigma_hat, length(w))
  sd_i[usable] <- sigma_hat / sqrt(w[usable])
  inverse_gaussian <- identical(stats::family(model)$family, "inverse.gaussian")
  for (i in seq_len(ncol(sim))) {
    sim[[i]] <- if (inverse_gaussian) {
      maihda_rinvgauss(sim[[i]], sd_i^2)
    } else {
      sim[[i]] + stats::rnorm(length(w), mean = 0, sd = sd_i)
    }
  }
  sim
}

# One draw from each inverse Gaussian distribution with a mean in `mean` and the variance
# mean^3 * dispersion, by the method of Michael, Schucany and Haas (1976). `r` is the smaller
# root of their quadratic equation as a share of the mean, written so that no digits cancel,
# and 1 / r the larger. NA for a mean that is not positive, which some links allow.
maihda_rinvgauss <- function(mean, dispersion) {
  mean[!(mean > 0)] <- NA
  n <- length(mean)
  y <- mean * dispersion * stats::rnorm(n)^2 / 2
  r <- 1 / (1 + y + sqrt(y * (y + 2)))
  mean * ifelse(stats::runif(n) <= 1 / (1 + r), r, 1 / r)
}

# Refit `model` on one bootstrap draw. Every MAIHDA bootstrap refit goes through
# here so that the draw is first tagged as ALREADY being on the model frame's rows.
#
# lme4::refit() treats a `newresp` carrying no "na.action" attribute as being on
# the ORIGINAL data scale, and drops the rows the fit's own na.action removed:
#
#   if (!is.null(na.act <- attr(object@frame, "na.action")) &&
#       is.null(attr(newresp, "na.action"))) newresp <- newresp[-na.act]
#
# But a draw simulated from a fit has one value per row of the MODEL FRAME --
# those rows are already gone -- so it was truncated a second time and the refit
# failed outright with "replacement has <n - k> rows, data has <n>". That
# disabled the VPC bootstrap, the PCV bootstrap, the fixed-effect bootstrap and
# the longitudinal VPC band outright on any fit whose data carried an NA.
# pcv_importance() routes through here too, but is NOT affected: its shared
# preamble (maihda_pcv_attribution_setup) reduces to ONE complete-case analytic
# sample before fitting, so its subset models never carry an na.action and the
# tag below is a no-op for them.
#
# The tag has to name the model being refitted INTO, not the one simulated FROM:
# a null-restricted draw comes from a fit built on the complete-case design
# matrix, which carries no na.action of its own. lme4 only ever tests is.null()
# on the attribute and never reads its value. A fit that dropped no rows is
# untouched, so those refits stay bit-identical.
#
# A glmer fit is refitted by a search of the package's own (maihda_refit_glmer_draw(), to
# which `vcov` belongs). Any other fit, and a glmer fit that search does not take, is
# refitted by lme4::refit() from maihda_refit_start(model): the fit's own estimates, with a
# variance parameter just above zero started at zero. That is never done with a glmer fit with
# a dispersion and an nAGQ of 1 or more (maihda_refit_glmer_scale()): a draw it cannot be
# refitted to stops with an error, which the bootstraps count.
#
# lme4::refit() of a glmer fit with an `offset` argument writes into the offset of the model
# it is given, which it shares with the refit, and puts the offset back only at its end. A
# refit that stops half way (an interrupt, options(warn = 2), a handler around the call)
# would leave `model` with another offset, and its later refits and predictions wrong, so
# each refit gets a copy of the offset.
maihda_refit_draw <- function(model, newresp, vcov = FALSE) {
  # The premise above -- "a draw has one value per row of the MODEL FRAME" -- holds
  # for na.omit but NOT for na.exclude, where simulate() pads its draws back out to
  # the original input rows. Tagging such a draw suppresses the very truncation it
  # needs, and every refit then fails with "replacement has <n> rows, data has
  # <n - k>", disabling the whole bootstrap. Strip the padding first, which restores
  # the premise; a draw already on the fitted rows is returned untouched, so the
  # na.omit path is unchanged.
  newresp <- maihda_unpad_fit_rows(newresp, model, "bootstrap draw")
  if (is.null(attr(newresp, "na.action"))) {
    na_act <- attr(tryCatch(model@frame, error = function(e) NULL), "na.action")
    if (!is.null(na_act)) attr(newresp, "na.action") <- na_act
  }
  if (maihda_glmer_quadrature(model) && maihda_glmer_has_scale(model)) {
    return(suppressWarnings(suppressMessages(maihda_refit_glmer_scale(model, newresp, vcov))))
  }
  searched <- tryCatch(
    suppressWarnings(suppressMessages(maihda_refit_glmer_draw(model, newresp, vcov))),
    error = maihda_no_refit)
  if (!is.null(searched)) {
    return(searched)
  }
  start <- maihda_refit_start(model)
  offset <- start@frame[["(offset)"]]
  if (!is.null(offset)) {
    start@frame[["(offset)"]] <- offset + 0
  }
  lme4::refit(start, newresp = newresp)
}

# The refit of the glmer fit `model` (nAGQ of 1 or more) to the draw `newresp`, a response on
# the rows of its model frame: at the maximum of the likelihood that a search from the fit's
# estimates finds (maihda_refit_glmer_search()). NULL for any other fit, for one with a block
# lme4 does not hold as a full Cholesky factor (maihda_lme4_full_factors()), and where the
# likelihood cannot be evaluated at the fit's estimates.
#
# lme4::refit() starts at the fit's estimates as well, but runs glmer's Nelder-Mead from there
# with a first step of 0.02 for every parameter, whatever its units.
#
# lme4::refit() makes the fits here too, one at the fit's estimates, for its deviance function,
# and one where the search ends, with an optimiser that stops at its first evaluation. That
# last fit records what one of lme4's own would, with the evaluations and the exit code of the
# search. With `vcov` it has the derivatives from which vcov() takes a glmer fit's standard
# errors, where one of lme4's own would: when `model` has them and no variance is zero. They
# take 2 p^2 evaluations of the deviance for p parameters: 162 for 9, where the search takes
# about 85.
#
# What lme4 says of these fits is dropped. It announces every singular one, which half of the
# draws of a bootstrap can be, and its checks after the fit are no measure of a search that
# lme4 did not make; whether that search converged is in the exit code, which the bootstraps
# count (maihda_lme4_optimizer_failed()).
maihda_refit_glmer_draw <- function(model, newresp, vcov = FALSE) {
  if (!maihda_glmer_quadrature(model) || !maihda_lme4_full_factors(model)) {
    return(NULL)
  }
  # refit() starts at lme4::fixef(). For a design that lme4 scaled, as glmerControl(autoscale =
  # TRUE) does, that is in the units of the covariates, and `@beta`, like the search, in those of
  # the design. `reported` is fixef() as a matrix.
  reported <- vapply(seq_along(model@beta), function(j) {
    one <- model
    one@beta <- as.numeric(seq_along(model@beta) == j)
    unname(lme4::fixef(one))
  }, numeric(length(model@beta)))
  refit_at <- function(theta, beta, derivatives) {
    start <- model
    start@pp <- model@pp$copy()
    start@pp$setTheta(theta)
    start@beta <- solve(reported, beta)
    # refit() takes the control of a fit that records optimx, and fails on one that records a
    # function as its optimiser.
    start@optinfo$optimizer <- "Nelder_Mead"
    if (!derivatives) {
      start@optinfo["derivs"] <- list(NULL)
    }
    # lme4 writes into the memory of an offset (maihda_refit_draw()).
    offset <- start@frame[["(offset)"]]
    if (!is.null(offset)) {
      start@frame[["(offset)"]] <- offset + 0
    }
    lme4::refit(start, newresp = newresp,
                control = lme4::glmerControl(optimizer = "Nelder_Mead",
                                             optCtrl = list(MinfMax = 1e300)))
  }
  first <- refit_at(unname(lme4::getME(model, "theta")), model@beta, FALSE)
  # getME() takes `verbose` from the call, and would print every evaluation of the search.
  first@call$verbose <- NULL
  deviance <- lme4::getME(first, "devfun")
  settings <- environment(deviance)
  # Every evaluation starts its penalised least squares at `lp0`. lme4 puts the strata effects
  # of the draw at the fit's variances there, without the fixed effects. With variances near
  # zero that is a mean of 1, from where the first step overshoots and the evaluation fails
  # for counts of about 30 and more. The start here is the one lme4 makes from a response
  # alone, as glm() does. `eta` holds the offset once, and the deviance function adds it to
  # `lp0` again.
  response <- lme4::mkRespMod(first@frame, family = stats::family(first))
  settings$lp0 <- response$eta - 2 * settings$baseOffset
  end <- maihda_refit_glmer_search(model, deviance)
  if (is.null(end)) {
    return(NULL)
  }
  fit <- refit_at(end$theta, end$beta, vcov)
  fit@optinfo["optimizer"] <- list(model@optinfo$optimizer)
  fit@optinfo["control"] <- list(model@optinfo$control)
  fit@optinfo$feval <- end$feval
  fit@optinfo$conv$opt <- end$conv
  fit
}

# maihda_refit_glmer_draw() for a family with a dispersion (maihda_glmer_has_scale()), without
# lme4::refit(). lme4::refit() starts every evaluation of the deviance at a linear predictor
# made without the fixed effects. For these families lme4 (2.1-0 and later) estimates the
# dispersion on the way, and from such a start an evaluation can stop with an error, as under a
# log link and a large mean, or end with the dispersion left at 1, at other variances than those
# of the maximum. It also stops at a gaussian("log") draw that holds a value below zero. The
# refit is made from the deviance function that was searched instead, as glmer() makes a fit. A
# fit the search does not take, without a fixed effect or with a block lme4 does not hold as a
# full Cholesky factor, gets glmer's Nelder-Mead on that function, from the fit's estimates.
maihda_refit_glmer_scale <- function(model, newresp, vcov = FALSE) {
  deviance <- maihda_refit_glmer_deviance(model, newresp)
  end <- if (maihda_lme4_full_factors(model)) maihda_refit_glmer_search(model, deviance)
  searched <- !is.null(end)
  if (!searched) {
    end <- list(theta = maihda_lme4_parameters(model), beta = model@beta)
  }
  settings <- environment(deviance)
  # getME() of lme4 1.1-37 leaves the bounds of the variance parameters out.
  settings$lower <- c(model@lower, rep(-Inf, length(model@beta)))
  # With a MinfMax of 1e300 the optimiser stops at its first evaluation.
  opt <- lme4::optimizeGlmer(deviance, optimizer = "Nelder_Mead", stage = 2, boundary.tol = 0,
                             start = list(theta = end$theta, fixef = end$beta),
                             control = if (searched) list(MinfMax = 1e300) else list(),
                             calc.derivs = vcov && !is.null(model@optinfo$derivs))
  checks <- lme4::checkConv(attr(opt, "derivs"), opt$par, lme4::glmerControl()$checkConv,
                            settings$lower)
  frame <- model@frame
  frame[[attr(attr(frame, "terms"), "response")]] <- newresp
  terms <- list(flist = model@flist, cnms = model@cnms, Gp = model@Gp, lower = model@lower,
                upper = attr(model, "upper"), reCovs = attr(model, "reCovs"))
  fit <- lme4::mkMerMod(settings, opt, terms, frame, model@call, checks)
  fit@optinfo["optimizer"] <- list(model@optinfo$optimizer)
  fit@optinfo["control"] <- list(model@optinfo$control)
  if (searched) {
    fit@optinfo$feval <- end$feval
    fit@optinfo$conv$opt <- end$conv
  }
  fit
}

# The deviance function (lme4::getME(, "devfun")) of the glmer fit `model` for the response
# `newresp`, for maihda_refit_glmer_scale(). An error where it has no value at the fit's
# estimates.
#
# lme4 makes one evaluation as it builds the function. It is made for the response of the fit
# here, with the fixed effects in the offset, so that it starts at its own solution: for
# another response, or without the fixed effects, it can stop. The response comes afterwards.
#
# Every evaluation of the function starts at the linear predictor `lp0`. From a poor start it
# stops, or ends at strata effects that are not the most likely ones, with a deviance ten to
# hundreds too high. As in glmer(), the start is the solution of a first evaluation, here at the
# fit's estimates. That one starts at the link of the response, as in glm(), and again at the
# fit's linear predictor, and the lower deviance counts. The first is a poor start where a value
# under an identity link is next to zero, the second where the strata of the response differ
# much from those of the fit.
maihda_refit_glmer_deviance <- function(model, newresp) {
  fixed <- drop(lme4::getME(model, "X") %*% model@beta)
  offset <- stats::model.offset(model@frame)
  offset <- if (is.null(offset)) numeric(length(fixed)) else as.numeric(offset)
  fitted <- model@resp$eta
  frame <- model@frame
  given <- frame[["(offset)"]]
  frame[["(offset)"]] <- fixed + if (is.null(given)) 0 else as.numeric(given)
  # lme4 adds the offset to it.
  frame[["(etastart)"]] <- fitted - offset - fixed
  draw <- model
  draw@frame <- frame
  # The function works in the memory of the predictor.
  draw@pp <- model@pp$copy()
  # getME() takes `verbose` from the call.
  draw@call$verbose <- NULL
  deviance <- lme4::getME(draw, "devfun")
  settings <- environment(deviance)
  settings$baseOffset <- offset
  # How lme4 (2.1-0 and later) estimates the dispersion: getME() takes its defaults.
  recorded <- model@devcomp$dims
  if (all(c("dispProfile", "maxPhiIter", "qEff") %in% names(recorded))) {
    settings$dispProfile <- as.logical(recorded[["dispProfile"]])
    settings$maxPhiIter <- as.integer(recorded[["maxPhiIter"]])
    settings$qEff <- as.numeric(recorded[["qEff"]])
  }
  frame[[attr(attr(frame, "terms"), "response")]] <- newresp
  settings$resp <- lme4::mkRespMod(frame, family = stats::family(model))
  # A value below zero has no link under gaussian("log").
  own <- suppressWarnings(stats::family(model)$linkfun(as.numeric(newresp)))
  own[!is.finite(own)] <- fitted[!is.finite(own)]
  at <- c(maihda_lme4_parameters(model), model@beta)
  lowest <- Inf
  for (start in list(own, fitted)) {
    settings$lp0 <- start - offset
    value <- tryCatch(deviance(at), error = maihda_no_refit)
    if (maihda_glmer_deviance_defined(value) && value < lowest) {
      lp0 <- settings$pp$linPred(1) + fixed
      lowest <- value
    }
  }
  if (!is.finite(lowest)) {
    stop("lme4 cannot evaluate the deviance of the refit at the estimates of the fit.",
         call. = FALSE)
  }
  settings$lp0 <- lp0
  deviance
}

# TRUE when `value`, of lme4's deviance function of a glmer fit, is one: lme4 (2.1-0 and later)
# returns 1e10 where it finds none for a family with a dispersion.
maihda_glmer_deviance_defined <- function(value) {
  isTRUE(is.finite(value) && value != 1e10)
}

# The search of maihda_refit_glmer_draw() and maihda_refit_glmer_scale(): the variance
# parameters `theta` and the fixed effects `beta` (in the units of the design, as
# `model@beta`) at which `deviance`, a function of both (lme4::getME(, "devfun")) for the
# design of the glmer fit `model` and another response, is lowest, with the evaluations taken
# (`feval`) and the optimiser's exit code (`conv`, 0 for success). NULL when the fit's blocks
# cannot be re-expressed, when it has no fixed effect, or when the deviance has no value at
# its estimates.
#
# bobyqa (lme4::nloptwrap()) starts at the fit's estimates with first steps in proportion to
# how well the data determine the parameters: one standard error along each column of the
# factor of the fixed effects' covariance matrix, whatever the units of the covariates and
# however they are correlated, and 0.1 for the factors of the random effects, each block's
# terms centred and scaled (maihda_lmer_block_scales()). A step that would change the linear
# predictor of a row by more than 1 is shortened to that: the coefficient of a level without
# events has a standard error in the thousands.
#
# There are no bounds. A column of such a factor and its negative give the same covariance, and
# maihda_glmer_carry_theta() returns the factor with a non-negative diagonal, so the deviance
# is smooth across a variance of zero and the search does not stop there unless the maximum
# lies there. It stops when a step gains less than 1e-8, or is below 1e-4 of the first one.
# Like any local search it can end in the higher of two valleys, which the deviance of a model
# with a random slope can have: on about 1 in 100 draws of such fits, where lme4::refit() did
# on 1 in 10.
#
# Around a variance of zero the deviance is flat, and the search ends up to about 2e-4 from
# zero, above the 1e-4 that the package reads as zero. A diagonal entry left near zero is
# therefore set to zero where the deviance is not higher.
#
# Where a group stands for thousands of observations (large counts, many trials) and the
# variance is small, the deviance around its lowest point is up to hundreds of times narrower
# than the first steps, and one search ended up to 4 above it. A draw whose strata differ far
# more than those of the fit leaves the fixed effects standard errors up to hundreds of times
# those of the fit, and one search ended up to 1.5 above. When its steps for a variance
# parameter were more than five times those that suit the point where it ended
# (maihda_refit_theta_steps()), when those along the fixed effects were less than a fifth of
# them, or when a variance of zero does better than that point, a second search goes on from
# there in the steps that suit it.
#
# These lengths are on the scale of the link. Where lme4 estimated a dispersion they are in
# units of the level-1 standard deviation there, `unit` (maihda_lme4_theta_unit()): under an
# identity link that scale is in the units of the outcome, and in fixed lengths the search took
# twice the evaluations at a mean of 300,000. `unit` is 1 for every other fit.
maihda_refit_glmer_search <- function(model, deviance) {
  cnms <- lme4::getME(model, "cnms")
  scales <- maihda_lmer_block_scales(maihda_lme4_block_columns(model), cnms)
  beta <- model@beta
  if (is.null(scales) || length(beta) == 0L) {
    return(NULL)
  }
  unit <- if (maihda_glmer_dispersion_fixed(model)) 1 else maihda_lme4_theta_unit(model)
  theta <- maihda_glmer_carry_theta(unname(lme4::getME(model, "theta")), cnms,
                                    lapply(scales, solve))
  design <- lme4::getME(model, "X")
  reach <- function(steps) apply(abs(design %*% steps), 2L, max)
  fixed_steps <- function(RX) {
    steps <- maihda_lme4_factor_scale(model) * backsolve(RX, diag(length(beta)))
    sweep(steps, 2L, pmax(reach(steps) / unit, 1), "/")
  }
  errors <- fixed_steps(lme4::getME(model, "RX"))
  k <- seq_along(theta)
  # Points are the re-expressed theta followed by beta; z counts steps from the point `from`.
  carried <- function(p) maihda_glmer_carry_theta(p[k], cnms, scales)
  value <- function(p) deviance(c(carried(p), p[-k]))
  point <- function(z) c(from[k] + step * z[k], from[-k] + drop(errors %*% z[-k]))
  end <- c(theta, beta)
  at_start <- value(end)
  if (!maihda_glmer_deviance_defined(at_start)) {
    return(NULL)
  }
  # A point where the deviance has no value counts as far above the others, so the search turns
  # back from it. One that still meets such points in its last ten evaluations has stopped
  # beside them and not at a minimum, which the exit code says.
  feval <- without <- 0L
  objective <- function(z) {
    feval <<- feval + 1L
    v <- tryCatch(value(point(z)), error = maihda_no_refit)
    if (maihda_glmer_deviance_defined(v)) {
      return(v)
    }
    without <<- feval
    at_start + 1e4
  }
  step <- rep(0.1 * unit, length(k))
  free <- rep(Inf, length(end))
  for (pass in 1:2) {
    from <- end
    found <- lme4::nloptwrap(0 * seq_along(free), objective, lower = -free, upper = free,
                             control = list(algorithm = "NLOPT_LN_BOBYQA", xtol_abs = 1e-4,
                                            ftol_abs = 1e-8, maxeval = 1e4))
    end <- point(found$par)
    lowest <- found$fval
    again <- FALSE
    for (j in k[lme4::getME(model, "lower") == 0]) {
      near <- abs(end[j]) < 0.01 * unit
      at_zero <- replace(end, j, 0)
      v <- tryCatch(value(at_zero), error = maihda_no_refit)
      if (isTRUE(v < lowest + if (near) 1e-6 else 0)) {
        end <- at_zero
        lowest <- min(lowest, v)
        again <- again || !near
      }
    }
    # lme4's deviance function holds the rows' weights at the point it was last given, and the
    # factor of the fixed effects' precision there.
    tryCatch(value(end), error = maihda_no_refit)
    predictor <- environment(deviance)$pp
    suited <- maihda_refit_theta_steps(model, end[k], predictor$Xwts, unit)
    suited_errors <- fixed_steps(predictor$RX())
    if (!again && !isTRUE(any(step > 5 * suited)) &&
        !isTRUE(any(reach(suited_errors) > 5 * reach(errors)))) {
      break
    }
    step <- suited
    errors <- suited_errors
  }
  stuck <- without > 0L && feval - without < 10L
  list(theta = carried(end), beta = end[-k], feval = feval,
       conv = if (stuck) -1L else found$conv)
}

# First steps for the variance parameters in maihda_refit_glmer_search() at a point with the
# re-expressed parameters `theta`, where `weights` are the square roots of the rows' weights on
# the scale of the linear predictor (lme4's Xwts). The deviance changes over a distance of
# about the parameter itself and, around zero, of 1 / sqrt(w), with w the total weight of a
# group: the larger of the two, for a block's largest parameter, and at most 0.1 `unit`s.
maihda_refit_theta_steps <- function(model, theta, weights, unit = 1) {
  terms <- lengths(lme4::getME(model, "cnms"))
  block <- rep(seq_along(terms), terms * (terms + 1) / 2)
  groups <- diff(lme4::getME(model, "Gp")) / terms
  width <- sqrt(groups / sum(weights^2))
  largest <- vapply(split(abs(theta), block), max, numeric(1))
  unname(pmin(0.1 * unit, pmax(largest, width))[block])
}

# A variance parameter of an lme4 fit whose standard deviation is below this share of the
# residual one starts a bootstrap refit at zero (maihda_refit_start()): a variance under
# 1/10,000 of the residual variance. Beside larger variance parameters, one at 1.1e-4 to
# 1.7e-3 left 9 to 37 of 100 refits of crossed-dimensions fits more than 1e-3 REML units
# above fresh fits of the same draws; from zero, 0 to 2 of them (at most 0.0124).
.maihda_refit_near_zero <- 0.01

# The optimisers whose first step for a parameter just above its bound is a fraction of its
# distance from the bound: NLopt's BOBYQA (lmer's default, nloptwrap: three quarters of the
# distance) and minqa's bobyqa (glmer with nAGQ = 0, or a control naming it: a fifth of the
# largest parameter).
.maihda_refit_bound_steppers <- c("nloptwrap", "bobyqa")

# `model` as lme4::refit() should start it: the fit's own estimates, except that a variance
# parameter whose standard deviation is below .maihda_refit_near_zero of the residual one
# starts at zero when the fit records one of .maihda_refit_bound_steppers. refit() starts
# that optimiser at the fit's parameters, and its first step for one just above the bound of
# zero is a fraction of that distance, on a REML or deviance criterion that is flat at the
# bound, so the refit stops within a few evaluations at the fit's value: over 200 draws of a
# fit at 8.3e-9 the stratum variance's 95% range was 6e-17 to 2e-16, where fresh fits of the
# same draws gave 0 to 0.036, and beside larger variance parameters one at 1e-4 to 1e-3
# stays where it is in a third of the draws (NLopt scales each parameter's steps by its
# first one). On the bound NLopt's first step is 1. The other parameters start at the fit, as
# fit_maihda()'s restarts left them. Other optimisers are left as they are: glmer's
# Nelder-Mead refit takes first steps of 0.02 and is not held at the bound, and nlminb,
# started on the bound where the criterion's slope is zero, stays there (on 100 draws of a
# fit at 1.6e-5 it left 14 more than 1e-3 above fresh fits, none from the fit).
#
# lmer's theta is a standard deviation over sigma, the residual standard deviation of a row
# of weight 1; with precision weights the residual variance the package reports is sigma^2
# times the mean of 1 / w (maihda_gaussian_residual_variance_lme4()), and theta is measured
# against that. glmer's theta is a standard deviation on the latent scale.
#
# The change is made in a copy of the fit's predictor, which lme4::refit() copies to start
# from; the fit is not touched, and a fit without such a parameter is returned as it is, as
# is a fit with a block whose optimiser parameters are not theta (cs(), ar1()).
maihda_refit_start <- function(model) {
  optimizer <- tryCatch(model@optinfo$optimizer, error = function(e) NULL)
  if (!is.character(optimizer) || length(optimizer) != 1L ||
      !optimizer %in% .maihda_refit_bound_steppers) {
    return(model)
  }
  theta <- tryCatch(lme4::getME(model, "theta"), error = function(e) NULL)
  lower <- tryCatch(lme4::getME(model, "lower"), error = function(e) NULL)
  if (!is.numeric(theta) || !is.numeric(lower) || length(theta) != length(lower) ||
      !isTRUE(all.equal(unname(maihda_lme4_parameters(model)), unname(theta),
                        tolerance = 1e-6))) {
    return(model)
  }
  sd_share <- theta
  if (lme4::isLMM(model)) {
    vc <- lme4::VarCorr(model)
    resid_scale <- sqrt(maihda_gaussian_residual_variance_lme4(model, vc)) / attr(vc, "sc")
    if (is.finite(resid_scale) && resid_scale > 0) sd_share <- theta / resid_scale
  }
  near <- lower == 0 & theta > 0 & sd_share < .maihda_refit_near_zero
  if (!any(near)) {
    return(model)
  }
  theta[near] <- 0
  pp <- model@pp$copy()
  pp$setTheta(unname(theta))
  model@pp <- pp
  model
}

# Prior (precision/frequency) weights of a RAW fitted model object (glmerMod /
# brmsfit) as a plain numeric vector, or NULL when the fit is unweighted or the
# weights are unavailable. lme4 exposes them through stats::weights(type = "prior")
# (all 1 for an unweighted fit, so the count-VPC average reduces exactly to the
# unweighted mean); anything else falls through the tryCatch to NULL. Distinct from
# maihda_prior_weights(), which takes the maihda_model WRAPPER and aligns row weights
# (sampling/aggregated-binomial aware) for the plot/summary aggregations.
#
# brms exposes NO weights.brmsfit accessor, so stats::weights() would return NULL and
# a sampling-weighted brms fit would be read as unweighted -- biasing the population
# count-family (Poisson/NB) VPC, whose level-1 variance averages a per-row term that
# MUST be weighted (see maihda_residual_variance_draws_brms()). A sampling-weighted
# MAIHDA brms fit instead carries the (mean-1 normalized) likelihood weights in the
# reserved `.maihda_sw` data column, aligned to the same rows stats::fitted() returns,
# so read them straight off brmsfit$data; an unweighted brms fit has no such column
# and correctly degrades to NULL (the unweighted mean).
maihda_fit_prior_weights <- function(model) {
  if (inherits(model, "brmsfit")) {
    d <- tryCatch(model$data, error = function(e) NULL)
    if (is.data.frame(d) && ".maihda_sw" %in% names(d)) {
      w <- suppressWarnings(as.numeric(d[[".maihda_sw"]]))
      if (length(w) > 0) {
        return(w)
      }
    }
    return(NULL)
  }
  w <- tryCatch(maihda_fit_rows_weights(model), error = function(e) NULL)
  if (is.null(w) || length(w) == 0) {
    return(NULL)
  }
  as.numeric(w)
}

# Mean of a per-observation quantity, weighted by prior weights when present. The
# count-family (Poisson/negative-binomial) level-1 VPC averages the per-row marginal
# expected counts lambda_i; with frequency weights w_i that average
# must be sum(w_i v_i) / sum(w_i) so a weighted fit reproduces the plain mean over the
# equivalent duplicated-row data. Reduces to mean(v, na.rm = TRUE) when weights are
# absent, length-mismatched, or all 1.
maihda_weighted_obs_mean <- function(v, w = NULL) {
  v <- as.numeric(v)
  if (is.null(w) || length(w) != length(v)) {
    return(mean(v, na.rm = TRUE))
  }
  w <- as.numeric(w)
  ok <- is.finite(v) & is.finite(w) & w > 0
  if (!any(ok) || isTRUE(all(abs(w[ok] - 1) < sqrt(.Machine$double.eps)))) {
    return(mean(v, na.rm = TRUE))
  }
  sum(w[ok] * v[ok]) / sum(w[ok])
}

# The three latent-scale level-1 (observation) variance approximations of
# Nakagawa, Johnson & Schielzeth (2017, J R Soc Interface 14:20170213, table 1)
# for a log-link count model, selected by `approximation`.
maihda_count_approximation_choices <- c("lognormal", "delta", "trigamma")

# Validate an `approximation` value once, with a message that names the choices.
# NULL and the full choice vector both mean "the default", so the argument can be
# declared as approximation = maihda_count_approximation_choices and still work
# when a caller forwards it verbatim.
maihda_check_count_approximation <- function(approximation) {
  if (is.null(approximation)) {
    return(maihda_count_approximation_choices[1])
  }
  if (identical(as.character(approximation), maihda_count_approximation_choices)) {
    return(maihda_count_approximation_choices[1])
  }
  if (!is.character(approximation) || length(approximation) != 1 ||
      is.na(approximation) ||
      !approximation %in% maihda_count_approximation_choices) {
    stop("'count_approximation' must be one of ",
         paste0("\"", maihda_count_approximation_choices, "\"", collapse = ", "),
         ".", call. = FALSE)
  }
  approximation
}

# Apply the chosen approximation to `cv2`, the CONDITIONAL squared coefficient of
# variation of the response, Var(y | u) / mu^2 -- 1/lambda for the Poisson and
# 1/lambda + 1/theta for the negative binomial. Writing all three in terms of
# cv2 keeps the Poisson and negative-binomial rows of Nakagawa et al.'s table 1
# in one expression, and reproduces the TRANSFORM of
# insight::get_variance(approximation = ) exactly: its trigamma branch likewise
# evaluates the digamma derivative at the RECIPROCAL of cv2 (trigamma(lambda) for
# the Poisson, since cv2 = 1/lambda; trigamma((1/lambda + 1/theta)^-1) for the
# negative binomial), which is why the negative-binomial form reduces onto the
# Poisson one as theta -> Inf. Only the transform matches: the LAMBDA it is fed
# differs on an adjusted model (this package averages the row-wise marginal
# counts; insight plugs in an intercept-only null model), so the two agree
# exactly on a null fit and diverge with covariate strength -- see
# ?fit_maihda's count_approximation and the null-model equivalence pinned in
# test-audit-2026-08-30b.R.
#
# The three diverge sharply at low counts -- at lambda = 0.5 the lognormal value
# is 1.099 against the trigamma's 4.935 -- and agree to within a few per cent
# only above lambda ~ 2, which is why maihda_count_vpc_note() reports the method
# and warns below that threshold, as Nakagawa et al. ask.
maihda_count_level1_transform <- function(cv2, approximation = "lognormal") {
  approximation <- maihda_check_count_approximation(approximation)
  switch(approximation,
         lognormal = log1p(cv2),
         delta     = cv2,
         trigamma  = trigamma(1 / cv2))
}

# Latent-scale level-1 (observation) variance of a log-link count model. The
# default is the lognormal approximation ln(1 + 1/lambda [+ 1/theta]) of Stryhn
# et al. (2006) and Nakagawa, Johnson & Schielzeth (2017); `approximation` selects
# their delta or trigamma alternative instead (see
# maihda_count_level1_transform).
#
# lambda is the SINGLE global mean count that derivation is defined at -- the mean
# of the observation-level marginal expected counts -- so the per-row means `mu`
# are reduced to that mean BEFORE the transform, not after. Through v0.2.1 this
# package averaged the transform instead (mean_i log1p(1 / mu_i)). log1p(1 / x) is
# convex, so by Jensen's inequality that returned a systematically LARGER level-1
# variance, and hence a SMALLER VPC, whenever the fitted means varied. The two
# forms agree exactly when every mu_i is equal -- which is why a null model
# without an offset, the MAIHDA headline, is unchanged -- and diverged on
# adjusted models, offset models, and the longitudinal VPC(t).
#
# Reducing in one place keeps every count call site (lme4 / brms, Poisson /
# negative binomial, posterior-mean / per-draw, cross-sectional / longitudinal)
# on the same definition. `theta` is the negative-binomial dispersion (NULL or
# Inf for Poisson, whose 1 / theta term vanishes); `w` optional prior weights,
# which now weight the mean COUNT rather than the mean of the transformed terms.
maihda_count_level1_variance <- function(mu, theta = NULL, w = NULL,
                                         approximation = "lognormal") {
  lambda <- maihda_weighted_obs_mean(mu, w)
  extra <- if (is.null(theta)) 0 else 1 / theta
  maihda_count_level1_transform(1 / lambda + extra, approximation)
}

# The count level-1 approximation a fitted model was built with. Reading it
# through one accessor keeps every consumer -- summary(), the PCV, the bootstrap
# refits, the longitudinal VPC(t) -- on the SAME choice, and defaults a model
# fitted before the argument existed (or a bare lme4 fit handed in by a test) to
# the package default rather than erroring.
maihda_count_approximation <- function(object) {
  if (is.list(object) && !is.null(object$count_approximation)) {
    return(maihda_check_count_approximation(object$count_approximation))
  }
  maihda_count_approximation_choices[1]
}

# Reporting companion to the count level-1 variance. Nakagawa, Johnson &
# Schielzeth (2017) find the lognormal, delta and trigamma approximations "give
# similar results when lambda is greater than 2", but that "when lambda is small,
# the difference can be substantial so the choice of the method needs to be
# reported for reproducibility" -- so a count VPC carries the method name and the
# lambda it was evaluated at, and warns below the threshold.
#
# The threshold is applied to the value the approximations are actually indexed
# by, 1 / cv2 = (1/lambda + 1/theta)^-1 -- the argument of the trigamma form.
# For a Poisson that is lambda itself, but for the negative binomial
# OVERDISPERSION lowers it independently of the count level: at theta = 0.5 the
# lognormal and trigamma values still differ five-fold at lambda = 12, which a
# bare lambda > 2 test would wave through.
#
# Returns NULL for every family whose level-1 variance is a distribution constant
# (Gaussian, binomial-type), so callers can attach it unconditionally.
maihda_count_vpc_note <- function(object, draws = NULL, warn = TRUE) {
  model <- object$model
  fam <- tryCatch(maihda_family(model), error = function(e) NULL)
  if (is.null(fam) || !identical(fam$link, "log") ||
      !fam$family %in% c("poisson", "negbinomial")) {
    return(NULL)
  }
  approximation <- maihda_count_approximation(object)
  parts <- tryCatch({
    if (identical(object$engine, "brms")) {
      if (is.null(draws)) {
        draws <- maihda_posterior_draws_brms(model)
      }
      mu <- maihda_count_marginal_mu_brms(model, draws)
      theta <- if (identical(fam$family, "negbinomial") &&
                   "shape" %in% names(draws)) {
        mean(as.numeric(draws[["shape"]]), na.rm = TRUE)
      } else {
        Inf
      }
    } else {
      mu <- maihda_count_marginal_mu_lme4(model)
      theta <- if (identical(fam$family, "negbinomial")) {
        maihda_negbin_theta_lme4(model)
      } else {
        Inf
      }
    }
    list(lambda = maihda_weighted_obs_mean(mu, maihda_fit_prior_weights(model)),
         theta = theta)
  }, error = function(e) NULL)
  if (is.null(parts) || !is.finite(parts$lambda) || parts$lambda <= 0) {
    return(NULL)
  }

  cv2 <- 1 / parts$lambda + if (is.finite(parts$theta)) 1 / parts$theta else 0
  lambda_eff <- 1 / cv2
  alternatives <- vapply(maihda_count_approximation_choices,
                         function(a) maihda_count_level1_transform(cv2, a),
                         numeric(1))
  low_count <- is.finite(lambda_eff) && lambda_eff <= 2

  if (isTRUE(warn) && low_count) {
    warning("The count VPC/ICC level-1 variance uses the \"", approximation,
            "\" approximation, evaluated at a marginal expected count of ",
            format(parts$lambda, digits = 3),
            if (is.finite(parts$theta)) {
              paste0(" (effective ", format(lambda_eff, digits = 3),
                     " after the negative-binomial overdispersion)")
            } else {
              ""
            },
            ". Nakagawa, Johnson & Schielzeth (2017) report that the lognormal, ",
            "delta and trigamma approximations agree only above 2; here they give ",
            paste0(names(alternatives), " = ",
                   format(alternatives, digits = 3), collapse = ", "),
            ", so the VPC depends materially on the choice. Refit with ",
            "fit_maihda(count_approximation = ) to compare, and report which ",
            "one you used.", call. = FALSE)
  }

  # level1_variance and alternatives are PLUG-IN values at the single lambda
  # above. On lme4 that is exactly the number the VPC used; on brms the summary
  # works draw by draw and reports E[sigma^2_e], which differs from
  # sigma^2_e(E[lambda]) by Jensen (~0.5% on a real fit), so read the components
  # table for the value actually used and these for the comparison BETWEEN
  # approximations at a common lambda.
  structure(
    list(approximation = approximation,
         lambda = parts$lambda,
         theta = parts$theta,
         lambda_effective = lambda_eff,
         level1_variance = unname(alternatives[[approximation]]),
         alternatives = alternatives,
         low_count = low_count),
    class = "maihda_count_vpc_note")
}

# One-line report of which count level-1 approximation the VPC used and the
# marginal count it was evaluated at, plus -- below the lambda = 2 threshold where
# Nakagawa et al. (2017) say the three methods stop agreeing -- the two values the
# other approximations would have given. Printed under the VPC estimate by
# print.maihda_summary(); a no-op for every non-count family (note is NULL).
maihda_print_count_vpc_note <- function(note, pal = maihda_palette()) {
  if (is.null(note)) {
    return(invisible(NULL))
  }
  cat(pal$muted(sprintf(
    "  Level-1 variance: %s approximation at a marginal count of %s%s.\n",
    note$approximation, format(note$lambda, digits = 3),
    if (is.finite(note$theta)) {
      sprintf(" (theta %s, effective %s)", format(note$theta, digits = 3),
              format(note$lambda_effective, digits = 3))
    } else {
      ""
    })))
  if (isTRUE(note$low_count)) {
    cat(pal$warn(sprintf(
      "  Below 2 the approximations diverge at that count: %s. Refit with\n  fit_maihda(count_approximation = ) to compare, and report which you used.\n",
      paste0(names(note$alternatives), " ",
             format(note$alternatives, digits = 3), collapse = " / "))))
  }
  cat("\n")
  invisible(NULL)
}

# Theta (the negative-binomial size/dispersion parameter) of an lme4 NB fit.
# glmer.nb() stores its ML estimate retrievably via getME(); a fixed-theta
# glmer(family = MASS::negative.binomial(theta)) fit has no such slot, so fall
# back to parsing theta out of the family label "Negative Binomial(<theta>)"
# (read RAW via stats::family() -- maihda_family() would normalize the label
# away). Var(Y|u) = mu + mu^2/theta, so larger theta means less overdispersion.
maihda_negbin_theta_lme4 <- function(model) {
  th <- tryCatch(lme4::getME(model, "glmer.nb.theta"), error = function(e) NULL)
  if (is.numeric(th) && length(th) == 1 && is.finite(th) && th > 0) {
    return(th)
  }
  raw <- tryCatch(stats::family(model)$family, error = function(e) NULL)
  if (is.character(raw) && length(raw) == 1) {
    th <- suppressWarnings(
      as.numeric(sub("^Negative Binomial\\(([^)]+)\\)$", "\\1", raw)))
    if (is.finite(th) && th > 0) {
      return(th)
    }
  }
  stop("Could not recover the negative-binomial theta from the lme4 fit.",
       call. = FALSE)
}

# ---- marginal (population-averaged) count mean for the latent-scale VPC -----
# The count-family level-1 variances below -- by default Stryhn et al. (2006)
# log1p(1/lambda) for Poisson and Nakagawa, Johnson & Schielzeth (2017)
# log1p(1/lambda + 1/theta) for the negative binomial, or their delta / trigamma
# alternatives under approximation = (maihda_count_level1_transform) -- are all
# defined at the MARGINAL expectation of the response, lambda_i = E[y_i] =
# exp(x_i'beta + v_i/2), with v_i the row's total latent random-effect variance
# (the log-normal mean correction), NOT at the conditional fitted mean
# exp(x_i'beta + u_hat) that stats::fitted() returns: the BLUPs would make the
# level-1 variance depend on the realized (and shrunken) random effects, which
# none of the cited references do. For the canonical null model every row's
# lambda is exactly Nakagawa's plug-in exp(beta0 + sigma^2/2); with covariates
# the per-row lambda_i extends it Austin-et-al.-style across the sample, and the
# callers average the per-row terms (prior-weighted where applicable).

# Per-observation latent-scale random-effect variance: sum over every
# random-effect term of z_i' Sigma_g z_i, where z_i is the row's RE design
# vector for that term and Sigma_g the term's covariance block. For the
# canonical intercept-only MAIHDA structures this is the constant sum of the
# intercept variances; for a longitudinal growth model it varies with the row's
# time value (z_i = (1, t_i, ...)). `bars` are reformulas::findbars() terms and
# `blocks` a parallel list of covariance blocks whose dimnames carry the design
# column names ("(Intercept)", the time term, ...). Pure (no fit object), so it
# serves lme4 and brms alike and is unit-testable Stan-free.
maihda_latent_re_variance_rows <- function(bars, blocks, data) {
  v <- numeric(nrow(data))
  for (k in seq_along(bars)) {
    Sg <- as.matrix(blocks[[k]])
    lhs_txt <- paste(deparse(bars[[k]][[2]]), collapse = " ")
    X <- stats::model.matrix(stats::as.formula(paste("~", lhs_txt)), data = data)
    if (nrow(X) != nrow(data)) {
      stop("Could not build the random-effect design rows for the marginal ",
           "count mean (rows were dropped).", call. = FALSE)
    }
    want <- rownames(Sg)
    idx <- match(want, colnames(X))
    if (anyNA(idx)) {
      stop("Could not align the random-effect design column(s) ",
           paste(want[is.na(idx)], collapse = ", "),
           " for the marginal count mean.", call. = FALSE)
    }
    Xk <- X[, idx, drop = FALSE]
    v <- v + unname(rowSums((Xk %*% Sg) * Xk))
  }
  v
}

# The grouping-factor name of a random-effect bar term, as VarCorr()/brms name
# it (no backticks around a non-syntactic column).
maihda_bar_group_name <- function(bar) {
  g <- bar[[3]]
  if (is.name(g)) as.character(g) else paste(deparse(g), collapse = " ")
}

# Marginal count mean lambda_i = exp(x_i'beta + v_i/2) of an lme4 count fit
# (see the section header). eta is the fixed-part linear predictor (offset
# included); v_i comes from the VarCorr blocks over the fitted model frame, so
# growth-model random slopes contribute their time-varying share.
maihda_count_marginal_mu_lme4 <- function(model) {
  eta <- as.numeric(maihda_fit_rows_predict(model, re.form = NA, type = "link"))
  bars <- reformulas::findbars(stats::formula(model))
  if (is.null(bars) || length(bars) == 0) {
    stop("Could not read the random-effect terms off the lme4 formula for the ",
         "marginal count mean.", call. = FALSE)
  }
  vc <- lme4::VarCorr(model)
  blocks <- lapply(bars, function(b) {
    blk <- vc[[maihda_bar_group_name(b)]]
    if (is.null(blk)) {
      stop("No '", maihda_bar_group_name(b), "' variance block found for the ",
           "marginal count mean.", call. = FALSE)
    }
    blk
  })
  v <- maihda_latent_re_variance_rows(bars, blocks, maihda_model_frame(model))
  pmax(exp(eta + v / 2), .Machine$double.eps)
}

# Posterior-mean covariance block of a brms random-effect term, keyed by the
# DESIGN column names ("(Intercept)", the slope column, ...) so it aligns with
# maihda_latent_re_variance_rows(). Diagonals are E[sd^2]; off-diagonals
# E[cor * sd_i * sd_j] (brms orders cor_<g>__<a>__<b> by parameter order, so
# both orders are tried). Pure function of the draws, unit-testable Stan-free.
maihda_brms_re_block_mean <- function(draws, group, design_names) {
  to_par <- function(nm) if (identical(nm, "(Intercept)")) "Intercept" else nm
  k <- length(design_names)
  sds <- lapply(design_names, function(nm) {
    col <- paste0("sd_", group, "__", to_par(nm))
    if (!col %in% names(draws)) {
      stop("No 'sd_", group, "__", to_par(nm), "' draws found in the brms ",
           "posterior for the marginal count mean.", call. = FALSE)
    }
    as.numeric(draws[[col]])
  })
  S <- matrix(0, k, k, dimnames = list(design_names, design_names))
  for (i in seq_len(k)) {
    S[i, i] <- mean(sds[[i]]^2)
    for (j in seq_len(i - 1L)) {
      c1 <- paste0("cor_", group, "__", to_par(design_names[j]), "__",
                   to_par(design_names[i]))
      c2 <- paste0("cor_", group, "__", to_par(design_names[i]), "__",
                   to_par(design_names[j]))
      rho <- if (c1 %in% names(draws)) {
        as.numeric(draws[[c1]])
      } else if (c2 %in% names(draws)) {
        as.numeric(draws[[c2]])
      } else {
        0
      }
      S[i, j] <- S[j, i] <- mean(rho * sds[[i]] * sds[[j]])
    }
  }
  S
}

# Posterior-mean linear predictor of a brms fit, one value per prediction row.
# brms's posterior_linpred() returns the ndraws x nobs DRAWS matrix and has no
# summary argument: a `summary = TRUE` passed by the caller is silently
# swallowed by prepare_predictions() (brms hard-codes summary = FALSE in its
# internal posterior_epred() call), so the historical
# posterior_linpred(..., summary = TRUE)[, "Estimate"] idiom fails on the
# unnamed draws matrix ("no 'dimnames' attribute"). Collapse the draws to their
# posterior mean here -- the same estimand that idiom intended -- in one shared
# place. `...` is forwarded to posterior_linpred (newdata, re_formula,
# allow_new_levels, ...). If a brms version ever returns a summary matrix
# again, its "Estimate" column is that same posterior mean, so it is accepted.
maihda_brms_linpred_mean <- function(model, ...) {
  draws <- brms::posterior_linpred(model, ...)
  # A categorical() likelihood returns a 3-D ndraws x nobs x ncat array (one
  # linear predictor per response category), for which a single posterior-mean
  # linear predictor per row is undefined -- and colMeans() below would silently
  # flatten it to a wrong-length nobs * ncat vector. No family the MAIHDA
  # summaries support produces more than 2 dims; reject rather than return
  # garbage.
  if (length(dim(draws)) > 2L) {
    stop("brms::posterior_linpred() returned a ", length(dim(draws)),
         "-dimensional draws array (one linear predictor per response ",
         "category, as for a categorical() likelihood), so a single ",
         "posterior-mean linear predictor per row is not defined for this ",
         "model's family.", call. = FALSE)
  }
  if (!is.null(colnames(draws)) && "Estimate" %in% colnames(draws)) {
    return(as.numeric(draws[, "Estimate"]))
  }
  if (is.null(dim(draws))) {
    # Defensive: a dimensionless return can only be the draws of a single
    # prediction row (brms never returns one draw), so its mean is that row's
    # posterior-mean linear predictor.
    return(mean(as.numeric(draws)))
  }
  as.numeric(colMeans(draws))
}

# Draws (ndraws x rows) of a brms fit's linear predictor, for the joint bars of the
# stratum predictions; NULL when brms returns no such matrix (a summary, a single
# draw, or a categorical model's three-dimensional array), where the caller reads the
# posterior mean with maihda_brms_linpred_mean() instead.
maihda_brms_linpred_draws <- function(model, newdata, re_formula) {
  draws <- brms::posterior_linpred(model, newdata = newdata, re_formula = re_formula)
  if (!is.matrix(draws) || !is.numeric(draws) || nrow(draws) < 2L ||
      ncol(draws) != nrow(newdata) || "Estimate" %in% colnames(draws)) {
    return(NULL)
  }
  draws
}

# brms counterpart of maihda_count_marginal_mu_lme4(): lambda_i =
# exp(eta_i + v_i/2) with eta the posterior-mean fixed-part linear predictor
# and v_i built from the posterior-mean covariance blocks -- point-estimate
# plug-ins, consistent with the "mu held at its posterior mean" treatment the
# per-draw residual-variance path documents.
maihda_count_marginal_mu_brms <- function(model,
                                          draws = maihda_posterior_draws_brms(model)) {
  eta <- maihda_brms_linpred_mean(model, re_formula = NA)
  f <- model$formula
  if (inherits(f, "brmsformula") && inherits(f$formula, "formula")) {
    f <- f$formula
  }
  bars <- tryCatch(reformulas::findbars(f), error = function(e) NULL)
  if (is.null(bars) || length(bars) == 0) {
    stop("Could not read the random-effect terms off the brms formula for the ",
         "marginal count mean.", call. = FALSE)
  }
  data <- model$data
  blocks <- lapply(bars, function(b) {
    lhs_txt <- paste(deparse(b[[2]]), collapse = " ")
    design_names <- colnames(
      stats::model.matrix(stats::as.formula(paste("~", lhs_txt)), data = data))
    maihda_brms_re_block_mean(draws, maihda_bar_group_name(b), design_names)
  })
  v <- maihda_latent_re_variance_rows(bars, blocks, data)
  pmax(exp(eta + v / 2), .Machine$double.eps)
}

# ---- the families and links with a VPC ---------------------------------------

# The binary and ordinal families, whose level-1 variance is that of the latent residual the
# link implies (maihda_latent_level1_variance()).
.maihda_latent_families <- c("binomial", "bernoulli", "quasibinomial", "cumulative", "sratio",
                             "cratio", "acat")

# The links under which a model of `family` has a level-1 variance on the scale of its
# stratum variance, and so a VPC; character(0) for a family without one. `family` is a
# canonical name (maihda_normalize_family_name()). The level-1 variance functions below, the
# refusal of maihda() and compare_maihda_groups() before they fit (maihda_check_vpc_family())
# and the note of fit_maihda() (maihda_note_no_vpc()) all read this function, so a family is
# refused exactly where its VPC cannot be computed.
maihda_vpc_links <- function(family) {
  if (identical(family, "cumulative")) {
    return(.maihda_ordinal_links)
  }
  if (family %in% .maihda_latent_families) {
    return(c("logit", "probit", "cloglog"))
  }
  switch(family, gaussian = "identity", poisson = , negbinomial = "log", character(0))
}

# TRUE when a model of `fam`, a family object or a list with $family and $link, has a VPC.
maihda_family_has_vpc <- function(fam) {
  name <- maihda_normalize_family_name(fam$family)
  is.character(name) && length(name) == 1L &&
    isTRUE(fam$link %in% maihda_vpc_links(name))
}

# Why summary() has no VPC for a model of `fam`, and for which families and links it has one:
# with engine = "brms" also those that brms alone fits.
maihda_no_vpc_reason <- function(fam, engine = NULL) {
  name <- maihda_normalize_family_name(fam$family)
  # The residual variance of a Gaussian model is on the response scale and its stratum
  # variance on the link scale, which are the same scale under the identity link only.
  if (identical(name, "gaussian")) {
    return(paste0(
      "VPC/ICC is not available for a Gaussian model with a non-identity link ",
      "(here '", fam$link, "'): the residual variance is on the response scale while ",
      "the between-stratum variance is on the link scale, so their ratio is not a ",
      "valid variance partition. Use the identity link, or transform the ",
      "outcome and use gaussian(link = \"identity\")."))
  }
  is_brms <- identical(engine, "brms")
  families <- c("gaussian", "binomial", if (is_brms) "bernoulli", "poisson",
                "negbinomial", "cumulative", if (is_brms) c("sratio", "cratio", "acat"))
  pairs <- vapply(families, function(f) {
    paste0(f, "(", paste(maihda_vpc_links(f), collapse = ", "), ")")
  }, character(1))
  last <- length(pairs)
  paste0("VPC residual variance is not implemented for ", if (is_brms) "brms ",
         "family '", name, "' with link '", fam$link, "'. The VPC is available for ",
         paste(pairs[-last], collapse = ", "), " and ", pairs[last], ".")
}

# Stop where the level-1 variance of a fitted model without a VPC is asked for.
maihda_stop_no_vpc <- function(fam, engine = NULL) {
  if (!maihda_family_has_vpc(fam)) {
    stop(maihda_no_vpc_reason(fam, engine), call. = FALSE)
  }
  invisible(TRUE)
}

# maihda() and compare_maihda_groups() report the VPC of every model they fit, so `fn` stops
# on a family without one before it fits any. The links fit_maihda() refuses itself come
# first, in its words.
maihda_check_vpc_family <- function(family, engine, fn) {
  maihda_check_family_link(family)
  if (!maihda_family_has_vpc(family)) {
    stop(fn, ": ", maihda_no_vpc_reason(family, engine), " No model was fitted. ",
         "fit_maihda() fits a model without a VPC, if ", engine, " can.", call. = FALSE)
  }
  invisible(TRUE)
}

# fit_maihda() fits a model without a VPC and says so before the fit, which can take long: a
# message, because a warning would be shown after it. The class lets the functions that need
# no VPC leave the note out (maihda_without_vpc_note()).
maihda_note_no_vpc <- function(family, engine) {
  if (!maihda_family_has_vpc(family)) {
    text <- paste0("fit_maihda(): summary() will stop on this model. ",
                   maihda_no_vpc_reason(family, engine), "\n")
    message(structure(class = c("maihda_no_vpc_note", "message", "condition"),
                      list(message = text, call = NULL)))
  }
  invisible(NULL)
}

# Evaluate `expr`, a fit_maihda() call whose VPC is not read, without that note.
maihda_without_vpc_note <- function(expr) {
  withCallingHandlers(expr, maihda_no_vpc_note = function(m) {
    invokeRestart("muffleMessage")
  })
}

# The latent-scale level-1 variance of a binary or ordinal model: that of the logistic
# (logit), standard normal (probit) or Gumbel (cloglog) distribution its link gives the
# latent residual. pi^2 / 6 for cloglog is the standard value in the multilevel and
# discrete-time survival literature. The between-stratum variance is estimated on the same
# scale, so their ratio is a latent-scale VPC (maihda_vpc_response() maps the same effects
# through the inverse link). NULL for any other family.
maihda_latent_level1_variance <- function(fam) {
  if (!fam$family %in% .maihda_latent_families) {
    return(NULL)
  }
  switch(fam$link, logit = (pi^2) / 3, probit = 1, cloglog = (pi^2) / 6)
}

# The end of the level-1 variance functions, for a model no branch gave one: brms had no
# residual SD to read, or the family is in maihda_vpc_links() without a branch of its own.
maihda_stop_no_level1_variance <- function(fam) {
  stop("The level-1 variance of family '", fam$family, "' with link '", fam$link,
       "' could not be computed.", call. = FALSE)
}

maihda_residual_variance_lme4 <- function(model, vc = lme4::VarCorr(model),
                                          approximation = "lognormal") {
  fam <- maihda_family(model)
  if (is.null(fam)) {
    stop("Unable to determine model family for residual variance calculation.")
  }
  maihda_stop_no_vpc(fam)

  if (fam$family == "gaussian") {
    return(maihda_gaussian_residual_variance_lme4(model, vc))
  }
  latent <- maihda_latent_level1_variance(fam)
  if (!is.null(latent)) {
    return(latent)
  }
  if (fam$family == "poisson") {
    # Stryhn et al. (2006) latent-scale level-1 variance approximation
    # log(1 + 1/lambda) by default, evaluated at the MARGINAL expected count
    # lambda = mean_i exp(x_i'beta + v_i/2) (see maihda_count_marginal_mu_lme4)
    # -- for a null model exactly Nakagawa et al.'s exp(beta0 + sigma^2/2)
    # plug-in -- not at the conditional fitted mean, whose BLUPs would tie the
    # level-1 variance to the realized random effects. The per-row means are
    # averaged BEFORE the transform, which is where the cited lambda lives; see
    # maihda_count_level1_variance(). `approximation` swaps in Nakagawa et al.'s
    # delta (1/lambda, the first-order Taylor expansion, which matches
    # log1p(1/lambda) only when 1/lambda is small and otherwise overstates the
    # residual variance and biases the VPC downward) or trigamma
    # (psi_1(lambda), larger still) form; the choice is the fit's own
    # count_approximation, and summary() reports it.
    mu <- maihda_count_marginal_mu_lme4(model)
    return(maihda_count_level1_variance(mu, w = maihda_fit_prior_weights(model),
                                        approximation = approximation))
  }
  if (fam$family == "negbinomial") {
    # Negative-binomial analogue of the Poisson approximation above: the
    # lognormal latent-scale level-1 variance ln(1 + 1/lambda + 1/theta) of
    # Nakagawa, Johnson & Schielzeth (2017, J R Soc Interface 14:20170213),
    # likewise at the marginal expected count. The extra 1/theta term carries
    # the overdispersion, so it reduces to the Stryhn Poisson form as
    # theta -> Inf.
    mu <- maihda_count_marginal_mu_lme4(model)
    theta <- maihda_negbin_theta_lme4(model)
    return(maihda_count_level1_variance(mu, theta = theta,
                                        w = maihda_fit_prior_weights(model),
                                        approximation = approximation))
  }

  maihda_stop_no_level1_variance(fam)
}

maihda_residual_variance_brms <- function(model,
                                          approximation = "lognormal") {
  fam <- maihda_family(model)
  if (is.null(fam)) {
    stop("Unable to determine brms model family for residual variance calculation.")
  }
  maihda_stop_no_vpc(fam, "brms")

  if (fam$family == "gaussian") {
    sigma_est <- tryCatch(stats::sigma(model), error = function(e) NA_real_)
    if (length(sigma_est) > 0 && is.finite(sigma_est[1])) {
      return(as.numeric(sigma_est[1]^2))
    }
    vc <- brms::VarCorr(model)
    residual_name <- intersect(c("residual__", "sigma"), names(vc))
    if (length(residual_name) > 0) {
      return(as.numeric(vc[[residual_name[1]]]$sd[1, "Estimate"]^2))
    }
  }
  latent <- maihda_latent_level1_variance(fam)
  if (!is.null(latent)) {
    return(latent)
  }
  if (fam$family == "poisson") {
    # Stryhn et al. (2006) latent-scale level-1 variance approximation
    # log(1 + 1/lambda), at the MARGINAL expected count (posterior-mean fixed
    # part + lognormal RE-variance correction; see maihda_count_marginal_mu_brms
    # and the lme4 sibling for the rationale). Likelihood weights weight the mean
    # count (see maihda_count_level1_variance()).
    mu <- maihda_count_marginal_mu_brms(model)
    return(maihda_count_level1_variance(mu, w = maihda_fit_prior_weights(model),
                                        approximation = approximation))
  }
  if (fam$family == "negbinomial") {
    # Nakagawa, Johnson & Schielzeth (2017) lognormal latent-scale level-1
    # variance ln(1 + 1/lambda + 1/theta); brms's 'shape' parameter IS theta.
    # Evaluated at the marginal expected counts (posterior-mean plug-ins) and
    # posterior-mean shape (see maihda_residual_variance_draws_brms for the
    # per-draw treatment).
    draws <- maihda_posterior_draws_brms(model)
    mu <- maihda_count_marginal_mu_brms(model, draws)
    if (!"shape" %in% names(draws)) {
      stop("Could not extract the negative-binomial 'shape' (theta) draws from ",
           "the brms posterior.")
    }
    shape <- mean(as.numeric(draws[["shape"]]), na.rm = TRUE)
    return(maihda_count_level1_variance(mu, theta = shape,
                                        w = maihda_fit_prior_weights(model),
                                        approximation = approximation))
  }

  maihda_stop_no_level1_variance(fam)
}

# ---- brms VPC/ICC from posterior draws -------------------------------------
# The helpers above collapse the posterior to summary SDs and so report E[sd]^2;
# the helpers below instead work draw-by-draw (on sd^2) and yield a credible
# interval for the VPC/ICC. summary.maihda_model() uses the draws-based path.

# Posterior draws of a brms model as a data frame. Column names follow the
# standard Stan/brms convention: group-level SDs are `sd_<group>__<coef>`
# (e.g. `sd_stratum__Intercept`), the Gaussian residual SD is `sigma`, and
# population-level effects are `b_<coef>`. This is equivalent to
# posterior::as_draws_df(model) for our purposes but relies only on the
# brms-exported as.data.frame() method, so it adds no hard dependency.
maihda_posterior_draws_brms <- function(model) {
  if (!requireNamespace("brms", quietly = TRUE)) {
    stop("Package 'brms' is required to work with brms models. Please install it with: install.packages('brms')")
  }

  draws <- tryCatch(as.data.frame(model), error = function(e) NULL)
  if (is.null(draws) || !is.data.frame(draws) || nrow(draws) == 0) {
    stop("Could not extract posterior draws from the brms model.")
  }

  draws
}

# Per-draw random-effect variances from a brms posterior draws data frame.
# Returns a list of equal-length numeric vectors:
#   $stratum - between-stratum variance per draw (sd_<group>__Intercept squared)
#   $total   - summed variance across every group-level SD per draw
#   $other   - total minus stratum (variance of any non-stratum random effects)
# This is a pure function of the draws data frame, so it can be unit tested with
# a hand-built data frame without fitting a Stan model.
maihda_random_variance_draws_brms <- function(draws, group = "stratum") {
  if (!is.data.frame(draws)) {
    stop("'draws' must be a data frame of posterior draws.", call. = FALSE)
  }

  sd_cols <- grep("^sd_", names(draws), value = TRUE)
  if (length(sd_cols) == 0) {
    stop("No random-effect standard-deviation draws (sd_*) found in the brms posterior.")
  }

  # Stratum-group SD columns, matched by an exact "<group>__" prefix rather than
  # a regex so that group names containing metacharacters are treated literally.
  # Intercept-only models contribute exactly one column (sd_<group>__Intercept);
  # more than one means random slopes, which MAIHDA VPC/ICC does not support.
  bodies <- sub("^sd_", "", sd_cols)
  group_cols <- sd_cols[startsWith(bodies, paste0(group, "__"))]
  if (length(group_cols) == 0L) {
    stop("No '", group, "' random-effect SD draws (sd_", group,
         "__*) found in the brms posterior.")
  }
  if (length(group_cols) > 1L) {
    stop("The '", group, "' random effect must include only an intercept for MAIHDA ",
         "variance calculations (found multiple sd_", group,
         "__* draws, suggesting random slopes).")
  }

  var_stratum <- as.numeric(draws[[group_cols]])^2
  var_total <- Reduce(`+`, lapply(sd_cols, function(cn) as.numeric(draws[[cn]])^2))
  var_other <- pmax(0, var_total - var_stratum)

  list(stratum = var_stratum, total = var_total, other = var_other)
}

# Per-draw level-1 (residual) variance for a brms model. Mirrors the latent /
# distributional choices of maihda_residual_variance_brms() but returns a
# per-draw vector:
#   gaussian       -> sigma draws squared (exact)
#   logit latent   -> pi^2 / 3 (constant across draws)
#   probit latent  -> 1        (constant across draws)
#   poisson(log)   -> the model's count approximation (log1p(1 / lambda_d) by
#                     default) at the MARGINAL expected counts
#                     lambda_{d,i} = exp(eta_{d,i} + v_d / 2). For the
#                     intercept-only VPC structures (strata / crossed / contextual)
#                     this is computed PER DRAW from the fixed-part linear-predictor
#                     draws and the draw's total random-intercept variance
#                     (maihda_count_residual_variance_draws_brms_perdraw), so the
#                     interval reflects fixed-effect and RE-variance uncertainty and
#                     their correlation with the level-1 term. A random-slope
#                     (longitudinal) structure, whose row design the fast path does
#                     not carry, falls back to the posterior-mean plug-in marginal
#                     mean held constant across draws (maihda_count_marginal_mu_brms).
#   negbinomial(log) -> the same transform of 1 / mean_i lambda_{d,i} + 1 / shape_d
#                     per draw d: the
#                     'shape' (= theta) draws are always propagated; lambda is
#                     computed per draw for the intercept-only path and held at the
#                     posterior-mean plug-in for the random-slope fallback, exactly
#                     as in the poisson case.
# Takes the model (for the family and, for poisson/negbinomial, the marginal
# means) and the draws data frame (for the sigma/shape draws and the draw count).
# Per-draw count-family latent level-1 (residual) variance from the fixed-part
# linear-predictor DRAWS. For each posterior draw d it forms the marginal expected
# count lambda_{d,i} = exp(eta_{d,i} + v_d / 2) -- eta the fixed-part (re_formula =
# NA) link-scale linear predictor and v_d the draw's total random-INTERCEPT variance
# -- then applies the model's approximation to 1 / lambda_d [+ extra_d] at that
# draw's (optionally
# prior-weighted) mean count lambda_d = mean_i lambda_{d,i}, the lambda the cited
# estimator is defined at (maihda_count_level1_variance() carries the full
# rationale). `extra_d` carries the negative-binomial
# 1 / shape term (NULL for Poisson). lambda is clamped away from 0 exactly as the
# posterior-mean helpers do (pmax(., .Machine$double.eps)). Propagating lambda per
# draw -- rather than holding it at a posterior-mean plug-in -- lets the count VPC
# credible interval reflect fixed-effect and RE-variance uncertainty and their
# correlation with the level-1 term. Pure (eta_link is a plain ndraws x nobs
# matrix), so it is unit-testable without a Stan fit.
maihda_count_resid_var_from_linpred <- function(eta_link, var_total, w = NULL,
                                                extra = NULL,
                                                approximation = "lognormal") {
  eta_link <- as.matrix(eta_link)
  nd <- nrow(eta_link)
  if (length(var_total) != nd) {
    stop("var_total must have one value per posterior draw (row of eta_link).",
         call. = FALSE)
  }
  # Marginal mean per draw/row, clamped away from 0.
  mu <- exp(sweep(eta_link, 1L, var_total / 2, "+"))
  mu[mu < .Machine$double.eps] <- .Machine$double.eps
  # Reduce the row means to the draw's single mean count BEFORE the transform --
  # the lambda the cited estimator is defined at (maihda_count_level1_variance()).
  lambda <- if (is.null(w)) {
    rowMeans(mu, na.rm = TRUE)
  } else {
    vapply(seq_len(nd), function(d) maihda_weighted_obs_mean(mu[d, ], w),
           numeric(1))
  }
  inv_lambda <- 1 / lambda
  if (!is.null(extra)) {
    if (length(extra) != nd) {
      stop("extra must have one value per posterior draw.", call. = FALSE)
    }
    inv_lambda <- inv_lambda + extra
  }
  # One value per draw, under the model's chosen approximation.
  maihda_count_level1_transform(inv_lambda, approximation)
}

# brms gatherer for maihda_count_resid_var_from_linpred(): returns the per-draw
# count residual variance when the random effects are INTERCEPT-ONLY (the strata /
# crossed-dimensions / contextual VPC structures), else NULL to signal the caller to
# fall back to the documented posterior-mean plug-in. A random-slope growth model
# needs the row-varying random-effect design (z_i' Sigma z_i) that this fast path
# does not carry, so it is deliberately excluded here. `extra` is a length-ndraws
# vector (negative-binomial 1 / shape) or NULL (Poisson). Returns NULL rather than
# erroring on any structural mismatch so the caller's plug-in path always remains
# available.
maihda_count_residual_variance_draws_brms_perdraw <- function(model, draws,
                                                              extra = NULL,
                                                              approximation = "lognormal") {
  f <- model$formula
  if (inherits(f, "brmsformula") && inherits(f$formula, "formula")) {
    f <- f$formula
  }
  bars <- tryCatch(reformulas::findbars(f), error = function(e) NULL)
  if (is.null(bars) || length(bars) == 0) {
    return(NULL)
  }
  is_intercept_only <- all(vapply(bars, function(b) {
    identical(paste(deparse(b[[2]]), collapse = " "), "1")
  }, logical(1)))
  if (!is_intercept_only) {
    return(NULL)
  }

  sd_cols <- grep("^sd_", names(draws), value = TRUE)
  if (length(sd_cols) == 0) {
    return(NULL)
  }
  var_total <- Reduce(`+`, lapply(sd_cols, function(cn) as.numeric(draws[[cn]])^2))

  eta_link <- tryCatch(brms::posterior_linpred(model, re_formula = NA),
                       error = function(e) NULL)
  if (is.null(eta_link)) {
    return(NULL)
  }
  eta_link <- as.matrix(eta_link)
  # posterior_linpred returns ndraws x nobs in canonical draw order, matching the
  # as.data.frame() draw order that produced `draws`; require the row counts agree
  # before trusting that alignment, else fall back.
  if (length(dim(eta_link)) != 2L || nrow(eta_link) != length(var_total)) {
    return(NULL)
  }

  w <- maihda_fit_prior_weights(model)
  maihda_count_resid_var_from_linpred(eta_link, var_total, w = w, extra = extra,
                                      approximation = approximation)
}

maihda_residual_variance_draws_brms <- function(model, draws,
                                                approximation = "lognormal") {
  fam <- maihda_family(model)
  if (is.null(fam)) {
    stop("Unable to determine brms model family for residual variance calculation.")
  }
  maihda_stop_no_vpc(fam, "brms")

  n <- nrow(draws)
  if (fam$family == "gaussian") {
    if ("sigma" %in% names(draws)) {
      return(as.numeric(draws[["sigma"]])^2)
    }
    sigma_est <- tryCatch(stats::sigma(model), error = function(e) NA_real_)
    if (length(sigma_est) > 0 && is.finite(sigma_est[1])) {
      return(rep(as.numeric(sigma_est[1])^2, n))
    }
    stop("Could not extract residual SD draws ('sigma') from the gaussian brms model.")
  }
  # A constant, the same in every draw.
  latent <- maihda_latent_level1_variance(fam)
  if (!is.null(latent)) {
    return(rep(latent, n))
  }
  if (fam$family == "poisson") {
    # Per-draw marginal mean for the intercept-only VPC path (propagates
    # fixed-effect + RE-variance uncertainty); NULL means fall back to the
    # documented posterior-mean plug-in (random-slope / longitudinal structure).
    rv <- maihda_count_residual_variance_draws_brms_perdraw(
      model, draws, approximation = approximation)
    if (!is.null(rv)) {
      return(rv)
    }
    mu <- maihda_count_marginal_mu_brms(model, draws)
    w <- maihda_fit_prior_weights(model)
    return(rep(maihda_count_level1_variance(mu, w = w,
                                            approximation = approximation), n))
  }
  if (fam$family == "negbinomial") {
    # Nakagawa et al. (2017) ln(1 + 1/lambda + 1/theta), theta = brms 'shape'.
    # The shape draws are always propagated; lambda is computed per draw for the
    # intercept-only path and held at the posterior-mean plug-in otherwise (see
    # the header comment). Likelihood weights average the per-row terms.
    if (!"shape" %in% names(draws)) {
      stop("Could not extract the negative-binomial 'shape' (theta) draws from ",
           "the brms posterior.")
    }
    shape_d <- as.numeric(draws[["shape"]])
    rv <- maihda_count_residual_variance_draws_brms_perdraw(
      model, draws, extra = 1 / shape_d, approximation = approximation)
    if (!is.null(rv)) {
      return(rv)
    }
    mu <- maihda_count_marginal_mu_brms(model, draws)
    w <- maihda_fit_prior_weights(model)
    return(vapply(shape_d,
                  function(s) maihda_count_level1_variance(
                    mu, theta = s, w = w, approximation = approximation),
                  numeric(1)))
  }

  maihda_stop_no_level1_variance(fam)
}

# Summarise a posterior VPC/ICC from per-draw variance components. var_stratum,
# var_other_random and var_residual are per-draw numeric vectors (length-1
# scalars are recycled). Returns the posterior point estimate (median by
# default) and a central credible interval at conf_level. Pure and Stan-free.
maihda_vpc_posterior_summary <- function(var_stratum, var_other_random,
                                         var_residual, conf_level = 0.95,
                                         point = c("median", "mean")) {
  point <- match.arg(point)

  n <- max(length(var_stratum), length(var_other_random), length(var_residual))
  recycle <- function(v) if (length(v) == 1L) rep(v, n) else v
  var_stratum <- recycle(var_stratum)
  var_other_random <- recycle(var_other_random)
  var_residual <- recycle(var_residual)
  if (length(var_stratum) != n || length(var_other_random) != n ||
      length(var_residual) != n) {
    stop("Per-draw variance vectors must share a common length (or be scalars).",
         call. = FALSE)
  }

  total <- var_stratum + var_other_random + var_residual
  vpc <- var_stratum / total
  vpc <- vpc[is.finite(vpc)]
  if (length(vpc) == 0) {
    stop("No finite VPC draws were available to summarise the posterior VPC/ICC.",
         call. = FALSE)
  }

  alpha <- 1 - conf_level
  estimate <- if (point == "median") stats::median(vpc) else mean(vpc)
  ci <- stats::quantile(vpc, probs = c(alpha / 2, 1 - alpha / 2), names = FALSE)

  list(
    estimate = estimate,
    ci_lower = ci[1],
    ci_upper = ci[2],
    conf_level = conf_level,
    n_draws = length(vpc)
  )
}

# Orchestrates the draws-based brms VPC/ICC used by summary.maihda_model():
# validates the intercept-only random-effect structure, extracts per-draw
# variances, and returns both the posterior VPC summary (estimate + credible
# interval) and the variance components for the components table. Each component is
# the posterior MEDIAN of its own draws, whatever `point` summarises the VPC with, so
# the table's between-stratum row is the variance the PCV and the MOR read
# (maihda_stratum_variance_brms()). The table derives its Total and its proportions
# from these rows: for a model whose level-1 variance is fixed by the link and whose
# only random effect is the stratum, the stratum proportion is then the posterior
# median of the per-draw VPC (up to the interpolation between the two middle draws when
# their number is even), and otherwise close to it. `draws` holds the per-draw
# components themselves, for their credible intervals.
maihda_vpc_draws_brms <- function(model, conf_level = 0.95, group = "stratum",
                                  point = c("median", "mean"),
                                  approximation = "lognormal") {
  point <- match.arg(point)
  if (!requireNamespace("brms", quietly = TRUE)) {
    stop("Package 'brms' is required to work with brms models. Please install it with: install.packages('brms')")
  }

  maihda_validate_intercept_only_random_effects_brms(brms::VarCorr(model))

  draws <- maihda_posterior_draws_brms(model)
  rv <- maihda_random_variance_draws_brms(draws, group = group)
  var_residual <- maihda_residual_variance_draws_brms(
    model, draws, approximation = approximation)

  vpc <- maihda_vpc_posterior_summary(
    rv$stratum, rv$other, var_residual,
    conf_level = conf_level, point = point
  )

  list(
    vpc = vpc,
    var_stratum = stats::median(rv$stratum),
    var_other_random = stats::median(rv$other),
    var_residual = stats::median(var_residual),
    draws = list(stratum = rv$stratum, other = rv$other, residual = var_residual)
  )
}

# TRUE when a $vpc list carries a finite lower/upper interval (an lme4 bootstrap
# CI or a brms posterior credible interval). The print methods use this to
# decide whether to show an interval alongside the point estimate.
maihda_vpc_has_interval <- function(vpc) {
  !is.null(vpc) &&
    !is.null(vpc$ci_lower) && !is.null(vpc$ci_upper) &&
    length(vpc$ci_lower) == 1L && length(vpc$ci_upper) == 1L &&
    is.finite(vpc$ci_lower) && is.finite(vpc$ci_upper)
}

# The one-line note print() puts under a variance-components table that carries
# intervals: their kind and level. Rows that are not variance parameters of the model
# (the Total, a level-1 variance the model does not estimate) have none. NULL for a
# table without intervals.
maihda_variance_interval_label <- function(x) {
  vc <- x$variance_components
  if (!is.data.frame(vc) || !all(c("lower", "upper") %in% names(vc))) {
    return(NULL)
  }
  level <- format(round(100 * (if (is.null(x$conf_level)) 0.95 else x$conf_level), 1),
                  trim = TRUE)
  what <- if (identical(x$vpc$method, "posterior")) {
    "Posterior %s%% credible"
  } else {
    "Bootstrap %s%% percentile"
  }
  paste0("(", sprintf(what, level), " intervals of the model's variance parameters)")
}

# Human-readable label for the VPC interval, distinguishing the lme4 parametric
# bootstrap CI from the brms posterior credible interval.
maihda_vpc_interval_label <- function(vpc) {
  conf_pct <- if (!is.null(vpc$conf_level)) vpc$conf_level * 100 else 95
  if (identical(vpc$method, "posterior")) {
    sprintf("(Posterior %.0f%% credible interval)", conf_pct)
  } else {
    sprintf("(Bootstrap %.0f%% CI)", conf_pct)
  }
}

# Prior/precision weights aligned to a model's analytic rows (object$data is the
# model frame, so its row order matches weights(model, type = "prior")). Returns
# rep(1, n) when the model is unweighted or the weights cannot be recovered (e.g.
# brms), so weighted aggregations below reduce EXACTLY to the unweighted ones for
# the common case. Used so stratum-level plot summaries honour the lme4 prior
# weights, consistent with the weighted Gaussian VPC. These are prior/precision
# weights, NOT a complex survey design -- no design-based variance is computed and
# results are not survey-representative.
maihda_prior_weights <- function(object) {
  n <- nrow(object$data)
  # Design-weighted fits (sampling_weights supplied): aggregate with the SAMPLING
  # weights, so stratum-level summaries are population-representative under the
  # weights. The wemix analytic frame keeps the original weight column; a brms
  # fit's model frame instead carries the normalized .maihda_sw column (mean-1
  # scaling does not change weighted means).
  if (!is.null(object$sampling_weights)) {
    sw_col <- if (object$sampling_weights %in% names(object$data)) {
      object$sampling_weights
    } else if (".maihda_sw" %in% names(object$data)) {
      ".maihda_sw"
    } else {
      NULL
    }
    if (!is.null(sw_col)) {
      w <- as.numeric(object$data[[sw_col]])
      if (length(w) == n) {
        w[!is.finite(w)] <- NA_real_
        return(w)
      }
    }
  }
  # Aggregated binomial responses (an lme4 cbind(success, failure) matrix, or a
  # brms `y | trials(n)`) carry the binomial TRIALS per row. For an OBSERVED
  # stratum summary that aggregation is numerator/denominator based (sum of
  # successes / sum of trials), so the trials are already in the denominator and
  # multiplying the rows by them would double-count -- such models are unit-weighted
  # HERE. (An lme4 cbind() fit's two-column matrix response is recognised below; a
  # brms trials() fit has a single-column response and no weights.brmsfit, so it
  # falls through to unit weights too -- the same correct answer for this path.)
  # Averaging fitted probabilities / linear predictors is different: a row with more
  # trials carries more information and must be trial-weighted, so the prediction
  # path uses maihda_prediction_weights() (below) instead of this.
  resp <- tryCatch(stats::model.response(object$data), error = function(e) NULL)
  if (!is.null(resp) && !is.null(dim(resp))) {
    return(rep(1, n))
  }
  w <- tryCatch(maihda_fit_rows_weights(object$model), error = function(e) NULL)
  if (is.null(w) || length(w) != n) {
    return(rep(1, n))
  }
  w <- as.numeric(w)
  w[!is.finite(w)] <- NA_real_
  w
}

# The argument expression of the first `name(...)` call inside a brms response
# addition term (the RHS of `y | ...`) -- `n` for trials(n), `w` for weights(w) -- or
# NULL when there is none. Recurses so a combined term such as
# `trials(n) + weights(w)` is handled regardless of order.
maihda_find_addition_arg <- function(expr, name) {
  if (!is.call(expr)) {
    return(NULL)
  }
  if (identical(expr[[1]], as.name(name)) && length(expr) >= 2L) {
    return(expr[[2]])
  }
  for (i in seq_along(expr)[-1]) {
    found <- maihda_find_addition_arg(expr[[i]], name)
    if (!is.null(found)) {
      return(found)
    }
  }
  NULL
}

maihda_find_trials_expr <- function(expr) {
  maihda_find_addition_arg(expr, "trials")
}

# The argument expression of a brms response's `name(...)` addition term, read off a
# plain formula or a brmsformula, or NULL when the response carries no such term.
maihda_brms_addition_arg <- function(formula_obj, name) {
  f <- formula_obj
  if (inherits(f, "brmsformula") && inherits(f$formula, "formula")) {
    f <- f$formula
  }
  if (!inherits(f, "formula") || length(f) < 3L) {
    return(NULL)
  }
  lhs <- f[[2]]
  if (!is.call(lhs) || !identical(lhs[[1]], as.name("|"))) {
    return(NULL)
  }
  maihda_find_addition_arg(lhs[[3]], name)
}

# The response addition terms of a brms formula -- the calls to the right of `|` in
# `y | trials(n) + weights(w)`, as function names -- or character(0) when there are
# none. A term that is not a call is returned deparsed, so it can never pass as an
# allowed name.
maihda_brms_addition_terms <- function(formula_obj) {
  f <- formula_obj
  if (inherits(f, "brmsformula") && inherits(f$formula, "formula")) {
    f <- f$formula
  }
  if (!inherits(f, "formula") || length(f) < 3L) {
    return(character(0))
  }
  lhs <- f[[2]]
  if (!is.call(lhs) || !identical(lhs[[1]], as.name("|"))) {
    return(character(0))
  }
  collect <- function(e) {
    if (is.call(e) && identical(e[[1]], as.name("+")) && length(e) == 3L) {
      return(c(collect(e[[2]]), collect(e[[3]])))
    }
    if (is.call(e) && is.name(e[[1]])) {
      return(as.character(e[[1]]))
    }
    paste(deparse(e, width.cutoff = 500L), collapse = " ")
  }
  collect(lhs[[3]])
}

# engine = "brms" models two response addition terms: trials() -- a binomial's trial
# counts -- and weights() -- likelihood weights, the user's own or the package's
# weights(.maihda_sw) for sampling_weights. Every other one changes the model in a way
# the VPC, the predictions and the summaries do not follow, so it is refused before
# anything is fitted. Measured on real Stan fits:
#   * rate(denom) enters the likelihood outside the linear predictor brms reports, so
#     the count VPC was evaluated at the rate per unit of exposure: 0.18, where the same
#     Poisson model written offset(log(denom)) gives 0.43 (lme4 0.38). The refusal gives
#     that spelling, which the package reads correctly -- the same model for a Poisson;
#     for a negative binomial brms's rate() also multiplies the shape by denom
#     (neg_binomial_2_log_lpmf(Y | mu + log_denom, shape .* denom)), which the offset,
#     and the package's VPC, do not.
#   * se(s) without sigma = TRUE fixes the residual SD at 0, and the VPC read 1; with
#     sigma = TRUE it is a true-score VPC the package does not define.
#   * cens(): the latent VPC is sound (0.353 against 0.33 on the uncensored truth), but
#     the observed-outcome summaries (maihda_describe(), plot_obs_vs_shrunken(), the
#     deviation panel) take censored values as exact -- a mean of 0.955 against a true
#     1.117.
#   * trunc() fits a truncated likelihood none of them model (accepted, not measured).
#   * mi() keeps rows whose outcome is missing, which the analytic sample assumes away;
#     the rest (subset(), cat(), dec(), thres(), index(), vreal(), vint()) belong to
#     models MAIHDA does not fit.
# The cumulative (ordinal) path refuses every addition term itself.
maihda_brms_check_addition_terms <- function(formula) {
  bad <- setdiff(unique(maihda_brms_addition_terms(formula)), c("trials", "weights"))
  if (length(bad) == 0L) {
    return(invisible(TRUE))
  }
  one_line <- function(e) {
    paste(deparse(e, width.cutoff = 500L, backtick = TRUE), collapse = " ")
  }
  why <- character(0)
  if ("rate" %in% bad) {
    denom <- maihda_brms_addition_arg(formula, "rate")
    denom_txt <- if (is.null(denom)) "<exposure>" else one_line(denom)
    why <- c(why, paste0(
      "rate() enters the likelihood outside the linear predictor the count VPC reads, ",
      "so the VPC would be evaluated at the rate per unit of exposure. Write the ",
      "exposure as an offset instead -- remove rate(", denom_txt, ") from the response ",
      "and add `+ offset(log(", denom_txt, "))` to the right-hand side, which the ",
      "package reads correctly. For a Poisson model that is the same model; for a ",
      "negative binomial, brms's rate() also multiplies the shape by the exposure, ",
      "and the offset keeps it constant."))
  }
  if ("se" %in% bad) {
    why <- c(why, paste0(
      "se() sets known measurement errors (and, without sigma = TRUE, a residual SD ",
      "of 0, which makes the VPC 1); MAIHDA's variance partition does not model them."))
  }
  if ("cens" %in% bad) {
    why <- c(why, paste0(
      "cens() is not supported: the observed-outcome summaries would treat censored ",
      "values as exact."))
  }
  if ("trunc" %in% bad) {
    why <- c(why, paste0(
      "trunc() is not supported: it fits a truncated likelihood that the VPC and the ",
      "summaries do not model."))
  }
  if ("mi" %in% bad) {
    why <- c(why, paste0(
      "mi() is not supported: drop it, and rows with a missing outcome leave the ",
      "analytic sample as they do for every engine."))
  }
  stop("engine = \"brms\" supports the trials() and weights() addition terms only; ",
       "this formula's response also carries ",
       paste0(bad, "()", collapse = ", "), ". ", paste(why, collapse = " "),
       call. = FALSE)
}

# Evaluate a term of a brms formula -- the argument of an addition term, `n` in
# trials(n) or `w` in weights(w), or the response -- on the rows of `data` the way
# brms does, or NULL when it cannot be evaluated. brms refuses a VARIABLE it can find
# in neither its data nor its data2 (validate_data()), even one the session holds, so
# variables come from `data` alone: a column missing there is a failure, never a
# same-named object picked up from the session (a variable brms took from data2 is
# not read here). The FUNCTIONS the term calls are found as brms finds them, base
# first -- a global function masking a base one is ignored by both -- then through
# the global environment and the attached packages. Evaluating against base alone left
# trials(myfun(n)) with a global myfun, or trials(coalesce(n, 0L)) under
# library(dplyr), with no trial counts at all, although brms had fitted them:
# predict_maihda() then returned expected success counts as probabilities, the
# prediction weights fell to 1, and maihda_describe() and plot_obs_vs_shrunken() read
# each row as one trial.
maihda_eval_brms_term <- function(expr, data) {
  funs <- new.env(parent = baseenv())
  for (fn in setdiff(all.names(expr), all.vars(expr))) {
    if (!exists(fn, envir = baseenv(), mode = "function")) {
      f <- get0(fn, envir = globalenv(), mode = "function")
      if (!is.null(f)) {
        assign(fn, f, envir = funs)
      }
    }
  }
  tryCatch(eval(expr, envir = data, enclos = funs), error = function(e) NULL)
}

# One binomial TRIAL count per row of `data`, read off a `y | trials(n)` addition
# term, or NULL when the formula carries no trials() term (a Bernoulli / continuous
# / count response, or a `y | weights(w)` addition term without trials). Accepts a
# plain formula or a brmsformula, and finds the term inside a combined addition
# expression in either order (`trials(n) + weights(w)`).
#
# brms allows the trial count to be a CONSTANT rather than a column -- `y |
# trials(20)` -- which make_standata() recycles to one value per row; recycle a
# length-1 result the same way, or a constant-trials fit would look like "no usable
# trial counts" to every caller below. Measured on a real trials(40) fit: unit
# prediction weights; predict_maihda(scale = "response") returning expected COUNTS
# (9.7-23.2 out of 40) where it documents a per-trial probability; and
# maihda_discriminatory_accuracy() erroring outright ("'y' must be a binary 0/1
# outcome") because the aggregated-counts helper returned NULL and the
# observation-level path cannot rank a count response. Any OTHER length mismatch is
# a genuinely unusable alignment and returns NULL rather than a recycled vector.
#
# Formula-level (no fitted model needed) so the pre-fit maihda_describe() path can
# use it too; maihda_brms_trial_counts() is the fitted-model wrapper.
maihda_trials_from_formula <- function(formula_obj, data, n = NULL) {
  trials_expr <- maihda_brms_addition_arg(formula_obj, "trials")
  if (is.null(trials_expr)) {
    return(NULL)
  }
  vals <- maihda_eval_brms_term(trials_expr, data)
  if (is.null(vals) || !is.numeric(vals) || length(vals) == 0L) {
    return(NULL)
  }
  vals <- as.numeric(vals)
  if (is.null(n)) {
    n <- if (is.data.frame(data)) nrow(data) else length(vals)
  }
  if (length(vals) == 1L && n >= 1L) {
    vals <- rep(vals, n)
  }
  if (length(vals) != n) {
    return(NULL)
  }
  vals
}

# Binomial TRIAL counts of a brms `y | trials(n)` fit, or NULL when the fit is not
# a brms aggregated-binomial model. By default the counts are aligned to
# object$data; pass `data` (e.g. a prediction newdata) to evaluate the trials()
# term on a different frame instead, so a response-scale prediction can be
# normalised by the trial counts of the rows it was made on. brms exposes
# model.frame.brmsfit but NO weights.brmsfit, so -- unlike an lme4 cbind() fit,
# whose trials come through stats::weights(type = "prior") -- the counts are not
# recoverable that way and a brms trials() fit would silently fall back to unit
# row weights. Parse the trials() addition term off the stored formula instead and
# evaluate it on the supplied frame, so brms trials() fits are trial-weighted like
# their lme4 cbind() counterparts.
maihda_brms_trial_counts <- function(object, data = object$data) {
  if (!inherits(object$model, "brmsfit")) {
    return(NULL)
  }
  maihda_trials_from_formula(object$formula, data)
}

# Convert a brms response-scale prediction to the probability scale for an
# aggregated-binomial `y | trials(n)` fit. brms's fitted()/posterior_epred()
# return the expected COUNT of successes (trials * p) for such a fit, whereas
# lme4's type = "response" for a cbind(success, failure) fit returns the per-trial
# probability; divide by the per-row trial counts (evaluated on the prediction
# `newdata`) so both engines return a probability on the response scale. A
# Bernoulli / non-binomial fit has no trials() term, so the counts are NULL and the
# estimate is returned unchanged. The counts must be finite and positive to divide;
# otherwise the estimate is left as-is rather than producing Inf/NaN.
maihda_brms_response_to_prob <- function(object, est, newdata) {
  trials <- maihda_brms_trial_counts(object, newdata)
  if (is.null(trials) || length(trials) != length(est) ||
      !all(is.finite(trials)) || any(trials <= 0)) {
    return(est)
  }
  est / trials
}

# Weights for averaging PREDICTIONS (fitted probabilities / linear predictors) over
# the rows of a stratum, as distinct from the observed numerator/denominator
# summaries that maihda_prior_weights() serves. Identical to maihda_prior_weights()
# EXCEPT for aggregated-binomial responses (cbind(success, failure) / `y |
# trials(n)`), where each row aggregates a different number of Bernoulli trials: the
# row's fitted probability/linear predictor must be weighted by the binomial TRIAL
# counts, not by unit weights, or a 2-trial row and a 200-trial row would count
# equally in the stratum mean. The counts come from stats::weights(type = "prior")
# for an lme4 cbind() fit; for a brms `y | trials(n)` fit (no weights.brmsfit) they
# are parsed from the formula's trials() term by maihda_brms_trial_counts(). For
# non-binomial fits the two functions coincide, so unweighted and prior/sampling-
# weighted models are unaffected. Trial counts are folded on top of any sampling
# weights (a sampling-weighted aggregated-binomial row represents sw population
# units, each contributing `trials` draws). These remain prior/precision (and,
# where present, sampling) weights -- NOT a complex survey design; no design-based
# variance is computed.
maihda_prediction_weights <- function(object) {
  w <- maihda_prior_weights(object)
  n <- length(w)

  # brms `y | trials(n)`: the response is a single column (not a cbind() matrix)
  # and there is no weights.brmsfit, so the lme4 trials path below misses it. Read
  # the trial counts off the formula and fold them onto any sampling weights,
  # exactly as the lme4 cbind() branch folds prior-weight trials below.
  brms_trials <- maihda_brms_trial_counts(object)
  if (!is.null(brms_trials) && length(brms_trials) == n &&
      all(is.finite(brms_trials))) {
    return(w * brms_trials)
  }

  resp <- tryCatch(stats::model.response(object$data), error = function(e) NULL)
  if (is.null(resp) || is.null(dim(resp))) {
    return(w)
  }
  trials <- tryCatch(maihda_fit_rows_weights(object$model),
                     error = function(e) NULL)
  if (is.null(trials) || length(trials) != n || any(!is.finite(trials))) {
    return(w)
  }
  w * as.numeric(trials)
}

# Per-stratum prior-weight-weighted means of the named columns of `pred_df` (which
# must carry `stratum` and `weight` columns). Returns a data frame with `stratum`,
# the weighted columns, integer `n` (row count) and `w_sum` (sum of weights),
# ordered by stratum. Reduces exactly to unweighted means when all weights are
# equal, so unweighted models are unaffected.
maihda_weighted_stratum_aggregate <- function(pred_df, cols) {
  groups <- sort(unique(pred_df$stratum))
  wmean <- function(col) {
    vapply(groups, function(g) {
      sel <- pred_df$stratum == g
      stats::weighted.mean(pred_df[[col]][sel], pred_df$weight[sel], na.rm = TRUE)
    }, numeric(1))
  }
  out <- data.frame(stratum = groups, stringsAsFactors = FALSE)
  for (col in cols) {
    out[[col]] <- wmean(col)
  }
  out$n <- as.integer(vapply(groups, function(g) sum(pred_df$stratum == g), integer(1)))
  out$w_sum <- vapply(groups,
                      function(g) sum(pred_df$weight[pred_df$stratum == g], na.rm = TRUE),
                      numeric(1))
  out
}

# Stratum-by-row weights of the per-stratum prediction: column j holds each row's
# share of stratum j's weighted mean, the weights maihda_weighted_stratum_aggregate()
# applies. Rows with a non-finite value or weight carry no share. Returns the sparse
# n x G matrix `A` and the stratum names `groups` in the aggregate's order.
maihda_stratum_mean_weights <- function(key, weight, ok) {
  groups <- sort(unique(key))
  g <- match(key, groups)
  use <- ok & is.finite(weight) & !is.na(g)
  w_sum <- as.numeric(tapply(weight[use], factor(g[use], levels = seq_along(groups)), sum))
  share <- weight[use] / w_sum[g[use]]
  keep <- is.finite(share)
  list(groups = groups,
       A = Matrix::sparseMatrix(i = which(use)[keep], j = g[use][keep], x = share[keep],
                                dims = c(length(key), length(groups))))
}

# 95% bars of the per-stratum predictions of an lme4 fit, from the joint covariance of
# the random and fixed effects (maihda_lme4_combination_var()). The predicted value of a
# stratum is the weighted mean over its rows of g^-1(eta_i), eta_i the fixed part plus
# the stratum intercept effect (plus the dimension effects of a crossed-dimensions fit);
# its derivative in (b, beta) keeps exactly those random effects, so a contextual effect
# or any other term the prediction leaves out adds nothing to the bar. The interval is a
# delta-method one on the identity, logit (binomial) or log (log link) scale, with the
# variance parameters taken as known. `eta` is that linear predictor per fitted row.
# Returns a data frame with `stratum`, `centre`, `lower`, `upper`, or NULL when the
# design is not the fitted rows'.
maihda_lme4_stratum_joint_interval <- function(object, eta, key, weight,
                                               scale = c("response", "link")) {
  scale <- match.arg(scale)
  model <- object$model
  if (!inherits(model, "merMod")) {
    return(NULL)
  }
  X <- lme4::getME(model, "X")
  Z <- lme4::getME(model, "Z")
  n <- length(eta)
  if (nrow(X) != n || nrow(Z) != n || length(key) != n || length(weight) != n) {
    return(NULL)
  }
  cc <- object$cc_info
  group <- if (!is.null(cc)) cc$interaction_group else "stratum"
  dims <- if (!is.null(cc)) gsub("`", "", unname(cc$dim_groups), fixed = TRUE) else character()
  cnms <- lme4::getME(model, "cnms")
  Gp <- lme4::getME(model, "Gp")
  term_group <- gsub("`", "", names(cnms), fixed = TRUE)
  keep <- numeric(ncol(Z))
  for (t in seq_along(cnms)) {
    cols <- seq.int(Gp[t] + 1L, Gp[t + 1L])
    if (term_group[t] %in% dims) {
      keep[cols] <- 1
    } else if (identical(term_group[t], group)) {
      # The prediction adds the stratum intercept effect alone, so a stratum term
      # that also carries slopes is not described by this derivative.
      if (!identical(cnms[[t]], "(Intercept)")) {
        return(NULL)
      }
      keep[cols] <- 1
    }
  }
  if (!group %in% term_group) {
    return(NULL)
  }

  fam <- maihda_family(model)
  on_response <- identical(scale, "response")
  if (on_response && !is.function(fam$mu.eta)) {
    return(NULL)
  }
  value <- if (on_response) maihda_linkinv(fam)(eta) else eta
  slope <- if (on_response) fam$mu.eta(eta) else rep(1, n)
  interval_scale <- if (!on_response || identical(fam$link, "identity")) {
    "identity"
  } else if (identical(fam$family, "binomial")) {
    "logit"
  } else if (identical(fam$link, "log")) {
    "log"
  } else {
    "identity"
  }

  ok <- is.finite(eta) & is.finite(value) & is.finite(slope)
  sm <- maihda_stratum_mean_weights(key, as.numeric(weight), ok)
  centre <- as.numeric(Matrix::crossprod(sm$A, ifelse(ok, value, 0)))
  AS <- Matrix::Diagonal(x = ifelse(ok, slope, 0)) %*% sm$A
  v <- maihda_lme4_combination_var(
    model, Matrix::Diagonal(x = keep) %*% Matrix::crossprod(Z, AS),
    as.matrix(Matrix::crossprod(X, AS)))
  ci <- maihda_delta_interval(centre, sqrt(v), interval_scale, 0.95)
  empty <- Matrix::colSums(sm$A) <= 0
  data.frame(stratum = sm$groups,
             centre = ifelse(empty, NA_real_, centre),
             lower = ifelse(empty, NA_real_, ci$lower),
             upper = ifelse(empty, NA_real_, ci$upper),
             stringsAsFactors = FALSE)
}

# 95% bars of the per-stratum predictions of a brms fit, from the posterior draws: per
# draw, the weighted stratum mean of g^-1(base_i + u_stratum(i)), with `base` the draws
# of the linear predictor without the stratum effect (ndraws x rows) and `u` the draws of
# the stratum intercept effect (ndraws x strata, columns named by stratum); the bar is
# the 2.5% and 97.5% quantile of those means. Rows go through in blocks of `block`
# columns (by default about two million values each), so the working copies stay small
# beside `base`. A row with a non-finite value in any draw, or a non-finite weight, is
# left out of its stratum's mean. Returns a data frame with `stratum`, `lower`, `upper`,
# or NULL when the two sets of draws do not line up.
maihda_brms_stratum_joint_interval <- function(base, u, key, weight, transform,
                                               block = NULL) {
  if (!is.matrix(base) || !is.matrix(u) || is.null(colnames(u)) ||
      nrow(base) != nrow(u) || ncol(base) != length(key) || nrow(base) < 2L) {
    return(NULL)
  }
  nd <- nrow(base)
  n <- ncol(base)
  if (is.null(block)) {
    block <- max(1L, floor(2e6 / nd))
  }
  idx <- match(key, colnames(u))
  groups <- sort(unique(key))
  g <- match(key, groups)
  w <- as.numeric(weight)
  sums <- matrix(0, nd, length(groups))
  w_sum <- numeric(length(groups))
  for (start in seq(1L, n, by = block)) {
    cols <- start:min(n, start + block - 1L)
    value <- transform(base[, cols, drop = FALSE] + u[, idx[cols], drop = FALSE])
    dim(value) <- c(nd, length(cols))
    ok <- !is.na(idx[cols]) & is.finite(w[cols]) & colSums(!is.finite(value)) == 0
    if (!any(ok)) {
      next
    }
    W <- Matrix::sparseMatrix(i = seq_len(sum(ok)), j = g[cols][ok], x = w[cols][ok],
                              dims = c(sum(ok), length(groups)))
    sums <- sums + as.matrix(value[, ok, drop = FALSE] %*% W)
    w_sum <- w_sum + Matrix::colSums(W)
  }
  empty <- !(w_sum > 0)
  means <- sweep(sums, 2, ifelse(empty, 1, w_sum), "/")
  q <- apply(means, 2, stats::quantile, probs = c(0.025, 0.975), names = FALSE)
  data.frame(stratum = groups,
             lower = ifelse(empty, NA_real_, q[1, ]),
             upper = ifelse(empty, NA_real_, q[2, ]),
             stringsAsFactors = FALSE)
}

# Attach the joint bars to a per-stratum prediction table as `lower_joint` /
# `upper_joint`, beside `lower_row` / `upper_row`, which stay the stratum effect's own
# interval around the fixed part. NA where no joint bar is available, where the point
# is not finite (the bar leaves out the rows that made it so), and where the bar's
# centre is not the plotted point.
maihda_attach_joint_interval <- function(agg, joint) {
  agg$lower_joint <- NA_real_
  agg$upper_joint <- NA_real_
  if (is.null(joint)) {
    return(agg)
  }
  idx <- match(as.character(agg$stratum), as.character(joint$stratum))
  agg$lower_joint <- joint$lower[idx]
  agg$upper_joint <- joint$upper[idx]
  drop <- !is.finite(agg$predicted_row)
  if ("centre" %in% names(joint)) {
    off <- abs(joint$centre[idx] - agg$predicted_row) >
      1e-8 * (1 + abs(agg$predicted_row))
    drop <- drop | is.na(off) | off
  }
  agg$lower_joint[drop] <- NA_real_
  agg$upper_joint[drop] <- NA_real_
  agg
}

# The bars a stratum-prediction view or table shows: the joint bar where the engine
# gives one, otherwise the stratum effect's interval around the fixed part.
maihda_prediction_bounds <- function(pred) {
  lower <- pred$lower_row
  upper <- pred$upper_row
  has <- rep(FALSE, length(lower))
  if (all(c("lower_joint", "upper_joint") %in% names(pred))) {
    has <- is.finite(pred$lower_joint) & is.finite(pred$upper_joint)
    lower[has] <- pred$lower_joint[has]
    upper[has] <- pred$upper_joint[has]
  }
  list(lower = lower, upper = upper, joint = has)
}

# Build a random-effects prediction formula (~ (lhs | g) + ...) that keeps ONLY
# the grouping factors named in `groups`, for a re.form-/re_formula-scoped
# predict(). Returns NA (predict with the fixed effects only) when no term
# matches or no group is requested. Group names are compared in deparsed form and
# also against their backtick-quoted form, so a non-syntactic grouping name
# matches either way (mirrors maihda_da_re_scopes()). Used to build the
# crossed-dimensions stratum-prediction baseline from the additive dimension REs
# alone -- excluding the interaction stratum RE (added back per row) and any
# non-intersectional random effect (e.g. a contextual/site RE), which must not
# leak into the ranked per-stratum prediction.
maihda_re_form_for_groups <- function(formula, groups) {
  bars <- reformulas::findbars(formula)
  groups <- groups[!is.na(groups) & nzchar(groups)]
  if (is.null(bars) || length(bars) == 0 || length(groups) == 0) {
    return(NA)
  }
  quoted <- vapply(groups, maihda_quote_name, character(1))
  want <- unique(c(groups, quoted))
  keep <- vapply(bars, function(b) {
    paste(deparse(b[[3]]), collapse = "") %in% want
  }, logical(1))
  if (!any(keep)) {
    return(NA)
  }
  re_txt <- vapply(bars[keep], function(b) {
    paste0("(", paste(deparse(b), collapse = " "), ")")
  }, character(1))
  stats::as.formula(paste("~", paste(re_txt, collapse = " + ")))
}

# Per-fitted-row offset of an lme4 fit, read off its model frame: lme4 stores an
# external offset= as the "(offset)" column and a formula offset() term as its
# "offset(...)" column, so both are recovered (and summed, matching
# stats::model.offset()). Returns NULL when the fit carries no offset. The TOTAL stored
# offset is only valid for predictions on the UNMODIFIED fitted rows; the longitudinal
# grid paths, which move the time column, instead split it into
# maihda_fitted_offset_external() (frozen -- no expression to re-evaluate) plus
# maihda_lme4_formula_offset_at() (re-evaluated, so a time-dependent formula offset
# tracks the modified time).
maihda_fitted_offset <- function(model) {
  mf <- maihda_model_frame(model)
  if (is.null(mf)) {
    return(NULL)
  }
  cols <- grep("^\\(offset\\)$|^offset\\(", names(mf), value = TRUE)
  if (length(cols) == 0) {
    return(NULL)
  }
  Reduce(`+`, lapply(cols, function(cc) as.numeric(mf[[cc]])))
}

# TRUE when a raw lme4 fit carries an EXTERNAL offset (the offset= fitting argument)
# rather than a formula offset() term: lme4 names the external-offset model-frame
# column "(offset)", whereas a formula offset() is stored under "offset(...)". The
# distinction matters for newdata predictions -- predict.merMod re-evaluates a formula
# offset() from newdata but cannot recover an external one, and a fit carrying both
# kinds has both columns, so a formula offset() beside "(offset)" does not clear this.
# (predict_maihda.R has the maihda_model-wrapper analogue
# maihda_lme4_has_external_offset(), which reads the same "(offset)" column off
# object$data.)
maihda_mermod_has_external_offset <- function(model) {
  mf <- tryCatch(maihda_model_frame(model), error = function(e) NULL)
  !is.null(mf) && "(offset)" %in% names(mf)
}

# TRUE when a raw lme4 fit holds its fixed-effects design scaled (autoscale = TRUE, or a
# check.scaleX that rescales; fit_maihda() refuses both), so that a design built from new
# rows does not go with the covariance factor of its coefficients nor, for some designs, with
# the coefficients. lme4 records the scaling on the design, and loses the record where it
# drops columns of a rank-deficient one: that design is compared with the one lme4 makes of
# the formula on the fitted rows. Columns are taken by position, since two can have one name.
maihda_mermod_has_scaled_design <- function(model) {
  X <- lme4::getME(model, "X")
  if (!is.null(attr(X, "scaled:scale"))) {
    return(TRUE)
  }
  dropped <- attr(X, "col.dropped")
  if (is.null(dropped)) {
    return(FALSE)
  }
  given <- tryCatch(
    stats::model.matrix(stats::formula(model, fixed.only = TRUE), stats::model.frame(model),
                        contrasts.arg = attr(X, "contrasts"))[, -dropped, drop = FALSE],
    error = function(e) NULL)
  !is.null(given) && !isTRUE(all.equal(given, X, check.attributes = FALSE))
}

# The EXTERNAL offset= contribution only -- the "(offset)" model-frame column, per fitted
# row; NULL when the fit used no external offset. Unlike a formula offset() term it has no
# stored expression to re-evaluate on a modified-time grid, so the longitudinal
# trajectories freeze it (a constant-exposure assumption). The formula-offset counterpart
# is maihda_lme4_formula_offset_at(), which DOES re-evaluate; splitting the two lets a
# time-dependent formula offset track the trajectory time while an external offset stays
# fixed.
maihda_fitted_offset_external <- function(model) {
  mf <- maihda_model_frame(model)
  if (is.null(mf) || !"(offset)" %in% names(mf)) {
    return(NULL)
  }
  as.numeric(mf[["(offset)"]])
}

# Re-evaluate a fit's FORMULA offset() term(s) on `newdata`, returning the summed per-row
# offset (NULL when the fit carries no formula offset). Unlike the stored offset
# (maihda_fitted_offset()), this tracks a time-dependent offset such as offset(0.5 * time)
# to the times in `newdata`: the longitudinal prediction grids vary time (and hold other
# covariates at observed or representative values), so a frozen offset would mis-place
# every count / link-scale trajectory. offset() itself is a no-op wrapper (identity), so
# it is bound to identity in a private evaluation frame; the raw variables resolve from
# `newdata`, everything else from the formula's environment. An offset term that needs a
# column of the data that `newdata` lacks (maihda_grid_has()) cannot be re-evaluated: the
# model frame stores such a term only under its derived "offset(...)" column -- e.g.
# offset(logE) where logE is not otherwise a predictor -- and it is taken to be
# time-invariant (the time column is on these grids). It falls back to the fit's stored
# per-row values instead: as-is when `newdata` aligns with the fitted rows (fallback =
# "rows", the marginalizing VPC(t) grid), or their mean for a representative-profile grid
# (fallback = "mean", the fixed trajectory).
maihda_lme4_formula_offset_at <- function(model, newdata,
                                          fallback = c("rows", "mean")) {
  fallback <- match.arg(fallback)
  tt <- stats::delete.response(stats::terms(maihda_nobars(stats::formula(model))))
  off_idx <- attr(tt, "offset")
  if (is.null(off_idx) || length(off_idx) == 0L) {
    return(NULL)
  }
  varlist <- attr(tt, "variables")
  env <- environment(stats::formula(model))
  off_env <- new.env(parent = if (is.null(env)) baseenv() else env)
  off_env$offset <- function(x) x
  mf <- maihda_model_frame(model)
  given <- maihda_fit_data(model)
  n <- nrow(newdata)
  vals <- lapply(off_idx, function(i) {
    expr <- varlist[[i + 1L]]
    if (maihda_grid_has(expr, newdata, given, off_env)) {
      v <- as.numeric(eval(expr, newdata, off_env))
      return(if (length(v) == 1L) rep(v, n) else v)
    }
    stored <- if (is.null(mf)) NULL else mf[[paste(deparse(expr), collapse = " ")]]
    if (is.null(stored)) {
      stop("Cannot evaluate the formula offset term '",
           paste(deparse(expr), collapse = " "), "' on the prediction grid: its ",
           "variable(s) are absent from the data and no stored offset column was ",
           "found.", call. = FALSE)
    }
    stored <- as.numeric(stored)
    if (identical(fallback, "mean")) rep(mean(stored, na.rm = TRUE), n) else stored
  })
  Reduce(`+`, vals)
}

# Whether the call `e` of a fit's formula can be evaluated on the rows of `grid`, a grid built
# from the model frame: every name in it is a column there, or it has a value on them without
# a column that they lack of `given`, the data of the fit (NULL where these cannot be found:
# then every name may be one). The centre of I((wave - centre)^2) or the knots of
# ns(wave, knots = k) can be numbers held in a variable.
maihda_grid_has <- function(e, grid, given, env) {
  vars <- maihda_call_vars(e)
  all(vars %in% names(grid)) ||
    maihda_has_value(e, grid, if (is.null(given)) vars else names(given), env)
}

# The name model.frame() gives a variable's column: the deparsed expression, at the
# same width cutoff model.frame() itself uses.
maihda_frame_label <- function(expr) {
  paste(deparse(expr, width.cutoff = 500L), collapse = " ")
}

# One fixed-effect term's values on a prediction grid, taken from the values the FIT
# stored for it, for a term that cannot be re-evaluated because `newdata` does not carry
# its raw variable(s). `stored` is the fit's model-frame column (numeric, factor, or the
# matrix a scale() / poly() / ns() basis produces), `n` the number of grid rows.
#   fallback = "rows" -- `newdata` aligns row-for-row with the fitted rows, so the
#     stored values ARE the grid's values (the marginalizing VPC(t) grid, which is the
#     model frame with only the time column moved, hence the same rows in the same
#     order). The caller checks that alignment on ROW NAMES, not just row count: the
#     values are placed POSITIONALLY, so a grid holding the same number of DIFFERENT
#     rows would otherwise be silently mismatched rather than refused.
#   fallback = "mean" -- a representative-profile grid, so the term is held at a single
#     representative value down the grid: the column mean for a numeric or basis column
#     and the modal level for a factor. This is the analogue of holding every other
#     covariate at its mean, which is what such a grid already does for the variables it
#     CAN see; it is exact for a linear transformation such as scale() and an
#     approximation for a curved basis, where the mean of the basis is not the basis at
#     the mean.
maihda_stored_term_value <- function(stored, n, fallback, label) {
  if (identical(fallback, "rows")) {
    if (NROW(stored) != n) {
      stop("Cannot place the fitted values of '", label, "' on the prediction grid: ",
           "the fit has ", NROW(stored), " row(s) and the grid has ", n,
           ". A grid that does not align with the fitted rows must hold the term at a ",
           "representative value (fallback = \"mean\").", call. = FALSE)
    }
    return(stored)
  }
  if (is.matrix(stored)) {
    out <- matrix(rep(colMeans(stored, na.rm = TRUE), each = n), nrow = n,
                  dimnames = list(NULL, colnames(stored)))
    # Carry the basis attributes (scaled:center, poly's coefs, ns's knots, class) so the
    # column is indistinguishable from a re-evaluated one.
    for (a in setdiff(names(attributes(stored)), c("dim", "dimnames"))) {
      attr(out, a) <- attr(stored, a)
    }
    return(out)
  }
  if (is.factor(stored)) {
    tb <- sort(table(stored), decreasing = TRUE)
    return(factor(rep(names(tb)[1], n), levels = levels(stored)))
  }
  if (is.numeric(stored)) {
    return(rep(mean(stored, na.rm = TRUE), n))
  }
  rep(stored[1], n)
}

# Fixed-effects (re.form = NA) link-scale linear predictor of an lme4 fit on arbitrary
# newdata, WITH the supplied offset added. predict.merMod(newdata = ) drops an external
# offset (the offset= fitting argument) and ERRORS on a formula offset() term whose raw
# variable is absent from newdata -- which is exactly the case for the package's own
# prediction grids, built from the stored model frame (where the offset lives only as
# the derived "offset(...)"/"(offset)" column). So build X %*% beta from the fixed-
# effect design directly, excluding the offset from the model matrix (model.matrix()
# never adds an offset column), and add the caller-supplied offset. The model's terms
# object is used (not a rebuilt formula) so predvars-dependent terms such as poly()
# evaluate on the fitted basis; a formula offset() is not evaluated (it never enters the
# model matrix). Matches predict(., re.form = NA, type = "link") exactly for a no-offset
# fit. `offset` is a per-row vector (recycled if scalar) or NULL.
#
# A MODEL-MATRIX term can be un-evaluable for the same reason an offset term can: those
# grids are built FROM the model frame, which stores a transformed term only under its
# derived name -- "scale(z)", "poly(z, 2)", "ns(z, 3)" -- and never as the raw z, so a
# covariate appearing only inside a transformation has no column to evaluate against and
# model.frame() would stop with "object 'z' not found". Such a term (maihda_grid_has()) is
# taken to be time-invariant on these grids (which carry the time column, written by
# maihda_longitudinal_set_time()), so the fit's own stored values are the right ones;
# `fallback` says how to place them -- see maihda_stored_term_value(). A grid that carries
# every raw variable never reaches this path and is unaffected.
maihda_lme4_fixed_link <- function(model, newdata, offset = NULL,
                                   fallback = c("rows", "mean")) {
  fallback <- match.arg(fallback)
  beta <- lme4::fixef(model)
  # The FIT's own terms, NOT terms() of the bare formula: only the former carries the
  # "predvars" attribute holding the fitted transformation basis (see
  # maihda_fitted_predict_terms()). fixed.only = TRUE already drops the random-effect
  # bars, so maihda_nobars() is not needed.
  tt <- stats::delete.response(stats::terms(model, fixed.only = TRUE))
  variables <- as.list(attr(tt, "variables"))[-1L]
  calls <- if (is.null(attr(tt, "predvars"))) variables else as.list(attr(tt, "predvars"))[-1L]
  off_idx <- attr(tt, "offset")
  mfr <- maihda_model_frame(model)

  # Model-matrix terms that need a raw variable `newdata` does not carry.
  stale <- setdiff(
    which(!vapply(calls, maihda_grid_has, logical(1), grid = newdata,
                  given = maihda_fit_data(model), env = environment(tt))),
    off_idx)
  stale_labels <- vapply(variables[stale], maihda_frame_label, character(1))
  absent <- setdiff(stale_labels, names(mfr))
  if (length(absent) > 0) {
    stop("Cannot evaluate the fixed-effect term(s) '",
         paste(absent, collapse = "', '"), "' on the prediction grid: their raw ",
         "variable(s) are absent from the data and the fit stored no column for ",
         "them.", call. = FALSE)
  }
  # Such a term is given its stored values below, and an offset never reaches the model
  # matrix: zeros hold their places in the frame.
  calls[c(stale, off_idx)] <- list(numeric(nrow(newdata)))
  attr(tt, "predvars") <- as.call(c(list(quote(list)), calls))

  term_vars <- all.vars(tt)
  fac <- names(mfr)[vapply(mfr, is.factor, logical(1))]
  xlev <- lapply(mfr[intersect(fac, term_vars)], levels)
  mf <- stats::model.frame(tt, newdata, na.action = stats::na.pass, xlev = xlev)
  if (length(stale_labels) > 0) {
    # The stored values are placed POSITIONALLY, so "rows" needs the grid to be the
    # fitted rows in the fitted order -- which the VPC(t) grid is, being the model frame
    # with a column overwritten (maihda_longitudinal_set_time() preserves row names).
    # Matching on row count alone would silently mis-pair a permuted or differently
    # subset grid of the same size.
    if (identical(fallback, "rows") &&
        !identical(rownames(mf), rownames(mfr))) {
      stop("Cannot place the fitted values of '", stale_labels[1],
           "' on the prediction grid: the grid's rows are not the fitted rows in the ",
           "fitted order. A grid built from other rows must hold such a term at a ",
           "representative value (fallback = \"mean\").", call. = FALSE)
    }
    for (lbl in stale_labels) {
      mf[[lbl]] <- maihda_stored_term_value(mfr[[lbl]], nrow(mf), fallback, lbl)
    }
  }
  contr <- attr(lme4::getME(model, "X"), "contrasts")
  X <- stats::model.matrix(tt, mf, contrasts.arg = contr)
  missing_cols <- setdiff(names(beta), colnames(X))
  if (length(missing_cols) > 0) {
    stop("Could not rebuild the fixed-effects design for prediction; missing ",
         "column(s): ", paste(missing_cols, collapse = ", "), ".", call. = FALSE)
  }
  eta <- as.numeric(X[, names(beta), drop = FALSE] %*% beta)
  if (!is.null(offset)) {
    eta <- eta + if (length(offset) == 1L) rep(offset, length(eta)) else offset
  }
  eta
}

# `joint = FALSE` leaves out the joint bars (lower_joint / upper_joint), for callers
# that read only the points and the stratum effect's interval.
maihda_stratum_predictions_lme4 <- function(object, summary_obj, scale = c("response", "link"),
                                            joint = TRUE) {
  scale <- match.arg(scale)
  if (!is.null(object$longitudinal_info)) {
    # Backstop: a single per-stratum prediction adds only the random INTERCEPT and
    # drops the random slope, so it is a cross-sectional value, not the trajectory.
    maihda_stop_longitudinal_scalar(
      "A single per-stratum prediction",
      stratum_slope = maihda_object_stratum_slope(object))
  }
  data <- object$data
  if (!"stratum" %in% names(data)) {
    stop("'stratum' variable not found in fitted model data.")
  }

  model <- object$model
  fam <- maihda_family(model)
  linkinv <- maihda_linkinv(fam)
  prior_w <- maihda_prediction_weights(object)

  # Predict on the FITTED rows WITHOUT newdata so lme4 reuses its stored linear
  # predictor, which INCLUDES any offset. Passing newdata = data (the stored model
  # frame) would drop an external offset= and error on a formula offset() term (its
  # raw variable lives only as the frame's derived "offset(...)"/"(offset)" column).
  # object$data IS the model frame, so the prediction is in the same row order as
  # `data` / `key` below -- via maihda_fit_rows_predict(), NOT stats::predict(), which
  # under na.action = na.exclude pads back out to the original input rows and would
  # misalign against (or silently recycle into) those keys.
  eta_fixed <- maihda_fit_rows_predict(model, re.form = NA, type = "link")
  stratum_est <- summary_obj$stratum_estimates
  if (is.null(stratum_est) || nrow(stratum_est) == 0) {
    stop("No stratum estimates available.")
  }

  key <- as.character(data$stratum)
  re_key <- as.character(stratum_est$stratum)
  idx <- match(key, re_key)

  transform_eta <- function(eta) {
    if (scale == "response") linkinv(eta) else eta
  }

  # Baseline the intersection (stratum) random effect is added to. For the canonical
  # single-stratum model this is the fixed-only linear predictor. For a
  # cross-classified model it must also carry the ADDITIVE dimension random effects
  # so the stratum prediction is fixed effects + dimension REs + interaction RE. It
  # must NOT carry any non-intersectional random effect (a contextual/site RE, which
  # a crossed-dimensions fit can also include): predicting all REs and subtracting
  # only u_stratum would leave that contextual effect in the baseline, so the ranked
  # stratum prediction would depend on each stratum's observed context composition
  # rather than the intended intersectional scope. Scope the baseline to the
  # dimension REs only (re.form); the interaction RE is added per row below.
  eta_base <- eta_fixed
  if (!is.null(object$cc_info)) {
    re_form <- maihda_re_form_for_groups(stats::formula(model),
                                         unname(object$cc_info$dim_groups))
    # As above: no newdata, so the stored offset is retained and the rows stay aligned.
    eta_base <- as.numeric(maihda_fit_rows_predict(model, re.form = re_form,
                                                   type = "link"))
  }

  pred_df <- data.frame(
    stratum = key,
    predicted_row = transform_eta(eta_base + stratum_est$random_effect[idx]),
    lower_row = transform_eta(eta_base + stratum_est$lower_95[idx]),
    upper_row = transform_eta(eta_base + stratum_est$upper_95[idx]),
    fixed_row = transform_eta(eta_base),
    weight = prior_w,
    stringsAsFactors = FALSE
  )

  # Prediction-weighted per-stratum means: a weighted fit's stratum predictions
  # reflect the prior/precision (or sampling) weights, and an aggregated-binomial
  # fit weights each row by its binomial TRIAL count so rows with more trials count
  # proportionally more (consistent with the weighted VPC). Identical to the plain
  # unweighted means for an ordinary unweighted model. These are prior/precision (and
  # trial) weights, not a complex survey design (not survey-representative).
  agg <- maihda_weighted_stratum_aggregate(
    pred_df, c("predicted_row", "lower_row", "upper_row", "fixed_row")
  )
  if (!isTRUE(joint)) {
    return(agg)
  }
  bars <- tryCatch(
    maihda_lme4_stratum_joint_interval(
      object, eta_base + stratum_est$random_effect[idx], key, prior_w, scale = scale),
    error = function(e) NULL)
  maihda_attach_joint_interval(agg, bars)
}

maihda_apply_autobin_info <- function(strata_data, autobin_info) {
  if (is.null(autobin_info) || length(autobin_info) == 0) {
    return(strata_data)
  }

  for (v in intersect(names(autobin_info), names(strata_data))) {
    info <- autobin_info[[v]]
    if (!is.null(info$breaks) && !is.null(info$labels)) {
      strata_data[[v]] <- cut(strata_data[[v]], breaks = info$breaks,
                              include.lowest = TRUE, labels = info$labels)
    }
  }

  strata_data
}

# Recreate the .maihda_dim_<var> tertile factors that maihda_adjusted_terms() adds
# when a numeric stratum dimension was auto-binned. The adjusted / cross-classified
# model formulae reference these columns as fixed effects, so prediction newdata must
# carry them too; rebuild each from the stored breaks/labels (leaving the original
# numeric column intact, exactly as maihda_adjusted_terms() does). Out-of-range
# numeric values cut() to NA -- maihda_autobin_out_of_range() reports them separately.
maihda_add_binned_dim_columns <- function(data, autobin_info) {
  if (is.null(autobin_info) || length(autobin_info) == 0) {
    return(data)
  }

  for (v in intersect(names(autobin_info), names(data))) {
    info <- autobin_info[[v]]
    if (!is.null(info$breaks) && !is.null(info$labels)) {
      # Overwriting any '.maihda_dim_<v>' already in newdata is intentional: it is
      # the model's internal term, reserved at fit time (make_strata() rejects a
      # user column of this name), so predicting on the fitted data -- which already
      # carries the package's own copy -- rebuilds the identical factor.
      data[[maihda_dim_col(v)]] <- cut(
        data[[v]], breaks = info$breaks,
        include.lowest = TRUE, labels = info$labels
      )
    }
  }

  data
}

maihda_autobin_out_of_range <- function(data, autobin_info) {
  if (is.null(autobin_info) || length(autobin_info) == 0) {
    return(character())
  }

  out <- character()
  for (v in intersect(names(autobin_info), names(data))) {
    info <- autobin_info[[v]]
    if (is.null(info$breaks) || !is.numeric(data[[v]])) {
      next
    }

    x <- data[[v]]
    breaks <- range(info$breaks, na.rm = TRUE)
    bad <- !is.na(x) & (x < breaks[1] | x > breaks[2])
    if (any(bad)) {
      out <- c(out, paste0(v, " outside [", signif(breaks[1], 6), ", ",
                           signif(breaks[2], 6), "]"))
    }
  }

  out
}

# Flag prediction rows whose numeric stratum dimension lies outside the stored
# auto-bin range. Such a value falls in NO training bin, so the intersection the
# row names cannot exist in the fitted model.
#
# The two prediction paths differ in severity, deliberately.
#
# The REBUILD path (no 'stratum' column) must ERROR: with no bin for the value
# there is no stratum to predict with, so there is nothing to return. Long-standing
# behaviour, unchanged.
#
# The SUPPLIED-'stratum' path only WARNS. Such a row is not merely unresolvable but
# resolvably outside every intersection the bins can contain, so the supplied
# stratum does not resolve it, it contradicts it -- honouring it lends a training
# stratum's random effect to a combination the stored bins cannot hold. That is the
# same class of defect maihda_check_stratum_matches_dims() rejects outright, and it
# cannot catch this case itself (an out-of-range value cut()s to NA, so the implied
# stratum is NA and the row is exempt there as "unresolvable"). It is nonetheless
# only a warning: erroring would break callers who relied on the previous silent
# behaviour, so the escalation to an error is deferred to a future release.
#
# Warning does NOT guarantee the call completes. Where the model carries the binned
# dimension as a FIXED effect too (any adjusted / cross-classified fit), the row's
# .maihda_dim_<var> is NA, so the model matrix cannot be built and the engine fails
# downstream with its own opaque message. That is pre-existing behaviour -- it is
# what happened before this check existed -- and it is precisely what escalating to
# an error would replace with an explanatory one. Only a fit that does not use the
# binned dimension as a fixed effect (e.g. the null model) actually returns a value.
#
# Either way the check sits ahead of the supplied-'stratum' early return, so no
# path can skip it, and neither branch is relaxed by allow_new_levels: a row in no
# bin is not a "new level" the zero-effect fallback can stand in for.
maihda_check_autobin_in_range <- function(newdata, autobin_info,
                                          has_stratum = FALSE) {
  out_of_range <- maihda_autobin_out_of_range(newdata, autobin_info)
  if (length(out_of_range) == 0) {
    return(invisible(NULL))
  }
  ranges <- paste(out_of_range, collapse = "; ")
  if (!isTRUE(has_stratum)) {
    stop("Cannot rebuild 'stratum' for prediction because numeric grouping values ",
         "fall outside the training auto-bin ranges: ", ranges, ".",
         call. = FALSE)
  }
  warning("newdata has numeric grouping values outside the training auto-bin ",
          "ranges: ", ranges, ". Such a row lies outside every intersection the ",
          "training bins can contain, so the supplied 'stratum' pairs that ",
          "stratum's random effect with a combination the model never held. This ",
          "will become an error in a future release; where the model also uses the ",
          "binned dimension as a fixed effect the prediction cannot complete at ",
          "all. Drop the out-of-range row(s), or correct the dimension column(s) ",
          "to agree with the supplied stratum.",
          call. = FALSE)
  invisible(NULL)
}

# Row-wise display labels from stratum-defining columns, joining each row's
# values with `sep`. Each column is converted with as.character() individually --
# NOT via apply(), whose as.matrix() coercion runs numeric columns through
# format() in a mixed-type frame and pads them to a common width (values 1 and
# 10 would label as " 1" / "10", leaving a stray space in "m \u00d7  1"). Using
# as.character() also matches the value encoding of the stratum matcher
# (maihda_match_strata_rows), so labels and matching agree. unname() keeps a
# stratum variable literally named "sep"/"collapse" from being captured by
# paste()'s own arguments.
maihda_paste_label_rows <- function(df, sep) {
  cols <- unname(lapply(df, as.character))
  do.call(paste, c(cols, list(sep = sep)))
}

maihda_stratum_labels <- function(data, vars, sep = " \u00d7 ", autobin_info = NULL) {
  strata_data <- data[, vars, drop = FALSE]
  strata_data <- maihda_apply_autobin_info(strata_data, autobin_info)

  has_missing <- apply(strata_data, 1, function(x) any(is.na(x)))
  labels <- rep(NA_character_, nrow(strata_data))
  labels[!has_missing] <- maihda_paste_label_rows(
    strata_data[!has_missing, , drop = FALSE], sep
  )
  labels
}

maihda_stratum_lookup <- function(data, strata_info, vars, sep = " \u00d7 ",
                                  autobin_info = NULL) {
  strata_data <- data[, vars, drop = FALSE]
  strata_data <- maihda_apply_autobin_info(strata_data, autobin_info)

  has_missing <- apply(strata_data, 1, function(x) any(is.na(x)))
  out <- rep(NA_character_, nrow(strata_data))

  if (!all(vars %in% names(strata_info))) {
    labels <- maihda_stratum_labels(data, vars, sep, autobin_info)
    stratum_map <- stats::setNames(as.character(strata_info$stratum), strata_info$label)
    out <- unname(stratum_map[labels])
    return(out)
  }

  complete_idx <- which(!has_missing)
  if (length(complete_idx) == 0) {
    return(out)
  }

  matches <- maihda_match_strata_rows(
    strata_data[complete_idx, , drop = FALSE],
    strata_info[, vars, drop = FALSE],
    vars
  )
  matched <- !is.na(matches)
  out[complete_idx[matched]] <- as.character(strata_info$stratum[matches[matched]])
  out
}

# Strata the fitted model actually saw: the unique, non-missing stratum values in
# the analytic data (the levels for which a random effect was estimated). A
# stratum outside this set is "new" and has no estimated effect. Returns NULL when
# the analytic data carries no stratum column, in which case callers skip the
# unseen-stratum check (rather than reject everything).
maihda_known_strata <- function(object) {
  if (is.null(object$data) || !"stratum" %in% names(object$data)) {
    return(NULL)
  }
  s <- unique(as.character(object$data$stratum))
  s[!is.na(s)]
}

# Every stratum id the model carries: the strata the fit estimated an effect for
# (plus the declared levels of a factor stratum column) and every id in the strata
# table, including one whose rows all left the analytic sample. A generated id for
# an unseen combination must avoid all of them.
maihda_taken_stratum_ids <- function(object) {
  s <- if (is.data.frame(object$data)) object$data[["stratum"]] else NULL
  ids <- c(maihda_known_strata(object),
           if (is.factor(s)) levels(s),
           if (is.data.frame(object$strata_info))
             as.character(object$strata_info[["stratum"]]))
  unique(ids[!is.na(ids)])
}

# One key per distinct complete dimension combination, from per-column integer
# codes joined by "\r" as maihda_match_strata_rows() encodes rows, so combinations
# whose values contain the display separator -- and so share a display label -- stay
# apart. Numeric dimensions are auto-binned first, exactly as for the labels.
maihda_stratum_combination_keys <- function(data, vars, autobin_info = NULL) {
  strata_data <- maihda_apply_autobin_info(data[, vars, drop = FALSE], autobin_info)
  codes <- lapply(unname(as.list(strata_data)), function(v) {
    v <- as.character(v)
    match(v, unique(v))
  })
  do.call(paste, c(codes, list(sep = "\r")))
}

# Stratum ids for the unseen combinations of a prediction frame, one per distinct
# key. They come from a reserved prefix, which is lengthened until no id coincides
# with one in `taken`: a prefix alone guarantees nothing, since a strata table can
# carry any id. Each lengthening yields ids distinct from every earlier attempt, so
# the loop ends after at most length(taken) + 1 attempts.
maihda_unseen_stratum_ids <- function(keys, taken) {
  if (length(keys) == 0) {
    return(character(0))
  }
  combos <- unique(keys)
  prefix <- ".maihda_unseen_stratum_"
  ids <- paste0(prefix, seq_along(combos))
  while (any(ids %in% taken)) {
    prefix <- paste0(".", prefix)
    ids <- paste0(prefix, seq_along(combos))
  }
  ids[match(keys, combos)]
}

# The hint appended to an unseen- or missing-stratum error, shared by every site
# that offers the allow_new_levels escape so the three cannot drift apart. It
# deliberately does NOT call the result a population average: setting the unseen
# stratum's random effect to zero gives the CONDITIONAL prediction at u = 0, which
# equals the response-scale marginal mean only under an identity link -- under a
# log link the marginal mean is exp(tau^2/2) times larger (see ?predict_maihda).
maihda_new_levels_hint <- function() {
  paste0(" Pass allow_new_levels = TRUE to predict those rows with the stratum ",
         "random effect set to zero (fixed effects only -- not a response-scale ",
         "population average; see ?predict_maihda).")
}

# Error if `stratum` names any level the model never saw. `type` only tailors the
# hint: an individual-level prediction can fall back to a ZERO stratum random
# effect via allow_new_levels = TRUE, but a stratum-level prediction has no random
# effect to report for an unseen stratum, so no such fallback is offered there.
maihda_check_known_strata <- function(stratum, known, type = "individual") {
  if (is.null(known)) {
    return(invisible(NULL))
  }
  hint <- if (identical(type, "individual")) {
    maihda_new_levels_hint()
  } else {
    ""
  }
  # A missing (NA) stratum has no estimated random effect. For an INDIVIDUAL
  # prediction the WeMix/ordinal linpred helpers would silently map it to zero (a
  # conditional prediction at u = 0), whereas lme4 rejects an NA grouping level
  # outright -- so reject it here to keep every engine consistent, unless the
  # caller opted into the zero-effect fallback (that path skips this check
  # entirely; see maihda_prepare_prediction_data()). A STRATUM-level prediction
  # instead simply yields no row for an NA stratum (an empty result, matching
  # lme4), so it is left to fall through.
  if (identical(type, "individual") && anyNA(stratum)) {
    stop("newdata has row(s) with a missing ('NA') stratum, so no stratum random ",
         "effect can be applied.", hint, call. = FALSE)
  }
  wanted <- unique(as.character(stratum))
  wanted <- wanted[!is.na(wanted)]
  unknown <- setdiff(wanted, known)
  if (length(unknown) == 0) {
    return(invisible(NULL))
  }
  stop("newdata contains strata not present in the fitted model: ",
       paste(utils::head(unknown, 5), collapse = ", "),
       if (length(unknown) > 5) ", ..." else "", ".", hint,
       call. = FALSE)
}

# Reject a caller-supplied 'stratum' that CONTRADICTS the intersectional dimension
# columns in the same newdata. A supplied stratum sets the random effect while the
# dimension columns set the fixed effects, so a row whose stratum and dimensions
# disagree would silently pair one intersection's fixed part with another's random
# effect -- a prediction belonging to no real stratum. When BOTH are present we
# rebuild the stratum each row's dimensions imply and compare -- a training stratum
# id where the combination was seen, otherwise the combination's own label, which
# names it as a new stratum unless that label is also a fitted stratum id (then the
# row would borrow that stratum's random effect, and it is rejected too). Only rows
# whose dimensions cannot be resolved at all (incomplete, or a numeric value outside
# the training auto-bin ranges) are exempt, and the exemption applies to those rows
# alone. The out-of-range case is not silent, though: it is a contradiction rather
# than a genuine unknown, and maihda_check_autobin_in_range() warns about it upstream
# (it cannot be caught here, since an out-of-range value cut()s to NA and so leaves
# the implied stratum NA). A no-op unless the dimension columns, the stored label
# table and the supplied stratum column are all available.
maihda_check_stratum_matches_dims <- function(object, newdata) {
  if (!"stratum" %in% names(newdata)) {
    return(invisible(NULL))
  }
  strata_vars <- object$strata_vars
  if (is.null(strata_vars) || length(strata_vars) == 0) {
    strata_vars <- maihda_infer_strata_vars(object$strata_info)
  }
  strata_info <- object$strata_info
  if (is.null(strata_vars) || length(strata_vars) == 0 ||
      is.null(strata_info) || !all(c("stratum", "label") %in% names(strata_info)) ||
      !all(strata_vars %in% names(newdata))) {
    return(invisible(NULL))
  }
  sep <- object$strata_sep
  if (is.null(sep) || length(sep) != 1) {
    sep <- paste0(" ", intToUtf8(0x00D7), " ")
  }
  # The stratum each row's dimensions imply. A complete combination the model SAW
  # maps to its training stratum id. A complete combination it never saw maps to no
  # id, but it is still fully identified -- by its display label -- so fall back to
  # that label instead of skipping the row: otherwise a supplied KNOWN stratum
  # silently lends its random effect to an unseen intersection's fixed effects,
  # exactly the pairing this check exists to prevent.
  rebuilt <- as.character(maihda_stratum_lookup(
    newdata, strata_info, strata_vars, sep, object$strata_autobin_info))
  labels <- maihda_stratum_labels(newdata, strata_vars, sep, object$strata_autobin_info)
  implied <- ifelse(is.na(rebuilt), labels, rebuilt)
  # Only a row whose dimensions cannot be resolved AT ALL goes unchecked: an
  # incomplete (NA) combination, or a numeric dimension outside the training
  # auto-bin range -- both cut() to NA and so leave `implied` NA. That exemption is
  # PER ROW; it previously short-circuited the whole function, so one out-of-range
  # row disabled contradiction checking for every other row in the same newdata.
  # The out-of-range row is separately warned about by the caller's
  # maihda_check_autobin_in_range() call, so it is exempt here but not unremarked.
  supplied <- as.character(newdata$stratum)
  mismatch <- !is.na(supplied) & !is.na(implied) & supplied != implied
  # Agreeing with an unseen combination's label is not enough when that label is
  # also a fitted stratum id -- a one-dimension label "1", or "12" under sep = "".
  # Every engine reads the supplied value as that stratum and applies its random
  # effect, so the row pairs two intersections after all.
  borrowed <- !mismatch & !is.na(supplied) & is.na(rebuilt) & !is.na(labels) &
    supplied %in% maihda_known_strata(object)
  if (any(mismatch | borrowed)) {
    i <- which(mismatch | borrowed)[1]
    if (borrowed[i]) {
      stop(sprintf(paste0(
        "newdata row %d gives stratum '%s', and its intersectional dimension ",
        "column(s) (%s) identify '%s', a combination that was not present when the ",
        "model was fit -- but '%s' is also the id of a fitted stratum, so the row ",
        "would take that stratum's random effect. Omit the 'stratum' column so the ",
        "stratum is rebuilt from the dimension columns (an unseen combination then ",
        "needs allow_new_levels = TRUE)."),
        i, supplied[i], paste(strata_vars, collapse = ", "), labels[i], supplied[i]),
        call. = FALSE)
    }
    identifies <- if (is.na(rebuilt[i])) {
      sprintf("identify '%s', a combination that was not present when the model was fit",
              implied[i])
    } else {
      sprintf("identify stratum '%s'", implied[i])
    }
    stop(sprintf(paste0(
      "newdata row %d gives stratum '%s', but its intersectional dimension ",
      "column(s) (%s) %s. A supplied 'stratum' must match the ",
      "dimension columns; otherwise the prediction would combine one intersection's ",
      "fixed effects with another's random effect. Supply the 'stratum' column or ",
      "the dimension columns, or correct them to agree."),
      i, supplied[i], paste(strata_vars, collapse = ", "), identifies),
      call. = FALSE)
  }
  invisible(NULL)
}

maihda_prepare_prediction_data <- function(object, newdata, type = "individual",
                                           allow_new_levels = FALSE) {
  if (!is.data.frame(newdata)) {
    stop("'newdata' must be a data frame", call. = FALSE)
  }
  # The adjusted / cross-classified model formula references reconstructed
  # .maihda_dim_<var> tertile factors for any auto-binned numeric dimension; recreate
  # them from the stored breaks/labels so newdata carries the same fixed-effect columns
  # as the fitting data. Done before the early return so it applies even when the
  # caller already supplies a 'stratum' column (as long as the numeric source columns
  # are present).
  newdata <- maihda_add_binned_dim_columns(newdata, object$strata_autobin_info)

  # A longitudinal fit on internally centered or scaled time references the derived
  # .maihda_ctime column; rebuild it from the original time column so newdata in
  # original time units predicts correctly. Always recomputed (idempotent when
  # predicting on the fitted data, which already carries the package's own copy),
  # so a caller can never double-center by passing rows copied from object$data.
  lng <- object$longitudinal_info
  if (!is.null(lng)) {
    time_term <- maihda_lng_time_term(lng)
    if (!identical(time_term, lng$time)) {
      if (lng$time %in% names(newdata)) {
        newdata[[time_term]] <- maihda_lng_internal_time(lng, newdata[[lng$time]])
      } else if (!time_term %in% names(newdata)) {
        stop("Cannot predict from this longitudinal model: newdata must contain ",
             "the time column '", lng$time, "'.", call. = FALSE)
      }
    }
  }

  # allow_new_levels only relaxes individual-level predictions (which fall back to a
  # zero stratum random effect); stratum-level predictions always require known
  # strata.
  permit_new <- isTRUE(allow_new_levels) && identical(type, "individual")

  has_stratum <- "stratum" %in% names(newdata)

  # Ahead of the supplied-'stratum' early return, so a numeric dimension outside
  # the training auto-bin ranges is seen on BOTH paths. Previously only the rebuild
  # path below checked, so supplying a 'stratum' bypassed the bin bounds silently
  # and attached that stratum's random effect to a row the bins cannot contain.
  # Errors on the rebuild path (no stratum can be derived), warns on the supplied
  # path (see the helper for why warning does not guarantee the call completes).
  # A no-op unless a numeric dimension was auto-binned AND its source column is
  # present in newdata (when the dimension columns are absent there is nothing to
  # range-check, exactly as there is nothing to cross-check below).
  maihda_check_autobin_in_range(newdata, object$strata_autobin_info,
                                has_stratum = has_stratum)

  if (has_stratum) {
    # A caller-supplied 'stratum' column previously skipped validation entirely,
    # so a misspelled or genuinely new stratum silently flowed through to a
    # fixed-only prediction (the WeMix/ordinal helpers map an unseen stratum's
    # random effect to 0). Validate it here unless the caller opted into
    # zero-random-effect predictions.
    if (!permit_new) {
      maihda_check_known_strata(newdata$stratum, maihda_known_strata(object), type)
    }
    # If the stratum-defining dimension columns are ALSO present, the supplied
    # stratum must AGREE with them -- otherwise the prediction would pair one
    # intersection's fixed effects (from the dimensions) with another's random
    # effect (from the stratum column). (When the dimensions are absent there is
    # nothing to cross-check and the supplied stratum is trusted as-is.)
    maihda_check_stratum_matches_dims(object, newdata)
    return(newdata)
  }

  strata_info <- object$strata_info
  strata_vars <- object$strata_vars
  if (is.null(strata_vars) || length(strata_vars) == 0) {
    strata_vars <- maihda_infer_strata_vars(strata_info)
  }
  if (is.null(strata_vars) || length(strata_vars) == 0) {
    return(newdata)
  }

  missing_vars <- setdiff(strata_vars, names(newdata))
  if (length(missing_vars) > 0) {
    stop("Cannot rebuild 'stratum' for prediction. Missing grouping variables in newdata: ",
         paste(missing_vars, collapse = ", "), call. = FALSE)
  }

  if (is.null(strata_info) || !all(c("stratum", "label") %in% names(strata_info))) {
    stop("Cannot rebuild 'stratum' for prediction because training strata labels were not stored.",
         call. = FALSE)
  }

  sep <- object$strata_sep
  if (is.null(sep) || length(sep) != 1) {
    sep <- " \u00d7 "
  }

  # (The auto-bin range check ran above, ahead of the supplied-'stratum' early
  # return, so it covers this path too.)

  labels <- maihda_stratum_labels(newdata, strata_vars, sep, object$strata_autobin_info)
  newdata$stratum <- maihda_stratum_lookup(
    newdata,
    strata_info,
    strata_vars,
    sep,
    object$strata_autobin_info
  )

  # A row missing a stratum-defining dimension yields no stratum label at all
  # (labels[i] is NA), so it is neither a known nor a "new" stratum -- its stratum
  # stays NA. For an INDIVIDUAL prediction the WeMix/ordinal helpers would map that
  # (absent) random effect to zero, silently returning a zero-random-effect
  # prediction where lme4 rejects an NA grouping level; reject it here unless the
  # caller opted into the fallback (permit_new keeps the NA stratum, which the
  # engines then treat as fixed-effects-only). A stratum-level prediction yields no
  # row for such a stratum downstream, so it is left to fall through.
  if (identical(type, "individual") && !permit_new && anyNA(labels)) {
    stop(sprintf(paste0("newdata has %d row(s) whose stratum-defining variable(s) ",
                        "are missing (NA), so their stratum cannot be determined."),
                 sum(is.na(labels))),
         maihda_new_levels_hint(), call. = FALSE)
  }
  # A complete combination is UNSEEN when the fit estimated no effect for it: the
  # strata table has no id for it (make_strata() never saw it), or has one the fit
  # never used (every row of that stratum left the analytic sample, e.g. through a
  # missing covariate). Only a missing id used to count, so the second kind passed
  # here unchecked and WeMix and ordinal silently gave it the zero-effect
  # prediction without allow_new_levels (lme4 and brms raised their own errors).
  fitted_ids <- maihda_known_strata(object)
  unknown <- !is.na(labels) &
    (is.na(newdata$stratum) |
       (!is.null(fitted_ids) & !newdata$stratum %in% fitted_ids))
  if (any(unknown)) {
    if (permit_new) {
      # Give each unseen combination a stratum id that no fitted stratum carries,
      # so every engine maps it to a zero random effect (a conditional prediction
      # at u = 0) rather than erroring. Its display label cannot serve as that id:
      # stratum ids are "1", "2", ..., so a one-dimension label such as "1" -- or
      # "12" under sep = "" -- IS a fitted id, and the row silently took that
      # stratum's random effect.
      newdata$stratum[unknown] <- maihda_unseen_stratum_ids(
        maihda_stratum_combination_keys(newdata[unknown, , drop = FALSE],
                                        strata_vars, object$strata_autobin_info),
        taken = maihda_taken_stratum_ids(object))
    } else {
      unknown_labels <- unique(labels[unknown])
      hint <- if (identical(type, "individual")) {
        maihda_new_levels_hint()
      } else {
        ""
      }
      stop("newdata contains strata combinations that were not present when the model was fit: ",
           paste(utils::head(unknown_labels, 5), collapse = ", "),
           if (length(unknown_labels) > 5) ", ..." else "", ".", hint,
           call. = FALSE)
    }
  }

  newdata
}

# `joint` as in maihda_stratum_predictions_lme4().
maihda_stratum_predictions_brms <- function(object, summary_obj, scale = c("response", "link"),
                                            joint = TRUE) {
  scale <- match.arg(scale)
  if (!is.null(object$longitudinal_info)) {
    # Backstop: as in the lme4 helper, the scalar per-stratum prediction drops the
    # random slope and so misrepresents a growth model's trajectory estimand.
    maihda_stop_longitudinal_scalar(
      "A single per-stratum prediction",
      stratum_slope = maihda_object_stratum_slope(object))
  }
  if (!requireNamespace("brms", quietly = TRUE)) {
    stop("Package 'brms' is required. Please install it with: install.packages('brms')")
  }

  data <- object$data
  if (!"stratum" %in% names(data)) {
    stop("'stratum' variable not found in fitted model data.")
  }

  # brms predicts the fitted rows from `data` as new data.
  model <- maihda_with_fitted_constants(object$model, data)
  fam <- maihda_family(model)
  linkinv <- maihda_linkinv(fam)
  prior_w <- maihda_prediction_weights(object)

  # A cumulative (ordinal) brms fit's response scale is the EXPECTED CATEGORY
  # SCORE sum_k k * P(Y = k) in [1, K], NOT the scalar inverse link (which would
  # return a single cumulative probability in [0, 1]). Mirror the clmm path and
  # the individual brms path in predict_maihda(): map the latent location to the
  # score with the shared cumulative helpers. posterior_linpred() returns the
  # location mu (thresholds excluded), so P(Y <= k) = g^-1(alpha_k - eta) holds
  # with the posterior-mean thresholds. As on the clmm path this plugs point
  # estimates into the nonlinear score (the stratum prediction is built from the
  # stratum effect's point summaries anyway), rather than averaging the score
  # over the posterior the way the per-individual fitted() array does.
  is_ordinal <- maihda_family_is_ordinal(fam)
  if (is_ordinal) {
    ord_thresholds <- maihda_brms_ordinal_thresholds(model)
    ord_link <- fam$link
  }

  stratum_est <- summary_obj$stratum_estimates
  if (is.null(stratum_est) || nrow(stratum_est) == 0) {
    stop("No stratum estimates available.")
  }

  key <- as.character(data$stratum)
  re_key <- as.character(stratum_est$stratum)
  idx <- match(key, re_key)

  transform_eta <- function(eta) {
    if (scale != "response") {
      return(eta)
    }
    if (is_ordinal) {
      maihda_ordinal_eta_to_score(eta, ord_thresholds, ord_link)
    } else {
      linkinv(eta)
    }
  }

  # See the lme4 sibling: in a cross-classified model the stratum prediction is
  # fixed effects + ADDITIVE dimension REs + interaction RE, and must exclude any
  # non-intersectional random effect (a contextual/site RE the fit may also carry),
  # which predicting all REs and subtracting only u_stratum would leave in the
  # baseline and leak into the ranked stratum prediction. Scope the baseline to the
  # dimension REs only (re_formula); the interaction RE is added per row below.
  re_base <- NA
  if (!is.null(object$cc_info)) {
    f <- model$formula
    if (inherits(f, "brmsformula") && inherits(f$formula, "formula")) {
      f <- f$formula
    }
    re_base <- maihda_re_form_for_groups(f, unname(object$cc_info$dim_groups))
  }
  # The joint bars need the draws of that baseline, and their column means are the
  # posterior-mean baseline of the points, so the draws are read once for both. A
  # cumulative fit keeps the stratum effect's interval and reads only the mean.
  base_draws <- if (isTRUE(joint) && !is_ordinal) {
    tryCatch(maihda_brms_linpred_draws(model, newdata = data, re_formula = re_base),
             error = function(e) NULL)
  }
  eta_base <- if (!is.null(base_draws)) {
    as.numeric(colMeans(base_draws))
  } else {
    maihda_brms_linpred_mean(model, newdata = data, re_formula = re_base)
  }

  pred_df <- data.frame(
    stratum = key,
    predicted_row = transform_eta(eta_base + stratum_est$random_effect[idx]),
    lower_row = transform_eta(eta_base + stratum_est$lower_95[idx]),
    upper_row = transform_eta(eta_base + stratum_est$upper_95[idx]),
    fixed_row = transform_eta(eta_base),
    weight = prior_w,
    stringsAsFactors = FALSE
  )

  # Prediction-weighted per-stratum means: a weighted fit's stratum predictions
  # reflect the prior/precision (or sampling) weights, and an aggregated-binomial
  # fit weights each row by its binomial TRIAL count so rows with more trials count
  # proportionally more (consistent with the weighted VPC). Identical to the plain
  # unweighted means for an ordinary unweighted model. These are prior/precision (and
  # trial) weights, not a complex survey design (not survey-representative).
  agg <- maihda_weighted_stratum_aggregate(
    pred_df, c("predicted_row", "lower_row", "upper_row", "fixed_row")
  )
  if (!isTRUE(joint)) {
    return(agg)
  }
  # Joint bars from the draws of the same linear predictor and of the stratum effect.
  # A cumulative fit's score is built from point thresholds, so it keeps the bars above
  # (no draws were read for it).
  bars <- if (is.null(base_draws)) NULL else tryCatch({
    group <- if (!is.null(object$cc_info)) object$cc_info$interaction_group else "stratum"
    u_all <- brms::ranef(model, summary = FALSE)[[group]]
    effect <- match(TRUE, dimnames(u_all)[[3]] %in% c("Intercept", "(Intercept)"))
    u <- matrix(u_all[, , effect], nrow = dim(u_all)[1],
                dimnames = list(NULL, dimnames(u_all)[[2]]))
    maihda_brms_stratum_joint_interval(base_draws, u, key, prior_w, transform_eta)
  }, error = function(e) NULL)
  maihda_attach_joint_interval(agg, bars)
}

maihda_add_strata_columns <- function(data, strata_info) {
  if (is.null(strata_info) || !"stratum" %in% names(strata_info)) {
    return(data)
  }

  idx <- match(as.character(data$stratum), as.character(strata_info$stratum))
  extra_cols <- setdiff(names(strata_info), "stratum")
  for (col in extra_cols) {
    if (!col %in% names(data)) {
      data[[col]] <- strata_info[[col]][idx]
    }
  }
  data
}

# ---------------------------------------------------------------------------
# Finite-sample denominator degrees of freedom for Gaussian fixed effects
# ---------------------------------------------------------------------------
# A Wald z treats the variance components as known. For a term whose whole
# information sits at a random-effect level with few units -- the intercept and
# the dimension main effects of an adjusted MAIHDA, whose effective sample size
# is the number of STRATA however large n is -- that is anticonservative: with
# 12 strata a nominal 5% test rejects at ~10%, with 8 strata at ~15%.
#
# The correction below is the containment (between-within) rule: a fixed-effect
# column absorbed by a random-effect term is tested against the units of that
# term, not against n. It needs nothing beyond lme4, and it reproduces
# Kenward-Roger for a BALANCED adjusted MAIHDA (and to ~1% under mild imbalance);
# under severe imbalance it reports one design-level value inside the span of
# Kenward-Roger's per-term ones. See tests/testthat/test-fixed-effect-df.R, which
# pins all three regimes. Relative to the z it replaces it is never
# anticonservative: a t interval is never narrower.

# Is each column of `X` absorbed by one random-effect term? A column is
# contained in a term when, within every level of the grouping factor, it is a
# linear combination of that term's random-effect covariates: constant within
# the group for a random intercept, and any group-specific linear function of
# time for a random slope on time. `re` is the term's per-observation
# random-effect covariate matrix (a column of 1s for an intercept-only term).
maihda_contained_in_re <- function(X, group, re, tol = 1e-8) {
  g <- droplevels(as.factor(group))
  scale_j <- pmax(apply(abs(X), 2L, max), 1)

  # Intercept-only terms are the common case: containment reduces to "constant
  # within group", which a range check answers without any least squares.
  if (ncol(re) == 1L && all(abs(re[, 1L] - 1) < tol)) {
    return(vapply(seq_len(ncol(X)), function(j) {
      rng <- tapply(X[, j], g, function(v) diff(range(v)))
      all(is.finite(rng)) && max(rng) <= tol * scale_j[j]
    }, logical(1)))
  }

  rows_by_group <- split(seq_len(nrow(X)), g)
  qr_by_group <- lapply(rows_by_group, function(rows) qr(re[rows, , drop = FALSE]))
  vapply(seq_len(ncol(X)), function(j) {
    xj <- X[, j]
    for (k in seq_along(rows_by_group)) {
      rows <- rows_by_group[[k]]
      fitted_j <- tryCatch(qr.fitted(qr_by_group[[k]], xj[rows]),
                           error = function(e) NULL)
      if (is.null(fitted_j)) return(FALSE)
      if (max(abs(xj[rows] - fitted_j)) > tol * scale_j[j]) return(FALSE)
    }
    TRUE
  }, logical(1))
}


# Per-source shares of Var(beta_j). Var(beta) is homogeneous of degree 1 in the
# variance components, so by Euler's theorem it is the sum over sources of
# (component x d Var / d component) -- an exact, non-negative decomposition of
# each fixed effect's variance into how much of it comes from the stratum level,
# the context level, ..., and the residual. Scaling a random-effect term's whole
# Cholesky block by sqrt(1 + h) scales that term's covariance by (1 + h), so a
# central difference in that scale gives the derivative without refitting.
# Returns a terms x sources matrix (last column the residual), or NULL if lme4's
# predictor object will not replay.
maihda_variance_shares <- function(model) {
  pp <- tryCatch(model@pp$copy(), error = function(e) NULL)
  if (is.null(pp)) return(NULL)

  theta <- tryCatch(lme4::getME(model, "theta"), error = function(e) NULL)
  cnms <- tryCatch(lme4::getME(model, "cnms"), error = function(e) NULL)
  s2 <- tryCatch(stats::sigma(model)^2, error = function(e) NA_real_)
  if (is.null(theta) || is.null(cnms) || !length(theta) || !is.finite(s2)) {
    return(NULL)
  }
  # theta holds one lower-triangular block per random-effect term, in term order.
  n_theta <- vapply(cnms, function(cn) length(cn) * (length(cn) + 1) / 2, 1)
  if (sum(n_theta) != length(theta)) return(NULL)
  term_of_theta <- rep(seq_along(n_theta), n_theta)

  unsc_at <- function(th) {
    pp$setTheta(th)
    pp$updateDecomp()
    diag(as.matrix(pp$unsc()))
  }
  ok <- TRUE
  var_j <- tryCatch(s2 * unsc_at(theta), error = function(e) { ok <<- FALSE; NULL })
  if (!ok || is.null(var_j) || anyNA(var_j)) return(NULL)

  h <- 1e-4
  shares <- vapply(seq_along(n_theta), function(k) {
    idx <- which(term_of_theta == k)
    up <- theta; up[idx] <- theta[idx] * sqrt(1 + h)
    dn <- theta; dn[idx] <- theta[idx] * sqrt(1 - h)
    d <- tryCatch((unsc_at(up) - unsc_at(dn)) / (2 * h),
                  error = function(e) { ok <<- FALSE; rep(NA_real_, length(var_j)) })
    # Rounding can push a zero derivative (a singular term) slightly negative.
    pmax(s2 * d, 0)
  }, numeric(length(var_j)))
  if (!ok || anyNA(shares)) return(NULL)
  if (!is.matrix(shares)) shares <- matrix(shares, nrow = length(var_j))

  # Euler closes the decomposition: whatever the random-effect terms do not
  # account for is the residual's share.
  residual <- pmax(var_j - rowSums(shares), 0)
  cbind(shares, residual)
}

#' Containment degrees of freedom for a Gaussian mixed-model fixed effect
#'
#' Internal helper. Returns between-within (containment) denominator degrees of
#' freedom for each fixed-effect column of a Gaussian \code{lmerMod}: a column
#' absorbed by a random-effect term is tested against that term's units minus the
#' columns it absorbs, a column absorbed by none against \eqn{n} minus the
#' random-effect levels. A column counts as absorbed when, within every level of
#' the grouping factor, it is a linear combination of that term's random-effect
#' covariates -- constant within the group for a random intercept, any
#' group-specific linear function of time for a random slope on time.
#'
#' Where several terms absorb a column the smallest applies, taken over the terms
#' that materially contribute to that coefficient's variance
#' (\code{maihda_variance_shares}); a term whose variance component is estimated
#' at essentially zero cannot limit precision. That filter can narrow the set but
#' never empty it, so a singular fit keeps its stratum degrees of freedom.
#'
#' The per-source degrees of freedom are deliberately not Satterthwaite-combined:
#' in the balanced one-way case the stratum and residual shares of a
#' stratum-level contrast come from the same mean square, so combining them as
#' independent chi-squares inflates the result several-fold. Cross-checked
#' against \pkg{pbkrtest} in \code{tests/testthat/test-fixed-effect-df.R};
#' \pkg{pbkrtest} is a suggested package and those checks skip without it.
#'
#' @param model A fitted model. \code{NULL} for anything that is not a Gaussian
#'   \code{lmerMod}.
#' @return A named numeric vector of degrees of freedom, or \code{NULL}.
#' @keywords internal
maihda_containment_df <- function(model) {
  if (!inherits(model, "lmerMod") || inherits(model, "glmerMod") ||
      inherits(model, "nlmerMod")) {
    return(NULL)
  }

  X <- tryCatch(lme4::getME(model, "X"), error = function(e) NULL)
  fl <- tryCatch(lme4::getME(model, "flist"), error = function(e) NULL)
  re_list <- maihda_lme4_block_columns(model)
  if (is.null(X) || is.null(fl) || is.null(re_list) ||
      !ncol(X) || !length(fl) || !length(re_list)) {
    return(NULL)
  }
  # One matrix per random-effect TERM, in the order flist's "assign" attribute maps to
  # grouping factors (several terms may share one factor; maihda_lme4_block_columns()).
  assign_g <- attr(fl, "assign")
  if (is.null(assign_g) || length(assign_g) != length(re_list)) return(NULL)

  n <- nrow(X)
  p <- ncol(X)
  if (n <= p) return(NULL)

  n_levels <- vapply(fl, function(g) nlevels(droplevels(as.factor(g))), 1L)
  # Terms sharing a grouping factor (e.g. an uncorrelated (1 | s) + (0 + t | s)
  # pair) are pooled, so the factor's units are not counted twice.
  absorbed <- lapply(seq_along(fl), function(i) rep(FALSE, p))
  for (k in seq_along(re_list)) {
    i <- assign_g[k]
    re_k <- as.matrix(re_list[[k]])
    if (!nrow(re_k) || !ncol(re_k)) next
    absorbed[[i]] <- absorbed[[i]] | maihda_contained_in_re(X, fl[[i]], re_k)
  }

  any_absorbed <- Reduce(`|`, absorbed)
  df_group <- pmax(n_levels - vapply(absorbed, sum, 1L), 1)
  df_residual <- max(n - sum(n_levels) - sum(!any_absorbed), 1)

  # A grouping factor is only allowed to cap a column's degrees of freedom when
  # it actually contributes to that column's variance. Below this share of the
  # coefficient's total variance a source moves its standard error by less than
  # 0.05%, so it cannot be what limits the estimate's precision.
  share_tol <- 1e-3
  shares <- maihda_variance_shares(model)
  material <- if (is.null(shares) || nrow(shares) != p ||
                  ncol(shares) != length(re_list) + 1L) {
    lapply(seq_along(fl), function(i) rep(TRUE, p))
  } else {
    total <- rowSums(shares)
    lapply(seq_along(fl), function(i) {
      cols <- which(assign_g == i)
      g_share <- rowSums(shares[, cols, drop = FALSE])
      !is.finite(total) | total <= 0 | g_share > share_tol * total
    })
  }

  df <- vapply(seq_len(p), function(j) {
    absorbs <- vapply(absorbed, function(a) a[j], logical(1))
    if (!any(absorbs)) return(df_residual)
    keep <- absorbs & vapply(material, function(m) m[j], logical(1))
    # Narrowing the capping set must never empty it. When every grouping that
    # absorbs the term is immaterial -- a singular canonical fit, whose stratum
    # variance is estimated at exactly zero -- falling through to the residual
    # would hand a stratum-level term all of n on the strength of a boundary
    # estimate. Keep the structural minimum in that case.
    if (!any(keep)) keep <- absorbs
    min(df_group[keep])
  }, numeric(1))

  df <- pmax(df, 1)
  names(df) <- colnames(X)
  df
}
