# ---- glmer fits of an outcome with a unit --------------------------------------------------

# The factor by which the link function of `family` multiplies its value when the mean is
# multiplied by `k`: k under the identity, 1 / k under an inverse link, 1 / k^2 under 1/mu^2. NA
# for a link that is no power of the mean, such as the log, which adds to its value instead.
maihda_link_factor <- function(family, k) {
  mu <- c(0.5, 1, 2, 5)
  ratio <- tryCatch(family$linkfun(k * mu) / family$linkfun(mu),
                    error = function(e) NA_real_, warning = function(w) NA_real_)
  constant <- all(is.finite(ratio)) && all(ratio > 0) &&
    diff(range(ratio)) <= 1e-8 * ratio[2L]
  if (constant) ratio[2L] else NA_real_
}

# `expr`, the right-hand side of a formula, with every offset() term divided by the number
# `unit`. An offset() inside a function call or a random-effect term is no offset of the model.
maihda_divide_offsets <- function(expr, unit) {
  if (!is.call(expr)) {
    return(expr)
  }
  if (identical(expr[[1L]], quote(offset))) {
    expr[[2L]] <- maihda_divide_term(expr[[2L]], unit)
  } else if (as.character(expr[[1L]])[1L] %in%
             c("+", "-", "*", ":", "/", "^", "%in%", "(")) {
    for (i in seq_along(expr)[-1L]) {
      expr[[i]] <- maihda_divide_offsets(expr[[i]], unit)
    }
  }
  expr
}

# The call that divides the expression `term` by the number `unit`.
maihda_divide_term <- function(term, unit) {
  call("/", call("(", term), unit)
}

# `start`, starting values as glmer() takes them, multiplied by `factor`: its variance
# parameters, a bare vector or the elements `theta` and `par`, and its fixed effects, `fixef` or
# `beta`. A correlation, which cs() and ar1() blocks hold among their parameters and whose lower
# bound (`lower`, one per parameter) is a negative number, stays as it is. NULL for values glmer()
# does not take.
maihda_scale_start <- function(start, factor, lower) {
  parameters <- function(x) {
    if (length(x) != length(lower)) {
      stop("not one value per parameter")
    }
    x * ifelse(is.finite(lower) & lower < 0, 1, factor)
  }
  tryCatch({
    if (is.numeric(start)) {
      return(parameters(start))
    }
    if (!is.list(start) || !all(names(start) %in% c("theta", "par", "fixef", "beta")) ||
        length(names(start)) != length(start)) {
      return(NULL)
    }
    for (part in names(start)) {
      start[[part]] <- if (part %in% c("theta", "par")) {
        parameters(start[[part]])
      } else {
        start[[part]] * factor
      }
    }
    start
  }, error = function(e) NULL)
}

# What the fit of `fit_call`, a call to glmer() evaluated in `fit_env`, to its outcome divided by
# the mean of its size over the fitted rows takes: `call`, that call, with the offsets and the
# starting values of the fit in the same unit; `given`, the call as it stands with its arguments
# under their full names; `parts`, what lme4::glFormula() makes of it; `lower`, the bounds of its
# variance parameters; `link`, the unit of the linear predictor (maihda_link_factor()); and
# `control`, its control. NULL where the unit of the outcome does not reach the fit or cannot be
# taken out of it: a family without a dispersion; an inverse Gaussian or a Gaussian one where lme4
# holds the dispersion at 1 (maihda_glmer_estimates_dispersion()), as its best fit follows the
# unit there; a link that is no power of the mean; an outcome with a mean of 1; and a call lme4
# stops on.
maihda_outcome_unit <- function(fit_call, fit_env) {
  family <- fit_call$family
  if (!identical(fit_call[[1L]], quote(lme4::glmer)) ||
      !family$family %in% c("Gamma", "inverse.gaussian", "gaussian") ||
      is.na(maihda_link_factor(family, 2))) {
    return(NULL)
  }
  tryCatch({
    given <- match.call(lme4::glmer, fit_call)
    # glmer() takes a control made by lmerControl() too, which sets nothing that is read here.
    control <- eval(given$control, fit_env)
    if (!inherits(control, "glmerControl")) {
      control <- lme4::glmerControl()
    }
    if (family$family != "Gamma" && !maihda_glmer_estimates_dispersion(family, control)) {
      return(NULL)
    }
    parts_call <- given
    parts_call[[1L]] <- quote(lme4::glFormula)
    parts <- suppressMessages(suppressWarnings(eval(parts_call, fit_env)))
    unit <- mean(abs(as.numeric(stats::model.response(parts$fr))))
    if (!is.finite(unit) || unit <= 0 || abs(unit - 1) <= sqrt(.Machine$double.eps)) {
      return(NULL)
    }
    link <- maihda_link_factor(family, unit)
    if (is.na(link)) {
      return(NULL)
    }
    lower <- unname(parts$reTrms$lower)
    call <- given
    outcome <- given$formula[[2L]]
    if (!"." %in% all.names(given$formula[[3L]])) {
      call$formula[[2L]] <- maihda_divide_term(outcome, unit)
    } else if (is.name(outcome)) {
      # lme4 reads what a `.` stands for off the columns of the model frame, all but the one with
      # the outcome's own name.
      column <- as.character(outcome)
      call$data <- call("[[<-", given$data, column,
                        value = maihda_divide_term(call("[[", given$data, column), unit))
    } else {
      return(NULL)
    }
    call$formula[[3L]] <- maihda_divide_offsets(given$formula[[3L]], link)
    for (arg in intersect(c("offset", "etastart", "mustart"), names(given))) {
      if (is.numeric(eval(given[[arg]], fit_env))) {
        call[[arg]] <- maihda_divide_term(given[[arg]], if (arg == "mustart") unit else link)
      }
    }
    start <- eval(given$start, fit_env)
    if (!is.null(start)) {
      start <- maihda_scale_start(start, 1 / link, lower)
      if (is.null(start)) {
        return(NULL)
      }
      call$start <- start
    }
    list(call = call, given = given, parts = parts, lower = lower, link = link,
         control = control)
  }, error = maihda_no_refit)
}

# Whether lme4 came to the end of its evaluation of the glmer fit `model`. From 2.1-0 on lme4
# iterates the dispersion of a model with one together with its least squares, and gives no error
# where these fail: the criterion is 1e10 then, or the dispersion is one met on the way, which is
# not the residual deviance over its degrees of freedom.
maihda_glmer_evaluated <- function(model) {
  if (!isTRUE(model@devcomp$cmp[["dev"]] < 1e10)) {
    return(FALSE)
  }
  if (maihda_glmer_dispersion_fixed(model)) {
    return(TRUE)
  }
  freedom <- sum(maihda_fit_rows_weights(model)) -
    max(model@devcomp$dims[["qEff"]], 0, na.rm = TRUE)
  isTRUE(abs(stats::sigma(model)^2 * freedom / model@devcomp$cmp[["drsum"]] - 1) <= 0.05)
}

# lme4's own evaluation of the outcome as it is given at the estimates of `made`, the fit by the
# call of `scaled` (maihda_outcome_unit()): the same model with its random-effect standard
# deviations and fixed effects in the unit of the data, as a merMod with the call of `made`. The
# evaluation starts from a penalised least-squares fit with the random-effect standard deviations
# `theta`, given in the unit of `made`, and that fit from the linear predictor of `made`.
maihda_outcome_unit_at <- function(made, scaled, theta) {
  link <- scaled$link
  parts <- scaled$parts
  nAGQ <- made@devcomp$dims[["nAGQ"]]
  frame <- parts$fr
  # lme4 adds the offset to a starting linear predictor.
  frame[["(etastart)"]] <- (made@resp$eta - made@resp$offset) * link
  reTrms <- parts$reTrms
  reTrms$theta <- theta * link
  # lme4 before 2.0 reads from the control whether the function is that of the first stage.
  control <- scaled$control
  control$nAGQ0initStep <- TRUE
  # The function looks lme4's own helpers up from where it was made.
  deviance <- do.call(lme4::mkGlmerDevfun,
                      list(fr = frame, X = parts$X, reTrms = reTrms, family = parts$family,
                           nAGQ = 0L, control = control),
                      envir = new.env(parent = asNamespace("lme4")))
  par <- maihda_scale_start(maihda_lme4_parameters(made), link, scaled$lower)
  if (nAGQ > 0L) {
    deviance <- lme4::updateGlmerDevfun(deviance, reTrms, nAGQ = nAGQ)
    par <- c(par, unname(made@beta) * link)
  }
  rho <- environment(deviance)
  rho$nAGQ <- nAGQ
  # An evaluation adds the fixed effects to the offset. A copy of it is put back.
  offset <- rho$resp$offset + 0
  value <- deviance(par)
  rho$resp$setOffset(offset)
  lme4::mkMerMod(rho, list(par = par, fval = value, conv = 0L), parts$reTrms, parts$fr,
                 made@call)
}

# The fit `made`, by the call of `scaled` (maihda_outcome_unit()), as the fit of the outcome as it
# is given (maihda_outcome_unit_at()). What lme4 recorded of the optimisation is that of `made`,
# the derivatives, which its standard errors come from, in the parameters of the data. The call
# is the one the data's own model was asked for with, its `start` that of the last refit as in any
# other fit. NULL where lme4 cannot evaluate the model there, or ends at another linear predictor
# than that of `made`: the two are then not one fit.
maihda_outcome_unit_carry <- function(made, scaled) {
  link <- scaled$link
  # lme4 ends its least squares where a step changes their penalised sum by less than `tolPwrss` of
  # it, which leaves the linear predictor open by about the root of that in level-1 standard
  # deviations (root mean square). Two such ends of one fit can lie 45 roots apart, in a large
  # model under the identity link, and most lie within 5.
  same <- function(model) {
    step <- model@resp$sqrtXwt * (model@resp$eta - made@resp$eta * link) / stats::sigma(model)
    maihda_glmer_evaluated(model) &&
      isTRUE(sqrt(mean(step^2)) <= 50 * sqrt(scaled$control$tolPwrss))
  }
  # The least squares can fail from lme4's own start and not from one without random effects.
  model <- NULL
  own_start <- scaled$parts$reTrms$theta
  for (theta in list(own_start, 0 * own_start)) {
    at <- tryCatch(maihda_outcome_unit_at(made, scaled, theta), error = maihda_no_refit)
    if (!is.null(at) && same(at)) {
      model <- at
      break
    }
  }
  if (is.null(model)) {
    return(NULL)
  }

  call <- made@call
  call$formula <- scaled$parts$formula
  for (arg in intersect(c("data", "offset", "etastart", "mustart"), names(scaled$given))) {
    call[[arg]] <- scaled$given[[arg]]
  }
  if (!is.null(call$start)) {
    call$start <- if (identical(call$start, scaled$call$start)) {
      scaled$given$start
    } else {
      maihda_scale_start(call$start, link, scaled$lower)
    }
  }
  model@call <- call
  record <- made@optinfo
  record$val <- model@optinfo$val
  scale <- maihda_scale_start(rep(1, length(scaled$lower)), link, scaled$lower)
  scale <- c(scale, rep(link, length(record$val) - length(scale)))
  if (length(record$derivs$gradient) == length(scale)) {
    record$derivs$gradient <- record$derivs$gradient / scale
    record$derivs$Hessian <- record$derivs$Hessian / outer(scale, scale)
  }
  model@optinfo <- record
  model
}

# The fit of `fit_call`, a call to an lme4 function evaluated in `fit_env`, by `run`, a function
# of such a call that returns a value / conditions pair. A Gamma, an inverse Gaussian or a
# non-identity Gaussian model whose fit depends on the unit of the outcome is fitted to the
# outcome divided by its mean (maihda_outcome_unit()) and returned as the fit of the outcome as
# given (maihda_outcome_unit_carry()), with the fit it was made from as `made`; any other model as
# the call stands. So is one that lme4 cannot fit to the divided outcome, or whose fit it cannot
# evaluate in the outcome's unit, with a warning that the fit can be far from the best.
#
# glmer holds the random-effect standard deviations of these models (theta) on the scale of the
# link, in the unit the outcome gives that scale: 1 / outcome under the inverse link, the
# outcome's own under the identity, none under the log. It makes its first penalised
# least-squares fit with every one of them at 1, whatever its `start`, and takes its first steps,
# its derivatives and its convergence checks in the same numbers, which are thousands of level-1
# standard deviations for one unit of the outcome and a thousandth of one for another.
maihda_fit_outcome_unit <- function(fit_call, fit_env, run) {
  scaled <- maihda_outcome_unit(fit_call, fit_env)
  if (is.null(scaled)) {
    return(run(fit_call))
  }
  attempt <- function(expr) {
    tryCatch(suppressMessages(suppressWarnings(expr)), error = maihda_no_refit)
  }
  made <- attempt(run(scaled$call))
  if (is.null(made) || !maihda_glmer_evaluated(made$value)) {
    stood <- run(fit_call)
    warning("lme4 could not fit this model to the outcome divided by its mean, the scale its ",
            "starting values and steps suit. The fit returned is that to the outcome as it ",
            "stands, which can be far from the best one.", call. = FALSE)
    return(stood)
  }
  value <- attempt(maihda_outcome_unit_carry(made$value, scaled))
  if (is.null(value)) {
    warning("lme4 cannot evaluate the best fit of this model in the unit of the outcome: it ",
            "finds another one there, which can be far from the best, or stops with an error. ",
            "Fit the model to the outcome divided by its mean instead.", call. = FALSE)
    return(run(fit_call))
  }
  list(value = value, conditions = made$conditions, made = made$value)
}
