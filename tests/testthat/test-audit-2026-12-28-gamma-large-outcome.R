# 2026-12-28: glmer models of a Gamma, an inverse Gaussian or a non-identity Gaussian outcome,
# fitted to an outcome far from 1. Their random-effect standard deviations are on the scale of the
# link, in 1 / outcome under Gamma()'s own link, and lme4 starts every one of them at 1 and steps
# in the same numbers. For an outcome with a mean of 30,000 that is about 150,000 level-1 standard
# deviations. Models with two random-effect blocks, growth models and now and then one with a
# random slope ended 58 to 148 above the best fit in -2 log-likelihood, recorded as converged, or
# stopped with an error; the same outcome divided by its mean was fitted right.
#
# The user's decision: fit_maihda() fits such a model to the outcome divided by its mean and gives
# the estimates back in the unit of the data, and its convergence record is that of the fit so
# made. A Gamma model is fitted so under every lme4, the other two families under lme4 2.1-0 or
# later, which estimates their dispersion: where it is held at 1 the best fit follows the unit.
# Where lme4 cannot fit the divided outcome, or cannot evaluate that fit in the outcome's unit, the
# model is fitted to the outcome as it stands and a warning says that the fit can be far off.
#
# An outcome times a power of two is the same outcome in another unit without any rounding.
# Divided by its mean it is the same number to the last bit, and so is all that is computed from
# it. That is why identical() can compare the fits below, wherever an optimiser stops and on every
# machine.
#
# The data hold no random numbers and lme4 draws none, so this file leaves the stream the later
# test files read as it found it (see setup-seed.R).

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# The first lme4 that estimates the dispersion of the inverse Gaussian and Gaussian models.
estimates_dispersion <- utils::packageVersion("lme4") >= "2.1-0"

units <- c(2^-10, 2^15)

# `n` rows of level-1 variation with a mean of 1 and a CV of `cv`, in an order that follows
# nothing.
noise <- function(n, cv = 0.2) {
  stats::qgamma((seq_len(n) * (sqrt(5) - 1) / 2) %% 1, shape = 1 / cv^2, rate = 1 / cv^2)
}
strata <- c(0.72, 1.25, 0.94, 1.40, 0.81, 1.08, 0.66, 1.16, 1.02)

# Nine strata of `rows` rows, the outcome's mean about 1 and that of the case weights 1.
one_block <- function(cv = 0.2, rows = 6) {
  d <- expand.grid(i = seq_len(rows), stratum = factor(1:9))
  d$y <- strata[d$stratum] * noise(nrow(d), cv)
  d$x <- (seq_len(nrow(d)) * sqrt(2)) %% 1
  d$case_weight <- rep(c(0.5, 1, 1.5), 3 * rows)
  d
}

# 216 rows of nine strata crossed with six sites, the outcome's mean about 1.
two_blocks <- function() {
  d <- expand.grid(i = 1:4, stratum = factor(1:9), site = factor(1:6))
  d$y <- strata[d$stratum] * c(0.90, 1.12, 1.03, 0.85, 1.06, 0.98)[d$site] * noise(nrow(d))
  d$x <- (seq_len(nrow(d)) * sqrt(2)) %% 1
  d
}

# The unit of the linear predictor for an outcome in units of `unit`, by hand.
link_unit <- function(family, unit) {
  switch(family$link, identity = unit, inverse = 1 / unit, "1/mu^2" = 1 / unit^2)
}

# The parts of `fit` that have the unit of the linear predictor, without it, and its record.
unit_free <- function(fit, link) {
  model <- fit$model
  list(theta = unname(lme4::getME(model, "theta")) / link,
       beta = unname(lme4::fixef(model)) / link,
       spherical = unname(lme4::getME(model, "u")),
       vcov = unname(as.matrix(stats::vcov(model))) / link^2,
       record = fit$diagnostics[c("singular", "converged", "messages")])
}

# That `a` and `b`, two results of unit_free(), are of one fit in two units. lme4 solves a Gamma
# model in the same steps in every unit. For the other two families it starts from a dispersion
# of 1 in the unit of the data and ends at the same place up to the tolerance it stops at.
expect_same_parts <- function(a, b, family, info) {
  if (family$family == "Gamma") {
    expect_identical(a, b, info = info)
  } else {
    expect_identical(a[c("theta", "record")], b[c("theta", "record")], info = info)
    for (part in c("beta", "spherical")) {
      expect_lt(max(abs(a[[part]] - b[[part]])) / max(abs(b[[part]])), 1e-3,
                label = paste(info, part))
    }
  }
}

# -2 log-likelihood of `model` less what the unit of its outcome adds.
criterion <- function(model, unit) {
  -2 * as.numeric(stats::logLik(model)) - 2 * stats::nobs(model) * log(unit)
}

# An optimiser that returns its start, so that a fit costs next to nothing and is where it began.
keep <- function(fn, par, lower, upper, control = list(), ...) {
  list(par = par, fval = fn(par), conv = 0L, message = "start kept")
}
keep_control <- lme4::glmerControl(optimizer = keep, boundary.tol = 0, calc.derivs = FALSE)

# The families and links of these models whose fits do not depend on the unit under this lme4.
rescaled <- c(list(stats::Gamma("inverse"), stats::Gamma("identity")),
              if (estimates_dispersion) {
                list(stats::inverse.gaussian("1/mu^2"), stats::inverse.gaussian("identity"),
                     stats::gaussian("inverse"))
              })

test_that("lme4 starts at 1 and steps in units of the outcome divided by its mean", {
  d <- one_block()
  z <- d$y
  for (family in rescaled) {
    for (nAGQ in if (family$family == "Gamma") 0:1 else 1) {
      fits <- lapply(units, function(unit) {
        d$y <- unit * z
        quiet(fit_maihda(y ~ x + (1 | stratum), d, engine = "lme4", family = family,
                         nAGQ = nAGQ, control = keep_control))
      })
      info <- paste(family$family, family$link, "nAGQ", nAGQ)
      free <- Map(function(fit, unit) unit_free(fit, link_unit(family, unit)), fits, units)
      # lme4's start of 1 for an outcome with a mean of 1, by hand.
      expect_lt(abs(free[[1]]$theta / link_unit(family, mean(z)) - 1), 1e-12, label = info)
      expect_same_parts(free[[2]], free[[1]], family, info)
    }
  }
})

# That `fit`, by fit_maihda(), is the fit lme4::glmer() makes of `args`, the same arguments, from
# the estimates of `fit` by the optimiser that returns its start: the model of the data at the
# same place.
expect_own_fit <- function(fit, args, data, info) {
  model <- fit$model
  start <- list(theta = unname(lme4::getME(model, "theta")))
  if (model@devcomp$dims[["nAGQ"]] > 0) {
    start$fixef <- unname(lme4::fixef(model))
  }
  args$start <- start
  args$control <- keep_control
  own <- quiet(eval(as.call(c(list(quote(lme4::glmer)), args)), list(d = data)))
  near <- function(part, tolerance) {
    a <- part(model)
    b <- part(own)
    expect_lt(max(abs(a - b)) / max(abs(b)), tolerance, label = info)
  }
  expect_identical(names(lme4::fixef(model)), names(lme4::fixef(own)), info = info)
  expect_identical(lapply(model@frame, as.vector), lapply(own@frame, as.vector), info = info)
  expect_identical(model@devcomp$dims, own@devcomp$dims, info = info)
  expect_identical(lme4::getME(model, "offset"), lme4::getME(own, "offset"), info = info)
  expect_identical(model@optinfo$val, unlist(start, use.names = FALSE), info = info)
  near(lme4::fixef, 1e-3)
  near(stats::fitted, 1e-3)
  near(function(m) as.matrix(lme4::ranef(m)$stratum), 1e-2)
  near(stats::logLik, 1e-4)
  near(function(m) as.matrix(stats::vcov(m)), 1e-2)
  near(stats::sigma, 1e-3)
}

test_that("the fit given back is lme4's own fit of the outcome as it stands at the same place", {
  d <- one_block()
  d$y <- 20 * d$y
  for (family in rescaled) {
    for (nAGQ in if (family$family == "Gamma") 0:1 else 1) {
      args <- list(formula = y ~ x + (1 | stratum), data = quote(d), family = family,
                   nAGQ = nAGQ)
      fit <- quiet(eval(as.call(c(list(quote(fit_maihda)), args, engine = "lme4",
                                  control = quote(keep_control)))))
      expect_own_fit(fit, args, d, paste(family$family, family$link, "nAGQ", nAGQ))
    }
  }
})

test_that("offsets, weights and starting values take part in the unit of the data", {
  z <- one_block()$y
  # The data for an outcome in units of `unit`, and what else has a unit in the calls below.
  in_unit <- function(unit) {
    d <- one_block()
    d$y <- unit * z
    d$cents <- 128 * d$y
    d$shift <- unit * 0.2 * d$x
    d$near <- unit * (1 + 0.3 * d$x)
    d
  }
  identity <- stats::Gamma("identity")
  asked <- list(
    "an offset and weights" = list(formula = y ~ x + (1 | stratum), nAGQ = 0, family = identity,
                                   offset = quote(shift), weights = quote(case_weight)),
    "offset() terms of a transformed outcome" = list(
      formula = I(cents / 128) ~ offset(shift / 4) + x + (offset(3 * shift / 4) + (1 | stratum)),
      nAGQ = 0, family = identity, etastart = quote(near)),
    "a starting mean" = list(formula = y ~ x + (1 | stratum), nAGQ = 0,
                             family = stats::Gamma("inverse"), mustart = quote(near)),
    "all other columns" = list(
      formula = y ~ . - case_weight - i - stratum - cents - shift - near + (1 | stratum), nAGQ = 0,
      family = identity),
    "a start" = list(formula = y ~ x + (1 | stratum), nAGQ = 1, family = identity),
    "a bare start and a control for lmer" = list(formula = y ~ x + (1 | stratum), nAGQ = 0,
                                                 family = identity))
  # The start of theta, as a share of the outcome's unit: the user's, or lme4's of 1 for an
  # outcome with a mean of 1.
  theta <- c(mean(z), mean(z), 1 / mean(z), mean(z), 0.3, 0.4)
  for (k in seq_along(asked)) {
    info <- names(asked)[k]
    args <- c(asked[[k]], list(data = quote(d)))
    fits <- lapply(units, function(unit) {
      d <- in_unit(unit)
      control <- keep_control
      start <- NULL
      if (info == "a start") {
        control$nAGQ0initStep <- FALSE
        start <- list(theta = theta[k] * unit, fixef = c(1, 0.125) * unit)
      } else if (info == "a bare start and a control for lmer") {
        control <- lme4::lmerControl(optimizer = keep, boundary.tol = 0, calc.derivs = FALSE)
        start <- theta[k] * unit
      }
      call <- as.call(c(list(quote(fit_maihda)), args, engine = "lme4", control = quote(control),
                        if (!is.null(start)) list(start = quote(start))))
      quiet(eval(call))
    })
    free <- Map(function(fit, unit) unit_free(fit, link_unit(asked[[k]]$family, unit)), fits,
                units)
    expect_identical(free[[2]], free[[1]], info = info)
    expect_lt(abs(free[[1]]$theta / theta[k] - 1), 1e-12, label = info)
    expect_own_fit(fits[[2]], args, in_unit(units[2]), info)
  }
})

test_that("rows without an outcome are no part of the fit, their places kept or not", {
  # Under na.exclude, weights(), fitted() and the like hold an NA for each row left out.
  d <- one_block()
  z <- d$y
  for (family in rescaled) {
    info <- paste(family$family, family$link)
    free <- lapply(units, function(unit) {
      d$y <- unit * z
      d$y[c(7, 30)] <- NA
      fits <- lapply(list(stats::na.omit, stats::na.exclude), function(leave_out) {
        quiet(fit_maihda(y ~ x + (1 | stratum), d, engine = "lme4", family = family,
                         na.action = leave_out, control = keep_control))
      })
      expect_length(stats::fitted(fits[[1]]$model), nrow(d) - 2)
      expect_length(stats::fitted(fits[[2]]$model), nrow(d))
      free <- lapply(fits, unit_free, link = link_unit(family, unit))
      expect_identical(free[[2]], free[[1]], info = info)
      free[[2]]
    })
    expect_same_parts(free[[2]], free[[1]], family, info)
  }
})

test_that("the call of the fit is the one that was asked for", {
  d <- one_block()
  d$y <- 2^10 * d$y
  d$a <- 2^10 * 0.1 * d$x
  fit <- quiet(fit_maihda(y ~ x + offset(a) + (1 | stratum), d, engine = "lme4",
                          family = stats::Gamma("identity"), nAGQ = 0))
  expect_equal(stats::formula(fit$model), y ~ x + offset(a) + (1 | stratum),
               ignore_attr = TRUE)
  expect_equal(fit$model@call$formula, y ~ x + offset(a) + (1 | stratum), ignore_attr = TRUE)
  expect_identical(fit$model@call$data, quote(data))
  expect_null(fit$model@call$start)
  expect_identical(names(fit$model@frame), c("y", "x", "offset(a)", "stratum"))
  expect_identical(as.vector(stats::model.response(fit$model@frame)), d$y)
  expect_true(any(grepl("Formula: y ~ x + offset(a) + (1 | stratum)",
                        utils::capture.output(print(fit)), fixed = TRUE)))
  # Starting values of the user's own stay in the call in the unit they were given in.
  start <- list(theta = 300, fixef = c(1000, 100))
  own <- quiet(fit_maihda(y ~ x + (1 | stratum), d, engine = "lme4", start = start,
                          family = stats::Gamma("identity"), control = keep_control))$model
  of_call <- function(model, arg) {
    eval(model@call[[arg]], environment(stats::formula(model)))
  }
  expect_identical(of_call(own, "start"), start)
  # So do an offset and a starting mean, and the data where the formula has a `.`.
  own <- quiet(fit_maihda(y ~ x + (1 | stratum), d, engine = "lme4", offset = a, mustart = y,
                          family = stats::Gamma("identity"), nAGQ = 0,
                          control = keep_control))$model
  expect_identical(as.vector(of_call(own, "offset")), d$a)
  expect_identical(as.vector(of_call(own, "mustart")), d$y)
  own <- quiet(fit_maihda(y ~ . - stratum + (1 | stratum), d[c("y", "x", "stratum")],
                          engine = "lme4", family = stats::Gamma("identity"), nAGQ = 0,
                          control = keep_control))$model
  expect_lt(abs(lme4::getME(own, "theta") / mean(d$y) - 1), 1e-12)
  expect_identical(own@call$data, quote(data))
  # The package refits some models from estimates of its own, which stay in the call as `start`.
  env <- list2env(list(data = d), parent = asNamespace("MAIHDA"))
  call <- quote(lme4::glmer(formula = y ~ x + (1 | stratum), data = data))
  call$family <- stats::Gamma("inverse")
  call$control <- keep_control
  refit <- function(call) {
    call$start <- list(theta = 0.25, fixef = c(1, 0.02))
    list(value = eval(call, env), conditions = list())
  }
  start <- quiet(maihda_fit_outcome_unit(call, env, refit))$value@call$start
  expect_identical(names(start), c("theta", "fixef"))
  expect_lt(max(abs(unlist(start) * mean(d$y) / c(0.25, 1, 0.02) - 1)), 1e-12)
})

test_that("the convergence record is that of the fit to the outcome divided by its mean", {
  # An optimiser that stops near the best fit of an outcome with a mean of 1, where lme4's
  # gradient check fails.
  beside <- function(fn, par, lower, upper, control = list(), ...) {
    par[] <- c(0.3, 1.05, 0.02)[seq_along(par)]
    list(par = par, fval = fn(par), conv = 0L, message = "stopped there")
  }
  d <- one_block()
  z <- d$y
  at <- c(1 / mean(z), units)
  fits <- lapply(at, function(unit) {
    d$y <- unit * z
    quiet(fit_maihda(y ~ x + (1 | stratum), d, engine = "lme4", family = stats::Gamma(),
                     control = lme4::glmerControl(optimizer = beside, boundary.tol = 0)))
  })
  said <- lapply(fits, function(fit) fit$diagnostics$messages)
  size <- function(text) as.numeric(sub(".*max.grad. = ([0-9.e+-]+) .*", "\\1", text[1]))
  for (k in seq_along(fits)) {
    expect_false(fits[[k]]$diagnostics$converged)
    expect_match(said[[k]][1], "failed to converge with max|grad|", fixed = TRUE)
    # lme4's number for the outcome with a mean of 1.
    expect_lt(abs(size(said[[k]]) / size(said[[1]]) - 1), 1e-3)
  }
  expect_identical(said[[3]], said[[2]])
  # The derivatives and the standard errors, which come from them, are in the unit of the data.
  slope <- vapply(fits, function(fit) fit$model@optinfo$derivs$gradient, numeric(3))
  expect_lt(max(abs(slope %*% diag(1 / at) / (slope[, 1] / at[1]) - 1)), 1e-3)
  se <- vapply(fits, function(fit) sqrt(diag(as.matrix(stats::vcov(fit$model)))), numeric(2))
  expect_lt(max(abs(se %*% diag(at) / (se[, 1] * at[1]) - 1)), 1e-3)
})

test_that("a fit stopped at a zero variance has the same record in every unit", {
  # The intercepts' SD at zero beside their covariance with the slopes. The likelihood rises off
  # that bound, which the record shows by steps of theta.
  d <- one_block()
  z <- d$y
  traps <- lapply(units, function(unit) {
    d$y <- unit * z
    fit <- quiet(fit_maihda(y ~ x + (1 + x | stratum), d, engine = "lme4", family = stats::Gamma(),
                            start = list(theta = c(0, 0.1, 0.05) / unit, fixef = c(1, 0.02) / unit),
                            control = keep_control))
    expect_false(fit$diagnostics$converged)
    fit$diagnostics$boundary_traps
  })
  expect_identical(traps[[2]], traps[[1]])
  expect_gt(traps[[1]]$drop, 1)
})

test_that("lme4's message about a singular fit is passed on where the record has one", {
  heard <- function(expr) {
    messages <- character(0)
    value <- withCallingHandlers(expr, message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    }, warning = function(w) invokeRestart("muffleWarning"))
    list(value = value, singular = any(grepl("boundary (singular)", messages, fixed = TRUE)))
  }
  # Level-1 SDs of 0.02 of the mean: a stratum SD of 5e-5 of it is 0.0025 of them, no boundary,
  # and below the 1e-4 of lme4's test for an outcome with a mean of 1. One of 1e-8 is a boundary.
  d <- one_block(cv = 0.02)
  mean <- mean(d$y)
  d$y <- 2^10 * d$y
  for (share in c(5e-5, 1e-8)) {
    fit <- heard(fit_maihda(y ~ 1 + (1 | stratum), d, engine = "lme4", nAGQ = 0,
                            family = stats::Gamma("identity"), start = share * 2^10 * mean,
                            control = lme4::glmerControl(optimizer = keep, boundary.tol = 0)))
    expect_lt(abs(lme4::getME(fit$value$model, "theta") / (share * 2^10 * mean) - 1), 1e-12)
    expect_identical(fit$value$diagnostics$singular, share < 1e-6)
    expect_identical(fit$singular, share < 1e-6)
    expect_identical(fit$value$diagnostics$messages, character(0))
  }
})

test_that("a model lme4 cannot fit to the divided outcome is fitted to the outcome as it stands", {
  d <- one_block()
  d$y <- 2^10 * d$y
  # lme4 warns of the units of this covariate before its optimiser starts.
  d$far <- 1e6 * rev(d$x)
  # The fit by an optimiser that does as `fails` says unless the outcome's mean is far from 1, and
  # what is heard of it.
  said <- character(0)
  fit <- function(fails) {
    optimizer <- function(fn, par, lower, upper, control = list(), ...) {
      if (mean(environment(fn)$resp$y) < 2) {
        warning("heard from the divided outcome")
        return(fails(par))
      }
      list(par = par, fval = fn(par), conv = 0L, message = "start kept")
    }
    said <<- character(0)
    withCallingHandlers(
      fit_maihda(y ~ x + far + (1 | stratum), d, engine = "lme4", nAGQ = 0,
                 family = stats::Gamma("identity"),
                 control = lme4::glmerControl(optimizer = optimizer, boundary.tol = 0,
                                              calc.derivs = FALSE)),
      warning = function(w) {
        said <<- c(said, conditionMessage(w))
        invokeRestart("muffleWarning")
      }, message = function(m) invokeRestart("muffleMessage"))
  }
  stops <- function(par) stop("no")
  loses <- function(par) list(par = par * NaN, fval = NaN, conv = 0L)
  # What lme4 2.1-0 says of a model its least squares fail on.
  flat <- function(par) list(par = par, fval = 1e10, conv = 0L)
  for (fails in list(stops, loses, flat)) {
    stood <- fit(fails)
    # lme4's own start of 1, in the unit of the data.
    expect_identical(unname(lme4::getME(stood$model, "theta")), 1)
    expect_identical(sum(grepl("could not fit this model to the outcome divided by its mean", said,
                               fixed = TRUE)), 1L)
    # Of the first fit nothing else is heard.
    expect_false(any(grepl("heard from|cannot evaluate", said)))
    expect_identical(sum(grepl("very different scales", said)), 1L)
  }
  # A time limit of the user's stops the call instead.
  limit <- gettext("reached elapsed time limit", domain = "R")
  expect_error(fit(function(par) stop(limit)), limit, fixed = TRUE)
  # Where neither can be fitted, lme4's error for the outcome as it stands speaks for itself.
  d$y[7] <- -1
  expect_error(fit(stops), "non-positive values not allowed")
  expect_false(any(grepl("divided", said)))
})

test_that("a fit is given back only as a fit of the same model", {
  env <- list2env(list(data = transform(one_block(), y = 2^10 * y)),
                  parent = asNamespace("MAIHDA"))
  call <- quote(lme4::glmer(formula = y ~ x + (1 | stratum), data = data, nAGQ = 0))
  call$family <- stats::Gamma()
  call$control <- keep_control
  scaled <- maihda_outcome_unit(call, env)
  made <- quiet(eval(scaled$call, env))
  expect_s4_class(maihda_outcome_unit_carry(made, scaled), "glmerMod")
  # The divided outcome of other rows.
  other <- quiet(eval(scaled$call, list(data = transform(env$data, y = rev(y))), env))
  expect_null(maihda_outcome_unit_carry(other, scaled))
  # The warning then, before the fit by the call as it stands, which can stop.
  run <- function(asked) {
    fit <- if (identical(asked, call)) quiet(eval(call, env)) else other
    list(value = fit, conditions = list())
  }
  expect_warning(stood <- maihda_fit_outcome_unit(call, env, run),
                 "Fit the model to the outcome divided by its mean instead", fixed = TRUE)
  expect_identical(names(stood), c("value", "conditions"))
  expect_identical(unname(lme4::getME(stood$value, "theta")), 1)
  # What the warning advises is the fit that could not be given back.
  advised <- quiet(fit_maihda(y ~ x + (1 | stratum), transform(env$data, y = y / mean(y)),
                              engine = "lme4", family = stats::Gamma(), nAGQ = 0,
                              control = keep_control))$model
  expect_identical(advised@beta, made@beta)
  expect_identical(advised@theta, made@theta)
})

test_that("a dispersion lme4 did not iterate to its end is no fit", {
  skip_if_not(estimates_dispersion)
  env <- list2env(list(data = transform(one_block(), y = 2^10 * y)),
                  parent = asNamespace("MAIHDA"))
  # Without random-effect variance the linear predictor does not depend on the dispersion.
  call <- quote(lme4::glmer(formula = y ~ x + (1 | stratum), data = data, nAGQ = 0, start = 0))
  call$family <- stats::Gamma()
  call$control <- keep_control
  scaled <- maihda_outcome_unit(call, env)
  made <- quiet(eval(scaled$call, env))
  expect_true(maihda_glmer_evaluated(made))
  expect_s4_class(maihda_outcome_unit_carry(made, scaled), "glmerMod")
  one_step <- scaled
  one_step$control$maxPhiIter <- 1L
  expect_null(maihda_outcome_unit_carry(made, one_step))
  # Nor is such a fit to the divided outcome given back.
  run <- function(asked) {
    if (!identical(asked, call)) asked$control <- one_step$control
    list(value = quiet(eval(asked, env)), conditions = list())
  }
  expect_warning(stood <- maihda_fit_outcome_unit(call, env, run),
                 "could not fit this model to the outcome divided by its mean", fixed = TRUE)
  expect_null(stood$made)
})

test_that("models whose fit does not follow the unit are fitted as their call stands", {
  d <- transform(one_block(), y = 2^10 * y)
  d$count <- round(d$y / 50)
  d$any <- as.integer(d$y > stats::median(d$y))
  env <- list2env(list(data = d), parent = asNamespace("MAIHDA"))
  unit_of <- function(family, ..., formula = y ~ x + (1 | stratum), fun = quote(lme4::glmer)) {
    call <- as.call(list(fun, formula = formula, data = quote(data), family = family, ...))
    maihda_outcome_unit(call, env)
  }
  # The rule itself, on a call it takes.
  expect_false(is.null(unit_of(stats::Gamma())))
  expect_null(unit_of(stats::Gamma("log")))
  expect_null(unit_of(stats::binomial(), formula = any ~ x + (1 | stratum)))
  expect_null(unit_of(stats::poisson("identity"), formula = count ~ x + (1 | stratum)))
  expect_null(unit_of(stats::gaussian("log")))
  expect_null(unit_of(stats::Gamma(), formula = I(y / mean(y)) ~ x + (1 | stratum)))
  expect_null(unit_of(stats::Gamma(), fun = quote(lme4::glmer.nb)))
  # Calls lme4 stops on, which its own error is for.
  expect_null(unit_of(stats::Gamma(), start = c(1, 2)))
  expect_null(unit_of(stats::Gamma(), start = list(tau = 1)))
  expect_null(unit_of(stats::Gamma(), formula = missing_column ~ x + (1 | stratum)))
  # lme4 reads a `.` off the model frame, where a transformed outcome is a covariate already.
  expect_null(unit_of(stats::Gamma(), formula = sqrt(y) ~ . + (1 | stratum)))
  # The other two families: only where lme4 estimates the dispersion.
  for (family in list(stats::inverse.gaussian(), stats::gaussian("inverse"))) {
    expect_identical(is.null(unit_of(family)), !estimates_dispersion)
    if (estimates_dispersion) {
      held <- lme4::glmerControl(disp_method = "old/buggy")
      expect_null(unit_of(family, control = held))
      expect_false(is.null(unit_of(stats::Gamma(), control = held)))
    }
  }
})

test_that("a correlation parameter keeps its value in another unit", {
  lower <- c(0, 0, -1)
  expect_identical(maihda_scale_start(c(2, 3, 0.5), 10, lower), c(20, 30, 0.5))
  expect_identical(maihda_scale_start(list(par = c(2, 3, 0.5), beta = c(1, -1)), 10, lower),
                   list(par = c(20, 30, 0.5), beta = c(10, -10)))
  # An entry of a Cholesky factor off its diagonal has no bound and has the unit.
  expect_identical(maihda_scale_start(list(theta = c(2, 3, 0.5)), 10, c(0, -Inf, 0)),
                   list(theta = c(20, 30, 5)))
  expect_null(maihda_scale_start(c(1, 1), 10, lower))
  expect_null(maihda_scale_start(list(1, 2), 10, lower))
  expect_null(maihda_scale_start("a", 10, lower))
})

test_that("a block with a correlation of its own is the same in every unit", {
  # lme4 has cs() blocks from 2.0 on: standard deviations and a correlation among their parameters.
  skip_if_not(utils::packageVersion("lme4") >= "2.0")
  # Keeps the start of a fit to an outcome with a mean of 1 and stops any other.
  near_one <- function(fn, par, lower, upper, control = list(), ...) {
    stopifnot(abs(mean(environment(fn)$resp$y) - 1) < 1e-6)
    keep(fn, par)
  }
  control <- lme4::glmerControl(optimizer = near_one, boundary.tol = 0)
  d <- one_block()
  z <- d$y
  slopes <- lapply(units, function(unit) {
    d$y <- unit * z
    start <- c(0.3 * unit, 0.2 * unit, 0.4)
    fit <- quiet(fit_maihda(y ~ x + cs(1 + x | stratum), d, engine = "lme4",
                            family = stats::Gamma("identity"), control = control,
                            start = list(par = start)))$model
    expect_lt(max(abs(maihda_lme4_parameters(fit) / start - 1)), 1e-12)
    block <- lme4::VarCorr(fit)$stratum
    expect_lt(abs(attr(block, "correlation")[1, 2] / 0.4 - 1), 1e-12)
    expect_lt(abs(attr(block, "stddev")[[1]] / attr(block, "stddev")[[2]] / 1.5 - 1), 1e-12)
    # The derivatives of the record are by the standard deviations and the fixed effects, which
    # have the unit, and by the correlation, which has none.
    fit@optinfo$derivs$gradient * c(unit, unit, 1, unit, unit)
  })
  expect_length(slopes[[1]], 5)
  expect_identical(slopes[[2]], slopes[[1]])
})

test_that("a fit is given back where lme4's least squares are hard to start", {
  # Few rows with much variation. Each model is lost without one part of what the evaluation in
  # the outcome's unit starts from: the linear predictor of the fit, lme4's own start of theta,
  # the unit of that start, the one without random effects, and before lme4 2.0 the switch for the
  # first stage.
  no_first_stage <- keep_control
  no_first_stage$nAGQ0initStep <- FALSE
  models <- if (estimates_dispersion) {
    list(list(rows = 4, link = "identity", theta = 1, nAGQ = 0, control = keep_control),
         list(rows = 2, link = "identity", theta = 1, nAGQ = 1, control = keep_control))
  } else {
    list(list(rows = 2, link = "identity", theta = c(0.3, 0.1, 0.2), nAGQ = 0,
              control = keep_control),
         list(rows = 4, link = "identity", theta = 0.3, nAGQ = 1, control = no_first_stage),
         list(rows = 2, link = "inverse", theta = 0.05, nAGQ = 1, control = no_first_stage))
  }
  for (model in models) {
    family <- stats::Gamma(model$link)
    slope <- length(model$theta) > 1
    formula <- if (slope) y ~ x + (1 + x | stratum) else y ~ x + (1 | stratum)
    d <- one_block(cv = 1.2, rows = model$rows)
    z <- d$y
    for (unit in units) {
      d$y <- unit * z
      start <- list(theta = model$theta * link_unit(family, unit))
      if (model$nAGQ > 0) {
        start$fixef <- c(1, 0.02) * link_unit(family, unit)
      }
      said <- character(0)
      withCallingHandlers(
        fit_maihda(formula, d, engine = "lme4", family = family, nAGQ = model$nAGQ,
                   start = start, control = model$control),
        warning = function(w) {
          said <<- c(said, conditionMessage(w))
          invokeRestart("muffleWarning")
        }, message = function(m) invokeRestart("muffleMessage"))
      expect_false(any(grepl("cannot evaluate|could not fit", said)),
                   info = paste(model$link, "rows", model$rows, "unit", unit))
    }
  }
})

test_that("a model with two random-effect blocks is the same fit in every unit of the outcome", {
  skip_slow_test()
  d <- two_blocks()
  z <- d$y
  for (nAGQ in 0:1) {
    fit <- function(unit) {
      d$y <- unit * z
      quiet(fit_maihda(y ~ 1 + (1 | stratum), d, engine = "lme4", context = "site",
                       family = stats::Gamma(), nAGQ = nAGQ))
    }
    fits <- lapply(units, fit)
    free <- Map(function(fit, unit) unit_free(fit, 1 / unit), fits, units)
    expect_identical(free[[2]], free[[1]])
    expect_true(free[[1]]$record$converged)
    expect_false(free[[1]]$record$singular)
    # They are the fit lme4 makes of the outcome with a mean of 1, and nothing on a grid around it
    # has a higher likelihood.
    one <- fit(1 / mean(z))$model
    for (k in seq_along(units)) {
      expect_lt(abs(criterion(fits[[k]]$model, units[k] * mean(z)) - criterion(one, 1)), 0.01)
    }
    if (nAGQ == 0) {
      deviance <- quiet(lme4::glmer(I(y / mean(y)) ~ 1 + (1 | stratum) + (1 | site), d,
                                    family = stats::Gamma(), nAGQ = 0, devFunOnly = TRUE))
      theta <- lme4::getME(one, "theta")
      grid <- expand.grid(c(0.25, 0.8, 1.25, 4), c(0, 0.8, 1.25, 4))
      around <- apply(grid, 1, function(times) deviance(theta * times))
      expect_gt(min(around) - deviance(theta), -0.01)
    }
  }
})

test_that("growth models and random slopes are the same fit in every unit of the outcome", {
  skip_slow_test()
  panel <- expand.grid(wave = 0:3, id = factor(1:45))
  panel$stratum <- factor((as.integer(panel$id) - 1) %% 9 + 1)
  person <- noise(45, 0.15)
  panel$y <- strata[panel$stratum] * person[panel$id] *
    (1 + 0.03 * panel$wave * rev(person)[panel$id]) * noise(nrow(panel), 0.1)
  slopes <- two_blocks()
  slopes$y <- slopes$y * exp(0.3 * (strata[10 - as.integer(slopes$stratum)] - 1) * slopes$x)
  designs <- list(
    growth = function(unit) {
      panel$y <- unit * panel$y
      fit_maihda(y ~ wave + (1 | stratum), panel, engine = "lme4", id = "id", time = "wave",
                 family = stats::Gamma("identity"), stratum_slope = FALSE, nAGQ = 0)
    },
    slope = function(unit) {
      slopes$y <- unit * slopes$y
      fit_maihda(y ~ x + (1 + x | stratum), slopes, engine = "lme4",
                 family = stats::Gamma("identity"), nAGQ = 0)
    })
  for (design in names(designs)) {
    fits <- lapply(units, function(unit) quiet(designs[[design]](unit)))
    free <- Map(unit_free, fits, units)
    expect_identical(free[[2]], free[[1]], info = design)
    expect_true(free[[1]]$record$converged, info = design)
  }
})
