# The bootstrap refits of Gamma, inverse Gaussian and non-identity Gaussian lme4 fits.
#
# lme4::refit() starts its evaluations of glmer's deviance function at a linear predictor made
# without the fixed effects. From version 2.1-0 on, lme4 estimates the dispersion of these
# families inside every evaluation. From that start it stopped with "Downdated VtV is not
# positive definite", most often with large values under a log link and under an identity or an
# inverse link, so that a bootstrap lost its draws and calculate_pcv() had no interval. Or the
# refit came back with the dispersion left at 1, a wrong log-likelihood and, on some draws,
# another stratum variance. An earlier lme4 lost draws under an identity or an inverse link, and
# every version those of a gaussian("log") fit that held a value below zero.
#
# A refit is checked against glmer's own deviance function for the draw (devFunOnly = TRUE): no
# point beside it is lower, and the log-likelihood it records is the function's value there. An
# lme4 before 2.1-0 gives these families other variances, so nothing here asserts one, except a
# variance of zero.
#
# The data are made of quantiles. Random numbers are drawn only inside with_seed(), which puts
# the suite's stream back.

with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv(), inherits = FALSE) else NULL
  on.exit({
    if (had) {
      assign(".Random.seed", old, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  })
  set.seed(seed)
  force(expr)
}

quiet <- function(e) suppressWarnings(suppressMessages(e))

# Whether lme4 estimates the dispersion of these families (2.1-0 and later).
estimates_dispersion <- "disp_method" %in% names(formals(lme4::glmerControl))

# An outcome `y` around `mean` in 8 strata of a x b, 6 rows each, with strata effects of SD
# `sd` on the log scale, a level-1 SD of 16% of the mean and a small slope of x. `draw` and
# `reversed` are responses to refit a model to: the same rows, with the strata effects in
# another order and with the opposite sign.
refit_data <- function(mean, family, sd = 0.12) {
  d <- expand.grid(i = 1:6, a = factor(1:2), b = factor(1:4))
  s <- as.integer(interaction(d$a, d$b))
  d$stratum <- factor(s)
  p <- stats::ppoints(6)[(d$i * 5 + s) %% 6 + 1]
  noise <- switch(family,
    gaussian = 1 + 0.16 * stats::qnorm(p),
    Gamma = stats::qgamma(p, shape = 1 / 0.16^2, rate = 1 / 0.16^2),
    inverse.gaussian = stats::qlnorm(p, -0.16^2 / 2, 0.16))
  d$x <- (d$i - 3.5) / 6
  level <- mean * exp(0.1 * d$x) * noise
  effect <- sd * stats::qnorm(stats::ppoints(8))
  d$y <- level * exp(effect[c(3, 8, 1, 6, 4, 7, 2, 5)])[s]
  d$draw <- level * exp(effect[c(6, 2, 7, 1, 8, 3, 5, 4)])[s]
  d$reversed <- level * exp(-effect[c(3, 8, 1, 6, 4, 7, 2, 5)])[s]
  d
}

family_of <- function(name, link) {
  switch(name, gaussian = stats::gaussian(link), Gamma = stats::Gamma(link),
         inverse.gaussian = stats::inverse.gaussian(link))
}

# A glmer fit with the Laplace approximation. It is stopped early, to save time: a refit takes
# from it where to start.
laplace_fit <- function(formula, data, family, offset = NULL, ...) {
  control <- lme4::glmerControl(optimizer = "Nelder_Mead", optCtrl = list(maxfun = 60),
                                calc.derivs = FALSE, ...)
  quiet(do.call(lme4::glmer, list(formula, data, family = family, control = control,
                                  offset = offset)))
}

# glmer's deviance function, of theta and the fixed effects, for the column `draw` of the data.
draw_deviance <- function(formula, data, family, offset = NULL, ...) {
  formula[[2L]] <- quote(draw)
  quiet(do.call(lme4::glmer, list(formula, data, family = family, offset = offset,
                                  control = lme4::glmerControl(...), devFunOnly = TRUE)))
}

# That `refit` is at a minimum of `deviance` and says so. The points beside it are 3% of the
# level-1 SD away, about a sixth of a standard error, along theta and along each column of a
# basis in which the design of the fixed effects is orthonormal. Its sigma is that of its
# Pearson residuals, up to the degrees of freedom. Its model frame holds the draw.
expect_refitted <- function(refit, deviance) {
  family <- stats::family(refit)
  mean <- unname(stats::fitted(refit))
  residual <- unname(lme4::getME(refit, "y")) - mean
  unit <- sqrt(base::mean((residual / family$mu.eta(family$linkfun(mean)))^2))
  X <- lme4::getME(refit, "X")
  theta <- unname(lme4::getME(refit, "theta"))
  k <- seq_along(theta)
  steps <- diag(length(theta) + ncol(X))
  if (ncol(X) > 0) {
    steps[-k, -k] <- backsolve(qr.R(qr(X)) / sqrt(nrow(X)), diag(ncol(X)))
  }
  at <- c(theta, refit@beta)
  value <- deviance(at)
  beside <- apply(0.03 * unit * cbind(steps, -steps), 2L, function(by) deviance(at + by))
  # The value an lme4 before 2.1-0 finds depends a little on where it starts.
  expect_gt(min(beside), value - if (estimates_dispersion) 1e-4 else 0.01)
  expect_lt(abs(value + 2 * as.numeric(stats::logLik(refit))), 0.01)
  if (estimates_dispersion) {
    pearson <- sqrt(base::mean(residual^2 / family$variance(mean)))
    expect_lt(abs(stats::sigma(refit) / pearson - 1), 0.25)
  }
  expect_false(maihda_lme4_optimizer_failed(refit))
  held <- stats::model.response(stats::model.frame(refit))
  expect_identical(as.numeric(held), as.numeric(lme4::getME(refit, "y")))
}

test_that("a draw of a large outcome under a log link is refitted", {
  skip_on_cran()
  d <- refit_data(4e5, "gaussian")
  formula <- y ~ x + (1 | stratum)
  family <- stats::gaussian("log")
  refit <- maihda_refit_draw(laplace_fit(formula, d, family), d$draw)
  expect_refitted(refit, draw_deviance(formula, d, family))
})

test_that("a draw is refitted at the maximum of its likelihood in any unit of the outcome", {
  skip_on_cran()
  skip_slow_test()
  one <- y ~ x + (1 | stratum)
  adjusted <- y ~ x + a + b + (1 | stratum)
  cases <- list(list("gaussian", "log", 40, one), list("gaussian", "inverse", 0.004, one),
                list("Gamma", "log", 40, one), list("Gamma", "log", 4e5, one),
                list("Gamma", "identity", 0.004, one), list("Gamma", "identity", 4e5, adjusted),
                list("Gamma", "inverse", 40, one),
                list("inverse.gaussian", "identity", 4e5, adjusted))
  for (case in cases) {
    family <- family_of(case[[1]], case[[2]])
    d <- refit_data(case[[3]], case[[1]])
    formula <- case[[4]]
    refit <- maihda_refit_draw(laplace_fit(formula, d, family), d$draw)
    expect_refitted(refit, draw_deviance(formula, d, family))
    # The first steps are in units of the level-1 SD on the scale of the link. Fixed ones took
    # 162 evaluations under Gamma("inverse") and 581 on the adjusted Gamma("identity") model.
    # The deviance of an older lme4 can be nearly flat, and the search then takes longer to stop.
    if (estimates_dispersion) {
      expect_lt(refit@optinfo$feval, 40 * (1 + length(refit@beta)))
    }
  }
})

test_that("draws for which one of the starts is poor are refitted", {
  skip_on_cran()
  skip_slow_test()
  formula <- y ~ x + (1 | stratum)

  # Strata far apart and a draw unlike the outcome. From the fit's linear predictor lme4 cannot
  # evaluate the deviance of the first draw, and finds one more than 100 too high for the
  # second. The first holds a value below zero, as draws from such a fit do. glmer() needs to be
  # told where to start then.
  d <- refit_data(40, "gaussian", sd = 1.4)
  d$draw <- replace(d$reversed, which.min(d$reversed), -1)
  family <- stats::gaussian("log")
  refit <- maihda_refit_draw(laplace_fit(formula, d, family), d$draw)
  expect_refitted(refit, quiet(lme4::glmer(draw ~ x + (1 | stratum), d, family,
                                           etastart = log(reversed), devFunOnly = TRUE)))
  d <- refit_data(1, "gaussian", sd = 0.6)
  d$draw <- 3 * d$draw
  family <- stats::gaussian("inverse")
  refit <- maihda_refit_draw(laplace_fit(formula, d, family), d$draw)
  expect_refitted(refit, draw_deviance(formula, d, family))

  # Values next to zero under an identity link. They make the dispersion so large that the strata
  # are found not to differ: the maximum is that of glm(), at the lowest residual deviance.
  expect_as_glm <- function(name, sd, response, rows, value, terms = "x") {
    d <- refit_data(40, name, sd = sd)
    d$draw <- replace(d[[response]], rows, value)
    family <- family_of(name, "identity")
    formula <- stats::reformulate(c(terms, "(1 | stratum)"), "y")
    refit <- maihda_refit_draw(laplace_fit(formula, d, family), d$draw)
    plain <- stats::reformulate(terms, "draw")
    start <- c(40, rep(0, length(refit@beta) - 1L))
    plain <- stats::glm(plain, family, d, start = start, epsilon = 1e-14, maxit = 100)
    deviance <- sum(family$dev.resids(d$draw, unname(stats::fitted(refit)), rep(1, 48)))
    expect_identical(unname(lme4::getME(refit, "theta")), 0)
    expect_lt(abs(48 * log(deviance / stats::deviance(plain))), 0.001)
  }
  # From the link of the draw lme4 cannot evaluate the deviance of the first of these, and finds
  # one more than 100 too high for the second.
  expect_as_glm("inverse.gaussian", 0.05, "draw", 20, 4e-6)
  expect_as_glm("Gamma", 0.3, "draw", 1, 4e-6)
  # Here both starts are good at the fit's estimates, and the link of the draw is a poor one
  # further on: with it in every evaluation the search ended 9 above the maximum, at a stratum SD
  # of 12 (lme4 2.1-0).
  expect_as_glm("Gamma", 0.6, "reversed", c(3, 20, 33), 0.8, c("x", "a", "b"))
})

test_that("a refit counts an offset once and leaves the fit as it was", {
  skip_on_cran()
  d <- refit_data(40, "gaussian")
  d$time <- rep(c(1, 500), 24)
  d$y <- d$y * d$time
  d$draw <- d$draw * d$time
  formula <- y ~ x + (1 | stratum)
  family <- stats::gaussian("log")
  fit <- laplace_fit(formula, d, family, offset = log(d$time))
  held <- function(m) {
    parts <- list(m@pp$theta, m@pp$Lambdat@x, m@pp$beta0, m@pp$delu, m@pp$u0, m@resp$y,
                  m@resp$eta, m@resp$offset, m@beta, lapply(m@frame, as.numeric))
    serialize(parts, NULL)
  }
  before <- held(fit)
  refit <- maihda_refit_draw(fit, d$draw)
  expect_refitted(refit, draw_deviance(formula, d, family, offset = log(d$time)))
  expect_identical(held(fit), before)
})

test_that("a refit estimates the dispersion as the fit did", {
  skip_on_cran()
  skip_slow_test()
  skip_if_not(estimates_dispersion, "lme4 before 2.1-0 has no choice")
  d <- refit_data(40, "Gamma")
  formula <- y ~ x + (1 | stratum)
  family <- stats::Gamma("log")
  settings <- c("dispProfile", "maxPhiIter", "qEff")
  for (choice in list(list(disp_method = "old/buggy"),
                      list(disp_dof_correction = FALSE, maxPhiIter = 50L))) {
    fit <- do.call(laplace_fit, c(list(formula, d, family), choice))
    refit <- maihda_refit_draw(fit, d$draw)
    expect_refitted(refit, do.call(draw_deviance, c(list(formula, d, family), choice)))
    expect_identical(refit@devcomp$dims[settings], fit@devcomp$dims[settings])
  }
})

test_that("a fit with nAGQ = 0 is refitted by its own criterion", {
  skip_on_cran()
  d <- refit_data(4e5, "Gamma")
  fit <- function(formula) {
    quiet(lme4::glmer(formula, d, stats::Gamma("log"), nAGQ = 0))
  }
  refit <- maihda_refit_draw(fit(y ~ x + (1 | stratum)), d$draw)
  fresh <- fit(draw ~ x + (1 | stratum))
  expect_lt(abs(lme4::getME(refit, "theta") / lme4::getME(fresh, "theta") - 1), 0.01)
})

test_that("a model the search does not take is refitted too", {
  skip_on_cran()
  d <- refit_data(40, "Gamma")
  # The strata effects hold the level of the outcome here. That of the draw is another, so its
  # maximum is at another variance than the fit's.
  d$draw <- 3 * d$draw
  formula <- y ~ 0 + (1 | stratum)
  family <- stats::Gamma("log")
  fit <- laplace_fit(formula, d, family)
  expect_null(maihda_refit_glmer_search(fit, maihda_refit_glmer_deviance(fit, d$draw)))
  refit <- maihda_refit_draw(fit, d$draw)
  expect_refitted(refit, draw_deviance(formula, d, family))
})

test_that("a model with a diag() block is refitted", {
  skip_on_cran()
  skip_slow_test()
  skip_if(utils::packageVersion("lme4") < "2.0.0")
  # lme4 holds the block by its standard deviations, which the search would misread.
  d <- refit_data(40, "Gamma")
  d$y <- d$y * exp(d$x * rep(c(-0.5, 0.5), 4)[d$stratum])
  d$draw <- d$draw * exp(d$x * rep(c(0.8, 0.8, -0.8, -0.8), 2)[d$stratum])
  formula <- y ~ 1 + diag(1 + x | stratum)
  family <- stats::Gamma("log")
  refit <- maihda_refit_draw(laplace_fit(formula, d, family), d$draw)
  expect_refitted(refit, draw_deviance(formula, d, family))
})

test_that("a fit made with `verbose` is refitted", {
  skip_on_cran()
  d <- refit_data(40, "Gamma")
  formula <- y ~ x + (1 | stratum)
  family <- stats::Gamma("log")
  fit <- laplace_fit(formula, d, family)
  # fit_maihda() leaves a name there, which means nothing to getME().
  fit@call$verbose <- quote(.maihda_arg_verbose)
  expect_refitted(maihda_refit_draw(fit, d$draw), draw_deviance(formula, d, family))
})

test_that("lme4's mark for a deviance it cannot evaluate is not taken for a value", {
  expect_true(maihda_glmer_deviance_defined(301.8))
  for (value in list(1e10, Inf, NaN, NA_real_, NULL)) {
    expect_false(maihda_glmer_deviance_defined(value))
  }

  # A deviance with a value at the fit's estimates and the mark at every other point: the
  # search stays there and does not count as converged.
  d <- refit_data(40, "Gamma")
  fit <- quiet(lme4::glmer(y ~ x + (1 | stratum), d, stats::Gamma("log"), nAGQ = 0))
  first <- NULL
  marked <- function(p) {
    if (is.null(first)) first <<- p
    if (isTRUE(all.equal(p, first, tolerance = 1e-12))) 300 else 1e10
  }
  environment(marked) <- list2env(list(pp = fit@pp, first = NULL), parent = environment())
  end <- maihda_refit_glmer_search(fit, marked)
  expect_identical(end$conv, -1L)
  expect_null(maihda_refit_glmer_search(fit, function(p) 1e10))
})

test_that("a refit that fails or does not converge says so", {
  skip_on_cran()
  d <- refit_data(40, "Gamma")
  fit <- laplace_fit(y ~ x + (1 | stratum), d, stats::Gamma("log"))
  none <- "cannot evaluate the deviance of the refit"

  # A value below zero has no likelihood under a Gamma model.
  expect_error(maihda_refit_draw(fit, replace(d$draw, 1, -1)))

  stopped <- function(model, deviance) {
    list(theta = unname(lme4::getME(model, "theta")), beta = model@beta, feval = 7L, conv = -1L)
  }
  local_mocked_bindings(maihda_refit_glmer_search = stopped)
  refit <- maihda_refit_draw(fit, d$draw)
  expect_true(maihda_lme4_optimizer_failed(refit))
  expect_identical(refit@optinfo$feval, 7L)

  # A deviance function without a value at the fit's estimates.
  local_mocked_bindings(maihda_glmer_deviance_defined = function(value) FALSE)
  expect_error(maihda_refit_draw(fit, d$draw), none)
})

test_that("the bootstrap of a PCV has an interval for a large outcome", {
  skip_on_cran()
  skip_slow_test()
  d <- refit_data(4e5, "Gamma")
  fit <- function(formula) {
    quiet(fit_maihda(formula, data = d, family = stats::Gamma("log")))
  }
  null <- fit(y ~ x + (1 | stratum))
  adjusted <- fit(y ~ x + a + b + (1 | stratum))
  pcv <- with_seed(1, quiet(calculate_pcv(null, adjusted, bootstrap = TRUE, n_boot = 10)))
  expect_equal(pcv$n_boot_ok, 10)
  expect_true(all(is.finite(c(pcv$ci_lower, pcv$ci_upper))))
})
