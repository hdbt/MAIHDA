# Standard errors of the fixed effects of glmer fits, whatever the units of the covariates.
#
# lme4 takes the standard errors of a glmer fit from second derivatives of its deviance, by
# differences with a step of 1e-4 in every coefficient. For a covariate far from zero (a
# calendar year), in very large units (a wealth in euros) or in very small ones that step is
# too long or too short, and vcov() is off, by a factor of five and more for a year; in data
# aggregated over many thousands of events it is too long for a covariate in the hundreds. So
#
#   * the fixed effects of summary(), and of all that reads them, have the standard errors of
#     the model itself: here the second derivatives of its Laplace likelihood, worked out
#     without lme4 on the orthogonalised design;
#   * a fit whose covariates the step suits, an lmer fit and a fit without such derivatives
#     keep lme4's standard errors to the last digit;
#   * the bootstrap of the Wald statistic (df_method = "bootstrap") reads the observed fit's
#     standard error and each draw's the same way;
#   * where the derivatives give no covariance matrix, the standard errors are those of lme4's
#     formula without derivatives, with a warning;
#   * the fit itself is left as lme4 returned it.
#
# Random numbers are drawn only inside with_seed(), which puts the suite's stream back.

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

# 12 strata of 30 rows, a binary and a count outcome. `z` has mean 0 and standard deviation 1;
# the other covariates are z on other scales, but for the age, which is drawn on its own.
survey <- function() {
  with_seed(4, {
    cells <- expand.grid(a = factor(1:3), b = factor(1:4))
    cell <- rep(1:12, each = 30)
    d <- cells[cell, ]
    rownames(d) <- NULL
    d$cell <- factor(cell)
    d$z <- as.numeric(scale(stats::rnorm(360)))
    d$year <- round(2010 + 6 * d$z)
    d$wealth <- 1e5 * d$z
    d$share <- 0.05 + 1e-3 * d$z
    d$age <- round(stats::runif(360, 20, 80))
    eta <- 0.3 * d$z + 0.02 * (d$age - 50) + 0.4 * (d$a == "2") +
      stats::rnorm(12, 0, 0.6)[cell]
    d$ill <- stats::rbinom(360, 1, stats::plogis(eta))
    d$visits <- stats::rpois(360, exp(1.2 + eta / 2))
    d
  })
}

# 280,000 deaths in 12 strata by 20 districts, by a rule and not by chance. The districts, and
# the strata beside the effects of `a` and `b`, in level and in slope on `wave`, differ by about
# 1%. `density`, in persons per square kilometre, spreads the more the larger `spread` is.
register <- function(spread = 1.3) {
  d <- expand.grid(district = 1:20, b = factor(1:6), a = factor(1:2))
  score <- function(place) stats::qnorm((place %% 20 + 0.5) / 20)
  b <- as.integer(d$b)
  second <- d$a == "2"
  z <- score(d$district - 1)
  d$density <- round(250 * exp(spread * z))
  d$people <- round(25000 * exp(0.7 * z + 0.6 * score(d$district + 9)) * (1 + b %% 4 / 4))
  d$log_people <- log(d$people)
  d$region <- factor(d$district %% 4)
  d$wave <- d$district %% 5 - 2
  apart <- c(1, -1.3, 0.4, 1.2, -0.6, -0.7)
  level <- ifelse(second, -1, 1) * apart[b]
  slope <- ifelse(second, apart[c(5, 3, 1, 6, 4, 2)[b]], apart[c(2, 4, 6, 1, 3, 5)[b]])
  d$deaths <- round(d$people * exp(-4 + 0.3 * second + 0.05 * b + 0.05 * z +
                                     0.01 * (level + slope * d$wave + score(7 * d$district))))
  d
}

# The standard errors of the fixed effects of a random-intercept logistic or Poisson fit `m`,
# of single events or of events out of trials and with its offset, from the second derivatives
# of its Laplace log-likelihood at the estimates. The variance parameter is taken as a multiple
# of its estimate and the coefficients in directions of about one standard error each.
laplace_se <- function(m) {
  X <- unname(lme4::getME(m, "X"))
  g <- as.integer(lme4::getME(m, "flist")[[1]])
  binary <- stats::family(m)$family == "binomial"
  trials <- if (binary) stats::weights(m, type = "prior") else 1
  y <- unname(lme4::getME(m, "y")) * trials
  theta <- unname(lme4::getME(m, "theta"))
  R <- qr.R(qr(sqrt(stats::weights(m, type = "working")) * X, tol = 0))
  A <- backsolve(R, diag(ncol(X)))
  Q <- X %*% A
  at_fit <- drop(X %*% lme4::fixef(m)) + lme4::getME(m, "offset")
  loglik <- function(par) {
    s <- theta * (1 + par[1])
    fixed <- at_fit + drop(Q %*% par[-1])
    u <- numeric(max(g))
    for (i in 1:60) {
      eta <- fixed + s * u[g]
      mu <- if (binary) trials * stats::plogis(eta) else exp(eta)
      w <- if (binary) mu * (1 - mu / trials) else mu
      step <- (s * rowsum(y - mu, g)[, 1] - u) / (1 + s^2 * rowsum(w, g)[, 1])
      u <- u + step
      if (max(abs(step)) < 1e-10) break
    }
    sum(y * eta - if (binary) trials * log1p(exp(eta)) else mu) - sum(u^2) / 2 -
      sum(log1p(s^2 * rowsum(w, g)[, 1])) / 2
  }
  k <- 1 + ncol(X)
  H <- stats::optimHess(numeric(k), loglik, control = list(ndeps = rep(0.01, k)))
  sqrt(diag(A %*% solve(-H)[-1, -1] %*% t(A)))
}

# An optimiser that stays where it starts: the fit is made, with its derivatives, at a point
# given by hand.
stay <- function(fn, par, lower, upper, control) {
  list(par = par, fval = fn(par), conv = 0, message = "", feval = 1)
}

# The largest relative difference of two vectors.
off <- function(x, ref) max(abs(unname(x) / unname(ref) - 1))

lme4_se <- function(m) unname(sqrt(diag(as.matrix(stats::vcov(m)))))

test_that("the fixed effects of a binary model have the model's standard errors in any units", {
  d <- survey()
  forms <- list(year = ill ~ a + year + (1 | a:b), wealth = ill ~ a + wealth + (1 | a:b),
                share = ill ~ a + share + (1 | a:b),
                `age and its square` = ill ~ a + age + I(age^2) + (1 | a:b),
                `a year without an intercept` = ill ~ 0 + a + year + (1 | a:b))
  for (nm in names(forms)) {
    fit <- quiet(fit_maihda(forms[[nm]], data = d, family = "binomial"))
    fe <- summary(fit)$fixed_effects
    expect_lt(off(fe$se, laplace_se(fit$model)), 1e-3, label = nm)
    # The rest of the table follows from them.
    expect_equal(fe$statistic, fe$estimate / fe$se)
    expect_equal(fe$p_value, 2 * stats::pnorm(-abs(fe$statistic)))
    expect_equal(fe$upper - fe$lower, 2 * stats::qnorm(0.975) * fe$se)
  }
})

test_that("so have those of a count model, and tidy() and maihda_table() read them", {
  d <- survey()
  fit <- quiet(fit_maihda(visits ~ a + year + (1 | a:b), data = d, family = "poisson"))
  right <- laplace_se(fit$model)
  # lme4 1.1-37 ends the inner iterations of its deviance a step earlier: 0.2% here.
  expect_lt(off(summary(fit)$fixed_effects$se, right), 5e-3)
  expect_lt(off(as.data.frame(tidy(fit, component = "fixed"))$std.error, right), 5e-3)
  analysis <- quiet(maihda(visits ~ year + (1 | a:b), data = d, family = "poisson"))
  shown <- maihda_table(analysis, include_fixed = TRUE)$fixed_effects
  se <- shown$std.error[shown$term == "year"]
  expect_length(se, 2L)
  right <- lapply(list(analysis$model, analysis$model_adjusted), function(fit) {
    laplace_se(fit$model)[names(lme4::fixef(fit$model)) == "year"]
  })
  expect_lt(off(se, unlist(right)), 5e-3)
})

test_that("so have those of data aggregated over many thousands of events", {
  d <- register()
  fit <- quiet(fit_maihda(cbind(deaths, people - deaths) ~ a + b + density + (1 | a:b),
                          data = d, family = "binomial"))
  right <- laplace_se(fit$model)
  expect_gt(off(lme4_se(fit$model), right), 0.1)
  expect_lt(off(summary(fit)$fixed_effects$se, right), 5e-3)
  # lme4's own are right for the same covariate in thousands.
  d$density <- d$density / 1000
  scaled <- quiet(fit_maihda(cbind(deaths, people - deaths) ~ a + b + density + (1 | a:b),
                             data = d, family = "binomial"))
  expect_false(maihda_glmer_step_unsuited(scaled$model))
  expect_lt(off(summary(scaled)$fixed_effects$se, right * rep(c(1, 1000), c(7, 1))), 5e-3)
})

test_that("summary() leaves the fit as it was, an offset given as an argument included", {
  d <- register()
  fit <- quiet(fit_maihda(deaths ~ a + b + density + (1 | a:b), data = d, family = "poisson",
                          offset = log_people))
  # lme4 writes into a fit's own vectors: + 0 makes copies.
  state <- function() {
    m <- fit$model
    list(m@resp$offset + 0, stats::model.offset(m@frame) + 0, m@resp$mu + 0,
         lme4::getME(m, "Lambdat")@x + 0, lme4::getME(m, "RX") + 0, m@pp$delu + 0)
  }
  before <- state()
  first <- summary(fit)$fixed_effects
  expect_lt(off(first$se, laplace_se(fit$model)), 5e-3)
  expect_identical(state(), before)
  expect_identical(summary(fit)$fixed_effects, first)
})

test_that("a year has the standard error of the same year centred, in other designs too", {
  d <- survey()
  d$yc <- d$year - 2010
  d$w <- rep(1:3, length.out = 360)
  fit <- function(x, group = "(1 | cell)", ...) {
    form <- stats::reformulate(c("a", x, group), "ill")
    eval(bquote(quiet(lme4::glmer(.(form), data = d, family = stats::binomial(), ..(list(...)))),
                splice = TRUE))
  }
  se_of <- function(m) maihda_fixef_se(m)[[grep("^y", names(lme4::fixef(m)))]]
  same <- function(...) off(se_of(fit("year", ...)), se_of(fit("yc", ...)))
  expect_lt(same(c("(1 | cell)", "(1 | b)")), 0.02)
  expect_lt(same("offset(z / 5) + (1 | cell)", weights = quote(w)), 0.02)
  expect_lt(same(nAGQ = 5), 0.02)

  # Random slopes on a covariate in large units, whose variance parameters are small: the fit
  # stands where the one with the covariate in units of its standard deviation ended.
  d$ill <- with_seed(9, {
    strata <- matrix(stats::rnorm(24, 0, 0.6), 12)
    stats::rbinom(360, 1, stats::plogis(0.3 * d$z + strata[d$cell, 1] + strata[d$cell, 2] * d$z))
  })
  d$large <- 4000 * d$z
  scaled <- fit("z", "(1 + z | cell)")
  expect_false(lme4::isSingular(scaled))
  units <- c(1, 1, 1, 4000)
  as_it_is <- fit("large", "(1 + large | cell)",
                  start = list(theta = lme4::getME(scaled, "theta") / c(1, 4000, 4000),
                               fixef = unname(lme4::fixef(scaled)) / units),
                  control = lme4::glmerControl(optimizer = stay))
  expect_true(maihda_glmer_step_unsuited(as_it_is))
  expect_lt(off(maihda_fixef_se(as_it_is) * units, sqrt(diag(maihda_glmer_vcov(scaled)))), 1e-3)
})

test_that("a fit that lme4's step suits keeps lme4's standard errors to the last digit", {
  d <- survey()
  d$cholesterol <- round(200 + 40 * d$z)
  d$score <- 3 * d$z + as.integer(d$b) + d$age / 20
  # Natural units: an age in years, a blood value, indicators.
  fit <- quiet(fit_maihda(ill ~ a + age + cholesterol + (1 | a:b), data = d,
                          family = "binomial"))
  expect_false(maihda_glmer_step_unsuited(fit$model))
  expect_identical(summary(fit)$fixed_effects$se, lme4_se(fit$model))
  # A Gaussian model's vcov() takes no such step.
  gaussian <- quiet(fit_maihda(score ~ a + year + (1 | a:b), data = d))
  expect_false(maihda_glmer_step_unsuited(gaussian$model))
  expect_identical(summary(gaussian)$fixed_effects$se, lme4_se(gaussian$model))
  # Nor has a fit without derivatives in the fixed effects any.
  for (m in list(quiet(lme4::glmer(ill ~ a + year + (1 | cell), d, stats::binomial(), nAGQ = 0)),
                 quiet(lme4::glmer(ill ~ a + year + (1 | cell), d, stats::binomial(),
                                   control = lme4::glmerControl(calc.derivs = FALSE))))) {
    expect_false(maihda_glmer_step_unsuited(m))
    expect_identical(unname(maihda_fixef_se(m)), lme4_se(m))
  }
})

test_that("the line lies between covariates on ordinary scales and those the step misses", {
  d <- survey()
  # With the variance parameter of the survey's strata.
  error_with <- function(x, times = 1) {
    d$x <- x
    maihda_glmer_step_error(quiet(lme4::glmer(
      ill ~ a + x + (1 | cell), data = d[rep(1:360, times), ], family = stats::binomial(),
      start = list(theta = 0.6), control = lme4::glmerControl(optimizer = stay))))
  }
  line <- .maihda_glmer_step_tolerance
  ordinary <- list(score = d$z, age = d$age, bmi = 27 + 5 * d$z, cholesterol = 200 + 40 * d$z,
                   hundreds = 100 * d$z, tenths = 0.1 * d$z, few = as.numeric(d$z > 2))
  for (nm in names(ordinary)) {
    expect_lt(error_with(ordinary[[nm]]), line, label = nm)
  }
  # Nor do they miss it in a survey of 7,200 people.
  expect_lt(error_with(ordinary$cholesterol, times = 20), line)
  # These it misses in the fixed effects' own derivatives, whatever the mixed ones say.
  testthat::local_mocked_bindings(maihda_glmer_mixed_error = function(...) 0)
  missed <- list(year = d$year, birth = 1965 + 20 * d$z, wealth = d$wealth,
                 income = 45000 + 23000 * d$z, share = d$share)
  for (nm in names(missed)) {
    expect_gt(error_with(missed[[nm]]), line, label = nm)
  }
})

test_that("the check knows the error of lme4's mixed derivatives, whatever the random effects", {
  d <- register(spread = 1)
  for (random in c("(1 | a:b)", "(1 | a:b) + (1 | region)", "(1 + wave || a:b)")) {
    form <- stats::as.formula(paste("deaths ~ a + b + density + offset(log_people) +", random))
    first <- quiet(lme4::glmer(form, d, stats::poisson(), nAGQ = 0))
    theta <- unname(lme4::getME(first, "theta"))
    expect_gt(min(theta), 0.004, label = random)
    k <- seq_along(theta)
    # The same model at the same point with the density in persons and in thousands, where
    # lme4's step suits it.
    unit <- rep(c(1, 1000), c(7, 1))
    fitted_at <- function(data, unit) {
      quiet(lme4::glmer(form, data, stats::poisson(),
                        start = list(theta = theta, fixef = unname(lme4::fixef(first)) * unit),
                        control = lme4::glmerControl(optimizer = stay, tolPwrss = 1e-10)))
    }
    m <- fitted_at(d, 1)
    thousands <- fitted_at(transform(d, density = density / 1000), unit)
    B <- maihda_glmer_directions(m)
    right <- thousands@optinfo$derivs$Hessian
    R <- chol(2 * right[k, k])
    relative <- function(mixed) backsolve(R, mixed %*% B, transpose = TRUE)
    lme4s <- relative(m@optinfo$derivs$Hessian[k, -k])
    wrong_by <- norm(lme4s - relative(right[k, -k] %*% diag(unit)), "2")
    real <- 2 * norm(lme4s, "2") * wrong_by + wrong_by^2
    mixed <- maihda_glmer_mixed_error(m, B, .maihda_lme4_derivative_step)
    expect_gt(real, 0.1, label = random)
    expect_lt(abs(mixed / real - 1), 0.05, label = random)
    # Without it the fit would pass: the fixed effects' own derivatives are right.
    expect_lt(maihda_glmer_step_error(m) - mixed, .maihda_glmer_step_tolerance, label = random)
    expect_lt(maihda_glmer_step_error(thousands), 1e-4, label = random)
  }
})

test_that("a block lme4 holds in parameters of its own is counted as lme4 counts it", {
  skip_if(utils::packageVersion("lme4") < "2.0.0")
  d <- survey()
  d$wave <- factor(rep(1:4, length.out = 360))
  # An ar1() block of four waves has two parameters and a factor with more entries than the
  # Hessian has rows.
  m <- quiet(lme4::glmer(ill ~ a + year + ar1(0 + wave | cell), d, stats::binomial(),
                         control = lme4::glmerControl(optimizer = stay)))
  expect_identical(nrow(m@optinfo$derivs$Hessian), 6L)
  expect_gt(length(lme4::getME(m, "theta")), 6L)
  expect_true(maihda_glmer_step_unsuited(m))
  # The check on the mixed derivatives, which are in those parameters, leaves it out, at a
  # maximum too.
  highest <- m
  highest@optinfo$derivs$Hessian[1:2, 1:2] <- diag(2)
  expect_identical(maihda_glmer_mixed_error(highest, maihda_glmer_directions(m), 1e-4), 0)
  # The package's derivatives do not take such a block, and it says so.
  expect_warning(se <- maihda_fixef_se(m), "standard errors of the fixed effects are approximate")
  expect_equal(unname(se), unname(sqrt(diag(as.matrix(m@pp$unsc())))))
})

test_that("the design's directions are those of the information beside the strata effects", {
  d <- survey()
  m <- quiet(lme4::glmer(ill ~ a + age + (1 | cell), d, stats::binomial(), nAGQ = 0))
  p <- stats::fitted(m)
  g <- as.integer(d$cell)
  X <- unname(lme4::getME(m, "X"))
  V <- diag(360) / mean(p * (1 - p)) + lme4::getME(m, "theta")^2 * outer(g, g, "==")
  expect_lt(off(tcrossprod(maihda_glmer_directions(m)), solve(crossprod(X, solve(V, X)))), 1e-3)
})

test_that("a factor level without events does not count as a matter of units", {
  d <- survey()
  d$region <- factor(rep(1:3, length.out = 360))
  d$ill[d$region == "3"] <- 0L
  m <- quiet(lme4::glmer(ill ~ region + age + (1 | cell), d, stats::binomial()))
  expect_lt(unname(lme4::fixef(m)["region3"]), -8)
  expect_false(maihda_glmer_step_unsuited(m))
})

test_that("the bootstrap of the Wald statistic divides by the model's standard errors", {
  d <- survey()
  fit <- quiet(fit_maihda(ill ~ year + (1 | a:b), data = d, family = "binomial"))
  # One draw.
  y <- with_seed(7, stats::simulate(fit$model, nsim = 1)[[1]])
  boot <- quiet(maihda_refit_growth_draw(fit$model, y, NULL))
  expected <- unname(lme4::fixef(boot)[["year"]]) / laplace_se(boot)[2]
  expect_lt(off(quiet(maihda_fixef_draw(y, fit$model, "year", NULL))$t, expected), 1e-3)
  # The observed statistic, with draws of |t*| given: 7 of the 20 reach one that lies between
  # the one of the right standard error and the several times larger one of lme4's.
  right <- laplace_se(fit$model)
  t_obs <- abs(unname(lme4::fixef(fit$model)[["year"]])) / right[2]
  drawn <- rep(c(0.5, 1.5) * t_obs, c(13, 7))
  k <- 0L
  testthat::local_mocked_bindings(maihda_fixef_draw = function(y, model, term, spec) {
    k <<- k + 1L
    list(t = drawn[k], failed = FALSE)
  })
  fe <- quiet(with_seed(8, summary(fit, df_method = "bootstrap", n_boot = 20)))$fixed_effects
  expect_identical(k, 20L)
  expect_lt(off(fe$se, right), 1e-3)
  expect_equal(fe$p_value[2], 8 / 21)
})

test_that("derivatives of another model's deviance, or away from a maximum, give no matrix", {
  d <- survey()
  m <- quiet(lme4::glmer(ill ~ a + year + (1 | cell), d, stats::binomial()))
  expect_false(is.null(maihda_glmer_vcov(m)))
  # The log-likelihood the fit records is not the one at these coefficients.
  moved <- m
  moved@beta <- m@beta + c(0.3, 0, 0, 0)
  expect_null(maihda_glmer_vcov(moved))
  # A Hessian that is negative in the first coefficient.
  testthat::local_mocked_bindings(maihda_central_derivatives = function(f, at, ...) {
    list(gradient = numeric(5), hessian = diag(c(1, -1, 1, 1, 1)))
  })
  expect_null(maihda_glmer_vcov(m))
})

test_that("without a covariance matrix from the derivatives, lme4's other formula stands in", {
  d <- survey()
  fit <- quiet(fit_maihda(ill ~ a + year + (1 | a:b), data = d, family = "binomial"))
  other <- quiet(unname(sqrt(diag(as.matrix(stats::vcov(fit$model, use.hessian = FALSE))))))
  testthat::local_mocked_bindings(maihda_glmer_vcov = function(model) NULL)
  expect_warning(s <- summary(fit), "standard errors of the fixed effects are approximate")
  expect_equal(s$fixed_effects$se, other)
  expect_no_warning(se <- maihda_fixef_se(fit$model, warn = FALSE))
  expect_equal(unname(se), other)
  testthat::local_mocked_bindings(maihda_glmer_vcov = function(model) stop("no derivatives"))
  expect_warning(s <- summary(fit), "standard errors of the fixed effects are approximate")
  expect_equal(s$fixed_effects$se, other)
})

test_that("what lme4 says of its own standard errors is dropped where they are not used", {
  d <- survey()
  # lme4 falls back on its other formula, and says so, where its Hessian is not positive
  # definite.
  spoil <- function(fit) {
    fit$model@optinfo$derivs$Hessian <- -fit$model@optinfo$derivs$Hessian
    fit
  }
  year <- quiet(fit_maihda(ill ~ a + year + (1 | a:b), data = d, family = "binomial"))
  gap <- year
  gap$model@optinfo$derivs$Hessian[1, 2] <- NaN
  for (far in list(spoil(year), gap)) {
    expect_warning(stats::vcov(far$model), "falling back")
    expect_no_warning(s <- summary(far))
    expect_lt(off(s$fixed_effects$se, laplace_se(far$model)), 1e-3)
  }
  near <- spoil(quiet(fit_maihda(ill ~ a + z + (1 | a:b), data = d, family = "binomial")))
  said <- testthat::capture_warnings(s <- summary(near))
  expect_match(said, "falling back", all = FALSE)
  expect_identical(s$fixed_effects$se, quiet(lme4_se(near$model)))
  # Another warning of a summary, here of a line through its points, is never dropped.
  line <- stats::lm(y ~ x, data.frame(x = 1:9, y = 1:9))
  expect_warning(maihda_lme4_summary(line, TRUE))
})
