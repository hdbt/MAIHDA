# The bootstrap refits of binomial and count lme4 fits (GitHub issue #83).
#
# A parametric bootstrap refits the model to each simulated response. For a glmer fit with
# nAGQ of 1 or more, maihda_refit_draw() finds the maximum of the draw's likelihood by a
# search from the fit's estimates whose first steps are in proportion to how well the data
# determine each parameter. lme4::refit() starts there too, but its Nelder-Mead takes a first
# step of 0.02 for every parameter, an age in years included. On the four draws of the first
# block below (lme4 2.0-1 and 2.1-0) it took 1,300 to 7,800 evaluations of the deviance, where
# the search takes 50 to 120, and ended up to 1 above the lowest value of -2 log-likelihood
# without reporting a failure.
#
# The reference is lowest_deviance(): stats::nlminb() on glmer's deviance function for the
# draw, with its penalised least squares solved to 1e-12 and the fixed effects in a basis in
# which the design is orthonormal, from two starts, neither of them the fit's estimates. It
# has no optimiser, start or step in common with the package or with lme4::refit().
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

# 24 strata of 10 rows with an age in years, not centred: a binary outcome y, and a count n
# over the time each row was observed. Beside each, two responses to refit the model to,
# drawn from the design and not from a fit: one without and one with a stratum effect.
strata_design <- function() {
  with_seed(1, {
    cells <- expand.grid(a = factor(1:2), b = factor(1:3), c = factor(1:4))
    cell <- rep(1:24, each = 10)
    d <- cells[cell, ]
    rownames(d) <- NULL
    d$age <- round(stats::runif(240, 20, 80))
    d$time <- round(stats::runif(240, 5, 80))
    logit <- -1.5 + 0.02 * d$age + 0.4 * (d$a == 2) - 0.4 * (d$b == 3) + 0.2 * as.numeric(d$c)
    rate <- -3.5 + 0.01 * d$age
    u <- stats::rnorm(24)[cell]
    v <- stats::rnorm(24)[cell]
    d$y <- stats::rbinom(240, 1, stats::plogis(logit + 0.35 * u))
    d$n <- stats::rpois(240, d$time * exp(rate + 0.2 * u))
    d$y_flat <- stats::rbinom(240, 1, stats::plogis(logit))
    d$y_strata <- stats::rbinom(240, 1, stats::plogis(logit + 0.7 * v))
    d$n_flat <- stats::rpois(240, d$time * exp(rate))
    d$n_strata <- stats::rpois(240, d$time * exp(rate + 0.3 * v))
    d
  })
}

binary_fit <- function(d, ...) {
  quiet(fit_maihda(y ~ age + a + b + c + (1 | a:b:c), data = d, family = "binomial", ...))$model
}

# The offset is an argument: lme4 writes into the vector the fit then holds.
rate_fit <- function(d) {
  quiet(fit_maihda(n ~ age + a + b + c + (1 | a:b:c), data = d, family = "poisson",
                   offset = log(time)))$model
}

# glmer's deviance function (of theta and beta) for `formula` with the response `y`, its
# penalised least squares solved to a share `tol` of their criterion.
deviance_function <- function(formula, data, family, y, offset = NULL, nAGQ = 1L, tol = 1e-12) {
  data$.y <- y
  formula[[2L]] <- quote(.y)
  environment(formula) <- globalenv()
  args <- list(formula, data = data, family = family, devFunOnly = TRUE, nAGQ = nAGQ,
               control = lme4::glmerControl(tolPwrss = tol))
  if (!is.null(offset)) args$offset <- offset
  quiet(do.call(lme4::glmer, args))
}

# The lowest value of `deviance` over theta (bounds `lower`) and the fixed effects of the
# design matrix `X`, and where it is.
lowest_deviance <- function(deviance, lower, X) {
  basis <- backsolve(qr.R(qr(X)) / sqrt(nrow(X)), diag(ncol(X)))
  k <- seq_along(lower)
  at <- function(p) c(p[k], drop(basis %*% p[-k]))
  objective <- function(p) {
    v <- tryCatch(deviance(at(p)), error = function(e) NA_real_)
    if (is.finite(v)) v else 1e6
  }
  ends <- lapply(c(0.1, 1), function(start) {
    stats::nlminb(c(ifelse(lower == 0, start, 0), rep(0, ncol(X))), objective,
                  lower = c(lower, rep(-Inf, ncol(X))),
                  control = list(rel.tol = 1e-13, eval.max = 2000, iter.max = 1000))
  })
  end <- ends[[which.min(vapply(ends, function(e) e$objective, numeric(1)))]]
  list(value = end$objective, theta = end$par[k], beta = at(end$par)[-k])
}

# The fixed effects' standard errors from the penalised least squares, without the Hessian.
standard_errors <- function(model) {
  unname(sqrt(diag(as.matrix(quiet(stats::vcov(model, use.hessian = FALSE))))))
}

estimates <- function(model) {
  c(unname(lme4::getME(model, "theta")), unname(lme4::fixef(model)))
}

test_that("a binary and a count draw are refitted at the maximum of their likelihood", {
  skip_on_cran()
  d <- strata_design()
  fits <- list(y = binary_fit(d), n = rate_fit(d))
  for (outcome in names(fits)) {
    model <- fits[[outcome]]
    for (kind in c("flat", "strata")) {
      y <- d[[paste0(outcome, "_", kind)]]
      refit <- maihda_refit_draw(model, y)
      deviance <- deviance_function(. ~ age + a + b + c + (1 | a:b:c), d, stats::family(model), y,
                                    offset = if (outcome == "n") log(d$time))
      best <- lowest_deviance(deviance, 0, lme4::getME(model, "X"))
      above <- deviance(estimates(refit)) - best$value
      expect_lt(above, 1e-4)
      expect_gt(above, -1e-4)
      expect_lt(refit@optinfo$feval, 500)
      expect_false(maihda_lme4_optimizer_failed(refit))
      if (kind == "flat") {
        # The maximum is at a stratum variance of zero, and so is the refit, exactly.
        expect_lt(best$theta, 1e-3)
        expect_identical(unname(lme4::getME(refit, "theta")), 0)
      } else {
        expect_gt(best$theta, 0.1)
        expect_lt(abs(lme4::getME(refit, "theta") / best$theta - 1), 0.01)
      }
    }
  }
})

test_that("a draw far from the fit is refitted at its maximum", {
  skip_on_cran()
  d <- strata_design()
  # One draw, for four fits of the same design.
  y <- d$y_strata
  deviance <- deviance_function(. ~ age + a + b + c + (1 | a:b:c), d, stats::binomial(), y)
  best <- lowest_deviance(deviance, 0, lme4::getME(binary_fit(d), "X"))
  refitted_at_maximum <- function(model) {
    refit <- maihda_refit_draw(model, y)
    above <- deviance(estimates(refit)) - best$value
    expect_lt(above, 1e-3)
    expect_gt(above, -1e-3)
    expect_lt(abs(lme4::getME(refit, "theta") - best$theta), 0.01)
    expect_lt(max(abs(lme4::fixef(refit) - best$beta) / standard_errors(refit)), 0.05)
  }
  # A fit with a stratum variance at or near zero, where the likelihood is flat.
  flat <- d
  flat$y <- d$y_flat
  model <- binary_fit(flat)
  expect_lt(lme4::getME(model, "theta"), 0.05)
  refitted_at_maximum(model)
  # Just above zero, where an optimiser with a bound there takes so short a first step that it
  # stops at once.
  model@theta <- 1e-4
  refitted_at_maximum(model)
  # The draws of a fixed-effect bootstrap come from a model that holds a coefficient of the fit
  # at zero. An age with a strong effect in the fit's data and none in the draw:
  strong <- d
  strong$y <- as.integer(stats::plogis(0.15 * (d$age - 50)) > rep(1:10 / 11, 24))
  model <- binary_fit(strong)
  expect_gt(lme4::fixef(model)[["age"]] / standard_errors(model)[2L], 6)
  refitted_at_maximum(model)
  # A level without events in the fit's data, which leave its coefficient open, and with events
  # in the draw. Where glmer leaves it depends on the machine, so it is placed by hand, above
  # -36: below that lme4 holds the probability at its lowest value and the deviance is flat.
  empty <- d
  empty$y[d$c == 4] <- 0
  model <- binary_fit(empty)
  model@beta[names(lme4::fixef(model)) == "c4"] <- -30
  expect_gt(max(standard_errors(model)), 20)
  expect_gt(sum(y[d$c == 4]), 10)
  refitted_at_maximum(model)
})

test_that("a count draw far from the fit is refitted at its maximum", {
  skip_on_cran()
  # The counts are quantiles: those of the fit's data differ between strata by less than chance
  # does, so its stratum variance is zero, and those of the draw by a standard deviation of u.
  # lme4 would start the inner iterations of every evaluation at a mean count of about 1, from
  # where they fail.
  cells <- expand.grid(a = factor(1:2), b = factor(1:3), c = factor(1:4))
  refitted_at_maximum <- function(rows, mean, u) {
    cell <- rep(1:24, each = rows)
    row <- rep(seq_len(rows), 24)
    d <- cells[cell, ]
    rownames(d) <- NULL
    d$time <- 1 + cell %% 3
    p <- (((row * 3 + cell) %% 10) + 0.5) / 10
    counts <- function(u) stats::qpois(0.3 + 0.4 * p, mean * d$time * exp(0.3 * (d$a == 2) + u))
    d$n <- counts(0)
    formula <- n ~ a + b + c + (1 | a:b:c)
    model <- quiet(fit_maihda(formula, data = d, family = "poisson", offset = log(time)))$model
    expect_lt(lme4::getME(model, "theta"), 1e-3)
    draw <- counts(u * stats::qnorm(((cell * 7) %% 24 + 0.5) / 24))
    refit <- maihda_refit_draw(model, draw)
    # For counts this large 1e-12 can be below the rounding of the criterion.
    deviance <- deviance_function(formula, d, stats::poisson(), draw, offset = log(d$time),
                                  tol = 1e-8)
    best <- lowest_deviance(deviance, 0, lme4::getME(model, "X"))
    expect_gt(best$theta, u / 2)
    above <- deviance(estimates(refit)) - best$value
    expect_lt(above, 0.01)
    expect_gt(above, -0.01)
    expect_lt(abs(lme4::getME(refit, "theta") / best$theta - 1), 0.01)
    expect_false(maihda_lme4_optimizer_failed(refit))
  }
  refitted_at_maximum(rows = 10, mean = 30, u = 0.6)
  refitted_at_maximum(rows = 1, mean = 1000, u = 0.3)
  # With counts this large the draw's standard errors are hundreds of times those of the fit.
  refitted_at_maximum(rows = 10, mean = 1e6, u = 0.1)
  # The inner iterations start at the draw, as in glm(). glmer's deviance function adds the offset
  # to its start.
  d <- strata_design()
  start <- NULL
  testthat::local_mocked_bindings(maihda_refit_glmer_search = function(model, deviance) {
    start <<- environment(deviance)$lp0
    list(theta = 0, beta = model@beta, feval = 1L, conv = 0L)
  })
  maihda_refit_draw(rate_fit(d), d$n_strata)
  expect_equal(start, log(d$n_strata + 0.1) - log(d$time))
})

test_that("a draw of a random-slope model in calendar years is refitted at its maximum", {
  skip_on_cran()
  d <- with_seed(2, {
    cell <- rep(1:12, each = 15)
    d <- data.frame(stratum = factor(cell), year = rep(2001:2015, times = 12))
    u <- stats::rnorm(12, 0, 0.6)[cell]
    v <- stats::rnorm(12, 0, 0.15)[cell]
    eta <- -0.4 + 0.05 * (d$year - 2008)
    d$z <- stats::rbinom(180, 1, stats::plogis(eta + u + v * (d$year - 2008)))
    d$z_draw <- stats::rbinom(180, 1, stats::plogis(eta + u + v * (d$year - 2008)))
    d
  })
  model <- quiet(fit_maihda(z ~ year + (1 + year | stratum), data = d, family = "binomial"))$model
  refit <- maihda_refit_draw(model, d$z_draw)
  # The same model with the years centred and scaled has the same maximum, and bounds and
  # starts that suit it.
  d$t <- (d$year - 2008) / 5
  best <- lowest_deviance(
    deviance_function(. ~ t + (1 + t | stratum), d, stats::binomial(), d$z_draw),
    c(0, -Inf, 0), cbind(1, d$t))
  deviance <- deviance_function(. ~ year + (1 + year | stratum), d, stats::binomial(), d$z_draw)
  above <- deviance(estimates(refit)) - best$value
  expect_lt(above, 1e-4)
  expect_gt(above, -1e-4)
  slope_sd <- function(theta) sqrt(sum(theta[2:3]^2))
  expect_gt(slope_sd(best$theta), 0.1)
  expect_lt(abs(5 * slope_sd(lme4::getME(refit, "theta")) / slope_sd(best$theta) - 1), 0.01)
  # The intercept and the slope of a year around 2008 are almost collinear. The search takes its
  # steps along the axes of their covariance; along each coefficient it needs some 2,000.
  expect_lt(refit@optinfo$feval, 500)
})

test_that("a draw without stratum effects is refitted at its maximum for very large counts", {
  # Each row stands for 100,000 observations: a mean count, or a number of trials. The responses
  # are quantiles, so the strata of the draw differ by less than chance does, and its maximum is
  # that of the model without them. Around it the deviance is some 100 times narrower than the
  # first steps of the search.
  cell <- rep(1:24, each = 10)
  row <- rep(1:10, 24)
  p <- (c(5, 9, 2, 7, 1, 10, 4, 8, 3, 6)[(row + cell - 2) %% 10 + 1] - 0.5) / 10
  d <- data.frame(stratum = factor(cell), x = (row - 5.5) / 4.5)
  u <- 0.3 * stats::qnorm(((cell * 7) %% 24 + 0.5) / 24)
  counts <- function(eta) stats::qpois(p, 1e5 * exp(eta))
  events <- function(eta) stats::qbinom(p, 1e5, stats::plogis(eta))
  d$n <- counts(0.3 * d$x + u)
  d$m <- events(0.3 * d$x + u)
  d$rest <- 1e5 - d$m
  refitted_without_strata <- function(model, y, family) {
    expect_gt(lme4::getME(model, "theta"), 0.2)
    refit <- maihda_refit_draw(model, y)
    expect_identical(unname(lme4::getME(refit, "theta")), 0)
    plain <- stats::glm(y ~ x, family, data = list(y = y, x = d$x))
    expect_lt(abs(as.numeric(stats::logLik(refit)) - as.numeric(stats::logLik(plain))), 1e-3)
  }
  refitted_without_strata(
    quiet(fit_maihda(n ~ x + (1 | stratum), data = d, family = "poisson"))$model,
    counts(0.3 * d$x), stats::poisson())
  y <- events(0.3 * d$x)
  refitted_without_strata(
    quiet(fit_maihda(cbind(m, rest) ~ x + (1 | stratum), data = d, family = "binomial"))$model,
    cbind(y, 1e5 - y), stats::binomial())
})

test_that("a fit whose covariates lme4 scaled is refitted at the maximum of the plain one", {
  skip_on_cran()
  skip_if_not("autoscale" %in% names(formals(lme4::glmerControl)))
  d <- strata_design()
  d$cell <- interaction(d$a, d$b, d$c)
  fit <- function(formula, ...) {
    quiet(lme4::glmer(formula, d, stats::binomial(), control = lme4::glmerControl(...)))
  }
  for (formula in list(y ~ age + (1 | cell), y ~ age + a + (1 | cell))) {
    scaled <- fit(formula, autoscale = TRUE)
    plain <- fit(formula)
    # Such a fit holds its coefficients in the units of the scaled design, where the search starts.
    expect_gt(max(abs(scaled@beta - plain@beta)), 0.1)
    start <- NULL
    pp <- scaled@pp
    maihda_refit_glmer_search(scaled, function(p) {
      if (is.null(start)) start <<- p
      sum((p - 1)^2)
    })
    expect_equal(start, c(unname(lme4::getME(scaled, "theta")), scaled@beta))
    a <- maihda_refit_draw(scaled, d$y_strata, vcov = TRUE)
    b <- maihda_refit_draw(plain, d$y_strata, vcov = TRUE)
    expect_lt(abs(as.numeric(stats::logLik(a)) - as.numeric(stats::logLik(b))), 1e-4)
    expect_lt(abs(lme4::getME(a, "theta") / lme4::getME(b, "theta") - 1), 0.01)
  }
  # lme4 reports the coefficients of the second model in the units of the data.
  errors <- function(model) unname(sqrt(diag(as.matrix(quiet(stats::vcov(model))))))
  expect_lt(max(abs(lme4::fixef(a) - lme4::fixef(b)) / errors(b)), 0.01)
  expect_lt(max(abs(errors(a) / errors(b) - 1)), 0.01)
})

test_that("a fit by adaptive quadrature is refitted at the maximum of that likelihood", {
  skip_on_cran()
  d <- strata_design()
  refit <- maihda_refit_draw(binary_fit(d, nAGQ = 7), d$y_strata)
  deviance <- deviance_function(. ~ age + a + b + c + (1 | a:b:c), d, stats::binomial(), d$y_strata,
                                nAGQ = 7)
  best <- lowest_deviance(deviance, 0, lme4::getME(refit, "X"))
  expect_lt(abs(deviance(estimates(refit)) - best$value), 1e-4)
  expect_lt(abs(lme4::getME(refit, "theta") / best$theta - 1), 0.01)
  # Laplace's approximation has its maximum elsewhere.
  laplace <- maihda_refit_draw(binary_fit(d), d$y_strata)
  expect_gt(abs(lme4::getME(laplace, "theta") / best$theta - 1), 0.02)
})

test_that("with vcov = TRUE a refit has the standard errors of its likelihood", {
  skip_on_cran()
  d <- strata_design()
  model <- binary_fit(d)
  y <- d$y_strata
  refit <- maihda_refit_draw(model, y, vcov = TRUE)
  p <- estimates(refit)
  expect_identical(estimates(maihda_refit_draw(model, y)), p)
  # The Hessian of the deviance by central differences, in steps of a tenth of a standard error.
  deviance <- deviance_function(. ~ age + a + b + c + (1 | a:b:c), d, stats::binomial(), y)
  h <- c(0.02, 0.1 * standard_errors(model))
  hessian <- matrix(NA_real_, length(p), length(p))
  for (i in seq_along(p)) for (j in seq_len(i)) {
    ei <- replace(0 * p, i, h[i])
    ej <- replace(0 * p, j, h[j])
    hessian[i, j] <- hessian[j, i] <-
      (deviance(p + ei + ej) - deviance(p + ei - ej) - deviance(p - ei + ej) +
         deviance(p - ei - ej)) / (4 * h[i] * h[j])
  }
  errors <- sqrt(diag(2 * solve(hessian)))[-1L]
  expect_lt(max(abs(sqrt(diag(as.matrix(stats::vcov(refit)))) / errors - 1)), 0.005)
  expect_gt(max(abs(standard_errors(refit) / errors - 1)), 0.01)
  # The bootstrap of the fixed effects asks for them, one of variances does not need them.
  expect_false(is.null(maihda_refit_growth_draw(model, y, NULL)@optinfo$derivs))
  expect_null(maihda_refit_draw(model, y)@optinfo$derivs)
})

test_that("a refit leaves the model, its offset and the random numbers as they were", {
  d <- strata_design()
  model <- rate_fit(d)
  offset <- model@frame[["(offset)"]]
  expect_length(offset, 240L)
  # Copies in memory of their own, exact on every machine.
  offset_before <- as.numeric(offset) + 0
  before <- estimates(model)
  fitted_before <- stats::fitted(model) + 0
  with_seed(3, {
    stream <- get(".Random.seed", envir = globalenv())
    # lme4 announces a singular fit; a bootstrap would repeat that for every such draw.
    expect_silent(first <- maihda_refit_draw(model, d$n_flat))
    expect_silent(second <- maihda_refit_draw(model, d$n_flat))
    expect_identical(get(".Random.seed", envir = globalenv()), stream)
  })
  expect_true(lme4::isSingular(first))
  expect_identical(estimates(second), estimates(first))
  expect_identical(estimates(model), before)
  expect_identical(as.numeric(offset), offset_before)
  expect_equal(stats::fitted(model), fitted_before, tolerance = 1e-12)
  # Nor does it print the iterations a fit was asked to print.
  utils::capture.output(model <- quiet(lme4::glmer(
    y ~ 1 + (1 | c), d, stats::binomial(), verbose = 3L)))
  expect_identical(utils::capture.output(refit <- maihda_refit_draw(model, d$y_strata)),
                   character())
})

# The search on functions whose lowest point is known. `z` is the distance of a point from the
# fit's estimates in standard errors of the fixed effects, one by one. Like glmer's deviance
# functions, they hold a predictor `pp`, with the rows' weights and the precision of the fixed
# effects.
test_that("the search ends at the lowest point of a known function", {
  d <- strata_design()
  model <- binary_fit(d)
  from <- estimates(model)
  se <- standard_errors(model)
  shift <- c(0.7, -1.2, 0.4, 1.5, -0.3, 0.9, -1.1, 0.2)
  pp <- model@pp
  bowl <- function(theta_at, shift, width = 0.05) {
    pp <- model@pp
    function(p) {
      300 + ((p[1L]^2 - theta_at^2) / width)^2 + sum(((p[-1L] - from[-1L]) / se - shift)^2)
    }
  }
  end <- maihda_refit_glmer_search(model, bowl(0.4, shift))
  expect_equal(end$theta, 0.4, tolerance = 1e-3)
  expect_lt(max(abs((end$beta - from[-1L]) / se - shift)), 1e-2)
  expect_equal(end$conv, 0)
  expect_lt(end$feval, 500)
  # Lowest at a variance of zero, and flat around it, where rounding can make zero itself higher.
  flat <- bowl(0, shift)
  expect_identical(maihda_refit_glmer_search(model, flat)$theta, 0)
  rounded <- function(p) flat(p) + if (p[1L] == 0) 1e-7 else 0
  expect_identical(maihda_refit_glmer_search(model, rounded)$theta, 0)
  # Lowest near zero, where zero itself is 0.1 higher.
  expect_equal(maihda_refit_glmer_search(model, bowl(0.008, shift, 2e-4))$theta, 0.008,
               tolerance = 1e-3)

  # Without a value over half of the space, on the side of the first steps: the penalised least
  # squares of a glmer fit can fail far from it. The lowest point is less than 1 below the start.
  lowest <- bowl(0.4, -shift)
  failing <- function(p) {
    if ((p[2L] - from[2L]) / se[1L] > 0.01) stop("pwrssUpdate did not converge")
    lowest(p) / 100
  }
  expect_lt(failing(from) - failing(c(0.4, from[-1L] - shift * se)), 1)
  expect_error(failing(from + c(0, se)), "did not converge")
  end <- maihda_refit_glmer_search(model, failing)
  expect_equal(end$theta, 0.4, tolerance = 1e-2)
  expect_lt(max(abs((end$beta - from[-1L]) / se + shift)), 0.2)
  expect_equal(end$conv, 0)
  # Lowest where it has no value: the search ends beside that region, and says that it failed.
  behind <- function(p) if (p[1L] > 0.2) stop("pwrssUpdate did not converge") else lowest(p)
  end <- maihda_refit_glmer_search(model, behind)
  expect_equal(end$theta, 0.2, tolerance = 1e-3)
  expect_true(end$conv != 0)

  expect_null(maihda_refit_glmer_search(model, function(p) NaN))
})

# Where the first steps were far too long for the point where the search ended, it goes on from
# there in steps that suit that point.
test_that("a second search goes on where the first one's steps were too long", {
  d <- strata_design()
  model <- binary_fit(d)
  # For a total weight w of each of the 24 strata, 1 / sqrt(w) around zero, else the parameter
  # itself where that is longer, and never more than the 0.1 of the first search.
  steps <- function(theta, w, m = model) {
    maihda_refit_theta_steps(m, theta, rep(sqrt(w / 10), 240))
  }
  expect_equal(steps(0, 1e4), 0.01)
  expect_equal(steps(-0.03, 1e4), 0.03)
  expect_equal(steps(0.5, 1e4), 0.1)
  expect_equal(steps(0, 4), 0.1)
  # With a slope over the 24 strata and an effect of the three levels of b.
  two <- quiet(lme4::lmer(age ~ 1 + (1 + time | a:b:c) + (1 | b), data = d))
  expect_equal(steps(c(0, 0.02, 0, 0), 1e4, two), c(0.02, 0.02, 0.02, sqrt(3 / 24e4)))

  from <- estimates(model)
  se <- standard_errors(model)
  shift <- c(0.7, -1.2, 0.4, 1.5, -0.3, 0.9, -1.1, 0.2)
  away <- function(p, shift) sum(((p[-1L] - from[-1L]) / se - shift)^2)
  # The deviance of 24 stratum means, each known to within 1 / sqrt(w), whose mean square is s / w:
  # lowest at a standard deviation of sqrt((s - 1) / w). Like glmer's, the function holds the
  # square roots of the rows' weights at the point it was last given; at zero they differ.
  strata_means <- function(w, s, held = TRUE, wider = 1) {
    pp <- list(RX = function() model@pp$RX() / wider)
    function(p) {
      if (held) pp$Xwts <<- rep(sqrt(w / 10), 240) * if (p[1L] == 0) 100 else 1
      v <- 1 + w * p[1L]^2
      300 + 24 * (log(v) + s / v) + away(p, shift)
    }
  }
  for (w in c(1e4, 1e6, 1e8)) {
    end <- maihda_refit_glmer_search(model, strata_means(w, 1.5))
    expect_lt(abs(end$theta / sqrt(0.5 / w) - 1), 1e-2)
    expect_lt(max(abs((end$beta - from[-1L]) / se - shift)), 0.1)
  }
  # Its evaluations are added to those of the first one. There is none where the first steps
  # suited the point where the search ended, whatever the weights are at zero.
  evaluations <- function(...) maihda_refit_glmer_search(model, strata_means(...))$feval
  expect_gt(evaluations(1e4, 1.5), evaluations(1e4, 1.5, held = FALSE))
  expect_identical(evaluations(2000, 1.45), evaluations(2000, 1.45, held = FALSE))
  # Nor where the fixed effects' standard errors are up to five times those of the fit there.
  expect_identical(evaluations(30, 4, wider = 4.9), evaluations(30, 4))
  expect_gt(evaluations(30, 4, wider = 5.1), evaluations(30, 4))

  # The search ends in the valley at 0.4; the one at zero is deeper, at other fixed effects. The
  # weights, 2,000 to a stratum, ask for no second search.
  pp <- list(RX = function() model@pp$RX(), Xwts = rep(sqrt(2000 / 10), 240))
  valleys <- function(p) {
    min(300 + ((p[1L]^2 - 0.4^2) / 0.05)^2 + away(p, shift),
        280 + (p[1L] / 3e-3)^2 + away(p, shift / 2))
  }
  end <- maihda_refit_glmer_search(model, valleys)
  expect_identical(end$theta, 0)
  expect_lt(max(abs((end$beta - from[-1L]) / se - shift / 2)), 0.1)
})

test_that("the refit records the search's evaluations and exit code", {
  d <- strata_design()
  model <- binary_fit(d, control = lme4::glmerControl(optimizer = "bobyqa",
                                                      optCtrl = list(maxfun = 5000)))
  end <- list(theta = 0.25, beta = unname(lme4::fixef(model)) + 0.01, feval = 77L, conv = 5L)
  testthat::local_mocked_bindings(maihda_refit_glmer_search = function(model, deviance) end)
  refit <- maihda_refit_draw(model, d$y_strata)
  expect_equal(estimates(refit), c(end$theta, end$beta), tolerance = 1e-12)
  expect_identical(as.numeric(refit@optinfo$feval), 77)
  expect_true(maihda_lme4_optimizer_failed(refit))
  # It names the fit's optimiser and its settings, as lme4::refit() does.
  expect_identical(refit@optinfo$optimizer, "bobyqa")
  expect_identical(refit@optinfo$control, model@optinfo$control)
  expect_identical(unname(refit@resp$y), as.numeric(d$y_strata))
  end$conv <- 0L
  expect_false(maihda_lme4_optimizer_failed(maihda_refit_draw(model, d$y_strata)))
})

test_that("the search is given the deviance that lme4 records for the refit", {
  # From version 2.1-0 lme4 has several ways to estimate the dispersion of a Gamma model, and a
  # fit names the one it used. By the old one the deviance also depends on where its inner
  # iterations start, by about 1 here; by lme4's default it is 7 lower.
  settings <- list(list())
  if (all(c("disp_method", "disp_dof_correction") %in% names(formals(lme4::glmerControl)))) {
    settings <- list(list(), list(disp_method = "old/buggy"), list(disp_dof_correction = FALSE))
  }
  d <- data.frame(stratum = gl(8, 10), x = rep(c(-1, -0.5, 0, 0.5, 1), 16))
  mean <- exp(1 + 0.2 * d$x + 0.4 * c(-1, 1, 0, 1, -1, 0, 1, -1)[d$stratum])
  d$y <- mean * stats::qgamma(rep(1:10 / 11, 8), shape = 4, rate = 4)
  for (setting in settings) {
    model <- quiet(lme4::glmer(
      y ~ x + (1 | stratum), d, stats::Gamma("log"),
      control = do.call(lme4::glmerControl, c(setting, list(
        optimizer = "Nelder_Mead", optCtrl = list(maxfun = 30))))))
    at <- c(lme4::getME(model, "theta"), lme4::fixef(model))
    searched <- NULL
    refit <- testthat::with_mocked_bindings(
      maihda_refit_draw(model, rev(d$y)),
      maihda_refit_glmer_search = function(model, deviance) {
        searched <<- deviance(at)
        list(theta = unname(at[1L]), beta = unname(at[-1L]), feval = 1L, conv = 0L)
      })
    expect_equal(estimates(refit), unname(at), tolerance = 1e-8)
    expect_lt(abs(searched + 2 * as.numeric(stats::logLik(refit))),
              if (identical(setting$disp_method, "old/buggy")) 4 else 1e-3)
  }
})

test_that("a fit the search does not take is refitted by lme4::refit()", {
  d <- strata_design()
  gaussian <- quiet(fit_maihda(age ~ a + b + c + (1 | a:b:c), data = d))$model
  no_quadrature <- binary_fit(d, nAGQ = 0)
  # Two parameters, for which lme4::refit() needs few evaluations.
  model <- quiet(fit_maihda(y ~ 1 + (1 | a:b:c), data = d, family = "binomial"))$model
  same <- function(model, y) {
    expect_identical(estimates(quiet(maihda_refit_draw(model, y))),
                     estimates(quiet(lme4::refit(maihda_refit_start(model), y))))
  }
  expect_null(maihda_refit_glmer_draw(gaussian, d$age[240:1]))
  same(gaussian, d$age[240:1])
  expect_null(maihda_refit_glmer_draw(no_quadrature, d$y_strata))
  same(no_quadrature, d$y_strata)
  # A search that cannot start, or that stops with an error.
  testthat::local_mocked_bindings(maihda_refit_glmer_search = function(model, deviance) NULL)
  same(model, d$y_strata)
  testthat::local_mocked_bindings(maihda_refit_glmer_search = function(model, deviance) stop("no"))
  same(model, d$y_strata)
})

test_that("a time limit of the user's that is reached in the search stops the refit", {
  d <- strata_design()
  d$y <- d$y_strata
  model <- binary_fit(d)
  from <- estimates(model)
  expect_gt(from[1L], 0.1)
  se <- standard_errors(model)
  limit <- simpleError(gettext("reached elapsed time limit", domain = "R"))
  pp <- model@pp
  # At the fit's estimates, on the way, where a variance near zero is tried at zero, and last,
  # at the point found. R raises a limit once, so one that is dropped does not come again.
  for (at in c("start", "way", "zero", "end")) {
    evaluations <- zeros <- 0
    deviance <- function(p) {
      evaluations <<- evaluations + 1
      zeros <<- zeros + (p[1L] == 0)
      if (switch(at, start = evaluations == 1, way = evaluations == 20,
                 zero = p[1L] == 0 && zeros == 1, end = p[1L] == 0 && zeros == 2)) {
        stop(limit)
      }
      300 + (p[1L] / 0.05)^2 + sum(((p[-1L] - from[-1L]) / se)^2)
    }
    expect_identical(tryCatch(maihda_refit_glmer_search(model, deviance), error = identity), limit,
                     info = at)
  }
  expect_gt(evaluations, 20)
  testthat::local_mocked_bindings(
    maihda_refit_glmer_search = function(model, deviance) stop(limit))
  expect_identical(tryCatch(maihda_refit_draw(model, d$y_strata), error = identity), limit)
})

test_that("a fit made by an optimiser of the user's own is refitted at the maximum", {
  skip_on_cran()
  d <- strata_design()
  own <- function(fn, par, lower, upper, control) {
    lme4::nloptwrap(par, fn, lower, upper, control = list(algorithm = "NLOPT_LN_BOBYQA"))
  }
  model <- binary_fit(d, control = lme4::glmerControl(optimizer = own))
  refit <- maihda_refit_draw(model, d$y_strata)
  deviance <- deviance_function(. ~ age + a + b + c + (1 | a:b:c), d, stats::binomial(), d$y_strata)
  best <- lowest_deviance(deviance, 0, lme4::getME(model, "X"))
  expect_lt(abs(deviance(estimates(refit)) - best$value), 1e-4)
})

test_that("the bootstrap interval of a binary model is that of the draws' maxima", {
  skip_on_cran()
  skip_slow_test()
  d <- strata_design()
  fit <- quiet(fit_maihda(y ~ age + a + b + c + (1 | a:b:c), data = d, family = "binomial"))
  n_boot <- 12L
  ours <- with_seed(8, quiet(summary(fit, bootstrap = TRUE, n_boot = n_boot)))
  draws <- with_seed(8, stats::simulate(fit$model, nsim = n_boot))
  vpc <- vapply(draws, function(y) {
    best <- lowest_deviance(
      deviance_function(. ~ age + a + b + c + (1 | a:b:c), d, stats::binomial(), y),
      0, lme4::getME(fit$model, "X"))
    best$theta^2 / (best$theta^2 + pi^2 / 3)
  }, numeric(1))
  expect_gt(max(vpc), 0.01)
  expect_equal(c(ours$vpc$ci_lower, ours$vpc$ci_upper),
               stats::quantile(vpc, c(0.025, 0.975), names = FALSE), tolerance = 1e-4)
})

# The additive and interaction shares of a crossed-dimensions model split its between-strata
# variance. A refit that stops short of zero leaves them the ratio of two rounding errors; the
# search ends at zero itself, where they have no value.
test_that("a draw with no between-strata variance has no shares and is no failed refit", {
  d <- strata_design()
  fit <- quiet(maihda(y ~ 1 + (1 | a:b), data = d, family = "binomial",
                      decomposition = "crossed-dimensions"))$model
  terms <- sub("[.].*", "", names(lme4::getME(fit$model, "theta")))
  expect_setequal(terms, c("a", "b", "stratum"))
  # The refit with the given standard deviations, and the summary over given refits, where
  # NULL is one that stops with an error.
  refit_at <- function(sd) {
    testthat::local_mocked_bindings(maihda_refit_glmer_search = function(model, deviance) {
      list(theta = unname(sd[terms]), beta = model@beta, feval = 1L, conv = 0L)
    })
    maihda_refit_draw(fit$model, d$y)
  }
  boot <- function(refits) {
    draw <- 0L
    testthat::local_mocked_bindings(maihda_refit_draw = function(model, newresp, ...) {
      draw <<- draw + 1L
      if (is.null(refits[[draw]])) stop("no refit")
      refits[[draw]]
    })
    heard <- character()
    out <- withCallingHandlers(
      with_seed(1, summary(fit, bootstrap = TRUE, n_boot = length(refits))),
      warning = function(w) {
        heard <<- c(heard, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    list(vpc = c(out$vpc$ci_lower, out$vpc$ci_upper),
         additive = out$decomposition$additive_share_ci,
         interaction = out$decomposition$interaction_share_ci,
         printed = utils::capture.output(print(out)),
         undefined = grep("estimated a zero between-strata variance", heard, value = TRUE),
         failed = grep("refits failed", heard, value = TRUE))
  }
  limits <- function(x) stats::quantile(x, c(0.025, 0.975), names = FALSE)
  sds <- rbind(a = seq(0, 0.5, length.out = 14), b = 0.1, stratum = seq(0.6, 0.1, length.out = 14))
  additive <- colSums(sds[c("a", "b"), ]^2)
  between <- colSums(sds^2)
  some <- lapply(1:14, function(j) refit_at(sds[, j]))
  none <- rep(list(refit_at(c(a = 0, b = 0, stratum = 0))), 15)

  # More than half of the draws have no shares.
  out <- boot(c(none, some))
  expect_equal(out$additive, limits(additive / between), tolerance = 1e-8)
  expect_equal(out$interaction, limits(1 - additive / between), tolerance = 1e-8)
  expect_equal(out$vpc, limits(c(rep(0, 15), between / (between + pi^2 / 3))), tolerance = 1e-8)
  expect_length(out$undefined, 1L)
  expect_match(out$undefined, "^15 of 29 bootstrap draws")
  expect_identical(out$failed, character())
  # A refit that does fail is one still.
  out <- boot(c(none, some[1:10], list(NULL, NULL, NULL, NULL)))
  expect_match(out$undefined, "^15 of 29 bootstrap draws")
  expect_length(out$failed, 2L)
  expect_match(out$failed, "^4 of 14 eligible (additive|interaction) share")
  expect_equal(out$additive, limits((additive / between)[1:10]), tolerance = 1e-8)
  # With fewer than 10 other draws, or most of them failed, the shares have no interval. The
  # VPC keeps its own.
  for (refits in list(c(none, some[1:9]), c(none[1:5], some[1:12], rep(list(NULL), 14)))) {
    out <- boot(refits)
    expect_identical(c(out$additive, out$interaction), rep(NA_real_, 4))
    expect_match(out$undefined, "and the other (9|12) are too few")
    expect_true(all(is.finite(out$vpc)))
    expect_true(any(grepl("Additive share of between-strata variance: +[0-9.]+%$", out$printed)))
  }
  # Up to a quarter of the draws, as for failed refits, nothing is said.
  out <- boot(c(none[1:4], some[1:12]))
  expect_identical(c(out$undefined, out$failed), character())
  expect_equal(out$additive, limits((additive / between)[1:12]), tolerance = 1e-8)
})
