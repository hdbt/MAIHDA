# 2026-12-27: lme4 2.1-0 and later estimate the dispersion sigma^2 of a Gamma, an inverse Gaussian
# or a non-identity Gaussian glmer fit together with its variances and divide the working weights
# by it. The factors of such a fit hold the dispersion, so what multiplies them by sigma^2, as
# every other fit needs, counts it twice: lme4's ranef(condVar = TRUE)
# (https://github.com/lme4/lme4/issues/1071) and the package's maihda_lme4_combination_var().
# The standard errors of the strata were sigma times the right ones: of the 95% intervals of
# predict_maihda(type = "strata"), 31% held the effect of the stratum for a Gamma outcome with a
# dispersion of 0.04, and those of a Gaussian outcome with a log link were 501 times too wide once
# the outcome was multiplied by 1000. plot_prediction_deviation_panels() and the check for
# non-normal strata effects that a fit goes through had the same variances.
#
# lme4's simulate() draws an inverse Gaussian outcome with the variance mu^3 sigma / w in place of
# mu^3 sigma^2 / w (https://github.com/lme4/lme4/issues/1059), and a Gaussian glmer outcome
# without its prior weights w. The bootstraps of calculate_pcv() and pcv_importance() refit to
# these outcomes.
#
# The user's decisions: the package computes the standard errors of such a fit from its factors,
# and draws the outcomes of these two families itself.
#
# Which factors a fit has depends on the lme4 that made it. The tests put one fit into either form
# by hand, so they check the same whichever lme4 is installed.

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# The value of `expr` under a fixed seed; the caller's random numbers go on as if it had not run
# (see setup-seed.R). The data hold no random numbers and glmer() draws none.
with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit(if (had) {
    assign(".Random.seed", old, envir = globalenv())
  } else {
    rm(".Random.seed", envir = globalenv())
  })
  set.seed(seed)
  force(expr)
}

# 48 rows in 8 unequal strata and 3 places. The outcomes are quantiles of their distributions,
# in an order that follows neither.
strata_data <- function() {
  i <- seq_len(48)
  d <- data.frame(stratum = rep(1:8, c(3, 4, 6, 9, 5, 12, 7, 2)), place = rep(1:3, 16))
  d$x <- ((i * 17) %% 48 + 0.5) / 24 - 1
  d$w <- rep(c(1, 9), 24)
  p <- ((i * 29) %% 48 + 0.5) / 48
  mu <- exp(1 + 0.2 * d$x + c(-0.5, 0.3, 0.1, 0.6, -0.2, 0.4, -0.6, 0)[d$stratum])
  d$amount <- stats::qgamma(p, shape = 4, rate = 4 / mu)
  d$count <- stats::qpois(p, mu)
  d
}

# nAGQ = 0 makes these fits quick under lme4 2.1-0; it does not change what the factors hold.
glmer_fit <- function(formula, family = stats::Gamma("log"), weighted = FALSE) {
  d <- strata_data()
  if (!weighted) d$w <- 1
  quiet(lme4::glmer(formula, d, family, nAGQ = 0, weights = w))
}

# The weights of the rows on the scale of the linear predictor, without the dispersion.
row_weights <- function(fit) {
  family <- stats::family(fit)
  mu <- unname(stats::fitted(fit))
  unname(stats::weights(fit)) * family$mu.eta(family$linkfun(mu))^2 / family$variance(mu)
}

# `fit` at the variance parameters `theta`, with factors that hold the dispersion, as those of lme4
# 2.1-0 and later do (`held`), or without it, as before.
with_factors <- function(fit, held, theta) {
  pp <- fit@pp$copy()
  pp$setTheta(theta)
  pp$updateXwts(sqrt(row_weights(fit)) / if (held) stats::sigma(fit) else 1)
  pp$updateDecomp()
  fit@pp <- pp
  fit@theta <- theta
  dims <- fit@devcomp$dims
  dims <- dims[names(dims) != "dispProfile"]
  fit@devcomp$dims <- if (held) c(dims, dispProfile = 1L) else dims
  fit
}

# The covariance matrix of the random effects given the fixed ones (`given`) and of both together
# (`joint`), without the factors: the inverse of the precision in a regression on Z and X with the
# weights of the rows over the dispersion, plus that of the random effects, whose covariance
# matrix is `Sigma`.
by_hand <- function(fit, Sigma) {
  Z <- as.matrix(lme4::getME(fit, "Z"))
  design <- cbind(Z, as.matrix(lme4::getME(fit, "X")))
  precision <- crossprod(design * sqrt(row_weights(fit)) / stats::sigma(fit))
  b <- seq_len(ncol(Z))
  precision[b, b] <- precision[b, b] + solve(Sigma)
  list(given = unname(solve(precision[b, b])), joint = unname(solve(precision)), design = design)
}
# The covariance matrix that `theta` stands for: relative to the dispersion where the factors do
# not hold it.
covariance <- function(fit, held) {
  tcrossprod(as.matrix(lme4::getME(fit, "Lambda"))) * if (held) 1 else stats::sigma(fit)^2
}

test_that("the variances of the random effects count the dispersion once", {
  fit <- glmer_fit(amount ~ x + (1 | stratum) + (1 + x | place))
  expect_gt(abs(stats::sigma(fit) - 1), 0.3)
  for (held in c(TRUE, FALSE)) {
    model <- with_factors(fit, held, c(0.5, 0.3, 0.1, 0.2))
    expect_identical(maihda_lme4_factor_scale(model), if (held) 1 else stats::sigma(fit))
    hand <- by_hand(model, covariance(model, held))
    re <- lme4::ranef(model, condVar = TRUE)
    # Eight strata, then an intercept and a slope for each of three places.
    given <- diag(hand$given)
    expect_equal(maihda_lme4_ranef_var(model, re, "stratum"), matrix(given[1:8]),
                 tolerance = 1e-8)
    expect_equal(maihda_lme4_ranef_var(model, re, "place"),
                 matrix(given[9:14], ncol = 2, byrow = TRUE), tolerance = 1e-8)
    # The linear predictor of every row, with the fixed effects' uncertainty.
    D <- t(hand$design)
    expect_equal(maihda_lme4_combination_var(model, D[1:14, ], D[15:16, ]),
                 colSums(D * (hand$joint %*% D)), tolerance = 1e-8, check.attributes = FALSE)
    # What the check for normality divides the effects by.
    seen <- list()
    with_mocked_bindings(maihda_adequacy_checks(model),
                         maihda_re_standardize = function(blups, condvar, tau2) {
                           seen[[length(seen) + 1L]] <<- condvar
                           numeric(0)
                         })
    expect_equal(seen, list(given[1:8], given[c(9, 11, 13)], given[c(10, 12, 14)]),
                 tolerance = 1e-8)
  }
})

test_that("a factor with two terms has no variances, and the one after it its own", {
  fit <- glmer_fit(amount ~ x + (1 | stratum) + (0 + x | stratum) + (1 | place))
  model <- with_factors(fit, TRUE, c(0.5, 0.2, 0.3))
  re <- lme4::ranef(model, condVar = TRUE)
  # lme4 has no single array for the two terms.
  expect_null(maihda_lme4_ranef_var(model, re, "stratum"))
  expect_true(all(is.na(maihda_stratum_ranef_lme4(model, allow_slope_columns = TRUE)$se)))
  given <- diag(by_hand(model, covariance(model, TRUE))$given)
  expect_equal(maihda_lme4_ranef_var(model, re, "place"), matrix(given[17:19]), tolerance = 1e-8)
})

test_that("the strata table and the panels use them", {
  d <- strata_data()
  m <- quiet(fit_maihda(amount ~ x + (1 | stratum) + (1 | place), d, family = stats::Gamma("log"),
                        nAGQ = 0))
  fit <- m$model
  for (held in c(TRUE, FALSE)) {
    m$model <- with_factors(fit, held, c(0.5, 0.3))
    hand <- by_hand(m$model, covariance(m$model, held))
    se <- sqrt(diag(hand$given))

    table <- predict_maihda(m, type = "strata")
    expect_identical(table$stratum, as.character(1:8))
    expect_equal(table$se, se[1:8], tolerance = 1e-8)
    expect_equal(table$upper_95 - table$lower_95, 2 * 1.96 * se[1:8], tolerance = 1e-8)

    bars <- maihda_lme4_panel_interval(m$model, m$data, TRUE, "gaussian", strata = d$stratum)
    D <- vapply(1:8, function(s) colMeans(hand$design[d$stratum == s, ]), numeric(13))
    expect_equal(bars$ci_upper - bars$ci_lower,
                 2 * stats::qnorm(0.975) * sqrt(colSums(D * (hand$joint %*% D))),
                 tolerance = 1e-8)
  }
})

test_that("they hold on the fits of the installed lme4", {
  # Not on CRAN: what a later lme4 keeps in a fit is for the check runs to find.
  skip_on_cran()
  for (family in list(stats::Gamma("log"), stats::inverse.gaussian("log"),
                      stats::gaussian("log"))) {
    fit <- glmer_fit(amount ~ x + (1 | stratum), family, weighted = TRUE)
    variance <- as.numeric(lme4::VarCorr(fit)$stratum)
    expect_gt(variance, 0.01)
    se <- maihda_stratum_ranef_lme4(fit)$se
    if (maihda_glmer_dispersion_fixed(fit)) {
      own <- attr(lme4::ranef(fit, condVar = TRUE)$stratum, "postVar")
      expect_identical(se, sqrt(own[1, 1, ]))
    } else {
      expect_equal(se, sqrt(diag(by_hand(fit, diag(variance, 8))$given)), tolerance = 0.01)
    }
  }
})

test_that("a fit without a dispersion, and one of lmer(), has lme4's own variances", {
  d <- strata_data()
  fits <- list(quiet(lme4::lmer(amount ~ x + (1 | stratum) + (1 + x | place), d)),
               glmer_fit(count ~ x + (1 | stratum) + (1 + x | place), stats::poisson()))
  for (fit in fits) {
    expect_identical(maihda_lme4_factor_scale(fit), stats::sigma(fit))
    re <- lme4::ranef(fit, condVar = TRUE)
    of <- function(group, k) attr(re[[group]], "postVar")[k, k, ]
    expect_identical(maihda_lme4_ranef_var(fit, re, "stratum"), matrix(of("stratum", 1)))
    expect_identical(maihda_lme4_ranef_var(fit, re, "place"), cbind(of("place", 1), of("place", 2)))
  }
})

test_that("the search of a bootstrap refit starts in steps of one standard error", {
  fit <- glmer_fit(amount ~ 1 + (1 | stratum))
  for (held in c(TRUE, FALSE)) {
    model <- with_factors(fit, held, 0.4)
    pp <- model@pp
    intercepts <- NULL
    # Lowest where the search starts, so that none of its steps is longer than the first ones.
    maihda_refit_glmer_search(model, function(p) {
      intercepts <<- c(intercepts, p[2])
      sum((p - c(0.4, model@beta))^2)
    })
    expect_equal(max(abs(intercepts - model@beta)),
                 sqrt(by_hand(model, covariance(model, held))$joint[9, 9]), tolerance = 1e-6)
  }
})

test_that("maihda_rinvgauss() draws from the inverse Gaussian distribution", {
  # Its distribution function, with the mean m and the variance m^3 * phi.
  p_inverse_gaussian <- function(x, m, phi) {
    stats::pnorm((x / m - 1) / sqrt(phi * x)) +
      exp(2 / (phi * m) + stats::pnorm(-(x / m + 1) / sqrt(phi * x), log.p = TRUE))
  }
  n <- 50000
  for (at in list(c(1, 0.02), c(3, 0.5), c(0.2, 4), c(1000, 10))) {
    x <- with_seed(27, maihda_rinvgauss(rep(at[1], n), rep(at[2], n)))
    expect_true(all(is.finite(x) & x > 0))
    # Kolmogorov's distance is above 1.95 / sqrt(n) = 0.0087 in 1 sample of 1,000.
    distance <- max(abs(p_inverse_gaussian(sort(x), at[1], at[2]) - (seq_len(n) - 0.5) / n))
    expect_lt(distance, 0.0087)
  }
  # One draw for each mean and dispersion, whatever their order.
  x <- with_seed(27, maihda_rinvgauss(c(1, 100, 1, 100), c(1e-8, 1e-10, 1e-10, 1e-8)))
  expect_equal(x, c(1, 100, 1, 100), tolerance = 0.01)
  # Links other than the log can give a mean that is not positive.
  expect_silent(x <- with_seed(27, maihda_rinvgauss(c(rep(-3, 20), 0, NA, 1), rep(2, 23))))
  expect_identical(is.na(x), rep(c(TRUE, FALSE), c(22, 1)))
})

test_that("the simulated outcomes have the variance of the model", {
  # With a stratum variance of zero, the mean of every simulated outcome is known.
  simulated <- function(family, weighted) {
    model <- with_factors(glmer_fit(amount ~ 1 + (1 | stratum), family, weighted), FALSE, 0)
    y <- as.matrix(with_seed(27, maihda_simulate_lme4(model, 400)))
    mu <- unname(exp(lme4::fixef(model)))
    list(y = y, mu = mu, squares = rowMeans((y - mu)^2) / family$variance(mu) /
           stats::sigma(model)^2)
  }
  w <- strata_data()$w
  inverse_gaussian <- stats::inverse.gaussian("log")

  # Without weights, then with weights of 1 and 9. The limits are more than four standard errors
  # away; lme4's inverse Gaussian draws have 1 / sigma times the variance, 1.3 to 3.2 here.
  one <- simulated(inverse_gaussian, FALSE)
  expect_identical(dim(one$y), c(48L, 400L))
  expect_true(all(one$y > 0))
  expect_lt(abs(mean(one$y) / one$mu - 1), 0.05)
  expect_lt(abs(mean(one$squares) - 1), 0.2)
  for (family in list(inverse_gaussian, stats::gaussian("log"))) {
    # lme4 warns that it ignores the weights of the Gaussian outcomes it draws.
    expect_silent(two <- simulated(family, TRUE))
    expect_lt(abs(mean(two$y) / two$mu - 1), 0.05)
    expect_lt(max(abs(tapply(two$squares * w, w, mean) - 1)), 0.2)
  }

  # lme4 draws the others: a Gaussian glmer outcome without weights, and every other family.
  expect_null(maihda_lme4_simulation_weights(
    glmer_fit(amount ~ 1 + (1 | stratum), stats::gaussian("log"))))
  expect_null(maihda_lme4_simulation_weights(
    glmer_fit(amount ~ 1 + (1 | stratum), weighted = TRUE)))
  expect_null(maihda_lme4_simulation_weights(
    glmer_fit(count ~ 1 + (1 | stratum), stats::poisson(), weighted = TRUE)))
})
