# 2026-12-28: what fit_maihda() records as a singular fit, for a glmer model with a dispersion
# parameter (Gamma, inverse Gaussian, Gaussian with a non-identity link). lme4 calls a fit singular
# when an entry of theta is below 1e-4. For these models theta holds standard deviations on the
# scale of the link, and under any link but the log that scale changes with the unit of the
# outcome. The nine strata of the first outcome below differ by up to a factor of two. Under
# Gamma("inverse") lme4 2.1-0 finds an SD of 0.0107 among them for a mean of 20 and of 1.07e-5 for
# a mean of 20,000, and print() said "Singular fit" of the second. It went wrong the other way too:
# a zero variance that the optimiser leaves just off zero passed as sound under Gamma("identity")
# where the outcome is large. A block with a random slope, which the package judges itself with
# nAGQ of 1 or more, was called singular for an outcome in the tens or hundreds though lme4 did
# not say so.
#
# The record now takes these standard deviations relative to the level-1 one on the scale of the
# link, the yardstick of the PCV functions' zero-variance test. Where lme4 differs, its verdict is
# in `lme4_singular`, print() reports it and lme4's message at the fit is held back.
#
# The verdicts are tested on fits placed at a given theta, by an optimiser that returns its start:
# where a real one stops depends on the lme4 version and on the machine. The outcome of these fits
# has the same values in every stratum, so that every stratum effect is zero whatever theta is,
# the fitted values are the mean, and the level-1 SD follows from the data by hand.
#
# No random numbers are drawn here, so the later test files find the stream as it was.

# 6 strata of 8 rows. `x` is uncorrelated with the outcome within each stratum; its mean is 3.
su28_data <- function(mean) {
  shape <- stats::qgamma(stats::ppoints(8), shape = 25, rate = 25)
  x <- 3 + 0.4 * stats::resid(stats::lm((1:8)^2 ~ shape))
  d <- expand.grid(i = 1:8, stratum = factor(1:6))
  d$y <- mean * shape[d$i]
  d$x <- unname(x)[d$i]
  d$site <- factor((d$i + as.integer(d$stratum)) %% 4)
  d
}

# The slope d eta / d mu of each link, by hand.
su28_link_slope <- list(log = function(mu) 1 / mu, identity = function(mu) 1,
                        inverse = function(mu) 1 / mu^2, "1/mu^2" = function(mu) 2 / mu^3,
                        logit = function(mu) 1 / (mu * (1 - mu)))

# The level-1 SD of these rows on the scale of the link.
su28_level1 <- function(d, family) {
  sqrt(mean((d$y - mean(d$y))^2)) * su28_link_slope[[family$link]](mean(d$y))
}

# An optimiser that returns its start.
su28_keep <- function(par, fn, lower, upper, control = list(), ...) {
  list(par = par, fval = fn(par), conv = 0L, message = "start kept")
}

# A glmer fit at the variance parameters `theta`, its fixed intercept at the mean of the outcome.
su28_placed <- function(theta, d, family, random = "(1 | stratum)", nAGQ = 0L, outcome = "y") {
  control <- lme4::glmerControl(optimizer = su28_keep, boundary.tol = 0, calc.derivs = FALSE,
                                nAGQ0initStep = nAGQ == 0L)
  start <- list(theta = theta)
  if (nAGQ > 0L) {
    start$fixef <- family$linkfun(mean(d[[outcome]]))
  }
  suppressWarnings(suppressMessages(lme4::glmer(
    stats::as.formula(paste(outcome, "~ 1 +", random)), data = d, family = family, nAGQ = nAGQ,
    start = start, control = control)))
}

# The theta of a (1 + x | stratum) block whose factor is diag(`entries`) with `x` centred and scaled.
su28_slope_theta <- function(entries, x) {
  to_formula <- matrix(c(1, 0, -mean(x) / stats::sd(x), 1 / stats::sd(x)), 2)
  factor <- maihda_reexpress_block_factor(diag(entries), to_formula)
  factor[lower.tri(factor, diag = TRUE)]
}

# What print() says about a fit, as one line.
su28_said <- function(diagnostics) {
  gsub("\\s+", " ", paste(maihda_format_fit_diagnostics(diagnostics), collapse = " "))
}

# The messages and warnings of `expr` beside its value.
su28_heard <- function(expr) {
  heard <- character(0)
  value <- withCallingHandlers(
    expr,
    message = function(m) {
      heard <<- c(heard, conditionMessage(m))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      heard <<- c(heard, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  list(value = value, heard = heard)
}

test_that("the record of a sound fit is the same in every unit of the outcome", {
  # 9 strata of g x r, each with the same 8 quantiles about a mean of its own.
  d <- expand.grid(i = 1:8, g = c("a", "b", "c"), r = c("u", "v", "w"))
  level <- c(0.70, 0.85, 1.05, 0.95, 1.40, 1.15, 0.90, 1.25, 0.75)
  cost <- level[as.integer(interaction(d$g, d$r))] *
    stats::qgamma(stats::ppoints(8), shape = 25, rate = 25)[d$i]
  fit <- function(mean) {
    d$cost <- mean * cost
    su28_heard(fit_maihda(cost ~ 1 + (1 | g:r), data = d, engine = "lme4",
                          family = stats::Gamma(), nAGQ = 0))
  }
  tens <- fit(20)
  thousands <- fit(20000)

  # The case at issue: lme4's own test calls the second fit singular and not the first.
  expect_false(lme4::isSingular(tens$value$model))
  expect_true(lme4::isSingular(thousands$value$model))
  for (h in list(tens, thousands)) {
    expect_false(h$value$diagnostics$singular)
    expect_identical(h$value$diagnostics$singular_terms, character(0))
    expect_false(any(grepl("singular", h$heard)))
    expect_false(any(grepl("Singular fit", utils::capture.output(print(h$value)))))
  }
  expect_null(tens$value$diagnostics$lme4_singular)
  expect_false(grepl("singular", su28_said(tens$value$diagnostics)))
  expect_true(thousands$value$diagnostics$lme4_singular)
  expect_match(
    su28_said(thousands$value$diagnostics),
    paste("lme4 reports a singular fit, by a test that depends on the unit of the outcome;",
          "relative to the level-1 standard deviation on the link scale, no random-effects",
          "block is at the boundary."), fixed = TRUE)
  expect_match(paste(utils::capture.output(print(thousands$value)), collapse = " "),
               "lme4 reports a singular fit, by a test that depends on the unit of the outcome",
               fixed = TRUE)
})

test_that("a fit is singular below 1e-4 of the level-1 SD on the scale of the link", {
  families <- list(
    stats::gaussian("log"), stats::gaussian("inverse"),
    stats::Gamma("log"), stats::Gamma("inverse"), stats::Gamma("identity"),
    stats::inverse.gaussian("log"), stats::inverse.gaussian("1/mu^2"),
    stats::inverse.gaussian("inverse"), stats::inverse.gaussian("identity"),
    stats::gaussian("logit"))
  sides <- character(0)
  for (family in families) {
    # Under the logit the outcome is a share, which has no unit.
    for (mean in if (family$link == "logit") 0.05 else c(0.05, 20)) {
      d <- su28_data(mean)
      level1 <- su28_level1(d, family)
      for (share in c(0.5e-4, 2e-4)) {
        info <- paste(family$family, family$link, "mean", mean, "share", share)
        fit <- su28_placed(share * level1, d, family)
        expect_equal(unname(lme4::getME(fit, "theta")) / level1 * 1e4, share * 1e4, info = info)
        record <- maihda_fit_diagnostics(fit)
        singular <- share < 1e-4
        expect_identical(record$singular, singular, info = info)
        expect_identical(record$singular_terms, if (singular) "stratum" else character(0),
                         info = info)
        expect_identical(record$stratum_singular, if (singular) TRUE else NA, info = info)
        # lme4's own verdict is kept where it is the other one.
        lme4s <- share * level1 < 1e-4
        expect_identical(record$lme4_singular, if (lme4s != singular) lme4s, info = info)
        expect_identical(record$lme4_singular_units,
                         if (lme4s != singular) {
                           if (family$link %in% c("log", "logit")) character(0) else "outcome"
                         }, info = info)
        if (lme4s != singular) {
          sides <- c(sides, if (lme4s) "lme4 only" else "record only")
        }
      }
    }
  }
  # Both kinds of disagreement are among them.
  expect_setequal(sides, c("lme4 only", "record only"))
})

test_that("a random slope is judged at 0.01 of the level-1 SD in its centred and scaled terms", {
  family <- stats::Gamma("inverse")
  for (mean in c(0.05, 20)) {
    d <- su28_data(mean)
    level1 <- su28_level1(d, family)
    for (share in c(0.005, 0.02)) {
      info <- paste("mean", mean, "share", share)
      fit <- su28_placed(su28_slope_theta(c(0.02, share) * level1, d$x), d, family,
                         random = "(1 + x | stratum)", nAGQ = 1L)
      record <- maihda_fit_diagnostics(fit, searched = TRUE)
      singular <- share < 0.01
      expect_identical(record$singular, singular, info = info)
      expect_identical(record$singular_terms, if (singular) "stratum" else character(0),
                       info = info)
      lme4s <- lme4::isSingular(fit)
      expect_identical(record$lme4_singular, if (lme4s != singular) lme4s, info = info)
      expect_identical(record$lme4_singular_units,
                       if (lme4s != singular) c("outcome", "covariates"), info = info)
      # A growth model's time is centred and scaled at the fit, and its blocks keep the line of
      # 1e-4: neither share is below that.
      growth <- maihda_fit_diagnostics(fit, longitudinal_info = list(id = "stratum", time = "x"))
      expect_false(growth$singular, info = info)
    }
  }
})

test_that("only the block at the boundary is named", {
  family <- stats::Gamma("inverse")
  d <- su28_data(20)
  level1 <- su28_level1(d, family)
  # The stratum's entry comes first: it has more levels.
  random <- "(1 | stratum) + (1 | site)"
  sound <- maihda_fit_diagnostics(su28_placed(c(2e-4, 2e-4) * level1, d, family, random))
  expect_false(sound$singular)
  site <- maihda_fit_diagnostics(su28_placed(c(2e-4, 0.5e-4) * level1, d, family, random))
  expect_true(site$singular)
  expect_identical(site$singular_terms, "site")
  expect_false(site$stratum_singular)
  stratum <- maihda_fit_diagnostics(su28_placed(c(0.5e-4, 2e-4) * level1, d, family, random))
  expect_identical(stratum$singular_terms, "stratum")
  expect_true(stratum$stratum_singular)
})

test_that("blocks held as standard deviations and a correlation are judged the same way", {
  skip_if(utils::packageVersion("lme4") < "2.0")
  family <- stats::Gamma("inverse")
  for (mean in c(0.05, 20)) {
    d <- su28_data(mean)
    level1 <- su28_level1(d, family)
    verdict <- function(parameters, random) {
      maihda_fit_diagnostics(su28_placed(parameters, d, family, random))$singular
    }
    expect_false(verdict(c(2, 2) * 1e-4 * level1, "diag(1 + x | stratum)"))
    expect_true(verdict(c(2, 0.5) * 1e-4 * level1, "diag(1 + x | stratum)"))
    expect_false(verdict(c(c(2, 2) * 1e-4 * level1, 0.3), "cs(1 + x | stratum)"))
    expect_true(verdict(c(c(2, 0.5) * 1e-4 * level1, 0.3), "cs(1 + x | stratum)"))
    # A correlation has no unit: it is at its bound in every one.
    expect_true(verdict(c(c(2, 2) * 1e-4 * level1, 1 - 1e-5), "cs(1 + x | stratum)"))
    expect_true(verdict(c(c(2, 2) * 1e-4 * level1, -1 + 1e-5), "cs(1 + x | stratum)"))
  }
})

test_that("the test is lme4's for a fit without a dispersion parameter", {
  d <- su28_data(20)
  d$n <- stats::qpois(stats::ppoints(8), 4)[d$i]
  d$size <- 12L
  for (family in list(stats::poisson(), MASS::negative.binomial(5))) {
    for (theta in c(0.9e-4, 1.1e-4)) {
      record <- maihda_fit_diagnostics(su28_placed(theta, d, family, outcome = "n"))
      expect_identical(record$singular, theta < 1e-4, info = family$family)
      expect_null(record$lme4_singular)
    }
  }
  counts <- su28_placed(0.5, d, stats::poisson(), outcome = "n")
  shares <- suppressMessages(lme4::glmer(cbind(n, size - n) ~ 1 + (1 | stratum), data = d,
                                         family = stats::binomial, nAGQ = 0))
  linear <- suppressMessages(lme4::lmer(y ~ 1 + (1 | stratum), data = d))
  for (fit in list(counts, shares, linear)) {
    expect_identical(maihda_lme4_theta_unit(fit), 1)
  }
  # A sound slope on a covariate in large units, which lme4's test fires on: the record and its
  # sentence are those of any such fit.
  d$z <- 1e5 * d$x
  slope <- su28_placed(su28_slope_theta(c(0.5, 0.5), d$z), d, stats::poisson(),
                       random = "(1 + z | stratum)", nAGQ = 1L, outcome = "n")
  record <- maihda_fit_diagnostics(slope, searched = TRUE)
  expect_false(record$singular)
  expect_true(record$lme4_singular)
  expect_null(record$lme4_singular_units)
  expect_match(su28_said(record), "taking its test in the units of the formula", fixed = TRUE)
  # A fit at a stratum variance of zero: lme4's message is passed on, and nothing else is recorded.
  zero <- su28_heard(fit_maihda(
    n ~ 1 + (1 | stratum), data = d, engine = "lme4", family = "poisson", nAGQ = 0,
    start = list(theta = 0),
    control = lme4::glmerControl(optimizer = su28_keep, boundary.tol = 0)))
  expect_true(zero$value$diagnostics$singular)
  expect_null(zero$value$diagnostics$lme4_singular)
  expect_true(any(grepl("boundary (singular) fit", zero$heard, fixed = TRUE)))
})

test_that("without a level-1 SD the test is lme4's", {
  d <- su28_data(20)
  family <- stats::Gamma("inverse")
  fit <- su28_placed(1e-5, d, family)
  expect_false(maihda_fit_diagnostics(fit)$singular)
  # Two fits that lme4 calls sound; in the second the package judges a slope.
  sound <- list(su28_placed(0.05, d, family),
                su28_placed(su28_slope_theta(c(0.05, 0.05), d$x), d, family,
                            random = "(1 + x | stratum)", nAGQ = 1L))
  variance <- NA_real_
  local_mocked_bindings(maihda_boundary_residual_variance_lme4 = function(model) variance)
  for (value in c(NA, 0, Inf)) {
    variance <- as.numeric(value)
    record <- maihda_fit_diagnostics(fit)
    expect_true(record$singular, info = paste(value))
    expect_null(record$lme4_singular)
    for (one in sound) {
      expect_false(maihda_fit_diagnostics(one, searched = TRUE)$singular, info = paste(value))
    }
  }
  # Nor is a fit whose parameters cannot be read left without a verdict.
  variance <- 1e-4
  expect_false(maihda_fit_diagnostics(fit)$singular)
  local_mocked_bindings(maihda_lme4_parameters = function(model) stop("cannot be read"))
  expect_true(maihda_fit_diagnostics(fit)$singular)
})

test_that("lme4's message is held back only where such a fit's record overrules it", {
  singular <- simpleMessage("boundary (singular) fit: see help('isSingular')\n")
  as_warning <- simpleWarning("boundary (singular) fit: see help('isSingular')")
  other <- simpleWarning("Model failed to converge with max|grad| = 0.1")
  conditions <- list(singular, as_warning, other)
  record <- function(...) c(list(converged = TRUE), list(...))
  passed <- function(diagnostics) maihda_lme4_conditions_passed_on(conditions, diagnostics)

  overruled <- record(singular = FALSE, lme4_singular = TRUE, lme4_singular_units = "outcome")
  expect_identical(passed(overruled), list(other))
  overruled$lme4_singular_units <- character(0)
  expect_identical(passed(overruled), list(other))
  # The two agree, the record is the stricter one, or the fit has no dispersion.
  expect_identical(passed(record(singular = TRUE)), conditions)
  expect_identical(passed(record(singular = TRUE, lme4_singular = FALSE,
                                 lme4_singular_units = "outcome")), conditions)
  expect_identical(passed(record(singular = FALSE, lme4_singular = TRUE)), conditions)
  expect_null(maihda_lme4_conditions_passed_on(NULL, overruled))
})

test_that("print() says what lme4's test depends on", {
  record <- function(units) {
    list(engine = "lme4", singular = FALSE, converged = TRUE, lme4_singular = TRUE,
         lme4_singular_units = units)
  }
  verdict <- paste("; relative to the level-1 standard deviation on the link scale, no",
                   "random-effects block is at the boundary.")
  by <- ", by a test that depends on the"
  sentences <- list(
    list("outcome", paste(by, "unit of the outcome")),
    list(c("outcome", "covariates"), paste(by, "units of the outcome and covariates")),
    list("covariates", paste(by, "units of the covariates")),
    list(character(0), ""))
  for (case in sentences) {
    expect_match(su28_said(record(case[[1]])),
                 paste0("lme4 reports a singular fit", case[[2]], verdict), fixed = TRUE)
  }
  # Where only the package calls the fit singular, its usual note stands alone.
  zero <- record("outcome")
  zero[c("singular", "singular_terms", "stratum_singular", "lme4_singular")] <-
    list(TRUE, "stratum", TRUE, FALSE)
  expect_match(su28_said(zero), "Singular fit: the random-effects block for 'stratum'",
               fixed = TRUE)
  expect_false(grepl("lme4 reports", su28_said(zero)))
  # A fit without a dispersion keeps its own sentence.
  expect_match(su28_said(record(NULL)),
               "lme4 reports a singular fit, taking its test in the units of the formula;",
               fixed = TRUE)
})
