# 2026-12-27: calculate_pcv(), stepwise_pcv() and pcv_importance() call a between-stratum variance
# zero when the stratum SD is below 1e-4 of the level-1 SD. For a glmer model with a dispersion
# parameter (Gaussian with a non-identity link, Gamma, inverse Gaussian) they took sigma for the
# level-1 SD. That is on the scale of the outcome, and the stratum SD on that of the link, so the
# answer changed with the unit of the outcome. For the first outcome below, under gaussian("log")
# and lme4 2.0-1 or later, the PCV was 0.70 in thousands, and in single units the three functions
# stopped with "at the zero boundary". It went wrong the other way too: under Gamma("identity"),
# for an outcome with a large mean, the small variance that lme4's optimiser can leave where the
# strata do not differ passed as real.
#
# The level-1 SD is now that of the working residuals, which is on the scale of the link. lme4's
# isSingular() is no reference here: it tests theta, which depends on the unit as well under any
# link but the log.
#
# lme4 estimates these variances differently from one version to the next (see
# test-audit-2026-12-26-lme4-scale-family-variance.R), so the tests assert none.
#
# The data hold no random numbers and lme4 draws none, so this file leaves the stream the later
# test files read as it found it (see setup-seed.R).

# An outcome in 9 strata of g x r that differ by both and by their interaction, with the same 10
# quantiles of the residual in each. The residual SD is 1.5% of the mean: with much more, an
# lme4 before 2.1-0 puts these variances at zero itself in single units.
zu27_data <- function(mean) {
  d <- expand.grid(i = 1:10, g = c("a", "b", "c"), r = c("u", "v", "w"))
  level <- c(-0.3, 0, 0.3)[as.integer(d$g)] + c(-0.2, 0.05, 0.15)[as.integer(d$r)] +
    c(0.12, -0.1, 0.02, -0.08, 0.11, -0.05, -0.04, 0.03, -0.01)[as.integer(interaction(d$g, d$r))]
  d$y <- mean * exp(level) * (1 + 0.015 * stats::qnorm(stats::ppoints(10))[d$i])
  suppressMessages(make_strata(d, c("g", "r")))$data
}

# The gaussian("log") model of that outcome with `terms` as its fixed part, fitted once. Each fit
# says that its lme4 estimated the dispersion, which keeps the warning about an older one away.
# nAGQ = 0 makes the fits quick under lme4 2.1-0.
zu27_fits <- new.env()
zu27_fit <- function(mean, terms) {
  key <- paste(mean, terms)
  if (is.null(zu27_fits[[key]])) {
    model <- suppressMessages(fit_maihda(
      stats::as.formula(paste("y ~", terms, "+ (1 | stratum)")), data = zu27_data(mean),
      family = stats::gaussian(link = "log"), nAGQ = 0))
    dims <- model$model@devcomp$dims
    model$model@devcomp$dims <- c(dims[names(dims) != "dispProfile"], dispProfile = 1L)
    zu27_fits[[key]] <- model
  }
  zu27_fits[[key]]
}

# What print() says, without the numbers.
zu27_text <- function(x) {
  lines <- cli::ansi_strip(utils::capture.output(print(x)))
  gsub("\\s+", " ", gsub("[0-9.]+", "#", paste(lines, collapse = " ")))
}

test_that("the PCV and what is said about it do not follow the unit of the outcome", {
  thousands <- list(null = zu27_fit(500, "1"), adjusted = zu27_fit(500, "g"))
  single <- list(null = zu27_fit(5e5, "1"), adjusted = zu27_fit(5e5, "g"))

  # The case at issue: lme4 finds a variance in both models, and theta, the stratum SD on the
  # log scale since lme4 2.0-1, is below 1e-4 of sigma.
  for (model in single) {
    theta <- unname(lme4::getME(model$model, "theta"))
    expect_gt(theta, 0.01)
    expect_lt(theta, 1e-4 * stats::sigma(model$model))
  }

  small <- calculate_pcv(thousands$null, thousands$adjusted)
  large <- calculate_pcv(single$null, single$adjusted)
  # An lme4 before 2.1-0 moves the PCV itself a little with the unit.
  expect_lt(abs(large$pcv - small$pcv), 0.02)
  expect_false(small$adjusted_at_boundary)
  expect_false(large$adjusted_at_boundary)
  expect_identical(zu27_text(large), zu27_text(small))

  local_mocked_bindings(fit_maihda = function(formula, ...) {
    if ("g" %in% all.vars(formula)) single$adjusted else single$null
  })
  steps <- stepwise_pcv(zu27_data(5e5), "y", "g", family = stats::gaussian(link = "log"))
  expect_length(attr(steps, "boundary_steps"), 0)
  expect_equal(steps$Step_PCV, c(0, large$pcv))
  expect_equal(steps$Total_PCV, c(0, large$pcv))
  shares <- pcv_importance(zu27_data(5e5), "y", "g", family = stats::gaussian(link = "log"))
  expect_false(shares$full_at_boundary)
  expect_equal(shares$total_pcv, large$pcv)
})

test_that("a bootstrap draw is not left out for the unit of the outcome", {
  null <- zu27_fit(5e5, "1")$model
  adjusted <- zu27_fit(5e5, "g")$model
  # A refit that ends where the fit did.
  local_mocked_bindings(maihda_refit_draw = function(model, newresp) model)
  draw <- maihda_pcv_draw(NULL, null, adjusted, NULL)
  expect_false(draw$boundary)
  expect_true(is.finite(draw$pcv))
  expect_false(maihda_importance_draw(NULL, list("0" = null, "1" = adjusted))$null_at_boundary)
})

# TRUE when the test calls an SD just below 1e-4 of `level1` zero and one just above it not.
zu27_turns_at <- function(fit, level1) {
  sd <- NULL
  local_mocked_bindings(maihda_stratum_variance_lme4 = function(model, ...) sd^2)
  sd <- 0.99e-4 * level1
  below <- maihda_stratum_at_boundary_lme4(fit)
  sd <- 1.01e-4 * level1
  below && !maihda_stratum_at_boundary_lme4(fit)
}

# 6 strata of 5 rows, whose outcomes have a mean of about 20: far enough from 1 to tell the
# scale of the outcome from that of the link.
zu27_small <- function() {
  p <- stats::ppoints(5)
  d <- expand.grid(i = 1:5, stratum = factor(1:6))
  mean <- 20 * exp(c(-0.3, 0.1, 0.25, -0.1, 0.35, -0.3))[as.integer(d$stratum)]
  d$pos <- mean * stats::qgamma(p[d$i], shape = 25, rate = 25)
  d$cnt <- stats::qpois(p[d$i], mean)
  d$num <- mean + 4 * stats::qnorm(p[d$i])
  d$size <- 40L
  d$wt <- c(3, 1, 0.5, 2, 5)[d$i]
  d
}
zu27_glmer <- function(formula, family) {
  suppressMessages(lme4::glmer(formula, data = zu27_small(), family = family, nAGQ = 0))
}

test_that("the zero test compares with the level-1 SD on the scale of the link", {
  d <- zu27_small()
  # The variance function and the slope d mu / d eta, by hand.
  variance <- list(gaussian = function(mu) 1, Gamma = function(mu) mu^2,
                   inverse.gaussian = function(mu) mu^3)
  slope <- list(log = function(mu) mu, identity = function(mu) 1, inverse = function(mu) mu^2,
                "1/mu^2" = function(mu) mu^3 / 2)
  families <- list(
    stats::gaussian("log"), stats::gaussian("inverse"),
    stats::Gamma("log"), stats::Gamma("inverse"), stats::Gamma("identity"),
    stats::inverse.gaussian("log"), stats::inverse.gaussian("1/mu^2"),
    stats::inverse.gaussian("inverse"), stats::inverse.gaussian("identity"))
  for (family in families) {
    info <- paste(family$family, family$link)
    fit <- suppressMessages(lme4::glmer(pos ~ 1 + (1 | stratum), data = d, family = family,
                                        weights = wt, nAGQ = 0))
    mu <- stats::fitted(fit)
    v <- variance[[family$family]](mu)
    dispersion <- mean(d$wt * (d$pos - mu)^2 / v)
    level1 <- sqrt(dispersion / mean(d$wt * slope[[family$link]](mu)^2 / v))
    expect_true(zu27_turns_at(fit, level1), info = info)
    # Under an identity link, a refit by lme4 2.1-0 leaves sigma at 1.
    fit@devcomp$cmp[["sigmaML"]] <- 1
    expect_identical(stats::sigma(fit), 1)
    expect_true(zu27_turns_at(fit, level1), info = info)
  }
})

test_that("the zero test is as before for the other lme4 fits", {
  linear <- lme4::lmer(num ~ 1 + (1 | stratum), data = zu27_small())
  expect_true(zu27_turns_at(linear, stats::sigma(linear)))
  # Without a dispersion parameter, glmer's sigma is 1.
  counts <- list(poisson = zu27_glmer(cnt ~ 1 + (1 | stratum), stats::poisson()),
                 binomial = zu27_glmer(cbind(cnt, size - cnt) ~ 1 + (1 | stratum),
                                       stats::binomial()),
                 negbinomial = zu27_glmer(cnt ~ 1 + (1 | stratum), MASS::negative.binomial(5)))
  for (family in names(counts)) {
    expect_true(zu27_turns_at(counts[[family]], 1), info = family)
  }
})

test_that("what the optimiser leaves of a zero variance does not pass as a variance", {
  # Strata that do not differ in an outcome with a mean of a million.
  d <- zu27_small()
  d$y <- 1e6 * stats::qgamma(stats::ppoints(5)[d$i], shape = 25, rate = 25)
  d$g <- d$stratum %in% 1:3
  fit <- function(formula) {
    suppressMessages(fit_maihda(formula, data = d, family = stats::Gamma(link = "identity"),
                                nAGQ = 0))
  }
  null <- fit(y ~ 1 + (1 | stratum))
  adjusted <- fit(y ~ g + (1 | stratum))
  # lme4 2.0-1 has stopped at an SD of 0.009 for this outcome. Where it stops depends on the
  # machine, so the SDs are written in here.
  local_mocked_bindings(maihda_stratum_variance_lme4 = function(model, ...) {
    if ("g" %in% all.vars(stats::formula(model))) 0.003^2 else 0.009^2
  })
  expect_error(calculate_pcv(null, adjusted), "in model1 is at the zero boundary")
})
