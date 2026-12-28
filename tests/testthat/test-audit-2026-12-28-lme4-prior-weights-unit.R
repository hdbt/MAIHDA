# 2026-12-28: lme4 2.1-0 and later estimate the dispersion of a Gamma, an inverse Gaussian or a
# non-identity Gaussian glmer model together with its variances, as the deviance over the sum of
# the prior weights where the number of rows belongs (https://github.com/lme4/lme4/issues/1061).
# So the results of fit_maihda(weights = ) followed the unit of the weights, without a warning.
# For rows that are means of 5 to 35 persons, with weights = n, the 95% intervals of the strata
# held the true effect in 25% to 30% of the strata, and the PCV of a Gamma model was 0.69 where
# maximum likelihood gives 0.95. Weights that add up to less than the rank of the design, such as
# shares of a total, left a between-stratum variance of 0, or under gaussian("log") one that was
# many times too large.
#
# The user's decision: fit_maihda() divides the weights of such a model by their mean over the
# rows it fits. An older lme4 holds the dispersion at 1 and is wrong with either weights, so it
# gets them as they are, and calculate_pcv() goes on warning about it.
#
# The data hold no random numbers and lme4 draws none, so this file leaves the stream the later
# test files read as it found it (see setup-seed.R).

quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# The first lme4 that estimates the dispersion. The package looks for the option that turns this
# off: were lme4 to rename it, these tests would fail and not be skipped.
estimates_dispersion <- utils::packageVersion("lme4") >= "2.1-0"

# 48 rows in 8 strata, each the mean of 5 to 35 persons, 20 on average: quantiles of a Gamma
# distribution with a dispersion of 1.5 / persons, in an order that follows neither.
weighted_rows <- function() {
  i <- seq_len(48)
  d <- data.frame(stratum = rep(1:8, each = 6), g = rep(rep(0:1, each = 6), 4))
  d$persons <- c(12, 33, 8, 27, 19, 5, 30, 16, 24, 10, 35, 21)[(i * 7) %% 12 + 1]
  mean <- exp(1 + c(-0.6, 0.3, 0.1, 0.6, -0.2, 0.4, -0.45, 0)[d$stratum])
  d$y <- mean * stats::qgamma(((i * 29) %% 48 + 0.5) / 48, shape = d$persons / 1.5,
                              rate = d$persons / 1.5)
  d
}

# The model of these rows under the log link of `family`, with weights = persons / unit, fitted
# once. nAGQ = 0 makes the fits quick under lme4 2.1-0.
fits <- new.env()
weighted_fit <- function(family, unit = 1, terms = "1") {
  key <- paste(family, unit, terms)
  if (is.null(fits[[key]])) {
    d <- weighted_rows()
    d$w <- d$persons / unit
    fits[[key]] <- quiet(fit_maihda(
      stats::as.formula(paste("y ~", terms, "+ (1 | stratum)")), data = d,
      family = do.call(family, list(link = "log")), weights = w, nAGQ = 0))
  }
  fits[[key]]
}

weights_of <- function(model) unname(stats::weights(model$model))

test_that("the variance and standard errors of the strata do not follow the unit of the weights", {
  skip_if_not(estimates_dispersion, "an lme4 that estimates the dispersion")
  # The median standard error of a stratum effect at the maximum likelihood estimates, which come
  # from a direct integration over the effect of each stratum.
  reference <- c(Gamma = 0.1120, inverse.gaussian = 0.1218, gaussian = 0.1098)
  for (family in names(reference)) {
    persons <- weighted_fit(family)
    # A sum of 0.94, below the rank of the design.
    small <- weighted_fit(family, unit = 1024)
    strata <- predict_maihda(persons, type = "strata")
    expect_equal(predict_maihda(small, type = "strata"), strata, tolerance = 1e-4)
    expect_lt(abs(maihda_stratum_variance_lme4(small$model) /
                    maihda_stratum_variance_lme4(persons$model) - 1), 1e-3)
    expect_lt(abs(stats::median(strata$se) / reference[[family]] - 1), 0.2)
  }
})

test_that("the PCV does not follow the unit of the weights", {
  skip_if_not(estimates_dispersion, "an lme4 that estimates the dispersion")
  pcv <- function(null_unit, adjusted_unit) {
    calculate_pcv(weighted_fit("Gamma", null_unit), weighted_fit("Gamma", adjusted_unit, "g"))$pcv
  }
  # 0.6588 by maximum likelihood.
  expect_lt(abs(pcv(1, 1) - 0.6588), 0.04)
  expect_lt(abs(pcv(1024, 1024) - pcv(1, 1)), 1e-3)
  # The same weights in two units are the same weights.
  expect_lt(abs(pcv(1, 1024) - pcv(1, 1)), 1e-3)
})

test_that("two models are compared by the weights they were given", {
  d <- weighted_rows()
  linear <- function(unit, terms = "1") {
    d$w <- d$persons / unit
    quiet(fit_maihda(stats::as.formula(paste("y ~", terms, "+ (1 | stratum)")), d, weights = w))
  }
  # An lmer fit keeps its weights, and so does a glmer fit whose dispersion lme4 holds at 1.
  expect_error(calculate_pcv(linear(1), linear(2, "g")), "same prior weights")
  if (!estimates_dispersion) {
    expect_error(calculate_pcv(weighted_fit("Gamma"), weighted_fit("Gamma", 2, "g")),
                 "same prior weights")
  }
  skip_if_not(estimates_dispersion, "an lme4 that estimates the dispersion")
  gamma_fit <- function(terms, ...) {
    formula <- stats::as.formula(paste("y ~", terms, "+ (1 | stratum)"))
    quiet(do.call(fit_maihda, list(formula, d, family = stats::Gamma("log"), nAGQ = 0, ...)))
  }
  # Beside such a model, one whose weights were scaled still has the same ones, and
  # calculate_pcv() can say what is wrong with the pair.
  held <- gamma_fit("1", weights = d$persons,
                    control = lme4::glmerControl(disp_method = "old/buggy"))
  expect_warning(calculate_pcv(held, weighted_fit("Gamma", 1, "g")), "can be far off")
  expect_error(calculate_pcv(held, gamma_fit("g")), "same prior weights")
  # A stored fit of this lme4 whose weights were not scaled is wrong: no partner for a new one.
  local({
    local_mocked_bindings(maihda_glmer_estimates_dispersion = function(...) FALSE)
    unscaled <- gamma_fit("1", weights = d$persons)
    expect_error(calculate_pcv(unscaled, weighted_fit("Gamma", 1, "g")), "same prior weights")
  })
  # Divided by their mean, these weights differ from a tenth of themselves in the last digits of
  # one row, on either side of a rounding edge.
  w <- sqrt(1408 + seq_len(48))
  pair <- calculate_pcv(gamma_fit("1", weights = w), gamma_fit("g", weights = w / 10))
  expect_true(is.finite(pair$pcv))
  # The links of these two differ, their weights do not.
  for (compare in list(maihda_ic, compare_maihda)) {
    said <- testthat::capture_warnings(
      try(compare(linear(1), weighted_fit("gaussian")), silent = TRUE))
    expect_true(any(grepl("families/links", said)))
    expect_false(any(grepl("prior weights", said)))
  }
})

test_that("only the weights of a model whose dispersion lme4 estimates are scaled", {
  d <- weighted_rows()
  d$count <- round(d$y)
  d$share <- pmin(d$count, d$persons) / d$persons
  fit <- function(formula, family, ...) {
    args <- list(formula, data = d, family = family, weights = d$persons, ...)
    quiet(do.call(fit_maihda, args))
  }
  log_link <- stats::gaussian("log")
  cases <- list(
    list(weighted_fit("Gamma"), stats::Gamma("log")),
    list(weighted_fit("inverse.gaussian"), stats::inverse.gaussian("log")),
    list(weighted_fit("gaussian"), log_link),
    list(fit(y ~ 1 + (1 | stratum), stats::gaussian()), stats::gaussian()),
    list(fit(count ~ 1 + (1 | stratum), stats::poisson(), nAGQ = 0), stats::poisson()),
    list(fit(share ~ 1 + (1 | stratum), stats::binomial(), nAGQ = 0), stats::binomial()),
    list(fit(count ~ 1 + (1 | stratum), MASS::negative.binomial(4), nAGQ = 0),
         MASS::negative.binomial(4)))
  if (estimates_dispersion) {
    held <- lme4::glmerControl(disp_method = "old/buggy")
    # R matches a shorter name to `control` too.
    cases <- c(cases, list(
      list(fit(y ~ 1 + (1 | stratum), log_link, nAGQ = 0, control = held), log_link, held),
      list(fit(y ~ 1 + (1 | stratum), log_link, nAGQ = 0, contro = held), log_link, held)))
  }
  scaled <- vapply(cases, function(case) {
    model <- case[[1]]$model
    # What lme4 did with the dispersion, by its own record.
    estimated <- maihda_glmer_has_scale(model) && !maihda_glmer_dispersion_fixed(model)
    control <- if (length(case) == 3L) case[[3]]
    expect_identical(maihda_glmer_estimates_dispersion(case[[2]], control), estimated)
    expect_equal(weights_of(case[[1]]), if (estimated) d$persons / 20 else d$persons,
                 tolerance = 1e-12)
    estimated
  }, logical(1))
  expect_identical(scaled, seq_along(cases) <= 3L & estimates_dispersion)
})

test_that("a family that lme4 does not know by name says itself whether it has a dispersion", {
  own <- function(dispersion, name = "own") {
    family <- stats::poisson()
    family$family <- name
    family$dispersion <- dispersion
    family
  }
  expect_false(maihda_glmer_estimates_dispersion(own(1)))
  expect_identical(maihda_glmer_estimates_dispersion(own(NA_real_)), estimates_dispersion)
  expect_identical(maihda_glmer_estimates_dispersion(own(NULL)), estimates_dispersion)
  # lme4 goes by a name it knows, whatever the object says of a dispersion.
  expect_identical(maihda_glmer_estimates_dispersion(own(1, "Gamma")), estimates_dispersion)
  # No family object has a dispersion in R before 4.3. The third name is that of MASS::neg.bin().
  for (name in c("poisson", "binomial", "Negative Binomial", "Negative Binomial(4)")) {
    expect_false(maihda_glmer_estimates_dispersion(own(NULL, name)))
  }

  # With a dispersion of 1 a row of weight k is k rows.
  d <- weighted_rows()
  d$count <- round(d$y)
  d$k <- rep(1:4, 12)
  weighted <- quiet(fit_maihda(count ~ 1 + (1 | stratum), d, family = own(1), weights = k,
                               nAGQ = 0))
  repeated <- quiet(fit_maihda(count ~ 1 + (1 | stratum), d[rep(1:48, d$k), ], family = own(1),
                               nAGQ = 0))
  expect_equal(weights_of(weighted), d$k)
  estimates <- function(model) c(lme4::getME(model$model, "theta"), lme4::fixef(model$model))
  expect_equal(estimates(weighted), estimates(repeated), tolerance = 1e-4)
})

test_that("the mean of the weights is taken over the rows the model fits", {
  # As if lme4 estimated a dispersion for every model, so that lmer() shows the weights it gets
  # whichever lme4 is installed.
  local_mocked_bindings(maihda_glmer_estimates_dispersion = function(...) TRUE)
  d <- weighted_rows()
  d$x <- d$z <- (seq_len(48) * 17) %% 48 + 1
  d$place <- rep(1:4, 12)
  d$off <- 0.1
  # Every fifth row is left out, each for a reason of its own, with a weight that would show.
  d$persons[seq(5, 45, 5)] <- 1e4
  d$y[5] <- NA
  d$x[10] <- NA
  d$z[15] <- -1
  d$persons[20] <- NA
  d$persons[25] <- 0
  d$off[30] <- NA
  d$place[35] <- NA
  d$stratum[40] <- NA
  model <- quiet(fit_maihda(y ~ x + log(z) + (1 | stratum), d, context = "place",
                            weights = persons, offset = off, subset = seq_len(48) != 45))
  fitted <- setdiff(1:48, seq(5, 45, 5))
  expect_identical(rownames(stats::model.frame(model$model)), as.character(fitted))
  expect_equal(weights_of(model), d$persons[fitted] / mean(d$persons[fitted]), tolerance = 1e-12)

  # lme4 fits a row as often as a numeric `subset` names it.
  d <- weighted_rows()
  for (rows in list(c(1:48, rep(c(2, 11, 38), 4)), -(1:9))) {
    model <- quiet(fit_maihda(y ~ 1 + (1 | stratum), d, weights = persons, subset = rows))
    expect_equal(weights_of(model), d$persons[rows] / mean(d$persons[rows]), tolerance = 1e-12)
  }

  # What only lme4 leaves a row out for: a missing start value, and a missing value beside a
  # term that base R cannot read.
  d$z <- replace(rep(1:2, 24), 7, -1)
  d$persons[7] <- 1e4
  start <- replace(rep(mean(d$y), 48), 7, NA)
  models <- list(quiet(fit_maihda(y ~ 1 + (1 | stratum), d, family = stats::Gamma("log"),
                                  weights = persons, nAGQ = 0, mustart = start)))
  if (utils::packageVersion("lme4") >= "2.0-0") {
    models <- c(models, list(quiet(fit_maihda(y ~ log(z) + cs(1 | stratum), d,
                                              weights = persons))))
  }
  for (model in models) {
    expect_equal(weights_of(model), d$persons[-7] / mean(d$persons[-7]), tolerance = 1e-12)
  }
})

test_that("what lme4 says about the model frame is said once", {
  local_mocked_bindings(maihda_glmer_estimates_dispersion = function(...) TRUE)
  d <- weighted_rows()
  d$twice <- 2 * d$g
  said <- testthat::capture_messages(suppressWarnings(
    fit_maihda(y ~ g + twice + (1 | stratum), d, weights = persons)))
  expect_length(grep("rank deficient", said), 1L)
})

test_that("what lme4 reads as numbers is scaled, and nothing else", {
  local_mocked_bindings(maihda_glmer_estimates_dispersion = function(...) TRUE)
  d <- weighted_rows()
  # The weights of the fit that fit_maihda() is about to make.
  scaled <- function(weights) {
    fit_env <- list2env(list(data = d, .maihda_arg_weights = weights))
    formula <- y ~ 1 + (1 | stratum)
    environment(formula) <- fit_env
    fit_call <- as.call(list(quote(lme4::lmer), formula = formula, data = quote(data),
                             weights = quote(.maihda_arg_weights)))
    maihda_scale_precision_weights(list(weights = weights), fit_call, fit_env, stats::gaussian())
  }
  hours <- as.difftime(d$persons, units = "hours")
  model <- quiet(fit_maihda(y ~ 1 + (1 | stratum), d, weights = hours))
  expect_equal(weights_of(model), d$persons / 20, tolerance = 1e-12)
  expect_equal(scaled(as.character(d$persons)), d$persons / 20, tolerance = 1e-12)
  # A weight of 0 is no row to divide by.
  hours[3] <- 0
  expect_equal(scaled(hours), as.numeric(hours) / mean(d$persons[-3]), tolerance = 1e-12)
  # As they are: weights that average 1, TRUE and FALSE, what is no number, and a factor, which
  # lme4 refuses and whose codes are no weights.
  for (weights in list(d$persons / 20 * (1 + 1e-12), d$persons > 15,
                       replace(as.character(d$persons), 3, "many"), factor(d$persons))) {
    expect_identical(scaled(weights), weights)
  }
})
