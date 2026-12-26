# 2026-12-26: glmer() in lme4 before 2.1-0 estimates the random-effect variances of a model with
# a dispersion parameter (Gamma, inverse Gaussian, Gaussian with a non-identity link) with that
# dispersion held at 1. The further it is from 1, the further off the between-stratum variance
# can be, and calculate_pcv(), stepwise_pcv() and pcv_importance() compared such variances
# without a word: for BMI in maihda_health_data under Gamma("log") the PCV was 0.61 with lme4
# 2.0-1, where glmmTMB, a direct maximisation of the likelihood and lme4 2.1-0 give 0.76 to 0.77.
# Under gaussian("log") lme4 2.0-1 puts that variance at 0, where glmmTMB gives 0.0033, and the
# three functions stopped with the words that there is no between-stratum variation.
#
# The user's decision: the three functions still return the number, with one warning per call,
# and print() repeats it. Other families, other engines and fits by a newer lme4 are as before.
# Where they stop on a variance of zero, the error ends with the same caveat.
#
# lme4 2.1-0 and later record in a fit how they treated its dispersion: dispProfile in
# devcomp$dims is 1 where they estimated it and 0 under glmerControl(disp_method =
# "old/buggy"), the old method. An older lme4 leaves no such entry. The tests write the entry
# by hand into one pair of fits, so they check the same whichever lme4 is installed. They
# assert no variance: it differs between the versions.
#
# The data hold no random numbers and lme4 draws none, so this file leaves the stream the later
# test files read as it found it (see setup-seed.R).

# 6 strata of g (3 levels) x r (2 levels) with 5 rows each: the same 5 quantiles of the
# outcome's distribution in every stratum, around a stratum's own level.
sf26_data <- function() {
  p <- stats::ppoints(5)
  d <- expand.grid(i = seq_along(p), g = c("a", "b", "c"), r = c("u", "v"))
  level <- 1 + c(-0.9, 0.2, 0.7, -0.3, 1, -0.7)[as.integer(interaction(d$g, d$r))]
  d$pos <- stats::qgamma(p[d$i], shape = 5, rate = 5 / exp(level))
  d$cnt <- stats::qpois(p[d$i], 3 * exp(level))
  d$num <- stats::qnorm(p[d$i], level, 0.5)
  suppressMessages(make_strata(d, c("g", "r")))$data
}

# The null model of `outcome` and the one with g added, fitted once per outcome and family.
sf26_fits <- new.env()
sf26_pair <- function(outcome, family, ...) {
  key <- paste(outcome, if (is.character(family)) family else family$family)
  if (is.null(sf26_fits[[key]])) {
    s <- sf26_data()
    fit <- function(rhs) {
      suppressMessages(fit_maihda(stats::as.formula(paste(outcome, "~", rhs)), data = s,
                                  family = family, ...))
    }
    sf26_fits[[key]] <- list(null = fit("1 + (1 | stratum)"),
                             adjusted = fit("g + (1 | stratum)"))
  }
  sf26_fits[[key]]
}
# nAGQ = 0 makes these fits quick under lme4 2.1-0; it does not change what lme4 records.
sf26_gamma <- function() sf26_pair("pos", stats::Gamma(link = "log"), nAGQ = 0)

# `model` as if its lme4 had recorded `value` as dispProfile; NULL leaves no entry, as an lme4
# before 2.1-0 does.
sf26_recorded <- function(model, value) {
  dims <- model$model@devcomp$dims
  dims <- dims[names(dims) != "dispProfile"]
  model$model@devcomp$dims <- if (is.null(value)) dims else c(dims, dispProfile = value)
  model
}

# Stands in for the function that reads a fit's between-stratum variance: `null` in the model
# without g and 0.5 in the one with it.
sf26_variance <- function(null) {
  function(model, ...) if ("g" %in% all.vars(stats::formula(model))) 0.5 else null
}

# The value of a call and the text of every warning it gave.
sf26_observe <- function(expr) {
  warnings <- character(0)
  value <- withCallingHandlers(expr, warning = function(w) {
    warnings <<- c(warnings, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = warnings)
}

# The message of the error a call stops with; a warning before it would be returned instead.
sf26_stop <- function(expr) {
  tryCatch({
    expr
    "no error"
  }, error = conditionMessage, warning = conditionMessage)
}

sf26_printed <- function(x) cli::ansi_strip(utils::capture.output(print(x)))

# What print() shows of the two notes, with the lines joined.
sf26_notes <- function(lines) {
  text <- gsub("\\s+", " ", paste(lines, collapse = " "))
  c(dispersion = grepl("Note: The PCV can be far off", text, fixed = TRUE),
    ml = grepl("so the PCV runs high", text, fixed = TRUE))
}

sf26_cause <- paste("lme4 estimated the between-stratum variance with the model's dispersion held",
                    "at 1, as versions before 2\\.1-0 do\\. ")
sf26_text <- paste0("^The PCV can be far off: ", sf26_cause)
sf26_refit <- "Refit the models with lme4 2\\.1-0 or later\\.$"
sf26_rerun <- function(fn) {
  paste0("Update lme4 to 2\\.1-0 or later and run ", fn, "\\(\\) again\\.$")
}
# What an error on a variance of zero says about the strata; the caveat takes its place.
sf26_no_variation <- "no (usable )?between-stratum variation\\.$"
sf26_may_vary <- paste0("(cannot be calculated|is not meaningful)\\. The strata may still vary: ",
                        sf26_cause)

test_that("calculate_pcv() warns once about a variance estimated with the dispersion at 1", {
  pair <- sf26_gamma()
  pcv <- function(null, adjusted, ...) {
    sf26_observe(calculate_pcv(sf26_recorded(pair$null, null),
                               sf26_recorded(pair$adjusted, adjusted), ...))
  }
  # Both fits by lme4 2.1-0 or later: nothing is said, and the result has no such element.
  clean <- pcv(1L, 1L)
  expect_identical(clean$warnings, character(0))
  expect_false("dispersion_fixed" %in% names(clean$value))
  expect_identical(sf26_notes(sf26_printed(clean$value)), c(dispersion = FALSE, ml = TRUE))

  # An older lme4 (no entry) or the old method of a newer one (0), in both models or in one.
  for (case in list(list(NULL, NULL), list(0L, 0L), list(NULL, 1L), list(1L, 0L))) {
    seen <- pcv(case[[1]], case[[2]])
    expect_length(seen$warnings, 1L)
    expect_match(seen$warnings, paste0(sf26_text, sf26_refit))
    expect_true(seen$value$dispersion_fixed)
    # The numbers are those of the fits, as without the warning.
    expect_identical(unclass(seen$value)[names(clean$value)], unclass(clean$value))
    lines <- sf26_printed(seen$value)
    expect_identical(sf26_notes(lines), c(dispersion = TRUE, ml = FALSE))
    expect_lte(max(nchar(lines)), 84)
  }

  # The maximum-likelihood basis is that of these fits already.
  seen <- pcv(NULL, NULL, estimation = "ML")
  expect_length(seen$warnings, 1L)
  expect_identical(sf26_notes(sf26_printed(seen$value)), c(dispersion = TRUE, ml = FALSE))
  expect_length(pcv(1L, 1L, estimation = "ML")$warnings, 0L)

  # With an interval too. No refits: they would draw random numbers.
  local_mocked_bindings(bootstrap_pcv = function(...) structure(c(0.1, 0.9), n_ok = 200L))
  seen <- pcv(NULL, NULL, bootstrap = TRUE, n_boot = 200)
  expect_length(seen$warnings, 1L)
  expect_match(seen$warnings, sf26_text)
  expect_identical(seen$value$ci_upper, 0.9)
  expect_identical(pcv(1L, 1L, bootstrap = TRUE, n_boot = 200)$warnings, character(0))
})

test_that("stepwise_pcv() and pcv_importance() warn once per call, not once per model", {
  pair <- sf26_gamma()
  s <- sf26_data()
  recorded <- NULL
  local_mocked_bindings(fit_maihda = function(formula, ...) {
    sf26_recorded(if ("g" %in% all.vars(formula)) pair$adjusted else pair$null, recorded)
  })
  calls <- list(
    stepwise_pcv = function() stepwise_pcv(s, "pos", "g", family = stats::Gamma(link = "log")),
    pcv_importance = function() {
      pcv_importance(s, "pos", "g", family = stats::Gamma(link = "log"))
    })
  flag <- list(stepwise_pcv = function(x) attr(x, "dispersion_fixed"),
               pcv_importance = function(x) x$dispersion_fixed)

  for (fn in names(calls)) {
    recorded <- 1L
    clean <- sf26_observe(calls[[fn]]())
    expect_identical(clean$warnings, character(0))
    expect_null(flag[[fn]](clean$value))
    expect_identical(sf26_notes(sf26_printed(clean$value)), c(dispersion = FALSE, ml = TRUE))

    for (value in list(NULL, 0L)) {
      recorded <- value
      seen <- sf26_observe(calls[[fn]]())
      expect_length(seen$warnings, 1L)
      expect_match(seen$warnings, paste0(sf26_text, sf26_rerun(fn)))
      expect_true(flag[[fn]](seen$value))
      lines <- sf26_printed(seen$value)
      expect_identical(sf26_notes(lines), c(dispersion = TRUE, ml = FALSE))
      expect_lte(max(nchar(lines)), 84)
    }
  }

  # With intervals too, on made-up draws in place of the refits.
  local_mocked_bindings(
    maihda_simulate_lme4 = function(...) NULL,
    maihda_map_draws = function(n, ...) {
      lapply(seq_len(n), function(i) {
        list(null_at_boundary = FALSE, failed = FALSE, variances = c("0" = 1, "1" = i / 400))
      })
    })
  recorded <- NULL
  seen <- sf26_observe(suppressMessages(
    pcv_importance(s, "pos", "g", family = stats::Gamma(link = "log"), bootstrap = TRUE,
                   n_boot = 200)))
  expect_length(seen$warnings, 1L)
  expect_match(seen$warnings, sf26_text)
  expect_identical(seen$value$n_boot_ok, 200L)

  # A null model with a variance of zero: an error, with the caveat only for such a fit.
  local_mocked_bindings(maihda_stratum_variance_lme4 = sf26_variance(0))
  for (fn in names(calls)) {
    recorded <- 1L
    expect_match(sf26_stop(calls[[fn]]()), sf26_no_variation)
    recorded <- NULL
    expect_match(sf26_stop(calls[[fn]]()), paste0(sf26_may_vary, sf26_rerun(fn)))
  }
})

test_that("the error on a variance of zero names lme4 where lme4 misestimated it", {
  pair <- sf26_gamma()
  counts <- sf26_pair("cnt", "poisson")
  zero <- function(models, null, adjusted) {
    sf26_stop(calculate_pcv(sf26_recorded(models$null, null),
                            sf26_recorded(models$adjusted, adjusted)))
  }
  # Zero, and so small that the fit counts as singular.
  for (variance in c(0, 1e-18)) {
    local_mocked_bindings(maihda_stratum_variance_lme4 = sf26_variance(variance))
    expect_match(zero(pair, NULL, NULL), paste0(sf26_may_vary, sf26_refit))
    expect_match(zero(pair, 0L, 1L), paste0(sf26_may_vary, sf26_refit))
    # The variance that is zero was estimated right, or its model has no dispersion.
    expect_match(zero(pair, 1L, 1L), sf26_no_variation)
    expect_match(zero(pair, 1L, NULL), sf26_no_variation)
    expect_match(zero(counts, NULL, NULL), sf26_no_variation)
  }
})

test_that("only a model with a dispersion to estimate gives the warning", {
  # Poisson: no dispersion. Gaussian with the identity link: lmer(), which estimates it.
  cases <- list(sf26_pair("cnt", "poisson"), sf26_pair("num", "gaussian"))
  for (pair in cases) {
    for (value in list(NULL, 0L, 1L)) {
      seen <- sf26_observe(calculate_pcv(sf26_recorded(pair$null, value),
                                         sf26_recorded(pair$adjusted, value)))
      expect_identical(seen$warnings, character(0))
      expect_false("dispersion_fixed" %in% names(seen$value))
      expect_false(maihda_glmer_dispersion_fixed(sf26_recorded(pair$null, value)$model))
    }
  }
  # Every family that has one counts.
  for (family in list(stats::Gamma(link = "log"), stats::inverse.gaussian(link = "log"),
                      stats::gaussian(link = "log"))) {
    fit <- sf26_pair("pos", family, nAGQ = 0)$null
    expect_true(maihda_glmer_dispersion_fixed(sf26_recorded(fit, NULL)$model))
    expect_false(maihda_glmer_dispersion_fixed(sf26_recorded(fit, 1L)$model))
  }
  # The fits of the other engines.
  for (fit in list(NULL, list(), structure(list(), class = "brmsfit"),
                   structure(list(), class = "clmm"), structure(list(), class = "WeMixResults"))) {
    expect_false(maihda_glmer_dispersion_fixed(fit))
  }
})

test_that("the record of the installed lme4 is read right", {
  skip_on_cran()
  pair <- sf26_gamma()
  held <- utils::packageVersion("lme4") < "2.1-0"
  expect_identical(maihda_glmer_dispersion_fixed(pair$null$model), held)
  expect_length(sf26_observe(calculate_pcv(pair$null, pair$adjusted))$warnings, as.integer(held))
})
