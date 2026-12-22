# 2026-12-22 (finding F01, handed over by packet 2026-12-22-brms-removed-term): with
# engine = "brms", a 0/1 outcome that takes one value only on the rows of a fit was handed
# binomial() without trials(), and brms stopped with "Specifying 'trials' is required for
# this model." (a text, factor or logical outcome: "Family 'binomial' requires numeric
# responses."). It showed in compare_maihda_groups() for a group with no event, or only
# events: the family is chosen once, on the rows of every group, and each group's fit
# switches binomial() to brms::bernoulli() only for an outcome with two values. WeMix
# refused the same outcome as an aggregated binomial response; glmer() stops on it with
# "Response is constant". Under brms::bernoulli() brms sampled such a group, coding a lone
# "yes" or TRUE as 0 and the lone 1 of a 1/2 coding as 1, the opposite of a group with both
# values.
#
# The user's decisions: no model for such an outcome under brms and WeMix, in fit_maihda()
# and maihda() as in compare_maihda_groups() and maihda(group = ): a single fit stops before
# the engine with a message naming the outcome, its one value and the number of rows, and a
# comparison skips the group before fitting, with that reason as its status and in a
# warning, the other groups fitted as before. Under brms::bernoulli() the rule holds for any
# one value, as brms codes it 0 or 1; under binomial a value that is not a whole number (a
# proportion) is left to the engine. lme4 keeps glmer()'s own refusal and its control
# setting.
#
# No Stan model is compiled and WeMix fits nothing here: brms::brm() and the package's
# WeMix call are stubs that note what reaches them. The data and every fit are made inside
# bcb22_keep_seed(), so this file leaves the random stream the later test files read as it
# found it (see setup-seed.R).

# Evaluate `expr`, under `seed` unless it is NULL, and put the caller's RNG state back.
bcb22_keep_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    if (had) {
      assign(".Random.seed", old, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }, add = TRUE)
  if (!is.null(seed)) set.seed(seed)
  force(expr)
}

# The value of `expr` (or its error) with the warnings and messages it raised.
bcb22_run <- function(expr) {
  warnings <- character(0)
  messages <- character(0)
  value <- bcb22_keep_seed(NULL, withCallingHandlers(
    tryCatch(expr, error = function(e) e),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    }))
  list(value = value, warnings = warnings, messages = messages)
}

# The message of the error `r$value`, or "" when `expr` returned.
bcb22_error <- function(r) {
  if (inherits(r$value, "error")) conditionMessage(r$value) else ""
}

# 240 rows in groups A, B and C of 80. Every outcome has both of its values in A and B and
# one in C: y01 0 there, y10 1, y12 (y01 + 1) 1, ych "yes", yf "no", ylg TRUE. s0 is 0
# successes of nt = 3 trials, f3 their 3 failures and p5 a proportion of 0.5.
bcb22_data <- function(seed = 2212, n = 240) {
  bcb22_keep_seed(seed, {
    d <- data.frame(g = sample(c("a", "b"), n, replace = TRUE),
                    r = sample(c("p", "q", "s"), n, replace = TRUE),
                    z = stats::rnorm(n), w = stats::runif(n, 0.5, 2),
                    grp = rep(c("A", "B", "C"), length.out = n),
                    nt = 3L, s0 = 0L, f3 = 3L, p5 = 0.5, stringsAsFactors = FALSE)
    eta <- -0.3 + 0.6 * d$z + 0.5 * (d$g == "b")
    d$y01 <- stats::rbinom(n, 1, stats::plogis(eta))
    d$y01[d$grp == "C"] <- 0L
    d$y10 <- d$y01
    d$y10[d$grp == "C"] <- 1L
    d$y12 <- d$y01 + 1L
    d$ych <- ifelse(d$y10 == 1L, "yes", "no")
    d$yf <- factor(ifelse(d$y01 == 1L, "yes", "no"), levels = c("no", "yes"))
    d$ylg <- d$y10 == 1L
    d
  })
}

# The value each outcome has on every row of group C, as the messages show it.
bcb22_values <- c(y01 = "0", y10 = "1", y12 = "1", ych = "'yes'", yf = "'no'", ylg = "TRUE")

bcb22_refusal <- function(outcome, value, n, model) {
  sprintf(paste0("The outcome '%s' is %s on all %d rows the model fits, so a %s model of ",
                 "it cannot be estimated."), outcome, value, n, model)
}

test_that("a binomial outcome with one value on the rows of a fit is told apart", {
  fam <- function(f) list(family = f, link = "logit")
  expect_identical(maihda_constant_binary_model("brms", fam("binomial")), "binomial")
  expect_identical(maihda_constant_binary_model("brms", fam("quasibinomial")), "binomial")
  expect_identical(maihda_constant_binary_model("brms", fam("bernoulli")), "Bernoulli")
  expect_identical(maihda_constant_binary_model("wemix", fam("binomial")), "binomial")
  expect_null(maihda_constant_binary_model("wemix", fam("bernoulli")))
  for (e in c("lme4", "ordinal")) {
    expect_null(maihda_constant_binary_model(e, fam("binomial")), label = e)
  }
  for (f in c("gaussian", "poisson", "negbinomial", "cumulative")) {
    expect_null(maihda_constant_binary_model("brms", fam(f)), label = f)
  }

  d <- data.frame(x = 1:6, y0 = 0L, y2 = 2, ych = "yes",
                  yf = factor("no", levels = c("no", "yes")), ylg = TRUE,
                  y01 = c(0L, 1L, 0L, 1L, 0L, 1L), p = 0.5, s = 0L, n = 3L, inf = Inf,
                  stringsAsFactors = FALSE)
  expect_identical(maihda_constant_binary_response(y0 ~ x, d), list(value = 0L, n = 6L))
  expect_identical(maihda_constant_binary_response(y2 ~ x, d), list(value = 2, n = 6L))
  expect_identical(maihda_constant_binary_response(ych ~ x, d), list(value = "yes", n = 6L))
  expect_identical(maihda_constant_binary_response(ylg ~ x, d), list(value = TRUE, n = 6L))
  yf <- maihda_constant_binary_response(yf ~ x, d)
  expect_identical(as.character(yf$value), "no")
  expect_identical(yf$n, 6L)
  expect_identical(maihda_constant_binary_response(I(y01 > 1) ~ x, d),
                   list(value = FALSE, n = 6L))
  # Two values, a proportion, a value that is not finite, a matrix and the successes of
  # trials() are no such outcome.
  expect_null(maihda_constant_binary_response(y01 ~ x, d))
  expect_null(maihda_constant_binary_response(p ~ x, d))
  expect_null(maihda_constant_binary_response(inf ~ x, d))
  expect_null(maihda_constant_binary_response(cbind(s, n) ~ x, d))
  expect_null(maihda_constant_binary_response(cbind(s, s) ~ x, d))
  expect_null(maihda_constant_binary_response(s | trials(n) ~ x, d))
  # Under a Bernoulli model any single value is one, which brms codes 0 or 1: a proportion,
  # a negative or a value that is not finite too. Two values and a matrix are still none,
  # and "binomial" keeps its rule.
  expect_identical(maihda_constant_binary_response(p ~ x, d, "Bernoulli"),
                   list(value = 0.5, n = 6L))
  expect_identical(maihda_constant_binary_response(I(-p) ~ x, d, model = "Bernoulli"),
                   list(value = -0.5, n = 6L))
  expect_identical(maihda_constant_binary_response(inf ~ x, d, model = "Bernoulli"),
                   list(value = Inf, n = 6L))
  expect_identical(maihda_constant_binary_response(y0 ~ x, d, model = "Bernoulli"),
                   list(value = 0L, n = 6L))
  expect_null(maihda_constant_binary_response(y01 ~ x, d, model = "Bernoulli"))
  expect_null(maihda_constant_binary_response(cbind(s, n) ~ x, d, model = "Bernoulli"))
  expect_null(maihda_constant_binary_response(p ~ x, d, model = "binomial"))
  expect_null(maihda_constant_binary_response(I(-p) ~ x, d, model = "binomial"))
  expect_error(maihda_constant_binary_response(p ~ x, d, model = "gaussian"))
  # Only the rows the model fits count: a missing outcome, and a 1 on a row with a missing
  # x, leave the outcome 0 on the other rows.
  d$y0[1] <- NA
  d$y0[2] <- 1L
  d$x[2] <- NA
  expect_identical(maihda_constant_binary_response(y0 ~ x, d), list(value = 0L, n = 4L))
  expect_identical(maihda_constant_binary_response(y0 ~ x, d, engine = "brms"),
                   list(value = 0L, n = 4L))
  expect_identical(maihda_constant_binary_response(y0 ~ x, d, subset = 1:6 != 6,
                                                   engine = "wemix"),
                   list(value = 0L, n = 3L))
  d$x[2] <- 2L
  expect_null(maihda_constant_binary_response(y0 ~ x, d))
  # A matrix response gives NULL however it is read.
  expect_null(maihda_constant_binary_response(cbind(s, n) ~ x, d, engine = "brms"))
  expect_null(maihda_constant_binary_response(cbind(s, n) ~ x, d, engine = "wemix"))

  expect_identical(maihda_constant_value_text("yes"), "'yes'")
  expect_identical(maihda_constant_value_text(factor("no", levels = c("no", "yes"))), "'no'")
  expect_identical(maihda_constant_value_text(0L), "0")
  expect_identical(maihda_constant_value_text(2), "2")
  expect_identical(maihda_constant_value_text(TRUE), "TRUE")
  expect_identical(maihda_constant_outcome_label(y | weights(w) ~ x), "y")
  expect_identical(maihda_constant_outcome_label(I(y > 0) ~ x), "I(y > 0)")
})

test_that("brms stops before brm() on a binomial or Bernoulli outcome with one value", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d <- bcb22_data()
  dC <- d[d$grp == "C", ]
  reached <- 0L
  testthat::local_mocked_bindings(
    brm = function(...) {
      reached <<- reached + 1L
      stop("brm() reached")
    },
    .package = "brms")
  for (y in names(bcb22_values)) {
    f <- stats::as.formula(paste(y, "~ z + (1 | g:r)"))
    r <- bcb22_run(fit_maihda(f, dC, engine = "brms", family = "binomial"))
    expect_identical(bcb22_error(r), bcb22_refusal(y, bcb22_values[[y]], 80L, "binomial"))
    r <- bcb22_run(fit_maihda(f, dC, engine = "brms", family = brms::bernoulli()))
    expect_identical(bcb22_error(r), bcb22_refusal(y, bcb22_values[[y]], 80L, "Bernoulli"))
  }
  # binomial(link = "probit") and quasibinomial() too.
  r <- bcb22_run(fit_maihda(y01 ~ z + (1 | g:r), dC, engine = "brms",
                            family = stats::binomial("probit")))
  expect_identical(bcb22_error(r), bcb22_refusal("y01", "0", 80L, "binomial"))
  r <- bcb22_run(fit_maihda(y01 ~ z + (1 | g:r), dC, engine = "brms",
                            family = stats::quasibinomial()))
  expect_identical(bcb22_error(r), bcb22_refusal("y01", "0", 80L, "binomial"))
  # Under brms::bernoulli() any one value, which brms would code 1: not a whole number, or
  # not finite, too.
  one_value <- c("0.5" = 0.5, "-0.5" = -0.5, "Inf" = Inf)
  for (v in names(one_value)) {
    dv <- dC
    dv$yv <- one_value[[v]]
    r <- bcb22_run(fit_maihda(yv ~ z + (1 | g:r), dv, engine = "brms",
                              family = brms::bernoulli()))
    expect_identical(bcb22_error(r), bcb22_refusal("yv", v, 80L, "Bernoulli"), label = v)
  }

  # The rows brms fits: a 1 on a row with a missing z does not count.
  dz <- dC
  dz$z[1] <- NA
  dz$y01[1] <- 1L
  r <- bcb22_run(fit_maihda(y01 ~ z + (1 | g:r), dz, engine = "brms", family = "binomial"))
  expect_identical(bcb22_error(r), bcb22_refusal("y01", "0", 79L, "binomial"))
  # An expression, a weights() term, sampling weights (no word about them first) and a
  # ready-made stratum column.
  r <- bcb22_run(fit_maihda(I(y01 > 0) ~ z + (1 | g:r), dC, engine = "brms",
                            family = "binomial"))
  expect_identical(bcb22_error(r), bcb22_refusal("I(y01 > 0)", "FALSE", 80L, "binomial"))
  r <- bcb22_run(fit_maihda(y01 | weights(w) ~ z + (1 | g:r), dC, engine = "brms",
                            family = "binomial"))
  expect_identical(bcb22_error(r), bcb22_refusal("y01", "0", 80L, "binomial"))
  r <- bcb22_run(fit_maihda(y01 ~ z + (1 | g:r), dC, engine = "brms", family = "binomial",
                            sampling_weights = "w"))
  expect_identical(bcb22_error(r), bcb22_refusal("y01", "0", 80L, "binomial"))
  expect_length(r$messages, 0L)
  # A row with a sampling weight of 0, which brms does not fit, holds the only 1.
  dw <- dC
  dw$w[1] <- 0
  dw$y01[1] <- 1L
  r <- bcb22_run(fit_maihda(y01 ~ z + (1 | g:r), dw, engine = "brms", family = "binomial",
                            sampling_weights = "w"))
  expect_identical(bcb22_error(r), bcb22_refusal("y01", "0", 79L, "binomial"))
  ds <- make_strata(dC, vars = c("g", "r"))$data
  r <- bcb22_run(fit_maihda(ych ~ z + (1 | stratum), ds, engine = "brms",
                            family = "binomial"))
  expect_identical(bcb22_error(r), bcb22_refusal("ych", "'yes'", 80L, "binomial"))

  # maihda(), its crossed-dimensions decomposition included.
  r <- bcb22_run(maihda(y01 ~ z + (1 | g:r), dC, engine = "brms", family = "binomial"))
  expect_identical(bcb22_error(r), bcb22_refusal("y01", "0", 80L, "binomial"))
  r <- bcb22_run(maihda(yf ~ z + (1 | g:r), dC, engine = "brms",
                        family = brms::bernoulli(), decomposition = "crossed-dimensions"))
  expect_identical(bcb22_error(r), bcb22_refusal("yf", "'no'", 80L, "Bernoulli"))
  expect_identical(reached, 0L)
})

test_that("two values, trials(), cbind(), proportions and other families reach brm() as before", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d <- bcb22_data()
  dC <- d[d$grp == "C", ]
  seen <- list()
  testthat::local_mocked_bindings(
    brm = function(formula, data, family, ...) {
      resp <- all.vars(formula[[2]])[1]
      seen[[length(seen) + 1L]] <<- list(
        family = family$family,
        values = sort(unique(as.character(data[[resp]][!is.na(data[[resp]])]))))
      stop("brm() reached")
    },
    .package = "brms")
  reach <- function(expr) {
    r <- bcb22_run(expr)
    expect_identical(bcb22_error(r), "brm() reached")
    seen[[length(seen)]]
  }
  for (y in names(bcb22_values)) {
    f <- stats::as.formula(paste(y, "~ z + (1 | g:r)"))
    raw <- sort(unique(as.character(d[[y]])))
    expect_identical(reach(fit_maihda(f, d, engine = "brms", family = "binomial")),
                     list(family = "bernoulli", values = c("0", "1")), label = y)
    expect_identical(reach(fit_maihda(f, d, engine = "brms", family = brms::bernoulli())),
                     list(family = "bernoulli", values = raw), label = y)
  }
  expect_identical(reach(fit_maihda(s0 | trials(nt) ~ z + (1 | g:r), dC, engine = "brms",
                                    family = "binomial")),
                   list(family = "binomial", values = "0"))
  expect_identical(reach(fit_maihda(cbind(s0, f3) ~ z + (1 | g:r), dC, engine = "brms",
                                    family = "binomial")),
                   list(family = "binomial", values = "0"))
  expect_identical(reach(fit_maihda(p5 ~ z + (1 | g:r), dC, engine = "brms",
                                    family = "binomial")),
                   list(family = "binomial", values = "0.5"))
  # One value that is not a whole number stays brms's to judge under binomial, and two such
  # values are a Bernoulli outcome to brms.
  dm <- replace(dC, "ym", list(-0.5))
  expect_identical(reach(fit_maihda(ym ~ z + (1 | g:r), dm, engine = "brms",
                                    family = "binomial")),
                   list(family = "binomial", values = "-0.5"))
  dpm <- replace(d, "ypm", list(d$y01 - 0.5))
  expect_identical(reach(fit_maihda(ypm ~ z + (1 | g:r), dpm, engine = "brms",
                                    family = brms::bernoulli())),
                   list(family = "bernoulli", values = c("-0.5", "0.5")))
  for (fam in c("gaussian", "poisson")) {
    expect_identical(reach(fit_maihda(y01 ~ z + (1 | g:r), dC, engine = "brms", family = fam)),
                     list(family = fam, values = "0"), label = fam)
  }
  # Left at the default, one value is no binary outcome, and no model of it is fitted (see
  # test-audit-2026-12-22-auto-family-constant.R).
  r <- bcb22_run(fit_maihda(y01 ~ z + (1 | g:r), dC, engine = "brms"))
  expect_identical(bcb22_error(r), paste0("The outcome 'y01' is 0 on all 80 rows the model ",
                                          "fits, so no model of it can be estimated."))
})

test_that("WeMix refuses a binomial outcome with one value before its fit", {
  d <- bcb22_data()
  dC <- d[d$grp == "C", ]
  reached <- 0L
  testthat::local_mocked_bindings(
    maihda_require_wemix = function() invisible(TRUE),
    maihda_fit_wemix = function(...) {
      reached <<- reached + 1L
      stop("WeMix reached")
    })
  for (y in names(bcb22_values)) {
    f <- stats::as.formula(paste(y, "~ z + (1 | g:r)"))
    r <- bcb22_run(fit_maihda(f, dC, engine = "wemix", family = "binomial",
                              sampling_weights = "w"))
    expect_identical(bcb22_error(r), bcb22_refusal(y, bcb22_values[[y]], 80L, "binomial"))
  }
  # WeMix leaves out a row with a missing value in a column the formula names.
  dz <- dC
  dz$z[1:2] <- NA
  dz$y01[1:2] <- 1L
  r <- bcb22_run(fit_maihda(y01 ~ z + (1 | g:r), dz, engine = "wemix", family = "binomial",
                            sampling_weights = "w"))
  expect_identical(bcb22_error(r), bcb22_refusal("y01", "0", 78L, "binomial"))
  # ... and a row with a sampling weight of 0.
  dw <- dC
  dw$w[1] <- 0
  dw$y01[1] <- 1L
  r <- bcb22_run(fit_maihda(y01 ~ z + (1 | g:r), dw, engine = "wemix", family = "binomial",
                            sampling_weights = "w"))
  expect_identical(bcb22_error(r), bcb22_refusal("y01", "0", 79L, "binomial"))
  r <- bcb22_run(maihda(y01 ~ z + (1 | g:r), dC, family = "binomial", sampling_weights = "w"))
  expect_identical(bcb22_error(r), bcb22_refusal("y01", "0", 80L, "binomial"))
  expect_identical(reached, 0L)

  # Aggregated outcomes, other families and two values as before.
  for (f in list(cbind(s0, f3) ~ z + (1 | g:r), p5 ~ z + (1 | g:r))) {
    r <- bcb22_run(fit_maihda(f, dC, engine = "wemix", family = "binomial",
                              sampling_weights = "w"))
    expect_match(bcb22_error(r), "aggregated binomial responses", fixed = TRUE)
  }
  for (fam in list(stats::binomial("probit"), stats::quasibinomial())) {
    r <- bcb22_run(fit_maihda(y01 ~ z + (1 | g:r), dC, engine = "wemix", family = fam,
                              sampling_weights = "w"))
    expect_match(bcb22_error(r), "supports gaussian(identity) and binomial(logit)",
                 fixed = TRUE)
  }
  r <- bcb22_run(fit_maihda(y01 ~ z + (1 | g:r), d, engine = "wemix", family = "binomial",
                            sampling_weights = "w"))
  expect_identical(bcb22_error(r), "WeMix reached")
  expect_identical(reached, 1L)
})

test_that("lme4 keeps glmer()'s refusal of a constant outcome and its control setting", {
  d <- bcb22_data()
  dC <- d[d$grp == "C", ]
  r <- bcb22_run(fit_maihda(y01 ~ z + (1 | g:r), dC, family = "binomial"))
  expect_identical(bcb22_error(r), "Response is constant")
  r <- bcb22_run(maihda(y01 ~ z + (1 | g:r), dC, family = "binomial"))
  expect_identical(bcb22_error(r), "Response is constant")
  r <- bcb22_run(fit_maihda(
    y01 ~ z + (1 | g:r), dC, family = "binomial",
    control = lme4::glmerControl(check.response.not.const = "ignore")))
  expect_false(grepl("rows the model fits", bcb22_error(r), fixed = TRUE))
  if (!inherits(r$value, "error")) expect_s4_class(r$value$model, "glmerMod")
})

test_that("compare_maihda_groups() skips a brms group whose outcome has one value", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d <- bcb22_data()
  seen <- list()
  testthat::local_mocked_bindings(
    brm = function(formula, data, family, ...) {
      resp <- all.vars(formula[[2]])[1]
      seen[[length(seen) + 1L]] <<- list(
        family = family$family, n = nrow(data),
        values = sort(unique(as.character(data[[resp]]))))
      stop("brm() reached")
    },
    .package = "brms")
  status <- function(r) {
    tab <- as.data.frame(r$value)
    stats::setNames(tab$status, tab$group)
  }
  skip_warning <- function(y, value, model) {
    sprintf(paste0("Group 'C': the outcome '%s' is %s on all 80 analytic rows, so a %s ",
                   "model of it cannot be estimated; skipped."), y, value, model)
  }
  failed <- "fit failed: brm() reached"
  for (y in names(bcb22_values)) {
    f <- stats::as.formula(paste(y, "~ z + (1 | g:r)"))
    seen <- list()
    r <- bcb22_run(compare_maihda_groups(f, d, group = "grp", engine = "brms"))
    expect_identical(status(r), c(
      A = failed, B = failed,
      C = sprintf("skipped: outcome is %s on all 80 rows (no binomial model)",
                  bcb22_values[[y]])), label = y)
    expect_identical(as.data.frame(r$value)$n, c(80L, 80L, 80L))
    expect_identical(sum(r$warnings == skip_warning(y, bcb22_values[[y]], "binomial")), 1L,
                     label = y)
    expect_identical(seen, rep(list(list(family = "bernoulli", n = 80L, values = c("0", "1"))),
                               2L), label = y)
  }
  # As maihda(group = ) passes the family of its overall brms fit, brms::bernoulli(): the
  # other groups reach brm() with their own coding.
  seen <- list()
  r <- bcb22_run(compare_maihda_groups(ych ~ z + (1 | g:r), d, group = "grp", engine = "brms",
                                       family = brms::bernoulli()))
  expect_identical(status(r), c(
    A = failed, B = failed,
    C = "skipped: outcome is 'yes' on all 80 rows (no Bernoulli model)"))
  expect_identical(sum(r$warnings == skip_warning("ych", "'yes'", "Bernoulli")), 1L)
  expect_identical(seen, rep(list(list(family = "bernoulli", n = 80L,
                                       values = c("no", "yes"))), 2L))
  # ... and a group whose one value is not a whole number: -0.5, beside -0.5/0.5 in the
  # other groups. With the family left to the package, -0.5/0.5 is no binary outcome: the
  # family is gaussian, and the group is skipped as having no model.
  dpm <- replace(d, "ypm", list(d$y01 - 0.5))
  seen <- list()
  r <- bcb22_run(compare_maihda_groups(ypm ~ z + (1 | g:r), dpm, group = "grp",
                                       engine = "brms", family = brms::bernoulli()))
  expect_identical(status(r), c(
    A = failed, B = failed,
    C = "skipped: outcome is -0.5 on all 80 rows (no Bernoulli model)"))
  expect_identical(sum(r$warnings == skip_warning("ypm", "-0.5", "Bernoulli")), 1L)
  expect_identical(seen, rep(list(list(family = "bernoulli", n = 80L,
                                       values = c("-0.5", "0.5"))), 2L))
  seen <- list()
  r <- bcb22_run(compare_maihda_groups(ypm ~ z + (1 | g:r), dpm, group = "grp",
                                       engine = "brms"))
  expect_identical(status(r), c(A = failed, B = failed,
                                C = "skipped: outcome is -0.5 on all 80 rows (no model)"))
  expect_identical(vapply(seen, `[[`, "", "family"), rep("gaussian", 2L))
  # Only the group's analytic rows count: its one 1 is on a row with a missing z.
  dz <- d
  first_c <- which(dz$grp == "C")[1]
  dz$z[first_c] <- NA
  dz$y01[first_c] <- 1L
  seen <- list()
  r <- bcb22_run(compare_maihda_groups(y01 ~ z + (1 | g:r), dz, group = "grp",
                                       engine = "brms", family = "binomial"))
  expect_identical(status(r)[["C"]],
                   "skipped: outcome is 0 on all 79 rows (no binomial model)")
  expect_identical(as.data.frame(r$value)$n, c(80L, 80L, 79L))
  expect_length(seen, 2L)
  # ... or on a row with a sampling weight of 0, which the formula alone would keep.
  dw <- d
  dw$w[first_c] <- 0
  dw$y01[first_c] <- 1L
  seen <- list()
  r <- bcb22_run(compare_maihda_groups(y01 ~ z + (1 | g:r), dw, group = "grp",
                                       engine = "brms", family = "binomial",
                                       sampling_weights = "w"))
  expect_identical(status(r)[["C"]],
                   "skipped: outcome is 0 on all 79 rows (no binomial model)")
  expect_identical(as.data.frame(r$value)$n, c(80L, 80L, 79L))
  expect_length(seen, 2L)
  # Strata rebuilt in each group and the crossed-dimensions decomposition skip it alike.
  for (args in list(list(shared_strata = FALSE),
                    list(decomposition = "crossed-dimensions"))) {
    seen <- list()
    r <- bcb22_run(do.call(compare_maihda_groups,
                           c(list(y01 ~ z + (1 | g:r), d, group = "grp", engine = "brms",
                                  family = "binomial"), args)))
    expect_identical(status(r)[["C"]],
                     "skipped: outcome is 0 on all 80 rows (no binomial model)")
    expect_length(seen, 2L)
  }
  # Another family fits the group as before.
  seen <- list()
  r <- bcb22_run(compare_maihda_groups(y01 ~ z + (1 | g:r), d, group = "grp", engine = "brms",
                                       family = "gaussian"))
  expect_identical(status(r), c(A = failed, B = failed, C = failed))
  expect_identical(seen[[3]], list(family = "gaussian", n = 80L, values = "0"))
})

test_that("compare_maihda_groups() skips a WeMix group whose outcome has one value; lme4 fails it", {
  d <- bcb22_data()
  reached <- character(0)
  testthat::local_mocked_bindings(
    maihda_require_wemix = function() invisible(TRUE),
    maihda_fit_wemix = function(formula, data, ...) {
      reached <<- c(reached, unique(data$grp))
      stop("WeMix reached")
    })
  r <- bcb22_run(compare_maihda_groups(yf ~ z + (1 | g:r), d, group = "grp",
                                       sampling_weights = "w"))
  tab <- as.data.frame(r$value)
  expect_identical(tab$status, c("fit failed: WeMix reached", "fit failed: WeMix reached",
                                 "skipped: outcome is 'no' on all 80 rows (no binomial model)"))
  expect_identical(reached, c("A", "B"))
  expect_identical(sum(r$warnings == paste0(
    "Group 'C': the outcome 'yf' is 'no' on all 80 analytic rows, so a binomial model of ",
    "it cannot be estimated; skipped.")), 1L)
  # Only the group's analytic rows count: its one 1 is on a row with a sampling weight of 0.
  dw <- d
  first_c <- which(dw$grp == "C")[1]
  dw$w[first_c] <- 0
  dw$y01[first_c] <- 1L
  reached <- character(0)
  r <- bcb22_run(compare_maihda_groups(y01 ~ z + (1 | g:r), dw, group = "grp",
                                       family = "binomial", sampling_weights = "w"))
  tab <- as.data.frame(r$value)
  expect_identical(tab$status[tab$group == "C"],
                   "skipped: outcome is 0 on all 79 rows (no binomial model)")
  expect_identical(tab$n, c(80L, 80L, 79L))
  expect_identical(reached, c("A", "B"))

  r <- bcb22_run(compare_maihda_groups(y01 ~ z + (1 | g:r), d, group = "grp",
                                       family = "binomial"))
  tab <- as.data.frame(r$value)
  expect_identical(tab$status[tab$group == "C"], "fit failed: Response is constant")
  expect_false(any(grepl("analytic rows, so a", r$warnings, fixed = TRUE)))
})
