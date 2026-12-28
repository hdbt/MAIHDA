# lme4 fits on scaled covariates.
#
# lme4::lmerControl(autoscale = TRUE) and the values of check.scaleX that rescale leave the
# fit on the scaled design: getME(, "X"), the deviance function and the factor behind the
# standard errors count a covariate in its standard deviations, and only some of lme4's
# methods convert to the units of the data. So
#
#   * fit_maihda(), maihda() and compare_maihda_groups() refuse these settings, however they
#     are written, before a model is fitted;
#   * the rescaling the refusal advises gives the model that was asked for;
#   * lme4's warning about covariates on very different scales, from a WeMix fit too, is
#     passed on without its advice to set autoscale = TRUE;
#   * plot_prediction_deviation_panels() takes a bare lme4 fit made with such a setting for
#     the rows it was fitted on, where it draws what the plain fit gives, and not for new ones.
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

# 12 strata of 30 rows; an income in the thousands beside an age and a two-level factor. Each
# person has three rows, for the growth model.
survey <- function() {
  with_seed(1, {
    cells <- expand.grid(a = factor(1:3), b = factor(1:4))
    cell <- rep(1:12, each = 30)
    d <- cells[cell, ]
    rownames(d) <- NULL
    d$sex <- factor(rep(1:2, length.out = 360))
    d$age <- round(stats::runif(360, 20, 80))
    d$income <- round(stats::rlnorm(360, 10, 0.5))
    d$region <- rep(c("north", "south"), each = 3, length.out = 360)
    d$id <- rep(1:120, each = 3)
    d$wave <- rep(0:2, 120)
    latent <- -1 + 0.02 * d$age + d$income / 5e4 + stats::rnorm(12, 0, 0.6)[cell]
    d$score <- 10 * latent + stats::rnorm(120, 0, 2)[d$id] + stats::rnorm(360, 0, 5)
    d$ill <- stats::rbinom(360, 1, stats::plogis(latent - 0.4))
    d$visits <- stats::rpois(360, exp(latent - 0.4))
    d
  })
}

has_autoscale <- function() "autoscale" %in% names(formals(lme4::lmerControl))

# A control that would report a fit: its optimiser stops at once.
no_fit <- function(control = lme4::lmerControl, ...) {
  control(optimizer = function(fn, par, lower, upper, control) stop("a model was fitted"), ...)
}

expect_refused <- function(call, setting) {
  expect_error(call, paste0("lme4's ", setting, " is not supported"), fixed = TRUE)
}

test_that("a control that makes lme4 scale the covariates is refused before a model is fitted", {
  skip_on_cran()
  skip_if_not(has_autoscale())
  d <- survey()
  setting <- "autoscale = TRUE"
  scaled <- no_fit(autoscale = TRUE)
  scaled_glmer <- no_fit(lme4::glmerControl, autoscale = TRUE)
  score <- score ~ income + (1 | a:b)
  expect_refused(fit_maihda(score, d, control = scaled), setting)
  expect_refused(fit_maihda(score ~ age + income + sex + (1 | a:b), d, control = scaled), setting)
  # lme4 centres the columns of a design without an intercept: another model.
  expect_refused(fit_maihda(score ~ 0 + income + (1 | a:b), d, control = scaled), setting)
  expect_refused(fit_maihda(score, d, context = "region", control = scaled), setting)
  expect_refused(fit_maihda(score, d, id = "id", time = "wave", control = scaled), setting)
  expect_refused(fit_maihda(ill ~ income + (1 | a:b), d, family = "binomial",
                            control = scaled_glmer), setting)
  for (family in c("poisson", "negbinomial")) {
    expect_refused(fit_maihda(visits ~ income + (1 | a:b), d, family = family,
                              control = scaled_glmer), setting)
  }
  expect_refused(maihda(score, d, control = scaled), setting)
  expect_refused(maihda(score, d, group = "region", control = scaled), setting)
  expect_refused(maihda(score, d, decomposition = "crossed-dimensions", control = scaled),
                 setting)
  # One refusal, and not a failed fit for every group.
  expect_refused(compare_maihda_groups(score, d, group = "region", control = scaled), setting)
})

test_that("the refused settings are recognised however they are written", {
  skip_on_cran()
  skip_if_not(has_autoscale())
  d <- survey()
  score <- score ~ income + (1 | a:b)
  ill <- ill ~ income + (1 | a:b)
  setting <- "autoscale = TRUE"
  # lmer() takes a plain list as the arguments of lmerControl(), also where glmerControl()
  # would stop on it, and scales on a 1 too.
  expect_refused(fit_maihda(score, d, control = list(autoscale = TRUE)), setting)
  expect_refused(fit_maihda(score, d, control = list(autoscale = TRUE, use.last.params = TRUE)),
                 setting)
  expect_refused(fit_maihda(score, d, contro = list(autosc = TRUE)), setting)
  expect_refused(fit_maihda(score, d, control = no_fit(autoscale = 1)), setting)
  # glmer() stops on any plain list, and takes a control made by lmerControl().
  expect_refused(fit_maihda(ill, d, family = "binomial",
                            control = list(autoscale = TRUE, tolPwrss = 1e-8)), setting)
  expect_refused(fit_maihda(ill, d, family = "binomial", control = no_fit(autoscale = TRUE)),
                 setting)
})

test_that("a check.scaleX that rescales the covariates is refused like autoscale = TRUE", {
  skip_on_cran()
  d <- survey()
  score <- score ~ income + sex + (1 | a:b)
  for (value in c("silent.rescale", "message+rescale", "warn+rescale")) {
    setting <- paste0("check.scaleX = \"", value, "\"")
    expect_refused(fit_maihda(score, d, control = no_fit(check.scaleX = value)), setting)
    expect_refused(maihda(score, d, control = list(check.scaleX = value)), setting)
  }
})

test_that("other controls, and those of the other engines, are not refused", {
  skip_on_cran()
  d <- survey()
  fit <- function(...) quiet(fit_maihda(score ~ age + (1 | a:b), d, ...))$model
  plain <- fit()
  same <- function(model) {
    expect_identical(lme4::fixef(model), lme4::fixef(plain))
    expect_identical(lme4::getME(model, "theta"), lme4::getME(plain, "theta"))
  }
  same(fit(control = lme4::lmerControl()))
  same(fit(control = lme4::lmerControl(check.scaleX = "ignore")))
  same(fit(control = list(check.scaleX = "warning")))
  if (has_autoscale()) same(fit(control = lme4::lmerControl(autoscale = FALSE)))
  # A control lme4 cannot take keeps lme4's own error.
  expect_error(fit(control = "bobyqa"), "is not a list")
  for (engine in c("brms", "wemix", "ordinal")) {
    expect_true(maihda_refuse_lme4_scaling(engine, list(control = list(autoscale = TRUE))))
  }
})

test_that("covariates rescaled as the refusal advises give the model that was asked for", {
  skip_on_cran()
  skip_slow_test()
  d <- survey()
  new <- d[c(1, 100, 200), ]
  new$income <- 2 * new$income
  strata <- levels(factor(quiet(make_strata(d, c("a", "b")))$data$stratum))
  contrast <- list(difference = stats::setNames(c(-1, 1), strata[1:2]))
  numbers <- function(formula) {
    analysis <- quiet(maihda(formula, d))
    ranked <- maihda_table(analysis)$strata
    list(vpc = analysis$summary$vpc$estimate, pcv = analysis$pcv$pcv,
         new = predict_maihda(analysis$model_adjusted, newdata = new),
         ranked = ranked$predicted[order(ranked$stratum)],
         contrast = maihda_contrasts(analysis, contrast)$estimate)
  }
  asked <- numbers(score ~ income + (1 | a:b))
  expect_equal(numbers(score ~ scale(income) + (1 | a:b)), asked, tolerance = 1e-5)
  expect_equal(numbers(score ~ I(income / 1000) + (1 | a:b)), asked, tolerance = 1e-5)
  numbers <- function(formula) {
    model <- quiet(fit_maihda(formula, d, family = "binomial"))
    list(vpc = summary(model)$vpc$estimate, new = predict_maihda(model, newdata = new))
  }
  asked <- numbers(ill ~ income + (1 | a:b))
  expect_equal(numbers(ill ~ scale(income) + (1 | a:b)), asked, tolerance = 1e-3)
  expect_equal(numbers(ill ~ I(income / 1000) + (1 | a:b)), asked, tolerance = 1e-3)
})

# What `call` warns of about the scales of the covariates.
scale_warnings <- function(call) {
  texts <- character()
  withCallingHandlers(call, warning = function(w) {
    texts <<- c(texts, conditionMessage(w))
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  grep("very different scales|autoscale", texts, value = TRUE)
}

test_that("lme4's warning about very different scales does not advise what is refused", {
  skip_on_cran()
  d <- survey()
  advice <- "Some predictor variables are on very different scales: consider rescaling"
  score <- score ~ income + sex + (1 | a:b)
  texts <- c(scale_warnings(fit <- fit_maihda(score, d)),
             scale_warnings(fit_maihda(ill ~ income + sex + (1 | a:b), d, family = "binomial")))
  expect_identical(sub("[. ]*$", "", texts), rep(advice, 2L))
  # lme4 prints the warning with the fit. The rest of its print stays as it is.
  own <- trimws(utils::capture.output(print(fit$model)), "right")
  printed <- trimws(utils::capture.output(print(fit)), "right")
  shown <- printed[-seq_len(which(printed == "Underlying model:"))]
  expect_identical(shown, grep("autoscale = TRUE", own, value = TRUE, invert = TRUE))
  expect_length(grep(advice, shown, fixed = TRUE), 1L)
  expect_error(fit_maihda(score, d, control = lme4::lmerControl(check.scaleX = "stop")),
               paste0(advice, "[. ]*$"))
  # Any other text comes back as it is, one that is not valid in this locale too.
  for (text in c("boundary (singular) fit\nsee help", "Gr\xf6\xdfe", "")) {
    expect_identical(maihda_drop_autoscale_advice(text), text)
  }
})

test_that("maihda() and compare_maihda_groups() pass on the same shortened warning", {
  skip_on_cran()
  d <- survey()
  score <- score ~ income + sex + (1 | a:b)
  texts <- c(scale_warnings(maihda(score, d)),
             scale_warnings(compare_maihda_groups(score, d, group = "region")))
  # One for each of the two models, and one for each group at least.
  expect_gte(length(texts), 4L)
  expect_match(texts, "very different scales: consider rescaling[. ]*$")
})

test_that("a WeMix fit passes on the shortened warning, and its other warnings as they are", {
  skip_on_cran()
  skip_if_not_installed("WeMix")
  # Ten rows of each stratum: WeMix is slow.
  d <- survey()[rep(1:10, 12) + 30 * rep(0:11, each = 10), ]
  d$w <- rep(1:2, length.out = 120)
  fit <- function() {
    fit_maihda(score ~ income + sex + (1 | a:b), d, engine = "wemix", sampling_weights = "w")
  }
  text <- scale_warnings(fit())
  expect_length(text, 1L)
  expect_match(text, "very different scales: consider rescaling[. ]*$")
  local_mocked_bindings(mix = function(...) {
    warning("some other warning")
    message("a message")
    stop("no fit")
  }, .package = "WeMix")
  expect_warning(expect_message(expect_error(fit(), "no fit"), "a message"),
                 "some other warning")
})

# `score` or `ill` on `rhs` and a random intercept by stratum, fitted by lme4 directly.
bare_fit <- function(d, rhs, outcome = "score", ...) {
  formula <- stats::reformulate(c(rhs, "(1 | stratum)"), outcome)
  quiet(if (outcome == "ill") {
    lme4::glmer(formula, d, stats::binomial(), control = lme4::glmerControl(...))
  } else {
    lme4::lmer(formula, d, control = lme4::lmerControl(...))
  })
}

stratified <- function() {
  d <- quiet(make_strata(survey(), c("a", "b")))$data
  d$months <- 12 * d$age
  d
}

test_that("the prediction panels do not predict new rows from a fit on scaled covariates", {
  skip_on_cran()
  d <- stratified()
  check <- function(...) {
    expect_error(plot_prediction_deviation_panels(bare_fit(d, ...), data = d),
                 "lme4 fitted this model on scaled covariates", fixed = TRUE)
  }
  check(c("income", "sex"), check.scaleX = "silent.rescale")
  expect_false(maihda_mermod_has_scaled_design(bare_fit(d, c("income", "sex"))))
  skip_if_not(has_autoscale())
  check("age", autoscale = TRUE)
  check(c("age", "sex"), autoscale = TRUE)
  check("age", "ill", autoscale = TRUE)
  # With a column lme4 cannot estimate, which it drops, and its record of the scaling with it.
  check(c("age", "months"), autoscale = TRUE)
  plain <- bare_fit(d, c("age", "months"))
  expect_equal(maihda_prediction_panel_fitted(plain, d, "gaussian")$fit,
               unname(stats::fitted(plain)))
  # The same where two columns have one name, and with a dot in the formula.
  d$regionsouth <- d$wave
  few <- d[c("score", "age", "months", "stratum")]
  scaled <- function(...) maihda_mermod_has_scaled_design(bare_fit(...))
  expect_false(scaled(d, c("regionsouth", "region", "age", "months")))
  expect_true(scaled(d, c("regionsouth", "region", "age", "months"), autoscale = TRUE))
  expect_false(scaled(few, "."))
  expect_true(scaled(few, ".", autoscale = TRUE))
})

test_that("the prediction panels draw the fitted rows of such a fit as those of the plain one", {
  skip_on_cran()
  skip_if_not(has_autoscale())
  d <- stratified()
  drawn <- function(...) {
    panels <- with_seed(1, quiet(plot_prediction_deviation_panels(...)))
    lapply(list(panels[[1L]], panels[[2L]]), function(p) {
      lapply(ggplot2::ggplot_build(p)$data, function(layer) layer[vapply(layer, is.numeric, NA)])
    })
  }
  expect_equal(drawn(bare_fit(d, "age", autoscale = TRUE)), drawn(bare_fit(d, "age")),
               tolerance = 1e-5)
})
