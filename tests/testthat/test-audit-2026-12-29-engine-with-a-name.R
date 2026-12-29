# 2026-12-29: a string taken from a vector of settings has a name, as settings["engine"], and so
# identical(engine, "lme4") is FALSE for it. The checks of the engine ask that, while the engine
# itself is picked by ==, which ignores the name: the model was fitted and no check applied. With
# sampling_weights and engine = "lme4" or "ordinal" it was a model without the weights, reported
# as weighted; with estimation = "ML" the PCV came from the REML variances. Calls that lme4 can
# answer were refused or lost a part of their result, such as the REML PCV of maihda() and the
# bootstrap of pcv_importance().
#
# An engine now loses its name where fit_maihda(), maihda(), compare_maihda_groups(),
# stepwise_pcv() and pcv_importance() take it. A function that chooses the engine itself when
# none is given has to see that none was given.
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

# 12 strata, 2 x 3 x 2, of 15 rows each. w is a sampling weight that goes with y.
people <- function() {
  with_seed(11, {
    cell <- rep(1:12, each = 15)
    d <- data.frame(a = factor((cell - 1) %% 2), b = factor((cell - 1) %/% 2 %% 3),
                    c = factor((cell - 1) %/% 6), x = round(stats::rnorm(180), 2),
                    w = round(stats::runif(180, 1, 9), 2), region = rep(c("n", "s"), 90),
                    site = factor(rep(1:12, 15)), hours = round(stats::runif(180, 1, 4), 1))
    u <- stats::rnorm(12, 0, 0.6)[cell]
    d$y <- round(2 + 0.3 * d$x + u + 0.15 * (d$w - 5) + stats::rnorm(180), 3)
    d$count <- stats::rpois(180, exp(1 + 0.2 * d$x + u))
    d$rank <- cut(d$y, c(-Inf, 1.3, 2.6, Inf), labels = c("low", "mid", "high"),
                  ordered_result = TRUE)
    d
  })
}

# 30 people of 6 strata, 2 x 3, with four occasions each.
growth <- function() {
  with_seed(5, {
    id <- rep(1:30, each = 4)
    cell <- rep(1:6, 5)[id]
    d <- data.frame(id = id, wave = rep(0:3, 30), a = factor((cell - 1) %% 2),
                    b = factor((cell - 1) %/% 2))
    d$score <- round(5 + 0.4 * d$wave + stats::rnorm(6, 0, 0.8)[cell] +
                       stats::rnorm(6, 0, 0.4)[cell] * d$wave + stats::rnorm(30, 0, 0.7)[id] +
                       stats::rnorm(30, 0, 0.2)[id] * d$wave + stats::rnorm(120, 0, 0.4), 3)
    d
  })
}

model <- y ~ x + (1 | a:b:c)
ranked <- rank ~ x + (1 | a:b:c)

# `call` is a function of the engine. With a name, or in I(), the engine is refused in the same
# words. The words count: fit_maihda() refuses most of what maihda() would let through, but in
# words of its own.
expect_refused <- function(call, engine, why) {
  said <- lapply(list(engine, c(engine = engine), I(engine)), function(given) {
    tryCatch({
      quiet(call(given))
      "no error"
    }, error = conditionMessage)
  })
  expect_match(said[[1]], why, fixed = TRUE)
  expect_identical(said[[2]], said[[1]])
  expect_identical(said[[3]], said[[1]])
}

# The printed result, and what `read` takes from it.
expect_same <- function(call, engine, read = function(r) NULL) {
  results <- lapply(list(engine, c(engine = engine)), function(given) {
    r <- quiet(with_seed(1, call(given)))
    list(r = r, printed = quiet(utils::capture.output(print(r))), read = read(r))
  })
  expect_identical(results[[2]]$printed, results[[1]]$printed)
  expect_identical(results[[2]]$read, results[[1]]$read)
  invisible(results[[2]]$r)
}

test_that("the checks of the engine apply to one with a name", {
  skip_on_cran()
  d <- people()
  scaled <- lme4::lmerControl(check.scaleX = "silent.rescale")
  no_weights <- "Sampling weights are not supported by engine = \"lme4\""
  no_ordinal <- "lme4 cannot fit a cumulative (ordinal) model"

  fit <- function(...) function(engine) fit_maihda(..., data = d, engine = engine)
  expect_refused(fit(model, sampling_weights = "w"), "lme4", no_weights)
  expect_refused(fit(ranked, family = "ordinal"), "lme4", no_ordinal)
  expect_refused(fit(count ~ x + (1 | a:b:c), family = "negbinomial", nAGQ = 5), "lme4",
                 "cannot estimate the negative-binomial theta with nAGQ > 1")
  expect_refused(fit(model, control = scaled), "lme4", "leaves the fitted model on scaled")
  expect_refused(fit(model), "wemix", "requires 'sampling_weights'")
  expect_refused(fit(model, sampling_weights = "w", context = "site"), "wemix",
                 "engine = \"wemix\" does not support 'context'")
  expect_refused(fit(ranked, family = "gaussian"), "ordinal",
                 "engine = \"ordinal\" fits cumulative (ordinal) models")
  expect_refused(fit(ranked, family = "ordinal", sampling_weights = "w"), "ordinal",
                 "engine = \"ordinal\" does not support 'sampling_weights'")
  expect_refused(fit(ranked, family = "ordinal", weights = w), "ordinal",
                 "not supported by engine = \"ordinal\": weights")

  workflow <- function(...) function(engine) maihda(..., data = d, engine = engine)
  expect_refused(workflow(model, sampling_weights = "w"), "lme4", no_weights)
  expect_refused(workflow(ranked, family = "ordinal"), "lme4", no_ordinal)
  expect_refused(workflow(model, sampling_weights = "w", bootstrap = TRUE), "wemix",
                 "Bootstrap intervals are not available for engine = \"wemix\"")
  expect_refused(workflow(ranked, family = "ordinal", bootstrap = TRUE), "ordinal",
                 "Bootstrap intervals are not available for engine = \"ordinal\"")

  groups <- function(...) {
    function(engine) compare_maihda_groups(..., data = d, group = "region", engine = engine)
  }
  expect_refused(groups(model, sampling_weights = "w"), "lme4", no_weights)
  expect_refused(groups(ranked, family = "ordinal"), "lme4", no_ordinal)
  expect_refused(groups(model, control = scaled), "lme4", "leaves the fitted model on scaled")
  expect_refused(groups(model), "wemix", "requires 'sampling_weights'")

  s <- quiet(make_strata(d, c("a", "b", "c")))$data
  for (attribution in list(stepwise_pcv, pcv_importance)) {
    expect_refused(function(engine) {
      attribution(s, "y", c("a", "b"), engine = engine, sampling_weights = "w")
    }, "lme4", no_weights)
    expect_refused(function(engine) {
      attribution(s, "rank", c("a", "b"), engine = engine, family = "ordinal")
    }, "lme4", no_ordinal)
  }
})

test_that("the checks of brms apply to a \"brms\" with a name", {
  skip_on_cran()
  skip_if_not_installed("brms")
  local_mocked_bindings(brm = function(...) stop("a model was fitted"), .package = "brms")
  d <- people()
  g <- growth()
  rate <- count | rate(hours) ~ x + (1 | a:b:c)
  terms <- "supports the trials() and weights() addition terms only"

  expect_refused(function(engine) {
    fit_maihda(rate, d, engine = engine, family = "poisson")
  }, "brms", terms)
  expect_refused(function(engine) {
    compare_maihda_groups(rate, d, "region", engine = engine, family = "poisson")
  }, "brms", terms)
  expect_refused(function(engine) {
    fit_maihda(score ~ wave + (1 | a:b), g, engine = engine, id = "id", time = "wave",
               time_degree = 2)
  }, "brms", "supports linear growth only")
  # The seed of maihda() does not reach brm(), and it says so.
  for (given in list("brms", c(engine = "brms"))) {
    expect_warning(
      try(suppressMessages(maihda(rate, d, engine = given, family = "poisson", seed = 1)),
          silent = TRUE),
      "'seed' seeds the response-scale VPC simulation only", fixed = TRUE)
  }
})

test_that("a call that lme4 can answer gives the same with a name", {
  skip_on_cran()
  d <- people()
  # Each of these was refused or lost a part of its result.
  counts <- expect_same(function(engine) {
    fit_maihda(count ~ x + (1 | a:b:c), d, engine = engine, family = "poisson")
  }, "lme4", function(r) utils::capture.output(print(summary(r, response_vpc = TRUE))))
  expect_identical(counts$engine, "lme4")
  curves <- expect_same(function(engine) {
    maihda(score ~ wave + (1 | a:b), growth(), engine = engine, id = "id", time = "wave")
  }, "lme4")
  expect_false(is.null(curves$pcv))
  s <- quiet(make_strata(d, c("a", "b", "c")))$data
  importance <- expect_same(function(engine) {
    pcv_importance(s, "y", c("a", "b"), engine = engine, bootstrap = TRUE, n_boot = 10)
  }, "lme4")
  expect_s3_class(importance, "maihda_pcv_importance")
})

test_that("the PCV compares the variances that estimation names, with a name too", {
  skip_on_cran()
  d <- people()
  s <- quiet(make_strata(d, c("a", "b", "c")))$data
  for (estimation in c("REML", "ML")) {
    both <- expect_same(function(engine) {
      maihda(model, d, engine = engine, estimation = estimation)
    }, "lme4", function(r) r$pcv$pcv)
    variance <- function(formula) {
      lme4::VarCorr(lme4::lmer(formula, s, REML = estimation == "REML"))$stratum[1]
    }
    null <- variance(y ~ x + (1 | stratum))
    adjusted <- variance(y ~ x + a + b + c + (1 | stratum))
    expect_lt(abs(both$pcv$pcv - (null - adjusted) / null), 1e-3)
  }
  expect_same(function(engine) {
    compare_maihda_groups(model, d, "region", engine = engine, estimation = "ML")
  }, "lme4", identity)
  expect_same(function(engine) {
    stepwise_pcv(s, "y", c("a", "b"), engine = engine, estimation = "ML")
  }, "lme4", identity)
  expect_same(function(engine) {
    pcv_importance(s, "y", c("a", "b"), engine = engine, estimation = "ML")
  }, "lme4", identity)
})

test_that("a design-weighted fit is printed as one with a name too", {
  skip_on_cran()
  skip_if_not_installed("WeMix")
  fit <- expect_same(function(engine) {
    fit_maihda(model, people(), engine = engine, sampling_weights = "w")
  }, "wemix", function(r) r$model$coef)
  expect_output(print(fit), "design-weighted pseudo-maximum-likelihood", fixed = TRUE)
})

test_that("an engine that is left out is still chosen by the function", {
  d <- people()
  s <- quiet(make_strata(d, c("a", "b", "c")))$data
  wemix <- "engine = \"wemix\" does not support 'context'"
  ordinal <- "engine = \"ordinal\" does not support 'context'"
  # The context stops these calls once the engine is chosen, before a model is fitted.
  left_out <- function(f, ...) f(..., context = "site")
  # A function that was given no engine itself passes its own on.
  passed_on <- function(f, ...) {
    (function(engine) f(..., context = "site", engine = engine))()
  }
  for (way in list(left_out, passed_on)) {
    for (f in list(fit_maihda, maihda)) {
      expect_error(quiet(way(f, model, d, sampling_weights = "w")), wemix, fixed = TRUE)
    }
    expect_error(quiet(way(compare_maihda_groups, model, d, "region", sampling_weights = "w")),
                 wemix, fixed = TRUE)
    for (attribution in list(stepwise_pcv, pcv_importance)) {
      expect_error(quiet(way(attribution, s, "y", c("a", "b"), sampling_weights = "w")), wemix,
                   fixed = TRUE)
      expect_error(quiet(way(attribution, s, "rank", c("a", "b"))), ordinal, fixed = TRUE)
    }
  }
  for (f in list(fit_maihda, maihda)) {
    expect_error(quiet(left_out(f, ranked, d)), ordinal, fixed = TRUE)
  }
  expect_error(quiet(left_out(compare_maihda_groups, ranked, d, "region")), ordinal,
               fixed = TRUE)
})

test_that("only text loses its name or class, and an unknown engine is refused", {
  # Of some classes, glue's for one, as.character() keeps the name.
  registerS3method("as.character", "text_with_name", function(x, ...) unclass(x))
  kept <- structure(c(engine = "lme4"), class = c("text_with_name", "character"))
  expect_named(as.character(kept), "engine")
  for (engine in list("lme4", c(engine = "lme4"), I("lme4"), kept, matrix("lme4"))) {
    expect_identical(maihda_plain_engine(engine), "lme4")
  }
  for (engine in list(NULL, 1, c(a = 1), factor("lme4"), list(engine = "lme4"), NA)) {
    expect_identical(maihda_plain_engine(engine), engine)
  }
  d <- people()
  for (engine in list(c(engine = "lmer"), c(engine = "LME4"), c(a = "lme4", b = "brms"),
                      factor("lme4"), list("lme4"), c(engine = NA_character_))) {
    expect_error(fit_maihda(model, d, engine = engine), "'engine' should be one of",
                 fixed = TRUE)
  }
  for (call in list(maihda, compare_maihda_groups)) {
    expect_error(call(model, d, "region", engine = c(engine = "lmer")),
                 "'engine' should be one of", fixed = TRUE)
  }
})
