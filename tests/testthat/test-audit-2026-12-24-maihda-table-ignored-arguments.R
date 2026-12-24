# 2026-12-24 (findings F01 and F02): maihda_table() on a maihda() analysis took any further
# argument without a word. conf_level = 0.8 left the null intercept's 95% limits (on
# maihda_health_data 28.034 [26.590, 29.478], where 80% limits are [27.151, 28.917]),
# conf_level = 5 passed, df_method, bootstrap, n_boot, response_vpc and seed changed nothing,
# and neither did a misspelt n_stratum = 3 or include_fix = TRUE. summary() on the same
# analysis refused the six options, but only under their full names: summary(a, conf = 0.8)
# returned 95% limits, where summary() on the fitted model binds conf to conf_level. For a
# crossed-dimensions analysis its message advised summary(x$model_adjusted), which is NULL.
#
# maihda_table() was also silent about a saved binomial analysis fitted with WeMix's internal
# centring, about which summary(), print(), plot(), tidy() and glance() warn: it showed the
# wrong AUC of such a fit (0.679 against 0.697 in a twin centred in the data) and no ranked
# strata, without saying why. maihda_interactions() returned the affected standard errors and
# p-values without a word too.
#
# The user's decisions: maihda_table() on an analysis stops on the six options, on a name it
# does not have and on an unnamed argument after `digits`; summary() on an analysis refuses
# its options under a shortened name too and still ignores a name it does not have;
# maihda_table() and maihda_interactions() warn about the centring; $strata_note gives the
# reason whenever the strata cannot be ranked. A call on one fitted model is as it was.
#
# The WeMix block needs no WeMix: it relabels an lme4 analysis as one whose fits recorded
# centring. test-audit-2026-09-14.R has the same warnings on WeMix's own fits.
#
# Random numbers are drawn inside mta24_keep_seed() only, so this file leaves the stream the
# later test files read as it found it (see setup-seed.R).

# Evaluate `expr` under `seed` and put the caller's RNG state back.
mta24_keep_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    if (had) {
      assign(".Random.seed", old, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }, add = TRUE)
  set.seed(seed)
  force(expr)
}

# 60 rows without random numbers: the 6 strata of sex (2 levels) x eth (3 levels) hold 10
# each, with the means below, and x has mean 0 in every stratum. yb is a 0/1 outcome that
# varies within every stratum.
mta24_means <- c(2.0, 3.1, 2.9, 3.4, 4.6, 6.0)

mta24_data <- function() {
  cells <- expand.grid(sex = c("f", "m"), eth = c("a", "b", "c"),
                       KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  e <- c(0.5, -0.5, 0.3, -0.3, 0, -0.5, 0.5, -0.3, 0.3, 0)
  d <- do.call(rbind, lapply(1:6, function(j) {
    data.frame(cells[j, ], x = rep(c(-2, -1, 0, 1, 2), 2), y = mta24_means[j] + e,
               row.names = NULL)
  }))
  d$yb <- as.integer(d$y + 2 * stats::qlogis(((1:60 * 37) %% 61) / 61) > 3.7)
  d
}

mta24_analysis <- function(...) {
  suppressMessages(maihda(y ~ sex + eth + (1 | sex:eth), data = mta24_data(), ...))
}

mta24_crossed <- function(formula) {
  suppressWarnings(suppressMessages(
    maihda(formula, data = mta24_data(), decomposition = "crossed-dimensions")))
}

# The null model's intercept on this balanced design: the mean of the stratum means, with
# standard error sqrt(MSB / N) and J - 1 = 5 degrees of freedom.
mta24_null_intercept <- function(level) {
  se <- sqrt(10 * sum((mta24_means - mean(mta24_means))^2) / 5 / 60)
  mean(mta24_means) + c(0, -1, 1) * stats::qt((1 + level) / 2, 5) * se
}

# The first row (the intercept) of the results table, in its first three number columns.
mta24_intercept <- function(tab) unname(unlist(tab$models[1, 2:4]))

# A table without the call it records.
mta24_strip <- function(tab) tab[names(tab) != "call"]

# The message `expr` stops with, "" if it does not stop.
mta24_stop <- function(expr) {
  tryCatch({
    expr
    ""
  }, error = conditionMessage)
}

# How often `expr` warns about WeMix's centring. Any other warning passes through.
mta24_centring_warnings <- function(expr) {
  n <- 0L
  withCallingHandlers(expr, warning = function(w) {
    if (grepl("internal centring", conditionMessage(w), fixed = TRUE)) {
      n <<- n + 1L
      invokeRestart("muffleWarning")
    }
  })
  n
}

test_that("an analysis's table and summary refuse every option of summary()", {
  a <- mta24_analysis()
  # Read off the method, so that an option added to it has to be refused here too.
  options <- setdiff(names(formals(summary.maihda_model)), c("object", "..."))
  expect_true(all(c("conf_level", "df_method", "bootstrap", "n_boot", "response_vpc",
                    "seed") %in% options))
  for (option in options) {
    args <- c(list(a), stats::setNames(list(1), option))
    refusal <- paste0("cannot apply '", option, "'.")
    expect_error(do.call(maihda_table, args), refusal, fixed = TRUE)
    expect_error(do.call(summary, args), refusal, fixed = TRUE)
  }
  # Under a shortened name too, wherever R would bind it for a fitted model.
  expect_error(maihda_table(a, conf = 0.8), "cannot apply 'conf_level'.", fixed = TRUE)
  expect_error(maihda_table(a, df = "normal", n_b = 50, n_boot = 60),
               "cannot apply 'df_method', 'n_boot'.", fixed = TRUE)
  expect_error(summary(a, conf = 0.8), "cannot apply 'conf_level'.", fixed = TRUE)
  expect_error(summary(a, "adjusted", n = 50, df = "normal"),
               "cannot apply 'n_boot', 'df_method'.", fixed = TRUE)
  # The value is not needed, so it is not evaluated.
  expect_error(maihda_table(a, conf_level = stop("evaluated")), "cannot apply 'conf_level'.",
               fixed = TRUE)
  # A wrapper's own arguments are named as the user wrote them.
  wrapper <- function(x, ...) maihda_table(x, ...)
  expect_error(wrapper(a, conf_level = 0.8), "cannot apply 'conf_level'.", fixed = TRUE)
  # maihda() takes response_vpc and seed as well, but the table has no row for them.
  expect_match(mta24_stop(maihda_table(a, seed = 1)), "see maihda_vpc_response().",
               fixed = TRUE)
  expect_false(grepl("vpc_response", mta24_stop(maihda_table(a, conf_level = 0.8))))
  # maihda() takes conf_level on every engine and the others for lme4 fits, and the adjusted
  # model is the one whose coefficients another reference is for.
  msg <- mta24_stop(maihda_table(a, conf_level = 0.8))
  expect_match(msg, "Set conf_level (with lme4 also bootstrap / n_boot) on maihda() itself",
               fixed = TRUE)
  expect_match(msg, "e.g. maihda_table(x$model_adjusted, df_method = \"bootstrap\"", fixed = TRUE)
  msg <- mta24_stop(summary(a, conf_level = 0.8))
  expect_match(msg, "(with lme4 also bootstrap / n_boot / response_vpc / seed) on maihda() itself",
               fixed = TRUE)
  expect_match(msg, "e.g. summary(x$model_adjusted, df_method = \"bootstrap\"", fixed = TRUE)
})

test_that("an analysis's table refuses an argument it does not have", {
  a <- mta24_analysis()
  expect_error(maihda_table(a, n_stratum = 3), "has no argument 'n_stratum'.", fixed = TRUE)
  expect_error(maihda_table(a, include_fix = TRUE), "has no argument 'include_fix'.",
               fixed = TRUE)
  expect_error(maihda_table(a, conf.level = 0.8, foo = 1, foo = 2),
               "has no argument 'conf.level' or 'foo'.", fixed = TRUE)
  # The message lists every argument there is.
  msg <- mta24_stop(maihda_table(a, foo = 1))
  for (arg in setdiff(names(formals(maihda_table)), c("x", "..."))) {
    expect_match(msg, paste0("'", arg, "'"), fixed = TRUE)
  }
  expect_error(maihda_table(a, 10L, "response", "adjusted", 3, 0.8),
               "takes no unnamed argument after 'digits'.", fixed = TRUE)
  # An option of summary() comes first, since its message says where to set it.
  expect_error(maihda_table(a, foo = 1, conf_level = 0.8), "cannot apply 'conf_level'.",
               fixed = TRUE)
})

test_that("the arguments an analysis's table and summary have work as before", {
  a <- mta24_analysis()
  expect_no_warning(tab <- maihda_table(a, n_strata = 2, scale = "link", which = "null",
                                        digits = 2))
  expect_identical(tab[c("n_strata", "scale", "ranked_by", "digits")],
                   list(n_strata = 2L, scale = "link", ranked_by = "null", digits = 2))
  expect_null(tab$strata_note)
  same <- function(other) expect_identical(mta24_strip(other), mta24_strip(tab))
  same(maihda_table(a, 2, "link", "null", 2))
  same(maihda_table(a, n_str = 2, sc = "link", wh = "null", di = 2))
  # A trailing comma leaves an empty argument, which is none.
  same(maihda_table(a, 2, "link", "null", 2, ))
  same(maihda_table(a, 2, "link", "null", 2, include_fixed = FALSE))
  wrapper <- function(x, ...) maihda_table(x, ...)
  same(wrapper(a, n_strata = 2, scale = "link", which = "null", digits = 2))
  same(wrapper(a, 2, "link", "null", 2, ))
  expect_identical(maihda_table(a, include_fixed = TRUE)$fixed_effects$model,
                   rep(c("null", "adjusted"), c(1, 4)))

  # summary() takes a name it does not have as before, and picks the model.
  expect_identical(summary(a, foo = 1), summary(a))
  expect_identical(summary(a, w = "adjusted")$fixed_effects,
                   a$summary_adjusted$fixed_effects)
})

test_that("a table of one fitted model still hands further arguments to summary()", {
  m <- mta24_analysis()$model
  tab <- maihda_table(m)
  expect_equal(mta24_intercept(tab), mta24_null_intercept(0.95), tolerance = 1e-6)
  expect_equal(mta24_intercept(maihda_table(m, conf_level = 0.8)), mta24_null_intercept(0.8),
               tolerance = 1e-6)
  expect_identical(maihda_table(m, conf = 0.8)$models, maihda_table(m, conf_level = 0.8)$models)
  expect_identical(maihda_table(m, 10L, "response", "adjusted", 3, FALSE, 1000, 0.8)$models,
                   maihda_table(m, conf_level = 0.8)$models)
  expect_error(maihda_table(m, conf_level = 5), "conf_level")
  expect_identical(mta24_strip(maihda_table(m, n_stratum = 3)), mta24_strip(tab))
})

test_that("conf_level on maihda() reaches the table, as the message advises", {
  tab <- maihda_table(mta24_analysis(conf_level = 0.8))
  expect_equal(mta24_intercept(tab), mta24_null_intercept(0.8), tolerance = 1e-6)
})

test_that("the call each message ends with runs as written", {
  skip_on_cran()
  skip_slow_test()
  # With an adjusted model and, for crossed dimensions, without one: there also where the
  # intercept is the only coefficient, which the bootstrap does not test.
  for (x in list(mta24_analysis(), mta24_crossed(y ~ x + (1 | sex:eth)),
                 mta24_crossed(y ~ 1 + (1 | sex:eth)))) {
    for (msg in c(mta24_stop(maihda_table(x, df_method = "bootstrap")),
                  mta24_stop(summary(x, df_method = "bootstrap")))) {
      advised <- str2lang(sub(".*, e\\.g\\. (.*\\))\\.$", "\\1", msg))
      if (advised$df_method == "bootstrap") advised$n_boot <- 20
      out <- mta24_keep_seed(1, suppressWarnings(eval(advised)))
      if (inherits(out, "maihda_table")) {
        kind <- if (advised$df_method == "bootstrap") "parametric bootstrap" else "Wald"
        expect_true(kind %in% out$fixed_effects$conf.method)
      } else {
        expect_s3_class(out, "maihda_summary")
        expect_identical(out$df_method, advised$df_method)
      }
    }
  }
})

test_that("what shows a saved analysis fitted with WeMix's centring warns", {
  skip_on_cran()
  ordinary <- suppressWarnings(suppressMessages(
    maihda(yb ~ sex + eth + (1 | sex:eth), data = mta24_data(), family = "binomial")))
  # The call a fit made before the centring arguments were refused has recorded.
  saved <- ordinary
  for (m in c("model", "model_adjusted")) {
    saved[[m]]$engine <- "wemix"
    saved[[m]]$model <- list(call = quote(mix(yb ~ x, center_grand = ~ x)))
  }
  shown <- list(
    quote(summary(a)),
    quote(maihda_table(a)),
    quote(maihda_table(a, which = "null", include_fixed = TRUE)),
    quote(maihda_interactions(a)))
  for (call in shown) {
    expect_identical(mta24_centring_warnings(eval(call, list(a = saved))), 1L,
                     info = deparse(call))
    expect_identical(mta24_centring_warnings(eval(call, list(a = ordinary))), 0L,
                     info = deparse(call))
  }
  # A Gaussian analysis's stored numbers never used the affected predictions.
  gaussian <- mta24_analysis()
  for (m in c("model", "model_adjusted")) {
    gaussian[[m]]$engine <- "wemix"
    gaussian[[m]]$model <- saved[[m]]$model
  }
  expect_identical(mta24_centring_warnings(maihda_table(gaussian)), 0L)
  expect_identical(mta24_centring_warnings(maihda_interactions(gaussian)), 0L)

  # Its strata cannot be ranked, and the table says why.
  tab <- suppressWarnings(maihda_table(saved))
  expect_null(tab$strata)
  expect_match(tab$strata_note, "^The strata could not be ranked: This wemix fit was made")
  expect_match(paste(utils::capture.output(print(tab)), collapse = "\n"),
               paste("\nRanked strata:", tab$strata_note), fixed = TRUE)
})

test_that("the table gives the reason whenever the strata cannot be ranked", {
  a <- mta24_analysis()
  # A growth model's strata are trajectories: its note stands, whatever the ranking says.
  growth <- a
  growth$mode <- "longitudinal"
  growth$model_adjusted$longitudinal_info <- list()
  plain <- maihda_table(growth)$strata_note
  expect_match(plain, "^Strata are trajectories")

  testthat::local_mocked_bindings(maihda_strata_ranking = function(...) stop("no draws left"),
                                  .package = "MAIHDA")
  for (x in list(a, a$model)) {
    tab <- maihda_table(x)
    expect_null(tab$strata)
    expect_identical(tab$strata_note, "The strata could not be ranked: no draws left")
    expect_match(paste(utils::capture.output(print(tab)), collapse = "\n"),
                 "\nRanked strata: The strata could not be ranked: no draws left\n",
                 fixed = TRUE)
  }
  expect_identical(maihda_table(growth)$strata_note, plain)
})
