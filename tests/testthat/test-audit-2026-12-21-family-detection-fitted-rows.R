# 2026-12-21 (finding F01, packet 2026-12-21-family-detection-fitted-rows): with `family`
# left at its default, fit_maihda(), maihda(), compare_maihda_groups() and
# maihda_describe() chose it from the outcome of rows no model fits: those without a
# context, id or time value, which enter the formula only after the choice, and those
# without a group, which no formula holds. One such row with a third outcome value
# changed the model: a 0/1 outcome was fitted as gaussian, a character one failed inside
# lmer(), and an ordered one ended in 'engine = "ordinal" does not support 'context''.
# The choice now leaves such a row out, so it changes nothing: most blocks compare a call
# with the same call without the row.
#
# maihda_describe() also summarised the third value under the family of the other rows
# (a 2 in a 0/1 outcome as two events, a third label as an error).
#
# The binomial fits take nAGQ = 0: the tests compare models of the same rows, so the
# faster approximation serves. Every random draw runs inside fd21_keep_seed(), so this
# file leaves the random stream the later test files read as it found it (see
# setup-seed.R).

# Evaluate `expr` under `seed` and put the caller's RNG state back.
fd21_keep_seed <- function(seed, expr) {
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

# The value of `expr` with its warnings and messages collected; an error is its value.
fd21_run <- function(expr) {
  w <- m <- character(0)
  value <- withCallingHandlers(
    tryCatch(expr, error = function(e) e),
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    },
    message = function(cnd) {
      m <<- c(m, conditionMessage(cnd))
      invokeRestart("muffleMessage")
    })
  list(value = value, warnings = w, messages = m)
}

# 240 rows with a 0/1 outcome y in a 2 x 2 design. fd21_row is the row that a test takes
# out of the fit, by blanking one of its columns, and gives a third outcome value.
fd21_row <- 5L
fd21_data <- function(seed = 44, n = 240) {
  fd21_keep_seed(seed, {
    d <- data.frame(g = sample(c("a", "b"), n, replace = TRUE),
                    r = sample(c("p", "q"), n, replace = TRUE),
                    country = rep(c("X", "Y"), length.out = n),
                    school = sample(paste0("s", 1:10), n, replace = TRUE),
                    region = sample(paste0("t", 1:10), n, replace = TRUE),
                    x = stats::rnorm(n), stringsAsFactors = FALSE)
    d$y <- stats::rbinom(n, 1, stats::plogis(-0.2 + 0.7 * (d$g == "b")))
    d
  })
}

# The 0/1 outcome `y` in three codings, each with a third value in the rows `odd`.
fd21_codings <- function(y, odd = fd21_row) {
  recode <- function(zero, one, third) {
    z <- ifelse(y == 1, one, zero)
    z[odd] <- third
    z
  }
  list(numeric = recode(0, 1, 2),
       character = recode("no", "yes", "unknown"),
       ordered = factor(recode("low", "mid", "high"),
                        levels = c("low", "mid", "high"), ordered = TRUE))
}

# Two runs of fit_maihda() gave the same binomial model of the same rows.
fd21_expect_same_fit <- function(run, ref) {
  expect_s3_class(run$value, "maihda_model")
  expect_identical(run$value$family$family, "binomial")
  expect_identical(run$value$engine, "lme4")
  expect_identical(run$warnings, ref$warnings)
  expect_identical(stats::nobs(run$value$model), stats::nobs(ref$value$model))
  expect_equal(lme4::fixef(run$value$model), lme4::fixef(ref$value$model),
               tolerance = 1e-8)
  expect_equal(lme4::getME(run$value$model, "theta"),
               lme4::getME(ref$value$model, "theta"), tolerance = 1e-8)
}

test_that("the outcome is read on the rows maihda_strata_bin_rows() keeps", {
  d <- fd21_data()
  d$person <- rep(1:60, each = 4)
  d$wave <- rep(0:3, times = 60)
  d$x[3] <- -5                       # log(x + 4) is NaN there
  d$y[4] <- NA
  d$school[c(1, 5)] <- NA
  d$region[7] <- NA
  d$person[9] <- NA
  d$wave[11] <- NA
  d$country[13] <- NA
  w <- replace(rep(1, nrow(d)), 15, NA)
  o <- replace(rep(0, nrow(d)), 17, NA)
  f <- y ~ log(x + 4) + (1 | g:r)
  read <- function(...) {
    suppressWarnings(maihda_analytic_response(f, d, subset = -19, weights = w,
                                              offset = o, ...))
  }
  dropped <- function(...) setdiff(seq_len(nrow(d)), as.integer(names(read(...))))
  always <- c(3L, 4L, 15L, 17L, 19L)
  expect_identical(dropped(), always)
  extras <- list(school = c(1L, 5L), region = 7L, person = 9L, wave = 11L)
  for (vars in list("school", c("school", "region"), c("person", "wave"),
                    c("school", "not_a_column"))) {
    out <- sort(c(always, unlist(extras[intersect(vars, names(extras))], use.names = FALSE)))
    expect_identical(dropped(extra_vars = vars), out)
    keep <- suppressWarnings(maihda_strata_bin_rows(f, d, subset = -19, weights = w,
                                                    offset = o, extra_vars = vars))
    expect_identical(which(!keep), out)
    expect_identical(unname(read(extra_vars = vars)), d$y[keep])
  }
  # A name that is not syntactic, and a formula with a further random effect.
  names(d)[names(d) == "school"] <- "my school"
  f <- y ~ log(x + 4) + (1 | g:r) + (1 | country)
  expect_identical(dropped(extra_vars = "my school"), sort(c(always, 1L, 5L, 13L)))
})

test_that("the outcome is evaluated on every row before those without a context go", {
  # As in a model with the context in its formula: the median is that of all the rows.
  d <- fd21_data()
  d$z <- seq_len(nrow(d))
  d$school[d$z > 140] <- NA
  f <- I(z > stats::median(z)) ~ x + (1 | g:r)
  frame <- stats::model.frame(I(z > stats::median(z)) ~ x + g + r + school, data = d)
  resp <- maihda_analytic_response(f, d, extra_vars = "school")
  expect_identical(sum(resp), 20L)
  expect_identical(as.vector(resp), as.vector(stats::model.response(frame)))
  expect_true(maihda_response_is_binary(f, d, extra_vars = "school"))
})

test_that("fit_maihda(): a row without a context value does not choose the family", {
  d <- fd21_data()
  fit <- function(data, formula = y ~ x + (1 | g:r), context = "school") {
    fd21_run(fit_maihda(formula, data = data, context = context, nAGQ = 0))
  }
  ref <- fit(d[-fd21_row, ])
  expect_identical(sum(grepl("appears to be binary", ref$warnings)), 1L)
  expect_identical(stats::nobs(ref$value$model), 239L)
  d$school[fd21_row] <- NA
  codings <- fd21_codings(d$y)
  for (k in names(codings)) {
    d$y <- codings[[k]]
    fd21_expect_same_fit(fit(d), ref)
  }
  # The outcome as an expression.
  as_factor <- fit(d, formula = factor(y, ordered = FALSE) ~ x + (1 | g:r))
  expect_identical(as_factor$value$family$family, "binomial")
  expect_identical(as_factor$value$engine, "lme4")
  # The model with the context written in its formula.
  written <- fit(suppressMessages(make_strata(d, c("g", "r"))$data), context = NULL,
                 formula = y ~ x + (1 | stratum) + (1 | school))
  fd21_expect_same_fit(written, ref)
  # Either of two contexts drops the row.
  d <- fd21_data()
  both <- c("school", "region")
  ref2 <- fit(d[-fd21_row, ], context = both)
  d$region[fd21_row] <- NA
  d$y <- fd21_codings(d$y)$ordered
  fd21_expect_same_fit(fit(d, context = both), ref2)
})

test_that("maihda(): a row without a context value chooses neither engine nor family", {
  d <- fd21_data()
  run <- function(data) {
    fd21_run(maihda(y ~ x + (1 | g:r), data = data, context = "school", nAGQ = 0))
  }
  ref <- run(d[-fd21_row, ])
  d$school[fd21_row] <- NA
  codings <- fd21_codings(d$y)
  for (k in c("numeric", "ordered")) {
    d$y <- codings[[k]]
    a <- run(d)
    expect_s3_class(a$value, "maihda_analysis")
    expect_false(any(grepl("ordered factor", c(a$messages, a$warnings))))
    expect_identical(a$warnings, ref$warnings)
    expect_identical(a$value$model$family$family, "binomial")
    expect_identical(a$value$model$engine, "lme4")
    expect_equal(a$value$summary$vpc, ref$value$summary$vpc, tolerance = 1e-8)
    expect_equal(a$value$pcv, ref$value$pcv, tolerance = 1e-8)
  }
})

test_that("compare_maihda_groups(): nor does a row without a context or a group", {
  d <- fd21_data()
  compare <- function(data, ...) {
    fd21_run(compare_maihda_groups(y ~ 1 + (1 | g:r), data = data, group = "country",
                                   nAGQ = 0, ...))
  }
  same <- function(run, ref) {
    expect_s3_class(run$value, "maihda_group_comparison")
    expect_identical(attr(run$value, "family"), "binomial")
    expect_false(any(grepl("ordered factor", c(run$messages, run$warnings))))
    expect_identical(run$warnings, ref$warnings)
    expect_identical(run$value$status, c("ok", "ok"))
    expect_equal(as.data.frame(run$value), as.data.frame(ref$value), tolerance = 1e-8)
  }
  codings <- fd21_codings(d$y)[c("numeric", "ordered")]
  with_context <- compare(d[-fd21_row, ], context = "school")
  without <- compare(d[-fd21_row, ])
  for (coding in codings) {
    no_school <- no_country <- replace(d, "y", list(coding))
    no_school$school[fd21_row] <- NA
    no_country$country[fd21_row] <- NA
    same(compare(no_school, context = "school"), with_context)
    same(compare(no_country), without)
  }
})

test_that("compare_maihda_groups() finds the rows without a group as it forms the groups", {
  # The groups come from as.character(): a row in an explicit NA level is in none, NaN is
  # a group of its own, and a column model.frame() refuses, a POSIXlt, makes groups too.
  d <- fd21_data()
  odd <- replace(d, "y", list(fd21_codings(d$y)$numeric))
  day <- as.POSIXct("2020-01-01", tz = "UTC") + 1e6 * rep(1:2, length.out = nrow(d))
  nan <- replace(rep(c(1, 2), length.out = nrow(d)), c(fd21_row, which(d$x > 0.8)), NaN)
  # No model is fitted: every group is below min_group_n.
  unfitted <- function(data, country, shared_strata, formula = y ~ 1 + (1 | g:r)) {
    data$country <- country
    fd21_run(compare_maihda_groups(formula, data = data, group = "country",
                                   min_group_n = 1000, shared_strata = shared_strata))$value
  }
  family_of <- function(...) attr(unfitted(...), "family")
  for (shared in c(TRUE, FALSE)) {
    expect_identical(family_of(odd, addNA(replace(d$country, fd21_row, NA)), shared),
                     "binomial")
    expect_identical(family_of(odd, as.POSIXlt(replace(day, fd21_row, NA)), shared),
                     "binomial")
    expect_identical(family_of(d, as.POSIXlt(day), shared), "binomial")
    expect_identical(family_of(odd, nan, shared), "gaussian")
  }
  # The shared auto-bin cut-points count the rows of the NaN group: it holds the highest x,
  # which would otherwise lie outside every stratum.
  binned <- unfitted(d, nan, TRUE, formula = y ~ 1 + (1 | g:x))
  expect_identical(binned$group, c("1", "2", "NaN"))
  expect_identical(binned$n, c(sum(nan %in% 1), sum(nan %in% 2), sum(is.nan(nan))))
  # They leave out a row in an explicit NA level, as one with a missing group.
  compare <- function(data) {
    as.data.frame(compare_maihda_groups(y ~ 1 + (1 | g:x), data = data, group = "country",
                                        nAGQ = 0, family = "binomial"))
  }
  d$country[d$x > 0.8] <- NA
  grouped <- compare(d[!is.na(d$country), ])
  expect_equal(compare(d), grouped, tolerance = 1e-8)
  d$country <- addNA(d$country)
  expect_equal(compare(d), grouped, tolerance = 1e-8)
})

test_that("a longitudinal fit: nor does a row without an id or a time", {
  d <- fd21_keep_seed(7, {
    n <- 60
    p <- data.frame(person = seq_len(n), g = sample(c("a", "b"), n, replace = TRUE),
                    r = sample(c("p", "q"), n, replace = TRUE), u = stats::rnorm(n))
    long <- p[rep(seq_len(n), each = 4), ]
    long$wave <- rep(0:3, times = n)
    long$y <- stats::rbinom(4 * n, 1, stats::plogis(0.3 * long$wave - 0.4 + long$u))
    rownames(long) <- NULL
    long
  })
  # The family fit_maihda() settles on, with its warnings and without the fit itself.
  # The formula leaves out the time, which the fit adds to it.
  settled <- function(data) {
    m <- fd21_run(fit_maihda(y ~ 1 + (1 | g:r), data = data, id = "person",
                             time = "wave", .metadata_only = TRUE))
    if (inherits(m$value, "error")) return(conditionMessage(m$value))
    c(m$value$family$family, m$warnings)
  }
  ref <- settled(d[-fd21_row, ])
  expect_identical(ref[1], "binomial")
  for (coding in fd21_codings(d$y)) {
    for (column in c("person", "wave")) {
      odd <- replace(d, "y", list(coding))
      odd[[column]][fd21_row] <- NA
      expect_identical(settled(odd), ref)
    }
  }
  # maihda() picks the engine before the first fit.
  for (column in c("person", "wave")) {
    odd <- replace(d, "y", list(fd21_codings(d$y)$ordered))
    odd[[column]][fd21_row] <- NA
    a <- fd21_run(maihda(y ~ 1 + (1 | g:r), data = odd, id = "person", time = "wave",
                         stratum_slope = FALSE, nAGQ = 0))
    expect_s3_class(a$value, "maihda_analysis")
    expect_identical(a$value$model$engine, "lme4")
    expect_identical(a$value$model$family$family, "binomial")
    expect_false(any(grepl("ordered factor", a$messages)))
  }
})

test_that("three outcome levels among the fitted rows are still ordinal", {
  d <- fd21_data()
  d$y <- fd21_codings(d$y, odd = c(5L, 40L, 90L))$ordered
  d$school[fd21_row] <- NA
  no_context <- "engine = \"ordinal\" does not support 'context'"
  for (call in list(quote(fit_maihda(y ~ x + (1 | g:r), data = d, context = "school")),
                    quote(maihda(y ~ x + (1 | g:r), data = d, context = "school")),
                    quote(compare_maihda_groups(y ~ x + (1 | g:r), data = d,
                                                group = "country", context = "school")))) {
    run <- fd21_run(eval(call))
    expect_s3_class(run$value, "error")
    expect_match(conditionMessage(run$value), no_context, fixed = TRUE)
  }
  desc <- maihda_describe(y ~ x + (1 | g:r), data = d, context = "school")
  expect_identical(desc$family, "cumulative")
})

test_that("a single outcome level among the fitted rows is not made ordinal by the others", {
  # No model of a constant ordered outcome: each call fails as it does without the rows
  # that hold the other two levels.
  d <- fd21_data()
  odd <- c(fd21_row, 41L)
  d$y <- factor(replace(rep("low", nrow(d)), odd, c("mid", "high")),
                levels = c("low", "mid", "high"), ordered = TRUE)
  d$school[odd] <- NA
  f <- y ~ x + (1 | g:r)
  calls <- list(
    function(data) fit_maihda(f, data = data, context = "school"),
    function(data) maihda(f, data = data, context = "school"),
    function(data) maihda_describe(f, data = data, context = "school"),
    function(data) compare_maihda_groups(f, data = data, group = "country",
                                         context = "school")$status,
    function(data) {
      data$country[is.na(data$school)] <- NA
      compare_maihda_groups(f, data = data, group = "country")$status
    })
  for (call in calls) {
    run <- fd21_run(call(d))
    ref <- fd21_run(call(d[-odd, ]))
    outcome <- function(r) if (inherits(r$value, "error")) conditionMessage(r$value) else r$value
    expect_identical(outcome(run), outcome(ref))
    expect_identical(run$warnings, ref$warnings)
    expect_false(any(grepl("ordered factor", c(run$messages, run$warnings))))
  }
})

# The description of a 0/1 outcome `y` in the data `d`, counted by hand.
fd21_expect_counts <- function(desc, d, y, labels) {
  expect_identical(desc$family, "binomial")
  expect_identical(desc$overview$n_total, nrow(d))
  expect_identical(desc$overview$n_missing_outcome, sum(is.na(y)))
  expect_identical(desc$outcome_overall$n_nonmissing, sum(!is.na(y)))
  expect_identical(desc$outcome_overall$outcome_events, sum(y, na.rm = TRUE))
  expect_identical(desc$outcome_overall$outcome_trials, as.numeric(sum(!is.na(y))))
  expect_identical(desc$outcome_levels$level, labels)
  expect_identical(desc$outcome_levels$n, as.vector(table(y)))
  cell <- paste(d$g, d$r)
  at <- match(paste(desc$strata$g, desc$strata$r), sort(unique(cell)))
  expect_identical(desc$strata$outcome_events, as.vector(tapply(y, cell, sum, na.rm = TRUE))[at])
  expect_identical(desc$strata$n_missing_outcome, as.vector(tapply(is.na(y), cell, sum))[at])
}

test_that("maihda_describe() counts an outcome value no model sees as missing", {
  d <- fd21_data()
  y <- as.numeric(d$y)
  y[fd21_row] <- NA
  d$school[fd21_row] <- NA
  codings <- fd21_codings(d$y)
  labels <- list(numeric = c("0", "1"), character = c("no", "yes"), ordered = c("low", "mid"))
  f <- y ~ x + (1 | g:r)
  for (k in names(codings)) {
    d$y <- codings[[k]]
    auto <- fd21_run(maihda_describe(f, data = d, context = "school"))
    expect_identical(auto$warnings, character(0))
    expect_true(auto$value$family_detected)
    fd21_expect_counts(auto$value, d, y, labels[[k]])
    expect_identical(auto$value$event_level, labels[[k]][2])
    given <- maihda_describe(f, data = d, context = "school", family = "binomial")
    fd21_expect_counts(given, d, y, labels[[k]])
  }
  # The second of two contexts is the one missing.
  two <- replace(fd21_data(), "y", list(codings$numeric))
  two$region[fd21_row] <- NA
  fd21_expect_counts(maihda_describe(f, data = two, context = c("school", "region")),
                     two, y, c("0", "1"))
  # An expression, whose levels the extra value would add to.
  fd21_expect_counts(maihda_describe(factor(as.character(y)) ~ x + (1 | g:r), data = d,
                                     context = "school"), d, y, c("low", "mid"))
  # The description of the fit counts the same.
  fit <- fd21_run(fit_maihda(f, data = d, context = "school", nAGQ = 0))$value
  fd21_expect_counts(maihda_describe(fit), d, y, c("0", "1"))
})

test_that("maihda_describe() leaves the other outcomes of a row without a context", {
  d <- fd21_data()
  d$school[c(fd21_row, 6)] <- NA
  f <- y ~ x + (1 | g:r)
  # A value the model does see.
  fd21_expect_counts(maihda_describe(f, data = d, context = "school"), d,
                     as.numeric(d$y), c("0", "1"))
  # A family without two levels: every observed value counts, as ?maihda_describe says.
  d$y[fd21_row] <- 2
  lpm <- maihda_describe(f, data = d, context = "school", family = "gaussian")
  expect_identical(lpm$outcome_overall$n_nonmissing, 240L)
  expect_identical(lpm$outcome_overall$outcome_max, 2)
  # Successes out of trials: 2 of 3 is an outcome, though the fitted rows hold 0 and 1.
  d$m <- replace(rep(1, 240), fd21_row, 3)
  agg <- y | trials(m) ~ x + (1 | g:r)
  expect_false(maihda_response_is_binary(agg, d, extra_vars = "school"))
  expect_false(maihda_response_is_ordinal(agg, d, extra_vars = "school"))
  counts <- maihda_describe(agg, data = d, context = "school", family = "binomial")
  expect_identical(counts$outcome_overall$outcome_events, sum(d$y))
  expect_identical(counts$outcome_overall$outcome_trials, 242)
  # A row with a context keeps its value. The third and the fifth row hold a 2 and no
  # model fits either, but only the fifth lacks a context.
  expect_identical(
    maihda_describe_drop_context_values(c(0, 1, 2, 1, 2), stats::binomial(),
                                        keep = c(TRUE, TRUE, FALSE, TRUE, FALSE),
                                        no_context = c(FALSE, FALSE, FALSE, FALSE, TRUE)),
    c(0, 1, 2, 1, NA))
})
