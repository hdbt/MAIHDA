# 2026-12-21 (findings F01 and F02, packet 2026-12-21-describe-outcome-coding).
#
# F01: maihda_describe() summarised the outcome column as it stands, while a fit codes it
# first: a two-level outcome 0/1, an ordered one 1..K over the categories it sees. On a
# formula, a 1/2 outcome had more events than trials, an unused factor level stopped the
# call, integer prior weights were trials for a numeric 0/1 outcome only, and an ordered
# outcome was scored over levels the model does not have. A value that only a dropped row
# holds was summarised too, also for a fit whose outcome is an expression. Under
# brms::bernoulli() brms codes the outcome itself: any two values 0/1 in order, and a
# single value 1 unless it is 0.
#
# F02: a factor with an explicit NA level, which addNA() makes, stopped the call.
#
# The expected numbers are counted here from the generated 0/1 outcome or its categories,
# never read off a fit. The binomial fits take nAGQ = 0, as only their rows and coding
# matter. Every random draw runs inside do21_keep_seed(), so this file leaves the random
# stream the later test files read as it found it (see setup-seed.R).

# Evaluate `expr` under `seed` and put the caller's RNG state back.
do21_keep_seed <- function(seed, expr) {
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

# 200 rows of a 2 x 2 design with a 0/1 outcome `event`, its three-category version
# `score`, a context `s`, whole-number weights `w` and design weights `sw`.
do21_data <- function(n = 200) {
  do21_keep_seed(44, {
    d <- data.frame(g = sample(c("a", "b"), n, replace = TRUE),
                    r = sample(c("p", "q"), n, replace = TRUE),
                    s = sample(paste0("s", 1:10), n, replace = TRUE),
                    x = stats::rnorm(n), w = sample(1:5, n, replace = TRUE),
                    sw = round(stats::runif(n, 0.5, 3), 2), stringsAsFactors = FALSE)
    d$event <- stats::rbinom(n, 1, stats::plogis(-0.2 + 0.7 * (d$g == "b")))
    d$score <- sample(1:3, n, replace = TRUE, prob = c(0.30, 0.35, 0.35))
    d
  })
}

# The 0/1 outcome `event` in each coding of a two-level outcome, with the labels of its
# two levels. The second level is the event.
do21_codings <- function(event) {
  text <- ifelse(event == 1, "yes", "no")
  two <- c("no", "yes")
  list(
    zero_one = list(y = event, labels = c("0", "1")),
    one_two = list(y = event + 1, labels = c("1", "2")),
    zero_two = list(y = 2 * event, labels = c("0", "2")),
    minus_plus = list(y = 2 * event - 1, labels = c("-1", "1")),
    logical = list(y = event == 1, labels = c("FALSE", "TRUE")),
    text = list(y = text, labels = two),
    factor = list(y = factor(text), labels = two),
    unused_last = list(y = factor(text, levels = c(two, "unknown")), labels = two),
    unused_first = list(y = factor(text, levels = c("unknown", two)), labels = two),
    unused_middle = list(labels = two,
                         y = factor(text, levels = c("no", "maybe", "yes"), ordered = TRUE)))
}

do21_formula <- y ~ x + (1 | g:r)

do21_fit <- function(formula, d, ...) {
  suppressWarnings(suppressMessages(fit_maihda(formula, data = d, ...)))
}

# Checks the description `desc` of `d` against `event`, the 0/1 outcome of each row (NA
# where none is observed), each row standing for `trials` trials. `keep` marks the rows
# a model fits.
do21_expect_events <- function(desc, d, event, labels, trials = rep(1, nrow(d)),
                               keep = rep(TRUE, nrow(d))) {
  seen <- !is.na(event)
  events <- ifelse(seen, event * trials, 0)
  trials <- ifelse(seen, trials, 0)
  expect_identical(desc$outcome_kind, "binomial")
  expect_equal(desc$overview$n_missing_outcome, sum(!seen))
  expect_equal(desc$outcome_overall$n_nonmissing, sum(seen))
  expect_equal(desc$outcome_overall$outcome_events, sum(events))
  expect_equal(desc$outcome_overall$outcome_trials, sum(trials))
  expect_identical(desc$event_level, labels[2])
  expect_identical(desc$outcome_levels$level, labels)
  expect_equal(desc$outcome_levels$n, as.vector(table(factor(event, levels = 0:1))))
  cell <- paste(d$g, d$r)
  at <- match(paste(desc$strata$g, desc$strata$r), sort(unique(cell)))
  by_cell <- function(v) as.vector(tapply(v, cell, sum))[at]
  expect_equal(desc$strata$n, by_cell(rep(1, nrow(d))))
  expect_equal(desc$strata$outcome_events, by_cell(events))
  expect_equal(desc$strata$outcome_trials, by_cell(trials))
  expect_equal(desc$strata$n_missing_outcome, by_cell(!seen))
  by_g <- desc$dimensions[desc$dimensions$dimension == "g", ]
  expect_equal(by_g$outcome_events, as.vector(tapply(events * keep, d$g, sum)))
  expect_equal(by_g$outcome_trials, as.vector(tapply(trials * keep, d$g, sum)))
}

# The $warnings message about values the model does not fit; character(0) without one.
do21_note <- function(desc) {
  desc$warnings$message[desc$warnings$check == "outcome_other_values"]
}

test_that("maihda_describe() counts the events of a two-level outcome in any coding", {
  d <- do21_data()
  codings <- do21_codings(d$event)
  for (k in names(codings)) {
    d$y <- codings[[k]]$y
    for (family in list(NULL, "binomial")) {
      desc <- maihda_describe(do21_formula, data = d, family = family)
      do21_expect_events(desc, d, d$event, codings[[k]]$labels)
      expect_identical(do21_note(desc), character(0))
    }
  }
  # The declared order decides which level is the event.
  d$y <- factor(codings$text$y, levels = c("yes", "no", "unknown"))
  do21_expect_events(maihda_describe(do21_formula, data = d), d, 1 - d$event, c("yes", "no"))
})

test_that("the description of a fit counts the events its formula's does", {
  d <- do21_data()
  codings <- do21_codings(d$event)
  # The fit stores a two-level column as 0/1, so those are its labels.
  for (k in c("one_two", "unused_middle")) {
    d$y <- codings[[k]]$y
    fit <- do21_fit(do21_formula, d, nAGQ = 0)
    do21_expect_events(maihda_describe(fit), d, d$event, c("0", "1"))
  }
})

test_that("weights enter the description of a two-level outcome in any coding", {
  d <- do21_data()
  codings <- do21_codings(d$event)
  # Whole-number prior weights of a binomial model are trials.
  for (k in names(codings)) {
    d$y <- codings[[k]]$y
    do21_expect_events(maihda_describe(do21_formula, data = d, weights = w), d, d$event,
                       codings[[k]]$labels, trials = d$w)
  }
  fit <- do21_fit(do21_formula, d, weights = w, nAGQ = 0)
  do21_expect_events(maihda_describe(fit), d, d$event, c("0", "1"), trials = d$w)
  # A row without a weight has no trials, so no observed outcome.
  d$y <- codings$text$y
  d$w[1:3] <- NA
  do21_expect_events(maihda_describe(do21_formula, data = d, weights = w), d,
                     replace(d$event, 1:3, NA), c("no", "yes"), trials = d$w,
                     keep = !is.na(d$w))
  # Design weights weight the proportion.
  d$y <- codings$one_two$y
  desc <- maihda_describe(do21_formula, data = d, sampling_weights = "sw")
  do21_expect_events(desc, d, d$event, c("1", "2"))
  expect_equal(desc$outcome_overall$outcome_proportion_weighted,
               sum(d$sw * d$event) / sum(d$sw))
})

test_that("an outcome value that no fitted row has counts as missing and is named", {
  d0 <- do21_data()
  codings <- do21_codings(d0$event)
  other <- list(zero_one = 2, one_two = 3, text = "unknown", unused_last = "unknown")
  event <- replace(d0$event, 5, NA)
  keep <- seq_len(nrow(d0)) != 5
  one <- function(value) {
    paste0("1 row has a value of 'y' that is not one of the levels the model fits (", value,
           "); it counts as a missing outcome.")
  }
  for (k in names(other)) {
    d <- d0
    d$y <- codings[[k]]$y
    d$y[5] <- other[[k]]
    labels <- codings[[k]]$labels
    # The row lacks a covariate, a context, a weight or a stratum dimension.
    without <- function(v) replace(d, v, list(replace(d[[v]], 5, NA)))
    desc <- maihda_describe(do21_formula, data = without("x"))
    do21_expect_events(desc, d, event, labels, keep = keep)
    expect_identical(do21_note(desc), one(other[[k]]))
    desc <- maihda_describe(do21_formula, data = without("s"), context = "s")
    do21_expect_events(desc, d, event, labels, keep = keep)
    expect_identical(do21_note(desc), one(other[[k]]))
    desc <- maihda_describe(do21_formula, data = without("w"), weights = w)
    do21_expect_events(desc, d, event, labels, trials = d$w, keep = keep)
    expect_identical(do21_note(desc), one(other[[k]]))
    desc <- maihda_describe(do21_formula, data = without("g"))
    expect_equal(desc$outcome_overall$outcome_events, sum(event, na.rm = TRUE))
    expect_equal(desc$outcome_overall$outcome_trials, sum(keep))
    expect_identical(do21_note(desc), one(other[[k]]))
  }

  # Several rows, more than three values.
  d <- d0
  d$y <- replace(d$event, 1:5, c(9, 2, 4, 3, 2))
  d$x[1:5] <- NA
  desc <- maihda_describe(do21_formula, data = d)
  do21_expect_events(desc, d, replace(d$event, 1:5, NA), c("0", "1"), keep = !is.na(d$x))
  expect_identical(do21_note(desc),
                   paste("5 rows have a value of 'y' that is not one of the levels the",
                         "model fits (2, 3, 4, ...); they count as missing outcomes."))

  # An explicit NA level is a missing outcome, as a missing value is.
  d <- d0
  d$y <- addNA(factor(replace(codings$text$y, 5, NA)))
  is.na(d$y) <- 6
  d$x[5] <- NA
  desc <- maihda_describe(do21_formula, data = d)
  do21_expect_events(desc, d, replace(event, 6, NA), c("no", "yes"), keep = keep)
  expect_identical(do21_note(desc), character(0))
  expect_identical(desc$warnings$message[desc$warnings$check == "explicit_na_level"],
                   "An explicit NA level counts as a missing value: 'y' (1 row).")

  # A dropped row keeps an outcome that the model does fit.
  d <- d0
  d$y <- d$event
  d$x[1:5] <- NA
  desc <- maihda_describe(do21_formula, data = d)
  do21_expect_events(desc, d, d$event, c("0", "1"), keep = !is.na(d$x))
  expect_identical(do21_note(desc), character(0))
})

test_that("the description of a fit leaves out an outcome value it does not fit", {
  d <- do21_data()
  d$y <- replace(d$event, 5, 2)
  d$x[5] <- NA
  event <- replace(d$event, 5, NA)
  # A plain column is recoded by the fit, which leaves the value missing.
  desc <- maihda_describe(do21_fit(do21_formula, d, nAGQ = 0))
  do21_expect_events(desc, d, event, c("0", "1"), keep = !is.na(d$x))
  expect_identical(do21_note(desc), character(0))
  # An expression is not, so the description finds the value in the data.
  for (f in list(I(y * 1) ~ x + (1 | g:r), factor(y) ~ x + (1 | g:r))) {
    desc <- maihda_describe(do21_fit(f, d, nAGQ = 0))
    do21_expect_events(desc, d, event, c("0", "1"), keep = !is.na(d$x))
    expect_match(do21_note(desc), "not one of the levels the model fits (2)", fixed = TRUE)
    do21_expect_events(maihda_describe(f, data = d), d, event, c("0", "1"),
                       keep = !is.na(d$x))
  }
})

test_that("an ordered outcome is scored over the categories the model fits", {
  d <- do21_data()
  seen <- c("l1", "l3", "l4")
  d$y <- factor(seen[d$score], levels = paste0("l", 1:4), ordered = TRUE)
  expect_scores <- function(desc, d, score) {
    cell <- paste(d$g, d$r)
    at <- match(paste(desc$strata$g, desc$strata$r), sort(unique(cell)))
    middle <- function(v) sort(v)[ceiling(sum(!is.na(v)) / 2)]
    expect_identical(desc$outcome_summary, "category scores 1..3 (cumulative)")
    expect_identical(desc$outcome_levels$level, seen)
    expect_equal(desc$outcome_levels$n, as.vector(table(score)))
    expect_equal(desc$outcome_overall$outcome_mean_score, mean(score, na.rm = TRUE))
    expect_equal(desc$outcome_overall$outcome_median_score, middle(score))
    expect_identical(desc$outcome_overall$outcome_median_category, seen[middle(score)])
    expect_equal(desc$strata$outcome_mean_score,
                 as.vector(tapply(score, cell, mean, na.rm = TRUE))[at])
    expect_identical(desc$strata$outcome_median_category,
                     seen[as.vector(tapply(score, cell, middle))[at]])
    expect_equal(desc$overview$n_missing_outcome, sum(is.na(score)))
  }
  # l2 is declared and never observed. Scored 1, 3 and 4, the median would be l4.
  desc <- maihda_describe(do21_formula, data = d)
  expect_identical(desc$family, "cumulative")
  expect_scores(desc, d, d$score)
  expect_identical(desc$outcome_overall$outcome_median_category, "l3")
  # l2 is observed only where the covariate is not.
  d$y[1:3] <- "l2"
  d$x[1:3] <- NA
  score <- replace(d$score, 1:3, NA)
  desc <- maihda_describe(do21_formula, data = d)
  expect_scores(desc, d, score)
  expect_identical(do21_note(desc),
                   paste("3 rows have a value of 'y' that is not one of the levels the",
                         "model fits (l2); they count as missing outcomes."))
  # A single category is scored 1.
  one <- replace(d, "y", list(factor(rep("l3", nrow(d)), levels = levels(d$y), ordered = TRUE)))
  desc <- maihda_describe(do21_formula, data = one, family = "ordinal")
  expect_identical(desc$outcome_summary, "category scores 1..1 (cumulative)")
  expect_identical(desc$outcome_levels$level, "l3")
  expect_equal(desc$outcome_levels$n, nrow(d))
  expect_equal(desc$outcome_overall$outcome_mean_score, 1)
  expect_identical(desc$outcome_overall$outcome_median_category, "l3")
  expect_identical(unique(desc$strata$outcome_median_category), "l3")
  skip_if_not_installed("ordinal")
  fit <- do21_fit(do21_formula, d)
  expect_identical(fit$engine, "ordinal")
  # This engine stores the rows it fits, so none of them lacks an outcome.
  expect_scores(maihda_describe(fit), d[-(1:3), ], score[-(1:3)])
})

test_that("brms codes the outcome as its description does", {
  skip_if_not_installed("brms")
  brms_codes <- function(fit) as.vector(brms::standata(fit$model)$Y)
  unfitted <- function(d, ...) {
    do21_keep_seed(1, do21_fit(do21_formula, d, engine = "brms", empty = TRUE, ...))
  }
  # bernoulli() reaches brms with the outcome as it is in the data.
  d <- do21_data()
  d$y <- replace(d$event + 1, 5, 3)
  d$x[5] <- NA
  event <- replace(d$event, 5, NA)
  fit <- unfitted(d, family = brms::bernoulli())
  expect_equal(brms_codes(fit), d$event[-5])
  for (desc in list(maihda_describe(fit),
                    maihda_describe(do21_formula, data = d, family = brms::bernoulli()))) {
    do21_expect_events(desc, d, event, c("1", "2"), keep = !is.na(d$x))
    expect_match(do21_note(desc), "the model fits (3)", fixed = TRUE)
  }
  # A category found only on dropped rows.
  d$y <- factor(c("l1", "l3", "l4")[d$score], levels = paste0("l", 1:4), ordered = TRUE)
  d$y[5] <- "l2"
  fit <- unfitted(d)
  expect_equal(brms_codes(fit), d$score[-5])
  desc <- maihda_describe(fit)
  expect_identical(desc$outcome_levels$level, c("l1", "l3", "l4"))
  expect_equal(desc$outcome_overall$outcome_mean_score, mean(d$score[-5]))
  expect_match(do21_note(desc), "the model fits (l2)", fixed = TRUE)
  # Two values that are not whole numbers are 0/1 to brms too.
  d0 <- do21_data()
  bern <- brms::bernoulli()
  both <- function(fit, d) {
    list(maihda_describe(fit), maihda_describe(do21_formula, data = d, family = bern))
  }
  for (case in list(list(y = d0$event - 0.5, labels = c("-0.5", "0.5")),
                    list(y = d0$event + 0.5, labels = c("0.5", "1.5")))) {
    d <- replace(d0, "y", list(case$y))
    fit <- unfitted(d, family = bern)
    event <- brms_codes(fit)
    expect_equal(event, d$event)
    for (desc in both(fit, d)) do21_expect_events(desc, d, event, case$labels)
  }
  # A single value other than 0 is 1 to brms. fit_maihda() refuses an outcome with one
  # value, so brms's coding is read from the data brms makes of it.
  data_codes <- function(d) {
    do21_keep_seed(1, as.vector(suppressWarnings(
      brms::make_standata(do21_formula, data = d, family = bern))$Y))
  }
  d <- replace(d0, "y", list(rep(2, nrow(d0))))
  event <- data_codes(d)
  expect_equal(event, rep(1, nrow(d)))
  do21_expect_events(maihda_describe(do21_formula, data = d, family = bern), d, event,
                     c("0", "2"))
  expect_error(unfitted(d, family = bern), "is 2 on all 200 rows the model fits",
               fixed = TRUE)
  # A value beside the single fitted one is not one of the model's levels.
  d <- replace(d0, "y", list(replace(rep(1, nrow(d0)), 5, 2)))
  d$x[5] <- NA
  expect_equal(data_codes(d), rep(1, nrow(d) - 1))
  desc <- maihda_describe(do21_formula, data = d, family = bern)
  do21_expect_events(desc, d, replace(rep(1, nrow(d)), 5, NA), c("0", "1"),
                     keep = !is.na(d$x))
  expect_match(do21_note(desc), "the model fits (2)", fixed = TRUE)
  expect_error(unfitted(d, family = bern), "is 1 on all 199 rows the model fits",
               fixed = TRUE)
  # More than two values: brms refuses them, and so does the description.
  d <- replace(d0, "y", list(d0$event + (d0$score == 3)))
  expect_error(brms::standata(unfitted(d, family = bern)$model), "two different values")
  expect_error(maihda_describe(do21_formula, data = d, family = bern),
               "no binomial model fits it", fixed = TRUE)
})

test_that("maihda_describe() stops on an outcome that no binomial model fits", {
  d <- do21_data()
  for (y in list(d$event + (d$score == 3), rep(2, nrow(d)), d$score + 1, -d$score / 4)) {
    d$y <- y
    message <- paste0("the outcome 'y' is not binary and has values outside 0 to 1 (such as ",
                      y[y < 0 | y > 1][1], "), so no binomial model fits it")
    expect_error(maihda_describe(do21_formula, data = d, family = "binomial"), message,
                 fixed = TRUE)
    expect_error(maihda_describe(do21_formula, data = d, family = "binomial", weights = w),
                 message, fixed = TRUE)
    expect_error(do21_fit(do21_formula, d, family = "binomial", nAGQ = 0))
  }
  # Another family takes such a column.
  expect_equal(maihda_describe(do21_formula, data = d)$outcome_overall$outcome_mean,
               mean(d$y))
  # A value outside 0 to 1 on a row the model drops stops nothing, and is summarised as
  # in the description of the fit.
  d <- do21_data()
  d$y <- replace(d$score / 4, 5, 1.7)
  d$x[5] <- NA
  totals <- function(desc) unlist(desc$outcome_overall[c("outcome_events", "outcome_trials")])
  desc <- maihda_describe(do21_formula, data = d, family = "binomial")
  fit <- do21_fit(do21_formula, d, family = "binomial", nAGQ = 0)
  expect_equal(totals(desc), totals(maihda_describe(fit)))
  # No engine fits such an outcome, so the stop is for a formula only: a fit made to hold
  # one, here by hand, is described as it stands.
  fit$data$y[1] <- 1.5
  expect_error(maihda_describe(fit), NA)
})

test_that("successes out of trials and proportions are described as they stand", {
  d <- do21_data()
  d$m <- d$w + 3
  d$hits <- d$score
  events <- function(f, ...) {
    overall <- maihda_describe(f, data = d, family = "binomial", ...)$outcome_overall
    c(overall$outcome_events, overall$outcome_trials)
  }
  by_hand <- c(sum(d$hits), sum(d$m))
  expect_equal(events(cbind(hits, m - hits) ~ x + (1 | g:r)), by_hand)
  expect_equal(events(hits | trials(m) ~ x + (1 | g:r)), by_hand)
  expect_equal(events(I(hits / m) ~ x + (1 | g:r), weights = m), by_hand)
  expect_equal(events(I(hits / m) ~ x + (1 | g:r)), c(sum(d$hits / d$m), nrow(d)))
  # Two success counts are not the levels of a 0/1 outcome, unless each row is one trial.
  d$hits <- d$event + 2
  expect_equal(events(hits | trials(m) ~ x + (1 | g:r)), c(sum(d$hits), sum(d$m)))
  d$y <- d$event
  d$m <- 1
  desc <- maihda_describe(y | trials(m) ~ x + (1 | g:r), data = d, family = "binomial")
  do21_expect_events(desc, d, d$event, c("0", "1"))
})

# The description without its call and without the $warnings line naming the columns
# whose explicit NA level counts as a missing value.
do21_without_na_line <- function(desc) {
  w <- desc$warnings
  kept <- w$check != "explicit_na_level"
  desc$warnings <- data.frame(check = w$check[kept], message = w$message[kept],
                              stringsAsFactors = FALSE)
  desc[names(desc) != "call"]
}

do21_na_line <- function(desc) {
  desc$warnings$message[desc$warnings$check == "explicit_na_level"]
}

test_that("an explicit NA level of a context is a missing value", {
  d <- do21_data()
  d$y <- d$event
  d$s[1:25] <- NA
  d$x[21:40] <- NA
  plain <- replace(d, "s", list(factor(d$s)))
  na_level <- replace(d, "s", list(addNA(factor(d$s))))
  line <- "An explicit NA level counts as a missing value: 's' (25 rows)."
  ref <- maihda_describe(do21_formula, data = plain, context = "s")
  expect_identical(ref$context$level, paste0("s", c(1, 10, 2:9)))
  expect_equal(ref$missingness$n_missing[ref$missingness$variable == "s"], 25)
  expect_equal(ref$overview$n_analytic, 160)
  desc <- maihda_describe(do21_formula, data = na_level, context = "s")
  expect_identical(do21_without_na_line(desc), do21_without_na_line(ref))
  expect_identical(do21_na_line(desc), line)
  expect_identical(do21_na_line(ref), character(0))
  # The description of the fit, as that of the fit of the data with a missing value.
  fit_ref <- maihda_describe(do21_fit(do21_formula, plain, context = "s", nAGQ = 0))
  fit_desc <- maihda_describe(do21_fit(do21_formula, na_level, context = "s", nAGQ = 0))
  expect_identical(do21_without_na_line(fit_desc), do21_without_na_line(fit_ref))
  expect_identical(do21_na_line(fit_desc), line)
  expect_output(print(fit_desc), "s: 10 units")
})

test_that("an explicit NA level of a stratum dimension is a missing value", {
  d <- do21_data()
  d$y <- d$event
  d$g[1:20] <- NA
  addna <- replace(d, "g", list(addNA(factor(d$g))))
  expect_same <- function(describe) {
    desc <- describe(addna)
    expect_identical(do21_without_na_line(desc), do21_without_na_line(describe(d)))
    expect_identical(do21_na_line(desc),
                     "An explicit NA level counts as a missing value: 'g' (20 rows).")
    expect_equal(desc$overview$n_rows_missing_dimensions, 20)
    expect_equal(desc$overview$n_strata_expected, 4)
    expect_equal(desc$missingness$n_missing[desc$missingness$variable == "g"], 20)
    expect_match(desc$warnings$message[desc$warnings$check == "missing_dimensions"],
                 "(per dimension: g 20)", fixed = TRUE)
  }
  expect_same(function(data) maihda_describe(do21_formula, data = data))
  expect_same(function(data) maihda_describe(do21_formula, data = data,
                                             sampling_weights = "sw"))
  expect_same(function(data) maihda_describe(do21_fit(do21_formula, data, nAGQ = 0)))
})

test_that("an explicit NA level of an ordinal outcome is a missing outcome", {
  d <- do21_data()
  lost <- seq(4, nrow(d), by = 4)
  labels <- replace(c("l1", "l2", "l3")[d$score], lost, NA)
  score <- replace(d$score, lost, NA)
  # Ordered or not, the rows in the level have no outcome and leave the analytic sample.
  for (ordered in c(TRUE, FALSE)) {
    d$y <- addNA(factor(labels, ordered = ordered))
    descs <- list(formula = maihda_describe(do21_formula, data = d, family = "ordinal"))
    expect_equal(descs$formula$overview$n_missing_outcome, length(lost))
    if (requireNamespace("ordinal", quietly = TRUE)) {
      fit <- do21_fit(do21_formula, d, family = "ordinal")
      expect_equal(nrow(fit$data), nrow(d) - length(lost))
      descs$fit <- maihda_describe(fit)
    }
    for (desc in descs) {
      expect_identical(desc$outcome_levels$level, c("l1", "l2", "l3"))
      expect_equal(desc$outcome_levels$n, as.vector(table(score)))
      expect_equal(desc$outcome_overall$outcome_mean_score, mean(score, na.rm = TRUE))
      expect_equal(desc$overview$n_analytic, nrow(d) - length(lost))
      expect_equal(sum(desc$strata$n_analytic), nrow(d) - length(lost))
      expect_equal(sum(desc$dimensions$n_analytic[desc$dimensions$dimension == "g"]),
                   nrow(d) - length(lost))
      expect_identical(do21_note(desc), character(0))
      expect_identical(do21_na_line(desc), sprintf(
        "An explicit NA level counts as a missing value: 'y' (%d rows).", length(lost)))
    }
  }
})

test_that("maihda_describe_code_outcome() takes the levels from the fitted rows", {
  code <- maihda_describe_code_outcome
  y <- c(1, 2, 3, NA, 2)
  coded <- code(y, y[1:2], "binomial")
  expect_identical(coded$values, c(0L, 1L, NA, NA, 1L))
  expect_identical(coded$levels, c("1", "2"))
  expect_identical(coded$other, c(FALSE, FALSE, TRUE, FALSE, FALSE))
  # A single fitted value is no two levels, so the outcome stands as it is; every row gives
  # the levels only when no fitted value can be read.
  expect_identical(code(c(5, 7, 5), 5, "binomial")$values, c(5, 7, 5))
  expect_identical(code(c(5, 7, 5), c(NA, NA), "binomial")$values, c(0L, 1L, 0L))
  expect_identical(code(c(5, 7, 5), NULL, "binomial")$values, c(0L, 1L, 0L))
  # brms codes a bernoulli() outcome of any two values 0/1 in order, and a single value 1
  # unless it is 0.
  coded <- code(c(-0.5, 0.5, 2, NA), c(0.5, -0.5), "binomial", bernoulli = TRUE)
  expect_identical(coded$values, c(0L, 1L, NA, NA))
  expect_identical(coded$levels, c("-0.5", "0.5"))
  expect_identical(code(c(2, 0, 3), 2, "binomial", bernoulli = TRUE),
                   list(values = c(1L, 0L, NA), levels = c("0", "2"),
                        other = c(FALSE, FALSE, TRUE)))
  expect_identical(code(c(0, 1), 0, "binomial", bernoulli = TRUE)$values, c(0L, 1L))
  expect_null(code(c(0, 0.5, 1), c(0, 0.5, 1), "binomial", bernoulli = TRUE)$levels)
  expect_null(code(c(0.25, 0.75), c(0.25, 0.75), "binomial")$levels)
  # An explicit NA level is a category of an ordered factor; a missing value is not.
  f <- addNA(factor(c("a", NA, "b", "a"), ordered = TRUE))
  is.na(f) <- 4
  coded <- code(f, f, "ordinal")
  expect_identical(coded$values, c(1L, 3L, 2L, NA))
  expect_identical(coded$levels, c("a", "b", NA))
  expect_false(any(coded$other))
  # An unordered factor loses it, as the fit makes the factor ordered.
  u <- addNA(factor(c("a", NA, "b", "a")))
  coded <- code(u, u, "ordinal")
  expect_identical(coded$values, c(1L, NA, 2L, 1L))
  expect_identical(coded$levels, c("a", "b"))
  expect_false(any(coded$other))
  o <- factor(c("a", "b", "c"), ordered = TRUE)
  expect_identical(code(o, o[1:2], "ordinal")$values, c(1L, 2L, NA))
  # A single fitted category is a category too.
  expect_identical(code(o, o[1], "ordinal")$values, c(1L, NA, NA))
  # What the model takes as it stands: proportions, scores, and any other family.
  for (kind in c("binomial", "ordinal", "count", "continuous")) {
    v <- c(0.25, 0.5, NA, 0.25)
    expect_identical(code(v, v, kind),
                     list(values = v, levels = NULL, other = rep(FALSE, 4)))
  }
  expect_identical(code(c(0, 1, 2), c(0, 1), "count")$values, c(0, 1, 2))
})
