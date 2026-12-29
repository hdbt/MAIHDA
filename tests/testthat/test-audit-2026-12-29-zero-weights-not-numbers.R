# 2026-12-29: lme4 reads TRUE / FALSE, a time span (difftime) and text as numbers when they are
# given as weights. fit_maihda(), maihda() and compare_maihda_groups() leave a row of weight 0
# out, because lmer keeps it and then returns its starting values as the fit (logLik -Inf), but
# they did so only for weights stored as numbers. In the data below, two such rows of 144 gave a
# PCV of 0.05 in place of 0.74 with weights = persons > 0, and one of -0.02 in place of 0.84 with
# the persons as text or as a time span, without a warning. The rows also counted in the choice
# of the family and in the auto-bin cut-points.
#
# The user's decision: such weights are read as numbers first, as lme4 does, and follow the rules
# for numbers from there. A factor, a list and text that is no number are an error, the text only
# where its row is in the model, and in a comparison only for the group of that row.
#
# The data hold no random numbers and lme4 draws none, so this file leaves the stream the later
# test files read as it found it (see setup-seed.R).

# 144 rows in 12 strata, each the mean of 5 to 35 persons, and two rows without any person, whose
# outcomes mean nothing.
empty <- c(40L, 77L)
counted_rows <- function() {
  i <- seq_len(144)
  d <- expand.grid(row = 1:12, sex = c("f", "m"), edu = c("low", "mid", "high"),
                   place = c("town", "land"))
  d$persons <- c(12, 33, 8, 27, 19, 5, 30, 16, 24, 10, 35, 21)[(i * 7) %% 12 + 1]
  effect <- 0.5 * (d$sex == "m") + 0.4 * (d$edu == "high") +
    c(-0.2, 0.25, 0.1, -0.15, 0.2, -0.1, 0.15, -0.25, 0.05, 0.1, -0.2, 0.05)[(i - 1) %/% 12 + 1]
  d$y <- 2 + effect + 3 * stats::qnorm(((i * 29) %% 144 + 0.5) / 144) / sqrt(d$persons)
  d$event <- as.numeric((i * 29) %% 144 < 144 * stats::plogis(2 * effect - 1))
  d$age <- 20 + (i * 53) %% 60
  d$region <- rep(c("north", "south"), 72)
  d$persons[empty] <- 0
  d$y[empty] <- c(14, -9)
  d
}

# The persons of a row as lme4 weights that are not stored as numbers.
stored_as <- list(text = as.character,
                  span = function(persons) as.difftime(persons, units = "mins"))

# The value of a call and what it warned about.
heard <- function(expr) {
  warned <- character()
  value <- withCallingHandlers(
    expr, message = function(m) invokeRestart("muffleMessage"),
    warning = function(w) {
      warned <<- c(warned, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  list(value = value, dropped = grep("dropped [0-9]+ row", warned, value = TRUE))
}

# The estimates of a fit_maihda() model.
estimates <- function(model) {
  fit <- model$model
  c(rows = nrow(model$data), between = lme4::VarCorr(fit)[[1L]][1L], sigma = stats::sigma(fit),
    vpc = summary(model)$vpc$estimate, logLik = as.numeric(stats::logLik(fit)),
    lme4::fixef(fit))
}

test_that("a row of weight 0 leaves the fit whatever the weights are stored as", {
  d <- counted_rows()
  model <- y ~ age + (1 | sex:edu:place)
  by_hand <- estimates(heard(fit_maihda(model, d[-empty, ], weights = persons))$value)
  expect_identical(by_hand[["rows"]], 142)
  for (type in names(stored_as)) {
    d$w <- stored_as[[type]](d$persons)
    fit <- heard(fit_maihda(model, d, weights = w))
    expect_equal(estimates(fit$value), by_hand, tolerance = 1e-8, info = type)
    expect_match(fit$dropped, "^fit_maihda\\(\\): dropped 2 row\\(s\\)", info = type)
  }

  # TRUE and FALSE choose the rows: the fit is the unweighted one of the rows that are TRUE.
  unweighted <- estimates(heard(fit_maihda(model, d[-empty, ]))$value)
  fit <- heard(fit_maihda(model, d, weights = persons > 0))
  expect_equal(estimates(fit$value), unweighted, tolerance = 1e-8)
  expect_length(fit$dropped, 1L)
})

test_that("such a row is not in the PCV, the groups or the description", {
  skip_on_cran()
  d <- counted_rows()
  model <- y ~ 1 + (1 | sex:edu:place)
  kept <- d[-empty, ]
  numbers <- c("vpc", "var_between", "n")

  analysis <- heard(maihda(model, kept, weights = persons))$value
  groups <- heard(compare_maihda_groups(model, kept, group = "region", weights = persons))$value
  expect_gt(analysis$pcv$pcv, 0.5)
  for (type in names(stored_as)) {
    d$w <- stored_as[[type]](d$persons)
    both <- heard(maihda(model, d, weights = w))
    expect_equal(both$value$pcv$pcv, analysis$pcv$pcv, tolerance = 1e-8, info = type)
    expect_equal(both$value$summary$vpc$estimate, analysis$summary$vpc$estimate,
                 tolerance = 1e-8, info = type)
    # Said once, not again by each of the two models.
    expect_match(both$dropped, "^maihda\\(\\): dropped 2 row\\(s\\)", info = type)
  }
  # The persons as a time span, the last of these.
  split <- heard(compare_maihda_groups(model, d, group = "region", weights = w))
  expect_equal(as.data.frame(split$value)[numbers], as.data.frame(groups)[numbers],
               tolerance = 1e-8)
  expect_match(split$dropped, "^compare_maihda_groups\\(\\): dropped 2 row\\(s\\)")

  filtered <- heard(maihda(model, d, weights = persons > 0))$value
  expect_equal(filtered$pcv$pcv, heard(maihda(model, kept))$value$pcv$pcv, tolerance = 1e-8)
})

test_that("such a row counts neither for the family nor for the cut-points", {
  d <- counted_rows()
  d$event[empty] <- 5
  d$age[empty] <- c(900, 950)
  d$keep <- d$persons > 0
  fit <- heard(fit_maihda(event ~ 1 + (1 | sex:age), d, weights = keep, nAGQ = 0))$value
  by_hand <- heard(fit_maihda(event ~ 1 + (1 | sex:age), d[-empty, ], nAGQ = 0))$value
  expect_identical(fit$family$family, "binomial")
  # With the two rows, whose ages are far out, the first cut-point would be 40.67 and not 40.
  expect_identical(fit$strata_autobin_info, by_hand$strata_autobin_info)
  expect_identical(fit$strata_info$n, by_hand$strata_info$n)
})

test_that("maihda_describe() describes the sample of such a fit", {
  d <- counted_rows()
  d$share <- d$event
  # A proportion with its trials as weights: the outcome is events out of trials.
  describe <- function(weights) {
    d$w <- weights
    described <- heard(maihda_describe(share ~ 1 + (1 | sex:edu), d, family = "binomial",
                                       weights = w))
    expect_match(described$dropped, "^maihda_describe\\(\\): dropped 2 row\\(s\\)")
    described$value
  }
  numbers <- describe(d$persons)
  expect_identical(numbers$overview$n_analytic, 142L)
  for (stored in stored_as) {
    expect_identical(describe(stored(d$persons)), numbers)
  }
  expect_identical(describe(d$persons > 0)$overview$n_analytic, 142L)
})

test_that("a binomial model takes weights stored as text or as a time span", {
  d <- counted_rows()[-empty, ]
  model <- event ~ 1 + (1 | sex:edu:place)
  numbers <- heard(fit_maihda(model, d, family = "binomial", weights = persons, nAGQ = 0))$value
  for (stored in stored_as) {
    d$w <- stored(d$persons)
    fit <- heard(fit_maihda(model, d, family = "binomial", weights = w, nAGQ = 0))
    expect_identical(estimates(fit$value), estimates(numbers))
    expect_length(fit$dropped, 0L)
  }
})

test_that("weights that hold no numbers are an error", {
  d <- counted_rows()
  model <- y ~ 1 + (1 | sex:edu)
  # Every function says so itself, and a comparison is not a table of groups that failed.
  calls <- list(
    "fit_maihda()" = function(w) fit_maihda(model, d, weights = w),
    "maihda()" = function(w) maihda(model, d, weights = w),
    "compare_maihda_groups()" = function(w)
      compare_maihda_groups(model, d, group = "region", weights = w),
    "maihda_describe()" = function(w) maihda_describe(model, d, weights = w))
  codes <- factor(d$persons)
  for (fn in names(calls)) {
    said <- tryCatch(heard(calls[[fn]](codes)), error = conditionMessage)
    expect_identical(said, paste0(fn, ": 'weights' must be numbers, not an object of class ",
                                  "\"factor\". Convert the factor with ",
                                  "as.numeric(as.character(.))."))
  }
  expect_error(heard(fit_maihda(model, d, weights = as.list(persons))), "class \"list\"")
  expect_error(heard(fit_maihda(model, d, weights = as.complex(persons))), "class \"complex\"")
  # Read as missing weights, they would take their rows out of the fit without a word.
  words <- replace(as.character(d$persons), 3:7, c("1,234", "many", "?", "many", "ten"))
  expect_error(heard(fit_maihda(model, d, weights = words)), fixed = TRUE,
               "'weights' is text that is not a number: \"1,234\", \"many\", \"?\", ....")
  expect_error(heard(fit_maihda(model, d, weights = "persons")), fixed = TRUE,
               "'weights' is text that is not a number: \"persons\". Name a column without quotes.")
})

test_that("a word in a row that is not in the model stops nothing", {
  skip_on_cran()
  # Row 3 has no outcome, row 4 is not in the subset, and rows 5 and 6 have no offset and no
  # site. Rows 7 and 8 have no person and no wave, which the growth model needs.
  d <- counted_rows()
  d$who <- (seq_len(144) - 1) %/% 3
  d$wave <- (seq_len(144) - 1) %% 3
  d <- d[-empty, ]
  d$y[3] <- NA
  d$keep <- seq_len(142) != 4
  d$log_time <- replace(rep(0, 142), 5, NA)
  d$site <- replace(rep(letters[1:6], length.out = 142), 6, NA)
  d$who[7] <- NA
  d$wave[8] <- NA
  model <- y ~ 1 + (1 | sex:edu:place)
  # Each call with the rows it leaves out, and the number of rows of its result.
  calls <- list(
    list("fit_maihda()", 3:6, function(w) nrow(
      fit_maihda(model, d, context = "site", weights = w, subset = keep, offset = log_time)$data)),
    list("maihda()", 3:6, function(w) nrow(
      maihda(model, d, context = "site", weights = w, subset = keep,
             offset = log_time)$model$data)),
    list("fit_maihda()", c(3, 7, 8), function(w) nrow(
      fit_maihda(model, d, id = "who", time = "wave", weights = w)$data)),
    list("maihda()", c(3, 7, 8), function(w) nrow(
      maihda(model, d, id = "who", time = "wave", weights = w)$model$data)),
    list("maihda_describe()", c(3, 6), function(w)
      maihda_describe(model, d, context = "site", weights = w)$overview$n_analytic))
  for (case in calls) {
    fn <- case[[1L]]
    left_out <- case[[2L]]
    rows_used <- case[[3L]]
    words <- replace(as.character(d$persons), left_out, "refused")
    result <- heard(rows_used(words))
    expect_equal(result$value, 142 - length(left_out), info = fn)
    expect_length(result$dropped, 0L)
    # In a row of the model it is an error, which names that word only.
    words[10] <- "many"
    said <- tryCatch(heard(rows_used(words)), error = conditionMessage)
    expect_identical(said, paste0(fn, ": 'weights' is text that is not a number: \"many\". ",
                                  "Convert the column to numbers first."))
  }
})

test_that("a word is found in every row that lme4 fits beside a covariance structure", {
  # lme4 reads us(1 | g), cs() and diag() as (1 | g) for its model frame, base R has no frame for
  # them. Row 5 has no z: a model of z leaves it out, one of is.na(z) does not.
  d <- counted_rows()[-empty, ]
  d$stratum <- interaction(d$sex, d$edu, d$place)
  d$site <- rep(letters[1:6], length.out = 142)
  d$z <- replace(d$age, 5, NA)
  d$w <- replace(as.character(d$persons), 5, "many")
  found <- "'weights' is text that is not a number: \"many\"."
  for (model in list(y ~ 1 + diag(1 | stratum), y ~ is.na(z) + cs(1 | stratum))) {
    expect_error(heard(fit_maihda(model, d, weights = w)), found, fixed = TRUE)
  }
  model <- y ~ is.na(z) + (1 | stratum) + us(1 | site)
  expect_error(heard(fit_maihda(model, d, weights = w)), found, fixed = TRUE)
  expect_error(heard(maihda(model, d, weights = w)), found, fixed = TRUE)
  expect_error(heard(maihda_describe(model, d, weights = w)), found, fixed = TRUE)
  groups <- heard(compare_maihda_groups(model, d, group = "region", weights = w))$value
  expect_match(groups$status[groups$group == "north"], found, fixed = TRUE)

  # The rows of a model are those of lme4's own frame, which it builds on all rows before the
  # subset chooses: `outside` is no column and has a value for each of them.
  outside <- replace(d$age, 9, NA)
  keep <- seq_len(142) > 3
  no_time <- replace(rep(0, 142), 12, NA)
  for (model in list(y ~ z + outside + diag(1 | stratum), y ~ z + us(1 | stratum:site),
                     log(z) ~ outside + cs(1 + age | site) + (1 | stratum),
                     y ~ z + ar1(0 + site | stratum))) {
    rows <- maihda_lme4_rows(model, d, subset = keep, offset = no_time)
    expect_identical(which(!rows), c(1:3, 5L, if ("outside" %in% all.vars(model)) 9L, 12L))
    if (utils::packageVersion("lme4") >= "2.0.0") {
      frame <- lme4::lFormula(model, d, subset = keep, offset = no_time)$fr
      expect_identical(rownames(frame), rownames(d)[rows])
    }
  }
  # Without a frame every row counts that the call selects, row 5 too.
  expect_identical(maihda_lme4_rows(y ~ z + no_such_column + (1 | stratum), d, subset = keep),
                   keep)
})

test_that("in a comparison a word fails the model of its own group and no other", {
  skip_on_cran()
  # Row 5 of the north is not in the subset, and rows 7 and 9 have no offset and no site. With
  # the two regions, three that get no model: too few rows, one stratum, one outcome.
  d <- counted_rows()[-empty, ]
  d$keep <- seq_len(142) != 5
  d$log_time <- replace(rep(0, 142), 7, NA)
  d$site <- replace(rep(letters[1:6], length.out = 142), 9, NA)
  d <- rbind(d, transform(d[1:10, ], region = "tiny"),
             transform(d[rep(1:11, 7), ], region = "single", sex = "f", edu = "low",
                       place = "town"),
             transform(d[1:72, ], region = "flat", y = 3))
  # A row of each region has no outcome. That leaves the north 67 rows, just enough for a model.
  d$y[1:2] <- NA
  compare <- function(weights) {
    d$w <- weights
    groups <- as.data.frame(heard(compare_maihda_groups(
      y ~ 1 + (1 | sex:edu:place), d, group = "region", context = "site", weights = w,
      subset = keep, offset = log_time, min_group_n = 67))$value)
    # The columns, without what the table keeps of each model.
    groups[names(groups)]
  }
  numbers <- compare(d$persons)
  expect_identical(numbers$group[numbers$status == "ok"], c("north", "south"))
  words <- replace(as.character(d$persons),
                   c(1:2, 5, 7, 9, match(c("tiny", "single", "flat"), d$region)), "refused")
  expect_identical(compare(words), numbers)

  # Row 3 is one of the model of the north.
  words[3] <- "many"
  one_word <- compare(words)
  north <- numbers$group == "north"
  expect_identical(one_word[!north, ], numbers[!north, ])
  expect_identical(one_word$n, numbers$n)
  expect_identical(one_word$status[north],
                   paste("fit failed: fit_maihda(): 'weights' is text that is not a number:",
                         "\"many\". Convert the column to numbers first."))
})

test_that("the weights are read as as.numeric() reads them, and numbers are left alone", {
  read <- function(weights, engine = "lme4") {
    heard(maihda_normalize_precision_weights(weights, length(weights), engine, "f()"))
  }
  # Blank text, "NA" and "NaN" are missing weights: their rows leave the fit without a warning,
  # as those of a missing number do.
  silent <- read(c(" 12 ", "1e3", "", "  ", "NA", " NA ", NA, "NaN"))
  expect_equal(silent$value, c(12, 1000, NA, NA, NA, NA, NA, NaN))
  expect_length(silent$dropped, 0L)
  expect_identical(read(c(TRUE, NA, TRUE)), list(value = c(1, NA, 1), dropped = character()))
  # A negative and an infinite weight leave the fit as a 0 does.
  bad <- read(c("7", "0", "-3", "Inf", "-Inf"))
  expect_identical(bad$value, c(7, NA, NA, NA, NA))
  expect_match(bad$dropped, "^f\\(\\): dropped 4 row\\(s\\)")
  expect_identical(read(as.difftime(c(5, 0, NA), units = "hours"))$value, c(5, NA, NA))

  # Numbers keep their type, their names and their class.
  for (weights in list(1:3, c(a = 1.5, b = 2), structure(c(2, 4), class = "of_its_own"))) {
    expect_identical(read(weights)$value, weights)
  }
  # The engines that take no such weights refuse them in their own words.
  for (engine in c("wemix", "brms")) {
    expect_identical(read(c("many", "0"), engine),
                     list(value = c("many", "0"), dropped = character()))
  }
})
