# maihda_describe()$dimensions: per-level analytic counts, outcome missingness and
# family-aware outcome summaries.
#
# For each level L of a dimension: n counts every row with L; n_analytic the rows with
# L in the analytic sample (the rows a model fits); n_missing_outcome the rows with L
# whose outcome is missing, and pct_missing_outcome = 100 n_missing_outcome / n. The
# outcome summaries pool the analytic rows with L over the other dimensions, row by
# row: a level's mean is the mean of its rows, not the mean of its stratum means.
# $strata and $outcome_overall summarise every row with an observed outcome. For a
# fitted model the analytic rows are the stored analytic frame's rows, matched to the
# stored data by row name and used only when the matched rows hold the frame's strata,
# model variables and weights; otherwise n_analytic and the summaries are NA.

# Evaluate `expr` under a fixed seed and put the caller's RNG state back, so this file
# leaves the random stream the later test files read as it found it (see setup-seed.R).
dd_with_seed <- function(seed, expr) {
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

# Evaluate `expr` and expect it to raise no warning.
dd_no_warning <- function(expr) {
  warns <- character(0)
  out <- withCallingHandlers(expr, warning = function(w) {
    warns <<- c(warns, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  expect_identical(warns, character(0))
  out
}

dd_quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# The issue's case: level L1 holds five rows with outcomes 2, 4, 6, NA, 10, and the row
# with 10 misses the covariate.
dd_case <- function() {
  data.frame(y = c(2, 4, 6, NA, 10, 3, 5, 7, 9),
             x = c(1, 2, 3, 4, NA, 1, 2, 3, 4),
             a = c(rep("L1", 5), rep("L2", 4)),
             b = c("B1", "B2", "B1", "B2", "B1", "B1", "B2", "B1", "B2"),
             stringsAsFactors = FALSE)
}

# 360 rows, three dimensions, every outcome family, a covariate missing in five rows,
# three missing outcomes, two rows outside every stratum (one of them without an
# outcome), two invalid design weights and two missing contexts.
dd_data <- function() {
  dd_with_seed(20261276, {
    n <- 360
    d <- data.frame(gender = sample(c("f", "m"), n, replace = TRUE),
                    race = sample(c("a", "b", "c"), n, replace = TRUE,
                                  prob = c(0.5, 0.3, 0.2)),
                    edu = sample(c("lo", "mid", "hi"), n, replace = TRUE),
                    x = stats::rnorm(n), age = stats::runif(n, 18, 80),
                    stringsAsFactors = FALSE)
    cell <- interaction(d$gender, d$race, d$edu, drop = TRUE)
    u <- stats::rnorm(nlevels(cell), 0, 0.8)[cell]
    d$y <- 2 + 0.5 * d$x + u + stats::rnorm(n)
    d$bin <- stats::rbinom(n, 1, stats::plogis(-0.3 + 0.6 * d$x + u))
    d$ord <- cut(d$y, stats::quantile(d$y, c(0, 0.3, 0.7, 1)), include.lowest = TRUE,
                 labels = c("low", "mid", "high"), ordered_result = TRUE)
    d$cnt <- stats::rpois(n, exp(0.3 + 0.2 * d$x))
    d$sw <- stats::runif(n, 0.5, 2)
    d$ctx <- sample(paste0("k", 1:6), n, replace = TRUE)
    d$x[c(4, 19, 77, 150, 233)] <- NA
    d$y[c(8, 12, 61)] <- NA
    d$race[c(12, 99)] <- NA
    d$sw[c(30, 31)] <- c(0, NA)
    d$ctx[c(40, 41)] <- NA
    d
  })
}

# The level's rows of the analytic sample by base R: complete on `vars` (the model's
# variables and the dimensions), with a valid design weight when `w` is given.
dd_analytic_rows <- function(d, dim, level, vars, w = NULL) {
  ok <- stats::complete.cases(d[, vars, drop = FALSE])
  if (!is.null(w)) ok <- ok & !is.na(w) & w > 0
  which(ok & !is.na(d[[dim]]) & d[[dim]] == level)
}

dd_row <- function(desc, dim, level) {
  dm <- desc$dimensions
  dm[dm$dimension == dim & dm$level == level, , drop = FALSE]
}

dd_continuous <- function(y) {
  c(outcome_mean = mean(y), outcome_sd = stats::sd(y), outcome_median = stats::median(y),
    outcome_min = min(y), outcome_max = max(y))
}

test_that("the issue's case: per-level summaries over the analytic rows, missingness out of n", {
  desc <- dd_no_warning(maihda_describe(y ~ x + (1 | a:b), data = dd_case()))
  dm <- desc$dimensions
  expect_identical(names(dm), c("dimension", "level", "n", "pct", "n_analytic",
                                "n_missing_outcome", "pct_missing_outcome",
                                "outcome_mean", "outcome_sd", "outcome_median",
                                "outcome_min", "outcome_max"))
  expect_identical(dm$dimension, c("a", "a", "b", "b"))
  expect_identical(dm$level, c("L1", "L2", "B1", "B2"))
  expect_identical(dm$n, c(5L, 4L, 5L, 4L))
  expect_identical(dm$n_analytic, c(3L, 4L, 4L, 3L))
  expect_identical(dm$n_missing_outcome, c(1L, 0L, 0L, 1L))
  expect_equal(dm$pct_missing_outcome, c(20, 0, 0, 25), tolerance = 1e-12)
  # Outcomes of the analytic rows: L1 2, 4, 6; L2 3, 5, 7, 9; B1 2, 6, 3, 7; B2 4, 5, 9.
  expect_equal(dm$outcome_mean, c(4, 6, 4.5, 6), tolerance = 1e-12)
  expect_equal(dm$outcome_sd, c(2, sqrt(20 / 3), sqrt(17 / 3), sqrt(7)), tolerance = 1e-12)
  expect_equal(dm$outcome_median, c(4, 6, 4.5, 5), tolerance = 1e-12)
  expect_equal(dm$outcome_min, c(2, 3, 2, 4), tolerance = 1e-12)
  expect_equal(dm$outcome_max, c(6, 9, 7, 9), tolerance = 1e-12)

  # $strata and $outcome_overall keep every row with an observed outcome: the L1 x B1
  # stratum holds outcomes 2, 6 and 10 (the 10 lacks the covariate).
  st <- desc$strata[!is.na(desc$strata$stratum) & desc$strata$a == "L1" &
                      desc$strata$b == "B1", ]
  expect_identical(st$n_analytic, 2L)
  expect_equal(st$outcome_mean, 6, tolerance = 1e-12)
  expect_equal(desc$outcome_overall$outcome_mean, 46 / 8, tolerance = 1e-12)
})

test_that("print() shows the dimension counts only", {
  desc <- dd_no_warning(maihda_describe(y ~ x + (1 | a:b), data = dd_case()))
  out <- utils::capture.output(print(desc))
  expect_true("  a: L1 5 (55.6%), L2 4 (44.4%)" %in% out)
  expect_true("  b: B1 5 (55.6%), B2 4 (44.4%)" %in% out)
  expect_false(any(grepl("outcome_mean|n_missing_outcome", out)))
})

test_that("levels pool their rows, not their stratum means, over the analytic sample", {
  d <- dd_data()
  desc <- dd_no_warning(maihda_describe(y ~ x + (1 | gender:race:edu), data = d))
  vars <- c("y", "x", "gender", "race", "edu")
  for (dim in c("gender", "race", "edu")) {
    for (lv in sort(unique(d[[dim]][!is.na(d[[dim]])]))) {
      r <- dd_analytic_rows(d, dim, lv, vars)
      got <- dd_row(desc, dim, lv)
      expect_identical(got$n, sum(!is.na(d[[dim]]) & d[[dim]] == lv))
      expect_identical(got$n_analytic, length(r))
      expect_equal(unlist(got[names(dd_continuous(1:2))]), dd_continuous(d$y[r]),
                   tolerance = 1e-12)
    }
  }
  # Level P holds strata P x u (outcomes 1, 2, 3) and P x v (10): the mean of its rows is
  # 4, the mean of its stratum means 6.
  h <- data.frame(y = c(1, 2, 3, 10, 5, 6), x = c(0, 1, 0, 1, 0, 1),
                  g = c("P", "P", "P", "P", "Q", "Q"), k = c("u", "u", "u", "v", "u", "v"),
                  stringsAsFactors = FALSE)
  desc_h <- dd_no_warning(maihda_describe(y ~ x + (1 | g:k), data = h))
  expect_equal(dd_row(desc_h, "g", "P")$outcome_mean, 4, tolerance = 1e-12)
  expect_equal(dd_row(desc_h, "k", "u")$outcome_mean, 11 / 4, tolerance = 1e-12)
})

test_that("rows outside every stratum or without a context count in n and missingness only", {
  d <- dd_data()
  desc <- dd_no_warning(maihda_describe(y ~ x + (1 | gender:race), data = d,
                                        context = "ctx"))
  vars <- c("y", "x", "gender", "race", "ctx")
  for (lv in c("f", "m")) {
    lev <- d$gender == lv
    got <- dd_row(desc, "gender", lv)
    expect_identical(got$n, sum(lev))
    expect_identical(got$n_missing_outcome, sum(lev & is.na(d$y)))
    expect_equal(got$pct_missing_outcome, 100 * sum(lev & is.na(d$y)) / sum(lev),
                 tolerance = 1e-12)
    r <- dd_analytic_rows(d, "gender", lv, vars)
    expect_identical(got$n_analytic, length(r))
    expect_equal(got$outcome_mean, mean(d$y[r]), tolerance = 1e-12)
  }
  # Rows 12 and 99 (race missing) and 40, 41 (context missing) are in n, not analytic;
  # row 12 has no outcome and counts as missing in its gender.
  expect_true(is.na(d$y[12]) && is.na(d$race[12]))
  n_analytic <- length(which(stats::complete.cases(d[, vars])))
  expect_identical(sum(desc$dimensions$n_analytic[desc$dimensions$dimension == "gender"]),
                   n_analytic)
  expect_equal(desc$overview$n_analytic, n_analytic)
})

test_that("a fitted model and a maihda() analysis give the formula call's dimension table", {
  d <- dd_data()
  f <- y ~ x + (1 | gender:race:edu)
  fit <- dd_quiet(fit_maihda(f, data = d))
  expect_lt(nrow(fit$data), nrow(fit$original_data))
  from_formula <- dd_no_warning(maihda_describe(f, data = d))$dimensions
  from_fit <- dd_no_warning(maihda_describe(fit))$dimensions
  expect_identical(from_fit$n_analytic, from_formula$n_analytic)
  expect_equal(from_fit, from_formula, tolerance = 1e-12)

  an <- dd_quiet(maihda(f, data = d))
  from_analysis <- dd_no_warning(maihda_describe(an))$dimensions
  expect_equal(from_analysis, from_formula, tolerance = 1e-12)

  # A fit that dropped no row: every row of a level is analytic.
  d2 <- d[stats::complete.cases(d[, c("y", "x", "gender", "race", "edu")]), ]
  fit2 <- dd_quiet(fit_maihda(f, data = d2))
  expect_identical(nrow(fit2$data), nrow(fit2$original_data))
  dm2 <- dd_no_warning(maihda_describe(fit2))$dimensions
  expect_identical(dm2$n_analytic, dm2$n)
  expect_equal(dm2$outcome_mean[dm2$level == "f"], mean(d2$y[d2$gender == "f"]),
               tolerance = 1e-12)
})

test_that("tibble data: the formula call and a fitted model find the analytic rows", {
  hd <- maihda_health_data
  expect_s3_class(hd, "tbl_df")
  f <- BMI ~ Age + Poverty + (1 | Gender:Race)
  from_formula <- dd_no_warning(maihda_describe(f, data = hd))
  fit <- dd_quiet(fit_maihda(f, data = hd))
  expect_lt(nrow(fit$data), nrow(fit$original_data))
  from_fit <- dd_no_warning(maihda_describe(fit))
  ok <- stats::complete.cases(as.data.frame(hd)[, c("BMI", "Age", "Poverty", "Gender",
                                                    "Race")])
  for (lv in unique(as.character(hd$Race))) {
    r <- which(ok & as.character(hd$Race) == lv)
    for (desc in list(from_formula, from_fit)) {
      got <- dd_row(desc, "Race", lv)
      expect_identical(got$n_analytic, length(r))
      expect_equal(got$outcome_mean, mean(hd$BMI[r]), tolerance = 1e-12)
    }
  }
})

test_that("an auto-binned dimension is summarised by its bins", {
  d <- dd_data()
  f <- y ~ x + (1 | gender:age)
  fit <- dd_quiet(fit_maihda(f, data = d))
  info <- fit$strata_autobin_info$age
  bin <- as.character(cut(d$age, breaks = info$breaks, include.lowest = TRUE,
                          labels = info$labels))
  desc <- dd_no_warning(maihda_describe(fit))
  lv <- desc$dimensions$level[desc$dimensions$dimension == "age"]
  expect_length(lv, 3)
  expect_setequal(lv, unique(bin))
  ok <- stats::complete.cases(d[, c("y", "x")])
  for (L in lv) {
    got <- dd_row(desc, "age", L)
    r <- which(ok & bin == L)
    expect_identical(got$n, sum(bin == L))
    expect_identical(got$n_analytic, length(r))
    expect_equal(unlist(got[names(dd_continuous(1:2))]), dd_continuous(d$y[r]),
                 tolerance = 1e-12)
  }
  # The formula call bins the dimension itself: its bins hold every row and every
  # analytic row.
  age <- dd_no_warning(maihda_describe(f, data = d))$dimensions
  age <- age[age$dimension == "age", ]
  expect_setequal(age$level, info$labels)
  expect_identical(sum(age$n), nrow(d))
  expect_identical(sum(age$n_analytic), sum(ok))
})

test_that("one analytic row has no SD; a level without an observed outcome has no summaries", {
  e <- data.frame(y = c(1, 2, 3, 4, NA, NA, 7, 8), x = c(1, 2, 3, 4, 5, 6, 7, NA),
                  a = c("p", "p", "p", "p", "q", "q", "r", "p"),
                  b = c("u", "v", "u", "v", "u", "v", "u", "v"), stringsAsFactors = FALSE)
  dm <- dd_no_warning(maihda_describe(y ~ x + (1 | a:b), data = e))$dimensions
  q <- dm[dm$dimension == "a" & dm$level == "q", ]
  expect_identical(c(q$n, q$n_analytic, q$n_missing_outcome), c(2L, 0L, 2L))
  expect_equal(q$pct_missing_outcome, 100, tolerance = 1e-12)
  expect_true(all(is.na(unlist(q[c("outcome_mean", "outcome_sd", "outcome_median",
                                   "outcome_min", "outcome_max")]))))
  r <- dm[dm$dimension == "a" & dm$level == "r", ]
  expect_identical(r$n_analytic, 1L)
  expect_equal(unlist(r[c("outcome_mean", "outcome_median", "outcome_min", "outcome_max")]),
               c(outcome_mean = 7, outcome_median = 7, outcome_min = 7, outcome_max = 7),
               tolerance = 1e-12)
  expect_true(is.na(r$outcome_sd))
  p <- dm[dm$dimension == "a" & dm$level == "p", ]
  expect_identical(c(p$n, p$n_analytic), c(5L, 4L))
  expect_equal(p$outcome_mean, 2.5, tolerance = 1e-12)
})

test_that("binomial levels count events and trials over the analytic rows", {
  d <- dd_data()
  desc <- dd_no_warning(maihda_describe(bin ~ x + (1 | gender:race:edu), data = d))
  dm <- desc$dimensions
  expect_true(all(c("outcome_events", "outcome_trials", "outcome_proportion") %in% names(dm)))
  expect_false("outcome_mean" %in% names(dm))
  vars <- c("bin", "x", "gender", "race", "edu")
  for (lv in c("a", "b", "c")) {
    r <- dd_analytic_rows(d, "race", lv, vars)
    got <- dd_row(desc, "race", lv)
    expect_equal(c(got$outcome_events, got$outcome_trials), c(sum(d$bin[r]), length(r)),
                 tolerance = 1e-12)
    expect_equal(got$outcome_proportion, mean(d$bin[r]), tolerance = 1e-12)
  }

  # Aggregated outcomes, as cbind() and as proportions with the trials as weights.
  agg <- data.frame(g = c("p", "p", "p", "q", "q", "q"), h = c("u", "v", "u", "v", "u", "v"),
                    s = c(3, 5, 2, 7, 1, 4), n = c(10, 8, 6, 9, 5, 8),
                    x = c(0.1, NA, 0.3, 0.4, 0.5, 0.6))
  agg$prop <- agg$s / agg$n
  want <- data.frame(level = c("p", "q", "u", "v"), events = c(5, 12, 6, 11),
                     trials = c(16, 22, 21, 17))
  by_cbind <- dd_no_warning(maihda_describe(cbind(s, n - s) ~ x + (1 | g:h), data = agg,
                                            family = "binomial"))$dimensions
  by_weights <- dd_no_warning(maihda_describe(prop ~ x + (1 | g:h), data = agg,
                                              family = "binomial", weights = n))$dimensions
  for (dm in list(by_cbind, by_weights)) {
    got <- dm[match(want$level, dm$level), ]
    expect_identical(got$n_analytic, c(2L, 3L, 3L, 2L))
    expect_equal(got$outcome_events, want$events, tolerance = 1e-12)
    expect_equal(got$outcome_trials, want$trials, tolerance = 1e-12)
    expect_equal(got$outcome_proportion, want$events / want$trials, tolerance = 1e-12)
  }
})

test_that("ordinal and count levels take their family's summaries", {
  d <- dd_data()
  desc <- dd_no_warning(maihda_describe(ord ~ x + (1 | gender:race:edu), data = d))
  vars <- c("ord", "x", "gender", "race", "edu")
  for (lv in c("hi", "lo", "mid")) {
    r <- dd_analytic_rows(d, "edu", lv, vars)
    sc <- as.integer(d$ord[r])
    med <- sort(sc)[ceiling(length(sc) / 2)]
    got <- dd_row(desc, "edu", lv)
    expect_equal(got$outcome_mean_score, mean(sc), tolerance = 1e-12)
    expect_equal(got$outcome_median_score, med, tolerance = 1e-12)
    expect_identical(got$outcome_median_category, levels(d$ord)[med])
  }

  desc_c <- dd_no_warning(maihda_describe(cnt ~ x + (1 | gender:race:edu), data = d,
                                          family = "poisson"))
  r <- dd_analytic_rows(d, "gender", "m", c("cnt", "x", "gender", "race", "edu"))
  expect_equal(unlist(dd_row(desc_c, "gender", "m")[names(dd_continuous(1:2))]),
               dd_continuous(d$cnt[r]), tolerance = 1e-12)
})

test_that("design weights: weighted means over the analytic rows, invalid weights left out", {
  d <- dd_data()
  desc <- dd_no_warning(maihda_describe(y ~ x + (1 | gender:race:edu), data = d,
                                        sampling_weights = "sw"))
  dm <- desc$dimensions
  expect_identical(names(dm)[1:9], c("dimension", "level", "n", "pct", "n_weighted",
                                     "pct_weighted", "n_analytic", "n_missing_outcome",
                                     "pct_missing_outcome"))
  expect_identical(names(dm)[ncol(dm)], "outcome_mean_weighted")
  vars <- c("y", "x", "gender", "race", "edu")
  for (lv in c("f", "m")) {
    r <- dd_analytic_rows(d, "gender", lv, vars, w = d$sw)
    got <- dd_row(desc, "gender", lv)
    expect_identical(got$n_analytic, length(r))
    expect_equal(got$outcome_mean, mean(d$y[r]), tolerance = 1e-12)
    expect_equal(got$outcome_mean_weighted, sum(d$sw[r] * d$y[r]) / sum(d$sw[r]),
                 tolerance = 1e-12)
  }
  # Rows 30 and 31 have every model variable; their weights leave them out.
  expect_identical(sum(dm$n_analytic[dm$dimension == "gender"]),
                   length(which(stats::complete.cases(d[, vars]))) - 2L)
})

test_that("(1 | stratum) after make_strata() has the columns; a bare stratum column no table", {
  d <- dd_data()
  st <- make_strata(d, vars = c("gender", "edu"))
  desc <- dd_no_warning(maihda_describe(y ~ x + (1 | stratum), data = st$data))
  r <- dd_analytic_rows(d, "edu", "lo", c("y", "x", "gender", "edu"))
  got <- dd_row(desc, "edu", "lo")
  expect_identical(got$n_analytic, length(r))
  expect_equal(got$outcome_mean, mean(d$y[r]), tolerance = 1e-12)

  d2 <- d
  d2$stratum <- as.integer(interaction(d2$gender, d2$edu, drop = TRUE))
  desc2 <- dd_no_warning(maihda_describe(y ~ x + (1 | stratum), data = d2))
  expect_null(desc2$dimensions)
})

test_that("a fitted model whose rows cannot be matched to its data has no analytic columns", {
  # Four strata in contiguous blocks; the one dropped row (x missing) sits inside the
  # last block, so numbering the analytic frame 1..19 keeps its strata in order and
  # only the outcome and covariate values tell the rows apart.
  b <- data.frame(g = rep(c("p", "q"), each = 10), h = rep(rep(c("u", "v"), each = 5), 2),
                  y = c(1.2, 2.5, 0.7, 1.9, 3.1, 4.2, 3.3, 5.0, 4.4, 3.9,
                        2.2, 1.4, 2.9, 3.6, 2.0, 6.1, 9.5, 5.2, 6.6, 5.8),
                  x = c(0.3, -1.1, 0.8, 0.1, -0.4, 1.3, -0.2, 0.6, -0.9, 0.4,
                        -0.5, 0.9, 0.2, -1.4, 0.7, 1.1, NA, -0.3, 0.5, -0.6),
                  stringsAsFactors = FALSE)
  f <- y ~ x + (1 | g:h)
  fit <- dd_quiet(fit_maihda(f, data = b))
  want <- dd_no_warning(maihda_describe(f, data = b))$dimensions
  expect_equal(dd_no_warning(maihda_describe(fit))$dimensions, want, tolerance = 1e-12)

  analytic_cols <- c("n_analytic", "outcome_mean", "outcome_sd", "outcome_median",
                     "outcome_min", "outcome_max")
  # Row names 1..19, what subsetting a tibble leaves: rows 17 to 19 of the data hold
  # other outcome and covariate values than the frame's last three rows.
  renumbered <- fit
  rownames(renumbered$data) <- NULL
  dm <- dd_no_warning(maihda_describe(renumbered))$dimensions
  expect_true(all(is.na(unlist(dm[analytic_cols]))))
  expect_identical(dm[c("dimension", "level", "n", "pct", "n_missing_outcome",
                        "pct_missing_outcome")],
                   want[c("dimension", "level", "n", "pct", "n_missing_outcome",
                          "pct_missing_outcome")])
  # Row names that name the next row, on a frame that shares no numeric column with
  # the data (its outcome column is log(y)): the strata disagree.
  b_log <- b
  b_log$y[17] <- NA
  fit_log <- dd_quiet(fit_maihda(log(y) ~ (1 | g:h), data = b_log))
  expect_false(any(names(fit_log$data) %in% c("y", "x")))
  want_log <- dd_no_warning(maihda_describe(log(y) ~ (1 | g:h), data = b_log))$dimensions
  expect_equal(dd_no_warning(maihda_describe(fit_log))$dimensions, want_log,
               tolerance = 1e-12)
  shifted <- fit_log
  rownames(shifted$data) <- as.character(as.integer(rownames(fit_log$data)) %% 20L + 1L)
  dm <- dd_no_warning(maihda_describe(shifted))$dimensions
  expect_true(all(is.na(unlist(dm[analytic_cols]))))

  # Binomial: unknown, not 0 events out of 0 trials.
  d <- dd_data()
  fit_b <- dd_quiet(fit_maihda(bin ~ x + (1 | gender:race:edu), data = d))
  rownames(fit_b$data) <- NULL
  dm <- dd_no_warning(maihda_describe(fit_b))$dimensions
  expect_true(all(is.na(dm$outcome_events)))
  expect_true(all(is.na(dm$outcome_trials)))
  expect_true(all(is.na(dm$n_analytic)))
})

# A brms fit with sampling weights stores the rows it kept, its raw variables and the
# design weights rescaled to mean 1 as .maihda_sw; a tibble pruned before that fit is
# renumbered 1..m. Such frames are put by hand on an lme4 fit of all 40 rows. Row 39
# has a zero weight and shares its stratum and outcome with row 40; the character
# column k tells the two rows apart.
dd_weighted_case <- function() {
  dat <- dd_with_seed(76001, {
    n <- 40
    tibble::tibble(g = rep(c("p", "q"), each = 20),
                   h = rep(rep(c("u", "v"), each = 10), 2),
                   yb = stats::rbinom(n, 1, 0.5),
                   sw = round(stats::runif(n, 0.5, 3), 2),
                   k = sample(c("r", "s"), n, replace = TRUE))
  })
  dat$yb[39:40] <- 1
  dat$sw[39:40] <- c(0, 3)
  dat$k[39:40] <- c("r", "s")
  dat
}

dd_brms_frame <- function(fit, frame, original = fit$original_data, sw = NULL) {
  fit$engine <- "brms"
  if (!is.null(sw)) {
    fit$sampling_weights <- "sw"
    frame$.maihda_sw <- sw / mean(sw)
  }
  fit$data <- frame
  fit$original_data <- original
  fit
}

test_that("a fitted frame counts only where its rows hold the data's strata, variables and weights", {
  dat <- dd_weighted_case()
  f <- yb ~ 1 + (1 | g:h)
  fit <- dd_quiet(fit_maihda(f, data = dat, family = "binomial"))
  keep <- dat$sw > 0
  want <- dd_no_warning(maihda_describe(f, data = dat, sampling_weights = "sw"))$dimensions
  r <- which(keep & dat$g == "q")
  expect_equal(want$outcome_proportion_weighted[want$level == "q"],
               sum(dat$sw[r] * dat$yb[r]) / sum(dat$sw[r]), tolerance = 1e-12)
  pre_fit <- c("dimension", "level", "n", "pct", "n_weighted", "pct_weighted",
               "n_missing_outcome", "pct_missing_outcome")
  analytic_cols <- c("n_analytic", "outcome_events", "outcome_trials",
                     "outcome_proportion", "outcome_proportion_weighted")

  # The frame under the data's own row names.
  aligned <- as.data.frame(fit$original_data)[keep, c("yb", "stratum", "k")]
  got <- dd_no_warning(maihda_describe(dd_brms_frame(fit, aligned, sw = dat$sw[keep])))
  expect_equal(got$dimensions, want, tolerance = 1e-12)

  # Renumbered 1..39: name 39 points to row 39, whose stratum and outcome are row 40's
  # but whose weight is not.
  renumbered <- tibble::as_tibble(fit$original_data[keep, c("yb", "stratum")])
  got <- dd_no_warning(maihda_describe(dd_brms_frame(fit, renumbered, sw = dat$sw[keep])))
  expect_true(all(is.na(unlist(got$dimensions[analytic_cols]))))
  expect_equal(got$dimensions[pre_fit], want[pre_fit], tolerance = 1e-12)

  # The data's own row names, but a .maihda_sw out of proportion with its weights.
  got <- dd_no_warning(maihda_describe(dd_brms_frame(fit, aligned,
                                                     sw = rev(dat$sw[keep]))))
  expect_true(all(is.na(unlist(got$dimensions[analytic_cols]))))

  # The stored data carrying its own .maihda_sw, on another scale, as a refit's does.
  od <- fit$original_data
  od$.maihda_sw <- dat$sw / mean(dat$sw)
  got <- dd_no_warning(maihda_describe(dd_brms_frame(fit, aligned, original = od,
                                                     sw = dat$sw[keep])))
  expect_equal(got$dimensions, want, tolerance = 1e-12)

  # Without weights, rows 39 and 40 differ only in the character column k.
  shifted <- tibble::as_tibble(fit$original_data[-39, c("yb", "stratum", "k")])
  got <- dd_no_warning(maihda_describe(dd_brms_frame(fit, shifted)))
  expect_true(all(is.na(unlist(got$dimensions[setdiff(analytic_cols,
                                                       "outcome_proportion_weighted")]))))
})

test_that("a dimension level without rows has no missingness share and no summaries", {
  e <- data.frame(y = c(1, 2, 3, 4, 5, 6), g = c("a", "a", "b", "b", "a", "b"),
                  flag = TRUE, stringsAsFactors = FALSE)
  dm <- dd_no_warning(maihda_describe(y ~ (1 | g:flag), data = e))$dimensions
  none <- dm[dm$dimension == "flag" & dm$level == "FALSE", ]
  expect_identical(c(none$n, none$n_analytic, none$n_missing_outcome), c(0L, 0L, 0L))
  expect_identical(none$pct_missing_outcome, NA_real_)
  expect_true(all(is.na(unlist(none[c("outcome_mean", "outcome_sd", "outcome_median",
                                      "outcome_min", "outcome_max")]))))
  all_rows <- dm[dm$dimension == "flag" & dm$level == "TRUE", ]
  expect_identical(all_rows$n_analytic, 6L)
  expect_equal(all_rows$outcome_mean, 3.5, tolerance = 1e-12)
})
