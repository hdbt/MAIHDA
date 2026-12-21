# 2026-12-21 (findings F01 and F02, packet 2026-12-21-group-comparison-row-accounting):
# compare_maihda_groups() counted a group's rows for min_group_n on a model frame that
# did not hold the context, which fit_maihda() adds to the formula only inside each
# group's fit. A group of 40 rows, 15 of them without a school, passed min_group_n = 30
# and was fitted on 25. The two-strata check read the same frame, so a group whose
# second stratum lies only on rows without a context ended in lme4's "grouping factors
# must have > 1 sampled level", and a group without any context value was reported with
# n = 40 and a failed fit. Where base R cannot build the frame (a brms term such as
# y | trials(m) or s(x)), every raw row counted. Both checks, and the n and n_strata of a
# group that is not fitted, now count the rows the group's model would use.
#
# The strata themselves are defined over every group in the data, a group that is then
# skipped or whose fit fails included; the last two blocks pin that.
#
# Every random draw runs inside ac21_keep_seed(), so this file leaves the random
# stream the later test files read as it found it (see setup-seed.R).

# Evaluate `expr` under `seed` and put the caller's RNG state back.
ac21_keep_seed <- function(seed, expr) {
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

# The value of `expr` with its warnings collected; messages are dropped.
ac21_run <- function(expr) {
  w <- character(0)
  value <- withCallingHandlers(
    expr,
    warning = function(cnd) {
      w <<- c(w, conditionMessage(cnd))
      invokeRestart("muffleWarning")
    },
    message = function(cnd) invokeRestart("muffleMessage"))
  list(value = value, warnings = w)
}

ac21_row <- function(cmp, group) {
  tab <- as.data.frame(cmp)
  tab[tab$group == group, , drop = FALSE]
}

# Countries X and Y with 130 rows each and W with n_w.
ac21_data <- function(seed = 32, n_w = 40) {
  ac21_keep_seed(seed, {
    n <- 260 + n_w
    d <- data.frame(g = sample(c("a", "b"), n, replace = TRUE),
                    age = round(stats::runif(n, 18, 80), 1),
                    r = sample(c("p", "q"), n, replace = TRUE),
                    country = rep(c("X", "Y", "W"), c(130, 130, n_w)),
                    school = sample(paste0("s", 1:10), n, replace = TRUE),
                    x = stats::rnorm(n), stringsAsFactors = FALSE)
    d$y <- 0.04 * d$age + 0.6 * (d$g == "b") + stats::rnorm(n)
    d
  })
}

# The two comparisons hold the same groups, counts and statuses, and the same estimates.
ac21_expect_same_table <- function(a, b, tolerance = 1e-5) {
  a <- as.data.frame(a)
  b <- as.data.frame(b)
  exact <- c("group", "n", "n_strata", "status")
  expect_identical(names(a), names(b))
  expect_identical(a[exact], b[exact])
  est <- intersect(c("vpc", "var_between", "var_residual", "pcv", "additive_share",
                     "var_context", "vpc_context"), names(a))
  expect_equal(a[est], b[est], tolerance = tolerance)
}

ac21_skip_status <- function(n, min_n) {
  sprintf("skipped: analytic n = %d < min_group_n = %g", n, min_n)
}

# The comparison on `d` skips W for its 25 rows with a school, and gives the table of the
# comparison on those rows alone: a row without a school changes nothing.
ac21_expect_w_skipped <- function(d, ...) {
  compare <- function(data) {
    ac21_run(compare_maihda_groups(y ~ 1 + (1 | g:age), data = data, group = "country",
                                   context = "school", min_group_n = 30, ...))
  }
  res <- compare(d)
  w <- ac21_row(res$value, "W")
  expect_identical(w$n, 25L)
  expect_identical(w$status, ac21_skip_status(25L, 30))
  expect_true(is.na(w$vpc))
  expect_identical(sum(res$warnings ==
    "Group 'W' has 25 analytic rows (< min_group_n = 30); skipped."), 1L)
  ac21_expect_same_table(res$value, compare(d[!is.na(d$school), ])$value)
}

test_that("rows without a context value do not count toward min_group_n", {
  d <- ac21_data()
  d$school[which(d$country == "W")[1:15]] <- NA
  ac21_expect_w_skipped(d)
  m <- ac21_run(maihda(y ~ 1 + (1 | g:age), data = d, group = "country",
                       context = "school"))$value
  expect_identical(ac21_row(m$groups, "W")$status, ac21_skip_status(25L, 30))
})

test_that("per-group strata and crossed dimensions leave out rows without a context", {
  d <- ac21_data()
  d$school[which(d$country == "W")[1:15]] <- NA
  ac21_expect_w_skipped(d, shared_strata = FALSE, warn_linear = FALSE)
  ac21_expect_w_skipped(d, decomposition = "crossed-dimensions")
})

test_that("a group is modelled from min_group_n analytic rows on", {
  d <- ac21_data()
  d$school[which(d$country == "W")[1:15]] <- NA
  compare <- function(min_group_n) {
    ac21_run(compare_maihda_groups(y ~ 1 + (1 | g:r), data = d, group = "country",
                                   context = "school", min_group_n = min_group_n))$value
  }
  at <- compare(25)
  expect_identical(ac21_row(at, "W")$status, "ok")
  expect_identical(ac21_row(at, "W")$n, 25L)
  expect_identical(ac21_row(compare(26), "W")$status, ac21_skip_status(25L, 26))
})

test_that("strata found only on rows without a context value are not populated", {
  # W: 40 rows with a school, all in the stratum a x p, and 20 without one in a x q.
  d <- ac21_data(n_w = 60)
  w_rows <- which(d$country == "W")
  d$g[w_rows] <- "a"
  d$r[w_rows] <- rep(c("q", "p"), c(20, 40))
  d$school[w_rows[1:20]] <- NA
  compare <- function(min_group_n) {
    ac21_run(compare_maihda_groups(y ~ 1 + (1 | g:r), data = d, group = "country",
                                   context = "school", min_group_n = min_group_n))
  }
  res <- compare(30)
  w <- ac21_row(res$value, "W")
  expect_identical(w$status, "skipped: 1 populated stratum (VPC undefined)")
  expect_identical(w$n, 40L)
  expect_identical(w$n_strata, 1L)
  expect_identical(sum(res$warnings ==
    "Group 'W' has 1 populated stratum; VPC is undefined, skipped."), 1L)
  expect_false(any(grepl("the model fit failed", res$warnings, fixed = TRUE)))

  # A group that min_group_n skips reports the strata of its analytic rows too.
  small <- ac21_row(compare(50)$value, "W")
  expect_identical(small$status, ac21_skip_status(40L, 50))
  expect_identical(small$n_strata, 1L)

  # A group without any context value has no row to fit.
  d$school[w_rows] <- NA
  none <- compare(30)
  w <- ac21_row(none$value, "W")
  expect_identical(w$status, ac21_skip_status(0L, 30))
  expect_identical(w$n_strata, 0L)
  expect_false(any(grepl("the model fit failed", none$warnings, fixed = TRUE)))
})

test_that("a missing context adds to the other reasons a row is dropped", {
  # Seven reasons, four rows of W each, two of them a context; the weights, offset and
  # subset are vectors of the full data, so each has to be lined up with W's rows.
  d <- ac21_data(n_w = 60)
  d$area <- rep_len(c("a1", "a2", "a3"), nrow(d))
  w_rows <- which(d$country == "W")
  drop <- split(w_rows[1:28], rep(1:7, each = 4))
  keep <- rep(TRUE, nrow(d))
  keep[drop[[1]]] <- FALSE
  wt <- rep(1, nrow(d))
  wt[drop[[2]]] <- 0
  off <- rep(0, nrow(d))
  off[drop[[3]]] <- NA
  d$school[drop[[4]]] <- NA
  d$area[drop[[5]]] <- NA
  d$y[drop[[6]]] <- NA
  d$g[drop[[7]]] <- NA
  compare <- function(min_group_n) {
    ac21_run(compare_maihda_groups(y ~ 1 + (1 | g:r), data = d, group = "country",
                                   context = c("school", "area"),
                                   min_group_n = min_group_n,
                                   subset = keep, weights = wt, offset = off))$value
  }
  # 32 rows are left, and W is fitted on them.
  at <- ac21_row(compare(32), "W")
  expect_identical(at$status, "ok")
  expect_identical(at$n, 32L)
  expect_identical(ac21_row(compare(33), "W")$status, ac21_skip_status(32L, 33))
})

test_that("a brms formula base R cannot evaluate counts complete rows", {
  # No sampler runs: fit_maihda() is replaced by an lme4 fit of the rows brms would
  # keep, which records the groups it is asked for. One stratum dimension, so that no
  # adjusted model is needed.
  real_fit <- fit_maihda
  fitted <- character(0)
  local_mocked_bindings(
    fit_maihda = function(formula, data, engine, family, context = NULL,
                          sampling_weights = NULL, ...) {
      fitted <<- c(fitted, unique(data$country))
      used <- intersect(c(all.vars(formula), context), names(data))
      data$out <- ifelse(stats::complete.cases(data[used]), data$y, NA)
      real_fit(out ~ 1 + (1 | stratum), data, engine = "lme4", family = "gaussian",
               context = context)
    })
  d <- ac21_data()
  d$m <- 10L
  d$dim4 <- paste(d$g, d$r)
  w_rows <- which(d$country == "W")[1:15]
  trials <- y | trials(m) ~ 1 + (1 | dim4)
  smooth <- y ~ s(x) + (1 | dim4)
  for (f in list(trials, smooth)) {
    expect_null(maihda_analytic_model_frame(f, d))
  }
  compare <- function(f, column, context = NULL) {
    fitted <<- character(0)
    if (!is.null(column)) d[[column]][w_rows] <- NA
    ac21_run(compare_maihda_groups(f, data = d, group = "country", engine = "brms",
                                   family = "gaussian", context = context,
                                   min_group_n = 30))$value
  }
  cases <- list(list(trials, "school", "school"), list(trials, "y", NULL),
                list(smooth, "x", NULL))
  for (case in cases) {
    w <- ac21_row(compare(case[[1]], case[[2]], case[[3]]), "W")
    expect_identical(w$n, 25L)
    expect_identical(w$status, ac21_skip_status(25L, 30))
    expect_identical(fitted, c("X", "Y"))
  }
  # With every value present W has its 40 rows and is fitted.
  w <- ac21_row(compare(trials, NULL, "school"), "W")
  expect_identical(w$n, 40L)
  expect_identical(w$status, "ok")
  expect_identical(fitted, c("W", "X", "Y"))
})

# X and Y, and as Z the `n_z` oldest rows, which move the tertiles of age. Z is too small
# for min_group_n, or lies in one stratum (every row g = "a"), or has one level of the
# factor v, so that its fit fails with v in the model.
ac21_oldest_apart <- function(seed, n_z, one_stratum = FALSE) {
  ac21_keep_seed(seed, {
    n <- 380 + n_z
    d <- data.frame(g = sample(c("a", "b"), n, replace = TRUE),
                    age = round(stats::runif(n, 18, 80), 1),
                    v = sample(c("k", "l"), n, replace = TRUE),
                    country = sample(c("X", "Y"), n, replace = TRUE),
                    stringsAsFactors = FALSE)
    z <- order(d$age, decreasing = TRUE)[seq_len(n_z)]
    d$country[z] <- "Z"
    d$v[z] <- "k"
    if (one_stratum) d$g[z] <- "a"
    d$y <- 0.04 * d$age + 0.6 * (d$g == "b") + 0.5 * (d$g == "b") * (d$age > 50) +
      0.3 * (d$v == "l") + stats::rnorm(n)
    d
  })
}

ac21_tertiles <- function(v) as.numeric(stats::quantile(v, c(0, 1/3, 2/3, 1)))

test_that("every group in the data sets the shared cut-points, a skipped one included", {
  others <- c("X", "Y")
  # X's and Y's rows with age cut at `breaks` beforehand: strata that need no binning.
  by_hand <- function(d, fixed, breaks) {
    d <- d[d$country %in% others, ]
    d$age3 <- cut(d$age, breaks, include.lowest = TRUE)
    f <- stats::as.formula(paste("y ~", fixed, "+ (1 | g:age3)"))
    ac21_run(compare_maihda_groups(f, data = d, group = "country"))$value
  }
  cases <- list(
    list(d = ac21_oldest_apart(31, 20), fixed = "1",
         status = "^skipped: analytic n = 20 "),
    list(d = ac21_oldest_apart(33, 40, one_stratum = TRUE), fixed = "1",
         status = "^skipped: 1 populated stratum "),
    list(d = ac21_oldest_apart(34, 40), fixed = "v", status = "^fit failed: "))
  for (case in cases) {
    d <- case$d
    f <- stats::as.formula(paste("y ~", case$fixed, "+ (1 | g:age)"))
    cmp <- ac21_run(compare_maihda_groups(f, data = d, group = "country"))$value
    expect_match(ac21_row(cmp, "Z")$status, case$status)
    all_rows <- by_hand(d, case$fixed, ac21_tertiles(d$age))
    ac21_expect_same_table(cmp[cmp$group %in% others, ], all_rows, tolerance = 1e-3)
    # The cut-points of X and Y alone would move X's VPC.
    alone <- by_hand(d, case$fixed, ac21_tertiles(d$age[d$country %in% others]))
    expect_gt(abs(ac21_row(alone, "X")$vpc - ac21_row(all_rows, "X")$vpc), 0.005)
  }
})

test_that("min_group_n decides which groups are modelled and moves no other group", {
  d <- ac21_oldest_apart(31, 20)
  f <- y ~ 1 + (1 | g:age)
  compare <- function(min_group_n) {
    ac21_run(compare_maihda_groups(f, data = d, group = "country",
                                   min_group_n = min_group_n))$value
  }
  modelled <- compare(20)
  skipped <- compare(21)
  expect_identical(ac21_row(modelled, "Z")$status, "ok")
  expect_identical(ac21_row(skipped, "Z")$status, ac21_skip_status(20L, 21))
  # maihda()'s overall model fits Z's rows, so it cuts age where the comparison does.
  m <- ac21_run(maihda(f, data = d, group = "country", min_group_n = 21))$value
  expect_equal(m$model$strata_autobin_info$age$breaks, ac21_tertiles(d$age),
               tolerance = 1e-12)
  for (g in c("X", "Y")) {
    expect_identical(ac21_row(modelled, g), ac21_row(skipped, g))
    expect_identical(ac21_row(m$groups, g)$vpc, ac21_row(skipped, g)$vpc)
  }
})
