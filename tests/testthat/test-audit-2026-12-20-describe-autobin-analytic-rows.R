# 2026-12-20 (single finding 2026-12-20-describe-autobin-analytic-rows):
# maihda_describe(formula, data) took the auto-bin cut-points of a numeric stratum
# dimension from every row, while fit_maihda() took them from the rows it fits. When
# the model drops rows -- a missing covariate or outcome, a zero precision weight,
# log() of a negative value, a missing offset, an invalid sampling weight -- the
# description's strata were not the fit's: on 300 rows whose 30 youngest miss the
# covariate, fit_maihda() cut age at 26.2 / 42.83 / 61.33 / 79.7 and the description
# at 18.3 / 39.57 / 59.43 / 79.7. fit_maihda() itself took the cut-points from rows
# it drops for a missing context, id or time, or under a brms term base R cannot
# evaluate (y | trials(n), s(x)), so its strata, VPCs and PCVs differed from fitting
# the same rows alone; maihda() and compare_maihda_groups() followed it. All of them
# now take the cut-points from the rows the fit uses (maihda_strata_bin_rows()). A row
# outside the cut-points is in no stratum, and the description's warning says so
# rather than calling one of its dimensions missing. Nor does it call one missing for a
# row of a combination make_strata(min_n = ) dropped, or for a row without a value in a
# hand-built stratum column.
#
# Every random draw runs inside ab20_keep_seed(), so this file leaves the random
# stream the later test files read as it found it (see setup-seed.R).

# Evaluate `expr`, under `seed` unless it is NULL, and put the caller's RNG state back.
ab20_keep_seed <- function(seed, expr) {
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

ab20_quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# Tertile cut-points of the values given, as make_strata() takes them.
ab20_tertiles <- function(v) as.numeric(stats::quantile(v, c(0, 1/3, 2/3, 1)))

ab20_data <- function(seed, n = 300) {
  ab20_keep_seed(seed, {
    d <- data.frame(g = sample(c("a", "b"), n, replace = TRUE),
                    age = round(stats::runif(n, 18, 80), 1), x = stats::rnorm(n),
                    stringsAsFactors = FALSE)
    d$y <- 1 + 0.5 * d$x + 0.02 * d$age + 0.4 * (d$g == "b") + stats::rnorm(n)
    d
  })
}

# The g x age strata with age cut at `breaks`, counted by hand: n over every row,
# n_analytic over the rows the model fits (`ok`), and the rows in no stratum.
ab20_expect_strata <- function(desc, d, ok, breaks) {
  bin <- as.character(cut(d$age, breaks = breaks, include.lowest = TRUE,
                          labels = c("age_Low", "age_Mid", "age_High")))
  st <- desc$strata[!is.na(desc$strata$stratum), ]
  expect_identical(nrow(st), 6L)
  for (i in seq_len(nrow(st))) {
    in_i <- d$g %in% st$g[i] & bin %in% st$age[i]
    expect_identical(st$n[i], sum(in_i))
    expect_identical(st$n_analytic[i], sum(in_i & ok))
  }
  expect_identical(desc$overview$n_rows_missing_dimensions,
                   sum(is.na(bin) | is.na(d$g)))
}

# The description holds the fit's strata: the same IDs and labels, n over every row
# of the data, n_analytic over the rows the model fits, the same rows in no stratum.
ab20_expect_matches_fit <- function(desc, fit) {
  st <- desc$strata[!is.na(desc$strata$stratum), ]
  expect_setequal(st$stratum, fit$strata_info$stratum)
  fi <- fit$strata_info[match(st$stratum, fit$strata_info$stratum), ]
  expect_identical(st$label, fi$label)
  expect_equal(st$n_analytic, fi$n)
  expect_equal(st$n, as.vector(table(factor(fit$original_data$stratum,
                                            levels = st$stratum))))
  expect_equal(desc$overview$n_rows_missing_dimensions,
               sum(is.na(fit$original_data$stratum)))
}

# The fit and the description both cut age at the tertiles of the rows the model
# fits.
ab20_expect_route <- function(desc, fit, d, ok) {
  breaks <- ab20_tertiles(d$age[ok])
  expect_equal(fit$strata_autobin_info$age$breaks, breaks, tolerance = 1e-12)
  ab20_expect_strata(desc, d, ok, breaks)
  ab20_expect_matches_fit(desc, fit)
}

ab20_missing_dims_message <- function(desc) {
  desc$warnings$message[desc$warnings$check == "missing_dimensions"]
}

# The limits of the cut-points as the warning prints them.
ab20_limits <- function(breaks) {
  sprintf("[%s, %s]", signif(breaks[1], 6), signif(breaks[length(breaks)], 6))
}

# The rows of the pairs of `a` and `b` that occur in fewer than `min_n` rows, pairs with
# a missing value left out: the rows make_strata(min_n = ) puts in no stratum.
ab20_small_rows <- function(a, b, min_n) {
  pair <- paste(a, b)
  pair[is.na(a) | is.na(b)] <- NA
  n <- table(pair)
  pair %in% names(n)[n < min_n]
}

test_that("maihda_describe() takes the auto-bin cut-points from the rows the model fits", {
  d <- ab20_data(2026)
  d$x[order(d$age)[1:30]] <- NA
  ok <- !is.na(d$x)
  f <- y ~ x + (1 | g:age)
  fit <- ab20_quiet(fit_maihda(f, data = d))
  desc <- ab20_quiet(maihda_describe(f, data = d))
  expect_equal(round(fit$strata_autobin_info$age$breaks, 4),
               c(26.2, 42.8333, 61.3333, 79.7))
  ab20_expect_route(desc, fit, d, ok)
  # The 30 youngest rows lie below the lowest cut-point: in no stratum and no level
  # of age.
  expect_identical(desc$overview$n_rows_missing_dimensions, 30L)
  expect_equal(desc$overview$n_analytic, 270)
  age <- desc$dimensions[desc$dimensions$dimension == "age", ]
  expect_identical(sum(age$n), 270L)
  expect_identical(sum(age$n_analytic), 270L)
  # The description of the fit holds the same strata, levels and warnings.
  desc_fit <- ab20_quiet(maihda_describe(fit))
  cols <- c("stratum", "label", "g", "age", "n", "n_analytic", "n_missing_outcome")
  expect_identical(desc$strata[cols], desc_fit$strata[cols])
  dcols <- c("dimension", "level", "n", "n_analytic")
  expect_identical(desc$dimensions[dcols], desc_fit$dimensions[dcols])
  expect_identical(desc$warnings, desc_fit$warnings)
})

test_that("each row the fit drops leaves the cut-points of the fit and the description", {
  d0 <- ab20_data(11)
  lo <- order(d0$age)[1:30]
  hi <- order(d0$age, decreasing = TRUE)[1:30]
  f <- y ~ x + (1 | g:age)

  # A missing outcome.
  d <- d0
  d$y[lo] <- NA
  ab20_expect_route(ab20_quiet(maihda_describe(f, data = d)),
                    ab20_quiet(fit_maihda(f, data = d)), d, !is.na(d$y))

  # A zero precision weight.
  d <- d0
  d$w <- 1
  d$w[hi] <- 0
  ab20_expect_route(ab20_quiet(maihda_describe(f, data = d, weights = w)),
                    ab20_quiet(fit_maihda(f, data = d, weights = w)), d, d$w > 0)

  # log() of a negative value.
  d <- d0
  d$z <- exp(d$x)
  d$z[lo] <- -1
  fz <- y ~ log(z) + (1 | g:age)
  ab20_expect_route(ab20_quiet(maihda_describe(fz, data = d)),
                    ab20_quiet(fit_maihda(fz, data = d)), d, d$z > 0)

  # A missing offset.
  d <- d0
  d$off <- 0.1
  d$off[hi] <- NA
  fo <- y ~ x + offset(off) + (1 | g:age)
  ab20_expect_route(ab20_quiet(maihda_describe(fo, data = d)),
                    ab20_quiet(fit_maihda(fo, data = d)), d, !is.na(d$off))
})

test_that("an invalid sampling weight leaves the cut-points of the fit and the description", {
  skip_if_not_installed("WeMix")
  d <- ab20_data(11)
  d$sw <- 1
  d$sw[order(d$age, decreasing = TRUE)[1:30]] <- -1
  f <- y ~ x + (1 | g:age)
  desc <- ab20_keep_seed(NULL, ab20_quiet(
    maihda_describe(f, data = d, sampling_weights = "sw")))
  fit <- ab20_keep_seed(NULL, ab20_quiet(
    fit_maihda(f, data = d, sampling_weights = "sw")))
  ok <- d$sw > 0
  breaks <- ab20_tertiles(d$age[ok])
  expect_equal(fit$strata_autobin_info$age$breaks, breaks, tolerance = 1e-12)
  ab20_expect_strata(desc, d, ok, breaks)
  # The weighted fit stores only the rows with a valid weight; its strata are the
  # description's.
  expect_identical(nrow(fit$original_data), sum(ok))
  st <- desc$strata[!is.na(desc$strata$stratum), ]
  expect_setequal(st$stratum, fit$strata_info$stratum)
  fi <- fit$strata_info[match(st$stratum, fit$strata_info$stratum), ]
  expect_identical(st$label, fi$label)
  expect_equal(st$n_analytic, fi$n)
})

test_that("with no row dropped the strata are make_strata()'s on every row", {
  d <- ab20_data(11)
  f <- y ~ x + (1 | g:age)
  desc <- ab20_quiet(maihda_describe(f, data = d))
  ms <- ab20_quiet(make_strata(d, c("g", "age")))
  expect_equal(ms$autobin_info$age$breaks, ab20_tertiles(d$age), tolerance = 1e-12)
  ab20_expect_strata(desc, d, rep(TRUE, nrow(d)), ms$autobin_info$age$breaks)
  st <- desc$strata[!is.na(desc$strata$stratum), ]
  expect_identical(st$label,
                   ms$strata_info$label[match(st$stratum, ms$strata_info$stratum)])
  ab20_expect_matches_fit(desc, ab20_quiet(fit_maihda(f, data = d)))
  expect_false("missing_dimensions" %in% desc$warnings$check)
})

test_that("a missing context leaves the cut-points of the fit, maihda() and the comparison", {
  d <- ab20_keep_seed(8, {
    n <- 600
    d <- data.frame(g = sample(c("a", "b"), n, replace = TRUE),
                    age = round(stats::runif(n, 18, 80), 1),
                    school = sample(paste0("s", 1:15), n, replace = TRUE),
                    stringsAsFactors = FALSE)
    u <- stats::setNames(stats::rnorm(15, 0, 0.4), paste0("s", 1:15))
    d$y <- 0.04 * d$age + 0.6 * (d$g == "b") + 0.5 * (d$g == "b") * (d$age > 50) +
      u[d$school] + stats::rnorm(n)
    d$country <- sample(c("X", "Y"), n, replace = TRUE)
    d
  })
  d$school[order(d$age, decreasing = TRUE)[1:60]] <- NA
  ok <- !is.na(d$school)
  f <- y ~ 1 + (1 | g:age)

  fit <- ab20_quiet(fit_maihda(f, data = d, context = "school"))
  pre <- ab20_quiet(fit_maihda(f, data = d[ok, ], context = "school"))
  expect_equal(fit$strata_autobin_info$age$breaks, ab20_tertiles(d$age[ok]),
               tolerance = 1e-12)
  expect_equal(summary(fit)$vpc$estimate, summary(pre)$vpc$estimate, tolerance = 1e-8)
  ab20_expect_matches_fit(ab20_quiet(maihda_describe(f, data = d, context = "school")),
                          fit)

  m <- ab20_quiet(maihda(f, data = d, context = "school"))
  mp <- ab20_quiet(maihda(f, data = d[ok, ], context = "school"))
  expect_equal(m$model$strata_autobin_info$age$breaks, ab20_tertiles(d$age[ok]),
               tolerance = 1e-12)
  expect_equal(m$pcv$pcv, mp$pcv$pcv, tolerance = 1e-8)

  cg <- ab20_keep_seed(NULL, ab20_quiet(compare_maihda_groups(
    f, data = d, group = "country", context = "school", shared_strata = TRUE)))
  cgp <- ab20_keep_seed(NULL, ab20_quiet(compare_maihda_groups(
    f, data = d[ok, ], group = "country", context = "school", shared_strata = TRUE)))
  expect_equal(cg$vpc, cgp$vpc, tolerance = 1e-8)
})

test_that("a row with a missing id or time leaves the cut-points of a growth model", {
  dl <- ab20_keep_seed(5, {
    np <- 150
    pa <- round(stats::runif(np, 18, 80), 1)
    pg <- sample(c("a", "b"), np, replace = TRUE)
    pid <- rep(seq_len(np), each = 3)
    dl <- data.frame(pid = pid, g = pg[pid], age = pa[pid], t = rep(0:2, np),
                     stringsAsFactors = FALSE)
    dl$y <- 0.04 * dl$age + 0.6 * (dl$g == "b") + 0.2 * dl$t +
      stats::rnorm(np, 0, 0.5)[pid] + stats::rnorm(3 * np)
    dl$t[dl$pid %in% order(pa, decreasing = TRUE)[1:15]] <- NA
    dl$pid[dl$pid %in% order(pa)[1:10]] <- NA
    dl
  })
  ok <- !is.na(dl$t) & !is.na(dl$pid)
  f <- y ~ 1 + (1 | g:age)
  fit <- ab20_quiet(fit_maihda(f, data = dl, id = "pid", time = "t"))
  pre <- ab20_quiet(fit_maihda(f, data = dl[ok, ], id = "pid", time = "t"))
  expect_equal(fit$strata_autobin_info$age$breaks, ab20_tertiles(dl$age[ok]),
               tolerance = 1e-12)
  expect_equal(pre$strata_autobin_info$age$breaks, ab20_tertiles(dl$age[ok]),
               tolerance = 1e-12)
  expect_equal(as.data.frame(lme4::VarCorr(fit$model))$vcov,
               as.data.frame(lme4::VarCorr(pre$model))$vcov, tolerance = 1e-8)
})

test_that("a brms response addition term leaves the cut-points to the rows brms fits", {
  skip_if_not_installed("brms")
  d <- ab20_keep_seed(3, {
    d <- data.frame(g = sample(c("a", "b"), 300, replace = TRUE),
                    age = round(stats::runif(300, 18, 80), 1), x = stats::rnorm(300),
                    n = sample(5:15, 300, replace = TRUE), stringsAsFactors = FALSE)
    d$y <- stats::rbinom(300, d$n, stats::plogis(-0.5 + 0.02 * (d$age - 50)))
    d
  })
  d$x[order(d$age)[1:30]] <- NA
  ok <- !is.na(d$x)
  f <- y | trials(n) ~ x + (1 | g:age)
  fit <- ab20_keep_seed(NULL, ab20_quiet(fit_maihda(f, data = d, engine = "brms",
                                                    family = "binomial", empty = TRUE)))
  expect_identical(nrow(fit$model$data), sum(ok))
  desc <- ab20_quiet(maihda_describe(f, data = d, family = "binomial"))
  ab20_expect_route(desc, fit, d, ok)
})

test_that("maihda_strata_bin_rows() keeps the rows the engines fit", {
  d <- data.frame(y = c(1, NA, 3, 4, 5, 6), n = c(9, 9, NA, 9, 9, 9),
                  x = c(1, 2, 3, NA, 5, 6), g = c("a", "b", "a", "b", "a", "b"),
                  age = c(20, 30, 40, 50, 60, 70), s = c("u", "u", "v", "v", NA, "w"),
                  stringsAsFactors = FALSE)
  f <- y ~ x + (1 | g:age)
  expect_identical(maihda_strata_bin_rows(f, d), c(TRUE, FALSE, TRUE, FALSE, TRUE, TRUE))
  expect_identical(maihda_strata_bin_rows(f, d, extra_vars = c("s", "not_a_column")),
                   c(TRUE, FALSE, TRUE, FALSE, FALSE, TRUE))
  expect_identical(maihda_strata_bin_rows(f, d, subset = c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE),
                                          weights = c(1, 1, NA, 1, 1, 1)),
                   c(TRUE, FALSE, FALSE, FALSE, TRUE, FALSE))
  # Without a model frame (a brms response addition term): complete cases over the
  # formula's columns.
  expect_identical(maihda_strata_bin_rows(y | trials(n) ~ x + (1 | g:age), d),
                   c(TRUE, FALSE, FALSE, FALSE, TRUE, TRUE))
})

test_that("the warning says why each row is outside every stratum", {
  d <- ab20_data(2026)
  young <- order(d$age)[1:30]
  d$x[young] <- NA
  f <- y ~ x + (1 | g:age)

  # Rows outside the cut-points, none with a missing value.
  desc <- ab20_quiet(maihda_describe(f, data = d))
  msg <- ab20_missing_dims_message(desc)
  expect_identical(msg, paste0(
    "30 rows (10.0%) fall outside every stratum: 30 have a value outside the ",
    "cut-points of an auto-binned dimension, which span the rows the model fits ",
    "(age 30, outside ", ab20_limits(ab20_tertiles(d$age[!is.na(d$x)])), "). They are ",
    "excluded from the model's analytic sample."))
  fit <- ab20_quiet(fit_maihda(f, data = d))
  expect_identical(ab20_missing_dims_message(ab20_quiet(maihda_describe(fit))), msg)
  expect_output(print(desc), "Outside every stratum: +30\n")

  # Both causes: a row with a missing dimension counts once, among the rows with a
  # missing dimension.
  d2 <- d
  d2$g[c(young[1], order(d$age, decreasing = TRUE)[1])] <- NA
  ok2 <- !is.na(d2$x) & !is.na(d2$g)
  desc2 <- ab20_quiet(maihda_describe(f, data = d2))
  expect_identical(ab20_missing_dims_message(desc2), paste0(
    "31 rows (10.3%) fall outside every stratum: 2 have a missing stratum dimension ",
    "(g 2); 29 have a value outside the cut-points of an auto-binned dimension, ",
    "which span the rows the model fits (age 29, outside ",
    ab20_limits(ab20_tertiles(d2$age[ok2])), "). They are excluded from the model's ",
    "analytic sample."))
  ab20_expect_route(desc2, ab20_quiet(fit_maihda(f, data = d2)), d2, ok2)

  # Only missing values: the missing-dimension message.
  d3 <- ab20_data(11)
  d3$g[c(5, 50, 150)] <- NA
  expect_identical(ab20_missing_dims_message(ab20_quiet(maihda_describe(f, data = d3))),
                   paste0("3 rows (1.0%) have a missing stratum dimension and fall ",
                          "outside every stratum (per dimension: g 3). They are ",
                          "excluded from the model's analytic sample."))
})

test_that("the warning calls a dimension missing only where one is", {
  none <- function(k) paste(k, "have every stratum dimension observed but no stratum,",
                            "as when make_strata() drops a combination with fewer rows",
                            "than min_n")
  msg_for <- function(n, parts) sprintf(paste0(
    "%d rows (%.1f%%) fall outside every stratum: %s. They are excluded from the ",
    "model's analytic sample."), n, 100 * n / 300, paste(parts, collapse = "; "))
  f <- y ~ 1 + (1 | stratum)

  # Rare third levels: with min_n = 10, make_strata() drops the small pairs, whose rows
  # hold both dimensions.
  d <- ab20_keep_seed(3, {
    lv <- function(v) sample(v, 300, replace = TRUE, prob = c(.46, .46, .08))
    data.frame(g = lv(c("a", "b", "c")), r = lv(c("x", "y", "z")),
               y = stats::rnorm(300), stringsAsFactors = FALSE)
  })
  small <- ab20_small_rows(d$g, d$r, 10)
  expect_true(any(small))
  st <- make_strata(d, vars = c("g", "r"), min_n = 10)$data
  expect_identical(is.na(st$stratum), small)
  msg <- msg_for(sum(small), none(sum(small)))
  desc <- ab20_quiet(maihda_describe(f, data = st))
  expect_identical(desc$overview$n_rows_missing_dimensions, sum(small))
  expect_identical(ab20_missing_dims_message(desc), msg)
  fit <- ab20_quiet(fit_maihda(f, data = st))
  expect_identical(ab20_missing_dims_message(ab20_quiet(maihda_describe(fit))), msg)

  # With missing values as well, each row counts once, under the missing dimension.
  d2 <- d
  d2$g[1:2] <- NA
  small2 <- ab20_small_rows(d2$g, d2$r, 10)
  st2 <- make_strata(d2, vars = c("g", "r"), min_n = 10)$data
  expect_identical(ab20_missing_dims_message(ab20_quiet(maihda_describe(f, data = st2))),
                   msg_for(2L + sum(small2),
                           c("2 have a missing stratum dimension (g 2)", none(sum(small2)))))

  # All three causes: x is missing for the 20 youngest, g for 3 rows, and every pair
  # with g = "c" is small, so the model fits the rows with x and g a or b observed, and
  # the cut-points come from those.
  d3 <- ab20_data(4)
  d3$g[ab20_keep_seed(5, sample(300, 12))] <- "c"
  d3$g[ab20_keep_seed(6, sample(300, 3))] <- NA
  d3$x[order(d3$age)[1:20]] <- NA
  ok <- !is.na(d3$x) & d3$g %in% c("a", "b")
  breaks <- ab20_tertiles(d3$age[ok])
  bin <- as.character(cut(d3$age, breaks = breaks, include.lowest = TRUE,
                          labels = c("Low", "Mid", "High")))
  small3 <- ab20_small_rows(d3$g, bin, 10)
  expect_identical(small3, d3$g %in% "c" & !is.na(bin))
  k <- c(sum(is.na(d3$g)), sum(!is.na(d3$g) & is.na(bin)), sum(small3))
  expect_true(all(k > 0))
  st3 <- ab20_quiet(make_strata(d3, vars = c("g", "age"), min_n = 10, bin_rows = ok))$data
  f3 <- y ~ x + (1 | stratum)
  desc3 <- ab20_quiet(maihda_describe(f3, data = st3))
  expect_identical(desc3$overview$n_rows_missing_dimensions, sum(k))
  expect_identical(ab20_missing_dims_message(desc3), msg_for(sum(k), c(
    sprintf("%d have a missing stratum dimension (g %d)", k[1], k[1]),
    sprintf(paste0("%d have a value outside the cut-points of an auto-binned dimension, ",
                   "which span the rows the model fits (age %d, outside %s)"),
            k[2], k[2], ab20_limits(breaks)),
    none(k[3]))))
  fit3 <- ab20_quiet(fit_maihda(f3, data = st3))
  expect_identical(nrow(fit3$data), sum(ok))
  expect_identical(ab20_missing_dims_message(ab20_quiet(maihda_describe(fit3))),
                   ab20_missing_dims_message(desc3))

  # A hand-built stratum column records no dimension in which to look for a cause.
  d4 <- data.frame(y = d$y, stratum = paste(d$g, d$r), stringsAsFactors = FALSE)
  d4$stratum[1:3] <- NA
  expect_identical(ab20_missing_dims_message(ab20_quiet(maihda_describe(f, data = d4))),
                   paste0("3 rows (1.0%) have no value in the stratum column and fall ",
                          "outside every stratum. They are excluded from the model's ",
                          "analytic sample."))
})
