# 2026-12-28: a term that takes a number from the data inside another function, as the mean in
# I((age - mean(age))^2), was evaluated again on the rows the package predicts. R keeps such
# numbers for scale(age) or poly(age, 2) as terms of their own only (?makepredictcall). One new
# row was then its own mean, and the time grid of a growth model, which sets every row to one
# wave, had that wave as its mean and no spread.
#
# Two references: a fitted row given as `newdata` has the prediction the fit holds for it, and
# the same model with the number written out has the same predictions. The data hold no random
# numbers, so this file leaves the stream the later test files read as it found it (see
# setup-seed.R).

# The fractional parts of i * k: spread evenly over (0, 1), without a visible pattern.
ct28_even <- function(i, k) 0.001 + 0.998 * ((i * k) %% 1)

ct28_data <- local({
  i <- seq_len(240)
  cell <- 1L + floor(12 * ((i * 0.6180340) %% 1)^1.3)
  d <- data.frame(a = paste0("a", (cell - 1L) %% 4L), b = paste0("b", (cell - 1L) %/% 4L),
                  age = round(20 + 60 * ct28_even(i, 0.5698403)^1.3, 1),
                  pop = as.integer(round(50 + 350 * ct28_even(i, 0.4142136))),
                  w = round(0.5 + 1.5 * ct28_even(i, 0.7320508), 2),
                  x = round(ct28_even(i, 0.2915026), 2), wave = (i - 1L) %% 5L, day = i,
                  rare = i == 200, first = i == 3)
  # Text as read.csv() leaves it: a letter outside ASCII without a mark of its encoding.
  d$town <- c("Bonn", rawToChar(as.raw(c(75, 195, 182, 108, 110))))[1L + i %% 2L]
  d$x[c(5, 60, 111)] <- NA
  eta <- 0.1 * (d$age - 45) + 0.012 * (d$age - 45)^2 - 3 +
    c(-2, 1, 3, -3, 0.5, 2, -1, -2.5, 1.5, 2.5, -0.5, 0)[cell]
  d$y <- eta + 3 * stats::qnorm(ct28_even(i, 0.7548777))
  d$bin <- as.integer(stats::qlogis(ct28_even(i, 0.2360680)) < eta / 4)
  d$cnt <- stats::qpois(ct28_even(i, 0.3166248), d$pop / 200 * exp(0.5 + eta / 12))
  d$ord <- factor(findInterval(d$y, c(-3, 0, 5)), ordered = TRUE)
  suppressMessages(make_strata(d, c("a", "b")))$data
})

# 72 people of 12 strata over five waves, the later ones with more gaps.
ct28_growth <- local({
  i <- seq_len(72)
  cell <- 1L + (i - 1L) %% 12L
  d <- merge(data.frame(id = i, a = paste0("a", (cell - 1L) %% 4L),
                        b = paste0("b", (cell - 1L) %/% 4L),
                        u = stats::qnorm(ct28_even(i, 0.7548777)) / 3 +
                          c(-0.5, 0.2, 0.6, -0.7, 0.1, 0.5, -0.2, -0.6, 0.3, 0.6, -0.1, 0)[cell]),
             data.frame(wave = 0:4))
  d <- d[order(d$id, d$wave), ]
  d <- d[ct28_even(seq_len(nrow(d)), 0.5698403) > 0.12 * (d$wave + 0.5), ]
  eta <- 0.9 + 0.1 * d$wave - 0.06 * (d$wave - 2)^2 + d$u
  d$n <- stats::qpois(ct28_even(seq_len(nrow(d)), 0.6180340), exp(eta))
  d$y <- 4 * eta + 1.5 * stats::qnorm(ct28_even(seq_len(nrow(d)), 0.4142136))
  d
})

ct28_quiet <- function(x) suppressWarnings(suppressMessages(x))
ct28_fit <- function(formula, ...) ct28_quiet(fit_maihda(formula, ct28_data, ...))
# The formula with each call named in `...` written out as its number.
ct28_written <- function(formula, ...) {
  txt <- paste(deparse(formula, width.cutoff = 500), collapse = " ")
  numbers <- list(...)
  for (call in names(numbers)) {
    txt <- gsub(call, sprintf("%.17g", numbers[[call]]), txt, fixed = TRUE)
  }
  stats::as.formula(txt, env = globalenv())
}
ct28_gap <- function(x, y) max(abs(as.numeric(x) - as.numeric(y)))

ct28_rows <- c(3, 57, 200)
ct28_expect_rows <- function(fit, label) {
  own <- as.numeric(predict_maihda(fit))[ct28_rows]
  expect_gt(diff(range(own)), 0.05)
  three <- predict_maihda(fit, newdata = ct28_data[ct28_rows, ])
  one <- predict_maihda(fit, newdata = ct28_data[ct28_rows[1], ])
  expect_lt(ct28_gap(three, own), 1e-8, label = paste(label, "three rows"))
  expect_lt(ct28_gap(one, own[1]), 1e-8, label = paste(label, "one row"))
}

test_that("a fitted row predicted as new data has its fitted value (lme4)", {
  skip_slow_test()
  ct28_expect_rows(ct28_fit(y ~ age + I((age - mean(age))^2) + (1 | stratum)), "mean")
  ct28_expect_rows(ct28_fit(y ~ I(scale(age)^2) + (1 | stratum)), "scale")
  ct28_expect_rows(ct28_fit(bin ~ I(age / max(age)) + (1 | stratum), family = "binomial"), "max")
  ct28_expect_rows(ct28_fit(y ~ age + (1 + I(age / max(age)) | stratum)), "random slope")
  ct28_expect_rows(ct28_fit(cnt ~ age + offset(log(pop / max(pop))) + (1 | stratum),
                            family = "poisson"), "offset, glmer")
  ct28_expect_rows(ct28_fit(y ~ offset(pop / mean(pop)) + (1 | stratum)), "offset alone, lmer")
  # None of the three rows is of a3, the smallest group.
  ct28_expect_rows(ct28_fit(y ~ relevel(factor(a), ref = names(which.min(table(a)))) +
                              (1 | stratum)), "reference level")
  # In a formula made from text, lme4's copies of a term with a function inside differ in form.
  f <- stats::as.formula(paste(
    "cnt ~ sapply(age, function(u) u / max(age)) +",
    "offset(sapply(pop, function(p) log(p / mean(pop)))) + (1 | stratum)"))
  ct28_expect_rows(ct28_fit(f, family = "poisson"), "functions inside")
})

test_that("rows the model never saw take the constants of the fitted data (lme4)", {
  f <- y ~ age + I((age - mean(age))^2) + (1 | stratum)
  kept <- ct28_fit(f)
  written <- ct28_fit(ct28_written(f, "mean(age)" = mean(ct28_data$age)))
  other <- transform(ct28_data[ct28_rows, ], age = age + 15)
  expect_lt(ct28_gap(predict_maihda(kept, newdata = other),
                     predict_maihda(written, newdata = other)), 1e-6)
})

test_that("a fitted row predicted as new data has its fitted value (WeMix)", {
  skip_if_not_installed("WeMix")
  f <- y ~ I((age - mean(age))^2) + relevel(factor(a), ref = names(which.min(table(a)))) +
    (1 | stratum)
  ct28_expect_rows(ct28_fit(f, engine = "wemix", sampling_weights = "w"), "WeMix")
})

test_that("a fitted row predicted as new data has its fitted value (ordinal)", {
  skip_if_not_installed("ordinal")
  f <- ord ~ I(scale(age)^2) + relevel(factor(a), ref = names(which.min(table(a)))) +
    offset(pop / max(pop)) + (1 | stratum)
  ct28_expect_rows(ct28_fit(f, engine = "ordinal", family = "ordinal"), "ordinal")
})

test_that("a term keeps its numbers for other rows, or stops where it has no value there", {
  # An own function that takes a number from its rows, and stops where these are too few.
  less <- function(v, by = mean, rows = 1, values = 1) {
    if (length(v) < rows || length(unique(v)) < values) stop("too few")
    v - by(v)
  }
  fill <- function(v) replace(v, is.na(v), mean(v, na.rm = TRUE))
  fixed_spline <- function(v) splines::ns(v, knots = c(40, 60), Boundary.knots = c(20, 80))
  shifted <- function(by) function(per) function(v) (v - by) / per
  # `w`, which the new rows lack, is a column and the name of something else below.
  rows <- ct28_data[ct28_rows, names(ct28_data) != "w"]
  on_rows <- function(term) {
    mf <- stats::model.frame(stats::as.formula(paste("~", term)), ct28_data)
    tt <- maihda_terms_for_rows(stats::terms(mf), rows, ct28_data, mf)
    list(new = as.vector(stats::model.frame(tt, rows)[[1]]),
         own = as.vector(maihda_values_at(mf[[1]], ct28_rows)))
  }
  for (term in c("I((age - mean(age))^2)", "I(base::scale(age)^2)", "I(age > median(age))",
                 "I(scale(age, TRUE, FALSE)^2)", "scale(age / max(age))",
                 "I(splines::ns(age, 3)[, 1]^2)", "I(fixed_spline(age)[, 1])",
                 "stats::ecdf(pop)(age)", "shifted(mean(pop))(10)(age)",
                 "sapply(age, function(w) w / max(age))", "with(list(w = mean(age)), age - w)",
                 "sapply(age, function(u, m = mean(pop)) u / m)",
                 "sapply(c(40, 60), function(k) pmax(age - k, 0))", "I(town %in% 'Bonn')",
                 "I(day * (factor(rare, labels = 0:1) == factor(first, labels = 0:1)))",
                 "ifelse(is.na(x), mean(x, na.rm = TRUE), x)",
                 "cut(age, quantile(age, 0:4 / 4), include.lowest = TRUE)",
                 "factor(age > quantile(age, 0.9), labels = c('rest', 'top'))",
                 "dplyr::case_when(age < mean(age) ~ 'low', TRUE ~ 'high')")) {
    value <- on_rows(term)
    expect_equal(value$new, value$own, tolerance = 1e-8, info = term)
  }
  for (term in c("rank(age)", "ave(age, b)", "as.numeric(factor(a))", "fill(x^6)",
                 "I(10000 + rank(age)/500)", "sapply(rank(age), function(w) w)",
                 "less(wave, rows = 200)",
                 "less(wave, min, values = 3)", "less(wave, max, values = 3)",
                 "less(day%%3, values = 3)", "I(less(day, values = 3)^2)",
                 "I(age * less(wave, max, values = 3))")) {
    expect_error(on_rows(term), paste0("Cannot compute the formula term(s) '", term, "'"),
                 fixed = TRUE, info = term)
  }
})

test_that("a level taken from the data need not be among the new rows", {
  data <- transform(ct28_data, af = factor(a))
  # The value of a term on `rows`, and what the fit holds for the fitted rows.
  evaluate <- function(term, rows, ...) {
    mf <- stats::model.frame(stats::as.formula(paste("~", term)), data)
    tt <- maihda_terms_for_rows(stats::terms(mf), rows, data, mf, ...)
    list(new = stats::model.frame(tt, rows)[[1]], held = mf[[1]], terms = tt,
         own = stats::terms(mf))
  }
  # Two groups of four, without a3, the smallest: a factor has the levels of the fit in their
  # order, a number takes the mean of the fitted data all the same.
  rows <- droplevels(data[ct28_rows, ])
  for (term in c("relevel(factor(a), ref = names(which.min(table(a))))",
                 "relevel(af, ref = names(which.min(table(af))))",
                 "factor(a, labels = toupper(sort(unique(a))))",
                 paste("I((relevel(factor(a), ref = names(which.min(table(a)))) == 'a1') *",
                       "(age - mean(age)))"))) {
    value <- evaluate(term, rows)
    expect_equal(value$new, value$held[ct28_rows], tolerance = 1e-8, info = term)
  }
  # `age` is there for the level alone, that of the oldest, which these rows are without too.
  value <- evaluate("relevel(factor(a), ref = a[which.max(age)])", rows[names(rows) != "age"])
  expect_equal(value$new, value$held[ct28_rows])
  # A level written out is asked for as in base R.
  stops <- tryCatch(stats::relevel(factor("a1"), ref = "a3"), error = conditionMessage)
  for (term in c("relevel(factor(a), ref = 'a3')",
                 "I((relevel(factor(a), ref = 'a3') == 'a1') * (age - mean(age)))")) {
    expect_error(evaluate(term, rows), stops, fixed = TRUE, info = term)
  }
  # An offset stays a call that a formula can hold: that of the fit where it will do, else one
  # with the constants written in.
  from_level <- "(relevel(factor(a), ref = names(which.min(table(a)))) == 'a1')"
  value <- evaluate(paste0("offset(", from_level, "/2)"), rows)
  expect_identical(value$terms, value$own)
  value <- evaluate(paste0("offset(", from_level, " * age/max(age))"), data[1:50, ])
  expect_equal(value$new, value$held[1:50], tolerance = 1e-8)
  expect_identical(attr(value$terms, "predvars")[[2]][[1]], as.name("offset"))
  # Four groups again, one of which the fit does not have: it must not get the label of a3.
  rows <- data[c(match(c("a0", "a1", "a2"), data$a), 1), ]
  rows$a[4] <- "a9"
  stops <- tryCatch(factor(1:5, labels = 1:4), error = conditionMessage)
  expect_error(evaluate("factor(a, labels = toupper(sort(unique(a))))", rows), stops, fixed = TRUE)

  # For brms the levels are those of the fit wherever the call may take them from the rows.
  rows <- data[data$a != "a0" & data$age > 40, ]
  for (term in c("reorder(a, age)", "paste(a, 'x')")) {
    value <- evaluate(term, rows, fitted_levels = TRUE)
    expect_identical(levels(value$new), levels(factor(value$held)), info = term)
    expect_identical(as.character(value$new), as.character(value$held[as.integer(rownames(rows))]),
                     info = term)
  }
  value <- evaluate("factor(a)", rows, fitted_levels = TRUE)
  expect_identical(value$terms, value$own)

  held <- factor(c("b", "a"), levels = c("b", "a"), ordered = TRUE)
  stats::contrasts(held) <- stats::contr.sum(2)
  # brms hands a missing value on as zero__.
  expect_equal(maihda_with_fitted_levels(c("a", "zero__", "ZERO__.x", NA), held[0], "t"),
               held[c(2, NA, NA, NA)])
  expect_error(maihda_with_fitted_levels(c("a", "c"), held[0], "t"), "'t' .*: c\\.$")
  held <- factor(c("a", NA), exclude = NULL)
  expect_equal(maihda_with_fitted_levels(factor(c(NA, "a")), held[0], "t"), held[2:1])
})

test_that("the time grid of a growth model takes the constants of the fitted data", {
  skip_slow_test()
  middle <- mean(ct28_growth$wave)
  fit <- function(f) lme4::glmer(f, data = ct28_growth, family = stats::poisson())
  level1 <- function(m) maihda_longitudinal_resid_grid_lme4(m, "wave", 0:4, rep(0.3, 5))
  f <- n ~ wave + I((wave - mean(wave))^2) + (1 | a:b)
  kept <- level1(fit(f))
  expect_gt(diff(range(kept)), 0.05)
  expect_lt(ct28_gap(kept, level1(fit(ct28_written(f, "mean(wave)" = middle)))), 1e-4)
  expect_lt(ct28_gap(kept, level1(fit(n ~ wave + I(scale(wave)^2) + (1 | a:b)))), 1e-3)
  # The same model with the middle in a variable, and with a function written inside.
  expect_lt(ct28_gap(kept, level1(fit(n ~ wave + I((wave - middle)^2) + (1 | a:b)))), 1e-4)
  expect_lt(ct28_gap(kept, level1(fit(
    n ~ wave + sapply(wave, function(t) (t - mean(wave))^2) + (1 | a:b)))), 1e-4)
  # The grid holds the columns of the model frame, without `id` and `u`.
  f <- n ~ wave + offset(log(1 + wave / pi / max(id))) + (1 | a:b)
  expect_lt(ct28_gap(level1(fit(f)), level1(fit(ct28_written(f, "pi" = pi, "max(id)" = 72)))),
            1e-4)
  f <- n ~ wave + I(u / 2) + (1 | a:b)
  own <- level1(fit(f))
  u <- rep(0, nrow(ct28_growth))
  expect_identical(level1(fit(f)), own)
  expect_error(level1(fit(n ~ wave + I(rank(wave) / 100) + (1 | a:b))),
               "Cannot compute the formula term(s) 'I(rank(wave)/100)'", fixed = TRUE)

  # The trajectory: the fixed part on the same waves, for one covariate profile.
  path <- function(f) maihda_longitudinal_fixed_trajectory(
    ct28_quiet(fit_maihda(f, ct28_growth, id = "id", time = "wave")), 0:4)
  f <- y ~ wave + I((wave - mean(wave))^2) + (1 | a:b)
  kept <- path(f)
  expect_gt(diff(range(kept)), 0.5)
  expect_lt(ct28_gap(kept, path(ct28_written(f, "mean(wave)" = middle))), 1e-3)
  # Where a term has no value on them, the default plots leave the trajectories out and say so.
  a <- ct28_quiet(maihda(y ~ wave + I(rank(wave) / 100) + (1 | a:b), ct28_growth,
                         id = "id", time = "wave"))
  for (x in list(a, a$model)) {
    expect_warning(panels <- plot(x), "'trajectories' could not .*rank\\(wave\\)/100")
    expect_null(panels$trajectories)
  }
})

test_that("the deviation panels take the constants of the fitted data for supplied rows", {
  skip_slow_test()
  old <- ct28_data[ct28_data$age > 55, ]
  panels <- function(model, data = old) {
    g <- ct28_quiet(plot_prediction_deviation_panels(model, data = data))
    lapply(1:2, function(i) {
      x <- as.data.frame(g[[i]]$data)
      unlist(x[vapply(x, is.numeric, logical(1))])
    })
  }
  expect_same <- function(kept, written) {
    for (i in 1:2) {
      expect_identical(is.na(kept[[i]]), is.na(written[[i]]))
      expect_lt(max(abs(kept[[i]] - written[[i]]), na.rm = TRUE), 1e-3)
    }
  }
  same <- function(f, ..., family = "gaussian") {
    expect_same(panels(ct28_fit(f, family = family)),
                panels(ct28_fit(ct28_written(f, ...), family = family)))
  }
  same(y ~ age + I((age - mean(age))^2) + (1 | stratum), "mean(age)" = mean(ct28_data$age))
  same(I(y > median(y)) ~ age + (1 | stratum), "median(y)" = stats::median(ct28_data$y),
       family = "binomial")
  # The bars are worked out from a design of the package's own. Of these rows the fewest are of
  # a1, of all rows of a3.
  kept <- ct28_fit(y ~ relevel(factor(a), ref = names(which.min(table(a)))) + (1 | stratum))
  written <- ct28_fit(y ~ factor(a, levels = c("a3", "a0", "a1", "a2")) + (1 | stratum))
  expect_same(panels(kept), panels(written))
  rest <- old[old$a != "a3", ]
  expect_same(panels(kept, rest), panels(written, rest))
  expect_false(anyNA(panels(kept, rest)[[1]][c("ci_lower1", "ci_upper1")]))
})

test_that("a fit made outside the package keeps the constants too", {
  rows <- ct28_data[ct28_rows, ]
  fit <- stats::lm(y ~ I((age - mean(age))^2) + offset(pop / max(pop)), ct28_data)
  expect_lt(ct28_gap(stats::predict(maihda_with_fitted_constants(fit, rows), rows),
                     stats::fitted(fit)[ct28_rows]), 1e-8)
  # mgcv predicts from `pterms`.
  fit$pterms <- fit$terms
  kept <- maihda_with_fitted_constants(fit, rows)
  expect_identical(kept$pterms, kept$terms)
  # A fit of nlme's holds no values of its terms, and `$model` finds its `modelStruct`.
  bare <- structure(list(modelStruct = 0, terms = fit$terms, call = fit$call), class = "ct28_nlme")
  expect_identical(maihda_with_fitted_constants(bare, ct28_data), bare)
  expect_error(maihda_with_fitted_constants(bare, rows), "'I((age - mean(age))^2)'", fixed = TRUE)
  # Where the data have changed since the fit, the mean is that of the rows the fit holds.
  now <- ct28_data
  fit <- stats::lm(y ~ age + I((age - mean(age))^2), now)
  now <- now[now$age > 50, ]
  expect_lt(ct28_gap(stats::predict(maihda_with_fitted_constants(fit, rows), rows),
                     stats::fitted(fit)[ct28_rows]), 1e-8)
  # Where they cannot be found, one row does not show what the mean was.
  f <- y ~ I((age - mean(age))^2)
  fit <- local({
    gone <- ct28_data
    stats::lm(f, gone)
  })
  expect_error(maihda_with_fitted_constants(fit, rows[1, ]), "'I((age - mean(age))^2)'",
               fixed = TRUE)
  skip_if_not_installed("ordinal")
  # A clm has terms of their own for its scale and nominal formulas. Its fitted values are the
  # probability of the category each row is in.
  fit <- ordinal::clm(ord ~ I(scale(age)^2) + offset(pop / max(pop)),
                      scale = ~ I(pop / mean(pop)), nominal = ~ I(w - mean(w)), data = ct28_data)
  category <- cbind(1:3, as.integer(rows$ord))
  rows$ord <- NULL
  prob <- stats::predict(maihda_with_fitted_constants(fit, rows), rows, type = "prob")$fit
  expect_lt(ct28_gap(prob[category], stats::fitted(fit)[ct28_rows]), 1e-8)
})

test_that("a term that has no value on other rows stops there and only there", {
  # Three rows without `x` are not in the fit, but its ranks counted them.
  fit <- ct28_fit(y ~ I(rank(age) / 100) + x + (1 | stratum))
  own <- as.numeric(predict_maihda(fit))
  held <- !is.na(ct28_data$x)
  message <- "Cannot compute the formula term(s) 'I(rank(age)/100)' for rows"
  expect_error(predict_maihda(fit, newdata = ct28_data[ct28_rows, ]), message, fixed = TRUE)
  expect_error(ct28_quiet(plot_prediction_deviation_panels(fit, data = ct28_data[1:100, ])),
               message, fixed = TRUE)
  expect_lt(ct28_gap(predict_maihda(fit, newdata = ct28_data)[held], own), 1e-8)
  expect_lt(ct28_gap(predict_maihda(fit, newdata = ct28_data[held, ]), own), 1e-8)
  expect_s3_class(ct28_quiet(plot_prediction_deviation_panels(fit)), "patchwork")
  expect_true(is.finite(ct28_quiet(summary(fit))$vpc$estimate))
})

test_that("brms gets the constants of the fitted data for new rows", {
  skip_on_cran()
  skip_slow_test()
  skip_if_not_installed("brms")
  fit <- ct28_fit(cnt ~ I((age - mean(age))^2) + offset(log(pop / mean(pop))) + (1 | stratum),
                  engine = "brms", family = "poisson", empty = TRUE)
  own <- ct28_quiet(brms::standata(fit$model))
  seen <- NULL
  local_mocked_bindings(maihda_brms_predict_rows = function(object, newdata, scale, dots) {
    seen <<- ct28_quiet(brms::standata(object$model, newdata = newdata))
    rep(0, nrow(newdata))
  })
  predict_maihda(fit, newdata = ct28_data[ct28_rows, ])
  expect_lt(ct28_gap(seen$X, own$X[ct28_rows, ]), 1e-8)
  expect_lt(ct28_gap(seen$offsets, own$offsets[ct28_rows]), 1e-8)

  # brms has no levels of its own for a term. These rows are without a3, the smallest group, and
  # their mean ages are in another order than those of all rows.
  fit <- ct28_fit(cnt ~ relevel(factor(a), ref = names(which.min(table(a)))) + reorder(b, age) +
                    (1 | stratum), engine = "brms", family = "poisson", empty = TRUE)
  own <- ct28_quiet(brms::standata(fit$model))
  i <- which(ct28_data$a != "a3" & ct28_data$age > 60)
  expect_false(identical(levels(stats::reorder(ct28_data$b[i], ct28_data$age[i])),
                         levels(stats::reorder(ct28_data$b, ct28_data$age))))
  predict_maihda(fit, newdata = ct28_data[i, ])
  expect_identical(colnames(seen$X), colnames(own$X))
  expect_lt(ct28_gap(seen$X, own$X[i, ]), 1e-8)

  # The stratum predictions hand brms the rows the fit holds: without the three that lack `x`,
  # which the mean counted.
  fit <- ct28_fit(cnt ~ I((age - mean(age))^2) + x + (1 | stratum), engine = "brms",
                  family = "poisson", empty = TRUE)
  own <- ct28_quiet(brms::standata(fit$model))
  local_mocked_bindings(maihda_brms_linpred_draws = function(model, newdata, re_formula) {
    seen <<- ct28_quiet(brms::standata(model, newdata = newdata))
    matrix(0, 2, nrow(newdata))
  })
  strata <- data.frame(stratum = unique(fit$data$stratum), random_effect = 0,
                       lower_95 = 0, upper_95 = 0)
  maihda_stratum_predictions_brms(fit, list(stratum_estimates = strata))
  expect_lt(ct28_gap(seen$X, own$X), 1e-8)

  # The level-1 variance of one wave where the draws cannot be paired: every row is set to it.
  fit <- ct28_fit(cnt ~ I((wave - mean(wave))^2) + (1 | stratum), engine = "brms",
                  family = "poisson", empty = TRUE)
  local_mocked_bindings(maihda_brms_linpred_mean = function(model, newdata, re_formula) {
    seen <<- ct28_quiet(brms::standata(model, newdata = newdata))
    rep(0, nrow(newdata))
  })
  maihda_longitudinal_resid_at_brms(fit$model, NULL, "wave", 4, 0.3)
  expect_lt(ct28_gap(seen$X[, 2], (4 - mean(ct28_data$wave))^2), 1e-8)
})

test_that("a sampled brms growth model takes the constants of the fitted data", {
  # Compiles one Stan model, so OPT-IN. Every check is an identity on the fit's own draws,
  # which holds whether or not the short chain has converged.
  skip_on_cran()
  skip_if(Sys.getenv("MAIHDA_TEST_BRMS") != "true",
          "brms Stan tests are opt-in; set MAIHDA_TEST_BRMS=true to run them")
  skip_if_not_installed("brms")
  stream <- globalenv()$.Random.seed
  on.exit(assign(".Random.seed", stream, envir = globalenv()), add = TRUE)
  fit <- ct28_quiet(fit_maihda(n ~ wave + I((wave - mean(wave))^2) + (1 | a:b), ct28_growth,
                               id = "id", time = "wave", family = "poisson", engine = "brms",
                               chains = 1, iter = 400, refresh = 0, seed = 1))
  own <- as.numeric(ct28_quiet(predict_maihda(fit)))
  new <- ct28_quiet(predict_maihda(fit, newdata = ct28_growth[ct28_rows, ]))
  expect_lt(ct28_gap(new, own[ct28_rows]), 1e-8)

  draws <- as.matrix(fit$model)
  eta <- draws[, grep("^b_", colnames(draws))] %*%
    rbind(1, 0:4, (0:4 - mean(ct28_growth$wave))^2)
  expect_lt(ct28_gap(maihda_longitudinal_fixed_trajectory(fit, 0:4), colMeans(eta)), 1e-8)

  # The VPC of a wave: the stratum variance over it, the variance between people and the
  # Poisson level-1 variance at the marginal mean.
  variance <- function(group) {
    sd <- draws[, paste0("sd_", group, "__", c("Intercept", "wave"))]
    cov <- draws[, paste0("cor_", group, "__Intercept__wave")] * sd[, 1] * sd[, 2]
    cbind(sd[, 1]^2, 2 * cov, sd[, 2]^2) %*% rbind(1, 0:4, (0:4)^2)
  }
  strata <- variance("stratum")
  all <- strata + variance("id")
  vpc <- strata / (all + log1p(exp(-eta - all / 2)))
  expect_lt(ct28_gap(ct28_quiet(summary(fit))$longitudinal$vpc_t$estimate,
                     apply(vpc, 2, stats::median)), 1e-8)
})

test_that("a model without such a term is predicted from the fit itself", {
  fit <- ct28_fit(y ~ scale(age) + poly(pop, 2) + factor(age > 75, labels = c("no", "yes")) +
                    I(age / 10) + (1 | stratum))
  expect_identical(maihda_with_fitted_constants(fit$model, ct28_data[ct28_rows, ]), fit$model)
})
