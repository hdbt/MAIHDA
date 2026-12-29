# 2026-12-29: factor(land) or toupper(land) takes its levels from the rows it is evaluated on.
# Where the rows to predict lacked a level of the fit, brms stopped, or gave a row the
# coefficient of another level when a value was missing or unknown too; lme4 did so for a term
# that is text; the deviation panels of an lme4 fit drew no bars; and summary() of a count
# growth model with factor(wave), which sets every row to one wave, stopped. brms also makes a
# factor of a text or logical column, and factor(ifelse(land == "west", "a", land)) took its
# codes, for the rows of the fit too.
#
# The reference: a fitted row given as `newdata` has the prediction, and the row of the design,
# that the fit holds for it, whichever rows come with it. The data hold no random numbers, so
# this file leaves the stream the later test files read as it found it (see setup-seed.R).

# The fractional parts of i * k: spread evenly over (0, 1), without a visible pattern.
pf29_even <- function(i, k) 0.001 + 0.998 * ((i * k) %% 1)

pf29_data <- local({
  i <- seq_len(240)
  cell <- 1L + floor(12 * ((i * 0.6180340) %% 1)^1.3)
  d <- data.frame(a = paste0("a", (cell - 1L) %% 4L), b = paste0("b", (cell - 1L) %/% 4L),
                  age = round(20 + 60 * pf29_even(i, 0.5698403), 1),
                  code = 1L + floor(4 * pf29_even(i, 0.7320508)^1.4),
                  w = round(pf29_even(i, 0.2915026), 2))
  # Not in the order of the alphabet, and most rows in the north.
  d$land <- c("north", "south", "west", "isles")[d$code]
  d$landf <- factor(d$land)
  d$old <- d$age > 50
  eta <- 0.02 * (d$age - 50) + c(0, 2, -1, 4)[d$code] +
    c(-2, 1, 3, -3, 0.5, 2, -1, -2.5, 1.5, 2.5, -0.5, 0)[cell] / 2
  d$y <- eta + stats::qnorm(pf29_even(i, 0.7548777))
  d$cnt <- stats::qpois(pf29_even(i, 0.3166248), exp(0.5 + eta / 5))
  suppressMessages(make_strata(d, c("a", "b")))$data
})

pf29_quiet <- function(x) suppressWarnings(suppressMessages(x))
pf29_fit <- function(formula, ...) pf29_quiet(fit_maihda(formula, pf29_data, ...))
pf29_gap <- function(x, y) max(abs(as.numeric(x) - as.numeric(y)))

# Rows of the fit: without one land, for each land in turn, and one row alone.
pf29_first <- match(1:4, pf29_data$code)
pf29_sets <- c(lapply(1:4, function(i) c(pf29_first[-i], pf29_first[-i] + 30L)),
               as.list(pf29_first))
pf29_sets[1:4] <- lapply(1:4, function(i) {
  rows <- pf29_sets[[i]]
  rows[pf29_data$code[rows] != i]
})
# Three of the lands, and a row whose land is `value`, a missing one or one the fit lacks.
pf29_with <- function(value) {
  rows <- pf29_data[c(pf29_first[-2], 5L), ]
  rows$land[4] <- value
  rows$landf <- factor(rows$land)
  rows$old[4] <- if (is.na(value)) NA else TRUE
  rows$code[4] <- if (is.na(value)) NA else 9L
  rows
}

test_that("a term that needs certain rows of the fit is evaluated beside them", {
  # The values of a term on `rows` and those the fit holds.
  on_rows <- function(term, rows) {
    mf <- stats::model.frame(stats::as.formula(paste("~", term)), pf29_data)
    tt <- maihda_terms_for_rows(stats::terms(mf), rows, pf29_data, mf)
    list(new = stats::model.frame(tt, rows, na.action = stats::na.pass)[[1]], held = mf[[1]])
  }
  for (term in c("factor(code, labels = c('n', 's', 'w', 'i'))",
                 "relevel(factor(land), ref = 'north')", "relevel(landf, ref = 'north')",
                 "C(factor(land), contr.sum)", "factor(age > 50, labels = c('no', 'yes'))",
                 "I(100 * (relevel(factor(land), ref = 'west') == 'south') / max(age))",
                 "local({ w <- toupper(land); factor(w, labels = c('i', 'n', 's', 'w')) })")) {
    for (i in pf29_sets) {
      # The last term has a `w` of its own; the new rows lack the column of that name.
      value <- on_rows(term, droplevels(pf29_data[i, names(pf29_data) != "w"]))
      expect_equal(as.vector(value$new), as.vector(maihda_values_at(value$held, i)),
                   tolerance = 1e-10, info = paste(term, "| rows", toString(i)))
    }
  }

  # A level may be in rows alone that the fit left out, as here those without a `z`.
  data <- transform(pf29_data, z = ifelse(code == 3, NA, w))
  i <- pf29_sets[[3]]
  terms <- c("factor(code, labels = c('n', 's', 'w', 'i'))", "relevel(factor(land), 'west')")
  for (rest in c("+ z", "+ z + code + land")) {
    for (term in terms) {
      mf <- stats::model.frame(stats::as.formula(paste("~", term, rest)), data)
      tt <- maihda_terms_for_rows(stats::terms(mf), data[i, ], data, mf)
      expect_identical(as.character(stats::model.frame(tt, data[i, ])[[1]]),
                       as.character(mf[rownames(data)[i], 1]), info = paste(term, rest))
    }
  }
  # The rows of a fit need not have the names of the data: brms numbers those it kept anew
  # where the data are a tibble with weights.
  mf <- stats::model.frame(~ I((age - mean(age))^2) + age + z, data)
  tt <- maihda_terms_for_rows(stats::terms(mf), data[i, ], data, `rownames<-`(mf, NULL))
  expect_equal(stats::model.frame(tt, data[i, ])[[1]], mf[rownames(data)[i], 1])

  # A code the fit does not have got the label of the one that is lacking.
  term <- 'factor(code, labels = c("n", "s", "w", "i"))'
  expect_error(on_rows(term, pf29_with("east")), paste0("'", term, "'"), fixed = TRUE)
  expect_identical(as.character(on_rows(term, pf29_with(NA))$new), c("n", "w", "i", NA))
  # An unknown land moves the number of the others: here the west is 1, the isles 2.
  number <- quote(as.integer(relevel(factor(land), ref = "west")))
  beside <- maihda_call_beside_rows(number, pf29_data["land"], globalenv(), "number")
  expect_identical(eval(beside, pf29_data[pf29_first, ]), c(3L, 4L, 1L, 2L))
  expect_error(eval(beside, pf29_with("east")), "term.* 'number' for rows")
  # brms makes a factor of a text or logical column and writes zero__ for a missing value.
  expect_identical(eval(beside, list(land = factor(c("south", "zero__")))), c(4L, NA))
  held <- data.frame(land = c("b", NA, "a"), old = c(TRUE, NA, FALSE), age = c(1, NA, 2),
                     size = factor(c("s", NA, "l"), levels = c("s", "l")))
  handed <- list(land = factor(c("b", "zero__", "a")), old = factor(c("TRUE", "zero__", "FALSE")),
                 age = held$age, size = factor(c("s", "zero__", "l"), c("s", "l", "zero__")))
  expect_identical(maihda_columns_as_fitted(handed, held), as.list(held))
  held <- list(size = factor("zero__"))
  expect_identical(maihda_columns_as_fitted(held, held), held)
  frame <- data.frame(land = c("b", "a"), code = 1:2, value = c("b 1", "a 2"))
  value <- maihda_call_with_fitted_levels(quote(paste(land, code)), "value", frame)
  expect_identical(eval(value, list(land = factor(c("b", "zero__")), code = 1:2)),
                   factor(c("b 1", NA), levels = c("a 2", "b 1")))
  expect_error(eval(value, list(land = factor("b"), code = 2)), "'value' has a level .*: b 2")
  # A row that lacks a value has its level all the same where the term does not use that value.
  frame <- data.frame(land = c("b", "a"), old = c(TRUE, FALSE), value = c("yes", "a"))
  value <- maihda_call_with_fitted_levels(quote(ifelse(old, "yes", land)), "value", frame)
  expect_identical(eval(value, list(land = factor(c("zero__", "zero__")), old = c(TRUE, FALSE))),
                   factor(c("yes", NA), levels = c("a", "yes")))

  # An offset stays a call that a formula can hold, and stops where that needs other rows.
  term <- "offset(as.numeric(factor(code, labels = c('n', 's', 'w', 'i')) == 'w'))"
  mf <- stats::model.frame(stats::terms(stats::as.formula(paste("~", term))), pf29_data)
  expect_identical(maihda_terms_for_rows(stats::terms(mf), pf29_data[1:9, ], pf29_data, mf),
                   stats::terms(mf))
  for (rows in list(pf29_with("east"), pf29_data[pf29_first[-2], ])) {
    expect_error(on_rows(term, rows), "Cannot compute the formula term.* 'offset")
  }
})

test_that("lme4 predicts rows that lack a level of a term that is text", {
  skip_slow_test()
  fits <- list("toupper(land)" = pf29_fit(y ~ toupper(land) + age + (1 | stratum)),
               "substr(land, 1, 1)" = pf29_fit(cnt ~ substr(land, 1, 1) * age + (1 | stratum),
                                               family = "poisson"))
  for (term in names(fits)) {
    fit <- fits[[term]]
    own <- as.numeric(predict_maihda(fit))
    for (i in pf29_sets) {
      new <- predict_maihda(fit, newdata = pf29_data[i, ])
      expect_lt(pf29_gap(new, own[i]), 1e-8, label = paste(term, "| rows", toString(i)))
    }
    # With a row more, the number of levels was right again, and the others got a wrong one.
    new <- predict_maihda(fit, newdata = pf29_with(NA))
    expect_identical(is.na(as.numeric(new)), c(FALSE, FALSE, FALSE, TRUE))
    expect_lt(pf29_gap(new[1:3], own[pf29_first[-2]]), 1e-8)
    stopped <- tryCatch(predict_maihda(fit, newdata = pf29_with("east")), error = conditionMessage)
    expect_match(stopped, paste0("'", term, "' has a level"), fixed = TRUE)
  }

  # A random slope of such a term; a grouping factor may have a level the fit does not know.
  slope <- pf29_quiet(lme4::lmer(y ~ age + (0 + toupper(land) | stratum), pf29_data))
  own <- stats::predict(slope)
  for (i in pf29_sets) {
    new <- stats::predict(maihda_with_fitted_constants(slope, pf29_data[i, ]), pf29_data[i, ])
    expect_lt(pf29_gap(new, own[i]), 1e-8)
  }
  group <- pf29_quiet(lme4::lmer(y ~ land + (1 | toupper(land)) + (1 | stratum), pf29_data))
  expect_identical(maihda_with_fitted_constants(group, pf29_data[1:3, ]), group)
})

test_that("the deviation panels of an lme4 fit draw their bars for rows that lack a level", {
  skip_slow_test()
  old <- options(contrasts = c("contr.sum", "contr.poly"))
  on.exit(options(old), add = TRUE)
  data <- transform(pf29_data, up = factor(toupper(land)), codef = factor(code),
                    byage = stats::reorder(factor(land), age))
  bars <- function(term, rows) {
    fit <- pf29_quiet(fit_maihda(stats::reformulate(c(term, "age", "(1 | stratum)"), "y"), data))
    x <- as.data.frame(pf29_quiet(plot_prediction_deviation_panels(fit, data = rows))[[1]]$data)
    x[order(x$stratum), c("ci_lower", "ci_upper")]
  }
  # These rows lack the south, and their mean ages are in another order than those of all rows.
  rows <- data[data$land != "south" & data$age > 45, ]
  expect_false(identical(levels(stats::reorder(rows$land, rows$age)),
                         setdiff(levels(data$byage), "south")))
  for (term in list(c("factor(code)", "codef"), c("toupper(land)", "up"),
                    c("reorder(factor(land), age)", "byage"))) {
    bar <- bars(term[1], rows)
    expect_gt(nrow(bar), 5)
    expect_lt(pf29_gap(as.matrix(bar), as.matrix(bars(term[2], rows))), 1e-8, label = term[1])
  }
})

# 60 people of 12 strata over four waves, each in one land, whose code is an even number.
pf29_growth <- local({
  i <- seq_len(60)
  cell <- 1L + (i - 1L) %% 12L
  land <- 1L + floor(3 * pf29_even(i, 0.4142136)^1.3)
  d <- merge(data.frame(id = i, a = paste0("a", (cell - 1L) %% 4L),
                        b = paste0("b", (cell - 1L) %/% 4L),
                        land = c("north", "south", "west")[land], code = 2 * land,
                        u = stats::qnorm(pf29_even(i, 0.7548777)) / 3 +
                          c(-0.5, 0.2, 0.6, -0.7, 0.1, 0.5, -0.2, -0.6, 0.3, 0.6, -0.1, 0)[cell]),
             data.frame(wave = 0:3))
  d <- d[order(d$id, d$wave), ]
  eta <- 0.9 + c(0, 0.4, 0.3, 0.7)[d$wave + 1L] + 0.5 * (d$land == "south") + d$u
  d$n <- stats::qpois(pf29_even(seq_len(nrow(d)), 0.6180340), exp(eta))
  d$up <- factor(toupper(d$land))
  d
})
pf29_growth_fit <- function(formula, ...) {
  pf29_quiet(fit_maihda(formula, pf29_growth, id = "id", time = "wave", family = "poisson", ...))
}

test_that("the grids of an lme4 growth model have the levels of a factor or text term", {
  skip_slow_test()
  # Every row is set to one wave for the variance over time, and to one land for the trajectory.
  fit <- pf29_growth_fit(n ~ factor(wave) + toupper(land) + (1 | a:b), nAGQ = 0)
  # The same design, of columns that a row has by itself.
  same <- pf29_growth_fit(n ~ as.numeric(wave == 1) + as.numeric(wave == 2) +
                            as.numeric(wave == 3) + up + (1 | a:b), nAGQ = 0)
  vpc <- lapply(list(fit, same), function(x) pf29_quiet(summary(x))$longitudinal$vpc_t$estimate)
  expect_gt(min(vpc[[1]]), 0.001)
  expect_lt(pf29_gap(vpc[[1]], vpc[[2]]), 1e-8)
  expect_lt(pf29_gap(maihda_longitudinal_fixed_trajectory(fit, 0:3),
                     maihda_longitudinal_fixed_trajectory(same, 0:3)), 1e-8)
})

test_that("brms gets the levels of the fit for a term that is a factor or text", {
  skip_on_cran()
  skip_slow_test()
  skip_if_not_installed("brms")
  fit <- pf29_fit(y ~ factor(code) + ifelse(land == "west", "a", land) + paste("in", land) +
                    factor(!old) + ordered(landf, labels = c("i", "n", "s", "w")) + (1 | stratum),
                  engine = "brms", empty = TRUE)
  own <- pf29_quiet(brms::standata(fit$model))$X
  seen <- NULL
  local_mocked_bindings(maihda_brms_predict_rows = function(object, newdata, scale, dots) {
    seen <<- pf29_quiet(brms::standata(object$model, newdata = newdata))$X
    rep(0, nrow(newdata))
  })
  predict_maihda(fit)
  expect_lt(pf29_gap(seen, own), 1e-12)
  for (i in pf29_sets) {
    predict_maihda(fit, newdata = pf29_data[i, ])
    expect_identical(colnames(seen), colnames(own))
    expect_lt(pf29_gap(seen, own[i, ]), 1e-12, label = paste("rows", toString(i)))
  }
  # With a row more, brms had as many levels as the fit again, and that row got those of another.
  predict_maihda(fit, newdata = pf29_with(NA))
  expect_lt(pf29_gap(seen[1:3, ], own[pf29_first[-2], ]), 1e-12)
  expect_true(all(is.na(seen[4, -1])))
  # Here the code alone is one the fit does not have.
  expect_error(predict_maihda(fit, newdata = pf29_with("south")), "'factor(code)' has a level",
               fixed = TRUE)

  # So too on the grids of a growth model: every row set to one wave, and a profile that holds
  # a number at its mean unless a term has no level for that, as for the mean code here.
  growth <- pf29_growth_fit(n ~ factor(wave) + factor(code) + u + (1 | a:b), engine = "brms",
                            empty = TRUE)
  own <- pf29_quiet(brms::standata(growth$model))$X
  local_mocked_bindings(maihda_brms_linpred_mean = function(model, newdata, re_formula) {
    seen <<- pf29_quiet(brms::standata(model, newdata = newdata))$X
    rep(0, nrow(newdata))
  })
  maihda_longitudinal_resid_at_brms(growth$model, NULL, "wave", 2, 0.3)
  expect_equal(unname(seen[, 2:4]), matrix(c(0, 1, 0), nrow(own), 3, byrow = TRUE))
  expect_equal(unname(seen[, 5:6]), unname(own[, 5:6]))
  maihda_longitudinal_fixed_trajectory(growth, 0:3)
  expect_equal(unname(seen[, 2:4]), rbind(0, diag(3)))
  expect_identical(names(which.max(table(pf29_growth$code))), "2")
  expect_equal(unname(seen[, 5:7]), cbind(0, 0, rep(mean(pf29_growth$u), 4)))
})
