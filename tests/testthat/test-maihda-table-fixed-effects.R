# maihda_table(include_fixed = TRUE): the fixed effects of an analysis's models.
#
# The reference is a balanced design without random numbers. The J = 6 strata of sex
# (2 levels) x eth (3 levels) hold 10 rows each, N = 60, and y = stratum mean + 0.25 x + e:
# x takes the same values (mean 0) in every stratum, and e sums to zero within each and is
# orthogonal to x. REML then has a closed form. MSB is the between-stratum mean square, MSI
# the mean square of the stratum means' departures from the additive effects (2 df) and s2
# the residual mean square of the regression on x within strata (N - J - 1 df):
#   null      (Intercept)  mean of the stratum means        sqrt(MSB / N)         J - 1 df
#   adjusted  (Intercept)  additive mean of cell (f, a)     sqrt(4 MSI / N)       2 df
#             sexm         difference of the sex means      sqrt(4 MSI / N)       2 df
#             ethb, ethc   differences of the eth means     sqrt(6 MSI / N)       2 df
#   both      x            slope within strata              sqrt(s2 / sum(x^2))   N - J - 1 df
# Each interval is estimate -/+ t quantile x standard error.

mtf_means <- c(2.0, 3.1, 2.9, 3.4, 4.6, 6.0)

mtf_data <- function() {
  cells <- expand.grid(sex = c("f", "m"), eth = c("a", "b", "c"),
                       KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  x <- rep(c(-2, -1, 0, 1, 2), 2)
  e <- c(0.5, -0.5, 0.3, -0.3, 0, -0.5, 0.5, -0.3, 0.3, 0)
  do.call(rbind, lapply(1:6, function(j) {
    data.frame(cells[j, ], x = x, y = mtf_means[j] + 0.25 * x + e * (0.8 + 0.1 * j),
               row.names = NULL)
  }))
}

mtf_closed_form <- function(d, level = 0.95) {
  N <- nrow(d)
  m <- matrix(mtf_means, 2, 3)
  sex <- rowMeans(m)
  eth <- colMeans(m)
  grand <- mean(m)
  msb <- 10 * sum((m - grand)^2) / 5
  msi <- 10 * sum((m - outer(sex, eth, "+") + grand)^2) / 2
  w <- d$y - stats::ave(d$y, d$sex, d$eth)
  slope <- sum(w * d$x) / sum(d$x^2)
  s2 <- sum((w - slope * d$x)^2) / (N - 7)
  out <- data.frame(
    model = rep(c("null", "adjusted"), c(2, 5)),
    term = c("(Intercept)", "x", "(Intercept)", "x", "sexm", "ethb", "ethc"),
    estimate = c(grand, slope, sex[1] + eth[1] - grand, slope, sex[2] - sex[1],
                 eth[2] - eth[1], eth[3] - eth[1]),
    std.error = sqrt(c(msb / N, s2 / sum(d$x^2), 4 * msi / N, s2 / sum(d$x^2), 4 * msi / N,
                       6 * msi / N, 6 * msi / N)),
    df = c(5, N - 7, 2, N - 7, 2, 2, 2))
  half <- stats::qt((1 + level) / 2, out$df) * out$std.error
  out$statistic <- out$estimate / out$std.error
  out$p.value <- 2 * stats::pt(-abs(out$statistic), out$df)
  out$conf.low <- out$estimate - half
  out$conf.high <- out$estimate + half
  out
}

mtf_analysis <- function(...) {
  suppressMessages(maihda(y ~ x + sex + eth + (1 | sex:eth), data = mtf_data(), ...))
}

mtf_tidy_columns <- c("term", "estimate", "std.error", "statistic", "df", "p.value",
                      "conf.low", "conf.high")

# The rows of one model, as tidy() returns them.
mtf_rows <- function(tab, model) {
  fe <- tab$fixed_effects
  out <- fe[fe$model == model, mtf_tidy_columns]
  rownames(out) <- NULL
  out
}

mtf_expect_tidy <- function(x, ...) {
  tab <- maihda_table(x, include_fixed = TRUE, ...)
  expect_identical(names(tab$fixed_effects),
                   c("model", mtf_tidy_columns, "conf.level", "conf.method"))
  expect_identical(unique(tab$fixed_effects$model), c("null", "adjusted"))
  for (k in c("null", "adjusted")) {
    expect_identical(mtf_rows(tab, k),
                     as.data.frame(tidy(x, component = "fixed", which = k)))
  }
  invisible(tab)
}

# The printed fixed-effects block: its lines up to the next blank one, with runs of spaces
# as one space.
mtf_block <- function(tab, ...) {
  out <- utils::capture.output(print(tab, ...))
  from <- which(out == "Fixed effects:")
  if (length(from) != 1L) return(character(0))
  to <- which(out == "" & seq_along(out) > from)[1] - 1L
  gsub(" +", " ", trimws(out[from:to]))
}

# Evaluates `expr` under a seed and leaves R's random stream as it was.
mtf_with_seed <- function(seed, expr) {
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

test_that("the fixed effects of both models match the closed form of a balanced design", {
  for (level in c(0.95, 0.80)) {
    fe <- maihda_table(mtf_analysis(conf_level = level), include_fixed = TRUE)$fixed_effects
    ref <- mtf_closed_form(mtf_data(), level)
    expect_s3_class(fe, "data.frame", exact = TRUE)
    # The covariate stays in the null model; the dimensions enter the adjusted one.
    expect_identical(fe[c("model", "term")], ref[c("model", "term")])
    expect_lt(max(abs(fe$estimate - ref$estimate)), 1e-6)
    expect_identical(fe$df, ref$df)
    for (k in c("std.error", "statistic", "p.value", "conf.low", "conf.high")) {
      expect_lt(max(abs(fe[[k]] / ref[[k]] - 1)), 1e-3)
    }
    expect_identical(fe$conf.level, rep(level, 7))
    expect_identical(fe$conf.method, rep("Wald", 7))
  }
})

test_that("print() sets the models side by side, and digits changes the display only", {
  a <- mtf_analysis()
  tab <- maihda_table(a, digits = 2, include_fixed = TRUE)
  expect_identical(mtf_block(tab), c(
    "Fixed effects:",
    "Term Null (Model 1) Adjusted (Model 2)",
    "(Intercept) 3.67 [2.18, 5.16] 2.05 [0.91, 3.19]",
    "x 0.25 [0.17, 0.33] 0.25 [0.17, 0.33]",
    "sexm 1.00 [-0.14, 2.14]",
    "ethb 0.60 [-0.79, 1.99]",
    "ethc 2.75 [1.36, 4.14]",
    "95% Wald intervals."))
  # A coefficient the null model does not have stands under the adjusted model.
  out <- utils::capture.output(print(tab))
  head <- grep("Term +Null", out, value = TRUE)
  sex <- grep("^ +sexm ", out, value = TRUE)
  expect_identical(nchar(sex), nchar(head))
  expect_match(substr(sex, 1, regexpr(" *Adjusted", head) - 1), "^ +sexm +$")
  # The rows are matched by name: a covariate written after the dimensions keeps its row.
  b <- suppressMessages(maihda(y ~ sex + eth + x + (1 | sex:eth), data = mtf_data()))
  expect_identical(mtf_block(maihda_table(b, digits = 2, include_fixed = TRUE)),
                   mtf_block(tab))

  fine <- maihda_table(a, digits = 5, include_fixed = TRUE)
  expect_identical(fine$fixed_effects, tab$fixed_effects)
  expect_match(mtf_block(fine)[5], "sexm 1.00000 [", fixed = TRUE)
  expect_identical(mtf_block(tab, digits = 5), mtf_block(fine))
  # The block stands between the model results and the ranked strata.
  at <- vapply(c("^Model results:", "^Fixed effects:", "^Strata ranked by"),
               function(p) grep(p, out), integer(1))
  expect_false(is.unsorted(at, strictly = TRUE))
})

test_that("coefficients of one model that share a name have a row each", {
  # As q12 would, for level 2 of a factor q1 and for a covariate q12: the name does not say
  # which of the two the null model's coefficient belongs to.
  a <- mtf_analysis()
  a$summary$fixed_effects$term <- c("(Intercept)", "q12")
  a$summary_adjusted$fixed_effects$term <- c("(Intercept)", "q12", "q12", "q13", "sexm")
  expect_identical(mtf_block(maihda_table(a, digits = 2, include_fixed = TRUE)), c(
    "Fixed effects:",
    "Term Null (Model 1) Adjusted (Model 2)",
    "(Intercept) 3.67 [2.18, 5.16] 2.05 [0.91, 3.19]",
    "q12 0.25 [0.17, 0.33]",
    "q12 0.25 [0.17, 0.33]",
    "q12 1.00 [-0.14, 2.14]",
    "q13 0.60 [-0.79, 1.99]",
    "sexm 2.75 [1.36, 4.14]",
    "95% Wald intervals."))
})

test_that("a growth analysis has both models, though its results table shows one", {
  a <- mtf_analysis()
  both <- maihda_table(a, include_fixed = TRUE)
  a$mode <- "longitudinal"
  tab <- maihda_table(a, include_fixed = TRUE)
  expect_identical(tab$model_keys, "estimate")
  expect_identical(tab$fixed_effects, both$fixed_effects)
  expect_identical(mtf_block(tab), mtf_block(both))
})

test_that("without include_fixed the table has no fixed effects, and nothing else differs", {
  a <- mtf_analysis()
  plain <- maihda_table(a)
  tab <- maihda_table(a, include_fixed = TRUE)
  expect_false(any(grepl("^fixed", names(plain))))
  expect_identical(maihda_table(a, include_fixed = FALSE)[names(plain) != "call"],
                   plain[names(plain) != "call"])
  expect_identical(setdiff(names(tab), names(plain)),
                   c("fixed_effects", "fixed_models", "fixed_note"))
  shared <- setdiff(names(plain), "call")
  expect_identical(unclass(tab)[shared], unclass(plain)[shared])
  expect_identical(mtf_block(plain), character(0))
  out <- utils::capture.output(print(tab))
  from <- which(out == "Fixed effects:")
  block <- from:(which(out == "" & seq_along(out) > from)[1])
  expect_identical(out[-block], utils::capture.output(print(plain)))

  # `which` picks the model the strata are ranked by, not the fixed effects.
  by_null <- maihda_table(a, which = "null", include_fixed = TRUE)
  expect_identical(by_null$ranked_by, "null")
  expect_identical(by_null$fixed_effects, tab$fixed_effects)

  # Unnamed arguments after `digits` go to summary(): bootstrap, n_boot, conf_level.
  m <- a$model
  by_place <- maihda_table(m, 10L, "response", "adjusted", 3, FALSE, 1000, 0.8)
  expect_false("fixed_effects" %in% names(by_place))
  expect_identical(by_place$models, maihda_table(m, conf_level = 0.8)$models)
  expect_false(identical(by_place$models, maihda_table(m)$models))
})

# Outcomes for the other families, on four copies of the balanced data. u runs through
# (0, 1) without order, so the outcome varies within every stratum.
mtf_outcomes <- function() {
  d <- mtf_data()[rep(1:60, 4), ]
  rownames(d) <- NULL
  u <- ((seq_len(nrow(d)) * 37) %% 101 + 0.5) / 101
  latent <- 0.7 * (d$y - 3.7) + stats::qlogis(u)
  d$yb <- as.integer(latent > 0)
  d$yo <- cut(latent, c(-Inf, -1, 0.5, Inf), labels = c("low", "mid", "high"),
              ordered_result = TRUE)
  d$w <- rep(c(0.5, 1, 1.5), length.out = nrow(d))
  d
}

test_that("a logistic analysis has tidy()'s log-odds, and the note names the scale", {
  skip_on_cran()
  a <- suppressMessages(maihda(yb ~ x + (1 | sex:eth), data = mtf_outcomes(),
                               family = "binomial"))
  tab <- mtf_expect_tidy(a)
  expect_identical(utils::tail(mtf_block(tab), 1),
                   "95% Wald intervals, on the log-odds scale.")
  # The rows against glmer itself: a normal reference, no degrees of freedom.
  b <- lme4::fixef(a$model_adjusted$model)
  se <- sqrt(diag(as.matrix(stats::vcov(a$model_adjusted$model))))
  adj <- mtf_rows(tab, "adjusted")
  expect_identical(adj$term, names(b))
  expect_equal(adj$conf.high, unname(b + stats::qnorm(0.975) * se), tolerance = 1e-12)
  expect_true(all(is.na(adj$df)))
})

test_that("an ordinal fit's cut points stay in summary(), and its null may have no row", {
  skip_on_cran()
  skip_if_not_installed("ordinal")
  d <- mtf_outcomes()
  a <- suppressWarnings(suppressMessages(
    maihda(yo ~ x + (1 | sex:eth), data = d, engine = "ordinal")))
  tab <- mtf_expect_tidy(a)
  expect_false(any(a$summary$thresholds$term %in% tab$fixed_effects$term))
  note <- paste("95% Wald intervals, on the log-odds scale. The cut points, in place of an",
                "intercept, are in summary()$thresholds.")
  expect_identical(tab$fixed_note, note)
  # The note is wrapped to the width of a console.
  expect_lt(max(nchar(mtf_block(tab))), 80)

  # Without a covariate the null model has cut points only.
  a0 <- suppressWarnings(suppressMessages(
    maihda(yo ~ 1 + (1 | sex:eth), data = d, engine = "ordinal")))
  tab0 <- maihda_table(a0, include_fixed = TRUE)
  expect_identical(unique(tab0$fixed_effects$model), "adjusted")
  expect_identical(tab0$fixed_models,
                   c(null = "Null (Model 1)", adjusted = "Adjusted (Model 2)"))
  expect_identical(mtf_block(tab0)[2], "Term Null (Model 1) Adjusted (Model 2)")

  # The null model by itself has no fixed effect to show.
  one <- maihda_table(a0$model, include_fixed = TRUE)
  expect_identical(dim(one$fixed_effects), c(0L, 11L))
  expect_type(one$fixed_effects$model, "character")
  expect_identical(one$fixed_note,
                   paste("The model has no coefficients. The cut points, in place of an",
                         "intercept, are in summary()$thresholds."))
  expect_identical(paste(mtf_block(one)[-1], collapse = " "), one$fixed_note)
})

test_that("a WeMix model carries its robust standard errors", {
  skip_on_cran()
  skip_if_not_installed("WeMix")
  m <- suppressWarnings(suppressMessages(
    fit_maihda(y ~ x + (1 | sex:eth), data = mtf_outcomes(), engine = "wemix",
               sampling_weights = "w")))
  tab <- maihda_table(m, include_fixed = TRUE)
  expect_equal(mtf_rows(tab, "single")$std.error,
               unname(as.numeric(m$model$SE[names(m$model$coef)])), tolerance = 1e-12)
  expect_identical(unique(tab$fixed_effects$conf.method), "Wald")
})

test_that("an analysis or fit with one model is named by what it is", {
  cc <- suppressWarnings(suppressMessages(
    maihda(y ~ x + (1 | sex:eth), data = mtf_data(), decomposition = "crossed-dimensions")))
  tab <- maihda_table(cc, include_fixed = TRUE)
  expect_identical(tab$fixed_effects$model, rep("crossed-dimensions", 2))
  expect_identical(mtf_rows(tab, "crossed-dimensions"),
                   as.data.frame(tidy(cc, component = "fixed")))
  expect_identical(mtf_block(tab)[2], "Term Crossed-dimensions")

  m <- mtf_analysis()$model_adjusted
  tab <- maihda_table(m, include_fixed = TRUE)
  expect_identical(tab$fixed_effects$model, rep("single", 5))
  expect_identical(mtf_rows(tab, "single"), as.data.frame(tidy(m, component = "fixed")))
  expect_identical(mtf_block(tab)[2], "Term Estimate")

  # An analysis whose adjusted summary is missing still says that it shows the null model.
  a <- mtf_analysis()
  a["summary_adjusted"] <- list(NULL)
  a["model_adjusted"] <- list(NULL)
  expect_identical(unique(maihda_table(a, include_fixed = TRUE)$fixed_effects$model), "null")
})

test_that("a bootstrap reference is named, from the summary the table was built from", {
  skip_on_cran()
  m <- mtf_analysis()$model
  args <- list(m, df_method = "bootstrap", n_boot = 20)
  s <- mtf_with_seed(78, suppressWarnings(do.call(summary, args)))
  tab <- mtf_with_seed(78, suppressWarnings(
    do.call(maihda_table, c(args, include_fixed = TRUE))))
  expect_identical(mtf_rows(tab, "single"), as.data.frame(tidy(s, component = "fixed")))
  # The intercept has no null model to simulate from, so it has no interval.
  expect_identical(tab$fixed_effects$conf.method, c(NA, "parametric bootstrap"))
  expect_identical(tab$fixed_note,
                   "95% parametric bootstrap intervals. The intercept has none.")
  expect_match(mtf_block(tab)[3], "^\\(Intercept\\) 3\\.667$")
})

test_that("brms summaries give posterior credible intervals, at the summary's level", {
  a <- mtf_analysis()
  # As summary() stores a brms fit: the matrix of brms::fixef(), quantiles at the level.
  brms_like <- function(s, term) {
    s$engine <- "brms"
    s$conf_level <- 0.9
    s$fixed_effects <- cbind(Estimate = seq_along(term), Est.Error = 0.5,
                             Q5 = seq_along(term) - 1, Q95 = seq_along(term) + 2)
    rownames(s$fixed_effects) <- term
    s
  }
  a$summary <- brms_like(a$summary, c("Intercept", "x"))
  a$summary_adjusted <- brms_like(a$summary_adjusted, c("Intercept", "x", "sexm"))
  tab <- maihda_table(a, digits = 1, include_fixed = TRUE)
  fe <- tab$fixed_effects
  expect_identical(fe$estimate, as.numeric(c(1:2, 1:3)))
  expect_identical(fe$conf.low, c(0, 1, 0, 1, 2))
  expect_identical(fe$conf.high, c(3, 4, 3, 4, 5))
  expect_true(all(is.na(fe[c("statistic", "df", "p.value")])))
  expect_identical(fe$conf.level, rep(0.9, 5))
  expect_identical(fe$conf.method, rep("posterior credible", 5))
  expect_identical(mtf_block(tab)[c(3, 6)],
                   c("Intercept 1.0 [0.0, 3.0] 1.0 [0.0, 3.0]",
                     "90% posterior credible intervals."))
})

test_that("an unavailable interval stays NA and has no kind", {
  a <- mtf_analysis()
  gone <- c("se", "statistic", "p_value", "lower", "upper")
  a$summary_adjusted$fixed_effects[3, gone] <- NA
  tab <- maihda_table(a, digits = 2, include_fixed = TRUE)
  fe <- tab$fixed_effects
  row <- fe[fe$model == "adjusted" & fe$term == "sexm", ]
  expect_true(all(is.na(row[c("std.error", "conf.low", "conf.high", "conf.method")])))
  expect_equal(row$estimate, 1, tolerance = 1e-6)
  expect_identical(fe$conf.method[-5], rep("Wald", 6))
  expect_identical(mtf_block(tab)[5], "sexm 1.00")

  # No interval at all.
  a$summary$fixed_effects[, gone] <- NA
  a$summary_adjusted$fixed_effects[, gone] <- NA
  expect_identical(maihda_table(a, include_fixed = TRUE)$fixed_note, "No intervals.")
})

test_that("a summary that stores estimates and standard errors only is read at 95%", {
  a <- mtf_analysis()
  for (k in c("summary", "summary_adjusted")) {
    a[[k]]$conf_level <- NULL
    a[[k]]$df_method <- NULL
    a[[k]]$fixed_effects <- a[[k]]$fixed_effects[c("term", "estimate", "se")]
  }
  fe <- maihda_table(a, include_fixed = TRUE)$fixed_effects
  expect_equal(fe$conf.high, fe$estimate + stats::qnorm(0.975) * fe$std.error,
               tolerance = 1e-12)
  expect_identical(fe$conf.level, rep(0.95, 7))
  expect_identical(fe$conf.method, rep("Wald", 7))
})

test_that("the note names the link scale and an unreliable bootstrap", {
  s <- list(null = mtf_analysis()$summary)
  fe <- maihda_table_fixed_effects(s)
  note <- function(link) maihda_table_fixed_note(fe, s, link)
  expect_identical(note("identity"), "95% Wald intervals.")
  expect_identical(note(NA_character_), "95% Wald intervals.")
  expect_identical(note("logit"), "95% Wald intervals, on the log-odds scale.")
  expect_identical(note("log"), "95% Wald intervals, on the log scale.")
  expect_identical(note("probit"), "95% Wald intervals, on the probit scale.")
  expect_identical(note("cloglog"),
                   "95% Wald intervals, on the complementary log-log scale.")
  attr(s$null$fixed_effects, "interval_reliable") <- FALSE
  expect_identical(note("identity"),
                   paste("95% Wald intervals. More than half of the refits did not",
                         "converge: treat the intervals as indicative only."))

  # A bootstrapped model without an intercept has no intercept to excuse.
  s <- list(single = mtf_analysis()$summary)
  s$single$df_method <- "bootstrap"
  s$single$fixed_effects <- s$single$fixed_effects[2, ]
  fe <- maihda_table_fixed_effects(s)
  expect_identical(note("identity"), "95% parametric bootstrap intervals.")
})

test_that("include_fixed must be TRUE or FALSE", {
  a <- mtf_analysis()
  for (bad in list(NA, "yes", 1, c(TRUE, FALSE), NULL)) {
    expect_error(maihda_table(a, include_fixed = bad),
                 "'include_fixed' must be TRUE or FALSE", fixed = TRUE)
  }
})
