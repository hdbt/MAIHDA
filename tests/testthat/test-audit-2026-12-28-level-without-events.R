# 2026-12-28 (packet 2026-12-28-level-without-events): summary() names the factor levels
# that leave a coefficient without a finite estimate.
#
# Where no row of a level has the event, the likelihood keeps rising as the coefficient goes
# to minus infinity. lme4 stops somewhere, with a standard error in the thousands, so a level
# with 0 of 160 events against 58 to 78 of 160 elsewhere had a p-value of 0.99, and nothing
# said which level it was. Per the user: a warning that names the level; the numbers stay.
#
# No block draws a random number: the first k rows of each stratum have the event. No block
# asserts where an optimiser stopped: that differs between machines.

# 2 x 3 strata of 20 rows. `k`: the rows with the event in the two strata of North, South and
# West. The last four rows of every stratum, group "c", have none.
lwe_data <- function(k = c(5, 11, 4, 12, 0, 0)) {
  d <- expand.grid(gender = c("f", "m"), region = c("North", "South", "West"),
                   stringsAsFactors = TRUE)[rep(1:6, each = 20), ]
  i <- rep(1:20, 6)
  d$ill <- as.integer(i <= rep(k, each = 20))
  d$group <- factor(ifelse(i > 16, "c", ifelse(i %% 2 == 0, "b", "a")))
  d$age <- 30 + (i * 7) %% 40
  rownames(d) <- NULL
  d
}

# The value of `expr`, the warnings that name a level, and the other warnings.
lwe_run <- function(expr) {
  named <- other <- character(0)
  value <- withCallingHandlers(expr, warning = function(w) {
    if (inherits(w, "maihda_separation_warning")) {
      named <<- c(named, conditionMessage(w))
    } else {
      other <<- c(other, conditionMessage(w))
    }
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage"))
  list(value = value, named = named, other = other)
}
lwe_fit <- function(...) lwe_run(fit_maihda(...))$value

# The reference: a coefficient the data determine has the standard error glm.fit() gives it
# after 12 iterations after 18 too, one without a finite estimate has 20 times that.
lwe_open <- function(X, y, family) {
  stopifnot(qr(X)$rank == ncol(X))
  se <- lapply(c(12, 18), function(k) {
    fit <- suppressWarnings(stats::glm.fit(X, y, family = family,
                                           control = list(epsilon = 1e-300, maxit = k)))
    out <- numeric(ncol(X))
    out[fit$qr$pivot] <- sqrt(rowSums(backsolve(qr.R(fit$qr), diag(ncol(X)))^2))
    out
  })
  colnames(X)[se[[2]] > 1.5 * se[[1]]]
}

test_that("the levels and their coefficients are those of a reference, under any coding", {
  d <- lwe_data()
  d$ill[d$region != "West" & d$group == "c" & d$gender == "m"] <- 1L
  d$female <- as.numeric(d$gender == "f")
  d$centred <- d$female - 0.35
  d$west <- d$region == "West"
  d$code <- as.integer(d$region)
  d$income <- d$age * 1e6
  d$age_c <- d$age - mean(d$age)
  d$reg_w <- stats::relevel(d$region, "West")
  d$reg_o <- factor(d$region, ordered = TRUE)
  d$reg_s <- d$reg_h <- d$region
  stats::contrasts(d$reg_s) <- "contr.sum"
  stats::contrasts(d$reg_h) <- "contr.helmert"

  none <- d$ill
  every <- ifelse(d$region == "West", 1L, d$ill)
  women <- ifelse(d$gender == "f", 0L, d$ill)
  # The women of the West only, and the men of the West as those of the North.
  cell <- none
  cell[d$region == "West" & d$gender == "m"] <- none[d$region == "North" & d$gender == "m"]
  two <- ifelse(d$region == "South" & d$ill == 0, 1L, d$ill)
  two[d$region == "South"] <- 1L
  one <- none
  one[which(d$region == "West")[1]] <- 1L
  counts <- none * (1L + d$age %% 3)
  ones <- ifelse(d$region == "West", 1L, counts)
  # Group c has no events either, so the cell lies partly inside a level that is named.
  both <- ifelse(d$group == "c", 0L, cell)
  # West the reference level, beside a level of three rows.
  few <- as.character(d$region)
  few[d$region == "South" & d$gender == "m"][11:13] <- "few"
  d$few <- stats::relevel(factor(few), "West")
  # A covariate that varies 60 times as much in the West as elsewhere.
  even <- as.integer(rep(1:20, 6) <= rep(c(6, 12, 4, 12, 0, 0), each = 20))
  d$dose <- rep(c(-1, 1), 60) * ifelse(d$west, 60, 1)
  # The column of `reach` moves the rows of the West together, all but one of 160.
  wide <- d[rep(seq_len(nrow(d)), 4), ]
  wide$reach <- ifelse(wide$west, 10, wide$age / 10)
  wide$reach[which(wide$west)[1]] <- -0.1

  west <- "region = West"
  cases <- list(
    list(~ gender + region, none, west),
    list(~ gender + region, every, west),
    list(~ reg_w + age, none, "reg_w = West", reference = TRUE),
    list(~ reg_w + gender, every, "reg_w = West", reference = TRUE),
    list(~ gender + reg_o, none, "reg_o = West"),
    list(~ gender + reg_s + age, none, "reg_s = West"),
    list(~ reg_h, none, "reg_h = West"),
    list(~ 0 + region + gender, none, west),
    list(~ west + gender, none, "west = TRUE"),
    list(~ gender + factor(code), none, "factor(code) = 3"),
    list(~ region * age, none, west),
    list(~ region * income, none, west),
    list(~ age + gender:region + region:age, none, west),
    list(~ gender * region, none, west),
    list(~ female + age, women, "female = 1"),
    list(~ centred + age, women, "centred = 0.65"),
    list(~ gender * region, cell, "gender = f & region = West"),
    list(~ group + gender * region, both, c("group = c", "gender = f & region = West")),
    list(~ gender * reg_w, cell, "gender = f & reg_w = West"),
    list(~ age + gender:reg_s, cell, "gender = f & reg_s = West"),
    list(~ region + gender, two, c(west, "region = South")),
    # The column of West is redundant beside `west`: West does not become the reference.
    list(~ west + region, none, c("west = TRUE", west)),
    list(~ gender + region, counts, west, family = stats::poisson()),
    list(~ few, none, "few = West", reference = TRUE),
    list(~ region + dose, even, west),
    # Nothing to name: one event in the level, a cell and a level the model has no coefficient
    # of their own for, a number with three values, counts that are all one, no factor with a
    # level that is alike throughout, rows that no coefficient moves the same way.
    list(~ gender + region, one, NULL),
    list(~ gender + region, cell, NULL),
    list(~ age_c + region:age_c, none, NULL),
    list(~ gender + code, none, NULL),
    list(~ gender + region, ones, NULL, family = stats::poisson()),
    list(~ gender + age, none, NULL),
    list(~ west:reach, rep(none, 4), NULL, data = wide))
  for (case in cases) {
    y <- case[[2]]
    family <- if (is.null(case$family)) stats::binomial() else case$family
    frame <- stats::model.frame(case[[1]], if (is.null(case$data)) d else case$data)
    X <- stats::model.matrix(case[[1]], frame)
    # A redundant column is dropped, as lme4 drops it.
    kept <- sort(qr(X)$pivot[seq_len(qr(X)$rank)])
    assign <- attr(X, "assign")[kept]
    X <- X[, kept, drop = FALSE]
    found <- maihda_find_separation(frame, attr(frame, "terms"), X, assign, low = y == 0,
                                    high = if (family$family == "poisson") y < 0 else y == 1)
    label <- paste(c(deparse(case[[1]]), case[[3]]), collapse = ", ")
    expect_identical(sort(as.character(found$levels$level)), sort(as.character(case[[3]])),
                     info = label)
    expect_identical(colnames(X)[found$coef], lwe_open(X, y, family), info = label)
    if (!is.null(found)) {
      expect_identical(found$levels$reference, rep(isTRUE(case$reference), length(case[[3]])),
                       info = label)
    }
  }

  # What it says about them.
  frame <- stats::model.frame(~ region + gender, d)
  X <- stats::model.matrix(~ region + gender, frame)
  found <- maihda_find_separation(frame, attr(frame, "terms"), X, attr(X, "assign"),
                                  low = two == 0, high = two == 1)
  expect_identical(found$levels[order(found$levels$level), "outcome"], c("high", "low"))
  expect_identical(found$levels$n_rows, c(40L, 40L))
})

test_that("a level is what a factor, a text, a logical or a two-valued number has", {
  expect_identical(maihda_row_levels(factor(c("b", "a"), levels = c("b", "a", "c")))$label,
                   c("b", "a", "c"))
  expect_identical(maihda_row_levels(c("x", "y", "x")),
                   list(code = c(1L, 2L, 1L), label = c("x", "y")))
  expect_identical(maihda_row_levels(c(TRUE, FALSE))$label, c("FALSE", "TRUE"))
  expect_identical(maihda_row_levels(c(1, 0, 1)), list(code = c(2L, 1L, 2L), label = c("0", "1")))
  expect_null(maihda_row_levels(c(1, 2, 3)))
  expect_null(maihda_row_levels(rep(1, 3)))
  expect_null(maihda_row_levels(stats::poly(1:4, 2)))
  expect_null(maihda_row_levels(as.Date(c("2020-01-01", "2020-01-02"))))
})

lwe_both <- paste("The levels group = c (24 rows) and region = West (40 rows) have no events,",
                  "so the coefficients groupc and regionWest have no finite estimates: their",
                  "standard errors, p-values and intervals mean nothing.")
lwe_help <- "See \"Levels without events\" in ?summary.maihda_model."
# What print() shows, on one line.
lwe_flat <- function(x) {
  gsub("\\s+", " ", paste(utils::capture.output(print(x)), collapse = " "))
}

test_that("summary() warns once and leaves the numbers; what shows no coefficients is silent", {
  m <- lwe_fit(ill ~ group + gender + region + (1 | gender:region), lwe_data(),
               family = "binomial")
  s <- lwe_run(summary(m))
  expect_identical(s$named, paste(lwe_both, lwe_help))
  expect_false(any(grepl("could not be computed", s$other, fixed = TRUE)))
  s <- s$value
  expect_identical(s$separation$terms, c("groupc", "regionWest"))
  expect_identical(s$separation$levels,
                   data.frame(level = c("group = c", "region = West"), outcome = "no events",
                              n_rows = c(24L, 40L), reference = FALSE))
  fe <- s$fixed_effects
  expect_identical(fe$estimate, unname(lme4::fixef(m$model)))
  expect_equal(fe$p_value, 2 * stats::pnorm(-abs(fe$estimate / fe$se)))
  expect_match(lwe_flat(s), paste(lwe_both, lwe_help), fixed = TRUE)

  shown <- list(fixed = lwe_run(tidy(m, component = "fixed")),
                table = lwe_run(maihda_table(m, include_fixed = TRUE)))
  for (what in names(shown)) {
    expect_identical(shown[[what]]$named, paste(lwe_both, lwe_help), info = what)
  }
  expect_true(endsWith(shown$table$value$fixed_note, lwe_both))
  silent <- list(strata = lwe_run(tidy(m)), glance = lwe_run(glance(m)),
                 variance = lwe_run(tidy(m, component = "variance")),
                 compare = lwe_run(compare_maihda(m, m)),
                 interactions = lwe_run(maihda_interactions(m)),
                 plot = lwe_run(plot(m, type = "vpc")))
  for (what in names(silent)) {
    expect_identical(silent[[what]]$named, character(0), info = what)
  }

  # A call written in place of the model still warns: only the summary() inside is silent.
  nested <- lwe_run(maihda_interactions({
    maihda_warn_separation(s$separation)
    m
  }))
  expect_identical(nested$named, paste(lwe_both, lwe_help))
  kept <- lwe_run(maihda_without_separation_warning({
    maihda_warn_separation(s$separation)
    warning("another one")
  }))
  expect_identical(kept[c("named", "other")], list(named = character(0), other = "another one"))

  # summary() returns whatever becomes of the check.
  testthat::local_mocked_bindings(maihda_separation = function(...) stop("no design"))
  failed <- lwe_run(summary(m))
  expect_identical(failed$value$fixed_effects, fe)
  expect_null(failed$value$separation)
  expect_match(failed$other, "levels without events could not be computed", fixed = TRUE,
               all = FALSE)
})

test_that("maihda() warns once for its two models", {
  skip_slow_test()
  a <- lwe_run(maihda(ill ~ group + (1 | gender:region), data = lwe_data(),
                      family = "binomial"))
  expect_identical(a$named, paste(lwe_both, lwe_help))
  a <- a$value
  # Both models have the covariate's level, only the adjusted model the dimension's.
  expect_identical(a$summary$separation$terms, "groupc")
  expect_identical(a$summary_adjusted$separation$terms, c("groupc", "regionWest"))
  expect_match(lwe_flat(a$summary), "The level group = c (24 rows) has no events", fixed = TRUE)
  expect_match(lwe_flat(a$summary_adjusted), lwe_both, fixed = TRUE)
  # The results table is laid out from the stored summaries: a note, and no second warning.
  table <- lwe_run(maihda_table(a, include_fixed = TRUE))
  expect_identical(table$named, character(0))
  expect_match(table$value$fixed_note, lwe_both, fixed = TRUE)
  expect_match(lwe_flat(table$value), lwe_both, fixed = TRUE)
})

test_that("maihda() names a level once whatever the design", {
  skip_slow_test()
  # Every summary() finds a level here, so what is counted is the summaries that say so.
  found <- list(levels = data.frame(level = "region = West", outcome = "no events",
                                    n_rows = 40L, reference = FALSE), terms = "regionWest")
  testthat::local_mocked_bindings(maihda_separation = function(...) found)
  d <- lwe_data()
  i <- seq_len(nrow(d))
  d$score <- d$ill + (i * 7) %% 11 / 5 + as.integer(d$region) * as.integer(d$gender) / 3
  d$site <- rep(letters[1:4], length.out = nrow(d))
  waves <- do.call(rbind, lapply(0:2, function(t) {
    transform(d, id = i, wave = t,
              score = score + t * (0.3 + as.integer(gender) / 5 + (i * 13) %% 7 / 9) +
                ((i + 5 * t) * 11) %% 13 / 9)
  }))
  f <- score ~ age + (1 | gender:region)
  runs <- list(
    context = lwe_run(maihda(f, data = d, context = "site")),
    crossed = lwe_run(maihda(f, data = d, decomposition = "crossed-dimensions")),
    growth = lwe_run(maihda(f, data = waves, id = "id", time = "wave")),
    group = lwe_run(maihda(f, data = d, group = "site")))
  for (what in names(runs)) expect_length(runs[[what]]$named, 1L)
})

test_that("a comparison of groups, which shows no coefficients, is silent", {
  skip_slow_test()
  d <- lwe_data()
  d$wave <- rep(c("one", "two"), length.out = nrow(d))
  # Each group's model has the covariate whose level has no events.
  g <- lwe_run(compare_maihda_groups(ill ~ group + (1 | gender:region), data = d,
                                     group = "wave", family = "binomial"))
  expect_identical(g$named, character(0))
  expect_false(any(grepl("finite estimate", g$other, fixed = TRUE)))
  expect_identical(nrow(as.data.frame(g$value)), 2L)
})

test_that("counts and aggregated trials are read as the model fits them", {
  d <- lwe_data()
  d$visits <- d$ill * (1L + d$age %% 3)
  m <- lwe_fit(visits ~ gender + region + (1 | gender:region), d, family = "poisson")
  # No count is the greatest a model can give.
  expect_false(any(maihda_extreme_rows(m)$high))
  s <- lwe_run(summary(m))
  expect_length(s$named, 1L)
  expect_identical(s$value$separation$levels$outcome, "only zeros")
  expect_identical(s$value$separation$terms, "regionWest")
  # The counts of a negative binomial model are read the same way.
  local({
    testthat::local_mocked_bindings(maihda_model_family = function(model) {
      list(family = "negbinomial", link = "log")
    })
    expect_identical(maihda_extreme_rows(m)$words, c(low = "only zeros"))
  })

  # Events and trials in one row. All trials of the West are events; its last row has none
  # of either. With one trial that is no event there is nothing to name.
  g <- d[!duplicated(d[c("gender", "region")]), ]
  g <- rbind(g, g)
  g$yes <- c(5, 11, 4, 12, 20, 20, 6, 9, 5, 10, 20, 0)
  g$no <- c(15, 9, 16, 8, 0, 0, 14, 11, 15, 10, 0, 0)
  s <- lwe_run(summary(lwe_fit(cbind(yes, no) ~ region + (1 | gender:region), g,
                               family = "binomial")))
  expect_length(s$named, 1L)
  expect_identical(s$value$separation$levels,
                   data.frame(level = "region = West", outcome = "only events", n_rows = 3L,
                              reference = FALSE))
  g$no[5] <- 1
  s <- lwe_run(summary(lwe_fit(cbind(yes, no) ~ region + (1 | gender:region), g,
                               family = "binomial")))
  expect_length(s$named, 0L)
  expect_null(s$value$separation)

  # The outcome of a gaussian model has no least or greatest value.
  d$score <- d$ill * d$age
  s <- lwe_run(summary(lwe_fit(score ~ gender + region + (1 | gender:region), d)))
  expect_length(s$named, 0L)
  expect_null(s$value$separation)
  # Such a coefficient of a brms fit rests on its prior.
  expect_null(maihda_extreme_rows(list(engine = "brms", family = stats::binomial())))
})

test_that("an ordinal outcome is read by its lowest and its highest category", {
  skip_if_not_installed("ordinal")
  d <- lwe_data()
  d$region <- stats::relevel(d$region, "West")
  d$health <- factor(ifelse(d$ill == 0, "good", ifelse(d$age %% 2 == 0, "fair", "poor")),
                     levels = c("none", "good", "fair", "poor"), ordered = TRUE)
  s <- lwe_run(summary(lwe_fit(health ~ gender + region + (1 | gender:region), d,
                               engine = "ordinal")))
  expect_length(s$named, 1L)
  expect_identical(s$value$separation$levels,
                   data.frame(level = "region = West",
                              outcome = "only the lowest category (good)", n_rows = 40L,
                              reference = TRUE))
  # The cut points stand for the intercept.
  expect_identical(s$value$separation$terms,
                   c("regionNorth", "regionSouth", "good|fair", "fair|poor"))

  # The factors are read as they were coded for the fit, whatever the options say later.
  d$region <- stats::relevel(d$region, "North")
  d$turned <- factor(d$health, levels = rev(levels(d$health)), ordered = TRUE)
  old <- options(contrasts = c("contr.sum", "contr.poly"))
  m <- tryCatch(lwe_fit(turned ~ gender + region + (1 | gender:region), d, engine = "ordinal"),
                finally = options(old))
  s <- lwe_run(summary(m))$value
  expect_identical(s$separation$levels$outcome, "only the highest category (good)")
  expect_identical(s$separation$terms, c("region1", "region2", "poor|fair", "fair|good"))

  # So is what the formula takes from the workspace, changed since the fit or gone. All rows
  # above 68 are "good", above 50 they are not.
  cutoff <- 68
  high <- lwe_fit(health ~ I(age > cutoff) + (1 | gender:region), d, engine = "ordinal")
  cutoff <- 50
  low <- lwe_fit(health ~ I(age > cutoff) + (1 | gender:region), d, engine = "ordinal")
  said <- function(m) {
    s <- lwe_run(summary(m))
    expect_false(any(grepl("could not be computed", s$other, fixed = TRUE)))
    s$value$separation
  }
  for (now in c("as in the second fit", "as in the first", "gone")) {
    if (now == "as in the first") cutoff <- 68
    if (now == "gone") rm(cutoff)
    first <- said(high)
    expect_identical(first$levels$level, "I(age > cutoff) = TRUE", info = now)
    # The cut points are not concerned.
    expect_identical(first$terms, "I(age > cutoff)TRUE", info = now)
    expect_null(said(low), info = now)
  }
  # Without the frame that clmm() keeps nothing is said.
  high$model$model <- NULL
  expect_null(said(high))
})

test_that("a weighted fit is read as WeMix fitted it", {
  skip_slow_test()
  skip_if_not_installed("WeMix")
  # The strata do not lie one after the other: WeMix sorts its rows by stratum.
  d <- lwe_data(c(3, 16, 2, 17, 8, 12))[(seq_len(120) * 7) %% 120 + 1, ]
  d$w <- 1 + (seq_len(nrow(d)) %% 3) / 4
  place <- function(x) x
  old <- options(contrasts = c("contr.sum", "contr.poly"))
  m <- tryCatch(lwe_fit(ill ~ place(region) + (1 | gender:region), d, family = "binomial",
                        engine = "wemix", sampling_weights = "w"), finally = options(old))
  expect_null(lwe_run(summary(m))$value$separation)
  # WeMix stops on most data with such a level, so the outcome is changed after the fit:
  # what is said depends on the rows and the design, never on the estimates.
  m$data$ill[m$data$region == "West"] <- 1
  s <- lwe_run(summary(m))
  expect_length(s$named, 1L)
  expect_identical(s$value$separation$levels$outcome, "only events")
  expect_identical(s$value$separation$terms,
                   c("(Intercept)", "place(region)1", "place(region)2"))

  # WeMix keeps the design matrix but no levels. Where the formula, read again, gives another
  # design (other rows, other coefficients) or none, nothing is said about this one.
  for (now in list(rev, as.integer, function(x) stop("gone"))) {
    place <- now
    expect_silent(part <- maihda_fitted_fixed_part(m))
    expect_null(part)
  }
})

test_that("a growth model names its time and its coefficients as the user knows them", {
  d <- lwe_data()
  # Two waves, 2010 and 2015, fitted as the time since the first in units of five years.
  d$.maihda_ctime <- as.numeric(d$group == "c")
  d$stratum <- interaction(d$gender, d$region)
  m <- lwe_run(lme4::glmer(ill ~ .maihda_ctime + gender + (1 | stratum), d,
                           family = stats::binomial()))$value
  object <- list(engine = "lme4", model = m, data = m@frame,
                 formula = ill ~ .maihda_ctime + gender + (1 | stratum),
                 longitudinal_info = list(id = "id", time = "year", time_degree = 1,
                                          time_term = ".maihda_ctime", time_center = 2010,
                                          time_scale = 5))
  found <- maihda_separation(object, data.frame(term = c("(Intercept)", "year - 2010", "genderm")))
  expect_identical(found$levels$level, "year = 2015")
  expect_identical(found$terms, "year - 2010")
  # Nor does a binned number show its internal name.
  expect_identical(maihda_fitted_fixed_part(object)$shown(".maihda_dim_age"), "age")
})

test_that("the sentence counts, joins and shortens", {
  sep <- function(level, outcome, terms, n = 40L, reference = FALSE) {
    list(levels = data.frame(level, outcome, n_rows = n, reference), terms = terms)
  }
  expect_identical(
    maihda_separation_text(sep("sex = x", "only events", "sexx", n = 1L), help = FALSE),
    paste("The level sex = x (1 row) has only events, so the coefficient sexx has no finite",
          "estimate: its standard error, p-value and interval mean nothing."))
  expect_identical(
    maihda_separation_text(sep("r = W", "only zeros", c("(Intercept)", "rN", "rS"),
                               reference = TRUE), help = FALSE),
    paste("The level r = W (40 rows, the reference level) has only zeros, so the coefficients",
          "(Intercept), rN and rS have no finite estimates: their standard errors, p-values",
          "and intervals mean nothing."))
  expect_match(
    maihda_separation_text(sep(c("a = 1", "b = 2", "c = 3"),
                               c("no events", "only events", "no events"), "x")),
    paste("^The levels a = 1 \\(40 rows\\) and c = 3 \\(40 rows\\) have no events, and the",
          "level b = 2 \\(40 rows\\) has only events, so .* in \\?summary\\.maihda_model\\.$"))
  long <- maihda_separation_text(sep(paste("s =", 1:9), "no events", paste0("s", 1:7)))
  expect_match(long, "s = 4 (40 rows), s = 5 (40 rows) and 4 more have", fixed = TRUE)
  expect_match(long, "coefficients s1, s2, s3, s4, s5 and 2 more have", fixed = TRUE)
  expect_match(maihda_separation_text(sep("a = 1", "no events", paste0("s", 1:6))),
               "coefficients s1, s2, s3, s4, s5 and s6 have", fixed = TRUE)
})

test_that("what the help page advises works", {
  skip_slow_test()
  d <- lwe_data()
  with <- lwe_fit(ill ~ region + (1 | gender:region), d, family = "binomial")
  without <- lwe_fit(ill ~ 1 + (1 | gender:region), d, family = "binomial")
  # The factor matters, whatever the coefficient's p-value says.
  p <- lwe_run(stats::anova(without$model, with$model))$value[["Pr(>Chisq)"]][2]
  expect_lt(p, 0.01)
  # The other coefficients are those of a fit without the level's rows.
  rest <- lwe_fit(ill ~ region + (1 | gender:region), droplevels(d[d$region != "West", ]),
                  family = "binomial")$model
  se <- sqrt(diag(as.matrix(lwe_run(stats::vcov(rest, use.hessian = FALSE))$value)))
  expect_identical(names(lme4::fixef(rest)), c("(Intercept)", "regionSouth"))
  expect_lt(max(abs(lme4::fixef(with$model)[1:2] - lme4::fixef(rest)) / se), 0.05)
  if (requireNamespace("ordinal", quietly = TRUE)) {
    o <- d
    o$health <- factor(ifelse(o$ill == 0, "good", ifelse(o$age %% 2 == 0, "fair", "poor")),
                       levels = c("good", "fair", "poor"), ordered = TRUE)
    ic <- lwe_run(maihda_ic(
      lwe_fit(health ~ 1 + (1 | gender:region), o, engine = "ordinal"),
      lwe_fit(health ~ region + (1 | gender:region), o, engine = "ordinal")))$value
    expect_identical(which.min(ic$AIC), 2L)
  }

  d$region <- stats::relevel(d$region, "West")
  first <- lwe_run(summary(lwe_fit(ill ~ region + (1 | gender:region), d, family = "binomial")))
  expect_identical(first$value$separation$terms, c("(Intercept)", "regionNorth", "regionSouth"))
  d$region <- stats::relevel(d$region, "South")
  other <- lwe_run(summary(lwe_fit(ill ~ region + (1 | gender:region), d, family = "binomial")))
  expect_identical(other$value$separation$terms, "regionWest")

  levels(d$region) <- c("South and West", "South and West", "North")
  merged <- lwe_run(summary(lwe_fit(ill ~ region + (1 | gender:region), d, family = "binomial")))
  expect_length(merged$named, 0L)
})

test_that("the app says it under its table of fixed effects", {
  skip_slow_test()
  skip_on_cran()
  for (pkg in maihda_app_required_packages()) skip_if_not_installed(pkg)
  d <- lwe_data()
  m <- lwe_fit(ill ~ region + (1 | gender:region), d, family = "binomial")
  s <- lwe_run(summary(m))$value
  app_file <- system.file("shiny", "app.R", package = "MAIHDA")
  old_plan <- future::plan()
  app_env <- new.env(parent = globalenv())
  suppressPackageStartupMessages(suppressWarnings(sys.source(app_file, envir = app_env)))
  future::plan(old_plan)
  card <- function(s) {
    html <- NULL
    lwe_run(shiny::testServer(app_env$server, {
      session$setInputs(dataset = "pisa")
      model_results(m)
      summary_results(s)
      null_summary_results(s)
      fitted_family("binomial")
      session$flushReact()
      html <<- as.character(output$model_summary_ui$html)
    }))
    html
  }
  said <- "The level region = West (40 rows) has no events, so the coefficient regionWest has"
  expect_match(card(s), said, fixed = TRUE)
  s$separation <- NULL
  expect_false(grepl("has no events", card(s), fixed = TRUE))
})
