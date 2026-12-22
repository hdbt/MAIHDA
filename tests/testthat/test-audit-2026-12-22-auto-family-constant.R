# 2026-12-22 (finding F01, handed over by packet 2026-12-22-brms-constant-binary, the
# 195th): with no `family` given, an outcome with one value on every row the model fits was
# fitted as a Gaussian model on every engine, since the automatic family takes binomial only
# for two values. lme4 fitted a residual SD of 0, and summary() stopped with "not a positive
# definite matrix", or one of rounding error, from which maihda() reported a VPC and a PCV
# (a constant 7 on 240 rows: a VPC of 0.059 and a PCV of 0.996); WeMix stopped with that
# message; brms was handed a Gaussian model of a
# constant, whose posterior has no proper residual variance; a label or a factor stopped lme4
# and WeMix with "response must be numeric" and brms with "Family 'gaussian' requires numeric
# responses."; stepwise_pcv() and pcv_importance() called it a singular null model; a group
# comparison reported such a group as a failed fit, or under brms fitted it.
#
# The user's decisions: with no family given, an outcome with one value on every row the
# model fits -- a number, a logical, a label or one observed factor level -- has no model.
# fit_maihda(), maihda(), stepwise_pcv(), pcv_importance() and the Shiny app (whose default
# "gaussian" is its automatic family) stop before any engine with a message naming the
# outcome, its value and the number of rows; compare_maihda_groups(), maihda(group = ) and
# the app's comparison tab stop when the outcome of every group together has one value, and
# skip, with a warning, a
# group whose own outcome has one value, unless the family taken is binomial (brms and WeMix
# then skip it as the 195th pass decided, and glmer() refuses it). maihda_describe() keeps
# its description of a number or a logical and names the outcome in $warnings, and stops on
# a label or a factor. A family that is given, and cbind(), trials() and proportions under
# binomial, are left as they were.
#
# No Stan model is compiled and WeMix fits nothing here: brms::brm() and the package's WeMix
# call are stubs that note what reaches them. The data and every fit are made inside
# afc22_keep_seed(), so this file leaves the random stream the later test files read as it
# found it (see setup-seed.R).

# Evaluate `expr`, under `seed` unless it is NULL, and put the caller's RNG state back.
afc22_keep_seed <- function(seed, expr) {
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

# The value of `expr` (or its error) with the warnings and messages it raised.
afc22_run <- function(expr) {
  warnings <- character(0)
  messages <- character(0)
  value <- afc22_keep_seed(NULL, withCallingHandlers(
    tryCatch(expr, error = function(e) e),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    }))
  list(value = value, warnings = warnings, messages = messages)
}

# The message of the error `r$value`, or "" when `expr` returned.
afc22_error <- function(r) {
  if (inherits(r$value, "error")) conditionMessage(r$value) else ""
}

# 240 rows in groups A, B and C of 80, six strata of g and r with their own effects. The
# outcomes with one value on every row, as the messages show it: y0 0, y1 1, y2 2, yh 0.5,
# yn -0.5, ylg TRUE, ych "yes", yf "no" (a factor with the unused level "yes") and yf1
# "yes" (a factor with one level). y0x is 0 but for a 1 on the row with no z. yc is
# continuous; ycg is yc but 5 in group C, yog an ordered factor but "mid" in C, ybg a 0/1
# outcome but 0 in C.
afc22_data <- function(seed = 2222, n = 240) {
  afc22_keep_seed(seed, {
    d <- data.frame(g = sample(c("a", "b"), n, replace = TRUE),
                    r = sample(c("p", "q", "s"), n, replace = TRUE),
                    z = stats::rnorm(n), w = stats::runif(n, 0.5, 2),
                    grp = rep(c("A", "B", "C"), length.out = n),
                    s0 = 0L, f3 = 3L, nt = 3L, stringsAsFactors = FALSE)
    cell <- c(a.p = -0.8, a.q = 0.1, a.s = 0.6, b.p = -0.3, b.q = 0.9, b.s = -0.5)
    eta <- 0.4 * d$z + cell[paste(d$g, d$r, sep = ".")]
    d$yc <- unname(eta) + stats::rnorm(n, sd = 0.6)
    d$ycg <- ifelse(d$grp == "C", 5, d$yc)
    d$yog <- cut(d$yc, c(-Inf, -0.3, 0.4, Inf), labels = c("lo", "mid", "hi"),
                 ordered_result = TRUE)
    d$yog[d$grp == "C"] <- "mid"
    d$ybg <- stats::rbinom(n, 1, stats::plogis(unname(eta)))
    d$ybg[d$grp == "C"] <- 0L
    d$y0 <- 0
    d$y1 <- 1L
    d$y2 <- 2
    d$yh <- 0.5
    d$yn <- -0.5
    d$ylg <- TRUE
    d$ych <- "yes"
    d$yf <- factor("no", levels = c("no", "yes"))
    d$yf1 <- factor("yes")
    d$y0x <- 0
    d$y0x[1] <- 1
    d$z0 <- d$z
    d$z0[1] <- NA
    d
  })
}

afc22_values <- c(y0 = "0", y1 = "1", y2 = "2", yh = "0.5", yn = "-0.5", ylg = "TRUE",
                  ych = "'yes'", yf = "'no'", yf1 = "'yes'")

afc22_refusal <- function(outcome, value, n) {
  sprintf(paste0("The outcome '%s' is %s on all %d rows the model fits, so no model of it ",
                 "can be estimated."), outcome, value, n)
}

afc22_formula <- function(y, rhs = "z + (1 | g:r)") {
  stats::as.formula(paste(y, "~", rhs))
}

test_that("an outcome with one value of any kind on the rows the model fits is told apart", {
  d <- data.frame(x = 1:6, y0 = 0L, y2 = 2, yh = 0.5, ych = "yes",
                  yf = factor("no", levels = c("no", "yes")), ylg = FALSE,
                  y01 = c(0L, 1L, 0L, 1L, 0L, 1L), s = 0L, n = 3L, c = c(NA, "u"),
                  stringsAsFactors = FALSE)
  expect_identical(maihda_constant_response(y0 ~ x, d), list(value = 0L, n = 6L))
  expect_identical(maihda_constant_response(y2 ~ x, d), list(value = 2, n = 6L))
  expect_identical(maihda_constant_response(yh ~ x, d), list(value = 0.5, n = 6L))
  expect_identical(maihda_constant_response(I(-yh) ~ x, d), list(value = -0.5, n = 6L))
  expect_identical(maihda_constant_response(ych ~ x, d), list(value = "yes", n = 6L))
  expect_identical(maihda_constant_response(ylg ~ x, d), list(value = FALSE, n = 6L))
  yf <- maihda_constant_response(yf ~ x, d)
  expect_identical(as.character(yf$value), "no")
  expect_identical(yf$n, 6L)
  # Two values, a matrix, the successes of trials() and a response that cannot be computed
  # are no such outcome.
  expect_null(maihda_constant_response(y01 ~ x, d))
  expect_null(maihda_constant_response(cbind(s, n) ~ x, d))
  expect_null(maihda_constant_response(s | trials(n) ~ x, d))
  expect_null(maihda_constant_response(nope ~ x, d))
  # Only the rows the model fits count: a missing outcome, a 1 on a row with a missing x or
  # context, outside `subset` or with a missing weight leave the outcome 0 on the others.
  d$y0[1] <- NA
  d$y0[2] <- 1L
  d$x[2] <- NA
  expect_identical(maihda_constant_response(y0 ~ x, d), list(value = 0L, n = 4L))
  expect_identical(maihda_constant_response(y0 ~ x, d, engine = "brms"),
                   list(value = 0L, n = 4L))
  d$x[2] <- 2L
  expect_null(maihda_constant_response(y0 ~ x, d))
  expect_identical(maihda_constant_response(y0 ~ x, d, subset = 1:6 != 2),
                   list(value = 0L, n = 4L))
  expect_identical(maihda_constant_response(y0 ~ x, d, weights = c(1, NA, 1, 1, 1, 1)),
                   list(value = 0L, n = 4L))
  d$c[2] <- NA
  expect_identical(maihda_constant_response(y0 ~ x, d, extra_vars = "c"),
                   list(value = 0L, n = 2L))
  # brms drops a row with a missing x beside is.na(x), which base R's frame keeps.
  d$x[2] <- NA
  expect_null(maihda_constant_response(y0 ~ is.na(x), d))
  expect_identical(maihda_constant_response(y0 ~ is.na(x), d, engine = "brms"),
                   list(value = 0L, n = 4L))

  expect_identical(maihda_constant_value(c(3, 3)), list(value = 3, n = 2L))
  expect_null(maihda_constant_value(c(3, 4)))
  expect_null(maihda_constant_value(numeric(0)))
  expect_null(maihda_constant_value(NULL))
  expect_null(maihda_constant_value(matrix(0, 2, 2)))
  expect_null(maihda_constant_value(matrix(0, 3, 1)))
  expect_identical(maihda_constant_outcome_message("y", list(value = "yes", n = 7L)),
                   afc22_refusal("y", "'yes'", 7L))
  # The read raises no warning of its own: the detection and the fit raise those of an
  # expression.
  dl <- data.frame(x = 1:4, y = c(-1, 1, 2, 3))
  expect_warning(r <- maihda_constant_response(log(y) ~ x, dl), NA)
  expect_null(r)
  # A response that cannot be read is left to the fit.
  testthat::local_mocked_bindings(maihda_analytic_response = function(...) stop("unread"))
  expect_null(maihda_constant_response(y0 ~ x, d))
})

test_that("fit_maihda() and maihda() with no family stop on an outcome with one value", {
  d <- afc22_data()
  for (y in names(afc22_values)) {
    f <- afc22_formula(y)
    r <- afc22_run(fit_maihda(f, d))
    expect_identical(afc22_error(r), afc22_refusal(y, afc22_values[[y]], 240L), label = y)
    expect_length(r$warnings, 0L)
    r <- afc22_run(maihda(f, d))
    expect_identical(afc22_error(r), afc22_refusal(y, afc22_values[[y]], 240L), label = y)
  }
  # The rows the model fits: the one 1 of y0x is on a row with a missing z0.
  r <- afc22_run(fit_maihda(y0x ~ z0 + (1 | g:r), d))
  expect_identical(afc22_error(r), afc22_refusal("y0x", "0", 239L))
  r <- afc22_run(fit_maihda(y0x ~ z + (1 | g:r), d, subset = seq_len(nrow(d)) != 1))
  expect_identical(afc22_error(r), afc22_refusal("y0x", "0", 239L))
  dw <- d
  dw$w[1] <- NA
  r <- afc22_run(fit_maihda(y0x ~ z + (1 | g:r), dw, weights = w))
  expect_identical(afc22_error(r), afc22_refusal("y0x", "0", 239L))
  dk <- d
  dk$k <- rep(c("k1", "k2"), length.out = nrow(dk))
  dk$k[1] <- NA
  r <- afc22_run(fit_maihda(y0x ~ z + (1 | g:r), dk, context = "k"))
  expect_identical(afc22_error(r), afc22_refusal("y0x", "0", 239L))
  doff <- d
  doff$off <- 0
  doff$off[1] <- NA
  r <- afc22_run(fit_maihda(y0x ~ z + (1 | g:r), doff, offset = off))
  expect_identical(afc22_error(r), afc22_refusal("y0x", "0", 239L))
  # An expression, a ready-made stratum column, the ordinal engine, a growth model and the
  # crossed-dimensions decomposition.
  r <- afc22_run(fit_maihda(I(yc > 100) ~ z + (1 | g:r), d))
  expect_identical(afc22_error(r), afc22_refusal("I(yc > 100)", "FALSE", 240L))
  ds <- make_strata(d, vars = c("g", "r"))$data
  r <- afc22_run(fit_maihda(y0 ~ z + (1 | stratum), ds))
  expect_identical(afc22_error(r), afc22_refusal("y0", "0", 240L))
  r <- afc22_run(fit_maihda(y2 ~ z + (1 | g:r), d, engine = "ordinal"))
  expect_identical(afc22_error(r), afc22_refusal("y2", "2", 240L))
  # 60 people with four waves each, every person in one stratum.
  dl <- d
  dl$pid <- rep(seq_len(60), each = 4)
  dl$g <- rep(rep(c("a", "b"), 30), each = 4)
  dl$r <- rep(rep(c("p", "q", "s"), 20), each = 4)
  dl$wave <- rep(0:3, 60)
  r <- afc22_run(fit_maihda(y1 ~ (1 | g:r), dl, id = "pid", time = "wave"))
  expect_identical(afc22_error(r), afc22_refusal("y1", "1", 240L))
  r <- afc22_run(maihda(ylg ~ z + (1 | g:r), d, decomposition = "crossed-dimensions"))
  expect_identical(afc22_error(r), afc22_refusal("ylg", "TRUE", 240L))
  r <- afc22_run(maihda(ych ~ z + (1 | g:r), d, group = "grp"))
  expect_identical(afc22_error(r), afc22_refusal("ych", "'yes'", 240L))
})

test_that("a family that is given and an outcome with two values are fitted as before", {
  d <- afc22_data()
  # Asked for a Gaussian model of a constant, the package leaves it to lmer().
  r <- afc22_run(fit_maihda(y0 ~ z + (1 | g:r), d, family = "gaussian"))
  expect_false(grepl("no model of it", afc22_error(r), fixed = TRUE))
  if (!inherits(r$value, "error")) expect_lt(stats::sigma(r$value$model), 1e-8)
  # glmer() keeps its own refusal under binomial, cbind() included.
  r <- afc22_run(fit_maihda(y0 ~ z + (1 | g:r), d, family = "binomial"))
  expect_identical(afc22_error(r), "Response is constant")
  r <- afc22_run(fit_maihda(cbind(s0, f3) ~ z + (1 | g:r), d, family = "binomial"))
  expect_identical(afc22_error(r), "Response is constant")
  # Two values take binomial, a continuous outcome gaussian, with no family given.
  r <- afc22_run(fit_maihda(ybg ~ z + (1 | g:r), d))
  expect_identical(r$value$family$family, "binomial")
  expect_true(any(grepl("appears to be binary", r$warnings, fixed = TRUE)))
  r <- afc22_run(fit_maihda(yc ~ z + (1 | g:r), d))
  expect_identical(r$value$family$family, "gaussian")
  expect_gt(as.data.frame(lme4::VarCorr(r$value$model))$vcov[1], 0)
})

test_that("WeMix and brms stop before the engine on an outcome with one value and no family", {
  d <- afc22_data()
  reached <- 0L
  testthat::local_mocked_bindings(
    maihda_require_wemix = function() invisible(TRUE),
    maihda_fit_wemix = function(...) {
      reached <<- reached + 1L
      stop("WeMix reached")
    })
  for (y in names(afc22_values)) {
    r <- afc22_run(fit_maihda(afc22_formula(y), d, sampling_weights = "w"))
    expect_identical(afc22_error(r), afc22_refusal(y, afc22_values[[y]], 240L), label = y)
  }
  # WeMix leaves out a row with a missing value in a column the formula names, and a row
  # with a sampling weight of 0.
  r <- afc22_run(fit_maihda(y0x ~ z0 + (1 | g:r), d, sampling_weights = "w"))
  expect_identical(afc22_error(r), afc22_refusal("y0x", "0", 239L))
  dw <- d
  dw$w[1] <- 0
  r <- afc22_run(maihda(y0x ~ z + (1 | g:r), dw, sampling_weights = "w"))
  expect_identical(afc22_error(r), afc22_refusal("y0x", "0", 239L))
  expect_identical(reached, 0L)
  r <- afc22_run(fit_maihda(yc ~ z + (1 | g:r), d, sampling_weights = "w"))
  expect_identical(afc22_error(r), "WeMix reached")
  expect_identical(reached, 1L)

  skip_on_cran()
  skip_if_not_installed("brms")
  seen <- list()
  testthat::local_mocked_bindings(
    brm = function(formula, data, family, ...) {
      seen[[length(seen) + 1L]] <<- list(family = family$family, n = nrow(data))
      stop("brm() reached")
    },
    .package = "brms")
  for (y in names(afc22_values)) {
    r <- afc22_run(fit_maihda(afc22_formula(y), d, engine = "brms"))
    expect_identical(afc22_error(r), afc22_refusal(y, afc22_values[[y]], 240L), label = y)
  }
  r <- afc22_run(fit_maihda(y0x ~ z0 + (1 | g:r), d, engine = "brms"))
  expect_identical(afc22_error(r), afc22_refusal("y0x", "0", 239L))
  # The rows brms fits: it drops the row with a missing z0 beside is.na(z0).
  r <- afc22_run(fit_maihda(y0x ~ is.na(z0) + (1 | g:r), d, engine = "brms"))
  expect_identical(afc22_error(r), afc22_refusal("y0x", "0", 239L))
  r <- afc22_run(maihda(yf ~ z + (1 | g:r), d, engine = "brms",
                        decomposition = "crossed-dimensions"))
  expect_identical(afc22_error(r), afc22_refusal("yf", "'no'", 240L))
  expect_length(seen, 0L)
  # A family that is given reaches brm() as before; trials() and cbind() under binomial too.
  r <- afc22_run(fit_maihda(y0 ~ z + (1 | g:r), d, engine = "brms", family = "gaussian"))
  expect_identical(afc22_error(r), "brm() reached")
  r <- afc22_run(fit_maihda(s0 | trials(nt) ~ z + (1 | g:r), d, engine = "brms",
                            family = "binomial"))
  expect_identical(afc22_error(r), "brm() reached")
  expect_identical(seen, list(list(family = "gaussian", n = 240L),
                              list(family = "binomial", n = 240L)))
})

afc22_status <- function(r) {
  tab <- as.data.frame(r$value)
  stats::setNames(tab$status, tab$group)
}

afc22_skip_warning <- function(y, value, n = 80L) {
  sprintf(paste0("Group 'C': the outcome '%s' is %s on all %d analytic rows, so no ",
                 "model of it can be estimated; skipped."), y, value, n)
}

afc22_skipped <- function(value, n = 80L) {
  sprintf("skipped: outcome is %s on all %d rows (no model)", value, n)
}

test_that("compare_maihda_groups() stops on a pooled outcome with one value and skips a group", {
  d <- afc22_data()
  r <- afc22_run(compare_maihda_groups(y0 ~ z + (1 | g:r), d, group = "grp"))
  expect_identical(afc22_error(r), afc22_refusal("y0", "0", 240L))
  # Only the rows of a group count: a row without a group holds the one 1.
  dn <- d
  dn$grp[1] <- NA
  r <- afc22_run(compare_maihda_groups(y0x ~ z + (1 | g:r), dn, group = "grp"))
  expect_identical(afc22_error(r), afc22_refusal("y0x", "0", 239L))
  # ... nor a row that a missing weight, offset or context leaves out.
  dw <- d
  dw$w[1] <- NA
  r <- afc22_run(compare_maihda_groups(y0x ~ z + (1 | g:r), dw, group = "grp", weights = w))
  expect_identical(afc22_error(r), afc22_refusal("y0x", "0", 239L))
  doff <- d
  doff$off <- 0
  doff$off[1] <- NA
  r <- afc22_run(compare_maihda_groups(y0x ~ z + (1 | g:r), doff, group = "grp",
                                       offset = off))
  expect_identical(afc22_error(r), afc22_refusal("y0x", "0", 239L))
  dk <- d
  dk$k <- rep(c("k1", "k2"), length.out = nrow(dk))
  dk$k[1] <- NA
  r <- afc22_run(compare_maihda_groups(y0x ~ z + (1 | g:r), dk, group = "grp",
                                       context = "k"))
  expect_identical(afc22_error(r), afc22_refusal("y0x", "0", 239L))

  status <- afc22_status
  skip_warning <- afc22_skip_warning
  skipped <- afc22_skipped
  # A Gaussian outcome whose group C is 5 on every row: C is skipped, A and B are fitted.
  r <- afc22_run(compare_maihda_groups(ycg ~ z + (1 | g:r), d, group = "grp"))
  expect_identical(status(r), c(A = "ok", B = "ok", C = skipped(5)))
  tab <- as.data.frame(r$value)
  expect_true(all(is.finite(tab$vpc[1:2])))
  expect_true(all(is.na(tab[3, c("vpc", "var_between", "var_residual", "pcv")])))
  expect_identical(tab$n, c(80L, 80L, 80L))
  expect_identical(sum(r$warnings == skip_warning("ycg", "5")), 1L)
  expect_false(any(grepl("fit failed", r$warnings, fixed = TRUE)))
  # ... only its analytic rows: a 1 on a row with a missing z0.
  dz <- d
  first_c <- which(dz$grp == "C")[1]
  dz$ycg[first_c] <- 1
  dz$z0[first_c] <- NA
  r <- afc22_run(compare_maihda_groups(ycg ~ z0 + (1 | g:r), dz, group = "grp"))
  expect_identical(status(r)[["C"]], skipped(5, 79L))
  # ... or outside `subset`.
  dz$z0[first_c] <- 0
  r <- afc22_run(compare_maihda_groups(ycg ~ z0 + (1 | g:r), dz, group = "grp",
                                       subset = seq_len(nrow(dz)) != first_c))
  expect_identical(status(r)[["C"]], skipped(5, 79L))
  r <- afc22_run(compare_maihda_groups(ycg ~ z0 + (1 | g:r), dz, group = "grp"))
  expect_identical(status(r)[["C"]], "ok")
})

test_that("compare_maihda_groups() skips such a group in every design, and only then", {
  skip_slow_test()
  d <- afc22_data()
  status <- afc22_status
  skip_warning <- afc22_skip_warning
  skipped <- afc22_skipped
  # Strata rebuilt in each group and the crossed-dimensions decomposition alike.
  for (args in list(list(shared_strata = FALSE),
                    list(decomposition = "crossed-dimensions"))) {
    r <- afc22_run(do.call(compare_maihda_groups,
                           c(list(ycg ~ z + (1 | g:r), d, group = "grp"), args)))
    expect_identical(status(r)[["C"]], skipped(5))
  }
  # Under the automatic cumulative model the same.
  r <- afc22_run(compare_maihda_groups(yog ~ z + (1 | g:r), d, group = "grp"))
  expect_identical(status(r)[["C"]], skipped("'mid'"))
  expect_identical(sum(r$warnings == skip_warning("yog", "'mid'")), 1L)
  expect_false(grepl("^skipped", status(r)[["A"]]))
  # Given a family, C is fitted as before; under binomial glmer() refuses it.
  r <- afc22_run(compare_maihda_groups(ycg ~ z + (1 | g:r), d, group = "grp",
                                       family = "gaussian"))
  expect_false(grepl("^skipped", status(r)[["C"]]))
  expect_false(any(grepl("so no model of it can be estimated", r$warnings, fixed = TRUE)))
  r <- afc22_run(compare_maihda_groups(ybg ~ z + (1 | g:r), d, group = "grp"))
  expect_identical(status(r)[["C"]], "fit failed: Response is constant")
  expect_false(any(grepl("so no model of it can be estimated", r$warnings, fixed = TRUE)))
})

test_that("maihda(group = ) skips a group with one value under the automatic family only", {
  d <- afc22_data()
  status <- function(r) stats::setNames(r$value$groups$status, r$value$groups$group)
  skipped <- "skipped: outcome is 5 on all 80 rows (no model)"
  r <- afc22_run(maihda(ycg ~ z + (1 | g:r), d, group = "grp"))
  expect_identical(status(r), c(A = "ok", B = "ok", C = skipped))
  expect_identical(sum(grepl("Group 'C': the outcome 'ycg' is 5 on all 80 analytic rows",
                             r$warnings, fixed = TRUE)), 1L)
  r <- afc22_run(maihda(ycg ~ z + (1 | g:r), d, group = "grp",
                        decomposition = "crossed-dimensions"))
  expect_identical(status(r)[["C"]], skipped)
  r <- afc22_run(maihda(ycg ~ z + (1 | g:r), d, group = "grp", family = "gaussian"))
  expect_false(grepl("^skipped", status(r)[["C"]]))
  # The flag reaches no fit.
  expect_false(any(grepl(".auto_family", c(r$warnings, r$messages), fixed = TRUE)))
})

test_that("compare_maihda_groups() skips such a group under WeMix and brms", {
  d <- afc22_data()
  reached <- character(0)
  testthat::local_mocked_bindings(
    maihda_require_wemix = function() invisible(TRUE),
    maihda_fit_wemix = function(formula, data, ...) {
      reached <<- c(reached, unique(data$grp))
      stop("WeMix reached")
    })
  r <- afc22_run(compare_maihda_groups(ycg ~ z + (1 | g:r), d, group = "grp",
                                       sampling_weights = "w"))
  tab <- as.data.frame(r$value)
  expect_identical(tab$status, c("fit failed: WeMix reached", "fit failed: WeMix reached",
                                 "skipped: outcome is 5 on all 80 rows (no model)"))
  expect_identical(reached, c("A", "B"))
  r <- afc22_run(compare_maihda_groups(y0 ~ z + (1 | g:r), d, group = "grp",
                                       sampling_weights = "w"))
  expect_identical(afc22_error(r), afc22_refusal("y0", "0", 240L))
  expect_identical(reached, c("A", "B"))
  # Only the group's analytic rows count: its one 1 has a sampling weight of 0.
  dw <- d
  first_c <- which(dw$grp == "C")[1]
  dw$ycg[first_c] <- 1
  dw$w[first_c] <- 0
  reached <- character(0)
  r <- afc22_run(compare_maihda_groups(ycg ~ z + (1 | g:r), dw, group = "grp",
                                       sampling_weights = "w"))
  expect_identical(as.data.frame(r$value)$status[3],
                   "skipped: outcome is 5 on all 79 rows (no model)")
  expect_identical(reached, c("A", "B"))

  skip_on_cran()
  skip_if_not_installed("brms")
  seen <- list()
  testthat::local_mocked_bindings(
    brm = function(formula, data, family, ...) {
      seen[[length(seen) + 1L]] <<- list(family = family$family, n = nrow(data))
      stop("brm() reached")
    },
    .package = "brms")
  failed <- "fit failed: brm() reached"
  r <- afc22_run(compare_maihda_groups(ycg ~ z + (1 | g:r), d, group = "grp",
                                       engine = "brms"))
  tab <- as.data.frame(r$value)
  expect_identical(tab$status, c(failed, failed,
                                 "skipped: outcome is 5 on all 80 rows (no model)"))
  expect_identical(seen, rep(list(list(family = "gaussian", n = 80L)), 2L))
  # Given a family, brm() fits the group as before.
  seen <- list()
  r <- afc22_run(compare_maihda_groups(ycg ~ z + (1 | g:r), d, group = "grp",
                                       engine = "brms", family = "gaussian"))
  expect_identical(as.data.frame(r$value)$status, rep(failed, 3L))
  expect_length(seen, 3L)
  # A pooled 0/1 outcome keeps the binomial rule: C is skipped for no binomial model.
  seen <- list()
  r <- afc22_run(compare_maihda_groups(ybg ~ z + (1 | g:r), d, group = "grp",
                                       engine = "brms"))
  expect_identical(as.data.frame(r$value)$status[3],
                   "skipped: outcome is 0 on all 80 rows (no binomial model)")
  expect_identical(vapply(seen, `[[`, "", "family"), rep("bernoulli", 2L))
})

test_that("stepwise_pcv() and pcv_importance() with no family stop on an outcome with one value", {
  d <- make_strata(afc22_data(), vars = c("g", "r"))$data
  for (y in names(afc22_values)) {
    r <- afc22_run(stepwise_pcv(d, outcome = y, vars = c("g", "r")))
    expect_identical(afc22_error(r), afc22_refusal(y, afc22_values[[y]], 240L), label = y)
    r <- afc22_run(pcv_importance(d, outcome = y, vars = c("g", "r")))
    expect_identical(afc22_error(r), afc22_refusal(y, afc22_values[[y]], 240L), label = y)
  }
  # The rows every model fits: the one 1 of y0x is on a row with a missing z0.
  r <- afc22_run(stepwise_pcv(d, outcome = "y0x", vars = c("g", "r"), covariates = "z0"))
  expect_identical(afc22_error(r), afc22_refusal("y0x", "0", 239L))
  # Given a family, as before.
  r <- afc22_run(stepwise_pcv(d, outcome = "y0", vars = c("g", "r"), family = "gaussian"))
  expect_false(grepl("no model of it", afc22_error(r), fixed = TRUE))
  r <- afc22_run(stepwise_pcv(d, outcome = "yc", vars = c("g", "r")))
  expect_s3_class(r$value, "data.frame")
})

test_that("maihda_describe() flags an outcome with one value, and stops on a label", {
  d <- afc22_data()
  check <- function(desc) {
    stats::setNames(desc$warnings$message, desc$warnings$check)[["constant_outcome"]]
  }
  for (y in c("y0", "y1", "y2", "yh", "yn", "ylg")) {
    r <- afc22_run(maihda_describe(afc22_formula(y), d))
    expect_s3_class(r$value, "maihda_describe")
    expect_identical(check(r$value), afc22_refusal(y, afc22_values[[y]], 240L), label = y)
    expect_identical(r$value$family, "gaussian")
    expect_equal(r$value$outcome_overall$outcome_sd, 0)
  }
  for (y in c("ych", "yf", "yf1")) {
    r <- afc22_run(maihda_describe(afc22_formula(y), d))
    expect_identical(afc22_error(r), afc22_refusal(y, afc22_values[[y]], 240L), label = y)
  }
  # The rows the model fits; $outcome_overall keeps every row with an outcome.
  r <- afc22_run(maihda_describe(y0x ~ z0 + (1 | g:r), d))
  expect_identical(check(r$value), afc22_refusal("y0x", "0", 239L))
  expect_identical(r$value$outcome_overall$outcome_max, 1)
  dw <- d
  dw$w[1] <- 0
  r <- afc22_run(maihda_describe(y0x ~ z + (1 | g:r), dw, sampling_weights = "w"))
  expect_identical(check(r$value), afc22_refusal("y0x", "0", 239L))
  dk <- d
  dk$k <- rep(c("k1", "k2"), length.out = nrow(dk))
  dk$k[1] <- NA
  r <- afc22_run(maihda_describe(y0x ~ z + (1 | g:r), dk, context = "k"))
  expect_identical(check(r$value), afc22_refusal("y0x", "0", 239L))
  r <- afc22_run(maihda_describe(y0x ~ z + (1 | g:r), d))
  expect_false("constant_outcome" %in% r$value$warnings$check)
  # Given a family, or with two values, no such row.
  r <- afc22_run(maihda_describe(y0 ~ z + (1 | g:r), d, family = "gaussian"))
  expect_false("constant_outcome" %in% r$value$warnings$check)
  r <- afc22_run(maihda_describe(ych ~ z + (1 | g:r), d, family = "gaussian"))
  expect_false(grepl("no model of it", afc22_error(r), fixed = TRUE))
  r <- afc22_run(maihda_describe(yc ~ z + (1 | g:r), d))
  expect_false("constant_outcome" %in% r$value$warnings$check)
})

test_that("the app's default family stops on an outcome with one value", {
  d <- afc22_data()
  for (y in c("y0", "ylg", "ych")) {
    r <- afc22_run(maihda_app_fit_models(d, y, c("g", "r")))
    expect_identical(afc22_error(r), afc22_refusal(y, afc22_values[[y]], 240L), label = y)
  }
  # Only the complete rows count: the one 1 of y0x is on the row with no z0.
  r <- afc22_run(maihda_app_fit_models(d, "y0x", c("g", "r"), additional_covars = "z0"))
  expect_identical(afc22_error(r), afc22_refusal("y0x", "0", 239L))
  r <- afc22_run(maihda_app_fit_models(d, "y0", c("g", "r"), family = "binomial"))
  expect_identical(afc22_error(r), "Response is constant")
  r <- afc22_run(maihda_app_fit_models(d, "yc", c("g", "r")))
  expect_identical(r$value$family_used, "gaussian")
})

test_that("the app's group comparison takes its default family as the automatic one", {
  d <- afc22_data()
  cmp <- function(formula, family) {
    afc22_run(maihda_app_compare_groups(formula, d, "grp", family, TRUE, "two-model"))
  }
  r <- cmp(y0 ~ z + (1 | g:r), "gaussian")
  expect_identical(afc22_error(r), afc22_refusal("y0", "0", 240L))
  r <- cmp(ycg ~ z + (1 | g:r), "gaussian")
  expect_identical(afc22_status(r), c(A = "ok", B = "ok", C = afc22_skipped(5)))
  expect_identical(sum(r$warnings == afc22_skip_warning("ycg", "5")), 1L)
  # A family the app took from its fit is left to the engine: glmer() refuses C under
  # binomial, and under Poisson a count that is 2 on every row of C.
  r <- cmp(ybg ~ z + (1 | g:r), "binomial")
  expect_identical(afc22_status(r)[["C"]], "fit failed: Response is constant")
  d$ypg <- ifelse(d$grp == "C", 2L, as.integer(round(2 * exp(d$yc / 2))))
  r <- cmp(ypg ~ z + (1 | g:r), "poisson")
  expect_identical(afc22_status(r), c(A = "ok", B = "ok", C = "fit failed: Response is constant"))
  expect_false(any(grepl("so no model of it can be estimated", r$warnings, fixed = TRUE)))
})

test_that("the app's comparison tab runs that comparison", {
  skip_on_cran()
  for (pkg in maihda_app_required_packages()) skip_if_not_installed(pkg)
  d <- afc22_data()
  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  future::plan(future::sequential)
  # The tab's notifications, which the test session cannot show.
  testthat::local_mocked_bindings(
    showNotification = function(ui, ...) "afc22-note",
    removeNotification = function(...) invisible(NULL),
    .package = "shiny")
  box <- new.env()
  box$warnings <- character(0)
  afc22_keep_seed(NULL, withCallingHandlers(
    shiny::testServer(
      mod_compare_server,
      args = list(
        comparison_results = shiny::reactiveVal(NULL),
        reactive_data = shiny::reactiveVal(d),
        fit_params = shiny::reactiveVal(list(
          outcome = "ycg", grouping_vars = c("g", "r"), covariates = "z", autobin = TRUE,
          decomposition = "two-model")),
        fitted_family = shiny::reactiveVal(NULL)),
      expr = {
        session$setInputs(group_var = "grp")
        session$setInputs(run_group = 1)
        # The comparison's promise resolves in the event loop.
        for (i in seq_len(500)) {
          if (!is.null(group_cmp())) break
          later::run_now(0.01)
          session$flushReact()
        }
        box$status <- afc22_status(list(value = group_cmp()))
      }),
    warning = function(w) {
      box$warnings <- c(box$warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }))
  expect_identical(box$status, c(A = "ok", B = "ok", C = afc22_skipped(5)))
  expect_identical(sum(box$warnings == afc22_skip_warning("ycg", "5")), 1L)
})
