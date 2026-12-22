# 2026-12-21 (finding F01, packet 2026-12-21-brms-family-detection): the type of the
# outcome in a brms formula. The automatic family and the 0/1 recoding read the outcome off
# base R's model frame, which cannot be built beside a term only brms evaluates (s(), t2(),
# gp(), mo(), gr(), (1 |p| g)) or for `y | weights(w)`. A two-level outcome was then fitted
# as gaussian without a word, family = "binomial" ended in brms's "Specifying 'trials' is
# required", and a character, factor, logical or ordered outcome stopped in brms. Beside
# is.na(x) a value on rows with a missing x was counted, although brms drops those rows.
#
# For engine = "brms" the outcome leaves out the rows brms drops (maihda_strata_bin_rows()),
# and where base R cannot build the frame it is read by itself, left of the `|`, on the rows
# brms keeps; without an engine (maihda_describe() on a formula) only in the second case.
#
# No Stan model is compiled: fit_maihda(empty = TRUE) returns the brms fit without its
# sampler run, and maihda() and compare_maihda_groups() reach a brm() stub that notes the
# family. The data and every fit are made inside bf21_keep_seed(), so this file leaves the
# random stream the later test files read as it found it (see setup-seed.R).

# Evaluate `expr`, under `seed` unless it is NULL, and put the caller's RNG state back.
bf21_keep_seed <- function(seed, expr) {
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

bf21_quiet <- function(expr) {
  bf21_keep_seed(NULL, suppressWarnings(suppressMessages(expr)))
}

# The value of `expr` (or its error) with the warnings and messages it raised.
bf21_run <- function(expr) {
  warnings <- character(0)
  messages <- character(0)
  value <- bf21_keep_seed(NULL, withCallingHandlers(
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

# 240 rows: x is missing on 1-12, z on 13-15 and w on 16-18. y3 is y01 with a 2 on the
# rows with a missing x, and yo3 an ordered outcome whose third level is on those rows only.
bf21_data <- function(seed = 2112, n = 240) {
  bf21_keep_seed(seed, {
    d <- data.frame(g = sample(c("a", "b"), n, replace = TRUE),
                    r = sample(c("p", "q", "s"), n, replace = TRUE),
                    z = stats::rnorm(n), x = stats::rnorm(n),
                    w = stats::runif(n, 0.5, 2),
                    school = sample(paste0("s", 1:8), n, replace = TRUE),
                    grp = rep(c("X", "Y"), length.out = n),
                    m = 10L, one = 1L, stringsAsFactors = FALSE)
    d$inc <- factor(sample(c("low", "mid", "high"), n, replace = TRUE),
                    levels = c("low", "mid", "high"), ordered = TRUE)
    eta <- -0.3 + 0.6 * d$z + 0.5 * (d$g == "b")
    d$y01 <- stats::rbinom(n, 1, stats::plogis(eta))
    d$y12 <- d$y01 + 1
    d$ych <- ifelse(d$y01 == 1, "yes", "no")
    d$yfac <- factor(d$ych, levels = c("yes", "no"))
    d$ylog <- d$y01 == 1
    d$yord <- cut(eta + stats::rlogis(n), c(-Inf, -1, 0.5, Inf),
                  labels = c("lo", "mid", "hi"), ordered_result = TRUE)
    d$cont <- eta + stats::rnorm(n)
    d$k <- stats::rbinom(n, 10, stats::plogis(eta))
    d$x[1:12] <- NA
    d$z[13:15] <- NA
    d$w[16:18] <- NA
    d$y3 <- d$y01
    d$y3[1:12] <- 2
    d$yo3 <- factor(ifelse(d$y01 == 1, "mid", "lo"), levels = c("lo", "mid", "hi"),
                    ordered = TRUE)
    d$yo3[1:12] <- "hi"
    d
  })
}

bf21_without <- function(...) setdiff(1:240, c(...))

test_that("the outcome beside a term only brms evaluates is read on the rows brms keeps", {
  d <- bf21_data()
  check <- function(y, rhs) {
    f <- stats::as.formula(paste(y, "~", rhs, "+ (1 | g:r)"))
    binary <- y %in% c("y01", "y12", "ych", "yfac", "ylog")
    # brms, and no engine named (maihda_describe() on a formula).
    for (engine in list("brms", NULL)) {
      expect_identical(maihda_response_is_binary(f, d, engine = engine), binary,
                       info = deparse1(f))
      expect_identical(maihda_response_is_ordinal(f, d, engine = engine), y == "yord",
                       info = deparse1(f))
    }
    # The other engines cannot fit these formulas and are not read for them.
    expect_false(maihda_response_is_binary(f, d, engine = "lme4"), info = deparse1(f))
    expect_false(maihda_response_is_ordinal(f, d, engine = "lme4"), info = deparse1(f))
  }
  for (y in c("y01", "y12", "ych", "yfac", "ylog", "yord", "cont")) check(y, "s(z)")
  for (rhs in c("t2(z, x)", "gp(z)", "mo(inc)", "z + (1 | gr(school))", "z + (1 |p| school)")) {
    for (y in c("ych", "yord")) check(y, rhs)
  }
  for (engine in c("wemix", "ordinal")) {
    expect_false(maihda_response_is_binary(ych ~ s(z) + (1 | g:r), d, engine = engine))
    expect_false(maihda_response_is_ordinal(yord ~ s(z) + (1 | g:r), d, engine = engine))
  }
  # The values are those of the rows brms keeps: z is missing on 13-15.
  expect_identical(unname(maihda_analytic_response(ych ~ s(z) + (1 | g:r), d,
                                                   engine = "brms")),
                   d$ych[bf21_without(13:15)])
  expect_identical(unname(maihda_analytic_response(yord ~ t2(z, x) + (1 | g:r), d)),
                   d$yord[bf21_without(1:15)])
})

test_that("the outcome of a brms response with weights() is what stands left of the bar", {
  d <- bf21_data()
  for (f in list(y01 | weights(w) ~ z + (1 | g:r), ych | weights(w) ~ s(z) + (1 | g:r),
                 ylog | weights(w) ~ z + (1 | stratum))) {
    expect_true(maihda_response_is_binary(f, d, engine = "brms"), info = deparse1(f))
    expect_true(maihda_response_is_binary(f, d), info = deparse1(f))
    expect_false(maihda_response_is_binary(f, d, engine = "lme4"), info = deparse1(f))
  }
  expect_true(maihda_response_is_ordinal(yord | weights(w) ~ s(z) + (1 | g:r), d,
                                         engine = "brms"))
  # A missing weight drops the row, as a missing z does.
  expect_identical(unname(maihda_analytic_response(ych | weights(w) ~ s(z) + (1 | g:r), d,
                                                   engine = "brms")),
                   d$ych[bf21_without(13:18)])
  # The successes of a trials() response are no two-level outcome, whatever their values.
  for (f in list(k | trials(m) ~ s(z) + (1 | g:r), y01 | trials(one) ~ z + (1 | g:r),
                 y01 | trials(one) + weights(w) ~ s(z) + (1 | g:r))) {
    for (engine in list("brms", NULL)) {
      expect_null(maihda_analytic_response(f, d, engine = engine), info = deparse1(f))
      expect_false(maihda_response_is_binary(f, d, engine = engine), info = deparse1(f))
      expect_false(maihda_response_is_ordinal(f, d, engine = engine), info = deparse1(f))
    }
  }
})

test_that("a brms fit reads the outcome on the rows it fits beside is.na(x)", {
  d <- bf21_data()
  f <- y3 ~ is.na(x) + (1 | g:r)
  # brms drops the rows with a missing x, and with them every 2.
  expect_true(maihda_response_is_binary(f, d, engine = "brms"))
  expect_identical(unname(maihda_analytic_response(f, d, engine = "brms")),
                   d$y3[bf21_without(1:12)])
  # lme4 fits those rows, and so does every engine but brms.
  for (engine in list("lme4", "wemix", "ordinal", NULL)) {
    expect_false(maihda_response_is_binary(f, d, engine = engine))
  }
  f <- yo3 ~ is.na(x) + (1 | g:r)
  expect_true(maihda_response_is_binary(f, d, engine = "brms"))
  expect_false(maihda_response_is_ordinal(f, d, engine = "brms"))
  expect_false(maihda_response_is_binary(f, d, engine = "lme4"))
  expect_true(maihda_response_is_ordinal(f, d, engine = "lme4"))
  expect_true(maihda_response_is_ordinal(f, d))
  # Where base R builds the frame, brms adds only the rows it drops beyond it. A term taken
  # out with a minus leaves out of that frame rows brms keeps, the 2s among them, and the
  # outcome is then read on the rows brms keeps.
  expect_false(maihda_response_is_binary(y3 ~ z - x + (1 | g:r), d, engine = "brms"))
})

test_that("the 0/1 recoding of a brms fit finds the outcome column and its rows", {
  d <- bf21_data()
  out <- bf21_run(maihda_prepare_binomial_response(d, ych | weights(w) ~ s(z) + (1 | g:r),
                                                   engine = "brms"))
  expect_identical(out$value$ych, as.integer(d$ych == "yes"))
  expect_identical(attr(out$value, "response_recoding")$level, c("no", "yes"))
  expect_true(any(grepl("recoded to 0/1: 'no' = 0", out$messages, fixed = TRUE)))
  # The 2s are on rows brms drops, and become missing.
  out <- bf21_quiet(maihda_prepare_binomial_response(d, y3 ~ is.na(x) + (1 | g:r),
                                                     engine = "brms"))
  expect_identical(out$y3, ifelse(d$y3 == 2, NA_integer_, as.integer(d$y3)))
  # Any other engine leaves both alone.
  for (f in list(ych | weights(w) ~ s(z) + (1 | g:r), y3 ~ is.na(x) + (1 | g:r))) {
    expect_identical(bf21_quiet(maihda_prepare_binomial_response(d, f, engine = "lme4")), d)
    expect_identical(bf21_quiet(maihda_prepare_binomial_response(d, f)), d)
  }
})

test_that("a default brms fit of a two-level outcome beside s() is a Bernoulli model", {
  skip_on_cran()
  skip_if_not_installed("brms")
  skip_slow_test()
  d <- bf21_data()
  binary <- "appears to be binary"
  fit <- function(...) bf21_run(fit_maihda(..., engine = "brms", empty = TRUE))

  a <- fit(y01 ~ s(z) + (1 | g:r), d)
  expect_identical(a$value$model$family$family, "bernoulli")
  expect_true(any(grepl(binary, a$warnings)))
  expect_identical(as.integer(brms::standata(a$value$model)$Y),
                   as.integer(d$y01[bf21_without(13:15)]))

  # A character outcome is recoded as beside z, and the fit is the model asked for by name.
  b <- fit(ych ~ gp(z) + (1 | g:r), d)
  expect_identical(b$value$model$family$family, "bernoulli")
  expect_true(any(grepl(binary, b$warnings)))
  expect_identical(b$value$response_recoding$level, c("no", "yes"))
  d01 <- d
  d01$ych <- as.integer(d$ych == "yes")
  own <- fit(ych ~ gp(z) + (1 | g:r), d01, family = brms::bernoulli())$value
  expect_identical(c(unclass(brms::stancode(b$value$model))),
                   c(unclass(brms::stancode(own$model))))
  expect_equal(unclass(brms::standata(b$value$model)), unclass(brms::standata(own$model)))

  # Asked for by name, binomial() becomes bernoulli(), with no warning.
  for (f in list(y12 ~ s(z) + (1 | g:r), yfac ~ t2(z, x) + (1 | g:r),
                 ych | weights(w) ~ s(z) + (1 | g:r))) {
    out <- fit(f, d, family = "binomial")
    expect_identical(out$value$model$family$family, "bernoulli", info = deparse1(f))
    expect_false(any(grepl(binary, out$warnings)), info = deparse1(f))
  }
  # Beside is.na(x) the rows brms fits hold 0/1 values only.
  e <- fit(y3 ~ is.na(x) + (1 | g:r), d)
  expect_identical(e$value$model$family$family, "bernoulli")
  expect_true(any(grepl(binary, e$warnings)))
  expect_identical(as.integer(brms::standata(e$value$model)$Y),
                   as.integer(d$y3[bf21_without(1:12)]))

  # An ordered outcome is a cumulative model; gaussian and an aggregated binomial stay.
  o <- fit(yord ~ s(z) + (1 | g:r), d)
  expect_identical(o$value$model$family$family, "cumulative")
  expect_true(any(grepl("ordered factor", o$warnings)))
  expect_identical(fit(y01 ~ s(z) + (1 | g:r), d, family = "gaussian")$value$model$family$family,
                   "gaussian")
  expect_identical(fit(k | trials(m) ~ s(z) + (1 | g:r), d,
                       family = "binomial")$value$model$family$family,
                   "binomial")
})

test_that("maihda() and compare_maihda_groups() hand brms the family of the outcome", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d <- bf21_data()
  families <- character(0)
  testthat::local_mocked_bindings(
    brm = function(formula, data, family, ...) {
      families <<- c(families, family$family)
      stop("no Stan model in this test")
    },
    .package = "brms")

  m <- bf21_run(maihda(y01 ~ s(z) + (1 | g:r), d, engine = "brms"))
  expect_s3_class(m$value, "error")
  expect_identical(families, "bernoulli")
  expect_true(any(grepl("appears to be binary", m$warnings)))

  families <- character(0)
  cmp <- bf21_run(compare_maihda_groups(ych ~ s(z) + (1 | g:r), d, group = "grp",
                                        engine = "brms"))
  expect_identical(families, c("bernoulli", "bernoulli"))
  expect_identical(attr(cmp$value, "family"), "binomial")
  expect_true(any(grepl("appears to be binary", cmp$warnings)))

  families <- character(0)
  bf21_run(compare_maihda_groups(yord ~ s(z) + (1 | g:r), d, group = "grp", engine = "brms"))
  expect_identical(families, c("cumulative", "cumulative"))

  # The 2s of y3 are on rows brms drops.
  families <- character(0)
  cmp <- bf21_run(compare_maihda_groups(y3 ~ is.na(x) + (1 | g:r), d, group = "grp",
                                        engine = "brms"))
  expect_identical(families, c("bernoulli", "bernoulli"))
  expect_identical(attr(cmp$value, "family"), "binomial")
})

test_that("the default engine reads no outcome beside a term only brms evaluates", {
  d <- bf21_data()
  calls <- list(quote(fit_maihda(yord ~ s(z) + (1 | g:r), d)),
                quote(fit_maihda(y01 ~ s(z) + (1 | g:r), d)),
                quote(maihda(yord ~ s(z) + (1 | g:r), d)),
                quote(compare_maihda_groups(yord ~ s(z) + (1 | g:r), d, group = "grp")),
                quote(compare_maihda_groups(y01 ~ s(z) + (1 | g:r), d, group = "grp")))
  for (call in calls) {
    out <- bf21_run(eval(call))
    expect_false(any(grepl("ordered factor|appears to be binary",
                           c(out$warnings, out$messages))), info = deparse1(call))
  }
})

test_that("maihda_describe() describes the outcome beside s() as beside z", {
  d <- bf21_data()
  for (y in c("y01", "y12", "ych", "yfac", "ylog", "yord")) {
    a <- bf21_quiet(maihda_describe(stats::as.formula(paste(y, "~ s(z) + (1 | g:r)")), d))
    b <- bf21_quiet(maihda_describe(stats::as.formula(paste(y, "~ z + (1 | g:r)")), d))
    keep <- setdiff(names(b), "call")
    expect_equal(unclass(a)[keep], unclass(b)[keep], info = y)
  }
  w <- bf21_quiet(maihda_describe(y01 | weights(w) ~ s(z) + (1 | g:r), d))
  expect_identical(w$family, "binomial")
  expect_identical(w$outcome_kind, "binomial")
})
