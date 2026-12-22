# 2026-12-22 (finding F01, handed over by packet 2026-12-21-brms-family-detection): a brms
# formula that takes a variable out with a minus, as x of y ~ z - x. terms() still lists x,
# so base R's model frame drops the rows where x is missing, while brms keeps them. The
# automatic family was read off that frame: an outcome with a value that only those rows
# hold was missed, so y3 (0/1, and 2 where x is missing) was taken for binary and the fit
# stopped in brms ("Specifying 'trials' is required") or, on a ready-made stratum, was a
# Bernoulli model with the 2s recoded to missing; a 0/1 outcome whose 1s all sit on those
# rows was fitted as gaussian, and an ordered outcome whose third level is there stopped.
# Asked for by name, family = "binomial" on a ready-made stratum fitted y3 without those rows
# and stopped in brms for the outcome whose 1s sit on them.
#
# For engine = "brms", where base R's frame leaves out rows brms keeps, the outcome is
# evaluated by itself on the rows brms keeps. The formula brms gets is unchanged: on a
# ready-made stratum column it is the formula as written.
#
# No Stan model is compiled: fit_maihda(empty = TRUE) returns the brms fit without its
# sampler run, and maihda() and compare_maihda_groups() reach a brm() stub that notes the
# family. The data and every fit are made inside brt22_keep_seed(), so this file leaves the
# random stream the later test files read as it found it (see setup-seed.R).

# Evaluate `expr`, under `seed` unless it is NULL, and put the caller's RNG state back.
brt22_keep_seed <- function(seed, expr) {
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

# The value of `expr` (or its error) with the warnings it raised.
brt22_run <- function(expr) {
  warnings <- character(0)
  value <- brt22_keep_seed(NULL, withCallingHandlers(
    tryCatch(expr, error = function(e) e),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) invokeRestart("muffleMessage")))
  list(value = value, warnings = warnings)
}

# 240 rows: x is missing on 1-12, z on 13-15 and w on 16-18. y3 is 0/1 with a 2 on the rows
# with a missing x, yo3 an ordered outcome whose third level is on those rows only, y1x
# a 0/1 outcome whose 1s are on those rows only, and ych1x y1x as "no" / "yes".
brt22_data <- function(seed = 2212, n = 240) {
  brt22_keep_seed(seed, {
    d <- data.frame(g = sample(c("a", "b"), n, replace = TRUE),
                    r = sample(c("p", "q", "s"), n, replace = TRUE),
                    z = stats::rnorm(n), x = stats::rnorm(n), w = stats::runif(n, 0.5, 2),
                    grp = rep(c("X", "Y"), length.out = n), m = 10L, one = 1L,
                    stringsAsFactors = FALSE)
    eta <- -0.3 + 0.6 * d$z + 0.5 * (d$g == "b")
    d$y01 <- stats::rbinom(n, 1, stats::plogis(eta))
    d$cont <- eta + stats::rnorm(n)
    d$x[1:12] <- NA
    d$z[13:15] <- NA
    d$w[16:18] <- NA
    d$y3 <- d$y01
    d$y3[1:12] <- 2
    d$yo3 <- factor(ifelse(d$y01 == 1, "mid", "lo"), levels = c("lo", "mid", "hi"),
                    ordered = TRUE)
    d$yo3[1:12] <- "hi"
    d$y1x <- 0L
    d$y1x[1:12] <- 1L
    d$ych1x <- ifelse(d$y1x == 1L, "yes", "no")
    d
  })
}

brt22_without <- function(...) setdiff(1:240, c(...))

test_that("a brms outcome beside a term taken out with a minus is read on the rows brms keeps", {
  d <- brt22_data()
  kept <- brt22_without(13:15)
  for (f in list(y3 ~ z - x + (1 | g:r), y3 ~ z - x - w + (1 | g:r),
                 y3 ~ (z - x) + offset(log(m)) + (1 | g:r), y3 ~ z - log(x + 10) + (1 | g:r),
                 y3 ~ s(z) - x + (1 | g:r))) {
    resp <- maihda_analytic_response(f, d, engine = "brms")
    expect_identical(names(resp), as.character(kept), info = deparse1(f))
    expect_identical(unname(resp), d$y3[kept], info = deparse1(f))
    expect_false(maihda_response_is_binary(f, d, engine = "brms"), info = deparse1(f))
  }
  # The 1s of y1x and the third level of yo3 are on the rows a missing x leaves out of
  # base R's frame.
  f <- y1x ~ z - x + (1 | g:r)
  expect_identical(unname(maihda_analytic_response(f, d, engine = "brms")), d$y1x[kept])
  expect_true(maihda_response_is_binary(f, d, engine = "brms"))
  f <- yo3 ~ z - x + (1 | g:r)
  expect_true(maihda_response_is_ordinal(f, d, engine = "brms"))
  expect_false(maihda_response_is_binary(f, d, engine = "brms"))
  # An outcome computed from its whole column is computed on those rows, as brms does.
  expect_equal(unname(maihda_analytic_response(as.vector(scale(cont)) ~ z - x + (1 | g:r), d,
                                               engine = "brms")),
               as.vector(scale(d$cont[kept])), tolerance = 1e-12)
  # The successes of a trials() response are no outcome of their own.
  expect_null(maihda_analytic_response(y01 | trials(one) ~ z - x + (1 | g:r), d,
                                       engine = "brms"))
})

test_that("what base R and brms read alike, and every other engine, is read as before", {
  d <- brt22_data()
  # A missing x drops the row from base R's frame for each engine but brms, and with no
  # engine named.
  for (engine in list("lme4", "wemix", "ordinal", NULL)) {
    resp <- maihda_analytic_response(y3 ~ z - x + (1 | g:r), d, engine = engine)
    expect_identical(unname(resp), d$y3[brt22_without(1:15)])
    expect_true(maihda_response_is_binary(y3 ~ z - x + (1 | g:r), d, engine = engine))
  }
  # Where brms keeps the rows of base R's frame, the response is that frame's.
  for (f in list(y3 ~ z + x + (1 | g:r), y3 ~ z + (1 | g:r), yo3 ~ z * x + (1 | g:r))) {
    expect_identical(maihda_analytic_response(f, d, engine = "brms"),
                     maihda_analytic_response(f, d, engine = "lme4"), info = deparse1(f))
  }
  expect_true(maihda_response_is_binary(y3 ~ z + x + (1 | g:r), d, engine = "brms"))
  expect_false(maihda_response_is_binary(y3 ~ z + (1 | g:r), d, engine = "brms"))
  # With no engine named, as for maihda_describe(), the response is base R's, also one
  # computed from its whole column.
  for (f in list(as.vector(scale(cont)) ~ z + x + (1 | g:r),
                 as.vector(scale(cont)) ~ z - x + (1 | g:r))) {
    expect_identical(maihda_analytic_response(f, d),
                     maihda_analytic_response(f, d, engine = "lme4"), info = deparse1(f))
  }
})

test_that("a default brms fit with a term taken out with a minus has the family of its rows", {
  skip_on_cran()
  skip_if_not_installed("brms")
  skip_slow_test()
  d <- brt22_data()
  ds <- d
  ds$stratum <- as.integer(factor(paste(d$g, d$r)))
  kept <- brt22_without(13:15)
  fit <- function(...) brt22_run(fit_maihda(..., engine = "brms", empty = TRUE))
  binary <- "appears to be binary"

  for (a in list(fit(y3 ~ z - x + (1 | g:r), d), fit(y3 ~ z - x + (1 | stratum), ds))) {
    expect_identical(a$value$model$family$family, "gaussian")
    expect_false(any(grepl(binary, a$warnings)))
    expect_identical(as.numeric(brms::standata(a$value$model)$Y), as.numeric(d$y3[kept]))
  }
  for (b in list(fit(y1x ~ z - x + (1 | g:r), d), fit(y1x ~ z - x + (1 | stratum), ds))) {
    expect_identical(b$value$model$family$family, "bernoulli")
    expect_true(any(grepl(binary, b$warnings)))
    expect_identical(as.integer(brms::standata(b$value$model)$Y), d$y1x[kept])
  }
  for (o in list(fit(yo3 ~ z - x + (1 | g:r), d), fit(yo3 ~ z - x + (1 | stratum), ds))) {
    expect_identical(o$value$model$family$family, "cumulative")
    expect_true(any(grepl("ordered factor", o$warnings)))
    expect_identical(as.integer(brms::standata(o$value$model)$Y), as.integer(d$yo3[kept]))
  }
  # A character outcome is recoded to 0/1 on those rows.
  h <- fit(ych1x ~ z - x + (1 | g:r), d)
  expect_identical(h$value$model$family$family, "bernoulli")
  expect_identical(h$value$response_recoding$level, c("no", "yes"))
  expect_identical(as.integer(brms::standata(h$value$model)$Y), d$y1x[kept])
  # Asked for by name, binomial() is a Bernoulli model for y1x, and stops for y3 as it does
  # without the minus.
  m <- fit(y1x ~ z - x + (1 | stratum), ds, family = "binomial")$value
  expect_identical(m$model$family$family, "bernoulli")
  expect_identical(as.integer(brms::standata(m$model)$Y), d$y1x[kept])
  a <- fit(y3 ~ z - x + (1 | stratum), ds, family = "binomial")$value
  b <- fit(y3 ~ z + (1 | stratum), ds, family = "binomial")$value
  expect_s3_class(a, "error")
  expect_identical(conditionMessage(a), conditionMessage(b))
  # brms fits the formula as written, and the minus changes nothing in its model.
  a <- fit(y3 ~ z - x + (1 | stratum), ds)$value
  b <- fit(y3 ~ z + (1 | stratum), ds)$value
  expect_identical(deparse1(a$formula), "y3 ~ z - x + (1 | stratum)")
  expect_identical(c(unclass(brms::stancode(a$model))), c(unclass(brms::stancode(b$model))))
  expect_equal(unclass(brms::standata(a$model)), unclass(brms::standata(b$model)))
})

test_that("maihda() and compare_maihda_groups() hand brms the family of the rows it fits", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d <- brt22_data()
  families <- character(0)
  testthat::local_mocked_bindings(
    brm = function(formula, data, family, ...) {
      families <<- c(families, family$family)
      stop("no Stan model in this test")
    },
    .package = "brms")

  m <- brt22_run(maihda(y3 ~ z - x + (1 | g:r), d, engine = "brms"))
  expect_identical(families, "gaussian")
  expect_false(any(grepl("appears to be binary", m$warnings)))

  families <- character(0)
  m <- brt22_run(maihda(y1x ~ z - x + (1 | g:r), d, engine = "brms"))
  expect_identical(families, "bernoulli")
  expect_true(any(grepl("appears to be binary", m$warnings)))

  families <- character(0)
  brt22_run(compare_maihda_groups(y3 ~ z - x + (1 | g:r), d, group = "grp", engine = "brms"))
  expect_identical(families, c("gaussian", "gaussian"))

  families <- character(0)
  cmp <- brt22_run(compare_maihda_groups(y1x ~ z - x + (1 | g:r), d, group = "grp",
                                         engine = "brms"))
  expect_identical(families, c("bernoulli", "bernoulli"))
  expect_identical(attr(cmp$value, "family"), "binomial")

  families <- character(0)
  brt22_run(compare_maihda_groups(yo3 ~ z - x + (1 | g:r), d, group = "grp", engine = "brms"))
  expect_identical(families, c("cumulative", "cumulative"))
})
