# 2026-12-22 (finding F01, packet 2026-12-22-family-detection-unbuildable-frame): the
# default family where base R cannot build the model frame on every row.
#
# F01. Under the lme4, ordinal and WeMix engines the automatic family and the 0/1 recoding
# read the outcome from the model frame of the formula. Where base R could not build that
# frame, as poly(x, 2) stops on a missing x, they read no outcome: an ordered outcome was
# taken as gaussian, so fit_maihda() and maihda() stopped on poly() and every group of
# compare_maihda_groups() failed, although clmm() fits the rows with an x, and
# engine = "ordinal" refused the call.
# With WeMix, whose rows already leave out a missing x, poly(log(z), 2) of a negative z did
# the same: a 0/1 outcome was fitted as gaussian and family = "binomial" was refused as an
# aggregated response. The frame is now built on the rows on which each of its variables
# has a value, the rows the ordinal and WeMix engines fit. lme4 itself still stops on
# poly(); brms and maihda_describe() read the outcome as they did.
#
# The data and every fit are made inside fdu22_keep_seed(), so this file leaves the random
# stream the later test files read as it found it (see setup-seed.R).

# Evaluate `expr`, under `seed` unless it is NULL, and put the caller's RNG state back.
fdu22_keep_seed <- function(seed, expr) {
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

fdu22_quiet <- function(expr) {
  fdu22_keep_seed(NULL, suppressWarnings(suppressMessages(expr)))
}

# The value or error of `expr` with the warnings and messages it gave on the way.
fdu22_run <- function(expr) {
  warnings <- character(0)
  messages <- character(0)
  value <- fdu22_keep_seed(NULL, withCallingHandlers(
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

# 300 rows in six strata: x is missing on 15 and z is negative on 20 others.
fdu22_data <- function(seed = 2212, n = 300) {
  fdu22_keep_seed(seed, {
    d <- data.frame(g = sample(c("a", "b", "c"), n, TRUE), r = sample(c("u", "v"), n, TRUE),
                    x = stats::rnorm(n), z = exp(stats::rnorm(n, 0, 0.5)),
                    w = stats::runif(n, 0.5, 2), grp = rep(c("A", "B"), length.out = n),
                    stringsAsFactors = FALSE)
    eta <- 0.5 * d$x + c(a = -0.4, b = 0, c = 0.5)[d$g] + c(u = -0.2, v = 0.3)[d$r]
    d$ord <- cut(eta + stats::rlogis(n), c(-Inf, -0.5, 0.7, Inf),
                 labels = c("low", "mid", "high"), ordered_result = TRUE)
    d$y01 <- as.integer(eta + stats::rlogis(n) > 0)
    d$yf <- factor(ifelse(d$y01 == 1L, "yes", "no"), levels = c("no", "yes"))
    d$cnt <- stats::rpois(n, exp(0.3 + 0.4 * eta))
    p <- sample(n)
    d$x[p[1:15]] <- NA
    d$z[p[16:35]] <- -d$z[p[16:35]]
    d$pid <- stats::rnorm(n)
    d$pid[p[36:60]] <- NA
    d
  })
}

test_that("the outcome is read where base R cannot build the frame on every row", {
  d <- fdu22_data()
  has_x <- !is.na(d$x)
  f_ord <- ord ~ poly(x, 2) + (1 | g:r)
  for (e in c("lme4", "ordinal", "wemix")) {
    resp <- fdu22_quiet(maihda_analytic_response(f_ord, d, engine = e))
    expect_identical(unname(resp), d$ord[has_x], info = e)
    expect_identical(names(resp), rownames(d)[has_x], info = e)
    expect_true(fdu22_quiet(maihda_response_is_ordinal(f_ord, d, engine = e)), info = e)
    expect_true(fdu22_quiet(maihda_response_is_binary(y01 ~ poly(x, 2) + (1 | g:r), d,
                                                      engine = e)), info = e)
    expect_false(fdu22_quiet(maihda_response_is_binary(cnt ~ poly(x, 2) + (1 | g:r), d,
                                                       engine = e)), info = e)
    expect_false(fdu22_quiet(maihda_response_is_ordinal(cnt ~ poly(x, 2) + (1 | g:r), d,
                                                        engine = e)), info = e)
  }
  # The rows are those of the keep mask, less the rows a missing context leaves out.
  d$ctx <- rep(c("k1", "k2", "k3"), length.out = nrow(d))
  d$ctx[seq(5, nrow(d), by = 25)] <- NA
  rows <- fdu22_quiet(maihda_strata_bin_rows(f_ord, d, extra_vars = "ctx", engine = "lme4"))
  expect_lt(sum(rows), sum(has_x))
  resp <- fdu22_quiet(maihda_analytic_response(f_ord, d, extra_vars = "ctx", engine = "lme4"))
  expect_identical(names(resp), rownames(d)[rows])
  # is.na(pid) has a value where pid is missing, so those rows are read.
  resp <- fdu22_quiet(maihda_analytic_response(ord ~ poly(x, 2) + is.na(pid) + (1 | g:r), d,
                                               engine = "lme4"))
  expect_identical(names(resp), rownames(d)[has_x])
  # A transformation inside poly() leaves out its own rows.
  resp <- fdu22_quiet(maihda_analytic_response(y01 ~ poly(log(z), 2) + (1 | g:r), d,
                                               engine = "wemix"))
  expect_identical(names(resp), rownames(d)[d$z > 0])
  # A frame that cannot be built on those rows either gives no outcome, as does a column
  # the data do not have.
  expect_null(fdu22_quiet(maihda_analytic_response(y01 ~ fdu22_no_such_fn(x) + (1 | g:r),
                                                   d, engine = "lme4")))
  expect_null(fdu22_quiet(maihda_analytic_response(y01 ~ poly(x, 2) + fdu22_no_such_col +
                                                     (1 | g:r), d, engine = "lme4")))
  # The frame is built on those rows only when asked to.
  expect_null(fdu22_quiet(maihda_analytic_model_frame(f_ord, d)))
  expect_identical(nrow(fdu22_quiet(maihda_analytic_model_frame(f_ord, d, value_rows = TRUE))),
                   sum(has_x))
})

test_that("fit_maihda() chooses the cumulative model beside poly(x, 2) with a missing x", {
  d <- fdu22_data()
  f <- ord ~ poly(x, 2) + (1 | g:r)
  meta <- function(...) fdu22_quiet(fit_maihda(f, d, ..., .metadata_only = TRUE))
  expect_identical(meta()$family$family, "cumulative")
  expect_identical(meta(engine = "ordinal")$family$family, "cumulative")
  # lme4 refuses it as it refuses ord ~ x.
  expect_error(meta(engine = "lme4"), "lme4 cannot fit a cumulative")
  out <- fdu22_run(fit_maihda(f, d, .metadata_only = TRUE))
  expect_true(any(grepl("ordered factor", out$warnings)))
  expect_true(any(grepl("using engine = \"ordinal\"", out$messages)))
  # A transformation inside poly() is no different.
  expect_identical(
    fdu22_quiet(fit_maihda(ord ~ poly(log(z), 2) + (1 | g:r), d,
                           .metadata_only = TRUE))$family$family,
    "cumulative")
})

test_that("maihda() and compare_maihda_groups() hand the fits the ordinal engine there", {
  d <- fdu22_data()
  f <- ord ~ poly(x, 2) + (1 | g:r)
  engines <- character(0)
  local_mocked_bindings(fit_maihda = function(formula, data, engine = "lme4", ...) {
    engines <<- c(engines, engine)
    stop("fdu22: no fit here")
  })
  out <- fdu22_run(maihda(f, d))
  expect_match(conditionMessage(out$value), "fdu22: no fit here")
  expect_true(any(grepl("outcome is an ordered factor", out$messages)))
  expect_identical(engines, "ordinal")

  engines <- character(0)
  cmp <- fdu22_quiet(compare_maihda_groups(f, d, group = "grp"))
  expect_identical(attr(cmp, "engine"), "ordinal")
  expect_identical(attr(cmp, "family"), "ordinal")
  expect_true(length(engines) > 0 && all(engines == "ordinal"))
})

test_that("clmm() fits the ordered outcome beside poly(x, 2) on the rows with an x", {
  skip_slow_test()
  skip_if_not_installed("ordinal")
  d <- fdu22_data()
  has_x <- !is.na(d$x)
  f <- ord ~ poly(x, 2) + (1 | g:r)
  fit <- fdu22_quiet(fit_maihda(f, d))
  expect_s3_class(fit, "maihda_model")
  expect_identical(fit$engine, "ordinal")
  expect_identical(nrow(fit$data), sum(has_x))
  given <- fdu22_quiet(fit_maihda(f, d, family = "ordinal"))
  expect_identical(coef(fit$model), coef(given$model))
  expect_identical(as.numeric(logLik(fit$model)), as.numeric(logLik(given$model)))
  ref <- fdu22_quiet(fit_maihda(f, d[has_x, ]))
  expect_equal(coef(fit$model), coef(ref$model), tolerance = 1e-10)
  eng <- fdu22_quiet(fit_maihda(f, d, engine = "ordinal"))
  expect_identical(coef(eng$model), coef(fit$model))
  logz <- fdu22_quiet(fit_maihda(ord ~ poly(log(z), 2) + (1 | g:r), d))
  expect_identical(nrow(logz$data), sum(d$z > 0))
  # maihda_describe() describes the rows the fit takes.
  desc <- fdu22_quiet(maihda_describe(f, d))
  expect_identical(desc$family, "cumulative")
  expect_identical(desc$overview$n_analytic, nrow(fit$data))
})

test_that("maihda() and compare_maihda_groups() fit it as given family = \"ordinal\"", {
  skip_slow_test()
  skip_if_not_installed("ordinal")
  d <- fdu22_data()
  has_x <- !is.na(d$x)
  f <- ord ~ poly(x, 2) + (1 | g:r)
  a <- fdu22_quiet(maihda(f, d))
  b <- fdu22_quiet(maihda(f, d, family = "ordinal"))
  expect_s3_class(a, "maihda_analysis")
  expect_identical(c(nrow(a$model$data), nrow(a$model_adjusted$data)),
                   rep(sum(has_x), 2))
  expect_identical(coef(a$model$model), coef(b$model$model))
  expect_identical(coef(a$model_adjusted$model), coef(b$model_adjusted$model))
  expect_identical(a$pcv[c("pcv", "var_model1", "var_model2")],
                   b$pcv[c("pcv", "var_model1", "var_model2")])
  cmp <- fdu22_quiet(compare_maihda_groups(f, d, group = "grp"))
  ref <- fdu22_quiet(compare_maihda_groups(f, d, group = "grp", family = "ordinal"))
  expect_identical(cmp$status, c("ok", "ok"))
  num <- names(ref)[vapply(ref, is.numeric, logical(1))]
  expect_identical(as.data.frame(cmp)[num], as.data.frame(ref)[num])
})

test_that("under lme4 a 0/1 outcome there is binomial and a count stays gaussian", {
  d <- fdu22_data()
  # lme4 cannot build the frame either and stops on poly(), as before.
  out <- fdu22_run(fit_maihda(y01 ~ poly(x, 2) + (1 | g:r), d))
  expect_s3_class(out$value, "error")
  expect_match(conditionMessage(out$value), "'poly'")
  expect_true(any(grepl("appears to be binary", out$warnings)))
  out <- fdu22_run(fit_maihda(cnt ~ poly(x, 2) + (1 | g:r), d))
  expect_s3_class(out$value, "error")
  expect_match(conditionMessage(out$value), "'poly'")
  expect_false(any(grepl("appears to be binary|ordered factor",
                         c(out$warnings, out$messages))))
  expect_identical(
    attr(fdu22_quiet(compare_maihda_groups(y01 ~ poly(x, 2) + (1 | g:r), d, group = "grp")),
         "family"), "binomial")
  expect_identical(
    attr(fdu22_quiet(compare_maihda_groups(cnt ~ poly(x, 2) + (1 | g:r), d, group = "grp")),
         "family"), "gaussian")
})

test_that("a WeMix fit beside poly(log(z), 2) chooses and codes the outcome on its rows", {
  d <- fdu22_data()
  meta <- function(f, ...) {
    fdu22_quiet(fit_maihda(f, d, sampling_weights = "w", .metadata_only = TRUE, ...))
  }
  expect_identical(meta(y01 ~ poly(log(z), 2) + (1 | g:r))$family$family, "binomial")
  expect_identical(meta(yf ~ poly(log(z), 2) + (1 | g:r))$family$family, "binomial")
  expect_identical(meta(cnt ~ poly(log(z), 2) + (1 | g:r))$family$family, "gaussian")
  # An ordered outcome is the cumulative model, which WeMix refuses.
  expect_error(fdu22_quiet(fit_maihda(ord ~ poly(log(z), 2) + (1 | g:r), d,
                                      sampling_weights = "w")),
               "cumulative")
  # mix() is handed the same 0/1 outcome and binomial family whether the family is given
  # or chosen; it was refused as an aggregated response when given.
  skip_if_not_installed("WeMix")  # fit_maihda() asks for it before the function mocked here
  handed <- list()
  local_mocked_bindings(maihda_fit_wemix = function(formula, data, family, ...) {
    handed[[length(handed) + 1L]] <<- list(data = data, family = family$family)
    stop("fdu22: no fit here")
  })
  f <- yf ~ poly(log(z), 2) + (1 | g:r)
  for (call in list(quote(fit_maihda(f, d, sampling_weights = "w", family = "binomial")),
                    quote(fit_maihda(f, d, sampling_weights = "w")))) {
    out <- fdu22_run(eval(call))
    expect_match(conditionMessage(out$value), "fdu22: no fit here", info = deparse1(call))
  }
  expect_length(handed, 2L)
  expect_identical(handed[[1]], handed[[2]])
  expect_identical(handed[[1]]$family, "binomial")
  kept <- rownames(handed[[1]]$data)
  expect_identical(handed[[1]]$data$yf, as.integer(d[kept, "yf"] == "yes"))
})

test_that("WeMix fits the 0/1 outcome beside poly(log(z), 2) as a binomial model", {
  skip_slow_test()
  skip_if_not_installed("WeMix")
  d <- fdu22_data()
  fit <- fdu22_quiet(fit_maihda(y01 ~ poly(log(z), 2) + (1 | g:r), d, sampling_weights = "w"))
  expect_s3_class(fit, "maihda_model")
  expect_identical(fit$engine, "wemix")
  expect_identical(fit$family$family, "binomial")
  expect_identical(nrow(fit$data), sum(d$z > 0))
})
