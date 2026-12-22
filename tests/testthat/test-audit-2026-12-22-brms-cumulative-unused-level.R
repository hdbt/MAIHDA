# 2026-12-22 (finding F01, batch 2026-12-22-brms-cumulative-unused-level): rows handed to
# a brms fit_maihda() model whose factor columns declare a level no fitted row has. brms
# (2.23, brms:::validate_newdata()) checks every model variable of `newdata` against the
# data it was fitted on, the outcome included although no prediction reads it, and for a
# factor it compares the DECLARED levels; at fit time it drops every unused level from its
# own copy. So predict_maihda(newdata =) on either scale and
# plot_prediction_deviation_panels(data =) in both ordinal modes stopped with "New factor
# levels are not allowed" for a cumulative fit whose outcome declares a level no row has
# ('refused'), even on the very data the model was fitted on, and for rows holding a
# category the fitted rows lack. PARTIAL: as reported for the cumulative outcome, but the
# cause is brms's own check of declared levels, and it reaches further: a brms::bernoulli()
# outcome held as a factor, text or logical, and a factor covariate, context or stratum
# dimension declaring an unused level, under every brms family (lme4 predicts those rows).
#
# FIX: maihda_brms_newdata() hands brms a copy of supplied rows that leaves out an outcome
# brms holds as a factor, text or logical, as it leaves out a recoded two-level one, and
# drops the unused levels of factor columns. The deviation panel scores the observed
# categories from its own copy. Fitted-row routes, a numeric outcome and the other engines
# are unchanged.
#
# The panel codes those rows' outcome as brms codes it (maihda_prediction_panel_fit_01()):
# a brms::bernoulli() outcome brms holds as text by the labels brms recorded when fitting
# it (sorted then, so a change of collation since cannot reorder them), and one of two
# whole numbers other than 0/1 (a 1/2 coding) with the smaller the failure. It read such
# an outcome from the plotted rows' own values, so rows holding one value were not scored,
# and rows giving a text outcome as a factor with its levels in another order, or a 1/2
# code beside one the fit lacks, were scored against the inverted outcome.
#
# No Stan model is compiled except in the opt-in block: fit_maihda(empty = TRUE) returns
# the brms fit without its sampler run. brms's own newdata check is run on the copy, and a
# private subclass of such a fit returns fixed probabilities after that check, so
# predict_maihda() and the panel run their brms routes. The data and every fit are made
# inside bu22_keep_seed(), so this file leaves the random stream the later test files read
# as it found it (see setup-seed.R).

# Evaluate `expr`, under `seed` unless it is NULL, and put the caller's RNG state back.
bu22_keep_seed <- function(seed, expr) {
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

bu22_quiet <- function(expr) {
  bu22_keep_seed(NULL, suppressWarnings(suppressMessages(expr)))
}

# A brms fit without its sampler run.
bu22_fit <- function(formula, data, ...) {
  bu22_quiet(fit_maihda(formula, data = data, engine = "brms", empty = TRUE, ...))
}

# 240 people in 12 strata (g1 x g2) at five sites. The cumulative outcome r declares
# 'refused', the covariate f 'zz', the dimension g1 'zz' and the site 's9', which no row
# has; yb is a no/yes outcome declaring 'unknown', y a number.
bu22_data <- function() {
  bu22_keep_seed(5, {
    n <- 240
    d <- data.frame(g1 = factor(sample(c("a", "b", "c"), n, TRUE), levels = c("a", "b", "c", "zz")),
                    g2 = sample(c("p", "q", "s", "t"), n, TRUE),
                    x = stats::rnorm(n), stringsAsFactors = FALSE)
    lat <- 0.7 * d$x + stats::rnorm(12, sd = 0.6)[as.integer(factor(paste(d$g1, d$g2)))] +
      stats::rlogis(n)
    d$r <- factor(c("never", "rarely", "often", "always")[findInterval(lat, c(-1, 0.3, 1.5)) + 1L],
                  levels = c("refused", "never", "rarely", "often", "always"), ordered = TRUE)
    d$f <- factor(sample(c("u", "v", "w"), n, TRUE), levels = c("u", "v", "w", "zz"))
    d$site <- factor(sample(paste0("s", 1:5), n, TRUE), levels = c(paste0("s", 1:5), "s9"))
    d$y <- lat + stats::rnorm(n)
    d$yb <- factor(ifelse(lat > 0, "yes", "no"), levels = c("no", "yes", "unknown"))
    d$w <- stats::runif(n, 0.5, 2)
    d
  })
}

# Every factor column of `d` without its unused levels.
bu22_drop_unused <- function(d) {
  d[] <- lapply(d, function(x) if (is.factor(x)) droplevels(x) else x)
  d
}

bu22_validate <- function() {
  check <- get0("validate_newdata", envir = asNamespace("brms"), inherits = FALSE)
  testthat::skip_if(is.null(check), "brms has no validate_newdata()")
  check
}

# The copy of `rows` that predict_maihda() hands brms.
bu22_copy <- function(fit, rows) {
  maihda_brms_newdata(fit, maihda_prepare_prediction_data(fit, rows))
}

# brms's own check of the rows a prediction is given, as its fitted(), posterior_epred()
# and posterior_linpred() run it, on that copy: "OK", or brms's message.
bu22_brms_check <- function(fit, rows) {
  check <- bu22_validate()
  copy <- bu22_copy(fit, rows)
  tryCatch({
    check(copy, fit$model, check_response = FALSE)
    "OK"
  }, error = function(e) conditionMessage(e))
}

test_that("a cumulative brms fit takes rows whose factors declare levels no fitted row has", {
  skip_on_cran()
  skip_slow_test()
  skip_if_not_installed("brms")
  d <- bu22_data()
  fit <- bu22_fit(r ~ x + f + g1 + (1 | g1:g2), d, family = "ordinal", context = "site")
  expect_identical(levels(fit$model$data$r), c("never", "rarely", "often", "always"))
  expect_identical(levels(fit$model$data$f), c("u", "v", "w"))
  rows <- d[21:80, ]
  expect_identical(bu22_brms_check(fit, rows), "OK")
  expect_identical(bu22_brms_check(fit, d), "OK")
  # Each column alone declaring its unused level.
  for (v in c("r", "f", "g1", "site")) {
    one <- bu22_drop_unused(rows)
    one[[v]] <- rows[[v]]
    expect_identical(bu22_brms_check(fit, one), "OK", info = v)
  }
  # A level the fit never saw is still refused when a row has it.
  new_f <- bu22_drop_unused(rows)
  new_f$f <- factor(as.character(new_f$f), levels = c("u", "v", "w", "zz"))
  new_f$f[1:2] <- "zz"
  expect_match(bu22_brms_check(fit, new_f), "New factor levels are not allowed")
  new_site <- bu22_drop_unused(rows)
  new_site$site <- factor(as.character(new_site$site), levels = c(paste0("s", 1:5), "s9"))
  new_site$site[1:2] <- "s9"
  expect_match(bu22_brms_check(fit, new_site), "cannot be found in the fitted model")
  # The copy: no outcome, the unused levels gone, every value and every other column kept.
  pd <- maihda_prepare_prediction_data(fit, rows)
  copy <- maihda_brms_newdata(fit, pd)
  expect_false("r" %in% names(copy))
  for (v in c("f", "g1", "site")) {
    expect_identical(levels(copy[[v]]), levels(droplevels(pd[[v]])), info = v)
    expect_identical(as.character(copy[[v]]), as.character(pd[[v]]), info = v)
  }
  kept <- setdiff(names(pd), c("r", "f", "g1", "site", "yb"))
  expect_identical(copy[kept], pd[kept])
  # The fitted rows, and a model that is not a fit_maihda() one, are left as they are.
  expect_identical(maihda_brms_newdata(fit, pd, supplied = FALSE), pd)
  expect_identical(maihda_brms_newdata(fit$model, pd), pd)
})

test_that("rows with a category the fit lacks, a weighted fit and a bernoulli() outcome", {
  skip_on_cran()
  skip_slow_test()
  skip_if_not_installed("brms")
  d <- bu22_data()
  rows <- d[21:80, ]
  expect_true(any(rows$r == "always"))
  # brms never saw 'always' (no fitted row has it); the supplied rows do.
  lack <- bu22_fit(r ~ x + (1 | g1:g2), d[d$r != "always", ], family = "ordinal")
  expect_identical(levels(lack$model$data$r), c("never", "rarely", "often"))
  expect_identical(bu22_brms_check(lack, rows), "OK")
  weighted <- bu22_fit(r ~ x + (1 | g1:g2), d, family = "ordinal", sampling_weights = "w")
  expect_identical(bu22_brms_check(weighted, rows), "OK")
  expect_false("r" %in% names(bu22_copy(weighted, rows)))
  # brms::bernoulli(): fit_maihda() recodes nothing and brms stores the factor itself.
  bern <- bu22_fit(yb ~ x + (1 | g1:g2), d, family = brms::bernoulli())
  expect_null(bern$response_recoding)
  expect_identical(levels(bern$model$data$yb), c("no", "yes"))
  expect_identical(bu22_brms_check(bern, rows), "OK")
  expect_false("yb" %in% names(bu22_copy(bern, rows)))
})

test_that("a numeric outcome stays, and factor columns without unused levels are untouched", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d <- bu22_data()
  fit <- bu22_fit(y ~ x + f + (1 | g1:g2), d)
  rows <- d[21:80, ]
  expect_identical(bu22_brms_check(fit, rows), "OK")
  copy <- bu22_copy(fit, rows)
  expect_identical(copy$y, rows$y)
  expect_identical(levels(copy$f), c("u", "v", "w"))
  clean <- bu22_drop_unused(rows)
  pd <- maihda_prepare_prediction_data(fit, clean)
  expect_identical(maihda_brms_newdata(fit, pd), pd)
})

test_that("a bernoulli() outcome held as text or logical is left out too", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d <- bu22_data()
  d$yc <- as.character(droplevels(d$yb))
  d$yl <- d$yc == "yes"
  rows <- d[21:80, ]
  # brms keeps each outcome as it is given and checks it like a factor, so rows holding a
  # category no fitted row has ('dk') met its refusal.
  text <- bu22_fit(yc ~ x + (1 | g1:g2), d, family = brms::bernoulli())
  expect_null(text$response_recoding)
  expect_type(text$model$data$yc, "character")
  dk <- rows
  dk$yc[1:3] <- "dk"
  expect_identical(bu22_brms_check(text, dk), "OK")
  expect_false("yc" %in% names(bu22_copy(text, dk)))
  logi <- bu22_fit(yl ~ x + (1 | g1:g2), d, family = brms::bernoulli())
  expect_null(logi$response_recoding)
  expect_type(logi$model$data$yl, "logical")
  dk <- rows
  dk$yl <- ifelse(dk$yl, "TRUE", "FALSE")
  dk$yl[1:3] <- "dk"
  expect_identical(bu22_brms_check(logi, dk), "OK")
  expect_false("yl" %in% names(bu22_copy(logi, dk)))
})

test_that("the panel codes an outcome held as text, or as two other whole numbers, by the fit", {
  # A fit whose fitted outcome is `held`, as brms holds an outcome it was given as is.
  code <- function(held, x) {
    obj <- list(data = data.frame(y = held, stringsAsFactors = FALSE), formula = y ~ x)
    out <- maihda_prediction_panel_fit_01(obj, NULL, x)
    list(code = as.vector(out), unmatched = attr(out, "unmatched"))
  }
  # Text: by its sorted labels, whatever the supplied rows hold or how they declare it.
  held <- c("yes", "no", "yes")
  expect_identical(code(held, c("yes", "no", NA))$code, c(1L, 0L, NA))
  expect_identical(code(held, c("yes", "yes"))$code, c(1L, 1L))
  expect_identical(code(held, factor(c("yes", "no"), levels = c("yes", "no")))$code, c(1L, 0L))
  dk <- code(held, c("yes", "dk", "no"))
  expect_identical(dk$code, c(1L, NA, 0L))
  expect_identical(dk$unmatched, 2L)
  # A brms fit codes text by the order it recorded when it was fitted, which a change
  # of collation since cannot reorder: here the reverse of this session's sorted order.
  # A record of other labels is not the outcome's and is ignored.
  rec <- rev(levels(as.factor(c("no", "Yes"))))
  text_obj <- list(data = data.frame(y = c("no", "Yes"), stringsAsFactors = FALSE),
                   formula = y ~ x)
  fitted_as <- function(levels, x) {
    model <- structure(list(basis = list(resp_levels = levels)), class = "brmsfit")
    as.vector(maihda_prediction_panel_fit_01(text_obj, model, x))
  }
  expect_identical(fitted_as(rec, rec), c(0L, 1L))
  expect_identical(fitted_as(c("a", "b"), rec), c(1L, 0L))
  # Two whole numbers other than 0/1: the smaller is the failure.
  h12 <- c(2, 1, 2)
  expect_identical(code(h12, c(2, 1, NA))$code, c(1L, 0L, NA))
  expect_identical(code(h12, c(2, 2))$code, c(1L, 1L))
  three <- code(h12, c(2, 3))
  expect_identical(three$code, c(1L, NA))
  expect_identical(three$unmatched, 2L)
  # Controls: a factor by its levels, 0/1 numbers as themselves, and a proportion (not a
  # whole number) left to its trials.
  expect_identical(code(factor(c("b", "a"), levels = c("b", "a")), c("a", "b"))$code, c(1L, 0L))
  expect_identical(code(c(0, 1), c(1, 0, 2))$code, c(1L, 0L, NA))
  expect_identical(code(c(0.25, 0.5), c(0.25, 0.5))$code, c(NA_integer_, NA_integer_))
})

# The cut-points (-1, 0.3, 1.5) and slope 0.7 of a cumulative logit model: each row's
# category probabilities from its x, P(r <= k) = plogis(c_k - 0.7 x).
bu22_probs <- function(x) {
  cum <- stats::plogis(outer(-0.7 * x, c(-1, 0.3, 1.5), "+"))
  cbind(cum, 1) - cbind(0, cum)
}

# A cumulative fit whose fitted() and posterior_linpred() run brms's own check on the rows
# they are given and then return bu22_probs() and its linear predictor, registered on a
# private subclass.
bu22_wrap <- function(fit) {
  check <- bu22_validate()
  cls <- "bu22_brmsfit"
  rows <- function(object, newdata) {
    if (is.null(newdata)) newdata <- object$data
    check(newdata, object, check_response = FALSE)
    newdata
  }
  registerS3method("fitted", cls, function(object, newdata = NULL, ...) {
    p <- bu22_probs(rows(object, newdata)$x)
    out <- array(0, dim = c(nrow(p), 4L, ncol(p)),
                 dimnames = list(NULL, c("Estimate", "Est.Error", "Q2.5", "Q97.5"),
                                 paste0("P(Y = ", levels(object$data$r), ")")))
    out[, "Estimate", ] <- p
    out[, "Q2.5", ] <- p
    out[, "Q97.5", ] <- p
    out
  }, envir = asNamespace("stats"))
  registerS3method("posterior_linpred", cls, function(object, newdata = NULL, ...) {
    eta <- 0.7 * rows(object, newdata)$x
    matrix(eta, nrow = 5L, ncol = length(eta), byrow = TRUE)
  }, envir = asNamespace("brms"))
  class(fit$model) <- c(cls, class(fit$model))
  fit
}

# The value of an expression and its warnings.
bu22_capture <- function(expr) {
  w <- character(0)
  value <- bu22_keep_seed(NULL, withCallingHandlers(expr, warning = function(e) {
    w <<- c(w, conditionMessage(e))
    invokeRestart("muffleWarning")
  }, message = function(m) invokeRestart("muffleMessage")))
  list(value = value, warnings = w)
}

bu22_or_null <- function(expr) tryCatch(expr, error = function(e) NULL)

bu22_strata <- function(p) {
  x <- p[[2]]$data
  x[order(x$stratum), , drop = FALSE]
}

test_that("predict_maihda() and the deviation panel predict such rows from a cumulative fit", {
  skip_on_cran()
  skip_slow_test()
  skip_if_not_installed("brms")
  d <- bu22_data()
  fit <- bu22_wrap(bu22_fit(r ~ x + f + (1 | g1:g2), d, family = "ordinal", context = "site"))
  lab <- c("never", "rarely", "often", "always")
  rows <- d[21:80, ]
  p <- bu22_probs(rows$x)
  score <- drop(p %*% 1:4)
  pred <- function(nd, ...) {
    bu22_or_null(as.numeric(bu22_quiet(predict_maihda(fit, newdata = nd, ...))))
  }
  text <- rows
  for (v in c("r", "f", "site")) text[[v]] <- as.character(text[[v]])
  for (nd in list(rows, bu22_drop_unused(rows), text)) {
    expect_equal(pred(nd), score, tolerance = 1e-12)
    expect_equal(pred(nd, scale = "link"), 0.7 * rows$x, tolerance = 1e-12)
  }
  expect_equal(as.numeric(bu22_quiet(predict_maihda(fit)))[21:80], score, tolerance = 1e-12)

  # The panel codes each row's observed category by its label, 'refused' declared first.
  pnl <- rows
  pnl$stratum <- maihda_prepare_prediction_data(fit, rows)$stratum
  obs <- p[cbind(seq_len(nrow(rows)), match(as.character(rows$r), lab))]
  by_stratum <- function(v) as.numeric(tapply(v, pnl$stratum, mean))
  s <- bu22_or_null(bu22_capture(plot_prediction_deviation_panels(fit, data = pnl)))
  expect_false(is.null(s))
  expect_identical(s$warnings, character(0))
  x <- if (!is.null(s)) bu22_strata(s$value)
  expect_equal(x$surprise, by_stratum(-log(obs)), tolerance = 1e-12)
  expect_equal(x$expected_score, by_stratum(score), tolerance = 1e-12)
  e <- bu22_or_null(bu22_capture(plot_prediction_deviation_panels(
    fit, data = pnl, ordinal_mode = "expected_score")))
  expect_false(is.null(e))
  expect_identical(e$warnings, character(0))
  x <- if (!is.null(e)) bu22_strata(e$value)
  expect_equal(x$fitted, by_stratum(score), tolerance = 1e-12)
})

# A brms::bernoulli() fit whose fitted() and posterior_linpred() run brms's own check on
# the rows they are given and then return P(event) = plogis(0.5 x) and its linear
# predictor, registered on a private subclass.
bu22_wrap_bern <- function(fit) {
  check <- bu22_validate()
  cls <- "bu22_bern_brmsfit"
  rows <- function(object, newdata) {
    if (is.null(newdata)) newdata <- object$data
    check(newdata, object, check_response = FALSE)
    newdata
  }
  registerS3method("fitted", cls, function(object, newdata = NULL, ...) {
    p <- stats::plogis(0.5 * rows(object, newdata)$x)
    cbind(Estimate = p, Est.Error = 0, Q2.5 = p, Q97.5 = p)
  }, envir = asNamespace("stats"))
  registerS3method("posterior_linpred", cls, function(object, newdata = NULL, ...) {
    eta <- 0.5 * rows(object, newdata)$x
    matrix(eta, nrow = 5L, ncol = length(eta), byrow = TRUE)
  }, envir = asNamespace("brms"))
  class(fit$model) <- c(cls, class(fit$model))
  fit
}

test_that("the deviation panel scores supplied rows of a bernoulli() fit as brms codes them", {
  skip_on_cran()
  skip_slow_test()
  skip_if_not_installed("brms")
  d <- bu22_data()
  d$yc <- as.character(droplevels(d$yb))
  d$y12 <- ifelse(d$yc == "yes", 2, 1)
  rows <- d[21:80, ]
  # The panel's stratum means of |deviance residual| at P(event) = plogis(0.5 x), and
  # the same by hand over the rows whose 0/1 outcome `y01` is known.
  scored <- function(fit, nd, y01) {
    nd$stratum <- maihda_prepare_prediction_data(fit, nd)$stratum
    r <- bu22_or_null(bu22_capture(plot_prediction_deviation_panels(fit, data = nd)))
    p <- stats::plogis(0.5 * nd$x)
    res <- ifelse(y01 == 1, sqrt(-2 * log(p)), sqrt(-2 * log1p(-p)))
    x <- if (!is.null(r)) bu22_strata(r$value)
    want <- suppressWarnings(tapply(res, as.character(nd$stratum), mean, na.rm = TRUE))
    list(got = x$abs_res_dev,
         want = if (!is.null(x)) as.numeric(want[as.character(x$stratum)]),
         warnings = if (!is.null(r)) r$warnings else "error")
  }
  same <- function(s, label) {
    expect_false(is.null(s$got), label = label)
    ok <- is.finite(s$want)
    expect_equal(s$got[ok], s$want[ok], tolerance = 1e-12, label = label)
    expect_true(all(is.na(s$got[!ok])), label = label)
  }
  # Text, by its sorted labels: rows holding one value, rows giving it as a factor with
  # its levels the other way round, and rows holding a label no fitted row has.
  text <- bu22_wrap_bern(bu22_fit(yc ~ x + (1 | g1:g2), d, family = brms::bernoulli()))
  one <- rows[rows$yc == "yes", ]
  s <- scored(text, one, rep(1, nrow(one)))
  expect_identical(s$warnings, character(0))
  same(s, "text, one value")
  rev_rows <- rows
  rev_rows$yc <- factor(rev_rows$yc, levels = c("yes", "no"))
  s <- scored(text, rev_rows, as.integer(rows$yc == "yes"))
  expect_identical(s$warnings, character(0))
  same(s, "text, reversed factor")
  dk <- rows
  dk$yc[1:3] <- "dk"
  s <- scored(text, dk, ifelse(dk$yc == "dk", NA, as.integer(dk$yc == "yes")))
  expect_match(s$warnings, "not one the model was fitted on", all = FALSE)
  same(s, "text, unseen label")
  # A 1/2 coding, the smaller the failure: rows holding one code, and rows holding 2
  # beside a code no fitted row has.
  num <- bu22_wrap_bern(bu22_fit(y12 ~ x + (1 | g1:g2), d, family = brms::bernoulli()))
  two <- rows[rows$y12 == 2, ]
  s <- scored(num, two, rep(1, nrow(two)))
  expect_identical(s$warnings, character(0))
  same(s, "1/2, one code")
  three <- rows
  three$y12[three$y12 == 1] <- 3
  s <- scored(num, three, ifelse(three$y12 == 2, 1L, NA))
  expect_match(s$warnings, "not one the model was fitted on", all = FALSE)
  same(s, "1/2, unseen code")
})

test_that("a sampled cumulative brms fit predicts rows declaring unused levels", {
  # Compiles one Stan model, so OPT-IN (set MAIHDA_TEST_BRMS=true). Every reference is
  # the same fit's own predictions, so sampler quality is irrelevant.
  skip_on_cran()
  skip_if(Sys.getenv("MAIHDA_TEST_BRMS") != "true",
          "brms Stan tests are opt-in; set MAIHDA_TEST_BRMS=true to run them")
  skip_if_not_installed("brms")
  d <- bu22_data()
  fit <- bu22_quiet(fit_maihda(r ~ x + f + (1 | g1:g2), data = d, family = "ordinal",
                               engine = "brms", context = "site", chains = 1, iter = 400,
                               warmup = 200, refresh = 0, seed = 1))
  rows <- d[21:80, ]
  clean <- bu22_drop_unused(rows)
  pred <- function(...) {
    bu22_or_null(as.numeric(bu22_quiet(predict_maihda(fit, ...))))
  }
  ref <- pred(newdata = clean)
  ref_link <- pred(newdata = clean, scale = "link")
  expect_false(is.null(ref))
  expect_equal(pred(newdata = rows), ref, tolerance = 1e-12)
  expect_equal(pred(newdata = rows, scale = "link"), ref_link, tolerance = 1e-12)
  expect_equal(pred(newdata = d), pred(), tolerance = 1e-12)
  pnl <- rows
  pnl$stratum <- fit$data$stratum[21:80]
  pnl_clean <- clean
  pnl_clean$stratum <- pnl$stratum
  for (mode in c("surprise", "expected_score")) {
    r <- bu22_or_null(bu22_capture(plot_prediction_deviation_panels(
      fit, data = pnl, ordinal_mode = mode)))
    expect_false(is.null(r), info = mode)
    expect_identical(r$warnings, character(0), info = mode)
    ref_panel <- bu22_strata(bu22_quiet(plot_prediction_deviation_panels(
      fit, data = pnl_clean, ordinal_mode = mode)))
    col <- if (mode == "surprise") "surprise" else "fitted"
    x <- if (!is.null(r)) bu22_strata(r$value)
    expect_equal(x[[col]], ref_panel[[col]], tolerance = 1e-12, info = mode)
  }
})
