# 2026-12-21 (finding F01, packet 2026-12-21-weighted-cumulative-brms): sampling weights in
# a cumulative (ordinal) brms model. fit_maihda() put its weights() term beside the outcome
# before it prepared the outcome of a cumulative model, which has to be a bare column, so
# every such call stopped with "needs a single outcome column as the response", the one the
# ordinal engine recommends for a weighted cumulative model included. The outcome is now
# prepared first, and read past the weights() term in the stored formula of a weighted fit,
# which maihda() refits for its null and adjusted models.
#
# No Stan model is compiled: fit_maihda(empty = TRUE) returns the brms fit without its
# sampler run, and standata() shows what Stan is given. The data and every fit are made
# inside wc21_keep_seed(), so this file leaves the random stream the later test files read
# as it found it (see setup-seed.R).

# Evaluate `expr`, under `seed` unless it is NULL, and put the caller's RNG state back.
wc21_keep_seed <- function(seed, expr) {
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

wc21_quiet <- function(expr) {
  wc21_keep_seed(NULL, suppressWarnings(suppressMessages(expr)))
}

# A brms fit without its sampler run.
wc21_fit <- function(formula, data, ...) {
  wc21_quiet(fit_maihda(formula, data = data, engine = "brms", empty = TRUE, ...))
}

# 240 people in six strata. `k` is the category of `r`, whose first declared level nobody
# has. x is missing on rows 1-6, the weight is unusable on 7-12 and the outcome missing on
# 13-16, so a weighted fit has rows 17-240. The weights are those of a population of
# thousands and three times as large in the top category.
wc21_data <- function() {
  wc21_keep_seed(11, {
    n <- 240
    d <- data.frame(g1 = sample(c("a", "b", "c"), n, replace = TRUE),
                    g2 = sample(c("p", "q"), n, replace = TRUE),
                    country = sample(c("X", "Y"), n, replace = TRUE),
                    x = stats::rnorm(n), stringsAsFactors = FALSE)
    d$k <- findInterval(0.6 * d$x + 0.8 * (d$g1 == "b") + stats::rlogis(n), c(-0.6, 0.9)) + 1L
    d$r <- factor(c("never", "rarely", "often")[d$k],
                  levels = c("refused", "never", "rarely", "often"), ordered = TRUE)
    d$w <- 250 * exp(stats::rnorm(n, sd = 0.4)) * ifelse(d$k == 3L, 3, 1)
    d$x[1:6] <- NA
    d$w[7:12] <- c(0, NA, -1, Inf, NaN, 0)
    d$r[13:16] <- NA
    d
  })
}

# What Stan is given for the rows `own` of the data: the categories 1, 2, 3 of the three in
# use, two thresholds, and the weights with mean 1 over these rows.
wc21_expect_weighted <- function(fit, own, info) {
  s <- brms::standata(fit$model)
  expect_identical(as.integer(s$Y), own$k, info = info)
  expect_identical(as.integer(s$nthres), 2L, info = info)
  expect_equal(as.numeric(s$weights), own$w / mean(own$w), tolerance = 1e-12, info = info)
  expect_identical(levels(fit$data$r), c("never", "rarely", "often"), info = info)
}

test_that("sampling weights enter a cumulative brms model", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d <- wc21_data()
  own <- d[17:240, ]
  fit <- wc21_fit(r ~ x + (1 | g1:g2), d, family = "ordinal", sampling_weights = "w")
  wc21_expect_weighted(fit, own, "ordinal")
  expect_identical(fit$family$family, "cumulative")
  # The model brms builds from the same rows and weights written out.
  own$sw <- own$w / mean(own$w)
  own$stratum <- paste(own$g1, own$g2)
  code <- wc21_quiet(brms::make_stancode(r | weights(sw) ~ x + (1 | stratum), data = own,
                                         family = brms::cumulative()))
  expect_identical(as.character(brms::stancode(fit$model)), as.character(code))
})

test_that("every spelling of a weighted cumulative brms model is fitted", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d <- wc21_data()
  f <- r ~ x + (1 | g1:g2)
  unordered <- transform(d, r = factor(r, ordered = FALSE))
  fits <- list(
    detected = wc21_fit(f, d, sampling_weights = "w"),
    unordered = wc21_fit(f, unordered, family = "ordinal", sampling_weights = "w"),
    probit = wc21_fit(f, d, family = brms::cumulative("probit"), sampling_weights = "w"))
  for (nm in names(fits)) {
    wc21_expect_weighted(fits[[nm]], d[17:240, ], nm)
    expect_identical(fits[[nm]]$family$link, if (nm == "probit") "probit" else "logit",
                     info = nm)
  }
})

test_that("a weighted cumulative fit can be refitted from what it stores", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d <- wc21_data()
  fit <- wc21_fit(r ~ x + (1 | g1:g2), d, family = "ordinal", sampling_weights = "w")
  # The data as supplied, with the outcome as an unweighted fit stores it.
  plain <- wc21_fit(r ~ x + (1 | g1:g2), d, family = "ordinal")
  expect_identical(fit$original_data, plain$original_data)
  expect_identical(nrow(fit$original_data), 240L)
  expect_identical(nrow(fit$data), 224L)

  # maihda() fits its adjusted model this way: the stored formula has the weights() term.
  expect_identical(deparse1(fit$formula), "r | weights(.maihda_sw) ~ x + (1 | stratum)")
  adjusted <- wc21_fit(r | weights(.maihda_sw) ~ x + g1 + g2 + (1 | stratum),
                       fit$original_data, family = "ordinal", sampling_weights = "w")
  wc21_expect_weighted(adjusted, d[17:240, ], "adjusted")
  expect_identical(deparse1(adjusted$formula[[2]]), "r | weights(.maihda_sw)")
})

test_that("compare_maihda_groups() weights a cumulative brms model within each group", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d <- wc21_data()
  own <- d[17:240, ]
  seen <- list()
  local_mocked_bindings(
    brm = function(formula, data, ...) {
      seen[[length(seen) + 1L]] <<- data
      stop("no sampler in this test")
    },
    .package = "brms")
  wc21_quiet(compare_maihda_groups(r ~ x + (1 | g1:g2), data = d, group = "country",
                                   family = "ordinal", engine = "brms",
                                   sampling_weights = "w"))
  expect_identical(vapply(seen, function(s) unique(s$country), ""), c("X", "Y"))
  for (s in seen) {
    grp <- own[own$country == s$country[1], ]
    expect_identical(as.integer(s$r), grp$k)
    expect_equal(s$.maihda_sw, grp$w / mean(grp$w), tolerance = 1e-12)
  }
})

test_that("a category found only on rows without a usable weight stops the call", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d <- wc21_data()
  f <- r ~ x + (1 | g1:g2)
  top <- which(d$k == 3L)
  no_weight <- d
  no_weight$w[top] <- 0
  expect_error(wc21_fit(f, no_weight, family = "ordinal", sampling_weights = "w"),
               "only 2 remain .* non-positive sampling weight.* unusable weights")
  # Without weights the rows are fitted, and the message speaks of missing data only.
  expect_identical(nrow(wc21_fit(f, no_weight, family = "ordinal")$data), 230L)
  d$x[top] <- NA
  err <- tryCatch(wc21_fit(f, d, family = "ordinal"), error = conditionMessage)
  expect_match(err, "only 2 remain")
  expect_false(grepl("weight", err))
})

test_that("an outcome with a brms addition term is refused in a cumulative model", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d <- wc21_data()
  for (f in list(r | weights(w) ~ x + (1 | g1:g2), r | thres(2) ~ x + (1 | g1:g2))) {
    expect_error(wc21_fit(f, d, family = "ordinal"), "single outcome column")
    expect_error(wc21_fit(f, d, family = "ordinal", sampling_weights = "w"),
                 "single outcome column")
  }
})
