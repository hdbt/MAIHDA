# 2026-12-21 (a finding of packet 2026-12-21-describe-outcome-coding, worked on its own as
# 2026-12-21-brms-cumulative-dropped-category): a category of an ordered outcome that only
# rows brms drops have. brms counts the thresholds and names the categories on every row it
# is given that has an outcome and numbers the outcome on the rows it keeps, so such a
# category left a cumulative brms model with a threshold no row informs, and each category
# after it carried the name of the one before it. fit_maihda() hands brms the outcome over
# the categories of the rows it keeps, as the ordinal engine fits them; $original_data keeps
# every value.
#
# No Stan model is compiled: fit_maihda(empty = TRUE) returns the brms fit without its
# sampler run, and standata() shows what Stan is given. The data and every fit are made
# inside cd21_keep_seed(), so this file leaves the random stream the later test files read
# as it found it (see setup-seed.R).

# Evaluate `expr`, under `seed` unless it is NULL, and put the caller's RNG state back.
cd21_keep_seed <- function(seed, expr) {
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

cd21_quiet <- function(expr) {
  cd21_keep_seed(NULL, suppressWarnings(suppressMessages(expr)))
}

# A brms fit without its sampler run.
cd21_fit <- function(formula, data, ...) {
  cd21_quiet(fit_maihda(formula, data = data, engine = "brms", empty = TRUE, ...))
}

cd21_levels <- paste0("l", 1:4)
# The rows brms drops. They come last, so the strata of the other rows are numbered as in
# the data without them.
cd21_drop <- 298:300

# 300 people in six strata (g x r), a covariate x and an ordered outcome `ord` declared
# l1 < l2 < l3 < l4. Only the last three rows have the category `lost`, and x is missing on
# exactly those rows, so brms drops them. `w` is a sampling weight, `country` splits the
# rows in two halves.
cd21_data <- function(lost = "l2") {
  cd21_keep_seed(7, {
    n <- 300
    d <- data.frame(g = sample(c("a", "b"), n, replace = TRUE),
                    r = sample(c("p", "q", "t"), n, replace = TRUE),
                    country = rep(c("X", "Y"), each = n / 2),
                    x = stats::rnorm(n), w = stats::runif(n, 50, 150),
                    stringsAsFactors = FALSE)
    d$ord <- factor(sample(setdiff(cd21_levels, lost), n, replace = TRUE),
                    levels = cd21_levels, ordered = TRUE)
    d$ord[cd21_drop] <- lost
    d$x[cd21_drop] <- NA
    d
  })
}

# Stan's data and brms's category names of `fit`, against those of `ref`, the same model
# fitted to the data without the rows brms drops; `original` is the outcome the fit stores
# with every row of the data it was given.
cd21_expect_as_without <- function(fit, ref, cats, info, original = NULL) {
  s <- brms::standata(fit$model)
  expect_identical(as.integer(s$nthres), length(cats) - 1L, info = info)
  expect_identical(s$Y, brms::standata(ref$model)$Y, info = info)
  expect_identical(unclass(s), unclass(brms::standata(ref$model)), info = info)
  expect_identical(fit$model$family$cats, cats, info = info)
  expect_identical(fit$model$formula$family$cats, cats, info = info)
  expect_identical(levels(fit$data$ord), cats, info = info)
  if (!is.null(original)) {
    expect_identical(fit$original_data$ord, original, info = info)
  }
}

test_that("a category only dropped rows have is no category of a cumulative brms model", {
  skip_on_cran()
  skip_if_not_installed("brms")
  for (lost in c("l1", "l2", "l4")) {
    d <- cd21_data(lost)
    cats <- setdiff(cd21_levels, lost)
    fit <- cd21_fit(ord ~ x + (1 | g:r), d)
    ref <- cd21_fit(ord ~ x + (1 | g:r), d[-cd21_drop, ])
    expect_identical(fit$family$family, "cumulative", info = lost)
    # The stored data are those supplied, the rows brms drops and their category included.
    cd21_expect_as_without(fit, ref, cats, lost, original = d$ord)
    # The outcome is numbered 1..3 in the order of the fitted categories.
    expect_identical(as.integer(brms::standata(fit$model)$Y),
                     match(as.character(d$ord[-cd21_drop]), cats), info = lost)
    expect_identical(nrow(fit$original_data), 300L, info = lost)
    expect_identical(nrow(fit$data), 297L, info = lost)
    # maihda_describe() reports the categories the model has.
    expect_identical(as.character(cd21_quiet(maihda_describe(fit))$outcome_levels$level),
                     cats, info = lost)
  }
})

test_that("every spelling of a cumulative brms model fits the categories of its rows", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d <- cd21_data("l2")
  cats <- c("l1", "l3", "l4")
  without <- d[-cd21_drop, ]
  f <- ord ~ x + (1 | g:r)
  unordered <- transform(d, ord = factor(ord, ordered = FALSE))
  spellings <- list(
    ordinal = list(family = "ordinal"),
    probit = list(family = brms::cumulative("probit")),
    equidistant = list(family = brms::cumulative(threshold = "equidistant")),
    weighted = list(family = "ordinal", sampling_weights = "w"))
  for (nm in names(spellings)) {
    fit <- do.call(cd21_fit, c(list(f, d), spellings[[nm]]))
    ref <- do.call(cd21_fit, c(list(f, without), spellings[[nm]]))
    cd21_expect_as_without(fit, ref, cats, nm, original = d$ord)
  }
  fit <- cd21_fit(f, unordered, family = "ordinal")
  ref <- cd21_fit(f, without, family = "ordinal")
  cd21_expect_as_without(fit, ref, cats, "unordered", original = d$ord)
  # A context: the category is on the rows without one.
  ctx <- d
  ctx$site <- rep(c("s1", "s2", "s3"), length.out = nrow(ctx))
  ctx$x <- cd21_keep_seed(8, stats::rnorm(nrow(ctx)))
  ctx$site[cd21_drop] <- NA
  fit <- cd21_fit(f, ctx, context = "site")
  ref <- cd21_fit(f, ctx[-cd21_drop, ], context = "site")
  cd21_expect_as_without(fit, ref, cats, "context", original = d$ord)
  # brms drops the rows without x beside is.na(x), which base R keeps, and the rows where
  # log(z) has no value though every column has one.
  fit <- cd21_fit(ord ~ is.na(x) + (1 | g:r), d)
  ref <- cd21_fit(ord ~ is.na(x) + (1 | g:r), without)
  cd21_expect_as_without(fit, ref, cats, "is.na(x)", original = d$ord)
  neg <- d
  neg$z <- abs(cd21_keep_seed(9, stats::rnorm(nrow(neg)))) + 0.5
  neg$x <- cd21_keep_seed(8, stats::rnorm(nrow(neg)))
  neg$z[cd21_drop] <- -1
  fit <- cd21_fit(ord ~ log(z) + (1 | g:r), neg)
  ref <- cd21_fit(ord ~ log(z) + (1 | g:r), neg[-cd21_drop, ])
  cd21_expect_as_without(fit, ref, cats, "log(z)", original = d$ord)
  # An explicit NA level of the outcome is handed over as it is given: the fit does what
  # the fit without the rows brms drops does, a model or an error.
  na_level <- d
  na_level$ord[10:15] <- NA
  na_level$ord <- addNA(na_level$ord)
  fit <- tryCatch(cd21_fit(f, na_level, family = "ordinal"), error = function(e) e)
  ref <- tryCatch(cd21_fit(f, na_level[-cd21_drop, ], family = "ordinal"),
                  error = function(e) e)
  outcome <- function(x) if (inherits(x, "error")) conditionMessage(x) else "a model"
  expect_identical(outcome(fit), outcome(ref), info = "NA level")
  if (!inherits(fit, "error") && !inherits(ref, "error")) {
    cd21_expect_as_without(fit, ref, ref$model$family$cats, "NA level")
  }
})

test_that("a cumulative brms model with every category on its rows is handed over as it is", {
  skip_on_cran()
  skip_if_not_installed("brms")
  seen <- list()
  real_brm <- brms::brm
  local_mocked_bindings(
    brm = function(...) {
      seen[[length(seen) + 1L]] <<- list(...)$data
      real_brm(...)
    },
    .package = "brms")
  # The rows without x hold l2, which rows 1-3 have as well; l3 is declared but nobody has
  # it.
  d <- cd21_data("l2")
  d$ord[1:3] <- "l2"
  d$ord[d$ord == "l3"] <- "l4"
  fit <- cd21_fit(ord ~ x + (1 | g:r), d)
  s <- brms::standata(fit$model)
  expect_identical(as.integer(s$nthres), 2L)
  expect_identical(fit$model$family$cats, c("l1", "l2", "l4"))
  expect_identical(length(seen), 1L)
  expect_identical(seen[[1]]$ord, droplevels(d$ord))
  # Every category on the fitted rows keeps its threshold.
  d <- cd21_data("l2")
  d$ord[1:3] <- "l2"
  fit <- cd21_fit(ord ~ x + (1 | g:r), d)
  expect_identical(as.integer(brms::standata(fit$model)$nthres), 3L)
  expect_identical(fit$model$family$cats, cd21_levels)
  expect_identical(seen[[2]]$ord, d$ord)
})

test_that("a refit from the stored data and each group of a comparison fit their categories", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d <- cd21_data("l2")
  cats <- c("l1", "l3", "l4")
  fit <- cd21_fit(ord ~ x + (1 | g:r), d)
  # maihda() fits its adjusted model this way, from what the fit stores.
  adjusted <- cd21_fit(ord ~ x + g + r + (1 | stratum), fit$original_data)
  ref <- cd21_fit(ord ~ x + g + r + (1 | stratum), fit$original_data[-cd21_drop, ])
  cd21_expect_as_without(adjusted, ref, cats, "adjusted")

  # Group X has l2 on rows that are fitted, group Y on its rows without x only.
  d$ord[1:10] <- "l2"
  seen <- list()
  local_mocked_bindings(
    brm = function(formula, data, family, ...) {
      seen[[length(seen) + 1L]] <<- list(
        country = unique(data$country),
        levels = levels(data$ord),
        sdata = brms::make_standata(formula, data = data, family = family))
      stop("no sampler in this test")
    },
    .package = "brms")
  cd21_quiet(compare_maihda_groups(ord ~ x + (1 | g:r), data = d, group = "country",
                                   family = "ordinal", engine = "brms"))
  expect_identical(vapply(seen, function(s) s$country, ""), c("X", "Y"))
  expect_identical(seen[[1]]$levels, cd21_levels)
  expect_identical(as.integer(seen[[1]]$sdata$nthres), 3L)
  expect_identical(seen[[2]]$levels, cats)
  expect_identical(as.integer(seen[[2]]$sdata$nthres), 2L)
})
