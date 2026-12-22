# 2026-12-21 (findings F01 and F02, packet 2026-12-21-brms-kept-rows): which rows brms
# keeps of the data it is given. brms drops a row with a missing value in any column that a
# term of its formula names, and a row where the outcome, an ordinary fixed or random-slope
# term, or the argument of a term such as s(log(x)) comes out missing. The package asked
# with rules of its own that missed some of these rows.
#
# The likelihood weights of a design-weighted fit were normalised over rows brms then
# dropped: with s(x) in the formula no fixed term was checked, and log(pos) of a negative
# outcome, (1 + log(x) | stratum) and is.na(x) were not seen. On 210 rows of which brms
# fits 150 the weights had mean 0.41 in place of 1, so the posterior was that of 0.41
# times the sample size. The auto-bin cut-points and the counts behind min_group_n took in
# rows that only a transformation makes missing when the formula also held a brms term
# (70 rows counted, 25 fitted), and so did maihda_describe()'s analytic sample, a growth
# model's id check and time centring, and a cumulative model's category check. All of them
# now ask maihda_brms_complete_rows().
#
# No Stan model is compiled: make_standata() shows the rows and weights, and
# fit_maihda(empty = TRUE) returns the brms fit without its sampler run. The data and every
# fit are made inside bk21_keep_seed(), so this file leaves the random stream the later
# test files read as it found it (see setup-seed.R).

# Evaluate `expr`, under `seed` unless it is NULL, and put the caller's RNG state back.
bk21_keep_seed <- function(seed, expr) {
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

bk21_quiet <- function(expr) {
  bk21_keep_seed(NULL, suppressWarnings(suppressMessages(expr)))
}

# A brms fit without its sampler run.
bk21_fit <- function(...) bk21_quiet(fit_maihda(..., engine = "brms", empty = TRUE))

bk21_tertiles <- function(v) as.numeric(stats::quantile(v, c(0, 1/3, 2/3, 1)))

# 300 rows in which each reason to drop a row has rows of its own: x is missing on 1-20,
# log(neg) on 21-45, log(pos) on 46-60, inc is missing on 61-70 and m on 71-75, and the
# rate cases / persons is 0 / 0 on 76-85.
bk21_data <- function(seed = 21, n = 300) {
  bk21_keep_seed(seed, {
    d <- data.frame(g = sample(c("a", "b"), n, replace = TRUE),
                    r = sample(c("p", "q", "s"), n, replace = TRUE),
                    age = round(stats::runif(n, 18, 80), 1),
                    z = stats::runif(n, 1, 9), x = stats::runif(n, 1, 9),
                    neg = stats::runif(n, 1, 9), pos = exp(stats::rnorm(n)),
                    m = sample(8:15, n, replace = TRUE),
                    school = sample(paste0("s", 1:9), n, replace = TRUE),
                    w = exp(stats::rnorm(n)), stringsAsFactors = FALSE)
    d$inc <- factor(sample(c("low", "mid", "high"), n, replace = TRUE),
                    levels = c("low", "mid", "high"), ordered = TRUE)
    d$y <- 0.2 * d$z + 0.5 * (d$g == "b") + stats::rnorm(n)
    d$k <- stats::rbinom(n, d$m, 0.4)
    d$persons <- sample(20:60, n, replace = TRUE)
    d$cases <- stats::rpois(n, 5)
    d$id <- seq_len(n)
    # The rows brms drops carry the largest weights.
    d$w[1:85] <- d$w[1:85] * 4
    d$x[1:20] <- NA
    d$neg[21:45] <- -d$neg[21:45]
    d$pos[46:60] <- -d$pos[46:60]
    d$inc[61:70] <- NA
    d$m[71:75] <- NA
    d$persons[76:85] <- 0L
    d$cases[76:85] <- 0L
    d
  })
}

bk21_without <- function(...) setdiff(1:300, c(...))

test_that("maihda_brms_complete_rows() keeps the rows brms keeps", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d <- bk21_data()
  d$stratum <- factor(paste(d$g, d$r))
  x <- 1:20
  neg <- 21:45
  pos <- 46:60
  inc <- 61:70
  m <- 71:75
  # The row numbers travel to Stan as the likelihood weights.
  cases <- list(
    list(y | weights(id) ~ x + (1 | stratum), x),
    list(y | weights(id) ~ log(neg) * z + (1 | stratum), neg),
    list(log(pos) | weights(id) ~ z + (1 | stratum), pos),
    list(cases / persons | weights(id) ~ z + (1 | stratum), 76:85),
    list(y | weights(id) ~ z + (1 + log(neg) | stratum), neg),
    list(y | weights(id) ~ z + (1 + log(neg) || stratum) + (1 | school), neg),
    list(y | weights(id) ~ z + (1 | stratum) + (1 | x), x),
    # A term that has a value where x is missing.
    list(y | weights(id) ~ is.na(x) + (1 | stratum), x),
    list(y | weights(id) ~ ifelse(is.na(x), 0, x) + (1 | stratum), x),
    # Terms base R cannot evaluate, alone and beside one it can.
    list(y | weights(id) ~ s(x) + (1 | stratum), x),
    list(y | weights(id) ~ s(log(neg), k = 5) + (1 | stratum), neg),
    list(log(pos) | weights(id) ~ s(z) + x + log(neg) + (1 | stratum), c(x, neg, pos)),
    list(y | weights(id) ~ t2(z, x) + is.na(inc) + (1 | stratum), c(x, inc)),
    list(y | weights(id) ~ s(z) + (1 + log(neg) | stratum), neg),
    list(y | weights(id) ~ mo(inc) * log(neg) + (1 | stratum), c(inc, neg)),
    list(y | weights(id) ~ gp(x) + (1 | stratum), x),
    # The id between two bars is no variable, whether or not it has a value.
    list(y | weights(id) ~ z + (1 + log(neg) |1| stratum), neg),
    list(y | weights(id) ~ z + (1 + z |x| stratum), integer(0)),
    # A term taken out with a minus drops no row. R takes out no offset.
    list(y | weights(id) ~ s(z) - x + (1 + z - log(neg) | stratum), integer(0)),
    list(y | weights(id) ~ z * x - x - log(neg) + (1 | stratum), x),
    list(y | weights(id) ~ z - offset(x) + (1 | stratum), x))
  trials <- list(
    list(k | trials(m) + weights(id) ~ z + (1 | stratum), m),
    list(k | trials(m) + weights(id) ~ log(neg) + (1 | gr(stratum)), c(neg, m)),
    list(k | trials(20) + weights(id) ~ s(z) + log(neg) + (1 | stratum), neg))
  rows_of <- function(f, family) {
    s <- bk21_quiet(brms::make_standata(f, data = d, family = family))
    as.integer(s$weights)
  }
  expect_case <- function(case, family) {
    f <- case[[1]]
    kept <- bk21_without(case[[2]])
    expect_identical(rows_of(f, family), kept, info = deparse1(f))
    expect_identical(which(bk21_quiet(maihda_brms_complete_rows(f, d))), kept,
                     info = deparse1(f))
  }
  for (case in cases) expect_case(case, "gaussian")
  for (case in trials) expect_case(case, "binomial")
})

test_that("the likelihood weights have mean 1 over the rows brms fits", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d <- bk21_data()
  d$stratum <- factor(paste(d$g, d$r))
  low <- order(d$z)[1:2]
  cases <- list(
    list(y ~ x + (1 | stratum), 1:20),
    list(y ~ s(x) + (1 | stratum), 1:20),
    list(log(pos) ~ z + (1 | stratum), 46:60),
    list(cases / persons ~ z + (1 | stratum), 76:85),
    list(y ~ z + (1 + log(neg) | stratum), 21:45),
    list(y ~ is.na(x) + (1 | stratum), 1:20),
    list(y ~ z + (1 + log(neg) |1| stratum), 21:45),
    list(y ~ s(z) - x + (1 | stratum), integer(0)),
    list(k | trials(m) ~ s(z) + log(neg) + (1 | stratum), c(21:45, 71:75)),
    # The lowest value is outside (lowest quartile limit, ...]: one row is dropped before
    # the weights are normalised, and brms, cutting the rest again, drops the next.
    list(y ~ cut(z, stats::quantile(z)) + (1 | stratum), low))
  for (case in cases) {
    f <- case[[1]]
    kept <- bk21_without(case[[2]])
    fit <- bk21_fit(f, data = d, sampling_weights = "w",
                    family = if ("k" %in% all.vars(f)) "binomial" else "gaussian")
    sw <- fit$model$data$.maihda_sw
    expect_equal(sw, d$w[kept] / mean(d$w[kept]), tolerance = 1e-12, info = deparse1(f))
    expect_identical(nrow(fit$data), length(kept), info = deparse1(f))
  }
  # Every row is complete: the weights over their mean, to the bit.
  prep <- maihda_prepare_brms_sampling_weights(d, y ~ z + (1 | stratum), "w")
  expect_identical(prep$data$.maihda_sw, d$w * 300 / sum(d$w))
  expect_true(all(prep$keep))
})

test_that("a brms fit takes the auto-bin cut-points from the rows brms fits", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d <- bk21_data()
  d$m <- 10L
  d$k <- pmin(d$k, 10L)
  # brms drops 60 old or 60 young rows. The 20 oldest and youngest stay, so a dropped row
  # still has a stratum.
  old <- order(d$age, decreasing = TRUE)[21:80]
  d$neg <- abs(d$neg)
  d$neg[old] <- -d$neg[old]
  d$x <- d$z
  d$x[order(d$age)[21:80]] <- NA
  cases <- list(
    list(k | trials(m) ~ log(neg) + (1 | g:age), "binomial", d$neg > 0),
    list(y ~ s(z) + log(neg) + (1 | g:age), "gaussian", d$neg > 0),
    list(y ~ is.na(x) + (1 | g:age), "gaussian", !is.na(d$x)))
  # The stratum of each fitted row and the size of each stratum, by label: the numbers of
  # the strata depend on every row that has one.
  strata_of <- function(fit) {
    info <- fit$strata_info
    list(row = info$label[match(fit$data$stratum, info$stratum)],
         n = info$n[order(info$label)])
  }
  for (case in cases) {
    f <- case[[1]]
    ok <- case[[3]]
    fit <- bk21_fit(f, data = d, family = case[[2]])
    expect_identical(nrow(fit$data), 240L)
    expect_equal(fit$strata_autobin_info$age$breaks, bk21_tertiles(d$age[ok]),
                 tolerance = 1e-12)
    # The strata of the rows brms fits, fitted alone.
    alone <- bk21_fit(f, data = d[ok, ], family = case[[2]])
    expect_identical(strata_of(fit), strata_of(alone))
  }

  # maihda_describe() counts the rows of a formula base R cannot evaluate the same way.
  for (case in cases[1:2]) {
    desc <- bk21_quiet(maihda_describe(case[[1]], data = d, family = case[[2]]))
    fit <- bk21_fit(case[[1]], data = d, family = case[[2]])
    st <- desc$strata[!is.na(desc$strata$stratum) & desc$strata$n > 0, ]
    fi <- fit$strata_info[match(st$stratum, fit$strata_info$stratum), ]
    expect_identical(st$label, fi$label)
    expect_equal(st$n_analytic, fi$n)
    expect_equal(desc$overview$n_analytic, 240)
  }

  # lme4 fits the rows with a missing x under is.na(x), so they set its cut-points.
  lmer_fit <- bk21_quiet(fit_maihda(cases[[3]][[1]], data = d, engine = "lme4"))
  expect_identical(nrow(lmer_fit$data), 300L)
  expect_equal(lmer_fit$strata_autobin_info$age$breaks, bk21_tertiles(d$age),
               tolerance = 1e-12)
})

test_that("maihda_strata_bin_rows() uses the rows of the engine it is given", {
  # 70 complete rows, 45 of them with a negative x.
  d <- data.frame(k = 3L, m = 10L, x = c(-(1:45), 1:25), dim1 = rep(c("a", "b"), 35))
  f <- k | trials(m) ~ log(x) + (1 | dim1)
  expect_identical(which(bk21_quiet(maihda_strata_bin_rows(f, d))), 46:70)
  expect_identical(which(bk21_quiet(maihda_strata_bin_rows(f, d, engine = "brms"))), 46:70)
  # The complete columns count for the other engines where base R cannot build the frame.
  for (engine in c("lme4", "wemix", "ordinal")) {
    expect_true(all(maihda_strata_bin_rows(f, d, engine = engine)))
  }

  d$x[1:45] <- NA
  f <- k ~ is.na(x) + (1 | dim1)
  expect_identical(which(maihda_strata_bin_rows(f, d, engine = "brms")), 46:70)
  # WeMix::mix() leaves out a row with a missing x as well.
  expect_identical(which(maihda_strata_bin_rows(f, d, engine = "wemix")), 46:70)
  for (engine in c("lme4", "ordinal")) {
    expect_true(all(maihda_strata_bin_rows(f, d, engine = engine)))
  }
  expect_true(all(maihda_strata_bin_rows(f, d)))
})

test_that("min_group_n counts the rows brms fits", {
  # No sampler runs: fit_maihda() is replaced by an lme4 fit without the covariates, which
  # records the groups it is asked for and the cut-points of their strata.
  real_fit <- fit_maihda
  fitted <- character(0)
  breaks <- NULL
  local_mocked_bindings(
    fit_maihda = function(formula, data, engine, family, context = NULL,
                          sampling_weights = NULL, ...) {
      fitted <<- c(fitted, unique(data$country))
      breaks <<- attr(data, "strata_autobin_info")$age$breaks
      real_fit(y ~ 1 + (1 | stratum), data, engine = "lme4", family = "gaussian")
    })
  d <- bk21_data()
  d$country <- rep(c("X", "Y", "W"), c(130, 130, 40))
  d$x <- d$z
  d$neg <- abs(d$neg)
  w_rows <- which(d$country == "W")[1:15]
  d$x[w_rows] <- NA
  d$neg[w_rows] <- -d$neg[w_rows]
  for (f in list(y ~ s(z) + log(neg) + (1 | g:age), y ~ is.na(x) + (1 | g:age))) {
    fitted <- character(0)
    cmp <- bk21_quiet(compare_maihda_groups(f, data = d, group = "country", engine = "brms",
                                            family = "gaussian", min_group_n = 30))
    w <- as.data.frame(cmp)[cmp$group == "W", ]
    expect_identical(w$n, 25L, info = deparse1(f))
    expect_identical(w$status, "skipped: analytic n = 25 < min_group_n = 30")
    expect_identical(unique(fitted), c("X", "Y"))
    # The shared cut-points come from the same rows.
    expect_equal(breaks, bk21_tertiles(d$age[-w_rows]), tolerance = 1e-12)
  }
})

test_that("a growth model is checked and centred on the rows brms fits", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d <- bk21_keep_seed(5, {
    d <- expand.grid(wave = 0:4, pid = 1:40)
    d$g <- c("a", "b")[1 + d$pid %% 2]
    d$r <- c("p", "q", "s")[1 + d$pid %% 3]
    d$x <- stats::runif(200, 1, 5)
    d$z <- stats::runif(200)
    d$y <- 0.3 * d$wave + stats::rnorm(200)
    d
  })
  f <- y ~ s(z) + log(x) + (1 | g:r)

  # log(x) has no value in the whole first wave: time runs from the second.
  d0 <- d
  d0$x[d0$wave == 0] <- -1
  fit <- bk21_fit(f, data = d0, id = "pid", time = "wave")
  expect_identical(nrow(fit$data), 160L)
  expect_identical(as.numeric(fit$longitudinal_info$time_center), 1)
  expect_identical(as.numeric(fit$longitudinal_info$ref_time), 1)
  # brms drops the wave under is.na(x) too, where base R keeps it.
  d0$x[d0$wave == 0] <- NA
  fit <- bk21_fit(y ~ is.na(x) + (1 | g:r), data = d0, id = "pid", time = "wave")
  expect_identical(nrow(fit$data), 160L)
  expect_identical(as.numeric(fit$longitudinal_info$time_center), 1)

  # An id found in a second stratum only on a row brms drops is one person.
  d1 <- d
  other <- which(d1$pid == 7 & d1$wave == 4)
  d1$g[other] <- setdiff(c("a", "b"), d1$g[other])
  expect_error(bk21_fit(f, data = d1, id = "pid", time = "wave"), "more than one stratum")
  d1$x[other] <- -1
  fit <- bk21_fit(f, data = d1, id = "pid", time = "wave")
  expect_identical(nrow(fit$data), 199L)
})

test_that("a cumulative brms model counts the categories of the rows brms fits", {
  skip_on_cran()
  skip_if_not_installed("brms")
  d <- bk21_data()
  d$x <- d$z
  d$neg <- abs(d$neg)
  d$rating <- factor(rep(c("lo", "mid"), 150), levels = c("lo", "mid", "hi"), ordered = TRUE)
  d$rating[1:20] <- "hi"
  d$x[1:20] <- NA
  d$neg[1:20] <- -d$neg[1:20]
  # "hi" is only found on rows brms drops.
  for (f in list(rating ~ s(z) + log(neg) + (1 | g:r), rating ~ is.na(x) + (1 | g:r))) {
    expect_error(bk21_fit(f, data = d, family = "ordinal"), "only 2 remain")
  }
  d$neg <- abs(d$neg)
  fit <- bk21_fit(rating ~ s(z) + log(neg) + (1 | g:r), data = d, family = "ordinal")
  expect_identical(nrow(fit$data), 300L)
})
