# 2026-12-21 (findings F01 and F02, packet 2026-12-21-clmm-wemix-lme4-kept-rows): the rows
# the ordinal, WeMix and lme4 engines fit.
#
# F01. Where base R cannot build the model frame on every row, as poly(x, 2) stops on a
# missing x, the ordinal and WeMix engines were given the rows complete on the formula's
# columns. clmm() then left out the rows that log(z) of a negative z makes missing, after
# the fit had stored them (380 rows stored, 340 fitted), and WeMix::mix() stopped on a
# weight vector longer than its model matrix. The frame is now built on the rows on which
# each of its variables has a value. WeMix::mix() leaves out every row with a missing
# value in a column the formula names, even under is.na(x), so a WeMix fit stores, bins
# and counts those rows and chooses the family on them.
#
# F02. A variable taken out with `-`, as pid of y ~ x - pid, still kept the rows where it
# is missing out of the auto-bin cut-points, and with a ready-made stratum out of the fit
# itself. The formula now goes on without it in every engine but brms, which keeps those
# rows by itself.
#
# The data and every fit are made inside ckr21_keep_seed(), so this file leaves the random
# stream the later test files read as it found it (see setup-seed.R).

# Evaluate `expr`, under `seed` unless it is NULL, and put the caller's RNG state back.
ckr21_keep_seed <- function(seed, expr) {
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

ckr21_quiet <- function(expr) {
  ckr21_keep_seed(NULL, suppressWarnings(suppressMessages(expr)))
}

ckr21_tertiles <- function(v) as.numeric(stats::quantile(v, c(0, 1/3, 2/3, 1)))

# 300 rows: x is missing on 15, z is negative on 30 others and pid is missing on 45 others.
ckr21_data <- function(seed = 2112, n = 300) {
  ckr21_keep_seed(seed, {
    d <- data.frame(g = sample(c("a", "b"), n, TRUE), r = sample(c("p", "q", "s"), n, TRUE),
                    age = round(stats::runif(n, 18, 80), 1), x = stats::rnorm(n),
                    z = stats::runif(n, 1, 9), w = stats::runif(n, 0.5, 2),
                    pid = stats::rnorm(n), stringsAsFactors = FALSE)
    eta <- 0.5 * d$x + 0.3 * log(d$z) + 0.6 * (d$g == "b") + 0.4 * (d$r == "q")
    d$y <- eta + stats::rnorm(n)
    d$y01 <- stats::rbinom(n, 1, stats::plogis(eta - 0.6))
    d$ord <- cut(eta + stats::rlogis(n), c(-Inf, -0.5, 0.8, 2, Inf),
                 labels = paste0("l", 1:4), ordered_result = TRUE)
    p <- sample(n)
    d$x[p[1:15]] <- NA
    d$z[p[16:45]] <- -d$z[p[16:45]]
    d$pid[p[46:90]] <- NA
    d
  })
}

# The same rows with no missing value but in pid.
ckr21_pid_data <- function() {
  d <- ckr21_data()
  d$x[is.na(d$x)] <- 0
  d$z <- abs(d$z)
  d
}

test_that("the keep mask is built where base R cannot build the frame on every row", {
  d <- ckr21_data()
  has_x <- !is.na(d$x)
  has_pid <- !is.na(d$pid)
  ok <- has_x & d$z > 0
  mask <- function(f) ckr21_quiet(maihda_analytic_keep_mask(f, d))
  expect_identical(mask(y ~ poly(x, 2) + log(z) + (1 | g)), ok)
  # A transformation inside poly() makes its own rows missing.
  expect_identical(mask(y ~ poly(log(z), 2) + x + (1 | g)), ok)
  # is.na(pid) has a value where pid is missing, as clmm() and lmer() see it, and
  # x / sd(x) has one where x has one, although sd(x) is NA over all rows.
  expect_identical(mask(y ~ poly(x, 2) + is.na(pid) + (1 | g)), has_x)
  expect_identical(mask(y ~ poly(pid, 2) + I(x / sd(x)) + (1 | g)), has_x & has_pid)
  # A frame that cannot be built on any rows gives NULL, for the callers' own rule.
  expect_null(mask(y ~ ckr21_no_such_function(x) + (1 | g)))
  # A frame base R builds on every row is left as it is.
  expect_identical(mask(y ~ x + log(z) + is.na(pid) + (1 | g)), ok)
})

test_that("maihda_strata_bin_rows() takes the rows WeMix::mix() keeps", {
  d <- ckr21_data()
  has_x <- !is.na(d$x)
  has_pid <- !is.na(d$pid)
  f <- y ~ x + is.na(pid) + (1 | g)
  expect_identical(maihda_strata_bin_rows(f, d, engine = "wemix"), has_x & has_pid)
  for (engine in c("lme4", "ordinal")) {
    expect_identical(maihda_strata_bin_rows(f, d, engine = engine), has_x)
  }
  expect_identical(maihda_strata_bin_rows(f, d), has_x)
  w <- d$w
  w[1:3] <- 0
  expect_identical(
    maihda_strata_bin_rows(f, d, weights = maihda_sampling_weight_mask(w), engine = "wemix"),
    has_x & has_pid & w > 0)
  # mix() evaluates poly(x, 2) on the rows with an x only.
  expect_identical(
    ckr21_quiet(maihda_strata_bin_rows(y ~ poly(x, 2) + log(z) + (1 | g), d,
                                       engine = "wemix")),
    has_x & d$z > 0)
  expect_identical(maihda_wemix_named_rows(y ~ 1 + (1 | g), d), rep(TRUE, nrow(d)))
})

test_that("an ordinal fit stores the rows clmm() fits where poly() meets a missing value", {
  skip_slow_test()
  skip_if_not_installed("ordinal")
  d <- ckr21_data()
  ok <- !is.na(d$x) & d$z > 0
  f <- ord ~ poly(x, 2) + log(z) + (1 | g:age)
  fit <- ckr21_quiet(fit_maihda(f, d, family = "ordinal"))
  expect_identical(nrow(fit$data), sum(ok))
  expect_identical(length(fit$model$fitted.values), sum(ok))
  expect_identical(sum(fit$strata_info$n), sum(ok))
  expect_equal(fit$strata_autobin_info$age$breaks, ckr21_tertiles(d$age[ok]),
               tolerance = 1e-12)
  expect_false(anyNA(unlist(ckr21_quiet(predict_maihda(fit)))))
  ref <- ckr21_quiet(fit_maihda(f, d[ok, ], family = "ordinal"))
  expect_equal(coef(fit$model), coef(ref$model), tolerance = 1e-10)
  expect_identical(
    ckr21_quiet(maihda_describe(f, d, family = "ordinal"))$overview$n_analytic, sum(ok))

  # clmm() keeps a row with a missing pid under is.na(pid), as it does without poly().
  has_x <- !is.na(d$x)
  g <- ord ~ poly(x, 2) + is.na(pid) + (1 | g:r)
  isna <- ckr21_quiet(fit_maihda(g, d, family = "ordinal"))
  expect_identical(nrow(isna$data), sum(has_x))
  expect_identical(length(isna$model$fitted.values), sum(has_x))
  expect_identical(
    ckr21_quiet(maihda_describe(g, d, family = "ordinal"))$overview$n_analytic, sum(has_x))
})

test_that("a WeMix fit takes the rows mix() fits", {
  skip_slow_test()
  skip_if_not_installed("WeMix")
  d <- ckr21_data()
  ok <- !is.na(d$x) & d$z > 0
  f <- y ~ poly(x, 2) + log(z) + (1 | g:age)
  fit <- ckr21_quiet(fit_maihda(f, d, sampling_weights = "w"))
  expect_identical(nrow(fit$data), sum(ok))
  expect_identical(length(fit$model$resid), sum(ok))
  expect_equal(fit$strata_autobin_info$age$breaks, ckr21_tertiles(d$age[ok]),
               tolerance = 1e-12)
  ref <- ckr21_quiet(fit_maihda(f, d[ok, ], sampling_weights = "w"))
  expect_equal(fit$model$coef, ref$model$coef, tolerance = 1e-10)

  # mix() leaves out the rows where pid is missing although the term has a value there.
  d$x[is.na(d$x)] <- 0
  kept <- !is.na(d$pid)
  f <- y ~ ifelse(is.na(pid), 0, pid) + x + (1 | g:age)
  fit <- ckr21_quiet(fit_maihda(f, d, sampling_weights = "w"))
  expect_identical(nrow(fit$data), sum(kept))
  expect_identical(length(fit$model$resid), sum(kept))
  expect_identical(sum(fit$strata_info$n), sum(kept))
  expect_equal(fit$strata_autobin_info$age$breaks, ckr21_tertiles(d$age[kept]),
               tolerance = 1e-12)
  expect_identical(
    ckr21_quiet(maihda_describe(f, d, sampling_weights = "w"))$overview$n_analytic,
    sum(kept))
  expect_identical(ckr21_quiet(maihda_describe(f, d))$overview$n_analytic, nrow(d))
})

test_that("a WeMix fit chooses the family on the rows mix() fits", {
  d <- ckr21_data()
  f <- y01 ~ poly(x, 2) + (1 | g:r)
  # The family is chosen before the fit, so the metadata of the fit show it.
  meta <- ckr21_quiet(fit_maihda(f, d, sampling_weights = "w", .metadata_only = TRUE))
  expect_identical(meta$family$family, "binomial")
  expect_identical(ckr21_quiet(maihda_describe(f, d, sampling_weights = "w"))$family,
                   "binomial")
})

test_that("a WeMix comparison chooses the family on the rows mix() fits", {
  skip_slow_test()
  skip_if_not_installed("WeMix")
  d <- ckr21_data()
  cmp <- ckr21_quiet(compare_maihda_groups(y01 ~ poly(x, 2) + (1 | g:r), d, group = "r",
                                           sampling_weights = "w"))
  expect_identical(attr(cmp, "family"), "binomial")
})

test_that("maihda_drop_removed_terms() takes out only the variables no term uses", {
  rewritten <- list(
    "y ~ x + (1 | stratum)" = y ~ x - pid + (1 | stratum),
    "y ~ 1 + (1 | g:age)" = y ~ 1 - pid + (1 | g:age),
    "cbind(k, m) ~ x + (1 | g)" = cbind(k, m) ~ x - poly(pid, 2) + (1 | g),
    "y ~ x + (1 | g)" = y ~ -pid + x + (1 | g),
    "y ~ x + (1 | g)" = y ~ x - (pid + q) + (1 | g),
    "y ~ x + (1 | g)" = y ~ x - log(pid) - q + (1 | g),
    "y ~ 0 + x + (1 | g)" = y ~ 0 + x - pid + (1 | g),
    "y ~ (1 | g)" = y ~ -pid + (1 | g),
    # Spellings no single `- term` takes out: stats::update() writes them.
    "y ~ x + (1 | g)" = y ~ x - pid - pid + (1 | g),
    "y ~ x + (1 | g)" = y ~ x + pid - pid + (1 | g),
    "y ~ x + (1 | g)" = y ~ (x - pid) + (1 | g),
    "y ~ x + (1 | g)" = y ~ x * pid - pid - x:pid + (1 | g),
    "y ~ x + (1 | g)" = y ~ x - -pid + (1 | g),
    # Only the `- pid` goes: clmm() still refuses an offset inside an interaction.
    "y ~ x + (1 | stratum) + z:offset(off)" = y ~ x - pid + (1 | stratum) + z:offset(off))
  for (i in seq_along(rewritten)) {
    expect_identical(deparse1(maihda_drop_removed_terms(rewritten[[i]])), names(rewritten)[i])
  }
  env <- new.env()
  f <- y ~ x - pid + (1 | g)
  environment(f) <- env
  expect_identical(environment(maihda_drop_removed_terms(f)), env)
  unchanged <- list(y ~ x * z - x:z + (1 | g), y ~ a * b - b + (1 | g),
                    y ~ x - 1 + (1 | g), y ~ x - offset(q) + (1 | g),
                    y ~ x + (1 | stratum) - offset(off), y ~ x + (1 | stratum) + z:offset(off),
                    y ~ x + (1 | stratum) + z * offset(off), y ~ x - (1 | school) + (1 | g),
                    y ~ . - pid + (1 | stratum), y ~ x + (1 | g),
                    # With an offset only a `- term` is taken out, and here none alone.
                    y ~ x + offset(q) - pid - pid + (1 | g))
  for (f in unchanged) {
    expect_identical(maihda_drop_removed_terms(f), f)
  }
  expect_identical(maihda_drop_removed_terms("y ~ x - pid"), "y ~ x - pid")
  expect_identical(maihda_drop_removed_terms(~ x - pid), ~ x - pid)
})

test_that("an offset clmm cannot read is still refused beside a removed variable", {
  skip_if_not_installed("ordinal")
  d <- ckr21_pid_data()
  d$off <- log(d$z)
  ds <- ckr21_quiet(make_strata(d, c("g", "r")))$data
  for (f in list(ord ~ x + (1 | stratum) + z:offset(off) - pid,
                 ord ~ x - pid + (1 | stratum) - offset(off))) {
    expect_error(ckr21_quiet(fit_maihda(f, ds, engine = "ordinal")),
                 "cannot be moved ahead of the random-effect term")
  }
})

test_that("a variable taken out with a minus drops no row", {
  skip_slow_test()
  d <- ckr21_pid_data()
  fit <- ckr21_quiet(fit_maihda(y ~ x - pid + (1 | g:age), d))
  ref <- ckr21_quiet(fit_maihda(y ~ x + (1 | g:age), d))
  expect_identical(nrow(fit$data), nrow(d))
  expect_equal(fit$strata_autobin_info$age$breaks, ckr21_tertiles(d$age), tolerance = 1e-12)
  expect_equal(lme4::fixef(fit$model), lme4::fixef(ref$model), tolerance = 1e-10)

  desc <- ckr21_quiet(maihda_describe(y ~ x - pid + (1 | g:age), d))
  expect_identical(desc$overview$n_analytic, nrow(d))
  expect_identical(desc$strata$n,
                   ckr21_quiet(maihda_describe(y ~ x + (1 | g:age), d))$strata$n)

  ds <- ckr21_quiet(make_strata(d, c("g", "r")))$data
  pre <- ckr21_quiet(fit_maihda(y ~ x - pid + (1 | stratum), ds))
  expect_identical(stats::nobs(pre$model), nrow(d))
  expect_identical(deparse1(pre$formula), "y ~ x + (1 | stratum)")
  an <- ckr21_quiet(maihda(y ~ x - pid + (1 | stratum), ds))
  expect_identical(stats::nobs(an$model$model), nrow(d))
  expect_identical(stats::nobs(an$model_adjusted$model), nrow(d))
  expect_equal(unlist(an$pcv), unlist(ckr21_quiet(maihda(y ~ x + (1 | g:r), d))$pcv),
               tolerance = 1e-8)
})

test_that("maihda() chooses the engine on the rows a removed variable misses", {
  skip_if_not_installed("ordinal")
  d <- ckr21_pid_data()
  # Two categories where pid has a value, four over all rows.
  d$ord[!is.na(d$pid)] <- ifelse(d$ord[!is.na(d$pid)] <= "l2", "l1", "l2")
  d$ord[is.na(d$pid)][1:20] <- rep(c("l3", "l4"), 10)
  an <- ckr21_quiet(maihda(ord ~ x - pid + (1 | g:r), d))
  expect_s3_class(an$model$model, "clmm")
  expect_identical(length(an$model$model$fitted.values), nrow(d))
})

test_that("compare_maihda_groups() keeps the rows a removed variable misses", {
  d <- ckr21_pid_data()
  cmp <- ckr21_quiet(compare_maihda_groups(y ~ x - pid + (1 | g:age), d, group = "r"))
  ref <- ckr21_quiet(compare_maihda_groups(y ~ x + (1 | g:age), d, group = "r"))
  expect_identical(cmp$n, ref$n)
  expect_equal(cmp$vpc, ref$vpc, tolerance = 1e-10)
})

test_that("the ordinal and WeMix engines keep the rows a removed variable misses", {
  skip_if_not_installed("ordinal")
  skip_if_not_installed("WeMix")
  d <- ckr21_pid_data()
  ds <- ckr21_quiet(make_strata(d, c("g", "r")))$data
  ord <- ckr21_quiet(fit_maihda(ord ~ x - pid + (1 | stratum), ds, family = "ordinal"))
  expect_identical(nrow(ord$data), nrow(d))
  expect_identical(length(ord$model$fitted.values), nrow(d))
  wmx <- ckr21_quiet(fit_maihda(y ~ x - pid + (1 | g:age), d, sampling_weights = "w"))
  expect_identical(nrow(wmx$data), nrow(d))
  expect_equal(wmx$strata_autobin_info$age$breaks, ckr21_tertiles(d$age), tolerance = 1e-12)
})

test_that("a growth model on a ready-made stratum keeps the rows a removed variable misses", {
  long <- ckr21_keep_seed(7, {
    L <- data.frame(id = rep(1:100, each = 3), wave = rep(0:2, 100))
    L$g <- rep(sample(c("a", "b"), 100, TRUE), each = 3)
    L$r <- rep(sample(c("p", "q"), 100, TRUE), each = 3)
    L$y <- stats::rnorm(300) + 0.3 * L$wave
    L$pid <- ifelse(L$wave == 0, NA, stats::rnorm(300))
    L
  })
  long <- ckr21_quiet(make_strata(long, c("g", "r")))$data
  fit <- ckr21_quiet(fit_maihda(y ~ 1 - pid + (1 | stratum), long, id = "id", time = "wave"))
  ref <- ckr21_quiet(fit_maihda(y ~ (1 | stratum), long, id = "id", time = "wave"))
  expect_identical(stats::nobs(fit$model), 300L)
  expect_equal(lme4::fixef(fit$model), lme4::fixef(ref$model), tolerance = 1e-10)
})

test_that("brms gets a formula with a removed variable as written", {
  skip_if_not_installed("brms")
  d <- ckr21_pid_data()
  ds <- ckr21_quiet(make_strata(d, c("g", "r")))$data
  fit <- ckr21_quiet(fit_maihda(y ~ x - pid + (1 | stratum), ds, engine = "brms",
                                empty = TRUE))
  expect_identical(deparse1(fit$formula), "y ~ x - pid + (1 | stratum)")
  expect_identical(nrow(fit$data), nrow(d))
})
