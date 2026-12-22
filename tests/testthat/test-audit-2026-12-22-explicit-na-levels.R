# 2026-12-22 (findings F01 to F04, packet 2026-12-22-explicit-na-levels).
#
# A factor can hold NA as a level of its own (addNA()). is.na() does not see it, so the
# rows stayed in every fit and each engine read the level its own way.
# F01: a context with such a level: lme4 fitted its rows with no context effect, so they
# set the intercept, and brms took the level as a unit; maihda_describe() listed it.
# F02: a hand-built stratum column the same way; the ordinal and WeMix engines and
# maihda_describe() stopped.
# F03: a two-level outcome with such a level was not binary under the default family,
# and glmer counted the level as events under family = "binomial".
# F04: the family detection and the auto-bin cut-points read the rows that the NA level
# of a stratum dimension or of the outcome takes out of the model.
# Beside them: an id, an ordered outcome, stepwise_pcv() and pcv_importance().
#
# The level counts as a missing value in the outcome, in every grouping column of the
# formula, in the context, the id and the group, and one message names those columns; a
# covariate keeps it. The oracle is the same data with a plain NA in its place: the fit
# is the same. Every random draw runs inside na22_keep_seed(), so this file leaves the
# random stream the later test files read as it found it (see setup-seed.R).

# Evaluate `expr` under `seed` and put the caller's RNG state back.
na22_keep_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    if (had) {
      assign(".Random.seed", old, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }, add = TRUE)
  set.seed(seed)
  force(expr)
}

na22_quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# The value of `expr` and the messages that name an explicit NA level.
na22_run <- function(expr) {
  msgs <- character(0)
  value <- withCallingHandlers(suppressWarnings(expr), message = function(m) {
    msgs <<- c(msgs, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  list(value = value, na = grep("explicit NA level", msgs, value = TRUE, fixed = TRUE))
}

# The message of `fn` naming `counts`, the rows in each column's NA level.
na22_message <- function(fn, counts) {
  paste0(fn, "(): an explicit NA level counts as a missing value: ",
         paste(sprintf("'%s' (%d %s)", names(counts), as.integer(counts),
                       ifelse(counts == 1, "row", "rows")), collapse = ", "), ".\n")
}

# 400 rows of a 2 x 3 design: a context `s` of 12 units, missing on the rows of a
# thirteenth unit whose effect is large, a continuous outcome `y` and a 0/1 `event`.
na22_data <- function(n = 400) {
  na22_keep_seed(2212, {
    k <- sample(13, n, replace = TRUE)
    d <- data.frame(g = sample(c("a", "b"), n, replace = TRUE),
                    r = sample(c("p", "q", "t"), n, replace = TRUE),
                    x = stats::rnorm(n), w = stats::runif(n, 0.5, 2),
                    stringsAsFactors = FALSE)
    d$s <- ifelse(k == 13, NA, paste0("s", 1:12)[k])
    d$y <- 0.3 * d$x + 0.4 * (d$g == "b") + c(stats::rnorm(12, 0, 0.8), 2.5)[k] +
      stats::rnorm(n)
    d$event <- stats::rbinom(n, 1, stats::plogis(-0.2 + 0.5 * d$x + 0.6 * (d$g == "b")))
    d
  })
}

# `d` with the column `v` as a factor whose missing values are a plain NA (`plain`) or
# an explicit NA level (`na_level`).
na22_pair <- function(d, v, values = d[[v]], ordered = FALSE) {
  plain <- d
  plain[[v]] <- factor(values, ordered = ordered)
  na_level <- d
  na_level[[v]] <- addNA(factor(values, ordered = ordered))
  list(plain = plain, na_level = na_level)
}

# The two lme4 fits hold the same rows and estimates.
na22_expect_same_lme4 <- function(fit, ref) {
  expect_identical(stats::nobs(fit$model), stats::nobs(ref$model))
  expect_identical(lme4::ngrps(fit$model), lme4::ngrps(ref$model))
  expect_identical(lme4::fixef(fit$model), lme4::fixef(ref$model))
  expect_identical(as.data.frame(lme4::VarCorr(fit$model)),
                   as.data.frame(lme4::VarCorr(ref$model)))
  expect_identical(lapply(fit$data, identity), lapply(ref$data, identity))
  expect_identical(rownames(fit$data), rownames(ref$data))
  expect_identical(fit$family$family, ref$family$family)
}

# The description without its call and without the $warnings line naming the columns
# whose explicit NA level counts as a missing value.
na22_without_na_line <- function(desc) {
  w <- desc$warnings
  kept <- w$check != "explicit_na_level"
  desc$warnings <- data.frame(check = w$check[kept], message = w$message[kept],
                              stringsAsFactors = FALSE)
  desc[names(desc) != "call"]
}

na22_na_line <- function(desc) {
  desc$warnings$message[desc$warnings$check == "explicit_na_level"]
}

test_that("an explicit NA level becomes a missing value and nothing else changes", {
  convert <- maihda_na_levels_as_missing
  d <- data.frame(id = 1:5)
  d$x <- factor(c("b", NA, "a", "b", NA), levels = c("b", NA, "a"), exclude = NULL)
  # The fifth value of `o` is a missing value beside the level.
  d$o <- structure(addNA(factor(c("l1", "l3", NA, "l2", "l1"), ordered = TRUE)),
                   label = "a score")
  is.na(d$o) <- 5
  d$unused <- addNA(factor(c("u", "v", "u", "v", "u")))
  d$chr <- c("a", NA, "b", "c", NA)
  d$plain <- factor(c("u", NA, "v", "u", "v"))
  d$covariate <- addNA(factor(c("c1", NA, "c2", "c1", "c2")))
  d$matrix <- d$x
  contrasts(d$matrix) <- stats::contr.sum(3)
  d$named <- d$x
  attr(d$named, "contrasts") <- "contr.sum"
  vars <- c("x", "o", "unused", "chr", "plain", "matrix", "named", "absent")
  run <- na22_run(convert(d, vars, "fit_maihda()"))
  out <- run$value$data
  expect_identical(run$na, paste(
    "fit_maihda(): an explicit NA level counts as a missing value: 'x' (2 rows),",
    "'o' (1 row), 'matrix' (2 rows), 'named' (2 rows).\n"))
  expect_identical(run$value$na_levels, c(x = 2L, o = 1L, matrix = 2L, named = 2L))
  expect_identical(out$x, factor(c("b", NA, "a", "b", NA), levels = c("b", "a")))
  expect_identical(out$o, structure(factor(c("l1", "l3", NA, "l2", NA), ordered = TRUE),
                                    label = "a score"))
  expect_identical(out$unused, factor(c("u", "v", "u", "v", "u")))
  expect_identical(out[c("id", "chr", "plain", "covariate")],
                   d[c("id", "chr", "plain", "covariate")])
  # A contrasts matrix spans the old levels and goes; a contrasts function stays.
  expect_identical(out$matrix, out$x)
  expect_identical(attr(out$named, "contrasts"), "contr.sum")
  # The data frame itself carries nothing new.
  expect_identical(attributes(out), attributes(d))
  # Data already read this way: no message and nothing to record.
  again <- na22_run(convert(out, vars, "maihda()"))
  expect_identical(again$na, character(0))
  expect_identical(again$value, list(data = out, na_levels = integer(0)))
  more <- na22_run(convert(out, "covariate", "compare_maihda_groups()"))
  expect_identical(more$na, na22_message("compare_maihda_groups", c(covariate = 1)))
  expect_identical(more$value$na_levels, c(covariate = 1L))
  # Without a caller there is no message, and data without such a level stand.
  expect_silent(convert(d, "x"))
  expect_identical(convert(d, "x")$na_levels, c(x = 2L))
  expect_identical(convert(d, c("chr", "plain", "unused"))$data[c("chr", "plain")],
                   d[c("chr", "plain")])
  expect_identical(convert(d[c("id", "chr", "plain")], c("chr", "plain")),
                   list(data = d[c("id", "chr", "plain")], na_levels = integer(0)))
})

test_that("the columns read this way: outcome, grouping columns, context, id, group", {
  cols <- maihda_na_level_columns
  d <- data.frame(s1 = 1, s2 = 1, x = 1, cov = 1, z = 1, g = 1, r = 1, ctx = 1,
                  id = 1, grp = 1, stratum = 1, dim = 1)
  f <- cbind(s1, s2) ~ x + cov + (1 + z | g:r) + (1 | ctx)
  expect_identical(cols(f, d), c("s1", "s2", "g", "r", "ctx"))
  expect_identical(cols(f, d, NULL, "id", "grp", "absent"),
                   c("s1", "s2", "g", "r", "ctx", "id", "grp"))
  # The stratum dimensions make_strata() recorded, on the ready-made route only.
  attr(d, "strata_vars") <- c("g", "dim")
  expect_identical(cols(y ~ x + (1 | stratum), d), c("stratum", "g", "dim"))
  expect_identical(cols(f, d), c("s1", "s2", "g", "r", "ctx"))
  expect_identical(cols(NULL, d, "ctx"), "ctx")
})

test_that("a context's explicit NA level is a missing value in every lme4 fit (F01)", {
  d <- na22_data()
  pair <- na22_pair(d, "s")
  n_na <- sum(is.na(d$s))
  f <- y ~ x + (1 | g:r)
  ref <- na22_quiet(fit_maihda(f, pair$plain, context = "s"))
  run <- na22_run(fit_maihda(f, pair$na_level, context = "s"))
  expect_identical(stats::nobs(run$value$model), nrow(d) - n_na)
  expect_equal(unname(lme4::ngrps(run$value$model)["s"]), 12)
  na22_expect_same_lme4(run$value, ref)
  expect_identical(run$na, na22_message("fit_maihda", c(s = n_na)))
  expect_identical(run$value$na_levels, c(s = n_na))
  expect_false("na_levels" %in% names(ref))
  # The fit's data hold a plain NA there, so a fit or a description of them, with the
  # context or without it, names no column and records none.
  od <- run$value$original_data
  for (ctx in list(NULL, "s")) {
    again <- na22_run(fit_maihda(y ~ x + (1 | stratum), od, context = ctx))
    expect_identical(again$na, character(0))
    expect_false("na_levels" %in% names(again$value))
    expect_identical(stats::nobs(again$value$model),
                     if (is.null(ctx)) nrow(d) else nrow(d) - n_na)
    desc <- na22_quiet(maihda_describe(y ~ x + (1 | stratum), data = od, context = ctx))
    expect_identical(na22_na_line(desc), character(0))
  }
  # Written in the formula beside a ready-made stratum column.
  ready <- lapply(pair, function(x) na22_quiet(make_strata(x, c("g", "r")))$data)
  fr <- y ~ x + (1 | stratum) + (1 | s)
  ref <- na22_quiet(fit_maihda(fr, ready$plain))
  run <- na22_run(fit_maihda(fr, ready$na_level))
  na22_expect_same_lme4(run$value, ref)
  expect_identical(run$na, na22_message("fit_maihda", c(s = n_na)))
})

test_that("maihda() takes a context's NA level as missing in both models (F01)", {
  d <- na22_data()
  pair <- na22_pair(d, "s")
  n_na <- sum(is.na(d$s))
  f <- y ~ x + (1 | g:r)
  # The null and the adjusted model, and so the PCV, with one message.
  ref <- na22_quiet(maihda(f, pair$plain, context = "s"))
  run <- na22_run(maihda(f, pair$na_level, context = "s"))
  na22_expect_same_lme4(run$value$model, ref$model)
  na22_expect_same_lme4(run$value$model_adjusted, ref$model_adjusted)
  expect_identical(run$value$pcv$pcv, ref$pcv$pcv)
  expect_identical(run$na, na22_message("maihda", c(s = n_na)))
  expect_identical(run$value$model$na_levels, c(s = n_na))
  expect_identical(run$value$model_adjusted$na_levels, c(s = n_na))
  desc <- maihda_describe(run$value)
  expect_identical(na22_na_line(desc), paste(
    "An explicit NA level counts as a missing value:", sprintf("'s' (%d rows).", n_na)))
  expect_false(anyNA(desc$context$level))
})

test_that("a comparison takes the NA level of the context and the group as missing", {
  d <- na22_data()
  d$grp <- ifelse(seq_len(nrow(d)) %% 2 == 0, "G1", "G2")
  d$grp[d$x > 1.5] <- NA
  # The rows without a context are 40 years older, so the shared auto-bin cut-points
  # move if they count them.
  d$age <- round(stats::qunif(stats::pnorm(d$x), 18, 80), 1)
  d$age[is.na(d$s)] <- d$age[is.na(d$s)] + 40
  pair <- na22_pair(d, "s")
  pair$na_level$grp <- addNA(factor(d$grp))
  counts <- c(s = sum(is.na(d$s)), grp = sum(is.na(d$grp)))
  f <- y ~ x + (1 | g:r)
  ref <- na22_quiet(compare_maihda_groups(f, pair$plain, group = "grp", context = "s"))
  run <- na22_run(compare_maihda_groups(f, pair$na_level, group = "grp", context = "s"))
  expect_identical(as.data.frame(run$value), as.data.frame(ref))
  expect_identical(run$value$n, as.vector(table(d$grp[!is.na(d$s)])))
  expect_identical(run$na, na22_message("compare_maihda_groups", counts))
  fa <- y ~ x + (1 | g:age)
  ref <- na22_quiet(compare_maihda_groups(fa, pair$plain, group = "grp", context = "s"))
  run <- na22_quiet(compare_maihda_groups(fa, pair$na_level, group = "grp", context = "s"))
  expect_identical(as.data.frame(run), as.data.frame(ref))
  ref <- na22_quiet(maihda(f, pair$plain, group = "grp", context = "s"))
  run <- na22_run(maihda(f, pair$na_level, group = "grp", context = "s"))
  expect_identical(as.data.frame(run$value$groups), as.data.frame(ref$groups))
  expect_identical(run$na, na22_message("maihda", counts))
  # The pooled models read no group, so they record the context alone, and nothing
  # when the group's NA level is the only one.
  expect_identical(run$value$model$na_levels, counts["s"])
  expect_identical(run$value$model_adjusted$na_levels, counts["s"])
  only <- pair$plain
  only$grp <- pair$na_level$grp
  run <- na22_run(maihda(f, only, group = "grp", context = "s"))
  expect_identical(run$na, na22_message("maihda", counts["grp"]))
  expect_false("na_levels" %in% names(run$value$model))
  expect_false("na_levels" %in% names(run$value$model_adjusted))
  expect_identical(na22_na_line(maihda_describe(run$value)), character(0))
  expect_identical(as.data.frame(run$value$groups), as.data.frame(ref$groups))
})

test_that("a hand-built stratum column's explicit NA level is a missing value (F02)", {
  d <- na22_data()
  pair <- na22_pair(d, "stratum", values = d$s)
  n_na <- sum(is.na(d$s))
  f <- y ~ x + (1 | stratum)
  ref <- na22_quiet(fit_maihda(f, pair$plain))
  run <- na22_run(fit_maihda(f, pair$na_level))
  expect_identical(stats::nobs(run$value$model), nrow(d) - n_na)
  na22_expect_same_lme4(run$value, ref)
  expect_identical(run$na, na22_message("fit_maihda", c(stratum = n_na)))
  # The description, of the formula and of the fit.
  line <- sprintf("An explicit NA level counts as a missing value: 'stratum' (%d rows).",
                  n_na)
  desc <- maihda_describe(f, data = pair$na_level)
  expect_identical(na22_without_na_line(desc),
                   na22_without_na_line(maihda_describe(f, data = pair$plain)))
  expect_identical(na22_na_line(desc), line)
  desc <- maihda_describe(run$value)
  expect_identical(na22_without_na_line(desc), na22_without_na_line(maihda_describe(ref)))
  expect_identical(na22_na_line(desc), line)
  expect_equal(desc$overview$n_analytic, nrow(d) - n_na)
})

test_that("the ordinal and WeMix engines fit a stratum column with an NA level (F02)", {
  d <- na22_data()
  d$ord <- cut(d$y, stats::quantile(d$y, 0:4 / 4), include.lowest = TRUE,
               labels = paste0("l", 1:4), ordered_result = TRUE)
  pair <- na22_pair(d, "stratum", values = d$s)
  n_na <- sum(is.na(d$s))
  if (requireNamespace("ordinal", quietly = TRUE)) {
    fit <- function(data) fit_maihda(ord ~ x + (1 | stratum), data, family = "ordinal")
    ref <- na22_quiet(fit(pair$plain))
    run <- na22_run(fit(pair$na_level))
    expect_identical(nrow(run$value$data), nrow(d) - n_na)
    expect_identical(run$value$model$coefficients, ref$model$coefficients)
    expect_identical(run$value$model$ST, ref$model$ST)
    expect_identical(run$na, na22_message("fit_maihda", c(stratum = n_na)))
  }
  if (requireNamespace("WeMix", quietly = TRUE)) {
    fit <- function(data) fit_maihda(y ~ x + (1 | stratum), data, sampling_weights = "w")
    ref <- na22_quiet(fit(pair$plain))
    run <- na22_run(fit(pair$na_level))
    expect_identical(nrow(run$value$data), nrow(d) - n_na)
    expect_identical(run$value$model$coef, ref$model$coef)
    expect_identical(run$value$model$vars, ref$model$vars)
    expect_identical(run$na, na22_message("fit_maihda", c(stratum = n_na)))
  }
})

test_that("a two-level outcome's explicit NA level is a missing outcome (F03)", {
  d <- na22_data()
  lost <- seq(5, nrow(d), by = 5)
  pair <- na22_pair(d, "yn", values = replace(c("no", "yes")[d$event + 1], lost, NA))
  f <- yn ~ x + (1 | g:r)
  # The default family is binomial, as with a missing value, on the rows with an outcome.
  ref <- na22_quiet(fit_maihda(f, pair$plain, nAGQ = 0))
  run <- na22_run(fit_maihda(f, pair$na_level, nAGQ = 0))
  expect_identical(run$value$family$family, "binomial")
  expect_identical(stats::nobs(run$value$model), nrow(d) - length(lost))
  na22_expect_same_lme4(run$value, ref)
  expect_identical(run$na, na22_message("fit_maihda", c(yn = length(lost))))
  # glmer counts no NA-level row as an event.
  run <- na22_quiet(fit_maihda(f, pair$na_level, family = "binomial", nAGQ = 0))
  na22_expect_same_lme4(run, ref)
  expect_equal(sum(stats::model.response(stats::model.frame(run$model))),
               sum(d$event[-lost]))
  desc <- maihda_describe(f, data = pair$na_level, family = "binomial")
  expect_equal(desc$outcome_overall$outcome_events, sum(d$event[-lost]))
  expect_equal(desc$overview$n_missing_outcome, length(lost))
  expect_identical(na22_without_na_line(desc),
                   na22_without_na_line(maihda_describe(f, data = pair$plain,
                                                        family = "binomial")))
})

test_that("an NA level does not reach the family or the cut-points (F04)", {
  d <- na22_data()
  lost <- which(d$x > 1)
  d$age <- round(stats::qunif(stats::pnorm(d$x), 18, 80), 1)
  d$age[lost] <- d$age[lost] + 40
  d$gm <- replace(d$g, lost, NA)
  pair <- na22_pair(d, "gm")
  f <- event ~ x + (1 | gm:age)
  breaks <- function(fit) fit$strata_autobin_info$age$breaks
  ref <- na22_quiet(fit_maihda(f, pair$plain, nAGQ = 0))
  run <- na22_run(fit_maihda(f, pair$na_level, nAGQ = 0))
  expect_identical(breaks(run$value), breaks(ref))
  expect_lt(max(breaks(run$value)), 80.5)
  expect_identical(stats::nobs(run$value$model), nrow(d) - length(lost))
  na22_expect_same_lme4(run$value, ref)
  expect_identical(run$na, na22_message("fit_maihda", c(gm = length(lost))))
  # A third outcome value on a row in the level: the family stays binomial.
  for (third in list(2, "unknown")) {
    odd <- pair$na_level
    if (is.character(third)) odd$event <- c("no", "yes")[odd$event + 1]
    odd$event[lost[1]] <- third
    expect_identical(na22_quiet(fit_maihda(f, odd, nAGQ = 0))$family$family, "binomial")
    expect_identical(na22_quiet(maihda_describe(f, data = odd))$family, "binomial")
  }
  desc <- maihda_describe(f, data = pair$na_level)
  expect_identical(na22_without_na_line(desc),
                   na22_without_na_line(maihda_describe(f, data = pair$plain)))
  # On the ready-made route the dimensions make_strata() recorded are read the same way.
  ready <- lapply(pair, function(x) na22_quiet(make_strata(x, c("gm", "age")))$data)
  ref <- na22_quiet(fit_maihda(event ~ x + (1 | stratum), ready$plain, nAGQ = 0))
  run <- na22_run(fit_maihda(event ~ x + (1 | stratum), ready$na_level, nAGQ = 0))
  na22_expect_same_lme4(run$value, ref)
  expect_identical(run$na, na22_message("fit_maihda", c(gm = length(lost))))
  # The NA level of an unordered outcome of a cumulative model.
  skip_if_not_installed("ordinal")
  d$lab <- cut(d$y, c(-Inf, -0.3, 0.8, Inf), labels = c("l1", "l2", "l3"))
  d$lab[lost] <- NA
  pair <- na22_pair(d, "lab")
  fo <- lab ~ x + (1 | g:age)
  ref <- na22_quiet(fit_maihda(fo, pair$plain, family = "ordinal"))
  run <- na22_quiet(fit_maihda(fo, pair$na_level, family = "ordinal"))
  expect_identical(breaks(run), breaks(ref))
  expect_identical(nrow(run$data), nrow(d) - length(lost))
  expect_identical(run$model$coefficients, ref$model$coefficients)
})

test_that("an ordered outcome's explicit NA level is a missing outcome", {
  skip_if_not_installed("ordinal")
  d <- na22_data()
  lab <- as.character(cut(d$y, c(-Inf, -0.3, 0.8, Inf), labels = c("l1", "l2", "l3")))
  lab[seq(3, nrow(d), by = 6)] <- NA
  pair <- na22_pair(d, "ord", values = lab, ordered = TRUE)
  f <- ord ~ x + (1 | g:r)
  ref <- na22_quiet(fit_maihda(f, pair$plain))
  run <- na22_run(fit_maihda(f, pair$na_level))
  expect_identical(run$value$model$y.levels, c("l1", "l2", "l3"))
  expect_identical(nrow(run$value$data), sum(!is.na(lab)))
  expect_identical(run$value$model$coefficients, ref$model$coefficients)
  expect_identical(run$value$model$ST, ref$model$ST)
  expect_identical(run$na, na22_message("fit_maihda", c(ord = sum(is.na(lab)))))
})

test_that("an id's explicit NA level is a missing value in a growth fit", {
  long <- na22_keep_seed(2213, {
    n <- 60
    p <- data.frame(person = seq_len(n), g = sample(c("a", "b"), n, replace = TRUE),
                    r = sample(c("p", "q"), n, replace = TRUE), u = stats::rnorm(n))
    long <- p[rep(seq_len(n), each = 4), ]
    long$wave <- rep(0:3, times = n)
    long$y <- 1 + 0.3 * long$wave + long$u + stats::rnorm(4 * n, 0, 0.5)
    rownames(long) <- NULL
    long
  })
  # The persons without an id all sit in one stratum, so the rows keep a stratum.
  first <- long$g == long$g[1] & long$r == long$r[1]
  lost <- long$person %in% unique(long$person[first])[1:4]
  pair <- na22_pair(long, "pid", values = replace(as.character(long$person), lost, NA))
  fit <- function(data) fit_maihda(y ~ 1 + (1 | g:r), data, id = "pid", time = "wave")
  ref <- na22_quiet(fit(pair$plain))
  run <- na22_run(fit(pair$na_level))
  expect_identical(stats::nobs(run$value$model), nrow(long) - sum(lost))
  na22_expect_same_lme4(run$value, ref)
  expect_identical(run$na, na22_message("fit_maihda", c(pid = sum(lost))))
  # maihda() names the id once, and both growth models record it.
  growth <- function(data) maihda(y ~ 1 + (1 | g:r), data, id = "pid", time = "wave")
  ref <- na22_quiet(growth(pair$plain))
  run <- na22_run(growth(pair$na_level))
  na22_expect_same_lme4(run$value$model, ref$model)
  na22_expect_same_lme4(run$value$model_adjusted, ref$model_adjusted)
  expect_identical(run$na, na22_message("maihda", c(pid = sum(lost))))
  expect_identical(run$value$model$na_levels, c(pid = sum(lost)))
  expect_identical(run$value$model_adjusted$na_levels, c(pid = sum(lost)))
})

test_that("stepwise_pcv() and pcv_importance() take an explicit NA level as missing", {
  d <- na22_data()
  pair <- lapply(na22_pair(d, "s"), function(x) na22_quiet(make_strata(x, c("g", "r")))$data)
  n_na <- sum(is.na(d$s))
  ref <- na22_quiet(stepwise_pcv(pair$plain, "y", c("g", "r"), context = "s"))
  run <- na22_run(stepwise_pcv(pair$na_level, "y", c("g", "r"), context = "s"))
  expect_identical(run$value, ref)
  expect_identical(run$na, na22_message("stepwise_pcv", c(s = n_na)))
  ref <- na22_quiet(pcv_importance(pair$plain, "y", c("g", "r"), context = "s"))
  run <- na22_run(pcv_importance(pair$na_level, "y", c("g", "r"), context = "s"))
  expect_identical(run$value$n_obs, nrow(d) - n_na)
  expect_identical(run$value$total_pcv, ref$total_pcv)
  expect_identical(run$value$importance, ref$importance)
  expect_identical(run$na, na22_message("pcv_importance", c(s = n_na)))
  # A two-level outcome's NA level: a binary outcome on the rows that have one (`y`
  # split at its median, which varies between the strata as `event` does too little).
  lost <- seq(5, nrow(d), by = 5)
  high <- ifelse(d$y > stats::median(d$y), "yes", "no")
  yn <- lapply(na22_pair(d, "yn", values = replace(high, lost, NA)),
               function(x) na22_quiet(make_strata(x, c("g", "r")))$data)
  ref <- na22_quiet(stepwise_pcv(yn$plain, "yn", c("g", "r")))
  run <- na22_run(stepwise_pcv(yn$na_level, "yn", c("g", "r")))
  expect_identical(run$value, ref)
  expect_identical(run$na, na22_message("stepwise_pcv", c(yn = length(lost))))
  # A stratum dimension's NA level, which make_strata() already reads as missing.
  gm <- lapply(na22_pair(d, "g", values = replace(d$g, lost, NA)),
               function(x) na22_quiet(make_strata(x, c("g", "r")))$data)
  ref <- na22_quiet(stepwise_pcv(gm$plain, "y", c("g", "r"), context = "s"))
  run <- na22_run(stepwise_pcv(gm$na_level, "y", c("g", "r"), context = "s"))
  expect_identical(run$value, ref)
  expect_identical(run$na, na22_message("stepwise_pcv", c(g = length(lost))))
  # A hand-built stratum column's NA level (the units of `s`), named once for all the
  # fits.
  hand <- na22_pair(d, "stratum", values = d$s)
  ref <- na22_quiet(stepwise_pcv(hand$plain, "y", "x"))
  run <- na22_run(stepwise_pcv(hand$na_level, "y", "x"))
  expect_identical(run$value, ref)
  expect_identical(run$na, na22_message("stepwise_pcv", c(stratum = n_na)))
  ref <- na22_quiet(pcv_importance(hand$plain, "y", c("x", "g")))
  run <- na22_run(pcv_importance(hand$na_level, "y", c("x", "g")))
  expect_identical(run$value$n_obs, nrow(d) - n_na)
  expect_identical(run$value$total_pcv, ref$total_pcv)
  expect_identical(run$value$importance, ref$importance)
  expect_identical(run$na, na22_message("pcv_importance", c(stratum = n_na)))
})

test_that("a covariate keeps its NA level, and data without one stand as they are", {
  d <- na22_data()
  d$cov <- addNA(factor(ifelse(is.na(d$s), NA, ifelse(d$x > 0, "c1", "c2"))))
  run <- na22_run(fit_maihda(y ~ x + cov + (1 | g:r), d))
  expect_identical(stats::nobs(run$value$model), nrow(d))
  expect_true("covNA" %in% names(lme4::fixef(run$value$model)))
  expect_identical(run$na, character(0))
  expect_false("na_levels" %in% names(run$value))
  expect_identical(run$value$original_data$cov, d$cov)
})

test_that("brms gets the rows and units of a plain NA", {
  skip_if_not_installed("brms")
  d <- na22_data()
  lost <- seq(5, nrow(d), by = 5)
  d$yn <- replace(c("no", "yes")[d$event + 1], lost, NA)
  standata <- function(...) brms::standata(na22_quiet(fit_maihda(
    ..., engine = "brms", empty = TRUE))$model)
  cases <- list(
    context = list(f = y ~ x + (1 | g:r), v = "s", values = d$s, context = "s"),
    stratum = list(f = y ~ x + (1 | stratum), v = "stratum", values = d$s),
    outcome = list(f = yn ~ x + (1 | g:r), v = "yn", values = d$yn))
  for (case in cases) {
    pair <- na22_pair(d, case$v, values = case$values)
    ref <- standata(case$f, pair$plain, context = case$context)
    out <- standata(case$f, pair$na_level, context = case$context)
    expect_identical(out, ref)
    expect_identical(out$N, sum(!is.na(case$values)))
  }
})
