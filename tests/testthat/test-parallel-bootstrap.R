# Bootstrap refits on the workers of a future::plan() (GitHub issue #75).
#
# maihda_map_draws(n, .draw, .statistic, ...) is the loop of every parametric bootstrap:
# .draw(i) makes the i-th draw in this session and .statistic(draw, ...) refits. Under a plan
# of two or more workers each worker gets one batch of neighbouring draws
# (maihda_refit_batch()), and the value, the warnings and messages (class, text, call and
# order) and the caller's random stream are identical() to those of the loop in this session.
# A batch that a worker would not do as this session does is done here, and one message says
# why: another version of MAIHDA, lme4 or ordinal there, a growth fit whose call does not give
# its model matrices or find its optimiser there, or an error of the future. So is a draw that
# has no value there.
#
# Most blocks claim two workers (maihda_refit_workers() mocked) under future's sequential
# plan, which evaluates the batches in this process; the last one starts two workers.
#
# Random numbers are drawn only inside pb_with_seed(), which puts the suite's stream back.

pb_with_seed <- function(seed, expr) {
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

pb_quiet <- function(expr) suppressWarnings(suppressMessages(expr))

# What a call under a seed gives: its value, each warning and message in order, and where it
# leaves the random stream.
pb_listen <- function(call, seed = 7) {
  pb_with_seed(seed, {
    seen <- list()
    note <- function(cnd) {
      seen[[length(seen) + 1L]] <<- list(
        class = class(cnd), text = conditionMessage(cnd),
        call = paste(deparse(conditionCall(cnd)), collapse = " "))
    }
    value <- withCallingHandlers(call(), warning = function(w) {
      note(w)
      invokeRestart("muffleWarning")
    }, message = function(m) {
      note(m)
      invokeRestart("muffleMessage")
    })
    list(value = value, conditions = seen,
         stream = get(".Random.seed", envir = globalenv(), inherits = FALSE))
  })
}

pb_refusals <- function(heard) {
  text <- vapply(heard$conditions, `[[`, character(1), "text")
  text[startsWith(text, "Bootstrap refits run in this session, not on the workers of ")]
}

# future's sequential plan for the rest of the calling block.
pb_sequential_plan <- function(frame = parent.frame()) {
  old <- future::plan(future::sequential)
  do.call(base::on.exit, list(bquote(future::plan(.(old))), TRUE, FALSE), envir = frame)
}

# `call` once in the loop of this session and once in batches for two workers: the same value,
# conditions and random stream, from `batches` batches.
pb_expect_same <- function(call, batches = 2L) {
  testthat::local_mocked_bindings(maihda_refit_workers = function() 1, .package = "MAIHDA")
  here <- pb_listen(call)
  ran <- 0L
  batch <- maihda_refit_batch
  testthat::local_mocked_bindings(
    maihda_refit_workers = function() 2,
    maihda_refit_batch = function(...) {
      ran <<- ran + 1L
      batch(...)
    }, .package = "MAIHDA")
  there <- pb_listen(call)
  expect_identical(ran, batches)
  expect_identical(there$value, here$value)
  expect_identical(there$conditions, here$conditions)
  expect_identical(there$stream, here$stream)
  invisible(here)
}

# Twelve unbalanced strata with a covariate, weights, a six-level context, and Gaussian,
# binary, count and three-category outcomes.
pb_data <- function() {
  pb_with_seed(20261224, {
    d <- expand.grid(g = c("f", "m"), r = c("a", "b", "c"), e = c("lo", "hi"),
                     KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    d <- d[rep(seq_len(12), c(24, 8, 20, 12, 26, 9, 18, 14, 22, 10, 16, 15)), ]
    cell <- interaction(d$g, d$r, d$e, drop = TRUE)
    n <- nrow(d)
    d$x <- stats::rnorm(n)
    d$w <- stats::runif(n, 0.5, 2)
    d$site <- sample(paste0("s", 1:6), n, replace = TRUE)
    d$time <- rep(c(1, 2), length.out = n)
    u <- stats::rnorm(12, 0, 0.8)[cell]
    v <- stats::rnorm(6, 0, 0.6)[match(d$site, paste0("s", 1:6))]
    d$y <- 1 + 0.4 * d$x + u + v + stats::rnorm(n)
    d$yb <- stats::rbinom(n, 1, stats::plogis(-0.2 + u))
    d$cnt <- stats::rpois(n, d$time * exp(0.4 + 0.4 * u))
    d$cat <- cut(d$y, stats::quantile(d$y, c(0, 0.3, 0.7, 1)), include.lowest = TRUE,
                 labels = c("low", "mid", "high"), ordered_result = TRUE)
    rownames(d) <- NULL
    d
  })
}

# A growth design: 8 strata of 4 persons, waves 0 to 4.
pb_growth_data <- function() {
  pb_with_seed(20261225, {
    g <- expand.grid(A = 0:1, B = 0:1, C = 0:1)
    id <- rep(1:32, each = 5)
    s <- rep(1:8, each = 4)[id]
    t <- rep(0:4, 32)
    u <- cbind(stats::rnorm(8, 0, 0.4), stats::rnorm(8, 0, 0.1))
    p <- cbind(stats::rnorm(32, 0, 0.5), stats::rnorm(32, 0, 0.15))
    eta <- 0.3 * g$A[s] + u[s, 1] + u[s, 2] * t + p[id, 1] + p[id, 2] * t
    d <- data.frame(id = id, wave = t, A = factor(g$A[s]), B = factor(g$B[s]),
                    C = factor(g$C[s]), x = stats::rnorm(160), sex = c("a", "B")[1 + id %% 2],
                    w = stats::runif(160, 0.5, 2), expo = rep(c(1, 2), 80), tr = 6L)
    d$y <- 2 + 0.3 * t + eta + stats::rnorm(160, 0, 0.5)
    d$n <- stats::rpois(160, d$expo * exp(0.5 + 0.1 * t + 0.5 * eta))
    d$s <- stats::rbinom(160, d$tr, stats::plogis(-0.2 + 0.1 * t + 0.5 * eta))
    d
  })
}

pb_fit <- function(...) pb_quiet(fit_maihda(...))

pb_texts <- function(heard) trimws(vapply(heard$conditions, `[[`, character(1), "text"))

# The variances of `models` (rows named by the random effect) refitted to each of `n` draws
# (columns) from the first of them, under the seed of pb_listen().
pb_variances <- function(models, n) {
  draws <- pb_with_seed(7, maihda_simulate_lme4(models[[1]], n))
  lapply(models, function(model) {
    vapply(draws, function(y) {
      v <- as.data.frame(lme4::VarCorr(pb_quiet(maihda_refit_draw(model, y))))
      stats::setNames(v$vcov, v$grp)
    }, numeric(length(lme4::ngrps(model)) + 1L))
  })
}

# Halfway between the k-th and the next smallest value.
pb_cut <- function(values, k) mean(sort(values)[k + 0:1])

pb_interval <- function(values) unname(stats::quantile(values, c(0.025, 0.975)))

# ---- the loop ------------------------------------------------------------------------------

test_that("without workers each draw is made and used before the next one, in this session", {
  testthat::local_mocked_bindings(maihda_refit_workers = function() 1, .package = "MAIHDA")
  log <- character()
  heard <- pb_listen(function() maihda_map_draws(4, function(i) {
    log <<- c(log, paste("draw", i))
    10 * i
  }, function(draw, plus) {
    log <<- c(log, paste("use", draw))
    if (draw == 20) stop("no value")
    if (draw == 30) warning("thirty")
    draw + plus
  }, plus = 1))
  expect_identical(heard$value, list(11, NULL, 31, 41))
  expect_identical(log, c("draw 1", "use 10", "draw 2", "use 20", "draw 3", "use 30",
                          "draw 4", "use 40"))
  expect_identical(vapply(heard$conditions, `[[`, "", "text"), "thirty")
})

test_that("batches give the values, conditions and random numbers of the loop", {
  skip_if_not_installed("future")
  pb_sequential_plan()
  statistic <- function(draw, by) {
    message("message ", draw$i)
    if (draw$i %in% c(2, 5)) warning("warning ", draw$i)
    if (draw$i %in% c(3, 5)) stop("stopped ", draw$i)
    message("end ", draw$i)
    list(value = draw$z * by)
  }
  call <- function() maihda_map_draws(7, function(i) list(i = i, z = stats::rnorm(1)),
                                      statistic, by = 2)
  here <- pb_expect_same(function() {
    out <- call()
    attributes(out) <- NULL
    out
  })
  expect_identical(lengths(here$value), c(1L, 1L, 0L, 1L, 0L, 1L, 1L))
  expect_identical(here$value[[1]]$value, 2 * pb_with_seed(7, stats::rnorm(1)))
  # The conditions of a draw up to where it stopped, in the order of the draws.
  expect_identical(
    trimws(vapply(here$conditions, `[[`, "", "text")),
    c("message 1", "end 1", "message 2", "warning 2", "end 2", "message 3", "message 4",
      "end 4", "message 5", "warning 5", "message 6", "end 6", "message 7", "end 7"))

  # One batch of neighbours per worker, never more batches than draws, and .draw() is done
  # before the first batch starts.
  log <- list()
  batch <- maihda_refit_batch
  testthat::local_mocked_bindings(
    maihda_refit_workers = function() 3,
    maihda_refit_batch = function(.draws, ...) {
      log[[length(log) + 1L]] <<- unlist(.draws)
      batch(.draws, ...)
    }, .package = "MAIHDA")
  drawn <- integer()
  value <- maihda_map_draws(8, function(i) {
    drawn <<- c(drawn, i)
    expect_length(log, 0L)
    i
  }, function(draw) draw^2)
  expect_equal(unlist(value), (1:8)^2)
  expect_false(attr(value, "refused"))
  expect_identical(drawn, 1:8)
  expect_length(log, 3L)
  expect_identical(unlist(log), 1:8)
  expect_true(all(lengths(log) %in% 2:3))
  log <- list()
  expect_equal(unlist(maihda_map_draws(2, identity, identity)), 1:2)
  expect_length(log, 2L)
  # A single draw, or `.here`, stays in the loop.
  log <- list()
  expect_equal(unlist(maihda_map_draws(1, identity, identity)), 1)
  expect_equal(unlist(maihda_map_draws(4, identity, identity, .here = TRUE)), 1:4)
  expect_length(log, 0L)
})

test_that("a warning that stops loses the same draws in batches as in the loop", {
  skip_if_not_installed("future")
  pb_sequential_plan()
  # options(warn = 2): R makes the warning an error where it is given. The draw is lost
  # without a tryCatch() of its own, and otherwise goes on with what that returns.
  statistic <- function(draw) {
    message("start ", draw)
    kept <- tryCatch({
      if (draw == 2) warning("inside")
      "kept"
    }, error = function(e) "dropped")
    if (draw == 4) warning("outside")
    kept
  }
  call <- function() {
    out <- maihda_map_draws(5, identity, statistic)
    attributes(out) <- NULL
    out
  }
  old <- options(warn = 2)
  on.exit(options(old), add = TRUE)
  results <- lapply(c(1, 2), function(workers) {
    testthat::local_mocked_bindings(maihda_refit_workers = function() workers,
                                    .package = "MAIHDA")
    said <- character()
    value <- withCallingHandlers(call(), message = function(m) {
      said <<- c(said, trimws(conditionMessage(m)))
      invokeRestart("muffleMessage")
    })
    list(value = value, said = said)
  })
  expect_identical(results[[1]], list(value = list("kept", "dropped", "kept", NULL, "kept"),
                                      said = paste("start", 1:5)))
  expect_identical(results[[2]], results[[1]])
  # Unless a handler outside the bootstrap muffles it, as pb_listen() does: no draw is lost.
  heard <- pb_expect_same(call)
  expect_identical(heard$value, as.list(rep("kept", 5)))
  expect_identical(pb_texts(heard), c("start 1", "start 2", "inside", "start 3", "start 4",
                                      "outside", "start 5"))

  # A calling handler outside the bootstrap that stops ends it, with and without workers.
  options(warn = 0)
  for (workers in c(1, 2)) {
    testthat::local_mocked_bindings(maihda_refit_workers = function() workers,
                                    .package = "MAIHDA")
    expect_error(withCallingHandlers(
      maihda_map_draws(5, identity, function(draw) {
        if (draw == 4) warning("outside")
        draw
      }), warning = function(w) stop("stopped by the handler")), "stopped by the handler")
  }
})

test_that("a draw without a value on a worker is done in the session", {
  skip_if_not_installed("future")
  pb_sequential_plan()
  there <- FALSE
  batch <- maihda_refit_batch
  testthat::local_mocked_bindings(
    maihda_refit_workers = function() 2,
    maihda_refit_batch = function(...) {
      there <<- TRUE
      on.exit(there <<- FALSE)
      batch(...)
    }, .package = "MAIHDA")
  again <- integer()
  heard <- pb_listen(function() maihda_map_draws(6, identity, function(draw) {
    if (!there) again <<- c(again, draw)
    message("start ", draw)
    if (there && draw == 2) return(NULL)
    if (there && draw %in% c(3, 6)) stop("not found ", draw)
    if (draw == 4) stop("nowhere")
    draw
  }))
  expect_identical(again, c(2L, 3L, 4L, 6L))
  expect_true(attr(heard$value, "refused"))
  attributes(heard$value) <- NULL
  expect_identical(heard$value, list(1L, 2L, 3L, NULL, 5L, 6L))
  # Every draw is heard once, and the first error that stops only there is told once.
  expect_identical(pb_texts(heard), c(
    "start 1", "start 2", "start 3",
    paste("Bootstrap refits run in this session, not on the workers of future::plan().",
          "A refit that works here stopped there: not found 3"),
    "start 4", "start 5", "start 6"))
})

test_that("leaving a bootstrap early stops its futures", {
  skip_if_not_installed("future")
  pb_sequential_plan()
  stopped <- list()
  testthat::local_mocked_bindings(
    maihda_refit_workers = function() 2,
    maihda_cancel_futures = function(futures) stopped <<- futures, .package = "MAIHDA")
  left <- tryCatch(maihda_map_draws(4, identity, function(draw) message("draw ", draw)),
                   message = function(m) conditionMessage(m))
  expect_identical(trimws(left), "draw 1")
  expect_length(stopped, 2L)
  expect_true(all(vapply(stopped, inherits, logical(1), "Future")))
})

test_that("maihda_cancel_futures() hands every future to the cancel() of the future package", {
  skip_if_not_installed("future")
  skip_if_not("cancel" %in% getNamespaceExports("future"))
  stopped <- character()
  registerS3method("cancel", "pb_future", function(x, ...) {
    stopped <<- c(stopped, x$label)
    invisible(x)
  }, envir = asNamespace("future"))
  fake <- function(label) structure(list(label = label), class = c("pb_future", "Future"))
  expect_null(maihda_cancel_futures(list(fake("one"), "text of an error", fake("two"))))
  expect_identical(stopped, c("one", "two"))
  expect_null(maihda_cancel_futures(list()))
})

test_that("a bootstrap is silent about the futures of an earlier one that was left", {
  skip_if_not_installed("future")
  pb_sequential_plan()
  # What future says when it starts a future on a worker whose last one was stopped.
  start <- maihda_refit_future
  testthat::local_mocked_bindings(
    maihda_refit_workers = function() 2,
    maihda_refit_future = function(args) {
      warning("[FUTURE INTERRUPTED]: Caught FutureCanceledError with error message: ...")
      warning("another one")
      start(args)
    }, .package = "MAIHDA")
  heard <- pb_listen(function() unlist(maihda_map_draws(4, identity, identity)))
  expect_equal(heard$value, 1:4)
  expect_identical(pb_texts(heard), rep("another one", 2))
  # Nor is a worker heard but for its refits.
  batch <- maihda_refit_batch
  testthat::local_mocked_bindings(
    maihda_refit_future = start,
    maihda_refit_batch = function(...) {
      message("loading")
      warning("built under another version of R")
      batch(...)
    }, .package = "MAIHDA")
  heard <- pb_listen(function() unlist(maihda_map_draws(4, identity, identity)))
  expect_equal(heard$value, 1:4)
  expect_length(heard$conditions, 0L)
})

# ---- what a worker refuses -----------------------------------------------------------------

test_that("a worker uses the options and the sort order of the session, then its own", {
  old <- options(contrasts = c("contr.sum", "contr.poly"), lme4.singular.tolerance = 0.02,
                 lmerControl = list(), glmerControl = list(), pb.other = "session",
                 warn = getOption("warn"))
  on.exit(options(old), add = TRUE)
  settings <- maihda_refit_settings()
  expect_true(all(c("contrasts", "na.action", "warn", "lmerControl", "glmerControl",
                    "lme4.singular.tolerance") %in% names(settings$options)))
  expect_false("pb.other" %in% names(settings$options))
  options(contrasts = c("contr.treatment", "contr.poly"), lme4.singular.tolerance = 0.5)
  done <- maihda_refit_batch(list(1), function(draw) {
    list(getOption("contrasts"), getOption("lme4.singular.tolerance"))
  }, settings, FALSE)
  expect_identical(done[[1]]$value, list(c("contr.sum", "contr.poly"), 0.02))
  expect_identical(getOption("contrasts"), c("contr.treatment", "contr.poly"))
  expect_identical(getOption("lme4.singular.tolerance"), 0.5)

  own <- Sys.getlocale("LC_COLLATE")
  expect_identical(settings$collate, own)
  order_there <- function(collate) {
    settings <- maihda_refit_settings()
    settings$collate <- collate
    maihda_refit_batch(list(1), function(draw) {
      c(Sys.getlocale("LC_COLLATE"), sort(c("a", "B")))
    }, settings, FALSE)[[1]]
  }
  expect_identical(order_there("C")$value, c("C", "B", "a"))
  expect_identical(Sys.getlocale("LC_COLLATE"), own)
  # A locale this system does not have: its own order, without a word.
  options(warn = 2)
  expect_identical(order_there("no such locale")$value[1], own)
  expect_length(order_there("no such locale")$conditions, 0L)
  expect_identical(Sys.getlocale("LC_COLLATE"), own)
})

test_that("refits run in the session, with one message, where a worker cannot do them", {
  skip_if_not_installed("future")
  pb_sequential_plan()
  loop <- pb_listen(function() maihda_map_draws(6, function(i) stats::rnorm(1), exp,
                                                .here = TRUE))
  refused <- function(text) {
    heard <- pb_listen(function() maihda_map_draws(6, function(i) stats::rnorm(1), exp))
    expect_identical(unlist(heard$value), unlist(loop$value))
    expect_true(attr(heard$value, "refused"))
    expect_identical(heard$stream, loop$stream)
    expect_length(heard$conditions, 1L)
    expect_match(pb_refusals(heard), text, fixed = TRUE)
  }
  # Another version of a package that refits.
  settings <- maihda_refit_settings()
  here <- unname(getNamespaceVersion("lme4"))
  own <- maihda_loaded_version("MAIHDA")
  expect_identical(settings$versions[c("MAIHDA", "lme4")], c(MAIHDA = own, lme4 = here))
  settings$versions <- c(MAIHDA = own, lme4 = "0.0-1")
  testthat::local_mocked_bindings(maihda_refit_workers = function() 2,
                                  maihda_refit_settings = function() settings,
                                  .package = "MAIHDA")
  refused(paste0("They have MAIHDA ", own, ", lme4 ", here, "; this session has MAIHDA ", own,
                 ", lme4 0.0-1."))
  # A worker without the package, a future that fails and one that does not start.
  skip_if(exists("requireNamespace", envir = globalenv(), inherits = FALSE))
  assign("requireNamespace", function(...) FALSE, envir = globalenv())
  on.exit(rm("requireNamespace", envir = globalenv()), add = TRUE)
  refused("MAIHDA is not installed there.")
  assign("requireNamespace", base::requireNamespace, envir = globalenv())
  testthat::local_mocked_bindings(maihda_refit_batch = function(...) stop("worker lost"),
                                  .package = "MAIHDA")
  refused("worker lost")
  testthat::local_mocked_bindings(maihda_refit_future = function(args) stop("too large"),
                                  .package = "MAIHDA")
  refused("too large")
})

test_that("a package loaded from its source is told from the installed one", {
  version <- unname(getNamespaceVersion("lme4"))
  expect_identical(maihda_loaded_version("lme4"), version)
  # With base R alone: a worker with another version of the package runs it as well.
  from_source <- maihda_loaded_version
  environment(from_source) <- list2env(list(getNamespaceInfo = function(...) "a/folder"),
                                       parent = baseenv())
  expect_identical(from_source("lme4"), paste(version, "from a/folder"))
})

test_that("a growth call counts as evaluated where it gives the fit's model matrices", {
  skip_on_cran()
  d <- pb_growth_data()
  e <- new.env(parent = globalenv())
  e$half <- function(v) v / 2
  f <- y ~ wave + half(x) + sex + (1 | A:B:C)
  environment(f) <- e
  m <- pb_fit(f, data = d, id = "id", time = "wave", control = lme4::lmerControl())$model
  expect_true(maihda_replays_growth_fit(m))
  # Another function of that name, none at all, and other contrasts.
  e$half <- function(v) v / 2 + (v > 2) * 1e-6
  expect_false(maihda_replays_growth_fit(m))
  rm("half", envir = e)
  expect_false(maihda_replays_growth_fit(m))
  old <- options("contrasts", "warn")
  on.exit(options(old), add = TRUE)
  # One that warns: the fit has given that warning, and it is no reason to refuse.
  e$half <- function(v) {
    warning("half")
    v / 2
  }
  options(warn = 2)
  expect_true(maihda_replays_growth_fit(m))
  options(old)
  options(contrasts = c("contr.sum", "contr.poly"))
  expect_false(maihda_replays_growth_fit(m))
  options(old)
  expect_true(maihda_replays_growth_fit(m))
  # An optimiser that lme4 does not find by the name in the control: the restarts would stop
  # there without a word. It takes optimx from the package of that name.
  own <- environment(stats::formula(m))
  expect_identical(own$.maihda_arg_control$optimizer, "nloptwrap")
  for (two in list(c("pb_no_optimizer", "bobyqa"), c("bobyqa", "pb_no_optimizer"))) {
    own$.maihda_arg_control$optimizer <- two
    expect_false(maihda_replays_growth_fit(m))
  }
  own$.maihda_arg_control$optimizer <- "optimx"
  expect_identical(maihda_replays_growth_fit(m), nzchar(system.file(package = "optimx")))
  # The offset is not in the model matrix.
  e$scaled <- function(v) log(v)
  f <- y ~ wave + offset(scaled(expo)) + (1 | A:B:C)
  environment(f) <- e
  m <- pb_fit(f, data = d, id = "id", time = "wave")$model
  expect_true(maihda_replays_growth_fit(m))
  e$scaled <- function(v) log(v) + 0.1
  expect_false(maihda_replays_growth_fit(m))
  # Nor are the random effects: the same persons in another order.
  e$scaled <- function(v) log(v)
  rebuild <- maihda_growth_draw_call
  testthat::local_mocked_bindings(maihda_growth_draw_call = function(...) {
    replay <- rebuild(...)
    data <- as.character(replay$call$data)
    replay$env[[data]]$id <- 33 - replay$env[[data]]$id
    replay
  }, .package = "MAIHDA")
  expect_false(maihda_replays_growth_fit(m))
})

test_that("every kind of growth fit counts as evaluated in the session that made it", {
  skip_on_cran()
  skip_slow_test()
  d <- pb_growth_data()
  late <- transform(d, wave = 30 * wave + 7)
  gaps <- d
  gaps$y[c(3, 50)] <- NA
  gaps$wave[7] <- NA
  fits <- list(
    weights = pb_fit(y ~ wave + (1 | A:B:C), data = d, id = "id", time = "wave", weights = w),
    scaled_time = pb_fit(y ~ wave + (1 | A:B:C), data = late, id = "id", time = "wave"),
    missing = pb_fit(y ~ wave + log(x + 9) + (1 | A:B:C), data = gaps, id = "id",
                     time = "wave", na.action = stats::na.exclude),
    quadratic = pb_fit(y ~ wave + (1 | A:B:C), data = d, id = "id", time = "wave",
                       time_degree = 2),
    no_slope = pb_fit(y ~ wave + (1 | A:B:C), data = d, id = "id", time = "wave",
                      stratum_slope = FALSE),
    counts = pb_fit(n ~ wave + offset(log(expo)) + (1 | A:B:C), data = d, id = "id",
                    time = "wave", family = "poisson"),
    trials = pb_fit(cbind(s, tr - s) ~ wave + (1 | A:B:C), data = d, id = "id",
                    time = "wave", family = "binomial"))
  expect_identical(vapply(fits, function(m) maihda_replays_growth_fit(m$model), logical(1)),
                   vapply(fits, function(m) TRUE, logical(1)))
})

test_that("a refusal is said once for all coefficients of a fixed-effect bootstrap", {
  skip_on_cran()
  skip_if_not_installed("future")
  pb_sequential_plan()
  m <- pb_fit(y ~ x + w + (1 | g:r:e), data = pb_data())
  call <- function() summary(m, df_method = "bootstrap", n_boot = 12)
  testthat::local_mocked_bindings(maihda_refit_workers = function() 1, .package = "MAIHDA")
  here <- pb_listen(call)
  asked <- 0L
  testthat::local_mocked_bindings(
    maihda_refit_workers = function() 2,
    maihda_refit_batch = function(...) {
      asked <<- asked + 1L
      "Not here."
    }, .package = "MAIHDA")
  there <- pb_listen(call)
  expect_identical(asked, 2L)
  expect_length(pb_refusals(there), 1L)
  expect_identical(there$value$fixed_effects, here$value$fixed_effects)
})

# ---- the bootstraps ------------------------------------------------------------------------

test_that("the variance bootstraps are those of a loop written out here", {
  skip_on_cran()
  skip_slow_test()
  testthat::local_mocked_bindings(maihda_refit_workers = function() 1, .package = "MAIHDA")
  d <- pb_data()
  # Each result with the refits in the upper 4 of 10 counted as failed.
  boot <- function(fit, v) {
    cut <- pb_cut(v["stratum", ], 6)
    testthat::local_mocked_bindings(maihda_lme4_optimizer_failed = function(model) {
      maihda_stratum_variance_lme4(model) > cut
    }, .package = "MAIHDA")
    out <- pb_listen(function() summary(fit, bootstrap = TRUE, n_boot = 10))$value
    expect_identical(out$vpc$n_boot_nonconverged, 4L)
    out
  }
  bounds <- function(vpc) c(vpc$ci_lower, vpc$ci_upper)
  components <- function(out, v) {
    table <- out$variance_components[seq_len(nrow(v)), ]
    expect_equal(unname(rbind(table$lower, table$upper)), unname(apply(v, 1, pb_interval)),
                 tolerance = 1e-8)
  }

  strata <- pb_quiet(make_strata(d, c("g", "r", "e")))$data
  fits <- list(other = pb_fit(y ~ x + (1 | stratum) + (1 | site), data = strata),
               context = pb_fit(y ~ x + (1 | g:r:e), data = d, context = "site"))
  for (fit in fits) {
    v <- pb_variances(list(fit$model), 10)[[1]]
    out <- boot(fit, v)
    expect_equal(bounds(out$vpc), pb_interval(v["stratum", ] / colSums(v)), tolerance = 1e-8)
    components(out, v[c("stratum", "site", "Residual"), ])
  }
  expect_equal(out$context$vpc_context_total_ci, pb_interval(v["site", ] / colSums(v)),
               tolerance = 1e-8)

  crossed <- pb_quiet(maihda(y ~ x + (1 | g:r:e), data = d, context = "site",
                             decomposition = "crossed-dimensions"))$model
  v <- pb_variances(list(crossed$model), 10)[[1]]
  out <- boot(crossed, v)
  additive <- colSums(v[c("g", "r", "e"), ])
  between <- additive + v["stratum", ]
  expect_equal(bounds(out$vpc), pb_interval(between / colSums(v)), tolerance = 1e-8)
  expect_equal(out$decomposition$additive_share_ci, pb_interval(additive / between),
               tolerance = 1e-8)
  expect_equal(out$decomposition$interaction_share_ci,
               pb_interval(v["stratum", ] / between), tolerance = 1e-8)
  expect_equal(out$context$vpc_context_total_ci, pb_interval(v["site", ] / colSums(v)),
               tolerance = 1e-8)
  components(out, v[c("g", "r", "e", "stratum", "site", "Residual"), ])
})

test_that("a draw whose refit is the fit itself gives the estimates of the fit", {
  skip_on_cran()
  skip_slow_test()
  # In every design, and with the level-1 variance that count_approximation chose.
  d <- pb_data()
  growth <- pb_growth_data()
  f <- cnt ~ x + offset(log(time)) + (1 | g:r:e)
  fits <- list(
    pb_fit(cnt ~ x + offset(log(time)) + (1 | stratum) + (1 | site), family = "poisson",
           data = pb_quiet(make_strata(d, c("g", "r", "e")))$data,
           count_approximation = "delta"),
    pb_fit(f, data = d, family = "poisson", context = "site",
           count_approximation = "trigamma"),
    pb_quiet(maihda(f, data = d, family = "poisson", context = "site",
                    decomposition = "crossed-dimensions",
                    count_approximation = "delta"))$model,
    pb_fit(n ~ wave + offset(log(expo)) + (1 | A:B:C), data = growth, id = "id",
           time = "wave", family = "poisson", stratum_slope = FALSE,
           count_approximation = "trigamma"),
    pb_fit(y ~ wave + (1 | A:B:C), data = growth, id = "id", time = "wave"))
  testthat::local_mocked_bindings(
    maihda_refit_workers = function() 1,
    maihda_refit_draw = function(model, newresp) model,
    maihda_refit_growth_draw = function(model, newresp, spec) model,
    maihda_lme4_optimizer_failed = function(model) TRUE, .package = "MAIHDA")
  for (fit in fits) {
    out <- pb_listen(function() summary(fit, bootstrap = TRUE, n_boot = 10))$value
    expect_identical(out$vpc$n_boot_nonconverged, 10L)
    parts <- out$variance_components
    parts <- parts[!is.na(parts$lower), ]
    expect_gt(nrow(parts), 1L)
    split <- out$decomposition
    lng <- out$longitudinal
    estimates <- c(out$vpc$estimate, parts$variance, out$context$vpc_context_total,
                   split$additive_share, split$interaction_share, lng$vpc_t$estimate,
                   lng$vpc_intercept, lng$vpc_slope,
                   lng$var_stratum_t[match(lng$ref_time, lng$time_grid)])
    bound <- function(k) {
      c(out$vpc[[c("ci_lower", "ci_upper")[k]]], parts[[c("lower", "upper")[k]]],
        out$context$vpc_context_total_ci[k], split$additive_share_ci[k],
        split$interaction_share_ci[k], lng$vpc_t[[c("lower", "upper")[k]]],
        lng$vpc_intercept_ci[k], lng$vpc_slope_ci[k], lng$var_stratum_ref_ci[k])
    }
    expect_equal(bound(1), estimates)
    expect_equal(bound(2), estimates)
  }
  model <- fits[[1]]$model
  expect_equal(maihda_fixef_draw(NULL, model, "x", NULL),
               list(t = stats::coef(summary(model))["x", "z value"], failed = TRUE))
})

test_that("the PCV and fixed-effect bootstraps count boundary draws and failed refits", {
  skip_on_cran()
  skip_slow_test()
  testthat::local_mocked_bindings(maihda_refit_workers = function() 1, .package = "MAIHDA")
  strata <- pb_quiet(make_strata(pb_data(), c("g", "r")))$data
  models <- list(full = pb_fit(y ~ g + r + (1 | stratum), data = strata),
                 g = pb_fit(y ~ g + (1 | stratum), data = strata),
                 r = pb_fit(y ~ r + (1 | stratum), data = strata),
                 null = pb_fit(y ~ 1 + (1 | stratum), data = strata))
  v <- lapply(pb_variances(lapply(models, `[[`, "model"), 16), function(m) m["stratum", ])
  # The four smallest null variances count as on the boundary, and the optimiser of every
  # model with fixed effects as failed.
  cut <- pb_cut(v$null, 4)
  testthat::local_mocked_bindings(
    maihda_stratum_at_boundary_lme4 = function(model) maihda_stratum_variance_lme4(model) < cut,
    maihda_lme4_optimizer_failed = function(model) length(lme4::fixef(model)) > 1L,
    .package = "MAIHDA")
  keep <- v$null > cut
  pcv <- lapply(v, function(adjusted) (v$null - adjusted)[keep] / v$null[keep])
  counts <- function(out) c(out$n_boot_ok, out$n_boot_boundary, out$n_boot_nonconverged)

  out <- pb_listen(function() calculate_pcv(models$null, models$full, bootstrap = TRUE,
                                            n_boot = 16))$value
  expect_equal(c(out$ci_lower, out$ci_upper), pb_interval(pcv$full), tolerance = 1e-8)
  expect_identical(counts(out), c(12L, 4L, 12L))
  out <- pb_listen(function() pcv_importance(strata, "y", c("g", "r"), bootstrap = TRUE,
                                             n_boot = 16))$value
  expect_equal(c(out$importance$CI_lower, out$importance$CI_upper),
               as.numeric(t(vapply(list(pcv$g + pcv$full - pcv$r, pcv$r + pcv$full - pcv$g),
                                   function(twice) pb_interval(twice / 2), numeric(2)))),
               tolerance = 1e-8)
  expect_identical(counts(out), c(12L, 4L, 12L))
  heard <- pb_listen(function() summary(models$g, df_method = "bootstrap", n_boot = 12))
  expect_true(any(startsWith(pb_texts(heard), "12 of 12 contributing fixed-effect")))
})

test_that("the growth bootstrap takes every number from its own field of a draw", {
  skip_on_cran()
  m <- pb_fit(y ~ wave + (1 | A:B:C), data = pb_growth_data(), id = "id", time = "wave")
  testthat::local_mocked_bindings(
    maihda_refit_workers = function() 1,
    maihda_longitudinal_draw = function(y, grid_c, ...) {
      i <<- i + 1
      list(vpc_grid = (i + seq_along(grid_c)) / 100, vpc_ref = i / 20, components = i * 1:7,
           var_stratum_ref = i / 10, vpc_intercept = i / 30, vpc_slope = i / 40,
           failed = i > 7)
    }, .package = "MAIHDA")
  i <- 0
  out <- pb_listen(function() summary(m, bootstrap = TRUE, n_boot = 10))$value
  at <- pb_interval(1:10)
  expect_equal(c(out$vpc$ci_lower, out$vpc$ci_upper), at / 20)
  expect_identical(out$vpc$n_boot_nonconverged, 3L)
  lng <- out$longitudinal
  points <- seq_len(nrow(lng$vpc_t))
  expect_equal(lng$vpc_t$lower, (at[1] + points) / 100)
  expect_equal(lng$vpc_t$upper, (at[2] + points) / 100)
  expect_equal(lng$vpc_intercept_ci, at / 30)
  expect_equal(lng$vpc_slope_ci, at / 40)
  expect_equal(lng$var_stratum_ref_ci, at / 10)
  expect_equal(out$variance_components$lower[1:7], at[1] * 1:7)
  expect_equal(out$variance_components$upper[1:7], at[2] * 1:7)
})

test_that("Gaussian VPC, PCV and contrast bootstraps are the same in batches", {
  skip_on_cran()
  skip_if_not_installed("future")
  pb_sequential_plan()
  d <- pb_data()
  null <- pb_fit(y ~ x + (1 | g:r:e), data = d, weights = w)
  adjusted <- pb_fit(y ~ x + g + r + e + (1 | g:r:e), data = d[rev(seq_len(nrow(d))), ],
                     weights = w)
  boot <- pb_expect_same(function() summary(null, bootstrap = TRUE, n_boot = 12))
  expect_true(all(is.finite(c(boot$value$vpc$ci_lower, boot$value$vpc$ci_upper))))
  boot <- pb_expect_same(function() calculate_pcv(null, adjusted, bootstrap = TRUE,
                                                  n_boot = 12))
  expect_true(is.finite(boot$value$ci_lower))
  # The adjusted model has the rows in another order, so a draw is reordered for the null
  # model: the response of the adjusted model gives the PCV itself.
  perm <- maihda_pcv_boot_align(null$model, adjusted$model)
  expect_false(is.null(perm))
  own <- maihda_pcv_draw(rev(d$y), null$model, adjusted$model, perm)
  expect_equal(own$pcv, boot$value$pcv, tolerance = 1e-3)
  K <- list(first = c("1" = 1, "2" = -1), second = c("3" = 1, "4" = -1))
  boot <- pb_expect_same(function() maihda_contrasts(null, K, bootstrap = TRUE, n_boot = 40))
  expect_true(all(is.finite(boot$value$lower)))
  # What lme4 says of a singular refit is counted there, not passed on.
  refit <- maihda_refit_draw
  testthat::local_mocked_bindings(maihda_refit_draw = function(...) {
    message("singular")
    refit(...)
  }, .package = "MAIHDA")
  expect_false("singular" %in% pb_texts(pb_listen(function() {
    maihda_contrasts(null, K, bootstrap = TRUE, n_boot = 10)
  })))
})

test_that("the other lme4 bootstraps are the same in batches", {
  skip_on_cran()
  skip_slow_test()
  skip_if_not_installed("future")
  pb_sequential_plan()
  d <- pb_data()
  # lme4's singular-fit messages come with the draws, beside the warning on a low n_boot.
  binary <- pb_fit(yb ~ x + (1 | g:r:e), data = d, family = "binomial")
  boot <- pb_expect_same(function() summary(binary, bootstrap = TRUE, n_boot = 12))
  expect_gt(length(boot$conditions), 1L)
  counts <- pb_fit(cnt ~ x + offset(log(time)) + (1 | g:r:e), data = d, family = "poisson")
  pb_expect_same(function() summary(counts, bootstrap = TRUE, n_boot = 12))

  context <- pb_fit(y ~ x + (1 | g:r:e), data = d, context = "site")
  boot <- pb_expect_same(function() summary(context, bootstrap = TRUE, n_boot = 12))
  expect_true(all(is.finite(boot$value$context$vpc_context_total_ci)))
  crossed <- pb_quiet(maihda(y ~ x + (1 | g:r:e), data = d,
                             decomposition = "crossed-dimensions"))$model
  pb_expect_same(function() summary(crossed, bootstrap = TRUE, n_boot = 12))

  # Two coefficients, so two bootstraps of two batches.
  two <- pb_fit(y ~ x + w + (1 | g:r:e), data = d)
  pb_expect_same(function() summary(two, df_method = "bootstrap", n_boot = 12), batches = 4L)
  strata <- pb_quiet(make_strata(d, c("g", "r")))$data
  boot <- pb_expect_same(function() pcv_importance(strata, "y", c("g", "r"), bootstrap = TRUE,
                                                   n_boot = 12)$importance)
  expect_true(all(is.finite(boot$value$CI_lower)))
  # Three groups, a bootstrap each.
  boot <- pb_expect_same(function() {
    as.data.frame(compare_maihda_groups(y ~ x + (1 | g:e), data = d, group = "r",
                                        bootstrap = TRUE, n_boot = 12))
  }, batches = 6L)
  expect_true(all(is.finite(boot$value$var_between_lower)))
})

test_that("the growth bootstraps are the same in batches", {
  skip_on_cran()
  skip_slow_test()
  skip_if_not_installed("future")
  pb_sequential_plan()
  m <- pb_fit(y ~ wave + (1 | A:B:C), data = pb_growth_data(), id = "id", time = "wave")
  boot <- pb_expect_same(function() summary(m, bootstrap = TRUE, n_boot = 10))
  expect_true(any(is.finite(boot$value$longitudinal$vpc_t$lower)))
  pb_expect_same(function() summary(m, df_method = "bootstrap", n_boot = 10))
  # Both ask the worker whether it evaluates the formula.
  asked <- 0L
  testthat::local_mocked_bindings(
    maihda_refit_workers = function() 2,
    maihda_replays_growth_fit = function(model) {
      asked <<- asked + 1L
      FALSE
    }, .package = "MAIHDA")
  band <- pb_listen(function() summary(m, bootstrap = TRUE, n_boot = 10))
  expect_identical(asked, 2L)
  expect_match(pb_refusals(band), "call of the growth model", fixed = TRUE)
  expect_identical(band$value, boot$value)
  fixed <- pb_listen(function() summary(m, df_method = "bootstrap", n_boot = 10))
  expect_identical(asked, 4L)
  expect_length(pb_refusals(fixed), 1L)
})

test_that("the proportional-odds test is the same in batches", {
  skip_on_cran()
  skip_slow_test()
  skip_if_not_installed("future")
  skip_if_not_installed("ordinal")
  pb_sequential_plan()
  m <- pb_fit(cat ~ x + (1 | g:r:e), data = pb_data(), family = "ordinal")
  boot <- pb_expect_same(function() maihda_proportional_odds_test(m, n_sim = 19, seed = 3))
  expect_identical(boot$value$n_sim, 19L)
  expect_length(unique(boot$value$null_lrt), 19L)
  expect_true("ordinal" %in% names(maihda_refit_settings()$versions))
  # A draw without a statistic is counted as failed and is not in the null distribution.
  i <- 0
  testthat::local_mocked_bindings(
    maihda_refit_workers = function() 1,
    maihda_po_draw = function(y, ...) {
      i <<- i + 1
      if (i %% 4 > 0) list(lrt = i, df = 1)
    }, .package = "MAIHDA")
  lost <- maihda_proportional_odds_test(m, n_sim = 19, seed = 3)
  expect_identical(lost$null_lrt, as.numeric(setdiff(1:19, c(4, 8, 12, 16))))
  expect_identical(c(lost$n_sim, lost$n_failed), c(15L, 4L))
})

# ---- two workers ---------------------------------------------------------------------------

test_that("two workers give the results of this session", {
  skip_on_cran()
  skip_slow_test()
  skip_if_not_installed("future")
  d <- pb_data()
  g <- pb_growth_data()
  gaussian <- pb_fit(y ~ x + (1 | g:r:e), data = d)
  binary <- pb_fit(yb ~ x + (1 | g:r:e), data = d, family = "binomial")
  growth <- pb_fit(y ~ wave + (1 | A:B:C), data = g, id = "id", time = "wave")
  # A function of the workspace, which the workers do not have: a draw's refit then drops the
  # restarts that evaluate the formula.
  skip_if(exists("pb_half", envir = globalenv(), inherits = FALSE))
  assign("pb_half", function(v) v / 2, envir = globalenv())
  on.exit(rm("pb_half", envir = globalenv()), add = TRUE)
  own <- y ~ wave + pb_half(x) + (1 | A:B:C)
  environment(own) <- globalenv()
  own <- pb_fit(own, data = g, id = "id", time = "wave")
  # And an optimiser of the workspace, without which every refit stops there.
  skip_if(exists("pb_optimizer", envir = globalenv(), inherits = FALSE))
  assign("pb_optimizer", function(fn, par, lower, upper, control = list(), ...) {
    found <- stats::nlminb(par, fn, lower = lower, upper = upper)
    list(par = found$par, fval = found$objective, conv = found$convergence,
         message = found$message, feval = found$evaluations[[1]])
  }, envir = globalenv())
  on.exit(rm("pb_optimizer", envir = globalenv()), add = TRUE)
  optimizer <- pb_fit(y ~ x + (1 | g:r:e), data = d,
                      control = lme4::lmerControl(optimizer = "pb_optimizer"))
  calls <- list(
    gaussian = function() summary(gaussian, bootstrap = TRUE, n_boot = 30),
    binary = function() summary(binary, bootstrap = TRUE, n_boot = 12),
    growth = function() summary(growth, bootstrap = TRUE, n_boot = 10),
    own = function() summary(own, bootstrap = TRUE, n_boot = 10),
    optimizer = function() summary(optimizer, bootstrap = TRUE, n_boot = 10))

  old <- future::plan(future::sequential)
  on.exit(future::plan(old), add = TRUE)
  expect_equal(maihda_refit_workers(), 1)
  here <- lapply(calls, pb_listen)

  stream <- pb_listen(function() future::plan(future::multisession, workers = 2))$stream
  expect_identical(stream, pb_with_seed(7, get(".Random.seed", envir = globalenv())))
  expect_equal(maihda_refit_workers(), 2)
  # Only where the future package is loaded: it is not loaded for a bootstrap.
  unloaded <- maihda_refit_workers
  environment(unloaded) <- list2env(list(isNamespaceLoaded = function(name) FALSE),
                                    parent = environment(unloaded))
  expect_equal(unloaded(), 1)
  # The workers load the installed package. A package loaded from its source (devtools::test(),
  # pkgload::load_all()) is loaded there from the same source; the first worker is still busy
  # when the second future starts.
  path <- getNamespaceInfo("MAIHDA", "path")
  if (!file.exists(file.path(path, "R", "MAIHDA.rdb"))) {
    loads <- lapply(1:2, function(i) {
      future::future({
        suppressMessages(getExportedValue("pkgload", "load_all")(path, quiet = TRUE))
        Sys.sleep(1)
        Sys.getpid()
      }, globals = list(path = path), seed = NULL)
    })
    loads <- vapply(loads, function(f) pb_quiet(future::value(f)), integer(1))
    expect_length(unique(loads), 2L)
  }
  pids <- unlist(maihda_map_draws(4, identity, function(draw) Sys.getpid()))
  expect_identical(pids[c(1, 3)], pids[c(2, 4)])
  expect_length(unique(c(pids, Sys.getpid())), 3L)

  there <- lapply(calls, pb_listen)
  for (what in c("gaussian", "binary", "growth")) {
    expect_identical(there[[what]], here[[what]], info = what)
  }
  for (what in c("own", "optimizer")) {
    expect_length(pb_refusals(there[[what]]), 1L)
    expect_identical(there[[what]]$value, here[[what]]$value, info = what)
    expect_identical(there[[what]]$stream, here[[what]]$stream, info = what)
  }
  expect_match(pb_refusals(there$own), "call of the growth model", fixed = TRUE)
  expect_match(pb_refusals(there$optimizer), "pb_optimizer", fixed = TRUE)
})
