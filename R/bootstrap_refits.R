#' Run the bootstrap refits in parallel
#'
#' Every parametric bootstrap of the package refits a model to simulated outcomes, at least
#' once per draw. Under a parallel plan of the \pkg{future} package the refits run on the
#' plan's workers, with the same results.
#'
#' @details
#' Choose the plan before the call and leave it afterwards:
#' \preformatted{
#' future::plan(future::multisession, workers = 4)
#' summary(fit, bootstrap = TRUE)
#' future::plan(future::sequential)
#' }
#' It applies to \code{summary(bootstrap = TRUE)} and
#' \code{summary(df_method = "bootstrap")} (\code{\link{summary.maihda_model}}), also when
#' \code{\link[=maihda_tidiers]{tidy()}} or \code{\link[=maihda_glance]{glance()}} passes them
#' on, to \code{\link{maihda}}, \code{\link{calculate_pcv}}, \code{\link{compare_maihda}},
#' \code{\link{compare_maihda_groups}}, \code{\link{pcv_importance}} and
#' \code{\link{maihda_contrasts}} with \code{bootstrap = TRUE}, and to
#' \code{\link{maihda_proportional_odds_test}}. Without a plan of two or more workers the
#' refits run in your session.
#'
#' \strong{Results.} The outcomes are simulated in your session. On one computer the same
#' \code{set.seed()} therefore gives the same numbers, warnings and messages with any number
#' of workers, with three exceptions. On a processor with performance and efficiency cores the
#' last digits, and so a convergence warning, can differ. \code{\link{maihda_contrasts}} and
#' \code{\link{maihda_proportional_odds_test}} draw all their random numbers before the first
#' refit, so what you draw after a call that an interrupt or a handler of yours ended early can
#' differ. And the workers give R's own warnings in the language your session had when they
#' started.
#'
#' \strong{When it pays.} Starting the workers and loading the package there takes several
#' seconds, and each worker holds a copy of the package and of the model, a few hundred
#' megabytes of memory. The simulated outcomes come on top: about 8 bytes for each row and
#' draw in your session (800 MB for 100,000 rows and 1000 draws), and as much again shared
#' among the workers. Binomial, count and growth models, whose refits take from tenths of a
#' second to tens of seconds each, gain most. A Gaussian model without growth terms refits in
#' a few hundredths of a second and gains little. Use no more workers than the computer has
#' cores.
#'
#' \strong{What the workers need.} They need the versions of \pkg{MAIHDA} and \pkg{lme4}
#' (and of \pkg{ordinal} for \code{\link{maihda_proportional_odds_test}}) that your session
#' has. Only the version numbers are compared, so restart R after you install a package, and
#' start the plan again. Unless they are forks of your session (a \code{multicore} plan), the
#' workers have neither the functions and objects of your workspace nor the packages you
#' attached. The refits of a growth model evaluate its formula again, so write
#' \code{splines::ns(age, 3)} there, not \code{ns(age, 3)}; an optimiser of your own, named in
#' \code{control}, is out of reach for the refits that use it, which are those of a growth
#' model and of any model that \code{lme4::refit()} refits (see
#' \code{\link{summary.maihda_model}}, argument \code{bootstrap}). Refits that a worker cannot
#' do as your session does run in your session instead, and a message says why.
#'
#' \strong{Workers in use.} Only free workers get refits, and with fewer than two the refits
#' run in your session, also with a message. A worker that has done a future of yours is free
#' once you have asked for its value. After an interrupt or a time limit
#' (\code{\link{setTimeLimit}}) end the plan with \code{future::plan(future::sequential)} and
#' start it again: the workers of a \code{multisession} or \code{multicore} plan have been
#' stopped. Those of a cluster of your own (\code{plan(cluster, workers = cl)}) finish their
#' refits first, so make that cluster again as well before you use it for anything else.
#'
#' Bayesian models (\code{engine = "brms"}) have posterior intervals and no bootstrap;
#' \code{cores} in \code{\link{fit_maihda}} or \code{\link{maihda}} runs their chains in
#' parallel.
#'
#' @seealso \code{\link{summary.maihda_model}}, \code{\link{calculate_pcv}}
#' @examples
#' \donttest{
#' if (requireNamespace("future", quietly = TRUE)) {
#'   fit <- fit_maihda(BMI ~ Age + (1 | Gender:Race), data = maihda_health_data)
#'   plan_before <- future::plan(future::multisession, workers = 2)
#'   set.seed(1)
#'   print(summary(fit, bootstrap = TRUE, n_boot = 200))
#'   future::plan(plan_before)
#' }
#' }
#' @name maihda_parallel
NULL

# How many workers of the user's future::plan() are free; 1 stands for this session. The
# future package is asked only where it is loaded, or where its option or its environment
# variable names a plan: otherwise there is none, and a bootstrap does not load it. A process
# forked from the session (parallel::mclapply()) shares the session's connections to the
# workers and must not use them. The attribute "busy" tells a plan whose workers do other work.
maihda_refit_workers <- function() {
  planned <- !is.null(getOption("future.plan")) || nzchar(Sys.getenv("R_FUTURE_PLAN"))
  if (!isNamespaceLoaded("future") &&
        !(planned && requireNamespace("future", quietly = TRUE))) {
    return(1)
  }
  is_child <- get0("isChild", envir = asNamespace("parallel"), mode = "function",
                   inherits = FALSE)
  if (is.function(is_child) && is_child()) {
    return(1)
  }
  workers <- future::nbrOfWorkers()
  # Not every backend can tell, nor every version of future.
  free <- tryCatch(future::nbrOfFreeWorkers(), error = function(e) NA)
  if (is.na(free)) {
    free <- workers
  }
  if (workers >= 2 && free < 2) structure(1, busy = TRUE) else free
}

# The loop of a parametric bootstrap over `n` draws: a list of .statistic(draw, ...), NULL
# where it stopped with an error. .draw(i) makes the i-th draw, always in this session and in
# this order. .statistic() refits, without random numbers, and `...` holds what it needs
# besides the draw: the fitted model and constants.
#
# With two or more free workers (maihda_refit_workers()) each gets one batch of neighbouring
# draws. The warnings and messages of a draw are held there and signalled here, in the order
# of the draws. A batch that a worker does not do as this session would (maihda_refit_batch()),
# or that fails there, is done here. So is a draw without a value there, because what stopped
# it need not stop it here: this session has the user's functions, which lme4 may look up by
# name, and the handlers around the call. A message says why, once, where the workers do less
# than this session; the attribute "refused" then tells a caller with further draws of the
# same model to keep them here (`.here`). `.engine` is the package that refits, and `.replay`
# says that .statistic() evaluates the call of the growth fit `model` again.
maihda_map_draws <- function(n, .draw, .statistic, ..., .engine = "lme4", .replay = FALSE,
                             .here = FALSE) {
  one <- function(draw) tryCatch(.statistic(draw, ...), error = maihda_no_refit)
  refused <- FALSE
  refuse <- function(why) {
    if (!refused) {
      message("Bootstrap refits that the workers of future::plan() cannot do run in this ",
              "session. ", why)
    }
    refused <<- TRUE
  }

  workers <- if (.here) 1 else maihda_refit_workers()
  if (min(workers, n) < 2) {
    if (isTRUE(attr(workers, "busy"))) {
      refuse(paste("Fewer than two of them are free. After an interrupt, end the plan with",
                   "future::plan(future::sequential) and start it again."))
    }
    out <- lapply(seq_len(n), function(i) {
      draw <- .draw(i)
      one(draw)
    })
    return(if (refused) structure(out, refused = TRUE) else out)
  }

  draws <- lapply(seq_len(n), .draw)
  batches <- split(seq_len(n), cut(seq_len(n), min(workers, n), labels = FALSE))
  # As bytes, once for all batches. A process that reads a function or a model of a package
  # loads the package before it reads on, and this session would wait for each worker in turn.
  job <- serialize(list(run = maihda_refit_batch,
                        args = list(.statistic = .statistic, .replay = .replay,
                                    .settings = maihda_refit_settings(.engine), ...)), NULL)
  futures <- list()
  # For a call that is left while they run (an interrupt, a time limit).
  on.exit(maihda_cancel_futures(futures), add = TRUE)
  for (k in seq_along(batches)) {
    futures[[k]] <- tryCatch(maihda_refit_future(draws[batches[[k]]], job),
                             error = maihda_error_text)
  }
  # All of them before the first warning or message is signalled: a handler around the call may
  # leave there, and an answer nobody has asked for would be the next one the user gets from
  # the workers of plan(cluster), which cannot be stopped.
  collected <- lapply(futures, maihda_refit_collect)
  futures <- list()

  out <- vector("list", n)
  for (k in seq_along(batches)) {
    done <- collected[[k]]
    if (is.character(done)) {
      refuse(done)
    }
    for (j in seq_along(batches[[k]])) {
      i <- batches[[k]][j]
      there <- if (is.character(done)) list() else done[[j]]
      value <- there$value
      if (is.null(value)) {
        value <- one(draws[[i]])
        if (!is.null(value) && isTRUE(nzchar(there$error))) {
          refuse(paste("A refit that works here stopped there:", there$error))
        }
      } else {
        maihda_signal_conditions(there$conditions)
      }
      if (!is.null(value)) {
        out[[i]] <- value
      }
    }
  }
  structure(out, refused = refused)
}

# The future whose value is maihda_refit_batch() for the draws `draws`, done by a worker.
# `job` holds that function and its other arguments (maihda_map_draws()). Only what `globals`
# names is sent. The conditions of the refits come back in the value; any other is about
# starting the worker and is dropped. Nothing random runs there (`seed`). `label` is what future
# calls it when it tells the user of a stopped one.
maihda_refit_future <- function(draws, job) {
  future::future({
    if (requireNamespace("MAIHDA", quietly = TRUE)) {
      job <- unserialize(job)
      do.call(job$run, c(list(.draws = draws), job$args))
    } else {
      "MAIHDA is not installed there."
    }
  }, globals = list(draws = draws, job = job), conditions = character(0), seed = NULL,
  label = "MAIHDA bootstrap refits")
}

# What `future`, one of maihda_refit_future(), gave: its value or, as text, why it has none (it
# is a text itself where it did not start). The wait is outside value(), which takes a time
# limit for the loss of its worker; it asks less and less often, as asking a batch scheduler is
# not free.
maihda_refit_collect <- function(future) {
  if (is.character(future)) {
    return(future)
  }
  wait <- 0.05
  tryCatch({
    while (!future::resolved(future)) {
      Sys.sleep(wait)
      wait <- min(1.02 * wait, 1)
    }
    future::value(future)
  }, error = maihda_error_text)
}

# The text of the error `e`, for a handler that goes on after it: without a refit, a group or
# a PCV that failed, or without a worker. A time limit of the user's (setTimeLimit(),
# R.utils::withTimeout()) is no such failure and stops the call. R gives it no class, so its
# text tells, in the language of the session. An error of the user's own making (an optimiser's)
# may have no text, several, or one that is not valid in this encoding.
maihda_error_text <- function(e) {
  text <- paste(conditionMessage(e), collapse = " ")
  limits <- gettext("reached elapsed time limit", "reached CPU time limit",
                    "reached session elapsed time limit", "reached session CPU time limit",
                    domain = "R")
  if (validEnc(text) && any(vapply(limits, grepl, logical(1), text, fixed = TRUE))) {
    stop(e)
  }
  text
}

# `value` in place of a refit that failed: the handler of the errors a bootstrap passes over.
maihda_no_refit <- function(e, value = NULL) {
  maihda_error_text(e)
  value
}

# One batch of maihda_map_draws() on a worker: for each draw the value of .statistic(), NULL
# where it stopped, the warnings and messages it gave, and the error that stopped it. Or, as
# text, why this worker would not refit as the session that made the draws does; `.settings`
# are the maihda_refit_settings() of that session.
maihda_refit_batch <- function(.draws, .statistic, .settings, .replay, ...) {
  # Before anything of the package is called: another version need not have it.
  versions <- vapply(names(.settings$versions), .settings$version_of, character(1))
  if (!identical(versions, .settings$versions)) {
    describe <- function(v) paste(names(v), v, collapse = ", ")
    return(paste0("They have ", describe(versions), "; this session has ",
                  describe(.settings$versions), "."))
  }
  # An option that only this process has is unset.
  unset <- setdiff(maihda_refit_options(), names(.settings$options))
  old <- options(c(.settings$options, stats::setNames(vector("list", length(unset)), unset)))
  on.exit(options(old), add = TRUE)
  rules <- environment(lme4::nloptwrap)
  own <- rules$defaultControl
  if (!identical(own, .settings$nloptwrap)) {
    rules$defaultControl <- .settings$nloptwrap
    on.exit(rules$defaultControl <- own, add = TRUE)
  }
  collate <- Sys.getlocale("LC_COLLATE")
  if (!identical(collate, .settings$collate)) {
    # It warns where this system does not have that locale.
    suppressWarnings(Sys.setlocale("LC_COLLATE", .settings$collate))
    on.exit(Sys.setlocale("LC_COLLATE", collate), add = TRUE)
  }
  if (.replay && !maihda_replays_growth_fit(list(...)$model)) {
    return(paste("The call of the growth model does not do the same there. Does its formula or",
                 "its optimiser need a function or an object of your workspace, or of a",
                 "package you attached?"))
  }
  lapply(.draws, function(draw) {
    conditions <- list()
    error <- ""
    # Without the environment of a function in its call: the warning of Nelder_Mead() at its
    # evaluation limit holds the deviance function there, and with it the data of the refit.
    hold <- function(cnd) {
      if (is.call(cnd$call)) {
        for (i in seq_along(cnd$call)) {
          if (typeof(cnd$call[[i]]) == "closure") {
            environment(cnd$call[[i]]) <- baseenv()
          }
        }
      }
      conditions[[length(conditions) + 1L]] <<- cnd
    }
    value <- tryCatch(
      withCallingHandlers(
        .statistic(draw, ...),
        warning = function(w) {
          # Under options(warn = 2) the warning is an error where it is given, unless a handler
          # around the user's call muffles it: only the session can tell, so the draw ends
          # here, past any tryCatch() of its own.
          if (getOption("warn") >= 2) {
            stop("")
          }
          hold(w)
          invokeRestart("muffleWarning")
        },
        message = function(m) {
          # That a package is being loaded is news of the worker, not of the refit.
          if (!inherits(m, "packageStartupMessage")) {
            hold(m)
          }
          invokeRestart("muffleMessage")
        }),
      error = function(e) {
        error <<- paste(conditionMessage(e), collapse = " ")
        NULL
      })
    list(value = value, conditions = conditions, error = error)
  })
}

# What a refit reads from its session besides the model and the user's workspace: options, the
# stopping rules of lme4's nloptwrap() (kept in the environment of that function), the sort
# order (the levels of a character variable follow it) and the packages that do it, this one
# and `engine`, by their maihda_loaded_version().
maihda_refit_settings <- function(engine = "lme4") {
  list(options = options()[maihda_refit_options()],
       nloptwrap = environment(lme4::nloptwrap)$defaultControl,
       collate = Sys.getlocale("LC_COLLATE"),
       versions = vapply(c("MAIHDA", engine), maihda_loaded_version, character(1)),
       version_of = maihda_loaded_version)
}

# The names of the options that a refit reads, of those that are set.
maihda_refit_options <- function() {
  set <- names(options())
  set[set %in% c("warn", "contrasts", "na.action", "lmerControl", "glmerControl") |
        startsWith(set, "lme4.")]
}

# The version of a loaded package, and the folder of one loaded from its source
# (pkgload::load_all()), whose code the installed package of that version need not have. With
# base R alone, for workers with another version of this package (maihda_refit_batch()).
maihda_loaded_version <- function(package) {
  version <- unname(getNamespaceVersion(package))
  path <- getNamespaceInfo(package, "path")
  if (file.exists(file.path(path, "R", paste0(package, ".rdb")))) {
    version
  } else {
    paste(version, "from", path)
  }
}

# Does this process evaluate the call of the growth fit `model` as the session that fitted it
# did? The refit of a draw evaluates it again (maihda_growth_draw_call()) and drops, without a
# word, the restarts whose call stops. TRUE where lme4 finds the optimisers the call names and
# the call gives the model matrices and the offset of the fit.
maihda_replays_growth_fit <- function(model) {
  tryCatch({
    replay <- maihda_growth_draw_call(model, lme4::getME(model, "y"))
    # As lme4 looks an optimiser up: by its name, but optimx in the package of that name. One
    # given as a function may need what only the session has.
    optimizers <- c(eval(replay$call$control, replay$env)$optimizer)
    found <- vapply(optimizers, function(name) {
      is.character(name) &&
        ((name == "optimx" && nzchar(system.file(package = "optimx"))) ||
           is.function(get0(name, envir = asNamespace("lme4"))))
    }, logical(1))
    replay$call[[1L]] <- if (lme4::isLMM(model)) {
      quote(lme4::lFormula)
    } else {
      quote(lme4::glFormula)
    }
    parsed <- suppressMessages(suppressWarnings(eval(replay$call, replay$env)))
    # The numbers alone: the names in the matrices do not enter a refit.
    parts <- function(X, Zt, frame) {
      list(as.numeric(X), Zt@i, Zt@p, Zt@x, stats::model.offset(frame))
    }
    all(found) && isTRUE(all.equal(
      parts(parsed$X, parsed$reTrms$Zt, parsed$fr),
      parts(lme4::getME(model, "X"), lme4::getME(model, "Zt"), model@frame),
      tolerance = 1e-10))
  }, error = function(e) FALSE)
}

# For a bootstrap that is left: collect the futures that are done, which frees their workers,
# and stop the others where the installed future can. Its cancel() is newer than the rest used
# here, and does not stop the workers of plan(cluster). A stopped future is not collected: that
# starts its worker again, which takes future several seconds for each on Windows, while the
# user waits for the prompt. Until then its worker does not count as free.
maihda_cancel_futures <- function(futures) {
  futures <- Filter(function(f) inherits(f, "Future"), futures)
  done <- vapply(futures, function(f) {
    tryCatch({
      done <- future::resolved(f)
      if (done) {
        future::value(f, stdout = FALSE, signal = FALSE)
      }
      done
    }, error = function(e) TRUE)
  }, logical(1))
  if (!all(done) && "cancel" %in% getNamespaceExports("future")) {
    getExportedValue("future", "cancel")(futures[!done])
  }
  invisible(NULL)
}
