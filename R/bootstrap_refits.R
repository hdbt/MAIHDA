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
#' \code{summary(df_method = "bootstrap")} (\code{\link{summary.maihda_model}}), to
#' \code{\link{maihda}}, \code{\link{calculate_pcv}}, \code{\link{compare_maihda}},
#' \code{\link{compare_maihda_groups}}, \code{\link{pcv_importance}} and
#' \code{\link{maihda_contrasts}} with \code{bootstrap = TRUE}, and to
#' \code{\link{maihda_proportional_odds_test}}. Without a plan of two or more workers the
#' refits run in your session.
#'
#' \strong{Results.} The outcomes are simulated in your session. On one computer the same
#' \code{set.seed()} therefore gives the same numbers, warnings and messages with any number
#' of workers.
#'
#' \strong{When it pays.} Starting the workers and loading the package there takes several
#' seconds, and each worker holds a copy of the package and of the model, a few hundred
#' megabytes of memory. Binomial, count and growth models, whose refits take from tenths of
#' a second to several seconds each, gain most. A Gaussian model without growth terms refits
#' in a few hundredths of a second and gains little. Use no more workers than the computer
#' has cores.
#'
#' \strong{What the workers need.} They need the versions of \pkg{MAIHDA} and \pkg{lme4}
#' that your session has. They have neither the functions and objects of your workspace nor
#' the packages you attached. The refits of a growth model evaluate its formula again, so
#' write \code{splines::ns(age, 3)} there, not \code{ns(age, 3)}; an optimiser of your own,
#' named in \code{control}, is out of reach for any model. Refits that a worker cannot do as
#' your session does run in your session instead, and a message says why.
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

# How many processes the user's future::plan() offers. The future package is asked only where
# it is loaded: before that nobody has called future::plan(), and a bootstrap does not load it.
maihda_refit_workers <- function() {
  if (isNamespaceLoaded("future")) future::nbrOfWorkers() else 1
}

# The loop of a parametric bootstrap over `n` draws: a list of .statistic(draw, ...), NULL
# where it stopped with an error. .draw(i) makes the i-th draw, always in this session and in
# this order. .statistic() refits, without random numbers, and `...` holds what it needs
# besides the draw: the fitted model and constants.
#
# With two or more workers (maihda_refit_workers()) each gets one batch of neighbouring draws.
# The warnings and messages of a draw are held there and signalled here, in the order of the
# draws. A batch that a worker does not do as this session would (maihda_refit_batch()), or
# that fails there, is done here. So is a draw without a value there, because what stopped it
# need not stop it here: this session has the user's functions, which lme4 may look up by
# name, and the handlers around the call. A message says why, once, where the workers do less
# than this session; the attribute "refused" then tells a caller with further draws of the
# same model to keep them here (`.here`). `.replay` says that .statistic() evaluates the call
# of the growth fit `model` again.
maihda_map_draws <- function(n, .draw, .statistic, ..., .replay = FALSE, .here = FALSE) {
  one <- function(draw) tryCatch(.statistic(draw, ...), error = function(e) NULL)
  workers <- if (.here) 1 else min(maihda_refit_workers(), n)
  if (workers < 2) {
    return(lapply(seq_len(n), function(i) {
      draw <- .draw(i)
      one(draw)
    }))
  }

  draws <- lapply(seq_len(n), .draw)
  batches <- split(seq_len(n), cut(seq_len(n), workers, labels = FALSE))
  settings <- maihda_refit_settings()
  futures <- list()
  # Leaving early (an interrupt, a handler that jumps out) would let the workers go on with
  # draws nobody waits for.
  on.exit(maihda_cancel_futures(futures), add = TRUE)
  for (k in seq_along(batches)) {
    args <- list(.draws = draws[batches[[k]]], .statistic = .statistic,
                 .settings = settings, .replay = .replay, ...)
    futures[[k]] <- withCallingHandlers(
      tryCatch(maihda_refit_future(args), error = conditionMessage),
      # About the last future of that worker, which maihda_cancel_futures() stopped.
      warning = function(w) {
        if (startsWith(conditionMessage(w), "[FUTURE INTERRUPTED]")) {
          invokeRestart("muffleWarning")
        }
      })
  }

  out <- vector("list", n)
  refused <- FALSE
  refuse <- function(why) {
    if (!refused) {
      message("Bootstrap refits run in this session, not on the workers of future::plan(). ",
              why)
    }
    refused <<- TRUE
  }
  for (k in seq_along(batches)) {
    done <- futures[[k]]
    if (!is.character(done)) {
      done <- tryCatch(future::value(done), error = conditionMessage)
    }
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

# The future whose value is maihda_refit_batch() with the arguments `args`, done by a worker.
# Only what `globals` names is sent. The conditions of the refits come back in the value; any
# other is about starting the worker and is dropped. Nothing random runs there (`seed`).
maihda_refit_future <- function(args) {
  run <- maihda_refit_batch
  future::future({
    if (requireNamespace("MAIHDA", quietly = TRUE)) {
      do.call(run, args)
    } else {
      "MAIHDA is not installed there."
    }
  }, globals = list(run = run, args = args), conditions = character(0), seed = NULL)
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
  old <- options(.settings$options)
  on.exit(options(old), add = TRUE)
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
    hold <- function(cnd) conditions[[length(conditions) + 1L]] <<- cnd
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
          hold(m)
          invokeRestart("muffleMessage")
        }),
      error = function(e) {
        error <<- conditionMessage(e)
        NULL
      })
    list(value = value, conditions = conditions, error = error)
  })
}

# What a refit reads from its session besides the model and the user's workspace: options, the
# sort order (the levels of a character variable follow it) and the packages that do it
# (ordinal's clm() for maihda_proportional_odds_test()), by their maihda_loaded_version().
maihda_refit_settings <- function() {
  opts <- options()
  read <- names(opts) %in% c("warn", "contrasts", "na.action", "lmerControl", "glmerControl") |
    startsWith(names(opts), "lme4.")
  packages <- intersect(c("MAIHDA", "lme4", "ordinal"), loadedNamespaces())
  list(options = opts[read], collate = Sys.getlocale("LC_COLLATE"),
       versions = vapply(packages, maihda_loaded_version, character(1)),
       version_of = maihda_loaded_version)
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
    # As lme4 looks an optimiser up: by its name, but optimx in the package of that name.
    optimizers <- eval(replay$call$control, replay$env)$optimizer
    found <- vapply(if (is.character(optimizers)) optimizers, function(name) {
      (name == "optimx" && nzchar(system.file(package = "optimx"))) ||
        is.function(get0(name, envir = asNamespace("lme4")))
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

# Stop the futures that still run, where the installed future can: its cancel() is newer than
# the rest used here.
maihda_cancel_futures <- function(futures) {
  futures <- Filter(function(f) inherits(f, "Future"), futures)
  if (length(futures) && "cancel" %in% getNamespaceExports("future")) {
    getExportedValue("future", "cancel")(futures)
  }
  invisible(NULL)
}
