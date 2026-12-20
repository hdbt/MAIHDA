# 2026-12-19 (single finding 2026-12-19-app-fit-overlap): maihda_app_fit_models(),
# the worker behind the Shiny app's "Fit MAIHDA Model" button, fitted whatever
# outcome, grouping variables and covariates it was given. With 'race' both a
# grouping variable and a covariate on maihda_sim_data[1:300, ] the null model was
# health_outcome ~ age + race + (1 | stratum), its stratum variance at zero and the
# PCV unavailable; the outcome among the covariates was dropped from the right-hand
# side by lme4 with warnings; the outcome among the grouping variables made its own
# tertiles a stratum dimension (null stratum variance 95.75 against 26.05). The
# sidebar no longer offers these combinations, but a click on Fit while a picker
# reloads, or a direct call, reached the worker. A data column named 'stratum',
# which the pickers offer in every role, was replaced by the worker's stratum ids.
# The worker now refuses all of these before it builds the strata, and the app
# shows the refusal as an error notification and clears the results of an earlier
# fit.
#
# Only the app block draws random numbers (future_promise(seed = TRUE)); it runs
# inside fo19_keep_seed().

fo19_keep_seed <- function(expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    if (had) {
      assign(".Random.seed", old, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }, add = TRUE)
  force(expr)
}

fo19_strata_msg <- paste0("The strata are built in a column named 'stratum', so the ",
                          "data's own 'stratum' column cannot be ")

test_that("maihda_app_role_problems() passes clean roles and names every clash", {
  rp <- maihda_app_role_problems
  expect_identical(rp("y", c("a", "b"), "x"), character())
  expect_identical(rp("y", c("a", "b"), character()), character())
  # Names that only resemble 'stratum' are ordinary columns.
  expect_identical(rp("Stratum", c("strata", "stratum2"), "stratum_id"), character())

  expect_identical(
    rp("y", c("a", "y"), "x"),
    "Each column can take only one role: the outcome 'y' is also a grouping variable.")
  expect_identical(
    rp("y", c("a", "b"), c("x", "y")),
    "Each column can take only one role: the outcome 'y' is also a covariate.")
  expect_identical(
    rp("y", c("a", "b"), c("x", "b")),
    "Each column can take only one role: 'b' is both a grouping variable and a covariate.")
  expect_identical(
    rp("y", c("a", "b", "c"), c("c", "x", "a")),
    paste("Each column can take only one role: 'a' and 'c' are both grouping variables",
          "and covariates."))
  expect_identical(
    rp("y", c("a", "b", "c"), c("c", "b", "a")),
    paste("Each column can take only one role: 'a', 'b' and 'c' are both grouping",
          "variables and covariates."))
  # Every clash in one sentence, the outcome named once per role it takes.
  expect_identical(
    rp("y", c("y", "b"), c("y", "b")),
    paste0("Each column can take only one role: the outcome 'y' is also a grouping ",
           "variable; the outcome 'y' is also a covariate; 'b' is both a grouping ",
           "variable and a covariate."))

  expect_identical(rp("stratum", c("a", "b"), "x"),
                   paste0(fo19_strata_msg, "the outcome; rename it first."))
  expect_identical(rp("y", c("a", "stratum"), "x"),
                   paste0(fo19_strata_msg, "a grouping variable; rename it first."))
  expect_identical(rp("y", c("a", "b"), c("x", "stratum")),
                   paste0(fo19_strata_msg, "a covariate; rename it first."))
  expect_identical(
    rp("y", c("a", "stratum"), "stratum"),
    c("Each column can take only one role: 'stratum' is both a grouping variable and a covariate.",
      paste0(fo19_strata_msg, "a grouping variable or a covariate; rename it first.")))
  # A named or classed outcome string names the same column.
  expect_identical(rp(c(y = "stratum"), c("a", "b"), "x"),
                   paste0(fo19_strata_msg, "the outcome; rename it first."))
  expect_identical(rp(structure("stratum", class = c("glue", "character")), c("a", "b"), "x"),
                   paste0(fo19_strata_msg, "the outcome; rename it first."))
  # A grouping variable listed twice is named once.
  expect_identical(
    rp("y", c("a", "b", "b"), "b"),
    "Each column can take only one role: 'b' is both a grouping variable and a covariate.")
})

test_that("maihda_app_fit_models() refuses a clash before it builds the strata or fits", {
  d <- MAIHDA::maihda_sim_data[1:300, ]
  reached <- character()
  local_mocked_bindings(
    make_strata = function(...) {
      reached <<- c(reached, "make_strata")
      stop("make_strata reached")
    },
    fit_maihda = function(...) {
      reached <<- c(reached, "fit_maihda")
      stop("fit_maihda reached")
    }
  )
  # The error's message, with every warning and message raised before it.
  refusal <- function(dat, ..., family = "gaussian") {
    seen <- character()
    err <- withCallingHandlers(
      tryCatch(maihda_app_fit_models(dat = dat, family = family, ...),
               error = function(e) e),
      warning = function(w) {
        seen <<- c(seen, conditionMessage(w))
        invokeRestart("muffleWarning")
      },
      message = function(m) {
        seen <<- c(seen, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    expect_identical(seen, character())
    if (inherits(err, "error")) conditionMessage(err) else "no error"
  }
  g2 <- c("gender", "race")

  # The finding's call, on both decompositions.
  for (decomp in c("two-model", "crossed-dimensions")) {
    expect_identical(
      refusal(d, outcome_var = "health_outcome", grouping_vars = g2,
              additional_covars = c("age", "race"), decomposition = decomp),
      "Each column can take only one role: 'race' is both a grouping variable and a covariate.")
  }
  expect_identical(
    refusal(d, outcome_var = "health_outcome", grouping_vars = g2,
            additional_covars = c("age", "health_outcome")),
    "Each column can take only one role: the outcome 'health_outcome' is also a covariate.")
  expect_identical(
    refusal(d, outcome_var = "health_outcome", grouping_vars = c(g2, "health_outcome")),
    paste("Each column can take only one role: the outcome 'health_outcome' is also a",
          "grouping variable."))
  # A binomial fit is refused alike.
  db <- d
  db$y01 <- as.integer(db$health_outcome > stats::median(db$health_outcome))
  expect_identical(
    refusal(db, outcome_var = "y01", grouping_vars = g2, additional_covars = c("age", "race"),
            family = "binomial"),
    "Each column can take only one role: 'race' is both a grouping variable and a covariate.")
  # The refusal comes before the complete cases: here the covariate age has no values.
  dn <- d
  dn$age <- NA_real_
  expect_identical(
    refusal(dn, outcome_var = "health_outcome", grouping_vars = g2,
            additional_covars = c("age", "race")),
    "Each column can take only one role: 'race' is both a grouping variable and a covariate.")

  # The data's own 'stratum' column, in each role.
  ds <- d
  ds$stratum <- ds$race
  expect_identical(
    refusal(ds, outcome_var = "health_outcome", grouping_vars = c("gender", "stratum"),
            additional_covars = "age"),
    paste0(fo19_strata_msg, "a grouping variable; rename it first."))
  ds$stratum <- ds$age
  expect_identical(
    refusal(ds, outcome_var = "health_outcome", grouping_vars = g2,
            additional_covars = "stratum"),
    paste0(fo19_strata_msg, "a covariate; rename it first."))
  ds$stratum <- ds$health_outcome
  expect_identical(
    refusal(ds, outcome_var = "stratum", grouping_vars = g2, additional_covars = "age"),
    paste0(fo19_strata_msg, "the outcome; rename it first."))
  expect_identical(
    refusal(ds, outcome_var = c(y = "stratum"), grouping_vars = g2, additional_covars = "age"),
    paste0(fo19_strata_msg, "the outcome; rename it first."))
  # Both kinds of problem at once, in one message.
  ds$stratum <- ds$race
  expect_identical(
    refusal(ds, outcome_var = "health_outcome", grouping_vars = c("gender", "stratum"),
            additional_covars = "stratum"),
    paste0("Each column can take only one role: 'stratum' is both a grouping variable ",
           "and a covariate. ", fo19_strata_msg,
           "a grouping variable or a covariate; rename it first."))

  expect_identical(reached, character())
})

test_that("clean roles and an unused 'stratum' column pass the check", {
  d <- MAIHDA::maihda_sim_data[1:300, ]
  ds <- d
  ds$stratum <- ds$race
  local_mocked_bindings(make_strata = function(...) stop("make_strata reached"))
  for (dat in list(d, ds)) {
    for (decomp in c("two-model", "crossed-dimensions")) {
      expect_error(
        maihda_app_fit_models(dat = dat, outcome_var = "health_outcome",
                              grouping_vars = c("gender", "race"), additional_covars = "age",
                              family = "gaussian", decomposition = decomp),
        "make_strata reached", fixed = TRUE)
    }
  }
})

test_that("the app shows a refused fit as an error notification and clears the earlier results", {
  skip_on_cran()
  for (pkg in maihda_app_required_packages()) skip_if_not_installed(pkg)
  fo19_keep_seed({
    app_file <- system.file("shiny", "app.R", package = "MAIHDA")
    if (app_file == "") {
      app_file <- file.path("inst", "shiny", "app.R")
    }
    old_plan <- future::plan()
    on.exit(future::plan(old_plan), add = TRUE)
    app_env <- new.env(parent = globalenv())
    suppressPackageStartupMessages(suppressWarnings(sys.source(app_file, envir = app_env)))
    future::plan(old_plan)
    # The app's notifications, recorded in place of being sent to a browser.
    app_env$fo19_notes <- list()
    app_env$showNotification <- function(ui, action = NULL, duration = 5, closeButton = TRUE,
                                         id = NULL, type = "default", session = NULL) {
      app_env$fo19_notes[[length(app_env$fo19_notes) + 1L]] <-
        list(text = paste(as.character(ui), collapse = ""), type = type)
      paste0("fo19-", length(app_env$fo19_notes))
    }
    app_env$removeNotification <- function(id, session = NULL) invisible(id)

    shiny::testServer(app_env$server, {
      # Runs the event loop, where a fit's promise resolves, until done() holds.
      pump <- function(done) {
        for (i in seq_len(500)) {
          if (done()) break
          later::run_now(0.01)
          session$flushReact()
        }
      }
      session$setInputs(dataset = "health")
      session$setInputs(outcome = "BMI", group_vars = c("Gender", "Race"),
                        covariates = "Age", family = "gaussian", use_boot = FALSE,
                        n_boot = 100, autobin = TRUE, decomposition = "two-model")
      # An earlier fit fills the tabs.
      session$setInputs(fit_btn = 1)
      pump(function() inherits(model_results(), "maihda_model"))
      earlier <- model_results()
      expect_s3_class(earlier, "maihda_model")
      for (res in list(null_summary_results(), summary_results(), pcv_results(),
                       stepwise_results(), fitted_family(), comparison_results())) {
        expect_false(is.null(res))
      }
      app_env$fo19_notes <- list()

      # Race joins the covariates while it is a grouping variable: the state the
      # server sees when Fit is clicked before the covariate picker's reload comes back.
      session$setInputs(covariates = c("Age", "Race"))
      session$setInputs(fit_btn = 2)
      pump(function() {
        any(vapply(app_env$fo19_notes, function(n) identical(n$type, "error"), logical(1))) ||
          (inherits(model_results(), "maihda_model") && !identical(model_results(), earlier))
      })
      # No callback of the two fits is left for later tests.
      for (i in seq_len(200)) {
        if (later::loop_empty()) break
        later::run_now(0.01)
      }

      types <- vapply(app_env$fo19_notes, function(n) n$type, character(1))
      texts <- vapply(app_env$fo19_notes, function(n) n$text, character(1))
      expect_identical(sum(types == "error"), 1L)
      expect_identical(
        texts[types == "error"],
        paste("Error fitting model: Each column can take only one role: 'Race' is both a",
              "grouping variable and a covariate."))
      for (res in list(model_results(), null_summary_results(), summary_results(),
                       pcv_results(), stepwise_results(), fitted_family(), da_results(),
                       comparison_results(), decomposition_results())) {
        expect_null(res)
      }
    })
  })
})
