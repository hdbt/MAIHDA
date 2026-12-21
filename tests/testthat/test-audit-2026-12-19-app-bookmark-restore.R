# 2026-12-19 (single finding 2026-12-19-app-bookmark-restore): a URL from the Shiny
# app's Bookmark button opened with none of its settings. The UI was a fixed object,
# and Shiny restores a bookmark's inputs only into a UI built for each request, so
# the dataset, family, decomposition and the other plain inputs came back at their
# defaults. The outcome, grouping and covariate pickers get their choices from the
# server, so even a UI built per request has no option to select for them, and the
# observer that fills them fell back to the dataset defaults. The UI is now a
# function of the request, and the first fill selects the bookmark's picker values
# under the sidebar's rules: no outcome among the grouping variables, and neither
# the outcome nor a grouping variable among the covariates.
#
# A bookmark is the restore context Shiny builds from the URL's query string; the
# server's picker updates are recorded by replacing updateSelectizeInput() in the
# sourced app's environment. No block draws a random number.

bm19_keep_seed <- function(expr) {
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

# The app's objects, sourced as test-run_app.R does it, with each picker update
# recorded in app_env$bm19_log in place of being sent to a browser.
bm19_source_app <- function() {
  for (pkg in maihda_app_required_packages()) skip_if_not_installed(pkg)
  app_file <- system.file("shiny", "app.R", package = "MAIHDA")
  if (app_file == "") {
    app_file <- file.path("inst", "shiny", "app.R")
  }
  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  app_env <- new.env(parent = globalenv())
  bm19_keep_seed(suppressPackageStartupMessages(suppressWarnings(
    sys.source(app_file, envir = app_env))))
  app_env$bm19_log <- list()
  app_env$updateSelectizeInput <- function(session, inputId, label = NULL,
                                           choices = NULL, selected = NULL,
                                           options = list(), server = FALSE) {
    app_env$bm19_log[[length(app_env$bm19_log) + 1L]] <-
      list(id = inputId, choices = choices, selected = selected)
    invisible(NULL)
  }
  app_env
}

# The last update of one picker recorded after the first `from` entries of the log,
# or NULL when there is none.
bm19_last <- function(app_env, from, id) {
  log <- app_env$bm19_log
  new <- if (length(log) > from) log[seq(from + 1L, length(log))] else list()
  new <- Filter(function(e) identical(e$id, id), new)
  if (length(new) > 0L) new[[length(new)]] else NULL
}

# A mock session opened from a bookmark URL with this query string.
bm19_session <- function(query) {
  session <- shiny::MockShinySession$new()
  session$restoreContext <- shiny:::RestoreContext$new(query)
  session
}

# A bookmark query string from each input's value written as JSON.
bm19_query <- function(...) {
  json <- c(...)
  enc <- vapply(json, utils::URLencode, character(1), reserved = TRUE)
  paste0("?_inputs_&", paste(names(json), enc, sep = "=", collapse = "&"))
}

# Two bookmark URLs that also name the layout and module inputs, which a URL still
# sets when it names them (the Bookmark button writes the setup only): PISA with
# outcome reading, grouping variables gender and country, covariate escs; NHANES
# with outcome Education, grouping variables Gender, Race, Age and Poverty,
# covariate BMI. Both with family binomial, the crossed-dimensions decomposition,
# no auto-binning and 50 bootstrap samples with seed 7.
bm19_tail <- paste0("&family=%22binomial%22&decomposition=%22crossed-dimensions%22",
                    "&autobin=false&use_boot=true&n_boot=50&seed=7")
bm19_head <- paste0("?_inputs_&dark_mode=%22light%22",
                    "&sidebar_steps=%5B%22step-data%22%2C%22step-model%22%5D",
                    "&main_tabs=%22overview%22&compare-group_var=%22%22",
                    "&compare-plot_type=%22vpc%22&viz-plot_type=%22pred_dev%22")
bm19_pisa <- paste0(bm19_head, "&dataset=%22pisa%22&outcome=%22reading%22",
                    "&group_vars=%5B%22gender%22%2C%22country%22%5D",
                    "&covariates=%22escs%22", bm19_tail)
bm19_health <- paste0(bm19_head, "&dataset=%22health%22&outcome=%22Education%22",
                      "&group_vars=%5B%22Gender%22%2C%22Race%22%2C%22Age%22%2C%22Poverty%22%5D",
                      "&covariates=%22BMI%22", bm19_tail)

test_that("the page restores a bookmark's dataset and options", {
  skip_on_cran()
  app_env <- bm19_source_app()
  expect_true(is.function(app_env$ui))
  # The UI as Shiny builds it for a request carrying the bookmark.
  ui <- app_env$ui
  page <- bm19_keep_seed(shiny:::withRestoreContext(
    shiny:::RestoreContext$new(bm19_pisa), if (is.function(ui)) ui(list()) else ui))
  find <- function(selector) {
    tags <- htmltools::tagQuery(page)$find(selector)$selectedTags()
    vapply(tags, as.character, character(1))
  }
  expect_match(find("#dataset"), '<option value="pisa" selected>', fixed = TRUE)
  expect_match(find("#family"), '<option value="binomial" selected>', fixed = TRUE)
  radios <- find("#decomposition input")
  expect_length(radios, 2L)
  expect_match(radios[grepl("crossed-dimensions", radios)], 'checked="checked"', fixed = TRUE)
  expect_false(grepl("checked", radios[grepl("two-model", radios)]))
  expect_false(grepl("checked", find("#autobin")))
  expect_match(find("#use_boot"), 'checked="checked"', fixed = TRUE)
  expect_match(find("#n_boot"), 'value="50"', fixed = TRUE)
  expect_match(find("#seed"), 'value="7"', fixed = TRUE)
})

test_that("a bookmark brings back its outcome, grouping variables and covariates", {
  skip_on_cran()
  app_env <- bm19_source_app()
  session <- bm19_session(bm19_health)
  bm19_keep_seed(shiny::testServer(app_env$server, {
    # The page holds the bookmarked dataset; the server fills the three pickers.
    session$setInputs(dataset = "health")
    expect_length(app_env$bm19_log, 3L)
    out <- bm19_last(app_env, 0L, "outcome")
    expect_identical(out$selected, "Education")
    expect_identical(out$choices, names(MAIHDA::maihda_health_data))
    groups <- bm19_last(app_env, 0L, "group_vars")
    expect_identical(groups$selected, c("Gender", "Race", "Age", "Poverty"))
    expect_identical(groups$choices, c("BMI", "Obese", "Age", "Gender", "Race", "Poverty"))
    covars <- bm19_last(app_env, 0L, "covariates")
    expect_identical(covars$selected, "BMI")
    expect_identical(covars$choices, c("BMI", "Obese"))

    # The browser reports the reloading pickers empty and then the selections the
    # server set: nothing more is sent.
    session$setInputs(outcome = "", group_vars = NULL, covariates = NULL)
    session$setInputs(outcome = "Education")
    session$setInputs(group_vars = c("Gender", "Race", "Age", "Poverty"))
    session$setInputs(covariates = "BMI")
    expect_length(app_env$bm19_log, 3L)
  }, session = session))
})

test_that("a bookmark's selections are restored by the first fill only", {
  skip_on_cran()
  app_env <- bm19_source_app()
  session <- bm19_session(bm19_pisa)
  bm19_keep_seed(shiny::testServer(app_env$server, {
    session$setInputs(dataset = "pisa")
    expect_identical(bm19_last(app_env, 0L, "outcome")$selected, "reading")
    expect_identical(bm19_last(app_env, 0L, "group_vars")$selected, c("gender", "country"))
    covars <- bm19_last(app_env, 0L, "covariates")
    expect_identical(covars$selected, "escs")
    expect_identical(covars$choices, c("ses", "escs", "math", "low_math"))
    session$setInputs(outcome = "", group_vars = NULL, covariates = NULL)
    session$setInputs(outcome = "reading", group_vars = c("gender", "country"),
                      covariates = "escs")

    # NHANES, whose columns these are not: its defaults.
    mark <- length(app_env$bm19_log)
    session$setInputs(dataset = "health")
    expect_identical(bm19_last(app_env, mark, "outcome")$selected, "Obese")
    expect_identical(bm19_last(app_env, mark, "group_vars")$selected,
                     c("Gender", "Race", "Age"))
    expect_length(bm19_last(app_env, mark, "covariates")$selected, 0L)
    session$setInputs(outcome = "", group_vars = NULL, covariates = NULL)
    session$setInputs(outcome = "Obese", group_vars = c("Gender", "Race", "Age"))

    # Back to PISA: its defaults, not the bookmark's selections.
    mark <- length(app_env$bm19_log)
    session$setInputs(dataset = "pisa")
    expect_identical(bm19_last(app_env, mark, "outcome")$selected, "math")
    expect_identical(bm19_last(app_env, mark, "group_vars")$selected, c("gender", "ses"))
    expect_length(bm19_last(app_env, mark, "covariates")$selected, 0L)
  }, session = session))
})

test_that("a bookmark's selections keep each column in one role", {
  skip_on_cran()
  app_env <- bm19_source_app()
  # An edited URL: the outcome among the grouping variables, a grouping variable
  # among the covariates.
  session <- bm19_session(bm19_query(dataset = '"health"', outcome = '"Gender"',
                                     group_vars = '["Gender","Race"]',
                                     covariates = '["Race","BMI"]'))
  bm19_keep_seed(shiny::testServer(app_env$server, {
    session$setInputs(dataset = "health")
    expect_identical(bm19_last(app_env, 0L, "outcome")$selected, "Gender")
    groups <- bm19_last(app_env, 0L, "group_vars")
    expect_identical(groups$selected, "Race")
    expect_identical(groups$choices, c("BMI", "Obese", "Age", "Race", "Education", "Poverty"))
    covars <- bm19_last(app_env, 0L, "covariates")
    expect_identical(covars$selected, "BMI")
    expect_identical(covars$choices, c("BMI", "Obese", "Age", "Education", "Poverty"))
  }, session = session))
})

test_that("bookmark values that are not column names give the defaults", {
  skip_on_cran()
  app_env <- bm19_source_app()
  # Two outcomes (the default second), a grouping variable that is not a column, a
  # number.
  session <- bm19_session(bm19_query(dataset = '"health"', outcome = '["BMI","Obese"]',
                                     group_vars = '["Gender","Bogus"]',
                                     covariates = "5"))
  bm19_keep_seed(shiny::testServer(app_env$server, {
    session$setInputs(dataset = "health")
    expect_identical(bm19_last(app_env, 0L, "outcome")$selected, "Obese")
    expect_identical(bm19_last(app_env, 0L, "group_vars")$selected, c("Gender", "Race", "Age"))
    expect_length(bm19_last(app_env, 0L, "covariates")$selected, 0L)
  }, session = session))

  # An object in place of the grouping variables; a missing value and a name that
  # is not a column among the covariates.
  app_env <- bm19_source_app()
  session <- bm19_session(bm19_query(dataset = '"health"', outcome = '"BMI"',
                                     group_vars = '{"a":"Gender","b":"Race"}',
                                     covariates = '["Education",null,"Bogus"]'))
  bm19_keep_seed(shiny::testServer(app_env$server, {
    session$setInputs(dataset = "health")
    expect_identical(bm19_last(app_env, 0L, "outcome")$selected, "BMI")
    expect_identical(bm19_last(app_env, 0L, "group_vars")$selected, c("Gender", "Race", "Age"))
    expect_identical(bm19_last(app_env, 0L, "covariates")$selected, "Education")
  }, session = session))

  # Nested arrays, which arrive as matrices.
  app_env <- bm19_source_app()
  session <- bm19_session(bm19_query(dataset = '"health"', outcome = '[["BMI"]]',
                                     group_vars = '[["Gender"],["Race"]]',
                                     covariates = '[["Education"]]'))
  bm19_keep_seed(shiny::testServer(app_env$server, {
    session$setInputs(dataset = "health")
    expect_identical(bm19_last(app_env, 0L, "outcome")$selected, "Obese")
    expect_identical(bm19_last(app_env, 0L, "group_vars")$selected, c("Gender", "Race", "Age"))
    expect_length(bm19_last(app_env, 0L, "covariates")$selected, 0L)
  }, session = session))
})

test_that("an upload bookmark's selections wait for the file", {
  skip_on_cran()
  app_env <- bm19_source_app()
  csv <- tempfile(fileext = ".csv")
  on.exit(unlink(csv), add = TRUE)
  # Without the bookmark, Gender, the first column, would be the outcome and Edu
  # and Race the grouping variables.
  utils::write.csv(data.frame(Gender = rep(c("f", "m"), 6), Edu = rep(c("lo", "hi"), each = 6),
                              Race = rep(c("a", "b", "c"), 4), Age = rep(c(20, 30, 40, 50), 3),
                              y = seq(1.5, 12.5, by = 1)),
                   csv, row.names = FALSE)
  session <- bm19_session(bm19_query(dataset = '"upload"', outcome = '"y"',
                                     group_vars = '["Gender","Edu","Race"]',
                                     covariates = '"Age"'))
  bm19_keep_seed(shiny::testServer(app_env$server, {
    # No file yet: no data and no fill.
    session$setInputs(dataset = "upload")
    expect_length(app_env$bm19_log, 0L)
    session$setInputs(upload = list(name = "up.csv", datapath = csv))
    expect_identical(bm19_last(app_env, 0L, "outcome")$selected, "y")
    expect_identical(bm19_last(app_env, 0L, "group_vars")$selected, c("Gender", "Edu", "Race"))
    covars <- bm19_last(app_env, 0L, "covariates")
    expect_identical(covars$selected, "Age")
    expect_identical(covars$choices, "Age")
  }, session = session))
})

test_that("a session without bookmarked selections keeps the pickers' own", {
  skip_on_cran()
  skip_if_not_installed("shiny")  # used before bm19_source_app() can skip
  # A session not opened from a bookmark, and a bookmark that holds no picker
  # values: the first fill keeps the selections the pickers report.
  sessions <- list(shiny::MockShinySession$new(),
                   bm19_session(bm19_query(dataset = '"health"', family = '"poisson"')))
  for (session in sessions) {
    app_env <- bm19_source_app()
    bm19_keep_seed(shiny::testServer(app_env$server, {
      session$setInputs(dataset = "health", outcome = "BMI", group_vars = c("Age", "Race"),
                        covariates = "Poverty")
      expect_identical(bm19_last(app_env, 0L, "outcome")$selected, "BMI")
      expect_identical(bm19_last(app_env, 0L, "group_vars")$selected, c("Age", "Race"))
      expect_identical(bm19_last(app_env, 0L, "covariates")$selected, "Poverty")
    }, session = session))
  }
})
