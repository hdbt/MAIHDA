# 2026-12-19 (single finding 2026-12-19-app-covariate-overlap): the Shiny app's
# sidebar let one column be a covariate and a grouping variable, or a covariate and
# the outcome, at once. The covariate picker's choices were set only when the data
# changed, so a selected covariate that was then added to the grouping variables, or
# chosen as the outcome, stayed selected, and the fit put a stratum dimension in the
# null model (its between-stratum variance at zero, the PCV unavailable). The
# covariate choices now follow the outcome and the grouping variables. Per the user,
# the grouping picker, which offered every column, no longer offers the outcome:
# strata built from the outcome's own tertiles gave a null stratum variance of 95.7
# against 26.1 on maihda_sim_data[1:300, ]. A column that a late reload puts back in
# a picker it left is dropped again, and the observers do not depend on
# intersect(NULL, y) being NULL, which it is only from R 4.2.0 on.
#
# The server's picker updates are recorded by replacing updateSelectizeInput() in the
# sourced app's environment. No block draws a random number.

co19_keep_seed <- function(expr) {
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
# recorded in app_env$co19_log in place of being sent to a browser.
co19_source_app <- function() {
  for (pkg in maihda_app_required_packages()) skip_if_not_installed(pkg)
  app_file <- system.file("shiny", "app.R", package = "MAIHDA")
  if (app_file == "") {
    app_file <- file.path("inst", "shiny", "app.R")
  }
  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  app_env <- new.env(parent = globalenv())
  suppressPackageStartupMessages(suppressWarnings(sys.source(app_file, envir = app_env)))
  app_env$co19_log <- list()
  app_env$updateSelectizeInput <- function(session, inputId, label = NULL,
                                           choices = NULL, selected = NULL,
                                           options = list(), server = FALSE) {
    app_env$co19_log[[length(app_env$co19_log) + 1L]] <-
      list(id = inputId, choices = choices, selected = selected)
    invisible(NULL)
  }
  app_env
}

# The updates of one picker recorded after the first `from` entries of the log.
co19_updates <- function(app_env, from, id = "covariates") {
  log <- app_env$co19_log
  new <- if (length(log) > from) log[seq(from + 1L, length(log))] else list()
  Filter(function(e) identical(e$id, id), new)
}

# The last of them, or NULL when there is none.
co19_last <- function(app_env, from, id = "covariates") {
  up <- co19_updates(app_env, from, id)
  if (length(up) > 0L) up[[length(up)]] else NULL
}

# The NHANES pickers as the server fills them and the browser reports them back:
# outcome Obese, grouping variables Gender, Race and Age.
co19_health <- function(session) {
  session$setInputs(dataset = "health")
  session$setInputs(outcome = "Obese", group_vars = c("Gender", "Race", "Age"))
}

test_that("a covariate added to the grouping variables leaves the covariates", {
  skip_on_cran()
  app_env <- co19_source_app()
  co19_keep_seed(shiny::testServer(app_env$server, {
    co19_health(session)
    session$setInputs(covariates = c("Education", "Poverty"))
    mark <- length(app_env$co19_log)
    session$setInputs(group_vars = c("Gender", "Race", "Age", "Education"))
    up <- co19_updates(app_env, mark)
    expect_length(up, 1L)
    last <- co19_last(app_env, mark)
    expect_identical(last$choices, c("BMI", "Poverty"))
    expect_identical(last$selected, "Poverty")
    # The grouping and outcome pickers are left alone.
    expect_length(co19_updates(app_env, mark, "group_vars"), 0L)
    expect_length(co19_updates(app_env, mark, "outcome"), 0L)
  }))
})

test_that("a covariate chosen as the outcome leaves the covariates", {
  skip_on_cran()
  app_env <- co19_source_app()
  co19_keep_seed(shiny::testServer(app_env$server, {
    co19_health(session)
    session$setInputs(covariates = c("Education", "BMI"))
    mark <- length(app_env$co19_log)
    session$setInputs(outcome = "Education")
    last <- co19_last(app_env, mark)
    # Obese, no longer the outcome, is offered again.
    expect_identical(last$choices, c("BMI", "Obese", "Poverty"))
    expect_identical(last$selected, "BMI")
  }))
})

test_that("the covariate choices follow the grouping variables both ways", {
  skip_on_cran()
  app_env <- co19_source_app()
  co19_keep_seed(shiny::testServer(app_env$server, {
    co19_health(session)
    session$setInputs(covariates = "BMI")

    # A column added to the grouping variables is no longer offered as a covariate,
    # and the covariates selected stay.
    mark <- length(app_env$co19_log)
    session$setInputs(group_vars = c("Gender", "Race", "Age", "Poverty"))
    last <- co19_last(app_env, mark)
    expect_identical(last$choices, c("BMI", "Education"))
    expect_identical(last$selected, "BMI")

    # Taken out of the grouping variables, it is offered again: the choices are those
    # the data were loaded with, but the browser holds the shorter ones.
    mark <- length(app_env$co19_log)
    session$setInputs(group_vars = c("Gender", "Race", "Age"))
    last <- co19_last(app_env, mark)
    expect_identical(last$choices, c("BMI", "Education", "Poverty"))
    expect_identical(last$selected, "BMI")

    mark <- length(app_env$co19_log)
    session$setInputs(group_vars = c("Gender", "Race"))
    last <- co19_last(app_env, mark)
    expect_identical(last$choices, c("BMI", "Age", "Education", "Poverty"))
    expect_identical(last$selected, "BMI")
  }))
})

test_that("the outcome is not offered as a grouping variable", {
  skip_on_cran()
  app_env <- co19_source_app()
  co19_keep_seed(shiny::testServer(app_env$server, {
    session$setInputs(dataset = "health")
    fill <- co19_updates(app_env, 0L, "group_vars")
    expect_length(fill, 1L)
    expect_identical(fill[[1]]$choices,
                     c("BMI", "Age", "Gender", "Race", "Education", "Poverty"))
    expect_identical(fill[[1]]$selected, c("Gender", "Race", "Age"))
    session$setInputs(outcome = "Obese", group_vars = c("Gender", "Race", "Age"))

    # A grouping variable chosen as the outcome leaves the grouping variables and
    # the covariate choices; Obese, no longer the outcome, is offered in both.
    mark <- length(app_env$co19_log)
    session$setInputs(outcome = "Age")
    groups <- co19_updates(app_env, mark, "group_vars")
    expect_length(groups, 1L)
    last <- co19_last(app_env, mark, "group_vars")
    expect_identical(last$choices, c("BMI", "Obese", "Gender", "Race", "Education", "Poverty"))
    expect_identical(last$selected, c("Gender", "Race"))
    expect_identical(co19_last(app_env, mark)$choices,
                     c("BMI", "Obese", "Education", "Poverty"))

    # The browser reports the reloading grouping picker empty and then the two
    # left: nothing more is sent.
    mark <- length(app_env$co19_log)
    session$setInputs(group_vars = NULL)
    session$setInputs(group_vars = c("Gender", "Race"))
    expect_length(co19_updates(app_env, mark, "group_vars"), 0L)
    expect_length(co19_updates(app_env, mark), 0L)

    # A new outcome that is not a grouping variable leaves the grouping choices; the
    # grouping variables stay.
    mark <- length(app_env$co19_log)
    session$setInputs(outcome = "BMI")
    last <- co19_last(app_env, mark, "group_vars")
    expect_identical(last$choices, c("Obese", "Age", "Gender", "Race", "Education", "Poverty"))
    expect_identical(last$selected, c("Gender", "Race"))

    # Back to Obese: the choices are those the data were loaded with, but the
    # browser holds others, so they are sent.
    mark <- length(app_env$co19_log)
    session$setInputs(outcome = "Obese")
    last <- co19_last(app_env, mark, "group_vars")
    expect_identical(last$choices, c("BMI", "Age", "Gender", "Race", "Education", "Poverty"))
    expect_identical(last$selected, c("Gender", "Race"))
  }))
})

test_that("grouping variables kept for new data leave out its outcome", {
  skip_on_cran()
  app_env <- co19_source_app()
  csv <- tempfile(fileext = ".csv")
  on.exit(unlink(csv), add = TRUE)
  # Gender, the first column, is the upload's default outcome; its default grouping
  # variables would be Edu and Race.
  utils::write.csv(data.frame(Gender = rep(c("f", "m"), 6), Edu = rep(c("lo", "hi"), each = 6),
                              Race = rep(c("a", "b", "c"), 4), Age = rep(c(20, 30, 40, 50), 3),
                              y = seq(1.5, 12.5, by = 1)),
                   csv, row.names = FALSE)
  co19_keep_seed(shiny::testServer(app_env$server, {
    co19_health(session)
    # Gender, Race and Age are all columns of the upload, so they are kept as the
    # grouping variables, less Gender, now the outcome.
    mark <- length(app_env$co19_log)
    session$setInputs(dataset = "upload", upload = list(name = "up.csv", datapath = csv))
    expect_identical(co19_last(app_env, mark, "outcome")$selected, "Gender")
    last <- co19_last(app_env, mark, "group_vars")
    expect_identical(last$choices, c("Edu", "Race", "Age", "y"))
    expect_identical(last$selected, c("Race", "Age"))
    expect_identical(co19_last(app_env, mark)$choices, c("Edu", "y"))
  }))
})

test_that("the pickers are not re-sent when nothing changes", {
  skip_on_cran()
  app_env <- co19_source_app()
  co19_keep_seed(shiny::testServer(app_env$server, {
    session$setInputs(dataset = "health")
    fill <- co19_updates(app_env, 0L)
    expect_length(fill, 1L)
    expect_identical(fill[[1]]$choices, c("BMI", "Education", "Poverty"))

    # The browser reports back the outcome and grouping variables the server set:
    # the choices it already holds are right, so nothing is sent.
    mark <- length(app_env$co19_log)
    session$setInputs(outcome = "Obese", group_vars = c("Gender", "Race", "Age"))
    session$setInputs(covariates = "BMI")
    expect_length(app_env$co19_log, mark)

    # A server-side picker reports an empty selection while it reloads its choices
    # (the outcome picker reports ""); nothing is sent for it, so the selections
    # are not cleared.
    session$setInputs(group_vars = NULL)
    expect_length(app_env$co19_log, mark)
    session$setInputs(group_vars = c("Gender", "Race", "Age"))
    expect_length(app_env$co19_log, mark)
    session$setInputs(outcome = "")
    expect_length(app_env$co19_log, mark)
    session$setInputs(outcome = "Obese")
    expect_length(app_env$co19_log, mark)

    # Another dataset: the server fills the three pickers, the browser reports empty
    # selections while they reload and then the new picks; each picker is sent once,
    # by the fill.
    mark <- length(app_env$co19_log)
    session$setInputs(dataset = "pisa")
    session$setInputs(outcome = "", group_vars = NULL, covariates = NULL)
    session$setInputs(outcome = "math")
    session$setInputs(group_vars = c("gender", "ses"))
    expect_length(app_env$co19_log, mark + 3L)
    groups <- co19_updates(app_env, mark, "group_vars")
    expect_length(groups, 1L)
    expect_false("math" %in% groups[[1]]$choices)
    up <- co19_updates(app_env, mark)
    expect_length(up, 1L)
    expect_false(any(c("math", "gender", "ses") %in% up[[1]]$choices))
  }))
})

test_that("a pending upload leaves the pickers alone", {
  skip_on_cran()
  app_env <- co19_source_app()
  co19_keep_seed(shiny::testServer(app_env$server, {
    co19_health(session)
    session$setInputs(covariates = "BMI")
    # "Upload" chosen and no file yet: there are no data, and the pickers still hold
    # the NHANES columns. Picks made there send nothing.
    mark <- length(app_env$co19_log)
    session$setInputs(dataset = "upload")
    session$setInputs(outcome = "BMI")
    session$setInputs(group_vars = c("Gender", "Race"))
    session$setInputs(covariates = c("Education", "Poverty"))
    expect_length(app_env$co19_log, mark)
  }))
})

test_that("a reload that answers late cannot put a column back", {
  skip_on_cran()
  app_env <- co19_source_app()
  co19_keep_seed(shiny::testServer(app_env$server, {
    co19_health(session)
    session$setInputs(covariates = "Poverty")

    # Two grouping variables added in quick succession: the covariate picker is still
    # reloading from the first change (it reports an empty selection) when the second
    # arrives, and the first reload, which keeps Poverty, answers last.
    session$setInputs(group_vars = c("Gender", "Race", "Age", "Education"))
    session$setInputs(covariates = NULL)
    session$setInputs(group_vars = c("Gender", "Race", "Age", "Education", "Poverty"))
    mark <- length(app_env$co19_log)
    session$setInputs(covariates = "Poverty")
    expect_length(co19_updates(app_env, mark), 1L)
    last <- co19_last(app_env, mark)
    expect_identical(last$choices, "BMI")
    expect_identical(last$selected, character(0))

    # Likewise the outcome put back among the grouping variables.
    session$setInputs(group_vars = c("Gender", "Race"))
    mark <- length(app_env$co19_log)
    session$setInputs(group_vars = c("Gender", "Race", "Obese"))
    expect_length(co19_updates(app_env, mark, "group_vars"), 1L)
    last <- co19_last(app_env, mark, "group_vars")
    expect_identical(last$selected, c("Gender", "Race"))
    expect_identical(last$choices, c("BMI", "Age", "Gender", "Race", "Education", "Poverty"))
  }))
})

test_that("the pickers keep their selections with R 4.1's intersect()", {
  skip_on_cran()
  app_env <- co19_source_app()
  # Before R 4.2.0, intersect(NULL, y) was character(0), not NULL, and DESCRIPTION
  # allows R 4.1. The app's own calls find this copy first.
  app_env$intersect <- function(x, y) {
    y <- as.vector(y)
    unique(y[match(as.vector(x), y, 0L)])
  }
  co19_keep_seed(shiny::testServer(app_env$server, {
    co19_health(session)
    session$setInputs(covariates = "BMI")
    mark <- length(app_env$co19_log)
    session$setInputs(dataset = "pisa")
    session$setInputs(outcome = "", group_vars = NULL, covariates = NULL)
    session$setInputs(outcome = "math")
    session$setInputs(group_vars = c("gender", "ses"))
    expect_length(app_env$co19_log, mark + 3L)
    expect_identical(co19_last(app_env, mark, "group_vars")$selected, c("gender", "ses"))
  }))
})
