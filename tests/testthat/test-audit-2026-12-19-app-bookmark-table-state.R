# 2026-12-19 (single finding 2026-12-19-app-bookmark-table-state): a URL from the
# Shiny app's Bookmark button carried the state every table and plot reports as
# Shiny inputs: DT sends each table's row indices, page state, search and clicks,
# plotly its events, crosstalk its options. With the Data View open on PISA the URL
# was 26,181 characters, 24,116 of them the table's 3,600 row indices; after a fit
# with every tab opened, over 36,000. The server excluded six named inputs only. A
# bookmark now holds the analysis setup alone (the dataset choice, the outcome,
# grouping variables and covariates, auto-binning, family, decomposition and the
# bootstrap options), and every other input is left out, including the inputs that
# appear while the session runs.
#
# The server's setBookmarkExclude() calls are recorded by replacing the function in
# the sourced app's environment; a mock session takes any input name, so the
# inputs a browser sends are set by hand. No block draws a random number.

bmt_keep_seed <- function(expr) {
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

# The app's objects, sourced as test-run_app.R does it, with every exclusion list
# the server sets recorded in app_env$bmt_excluded.
bmt_source_app <- function() {
  for (pkg in maihda_app_required_packages()) skip_if_not_installed(pkg)
  app_file <- system.file("shiny", "app.R", package = "MAIHDA")
  if (app_file == "") {
    app_file <- file.path("inst", "shiny", "app.R")
  }
  old_plan <- future::plan()
  on.exit(future::plan(old_plan), add = TRUE)
  app_env <- new.env(parent = globalenv())
  bmt_keep_seed(suppressPackageStartupMessages(suppressWarnings(
    sys.source(app_file, envir = app_env))))
  app_env$bmt_excluded <- list()
  app_env$setBookmarkExclude <- function(names = character(0), session = NULL) {
    app_env$bmt_excluded[[length(app_env$bmt_excluded) + 1L]] <- names
    invisible(NULL)
  }
  app_env
}

# The exclusion list the server set last.
bmt_excluded <- function(app_env) {
  log <- app_env$bmt_excluded
  if (length(log) > 0L) log[[length(log)]] else character(0)
}

# The analysis setup a bookmark holds, with values as a browser sends them.
bmt_setup <- list(dataset = "pisa", outcome = "reading",
                  group_vars = c("gender", "country"), covariates = "escs",
                  autobin = FALSE, family = "gaussian",
                  decomposition = "crossed-dimensions", use_boot = TRUE,
                  n_boot = 50, seed = 7)

# The other inputs a browser sends once every tab has been opened after a fit, as
# recorded from the running app: the theme, the open tab and panels, the module
# pickers, the buttons and the file upload, the state of a table in the page, a
# table in a module and the per-dimension table that has no output id of its own,
# plotly's events and crosstalk's options.
bmt_dt_state <- function(n) {
  list(time = 1766171234567, start = 0, length = 10, order = list(),
       search = list(search = "", smart = TRUE, regex = FALSE,
                     caseInsensitive = TRUE),
       columns = rep(list(list(visible = TRUE,
                               search = list(search = "", smart = TRUE,
                                             regex = FALSE,
                                             caseInsensitive = TRUE))), n))
}
bmt_table <- function(id, rows, n_cols) {
  vals <- list(NULL, NULL, matrix(integer(0), ncol = 2), utils::head(rows, 10),
               rows, bmt_dt_state(n_cols), "", list())
  names(vals) <- paste0(id, c("_rows_selected", "_columns_selected",
                              "_cells_selected", "_rows_current", "_rows_all",
                              "_state", "_search", "_cell_clicked"))
  vals
}
# A button's value as Shiny hands it to the server; at 0 no observer of it runs.
bmt_button <- function(n = 0L) {
  structure(as.integer(n), class = c("integer", "shinyActionButtonValue"))
}
bmt_others <- c(
  list(dark_mode = "light", main_tabs = "data",
       sidebar_steps = c("step-data", "step-model"),
       `viz-plot_type` = "pred_dev", `compare-plot_type` = "vpc",
       `compare-group_var` = "", `explorer-hud_color_var` = "deviant",
       `explorer-hud_sort_var` = "effect", `explorer-hud_top_n` = 25,
       help = bmt_button(), show_code = bmt_button(),
       overview_start = bmt_button(), overview_help = bmt_button(),
       fit_btn = bmt_button(), `compare-run_group` = bmt_button(),
       `._bookmark_` = bmt_button(), upload = NULL),
  bmt_table("data_table", seq_len(3600), 7),
  bmt_table("compare-nested_table", 1:2, 6),
  bmt_table("htmlwidget-91fe4b2e6bf32ceaac50", 1:3, 3),
  list(`plotly_afterplot-A` = "\"explorer-interactive_plot\"",
       `plotly_relayout-A` = "{\"xaxis.autorange\":true}",
       `plotly_hover-A` = "[{\"curveNumber\":1,\"pointNumber\":0,\"x\":0.12,\"y\":3}]",
       `.clientValue-default-plotlyCrosstalkOpts` =
         list(on = "plotly_click", persistent = FALSE, dynamic = FALSE,
              selectize = FALSE, opacityDim = 0.2, debounce = 0))
)

test_that("a bookmark holds the analysis setup and leaves out every other input", {
  skip_on_cran()
  app_env <- bmt_source_app()
  bmt_keep_seed(shiny::testServer(app_env$server, {
    do.call(session$setInputs, c(bmt_setup, bmt_others))
    expect_true(all(c(names(bmt_setup), names(bmt_others)) %in% names(input)))
    excluded <- bmt_excluded(app_env)
    expect_setequal(setdiff(names(input), excluded), names(bmt_setup))
    expect_true(all(names(bmt_others) %in% excluded))
    expect_false(any(names(bmt_setup) %in% excluded))
  }))
})

test_that("inputs that appear later in the session are left out too", {
  skip_on_cran()
  app_env <- bmt_source_app()
  bmt_keep_seed(shiny::testServer(app_env$server, {
    do.call(session$setInputs, bmt_setup)
    expect_setequal(setdiff(names(input), bmt_excluded(app_env)), names(bmt_setup))
    # The Data View table is drawn: its state arrives as new inputs.
    table <- bmt_table("data_table", seq_len(3600), 7)
    expect_false(any(names(table) %in% bmt_excluded(app_env)))
    do.call(session$setInputs, table)
    expect_true(all(names(table) %in% bmt_excluded(app_env)))
    # Then a plot.
    session$setInputs(`plotly_afterplot-A` = "\"stepwise_pcv_plot\"")
    expect_true("plotly_afterplot-A" %in% bmt_excluded(app_env))
    expect_setequal(setdiff(names(input), bmt_excluded(app_env)), names(bmt_setup))
  }))
})

test_that("the exclusion is current when the Bookmark button's observer runs", {
  skip_on_cran()
  app_env <- bmt_source_app()
  # Shiny makes its observer of the Bookmark button before the app's server runs,
  # and writes the URL from the inputs the exclusion list leaves.
  session <- bmt_keep_seed(shiny::MockShinySession$new())
  written <- NULL
  shiny::withReactiveDomain(session, shiny::observeEvent(
    session$input[["._bookmark_"]],
    written <<- setdiff(names(session$input), bmt_excluded(app_env)),
    ignoreInit = TRUE))
  bmt_keep_seed(shiny::testServer(app_env$server, {
    do.call(session$setInputs, c(bmt_setup, list(`._bookmark_` = bmt_button())))
    expect_null(written)
    # A click on Bookmark that reaches the server with a table's first state.
    do.call(session$setInputs, c(list(`._bookmark_` = bmt_button(1)),
                                 bmt_table("data_table", seq_len(3600), 7)))
    expect_setequal(written, names(bmt_setup))
  }, session = session))
})

test_that("every input in the sidebar is either bookmarked or left out by name", {
  skip_on_cran()
  app_env <- bmt_source_app()
  page <- bmt_keep_seed(app_env$ui(list()))
  side <- htmltools::tagQuery(page)$find("aside")$selectedTags()
  expect_length(side, 1L)
  # Every element with an id, other than labels, outputs, the upload's progress
  # bar and the ids bslib makes up.
  ids <- character(0)
  walk <- function(node) {
    if (inherits(node, "shiny.tag")) {
      id <- node$attribs[names(node$attribs) == "id"]
      cls <- paste(unlist(node$attribs[names(node$attribs) == "class"]), collapse = " ")
      if (length(id) > 0L && node$name != "label" &&
          !grepl("^bslib-", id[[1]]) &&
          !grepl("-output\\b|shiny-file-input-progress", cls)) {
        ids <<- c(ids, as.character(id[[1]]))
      }
      walk(node$children)
    } else if (is.list(node)) {
      for (child in node) walk(child)
    }
  }
  walk(side[[1]])
  # The setup a bookmark holds, and the sidebar inputs it leaves out: the file
  # upload, the fit button and the accordion of the three steps. A new input in
  # the sidebar belongs in one of the two.
  expect_setequal(ids, c(names(bmt_setup), "upload", "fit_btn", "sidebar_steps"))
})
