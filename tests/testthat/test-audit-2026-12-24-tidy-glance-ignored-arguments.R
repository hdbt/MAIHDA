# 2026-12-24 (finding F01): tidy() and glance() took any further argument without a word, on a
# fitted model, on its summary and on a maihda() analysis. On maihda_health_data
# tidy(m, "fixed", conf.level = 0.8) gave the intercept's 95% limits, 28.824 [27.569, 30.079],
# where 80% limits are [28.056, 29.591]; conf_level = 5 passed, tidy(m, "variance",
# bootstrap = TRUE) and glance(m, bootstrap = TRUE) had NA for their limits,
# df_method = "normal" kept the t reference and exponentiate = TRUE left the coefficients on
# the scale of the link. The limits of the stratum effects, tidy()'s default component, are
# 95% limits in summary() whatever its conf_level, so handing the option on to summary() does
# not change them.
#
# The user's decisions: on a fitted model the options go to summary(), broom's conf.level
# counts as conf_level, and the stratum limits follow the level too. A summary and an analysis
# are computed already, so they stop on an option, except on the level the returned limits
# have: functions that build tables send conf.level = 0.95 of their own accord. exponentiate
# = TRUE stops tidy(). Any other argument is ignored, since such functions hand over
# arguments of their own.
#
# A refusal sends the user to the fitted model only with an option that can act on the table
# there. bootstrap = TRUE, for one, would run its refits and return the same strata, and no
# engine but lme4 has refits. On the fitted model tidy() and glance() leave such an option out
# with a warning (the user, 2026-12-25), unless it is at its default.
#
# Random numbers are drawn inside tga24_keep_seed() only, so this file leaves the stream the
# later test files read as it found it (see setup-seed.R).

# Evaluate `expr` under `seed` and put the caller's RNG state back.
tga24_keep_seed <- function(seed, expr) {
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

# 60 rows without random numbers: the 6 strata of sex (2 levels) x eth (3 levels) hold 10
# each, with the means below and the same deviations around them.
tga24_means <- c(2.0, 3.1, 2.9, 3.4, 4.6, 6.0)
tga24_dev <- c(0.5, -0.5, 0.3, -0.3, 0, -0.5, 0.5, -0.3, 0.3, 0)

tga24_data <- function() {
  cells <- expand.grid(sex = c("f", "m"), eth = c("a", "b", "c"),
                       KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  do.call(rbind, lapply(1:6, function(j) {
    data.frame(cells[j, ], y = tga24_means[j] + tga24_dev, row.names = NULL)
  }))
}

# The model, and the analysis at a level, each fitted once for all blocks.
tga24_model <- local({
  model <- NULL
  function() {
    if (is.null(model)) {
      model <<- suppressMessages(fit_maihda(y ~ 1 + (1 | sex:eth), data = tga24_data()))
    }
    model
  }
})

tga24_analysis <- local({
  analyses <- list()
  function(conf_level = 0.95) {
    key <- as.character(conf_level)
    if (is.null(analyses[[key]])) {
      analyses[[key]] <<- suppressMessages(
        maihda(y ~ sex + eth + (1 | sex:eth), data = tga24_data(), conf_level = conf_level))
    }
    analyses[[key]]
  }
})

# What REML gives on this balanced design, in closed form. The intercept is the mean of the
# stratum means, with standard error sqrt(MSB / N) on J - 1 = 5 degrees of freedom. A stratum
# effect is the deviation of the stratum's mean, shrunk by 1 - MSW / MSB, and its conditional
# variance is the between-stratum variance times MSW / MSB.
tga24_truth <- local({
  dev <- tga24_means - mean(tga24_means)
  msb <- 10 * sum(dev^2) / 5
  msw <- 6 * sum(tga24_dev^2) / 54
  list(intercept = mean(tga24_means), intercept_se = sqrt(msb / 60),
       strata = dev * (1 - msw / msb), strata_se = sqrt((msb - msw) / 10 * msw / msb))
})

tga24_fixed_limits <- function(level) {
  tga24_truth$intercept +
    c(-1, 1) * stats::qt((1 + level) / 2, 5) * tga24_truth$intercept_se
}

# Largest distance of the limits of tidy(component = "strata") from the closed form.
tga24_strata_gap <- function(tab, level) {
  sex_eth <- strsplit(tab$label, "[^a-z]+")
  cell <- vapply(sex_eth, function(p) {
    match(p[1], c("f", "m")) + 2 * (match(p[2], c("a", "b", "c")) - 1)
  }, numeric(1))
  half <- stats::qnorm((1 + level) / 2) * tga24_truth$strata_se
  max(abs(tab$conf.low - (tga24_truth$strata[cell] - half)),
      abs(tab$conf.high - (tga24_truth$strata[cell] + half)))
}

tga24_limits <- function(tab) c(tab$conf.low, tab$conf.high)

# A Poisson fit of the same strata: a count model has a response-scale VPC, and its fixed
# effects have normal limits by default.
tga24_counts <- local({
  model <- NULL
  function() {
    if (is.null(model)) {
      model <<- suppressMessages(fit_maihda(y ~ 1 + (1 | sex:eth), family = "poisson",
                                            data = transform(tga24_data(), y = round(y))))
    }
    model
  }
})

# The value of a call, the messages of its warnings in order, and whether it left the random
# state as it was: refits draw their responses from it.
tga24_heard <- function(expr) {
  said <- character()
  tga24_keep_seed(1, {
    before <- .Random.seed
    value <- withCallingHandlers(expr, warning = function(w) {
      said <<- c(said, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    list(value = value, said = said, no_refits = identical(before, .Random.seed))
  })
}

# A value each option of summary() can take, and the options that change the tables of
# tidy() and the row of glance() on a fitted lme4 model, some of them with another one only.
tga24_option_values <- list(bootstrap = TRUE, n_boot = 20, conf_level = 0.8,
                            response_vpc = TRUE, seed = 1, df_method = "normal")
tga24_uses <- list(strata = "conf_level",
                   variance = c("conf_level", "bootstrap", "n_boot"),
                   fixed = c("conf_level", "df_method", "n_boot"),
                   glance = c("conf_level", "bootstrap", "n_boot"))

test_that("tidy() on a fitted model gives limits at the level asked for", {
  m <- tga24_model()
  # The closed form agrees with the 95% limits of a plain call.
  expect_lt(max(abs(tga24_limits(tidy(m, "fixed")) - tga24_fixed_limits(0.95))), 1e-4)
  expect_lt(tga24_strata_gap(tidy(m), 0.95), 1e-4)

  fixed <- tidy(m, "fixed", conf.level = 0.8)
  expect_lt(max(abs(tga24_limits(fixed) - tga24_fixed_limits(0.8))), 1e-4)
  strata <- tidy(m, conf.level = 0.8)
  expect_lt(tga24_strata_gap(strata, 0.8), 1e-4)
  # Nothing else depends on the level.
  others <- function(tab) tab[setdiff(names(tab), c("conf.low", "conf.high"))]
  expect_identical(others(fixed), others(tidy(m, "fixed")))
  expect_identical(others(strata), others(tidy(m)))
  expect_identical(names(strata), names(tidy(m)))
  # The stratum limits are those of maihda_interactions().
  effects <- suppressWarnings(maihda_interactions(m, conf_level = 0.8))
  effects <- effects[match(strata$stratum, effects$stratum), ]
  expect_equal(tga24_limits(strata), c(effects$lower, effects$upper), tolerance = 1e-12)

  # Under summary()'s own name, under a shortened one, and through a function's `...`.
  expect_identical(tidy(m, "fixed", conf_level = 0.8), fixed)
  expect_identical(tidy(m, "fixed", conf = 0.8), fixed)
  expect_identical(tidy(m, conf_level = 0.8), strata)
  wrapper <- function(x, ..., level) tidy(x, ..., conf.level = level)
  expect_identical(wrapper(m, "fixed", level = 0.8), fixed)
  expect_identical(do.call(tidy, list(m, component = "fixed", conf.level = 0.8)), fixed)

  # 95% is the default, and NULL or nothing after the name is no request.
  for (component in c("strata", "variance", "fixed")) {
    expect_identical(tidy(m, component, conf.level = 0.95), tidy(m, component))
    expect_identical(tidy(m, component, conf.level = NULL), tidy(m, component))
  }
  expect_identical(tidy(m, conf.level = ), tidy(m))
  expect_identical(tidy(m, "fixed", conf_level = 0.8, conf.level = NULL), fixed)

  expect_error(tidy(m, conf.level = 5), "'conf_level' must be a single number", fixed = TRUE)
  expect_error(tidy(m, conf.level = 0.8, conf_level = 0.9),
               "'conf_level' is given more than once.", fixed = TRUE)
})

test_that("tidy() and glance() on a fitted model hand summary() its other options", {
  m <- tga24_model()
  # Every option there is, so that one added to summary() is thought of here too.
  expect_setequal(names(tga24_option_values),
                  setdiff(names(formals(summary.maihda_model)), c("object", "...")))

  z <- tidy(m, "fixed", df_method = "normal")
  expect_equal(tga24_limits(z), z$estimate + c(-1, 1) * stats::qnorm(0.975) * z$std.error,
               tolerance = 1e-10)
  expect_true(is.na(z$df))

  # 12 refits are too few for a dependable interval, and summary()'s warning of it comes
  # through.
  boot <- function(f, ...) {
    expect_warning(out <- tga24_keep_seed(1, f(m, ..., bootstrap = TRUE, n_boot = 12)),
                   "n_boot = 12 is low", fixed = TRUE)
    out
  }
  s <- boot(summary, conf_level = 0.8)
  variance <- boot(tidy, "variance", conf.level = 0.8)
  expect_identical(sum(is.finite(tga24_limits(variance))), 4L)
  expect_identical(variance, tidy(s, "variance"))
  g <- boot(glance, conf.level = 0.8)
  expect_true(g$vpc.conf.low < g$vpc && g$vpc < g$vpc.conf.high)
  expect_identical(c(g$vpc.conf.low, g$vpc.conf.high), c(s$vpc$ci_lower, s$vpc$ci_upper))

  expect_identical(glance(m, conf.level = 0.95), glance(m))
  expect_error(glance(m, conf.level = 5), "'conf_level' must be a single number",
               fixed = TRUE)
})

test_that("a summary and an analysis stop on an option they cannot apply", {
  m <- tga24_model()
  s <- summary(m)
  a <- tga24_analysis()
  refusal <- function(what, option, remedy) {
    table <- if (what == "glance") "this row" else paste0("the \"", what, "\" table")
    paste0("already computed, so it cannot apply '", option, "'. ",
           if (option %in% tga24_uses[[what]]) remedy else
             paste0("Nothing in ", table, " depends on '", option, "'."))
  }
  for (option in names(tga24_option_values)) {
    given <- tga24_option_values[option]
    for (component in c("strata", "variance", "fixed")) {
      expect_error(do.call(tidy, c(list(s, component), given)),
                   refusal(component, option, "Give it to tidy() on the fitted model."),
                   fixed = TRUE)
      expect_error(do.call(tidy, c(list(a, component), given)),
                   refusal(component, option,
                           "Give it to tidy() on the fitted model, x$model."),
                   fixed = TRUE)
      expect_error(do.call(tidy, c(list(a, component, "adjusted"), given)),
                   refusal(component, option,
                           "Give it to tidy() on the fitted model, x$model_adjusted."),
                   fixed = TRUE)
    }
    expect_error(do.call(glance, c(list(s), given)),
                 refusal("glance", option,
                         "Give it to summary(), or to glance() on the fitted model."),
                 fixed = TRUE)
    expect_error(do.call(glance, c(list(a), given)),
                 refusal("glance", option,
                         "Set conf_level (with lme4 also bootstrap / n_boot) on maihda() itself."),
                 fixed = TRUE)
  }
  # Under broom's name and under a shortened one, and several at once.
  expect_error(tidy(a, conf.level = 0.8), "cannot apply 'conf_level'.", fixed = TRUE)
  expect_error(glance(a, conf = 0.8), "cannot apply 'conf_level'.", fixed = TRUE)
  expect_error(tidy(a, "variance", bootstrap = TRUE, n_b = 20),
               "cannot apply 'bootstrap', 'n_boot'. Give them to tidy() on the fitted model",
               fixed = TRUE)
  expect_error(tidy(a, "variance", conf.level = 0.8, response_vpc = TRUE, seed = 1),
               paste("cannot apply 'conf_level', 'response_vpc', 'seed'. Give 'conf_level' to",
                     "tidy() on the fitted model, x$model. Nothing in the \"variance\" table",
                     "depends on 'response_vpc', 'seed'. For the response-scale VPC see",
                     "maihda_vpc_response()."),
               fixed = TRUE)
  # A number that is no level gets the message it gets from summary().
  expect_error(tidy(a, conf.level = 5), "'conf_level' must be a single number", fixed = TRUE)
  expect_error(glance(s, conf.level = 5), "'conf_level' must be a single number", fixed = TRUE)

  # The calls the messages name give what was asked for.
  expect_lt(max(abs(tga24_limits(tidy(a$model, "fixed", conf.level = 0.8)) -
                      tga24_fixed_limits(0.8))), 1e-4)
  adjusted <- tidy(a$model_adjusted, "fixed", conf.level = 0.8)
  expect_equal(tga24_limits(adjusted),
               with(adjusted, c(estimate - stats::qt(0.9, df) * std.error,
                                estimate + stats::qt(0.9, df) * std.error)),
               tolerance = 1e-10)
  a80 <- tga24_analysis(conf_level = 0.8)
  expect_lt(max(abs(tga24_limits(tidy(a80, "fixed")) - tga24_fixed_limits(0.8))), 1e-4)
})

test_that("an option said to change nothing in a table does so in summary()", {
  m <- tga24_model()
  p <- tga24_counts()
  expect_false(is.null(summary(p, response_vpc = TRUE)$vpc_response))
  values <- tga24_option_values
  for (what in names(tga24_uses)) {
    table <- if (what == "glance") glance else function(s) tidy(s, what)
    for (option in setdiff(names(values), tga24_uses[[what]])) {
      x <- if (option %in% c("response_vpc", "seed")) p else m
      given <- c(values[option], if (option == "bootstrap") list(n_boot = 12))
      s <- tga24_keep_seed(1, suppressWarnings(do.call(summary, c(list(x), given))))
      expect_identical(table(s), table(summary(x)), label = paste(what, "with", option))
    }
  }
  # Without refits these change nothing either.
  s <- summary(m, n_boot = 20, conf_level = 0.8)
  expect_identical(tidy(s, "variance"), tidy(summary(m), "variance"))
  expect_identical(tidy(summary(m, n_boot = 20), "fixed"), tidy(summary(m), "fixed"))
})

test_that("an option that changes nothing in what is returned is left out with a warning", {
  m <- tga24_model()
  ask <- function(what, ...) if (what == "glance") glance(m, ...) else tidy(m, what, ...)
  ignored <- function(options, what, unless = "") {
    paste0(if (what == "glance") "glance()" else "tidy()", " ignored ",
           paste0("'", options, "'", collapse = ", "), ": ", unless,
           if (length(options) > 1L) "they change" else "it changes", " nothing in ",
           if (what == "glance") "this row." else paste0("the \"", what, "\" table."))
  }
  no_refits <- c(variance = "without bootstrap = TRUE ",
                 fixed = "without df_method = \"bootstrap\" ",
                 glance = "without bootstrap = TRUE ")
  # What acts by itself. The rest of tga24_uses needs refits as well.
  alone <- list(strata = "conf_level", variance = "bootstrap",
                fixed = c("conf_level", "df_method"), glance = "bootstrap")
  for (what in names(alone)) {
    plain <- ask(what)
    for (option in names(tga24_option_values)) {
      given <- tga24_option_values[option]
      this <- paste(what, "with", option)
      if (option %in% alone[[what]]) {
        if (option == "bootstrap") given$n_boot <- 12
        heard <- tga24_heard(do.call(ask, c(list(what), given)))
        expect_false(any(grepl("ignored", heard$said)), label = this)
        next
      }
      heard <- tga24_heard(do.call(ask, c(list(what), given)))
      needs <- if (option %in% tga24_uses[[what]]) no_refits[[what]] else ""
      expect_identical(heard$said, ignored(option, what, needs), label = this)
      expect_identical(heard$value, plain, label = this)
      expect_true(heard$no_refits, label = this)
    }
    # At its default an option asks for nothing.
    for (method in list("between-within", "between",
                        c("between-within", "normal", "bootstrap"))) {
      expect_warning(
        same <- ask(what, bootstrap = FALSE, n_boot = 1000, conf_level = 0.95,
                    response_vpc = FALSE, seed = NULL, df_method = method), NA)
      expect_identical(same, plain)
    }
    # So does one that carries a name, as an element of a named vector does.
    heard <- tga24_heard(ask(what, bootstrap = c(x = FALSE), n_boot = c(x = 1000),
                             conf_level = c(x = 0.95), seed = 1))
    expect_identical(heard$said, ignored("seed", what))
    # A number that is no level stops, whether the table has limits or not.
    expect_error(ask(what, conf.level = 5), "'conf_level' must be a single number",
                 fixed = TRUE)
  }
  for (what in c("variance", "glance")) {
    heard <- tga24_heard(ask(what, conf.level = 0.8, n_boot = 20, seed = 1))
    expect_identical(heard$said,
                     c(ignored("seed", what),
                       ignored(c("conf_level", "n_boot"), what, no_refits[[what]])))
  }
})

test_that("the other options of a call are applied when one is left out", {
  m <- tga24_model()
  adjusted <- tga24_analysis()$model_adjusted
  ours <- function(heard) grep("() ignored", heard$said, value = TRUE, fixed = TRUE)
  # The refits asked for run, and n_boot and the level act on them. summary() would stop on
  # this df_method: the model has no fixed effect but the intercept.
  s <- tga24_heard(summary(m, bootstrap = TRUE, n_boot = 12, conf_level = 0.8))
  heard <- tga24_heard(tidy(m, "variance", bootstrap = TRUE, n_boot = 12, conf.level = 0.8,
                            df_method = "bootstrap"))
  expect_identical(ours(heard),
                   "tidy() ignored 'df_method': it changes nothing in the \"variance\" table.")
  expect_identical(heard$value, tidy(s$value, "variance"))
  # The row of glance() has two columns more than the summary's.
  heard <- tga24_heard(glance(m, bootstrap = TRUE, n_boot = 12, conf.level = 0.8,
                              df_method = "bootstrap"))
  expect_identical(ours(heard),
                   "glance() ignored 'df_method': it changes nothing in this row.")
  row <- glance(s$value)
  expect_true(row$vpc.conf.low < row$vpc)
  expect_identical(heard$value[names(row)], row)

  # The same for the fixed effects, whose refits come with df_method, also shortened.
  s <- tga24_heard(summary(adjusted, df_method = "bootstrap", n_boot = 12, conf_level = 0.8))
  heard <- tga24_heard(tidy(adjusted, "fixed", bootstrap = TRUE, df_method = "boot",
                            n_boot = 12, conf.level = 0.8))
  expect_identical(ours(heard),
                   "tidy() ignored 'bootstrap': it changes nothing in the \"fixed\" table.")
  expect_identical(heard$value, tidy(s$value, "fixed"))
  expect_true(any(is.finite(tga24_limits(heard$value))))

  # The other references ask for no refits, also shortened. "normal" is what the table has
  # where the limits are normal ones anyway.
  for (method in c("normal", "between-within")) {
    heard <- tga24_heard(tidy(m, "fixed", df_method = substr(method, 1, 4), n_boot = 12))
    expect_identical(heard$said,
                     paste("tidy() ignored 'n_boot': without df_method = \"bootstrap\"",
                           "it changes nothing in the \"fixed\" table."))
    expect_identical(heard$value, tidy(m, "fixed", df_method = method))
  }
  expect_warning(z <- tidy(tga24_counts(), "fixed", df_method = "normal"), NA)
  expect_identical(z, tidy(tga24_counts(), "fixed"))
})

test_that("an ordinal fit is not sent to refits it cannot have", {
  skip_if_not_installed("ordinal")
  d <- tga24_data()
  d$y <- cut(d$y, c(-Inf, 3, 4, Inf), ordered_result = TRUE)
  a <- suppressWarnings(suppressMessages(
    maihda(y ~ sex + eth + (1 | sex:eth), data = d, engine = "ordinal")))
  o <- a$model
  heard <- tga24_heard(tidy(o, "variance", conf.level = 0.8, n_boot = 20))
  expect_identical(heard$said, paste("tidy() ignored 'conf_level', 'n_boot': they change",
                                     "nothing in the \"variance\" table."))
  expect_error(tidy(o, "variance", bootstrap = TRUE), "not available for the ordinal engine",
               fixed = TRUE)
  heard <- tga24_heard(glance(o, conf.level = 0.8, n_boot = 20))
  expect_identical(heard$said,
                   "glance() ignored 'conf_level', 'n_boot': they change nothing in this row.")
  expect_identical(heard$value, glance(o))
  expect_error(glance(o, bootstrap = TRUE), "not available for the ordinal engine",
               fixed = TRUE)
  heard <- tga24_heard(tidy(o, bootstrap = TRUE))
  expect_identical(heard$said,
                   "tidy() ignored 'bootstrap': it changes nothing in the \"strata\" table.")
  expect_identical(heard$value, tidy(o))

  # Its variance components and its VPC have no limits at any level, so the refusal on its
  # summary and its analysis does not send it there either.
  at80 <- summary(o, conf_level = 0.8, n_boot = 20)
  expect_identical(tidy(at80, "variance"), tidy(o, "variance"))
  expect_identical(glance(at80), glance(a$summary))
  for (x in list(a$summary, a)) {
    expect_error(tidy(x, "variance", conf.level = 0.8, n_boot = 20),
                 paste("cannot apply 'conf_level', 'n_boot'. Nothing in the \"variance\" table",
                       "depends on 'conf_level', 'n_boot'."), fixed = TRUE)
    expect_error(glance(x, conf.level = 0.8, n_boot = 20),
                 paste("cannot apply 'conf_level', 'n_boot'. Nothing in this row depends on",
                       "'conf_level', 'n_boot'."), fixed = TRUE)
    expect_error(tidy(x, "fixed", conf.level = 0.8, n_boot = 20),
                 "Nothing in the \"fixed\" table depends on 'n_boot'.", fixed = TRUE)
  }
})

test_that("a summary and an analysis take a request for the level they have", {
  s <- summary(tga24_model())
  a <- tga24_analysis()
  for (component in c("strata", "variance", "fixed")) {
    expect_identical(tidy(s, component, conf.level = 0.95), tidy(s, component))
    for (which in c("null", "adjusted")) {
      expect_identical(tidy(a, component, which, conf.level = 0.95),
                       tidy(a, component, which))
    }
  }
  expect_identical(glance(s, conf.level = 0.95), glance(s))
  expect_identical(glance(a, conf.level = 0.95), glance(a))

  # At another level the stored one passes, and 95% does not, except for the stratum
  # effects, whose limits are 95% limits there too.
  at90 <- list(summary(tga24_model(), conf_level = 0.9), tga24_analysis(conf_level = 0.9))
  for (x in at90) {
    expect_identical(tidy(x, "fixed", conf.level = 0.9), tidy(x, "fixed"))
    expect_identical(glance(x, conf.level = 0.9), glance(x))
    expect_identical(tidy(x, conf.level = 0.95), tidy(s))
    expect_error(tidy(x, "fixed", conf.level = 0.95), "cannot apply 'conf_level'.",
                 fixed = TRUE)
    expect_error(glance(x, conf.level = 0.95), "cannot apply 'conf_level'.", fixed = TRUE)
    expect_error(tidy(x, conf.level = 0.9), "cannot apply 'conf_level'.", fixed = TRUE)
  }

  # A summary saved without its level has 95% limits, or the level of its VPC interval.
  saved <- s
  saved$conf_level <- NULL
  saved$vpc$conf_level <- NULL
  expect_identical(tidy(saved, "fixed", conf.level = 0.95), tidy(s, "fixed"))
  expect_identical(glance(saved, conf.level = 0.95), glance(s))
  expect_error(tidy(saved, "fixed", conf.level = 0.8), "cannot apply 'conf_level'.",
               fixed = TRUE)
  expect_error(glance(saved, conf.level = 0.8), "cannot apply 'conf_level'.", fixed = TRUE)
  saved$vpc$conf_level <- 0.9
  expect_identical(glance(saved, conf.level = 0.9), glance(s))
  expect_error(glance(saved, conf.level = 0.95), "cannot apply 'conf_level'.", fixed = TRUE)
})

test_that("arguments of functions that build tables are ignored", {
  m <- tga24_model()
  objects <- list(m, summary(m), tga24_analysis())
  # modelsummary() hands these over, and mice's pooling the second set.
  sets <- list(
    list(conf.int = TRUE, conf.level = 0.95, vcov = NULL, coef_rename = FALSE),
    list(effects = "fixed", parametric = TRUE, exponentiate = FALSE))
  for (x in objects) {
    for (args in sets) {
      for (component in c("strata", "variance", "fixed")) {
        expect_identical(do.call(tidy, c(list(x, component = component), args)),
                         tidy(x, component))
      }
      expect_identical(do.call(glance, c(list(x), args)), glance(x))
    }
    expect_identical(glance(x, gof_map = NULL), glance(x))
    # They are not evaluated, and an unnamed one is no option either.
    expect_identical(tidy(x, "fixed", effects = stop("evaluated")), tidy(x, "fixed"))
    expect_identical(glance(x, gof_map = stop("evaluated"), 0.8), glance(x))
  }
  # Beside an option they change nothing about it.
  expect_identical(tidy(m, "fixed", effects = stop("evaluated"), conf.level = 0.8),
                   tidy(m, "fixed", conf.level = 0.8))
})

test_that("tidy() stops on exponentiate = TRUE", {
  m <- tga24_model()
  for (x in list(m, summary(m), tga24_analysis())) {
    expect_error(tidy(x, exponentiate = TRUE), "cannot apply 'exponentiate'", fixed = TRUE)
    expect_error(tidy(x, "fixed", exponentiate = TRUE),
                 paste("tidy() cannot apply 'exponentiate': its estimates are on the scale of",
                       "the model's link. Take exp() of 'estimate', 'conf.low' and",
                       "'conf.high' of the strata or the fixed effects."),
                 fixed = TRUE)
    expect_error(tidy(x, exp = TRUE), "cannot apply 'exponentiate'", fixed = TRUE)
    expect_identical(tidy(x, "fixed", exponentiate = FALSE), tidy(x, "fixed"))
    expect_identical(tidy(x, "fixed", exponentiate = NULL), tidy(x, "fixed"))
    expect_identical(tidy(x, "fixed", exponentiate = ), tidy(x, "fixed"))
  }
})

# ---- brms, on posterior draws (no Stan) ---------------------------------------------

test_that("a brms fit's limits at another level are quantiles of its draws", {
  skip_if_not_installed("brms")
  skip_if_not(exists("local_mocked_s3_method", envir = asNamespace("testthat")))
  # Skewed draws, built without random numbers: symmetric limits from the standard error
  # are elsewhere. The draws list the strata in another order than their summary does.
  n <- 401L
  skewed <- function(k, scale) {
    scale * stats::qexp((seq_len(n) - 0.5) / n)[order(sin(k * seq_len(n)))]
  }
  u <- array(c(skewed(1.3, 0.4), -skewed(2.7, 0.9), skewed(3.1, 0.2) - 1), dim = c(n, 3, 1),
             dimnames = list(NULL, c("2", "3", "1"), "Intercept"))
  draws <- data.frame(b_Intercept = skewed(4.3, 1),
                      sd_stratum__Intercept = 1 + skewed(5.9, 0.3),
                      sigma = 1 + skewed(7.1, 0.1))
  summarise <- function(x, probs) {
    c(mean(x), stats::sd(x), stats::quantile(x, probs, names = FALSE))
  }
  labels <- function(probs) c("Estimate", "Est.Error", paste0("Q", 100 * probs))
  local_mocked_bindings(maihda_posterior_draws_brms = function(model) draws)
  local_mocked_bindings(
    ranef = function(object, summary = TRUE, probs = c(0.025, 0.975), ...) {
      if (!summary) return(list(stratum = u[, c("1", "2", "3"), , drop = FALSE]))
      out <- aperm(apply(u, c(2, 3), summarise, probs = probs), c(2, 1, 3))
      dimnames(out)[[2]] <- labels(probs)
      list(stratum = out)
    },
    fixef = function(object, probs = c(0.025, 0.975), ...) {
      matrix(summarise(draws$b_Intercept, probs), nrow = 1,
             dimnames = list("Intercept", labels(probs)))
    },
    VarCorr = function(x, ...) {
      list(stratum = list(sd = matrix(
        summarise(draws$sd_stratum__Intercept, c(0.025, 0.975)), nrow = 1,
        dimnames = list("Intercept", labels(c(0.025, 0.975))))))
    },
    .package = "brms")
  local_mocked_s3_method("summary", "brmsfit", function(object, ...) NULL)
  gaussian <- list(family = "gaussian", link = "identity")
  formula <- y ~ 1 + (1 | stratum)
  m <- structure(list(model = structure(list(formula = formula, family = gaussian),
                                        class = "brmsfit"),
                      engine = "brms", formula = formula, family = gaussian,
                      data = data.frame(y = 0, stratum = c("1", "2", "3"))),
                 class = "maihda_model")

  quantiles <- function(x, level) {
    stats::quantile(x, c((1 - level) / 2, (1 + level) / 2), names = FALSE)
  }
  for (level in c(0.95, 0.8)) {
    strata <- tidy(m, conf.level = level)
    for (j in c("1", "2", "3")) {
      expect_equal(tga24_limits(strata[strata$stratum == j, ]), quantiles(u[, j, 1], level),
                   tolerance = 1e-12)
    }
    expect_equal(tga24_limits(tidy(m, "fixed", conf.level = level)),
                 quantiles(draws$b_Intercept, level), tolerance = 1e-12)
    expect_equal(tga24_limits(tidy(m, "variance", conf.level = level)[1, ]),
                 quantiles(draws$sd_stratum__Intercept^2, level), tolerance = 1e-12)
    g <- glance(m, conf.level = level)
    vpc <- draws$sd_stratum__Intercept^2 / (draws$sd_stratum__Intercept^2 + draws$sigma^2)
    expect_equal(c(g$vpc.conf.low, g$vpc.conf.high), quantiles(vpc, level), tolerance = 1e-12)
  }
  expect_identical(tidy(m, conf.level = 0.95), tidy(m))

  # The variance components and the VPC have limits at the level without refits. Those of the
  # fixed effects are quantiles whatever df_method, and summary() refuses the bootstraps.
  expect_warning(tidy(m, "variance", conf.level = 0.8), NA)
  expect_warning(glance(m, conf.level = 0.8), NA)
  heard <- tga24_heard(glance(m, n_boot = 20))
  expect_identical(heard$said, "glance() ignored 'n_boot': it changes nothing in this row.")
  expect_identical(heard$value, glance(m))
  expect_error(glance(m, bootstrap = TRUE), "only supported for lme4 models", fixed = TRUE)
  heard <- tga24_heard(tidy(m, "fixed", df_method = "normal"))
  expect_identical(heard$said,
                   "tidy() ignored 'df_method': it changes nothing in the \"fixed\" table.")
  expect_identical(heard$value, tidy(m, "fixed"))
  expect_error(tidy(m, "fixed", df_method = "bootstrap"),
               "only available for the lme4 engine", fixed = TRUE)
  expect_error(tidy(m, "variance", bootstrap = TRUE), "only supported for lme4 models",
               fixed = TRUE)
  # The refusal on a summary sends only the level to the fitted model.
  s <- summary(m)
  expect_error(tidy(s, "fixed", df_method = "normal", n_boot = 20),
               paste("cannot apply 'df_method', 'n_boot'. Nothing in the \"fixed\" table",
                     "depends on 'df_method', 'n_boot'."), fixed = TRUE)
  expect_error(tidy(s, "variance", conf.level = 0.8, n_boot = 20),
               paste("Give 'conf_level' to tidy() on the fitted model. Nothing in the",
                     "\"variance\" table depends on 'n_boot'."), fixed = TRUE)
})
