# Covariates held in every model of stepwise_pcv() and pcv_importance() (issue #80).
#
# With covariates C the null model and every step, subset and bootstrap refit hold C as
# fixed effects, and the value of a subset S of `vars` is
#
#   v(S) = 1 - V(C + S) / V(C),
#
# V the between-stratum variance on the `estimation` basis (REML for a Gaussian lmer fit
# by default). The Shapley contributions sum to v(vars); with the stratum dimensions as
# `vars` and the covariates of a maihda() formula as C, that is the PCV maihda() reports.
# The references below fit lme4::lmer() directly. A covariate may not be one of `vars`,
# the outcome, "stratum", a context column or a stratum dimension, and a null model that
# the covariates leave without between-stratum variance is refused as any degenerate
# null is.

# Runs `expr` with a fixed seed and puts the session's random-number state back after.
pac_seeded <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv(), inherits = FALSE)
  on.exit({
    if (had) {
      assign(".Random.seed", old, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  })
  set.seed(seed)
  expr
}

# The value of `expr` and the warnings it raised; messages are dropped.
pac_run <- function(expr) {
  warnings <- character()
  value <- withCallingHandlers(expr,
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) invokeRestart("muffleMessage"))
  list(value = value, warnings = warnings)
}

# 2 x 3 strata, a covariate x whose mean differs by race (so holding it changes the
# between-stratum variance), a stratum interaction effect and a crossed site.
pac_data <- function(n = 300, seed = 80801) {
  pac_seeded(seed, {
    d <- data.frame(gender = sample(c("f", "m"), n, replace = TRUE),
                    race = sample(c("a", "b", "c"), n, replace = TRUE),
                    site = sprintf("s%02d", sample(12, n, replace = TRUE)))
    d$x <- rnorm(n) + c(a = -1, b = 0, c = 1)[d$race]
    d <- make_strata(d, c("gender", "race"))$data
    d$y <- 1 + ifelse(d$gender == "m", 0.6, 0) + c(a = 0, b = 0.5, c = -0.3)[d$race] +
      0.8 * d$x + rnorm(6, sd = 0.4)[as.integer(factor(d$stratum))] +
      rnorm(12, sd = 0.5)[as.integer(factor(d$site))] + rnorm(n)
    d
  })
}

# The data without the stratum column make_strata() added, for maihda() to build its own.
pac_raw <- function(d) d[setdiff(names(d), "stratum")]

# REML between-stratum variance of outcome ~ fixed + (1 | stratum) [+ (1 | context)].
pac_ref_var <- function(d, outcome, fixed, context = NULL) {
  rhs <- c(if (length(fixed)) fixed else "1", "(1 | stratum)",
           if (length(context)) sprintf("(1 | %s)", context))
  m <- suppressMessages(lme4::lmer(stats::reformulate(rhs, response = outcome),
                                   data = d, REML = TRUE))
  as.numeric(lme4::VarCorr(m)$stratum[1])
}

# Reference attribution over two variables a, b with covariates C.
pac_ref_two <- function(d, outcome, a, b, covs, context = NULL) {
  V <- function(S) pac_ref_var(d, outcome, c(covs, S), context)
  V0 <- V(character())
  v_a <- 1 - V(a) / V0
  v_b <- 1 - V(b) / V0
  v_ab <- 1 - V(c(a, b)) / V0
  list(V0 = V0, V_a = V(a), V_ab = V(c(a, b)), total = v_ab,
       phi = stats::setNames(c((v_a + v_ab - v_b) / 2, (v_b + v_ab - v_a) / 2), c(a, b)))
}

test_that("pcv_importance() splits the PCV left after the covariates", {
  skip_on_cran()
  d <- pac_data()
  ref <- pac_ref_two(d, "y", "gender", "race", "x")
  run <- pac_run(pcv_importance(d, "y", c("gender", "race"), covariates = "x"))
  imp <- run$value
  expect_identical(run$warnings, character())

  expect_identical(imp$covariates, "x")
  expect_identical(imp$n_fits, 4L)
  expect_identical(imp$importance$Variable, c("gender", "race"))
  expect_lt(max(abs(imp$importance$Contribution - ref$phi)), 1e-5)
  expect_lt(abs(imp$total_pcv - ref$total), 1e-6)
  expect_lt(abs(imp$null_variance / ref$V0 - 1), 1e-5)
  expect_lt(abs(sum(imp$importance$Contribution) - imp$total_pcv), 1e-12)

  # Holding x moves the attribution: it is not the one without covariates, and x is
  # not a player.
  plain <- pac_run(pcv_importance(d, "y", c("gender", "race")))$value
  expect_gt(abs(plain$total_pcv - imp$total_pcv), 0.01)
  expect_false("x" %in% imp$importance$Variable)

  # The contributions add up to the PCV maihda() reports with x in its formula.
  an <- pac_run(maihda(y ~ x + (1 | gender:race), data = pac_raw(d)))
  expect_identical(an$warnings, character())
  expect_lt(abs(imp$total_pcv / an$value$pcv$pcv - 1), 1e-8)
})

test_that("stepwise_pcv() holds the covariates in the null model and every step", {
  skip_on_cran()
  d <- pac_data()
  ref <- pac_ref_two(d, "y", "gender", "race", "x")
  run <- pac_run(stepwise_pcv(d, "y", c("gender", "race"), covariates = "x"))
  sw <- run$value
  expect_identical(run$warnings, character())

  expect_identical(nrow(sw), 3L)
  expect_identical(sw$Added_Variable, c("None (covariates: x)", "gender", "race"))
  expect_identical(attr(sw, "covariates"), "x")
  expect_lt(max(abs(sw$Variance / c(ref$V0, ref$V_a, ref$V_ab) - 1)), 1e-5)
  expect_lt(max(abs(sw$Total_PCV - c(0, 1 - ref$V_a / ref$V0, ref$total))), 1e-6)
  expect_lt(abs(sw$Step_PCV[3] - (1 - ref$V_ab / ref$V_a)), 1e-6)

  # The last step is the full model of pcv_importance() and maihda()'s adjusted model.
  imp <- pac_run(pcv_importance(d, "y", c("gender", "race"), covariates = "x"))$value
  expect_lt(abs(sw$Total_PCV[3] - imp$total_pcv), 1e-12)
  an <- pac_run(maihda(y ~ x + (1 | gender:race), data = pac_raw(d)))$value
  expect_lt(abs(sw$Total_PCV[3] / an$pcv$pcv - 1), 1e-8)
})

test_that("two covariates are both held in every model", {
  skip_on_cran()
  d <- pac_data()
  # A second covariate that differs by stratum and moves the outcome.
  d$z <- pac_seeded(80802, rnorm(nrow(d), sd = 0.5)) +
    c(a = 0.6, b = -0.2, c = 0)[d$race] + ifelse(d$gender == "m", 0.4, 0)
  d$y2 <- d$y + 0.7 * d$z
  ref <- pac_ref_two(d, "y2", "gender", "race", c("x", "z"))
  imp <- pac_run(pcv_importance(d, "y2", c("gender", "race"), covariates = c("x", "z")))
  sw <- pac_run(stepwise_pcv(d, "y2", c("gender", "race"), covariates = c("x", "z")))
  expect_identical(imp$warnings, character())
  expect_identical(sw$warnings, character())
  expect_lt(max(abs(imp$value$importance$Contribution - ref$phi)), 1e-5)
  expect_lt(abs(imp$value$null_variance / ref$V0 - 1), 1e-5)
  expect_lt(max(abs(sw$value$Variance / c(ref$V0, ref$V_a, ref$V_ab) - 1)), 1e-5)
  expect_identical(sw$value$Added_Variable[1], "None (covariates: x, z)")
  expect_identical(sw$value$Added_Variable[-1], c("gender", "race"))
  expect_true(any(grepl("Covariates: x, z (held in every model",
                        capture.output(print(imp$value)), fixed = TRUE)))
  expect_match(plot(imp$value)$labels$caption, "Covariates held in every model: x, z.",
               fixed = TRUE)
  expect_true(any(grepl("Covariates held in every model, the null included: x, z.",
                        capture.output(print(sw$value)), fixed = TRUE)))
  an <- pac_run(maihda(y2 ~ x + z + (1 | gender:race), data = pac_raw(d)))$value
  expect_lt(abs(imp$value$total_pcv / an$pcv$pcv - 1), 1e-8)
  expect_lt(abs(sw$value$Total_PCV[3] / an$pcv$pcv - 1), 1e-8)
  # Holding x alone is another analysis.
  only_x <- pac_run(pcv_importance(d, "y2", c("gender", "race"), covariates = "x"))$value
  expect_gt(abs(only_x$total_pcv - imp$value$total_pcv), 0.01)
})

test_that("a row missing a covariate leaves every model", {
  skip_on_cran()
  d <- pac_data()
  d$x[c(3, 17, 40, 41, 222)] <- NA
  imp <- pac_run(pcv_importance(d, "y", c("gender", "race"), covariates = "x"))$value
  sw <- pac_run(stepwise_pcv(d, "y", c("gender", "race"), covariates = "x"))$value
  expect_identical(imp$n_obs, nrow(d) - 5L)
  an <- pac_run(maihda(y ~ x + (1 | gender:race), data = pac_raw(d)))$value
  expect_equal(stats::nobs(an$model_adjusted$model), imp$n_obs)
  expect_lt(abs(imp$total_pcv / an$pcv$pcv - 1), 1e-8)
  expect_lt(abs(sw$Total_PCV[3] - imp$total_pcv), 1e-12)
  ref <- pac_ref_two(d[!is.na(d$x), ], "y", "gender", "race", "x")
  expect_lt(abs(imp$total_pcv - ref$total), 1e-6)

  expect_error(pcv_importance(d, "y", c("gender", "race"), covariates = "nope"),
               "Variables not found in data: nope")
  expect_error(stepwise_pcv(d, "y", c("gender", "race"), covariates = "nope"),
               "Variables not found in data: nope")
})

test_that("covariates combine with a crossed context", {
  skip_on_cran()
  d <- pac_data()
  ref <- pac_ref_two(d, "y", "gender", "race", "x", context = "site")
  imp <- pac_run(pcv_importance(d, "y", c("gender", "race"), covariates = "x",
                                context = "site"))
  sw <- pac_run(stepwise_pcv(d, "y", c("gender", "race"), covariates = "x",
                             context = "site"))
  expect_identical(imp$warnings, character())
  expect_identical(sw$warnings, character())
  expect_lt(max(abs(imp$value$importance$Contribution - ref$phi)), 1e-5)
  expect_lt(abs(imp$value$total_pcv - ref$total), 1e-6)
  expect_lt(abs(sw$value$Total_PCV[3] - imp$value$total_pcv), 1e-12)
  expect_true("Context_Variance" %in% names(sw$value))
  an <- pac_run(maihda(y ~ x + (1 | gender:race), data = pac_raw(d), context = "site"))$value
  expect_lt(abs(imp$value$total_pcv / an$pcv$pcv - 1), 1e-8)
})

test_that("covariates = NULL or character() gives the call without covariates", {
  skip_on_cran()
  d <- pac_data()
  vars <- c("gender", "race", "x")
  imp <- pac_run(pcv_importance(d, "y", vars))$value
  expect_identical(pac_run(pcv_importance(d, "y", vars, covariates = NULL))$value, imp)
  expect_identical(pac_run(pcv_importance(d, "y", vars, covariates = character()))$value,
                   imp)
  expect_false("covariates" %in% names(imp))
  sw <- pac_run(stepwise_pcv(d, "y", vars))$value
  expect_identical(pac_run(stepwise_pcv(d, "y", vars, covariates = character()))$value, sw)
  expect_null(attr(sw, "covariates"))
  expect_identical(sw$Added_Variable[1], "None (Intercept only)")

  # The argument comes last, so positional calls keep their meaning.
  expect_identical(utils::tail(names(formals(pcv_importance)), 1), "covariates")
  expect_identical(utils::tail(names(formals(stepwise_pcv)), 1), "covariates")
  dom <- pac_run(pcv_importance(d, "y", vars, "dominance"))$value
  expect_identical(dom$method, "dominance")
})

test_that("covariates that cannot be held in every model are refused", {
  d <- pac_data(n = 60)
  d$site2 <- d$site
  d$z <- d$x + 1
  refusals <- list(
    list(covariates = "gender", vars = "race", msg = "gender defines the strata"),
    list(covariates = c("x", "gender"), vars = "race", msg = "gender defines the strata"),
    list(covariates = "x", vars = c("race", "x"), msg = "x is in both 'vars' and 'covariates'"),
    list(covariates = c("z", "x"), vars = c("race", "x"),
         msg = "x is in both 'vars' and 'covariates'"),
    list(covariates = "y", vars = "race", msg = "the outcome y cannot be a covariate"),
    list(covariates = "stratum", vars = "race", msg = "'stratum' cannot be a covariate"),
    list(covariates = 1, vars = "race", msg = "must be a character vector"),
    list(covariates = c("x", NA), vars = "race", msg = "must be a character vector"),
    list(covariates = "", vars = "race", msg = "must be a character vector"),
    list(covariates = c("x", ""), vars = "race", msg = "must be a character vector"),
    list(covariates = c("x", "x"), vars = "race", msg = "duplicated names: x")
  )
  for (r in refusals) {
    expect_error(pcv_importance(d, "y", r$vars, covariates = r$covariates), r$msg,
                 fixed = TRUE)
    expect_error(stepwise_pcv(d, "y", r$vars, covariates = r$covariates), r$msg,
                 fixed = TRUE)
  }
  msg <- "site is a context column"
  expect_error(pcv_importance(d, "y", "race", context = "site", covariates = "site"),
               msg, fixed = TRUE)
  expect_error(stepwise_pcv(d, "y", "race", context = "site", covariates = "site"),
               msg, fixed = TRUE)
})

test_that("a null model the covariates leave without between-stratum variance is refused", {
  # Every stratum holds the same outcome deviations, shifted by a stratum-level x: the
  # stratum means lie exactly on a line in x, so the null model with x has no
  # between-stratum variance left, while the one without x has plenty.
  dev <- rep(c(-1.4, -0.6, -0.1, 0.3, 0.8, 1.6), 5)
  d <- expand.grid(i = seq_along(dev), a = c("p", "q"), b = c("u", "v"),
                   stringsAsFactors = FALSE)
  d <- make_strata(d, c("a", "b"))$data
  d$x <- c(0, 1, 2.5, 4)[as.integer(interaction(d$a, d$b))]
  d$y <- d$x + dev[d$i]
  expect_error(pac_run(pcv_importance(d, "y", c("a", "b"), covariates = "x")),
               "null model (with the covariates x) is at the zero boundary", fixed = TRUE)
  expect_error(pac_run(stepwise_pcv(d, "y", c("a", "b"), covariates = "x")),
               "null model (with the covariates x) is at the zero boundary", fixed = TRUE)
  expect_gt(pac_run(pcv_importance(d, "y", c("a", "b")))$value$null_variance, 1)
  # The stop names every covariate the null model holds.
  expect_identical(MAIHDA:::maihda_pcv_null_subject(c("x", "w")),
                   "the null model (with the covariates x, w)")
  expect_identical(MAIHDA:::maihda_pcv_null_subject(NULL), "the null model")
})

test_that("the bootstrap refits every subset model with the covariates", {
  skip_on_cran()
  d <- pac_data()
  refit <- MAIHDA:::maihda_refit_draw
  seen <- list()
  local_mocked_bindings(maihda_refit_draw = function(model, newresp) {
    seen[[length(seen) + 1L]] <<- names(lme4::fixef(model))
    refit(model, newresp)
  })
  run <- pac_run(pac_seeded(8080, pcv_importance(d, "y", c("gender", "race"),
                                                 covariates = "x", bootstrap = TRUE,
                                                 n_boot = 15)))
  imp <- run$value
  # The one warning is the notice about so few draws that any n_boot = 15 run raises.
  expect_length(run$warnings, 1L)
  expect_match(run$warnings, "n_boot = 15 is low", fixed = TRUE)
  expect_length(seen, 15L * 4L)
  expect_true(all(vapply(seen, function(nm) "x" %in% nm, logical(1))))
  expect_identical(imp$n_boot_ok, 15L)
  expect_true(all(c("CI_lower", "CI_upper") %in% names(imp$importance)))
})

test_that("print() and plot() name the covariates", {
  skip_on_cran()
  d <- pac_data()
  imp <- pac_run(pcv_importance(d, "y", c("gender", "race"), covariates = "x"))$value
  expect_true(any(grepl("Covariates: x (held in every model", capture.output(print(imp)),
                        fixed = TRUE)))
  expect_match(plot(imp)$labels$caption, "Covariates held in every model: x.", fixed = TRUE)
  sw <- pac_run(stepwise_pcv(d, "y", c("gender", "race"), covariates = "x"))$value
  expect_true(any(grepl("Covariates held in every model, the null included: x.",
                        capture.output(print(sw)), fixed = TRUE)))

  plain <- pac_run(pcv_importance(d, "y", c("gender", "race")))$value
  expect_false(any(grepl("Covariates", capture.output(print(plain)), fixed = TRUE)))
  expect_false(grepl("Covariates", plot(plain)$labels$caption, fixed = TRUE))
  plain_sw <- pac_run(stepwise_pcv(d, "y", c("gender", "race")))$value
  expect_false(any(grepl("Covariates", capture.output(print(plain_sw)), fixed = TRUE)))
})

test_that("the Shiny app's stepwise panel holds the selected covariates", {
  skip_on_cran()
  run <- pac_run(MAIHDA:::maihda_app_fit_models(
    dat = MAIHDA::maihda_sim_data, outcome_var = "health_outcome",
    grouping_vars = c("gender", "race"), additional_covars = "age", family = "gaussian"))
  res <- run$value
  expect_identical(run$warnings, character())
  expect_identical(res$stepwise$Added_Variable,
                   c("None (covariates: age)", "gender", "race"))
  # The last step is the app's adjusted model, its terms in another order. Holding age
  # or not moves this PCV by about 0.03 here, far beyond the tolerance.
  expect_lt(abs(res$stepwise$Total_PCV[3] - res$pcv$pcv), 1e-4)

  code <- MAIHDA:::maihda_app_generate_code(
    outcome_var = "health_outcome", grouping_vars = c("gender", "race"),
    additional_covars = "age", family = "gaussian", dataset = "upload")
  expect_true(grepl(paste0('stepwise_pcv(data, outcome = "health_outcome", ',
                           'vars = c("gender", "race"), covariates = c("age"), ',
                           'family = "gaussian")'), code, fixed = TRUE))
})
