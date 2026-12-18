make_workflow_data <- function(seed = 4001, n = 360) {
  set.seed(seed)
  d <- data.frame(
    country = rep(c("A", "B", "C"), length.out = n),
    gender = sample(c("F", "M"), n, replace = TRUE),
    race = sample(c("X", "Y"), n, replace = TRUE),
    age = rnorm(n)
  )
  sk <- interaction(d$gender, d$race, drop = TRUE)
  d$y <- 1 + 0.3 * d$age + rnorm(nlevels(sk), sd = 0.7)[sk] + rnorm(n, sd = 0.4)
  d$bin <- rbinom(n, 1, plogis(-0.2 + 0.4 * d$age + rnorm(nlevels(sk), sd = 0.6)[sk]))
  d
}

test_that("maihda() returns a consistent bundle; groups NULL without group", {
  d <- make_workflow_data()
  a <- suppressMessages(maihda(y ~ age + (1 | gender:race), data = d))

  expect_s3_class(a, "maihda_analysis")
  expect_s3_class(a$model, "maihda_model")
  expect_s3_class(a$summary, "maihda_summary")
  expect_null(a$groups)

  # Overall VPC equals fitting + summarising directly
  m_direct <- fit_maihda(y ~ age + (1 | gender:race), data = d)
  expect_equal(a$summary$vpc$estimate, summary(m_direct)$vpc$estimate, tolerance = 1e-8)
})

test_that("the formula builders quote non-syntactic dimension names safely", {
  skip_on_cran()
  # Regression: maihda_adjusted_formula() (two-model path) and remove_terms()
  # (crossed-dimensions path) built RHS terms with sprintf("`%s`", .), which breaks
  # a legal name containing a backtick. maihda_quote_name() escapes it correctly.
  expect_identical(maihda_quote_name("a`b"), "`a\\`b`")
  expect_identical(maihda_quote_name("gender var"), "`gender var`")

  set.seed(4101)
  n <- 900
  gv <- sample(c("F", "M"), n, TRUE)
  rc <- sample(c("A", "B", "C"), n, TRUE)
  sk <- interaction(gv, rc, drop = TRUE)
  d <- data.frame(
    y = 2 + 0.8 * (gv == "M") + rnorm(nlevels(sk), sd = 1.2)[sk] + rnorm(n, sd = 1),
    `gender var` = gv, race = rc, check.names = FALSE
  )

  # Two-model path: the adjusted formula must add the backtick-quoted main effects.
  a2 <- suppressMessages(suppressWarnings(maihda(y ~ (1 | `gender var`:race), data = d)))
  expect_match(paste(deparse(a2$adjusted_formula), collapse = " "), "`gender var`",
               fixed = TRUE)
  expect_true(is.finite(a2$pcv$pcv))

  # Crossed-dimensions path strips the explicit main effects via remove_terms().
  a3 <- suppressMessages(suppressWarnings(
    maihda(y ~ `gender var` + race + (1 | `gender var`:race), data = d,
           decomposition = "crossed-dimensions")))
  expect_true(is.finite(a3$summary$vpc$estimate))
})

test_that("maihda() with group attaches a comparison equal to compare_maihda_groups()", {
  skip_on_cran()
  d <- make_workflow_data(4002)
  a <- suppressMessages(maihda(y ~ age + (1 | gender:race), data = d, group = "country"))

  expect_s3_class(a$groups, "maihda_group_comparison")
  expect_setequal(a$groups$group, c("A", "B", "C"))

  cmp_direct <- compare_maihda_groups(y ~ age + (1 | gender:race), d, group = "country")
  expect_equal(a$groups$vpc, cmp_direct$vpc, tolerance = 1e-8)
  expect_equal(a$groups$var_between, cmp_direct$var_between, tolerance = 1e-8)
})

test_that("maihda() forwards comparison-only args without leaking them into lmer", {
  skip_on_cran()
  d <- make_workflow_data(4007)
  # min_group_n and shared_strata are compare_maihda_groups args, not lmer args;
  # they must not be passed through to the model fitter.
  expect_no_error(
    a <- suppressMessages(maihda(y ~ age + (1 | gender:race), data = d, group = "country",
                min_group_n = 10, shared_strata = TRUE))
  )
  expect_s3_class(a$groups, "maihda_group_comparison")
})

test_that("maihda() auto-detects a binary outcome consistently for model and groups", {
  skip_on_cran()
  d <- make_workflow_data(4003)
  expect_warning(
    a <- suppressMessages(maihda(bin ~ age + (1 | gender:race), data = d, group = "country")),
    "binary", ignore.case = TRUE
  )
  expect_equal(a$model$family$family, "binomial")
  # The group comparison used the same resolved family (no silent gaussian fallback)
  expect_equal(attr(a$groups, "family"), "binomial")
})

test_that("print and summary methods work for maihda_analysis", {
  skip_on_cran()
  d <- make_workflow_data(4004)
  a <- suppressMessages(maihda(y ~ age + (1 | gender:race), data = d, group = "country"))

  expect_output(print(a), "MAIHDA Analysis")
  expect_output(print(a), "VPC/ICC")
  expect_output(print(a), "Group comparison by 'country'")

  s <- summary(a)
  expect_s3_class(s, "maihda_summary")
  expect_s3_class(attr(s, "groups"), "maihda_group_comparison")
})

test_that("plot.maihda_analysis dispatches to model and group plots", {
  skip_on_cran()
  d <- make_workflow_data(4005)
  a <- suppressMessages(maihda(y ~ age + (1 | gender:race), data = d, group = "country"))

  expect_s3_class(plot(a, type = "vpc"), "ggplot")
  expect_s3_class(plot(a, type = "predicted"), "ggplot")
  expect_s3_class(plot(a, type = "group_vpc"), "ggplot")
  expect_s3_class(plot(a, type = "group_components"), "ggplot")

  # group plots require a group argument
  a_nogroup <- suppressMessages(maihda(y ~ age + (1 | gender:race), data = d))
  expect_error(plot(a_nogroup, type = "group_vpc"), "group", ignore.case = TRUE)
})

test_that("plot(type = 'vpc') honours model = null / adjusted / both", {
  skip_on_cran()
  d <- make_workflow_data(4006)
  a <- suppressMessages(maihda(y ~ age + (1 | gender:race), data = d))
  expect_true(is.finite(a$pcv$pcv))

  # Default: the null-model VPC (backward compatible), now labelled "Null model";
  # the title carries the null model's VPC/ICC value.
  p_null <- plot(a, type = "vpc")
  expect_s3_class(p_null, "ggplot")
  expect_false(inherits(p_null, "patchwork"))
  expect_identical(p_null$labels$subtitle, "Null model")
  expect_true(grepl(sprintf("%.3f", a$summary$vpc$estimate), p_null$labels$title))

  # Adjusted-model VPC: drawn from the adjusted summary (its distinct VPC/ICC value)
  # and labelled "Adjusted model".
  p_adj <- plot(a, type = "vpc", model = "adjusted")
  expect_s3_class(p_adj, "ggplot")
  expect_identical(p_adj$labels$subtitle, "Adjusted model")
  expect_true(grepl(sprintf("%.3f", a$summary_adjusted$vpc$estimate), p_adj$labels$title))

  # both: ONE change plot (a single ggplot, not a patchwork or a list) holding both
  # models, with the PCV in the subtitle.
  p_both <- plot(a, type = "vpc", model = "both")
  expect_s3_class(p_both, "ggplot")
  expect_false(inherits(p_both, "patchwork"))
  expect_setequal(as.character(unique(p_both$data$model)),
                  c("Null model", "Adjusted model"))
  expect_match(p_both$labels$subtitle, "PCV")

  # `model` applies to the VPC and stratum-prediction views only.
  expect_error(plot(a, type = "obs_vs_shrunken", model = "adjusted"), "vpc")
})

test_that("plot(type = 'vpc', model = ) on a crossed-dimensions analysis", {
  skip_on_cran()
  set.seed(4211)
  n <- 900
  d <- data.frame(
    a = sample(c("a1", "a2", "a3"), n, replace = TRUE),
    b = sample(c("b1", "b2", "b3"), n, replace = TRUE),
    x = rnorm(n),
    stringsAsFactors = FALSE
  )
  sk <- interaction(d$a, d$b, drop = TRUE)
  d$y <- 1 + 0.3 * d$x +
    stats::setNames(rnorm(3, sd = 0.8), c("a1", "a2", "a3"))[d$a] +
    stats::setNames(rnorm(3, sd = 0.6), c("b1", "b2", "b3"))[d$b] +
    rnorm(nlevels(sk), sd = 0.7)[sk] + rnorm(n, sd = 1)
  cc <- suppressWarnings(suppressMessages(
    maihda(y ~ x + (1 | a:b), data = d, decomposition = "crossed-dimensions")))
  expect_identical(cc$mode, "crossed-dimensions")
  expect_null(cc$model_adjusted)

  # A single crossed-dimensions model: model = "null" draws it (no misleading label).
  p <- plot(cc, type = "vpc")
  expect_s3_class(p, "ggplot")
  expect_null(p$labels$subtitle)

  # No null/adjusted pair to compare -> "adjusted"/"both" error with a clear message.
  expect_error(plot(cc, type = "vpc", model = "adjusted"), "crossed-dimensions")
  expect_error(plot(cc, type = "vpc", model = "both"), "crossed-dimensions")
})

test_that("maihda() fits the adjusted model and reports a PCV", {
  d <- make_workflow_data(4101)
  a <- suppressMessages(maihda(y ~ age + (1 | gender:race), data = d))

  expect_s3_class(a$model_adjusted, "maihda_model")
  expect_s3_class(a$summary_adjusted, "maihda_summary")
  expect_s3_class(a$pcv, "pcv_result")
  expect_true(is.finite(a$pcv$pcv))

  # Adjusted formula = null formula + the dimensions' additive main effects;
  # the null model carries NO dimension main effects.
  adj_terms <- attr(stats::terms(reformulas::nobars(a$adjusted_formula)), "term.labels")
  null_terms <- attr(stats::terms(reformulas::nobars(a$formula)), "term.labels")
  expect_true(all(c("gender", "race") %in% adj_terms))
  expect_false(any(c("gender", "race") %in% null_terms))

  # PCV matches a manual calculate_pcv() on the two fitted models
  manual <- calculate_pcv(a$model, a$model_adjusted)
  expect_equal(a$pcv$pcv, manual$pcv, tolerance = 1e-8)
})

test_that("maihda() print and summary surface the PCV and adjusted model", {
  d <- make_workflow_data(4102)
  a <- suppressMessages(maihda(y ~ age + (1 | gender:race), data = d))

  expect_output(print(a), "PCV \\(null -> adjusted\\)")
  expect_output(print(a), "Adjusted formula")

  s <- summary(a)
  expect_s3_class(attr(s, "pcv"), "pcv_result")
  expect_s3_class(attr(s, "adjusted"), "maihda_summary")
})

# 2026-08-09: summary(a) returns the NULL model, whose dimensions are the
# random-effect grouping rather than fixed effects -- easy to misread as "the
# dimension main effects are missing". which= selects, print() says which.
test_that("summary.maihda_analysis selects the null vs adjusted model", {
  skip_on_cran()
  d <- make_workflow_data(4102)
  a <- suppressMessages(maihda(y ~ age + gender + race + (1 | gender:race), data = d))

  s_null <- summary(a)
  s_adj  <- summary(a, which = "adjusted")
  expect_identical(summary(a, which = "null")$fixed_effects, s_null$fixed_effects)
  expect_identical(s_adj$fixed_effects, a$summary_adjusted$fixed_effects)

  # The null model's fixed effects are the intercept + covariates only; the
  # adjusted model's add the dimension main effects.
  expect_setequal(s_null$fixed_effects$term, c("(Intercept)", "age"))
  expect_true(any(grepl("^gender", s_adj$fixed_effects$term)))
  expect_gt(nrow(s_adj$fixed_effects), nrow(s_null$fixed_effects))

  # print() names the model, from either access route.
  expect_output(print(s_null), "Null model")
  expect_output(print(s_null), 'which = "adjusted"')
  expect_output(print(s_adj), "Adjusted model")
  expect_output(print(a$summary_adjusted), "Adjusted model")

  # A bare fit_maihda() summary carries no role and stays unlabelled.
  m <- suppressMessages(fit_maihda(y ~ age + (1 | gender:race), data = d))
  expect_false(any(grepl("Null model", capture.output(print(summary(m))))))

  expect_error(summary(a, which = "nope"))
})

test_that("summary(which = 'adjusted') errors when there is no adjusted model", {
  d <- make_workflow_data(4102)
  a <- suppressWarnings(suppressMessages(
    maihda(y ~ age + (1 | gender:race), data = d, decomposition = "crossed-dimensions")))
  expect_error(summary(a, which = "adjusted"), "No 'adjusted' summary")
})

test_that("maihda() enters an auto-binned numeric dimension as the tertile factor", {
  set.seed(4103)
  n <- 600
  d <- data.frame(gender = sample(c("F", "M"), n, TRUE), ses = rnorm(n))
  skb <- cut(d$ses, stats::quantile(d$ses, c(0, 1/3, 2/3, 1)), include.lowest = TRUE)
  ig <- interaction(d$gender, skb, drop = TRUE)
  d$math <- 1 + rnorm(nlevels(ig), sd = 0.8)[ig] + rnorm(n, sd = 0.5)

  a <- suppressWarnings(suppressMessages(maihda(math ~ 1 + (1 | gender:ses), data = d)))
  adj_terms <- attr(stats::terms(reformulas::nobars(a$adjusted_formula)), "term.labels")

  # make_strata() leaves the original `ses` numeric, so the additive main effect must
  # be the reconstructed tertile FACTOR (matching the strata), not the linear column.
  expect_true(".maihda_dim_ses" %in% adj_terms)
  expect_false("ses" %in% adj_terms)
  binned <- a$model_adjusted$original_data[[".maihda_dim_ses"]]
  expect_s3_class(binned, "factor")
  expect_equal(nlevels(binned), 3L)
  expect_true(is.finite(a$pcv$pcv))
})

test_that("maihda() warns when a numeric coded stratum dimension enters as a linear term", {
  set.seed(4105)
  n <- 400
  d <- data.frame(
    gender = sample(c("F", "M"), n, TRUE),
    edu = sample(1:3, n, TRUE)          # numeric category code: 3 unique values (<= 10)
  )
  sk <- interaction(d$gender, d$edu, drop = TRUE)
  d$y <- 1 + rnorm(nlevels(sk), sd = 0.7)[sk] + rnorm(n, sd = 0.4)

  w <- capture_warnings(a <- suppressMessages(maihda(y ~ 1 + (1 | gender:edu), data = d)))
  expect_match(w, "linear fixed effect", all = FALSE)

  # Warn-only: the dimension still enters as its raw (linear) numeric column, NOT a
  # reconstructed factor -- the model is unchanged, only no longer silent.
  adj_terms <- attr(stats::terms(reformulas::nobars(a$adjusted_formula)), "term.labels")
  expect_true("edu" %in% adj_terms)
  expect_false(".maihda_dim_edu" %in% adj_terms)
  expect_true(is.numeric(a$model_adjusted$original_data$edu))
})

test_that("maihda() does not warn once a coded dimension is wrapped in factor()", {
  set.seed(4105)
  n <- 400
  d <- data.frame(
    gender = sample(c("F", "M"), n, TRUE),
    edu = sample(1:3, n, TRUE)
  )
  sk <- interaction(d$gender, d$edu, drop = TRUE)
  d$y <- 1 + rnorm(nlevels(sk), sd = 0.7)[sk] + rnorm(n, sd = 0.4)
  d$edu <- factor(d$edu)                # the documented fix

  w <- capture_warnings(a <- suppressMessages(maihda(y ~ 1 + (1 | gender:edu), data = d)))
  expect_false(any(grepl("linear fixed effect", w)))
  # The factor enters the adjusted model categorically (one term, factor levels).
  adj_terms <- attr(stats::terms(reformulas::nobars(a$adjusted_formula)), "term.labels")
  expect_true("edu" %in% adj_terms)
  expect_true(is.factor(a$model_adjusted$original_data$edu))
})

test_that("maihda() warns for a many-valued numeric dimension with autobin = FALSE", {
  set.seed(4106)
  n <- 500
  d <- data.frame(
    gender = sample(c("F", "M"), n, TRUE),
    score = sample(11:22, n, TRUE)      # 12 unique values (> 10), not binned when autobin = FALSE
  )
  sk <- interaction(d$gender, d$score, drop = TRUE)
  d$y <- 1 + rnorm(nlevels(sk), sd = 0.6)[sk] + rnorm(n, sd = 0.4)

  w <- capture_warnings(
    a <- suppressMessages(maihda(y ~ 1 + (1 | gender:score), data = d, autobin = FALSE))
  )
  expect_match(w, "linear fixed effect", all = FALSE)
  adj_terms <- attr(stats::terms(reformulas::nobars(a$adjusted_formula)), "term.labels")
  expect_true("score" %in% adj_terms)
})

test_that("maihda() errors with a single stratum dimension (no intersection)", {
  d <- make_workflow_data(4104)
  expect_error(
    maihda(y ~ age + (1 | gender), data = d),
    "at least two stratum dimensions"
  )
})

test_that("maihda() errors when the stratum dimensions are unidentifiable", {
  set.seed(4106)
  n <- 200
  d <- data.frame(stratum = factor(rep(seq_len(8), each = 25)), x = rnorm(n))
  d$y <- 1 + 0.4 * d$x + rnorm(8, sd = 0.6)[d$stratum] + rnorm(n, sd = 0.3)
  # A hand-built 'stratum' column records no dimensions, so the adjusted model cannot
  # be built; maihda() errors rather than returning a null-only result.
  expect_error(
    maihda(y ~ x + (1 | stratum), data = d),
    "could not be identified"
  )
})

test_that("plot.maihda_analysis routes decomposition types to the adjusted model", {
  skip_on_cran()
  d <- make_workflow_data(4105)
  a <- suppressMessages(maihda(y ~ age + (1 | gender:race), data = d))

  p_analysis <- plot(a, type = "effect_decomp")
  p_adjusted <- plot(a$model_adjusted, type = "effect_decomp",
                     summary_obj = a$summary_adjusted)
  expect_s3_class(p_analysis, "ggplot")
  # Same plot as drawing effect_decomp on the adjusted model directly
  expect_equal(p_analysis$labels$title, p_adjusted$labels$title)
  expect_equal(nrow(p_analysis$data), nrow(p_adjusted$data))
})

# Capture messages from an expression without letting them print.
maihda_capture_messages <- function(expr) {
  msgs <- character(0)
  val <- withCallingHandlers(
    expr,
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  list(value = val, messages = msgs)
}

test_that("maihda() accepts the dimensions' main effects in the formula (no PCV-of-0 bug)", {
  skip_on_cran()
  d <- make_workflow_data(4201)
  # Fully-specified adjusted form: the dimensions are written as additive fixed
  # effects. This must NOT collapse the null and adjusted into the same model (the old
  # behaviour gave PCV = 0 and a mislabelled VPC); maihda() derives the null by
  # dropping the dimension main effects.
  res <- maihda_capture_messages(
    maihda(y ~ age + gender + race + (1 | gender:race), data = d))
  b <- res$value
  expect_false(any(grepl("added the additive main effect", res$messages)))  # nothing auto-added

  null_terms <- attr(stats::terms(reformulas::nobars(b$formula)), "term.labels")
  adj_terms  <- attr(stats::terms(reformulas::nobars(b$adjusted_formula)), "term.labels")
  expect_false(any(c("gender", "race") %in% null_terms))   # null excludes the dimensions
  expect_true(all(c("gender", "race") %in% adj_terms))      # adjusted includes them
  expect_true(is.finite(b$pcv$pcv) && b$pcv$pcv != 0)

  # Equivalent to omitting the main effects (the legacy form): identical null VPC + PCV.
  a <- suppressMessages(maihda(y ~ age + (1 | gender:race), data = d))
  expect_equal(b$pcv$pcv, a$pcv$pcv, tolerance = 1e-8)
  expect_equal(b$summary$vpc$estimate, a$summary$vpc$estimate, tolerance = 1e-8)
})

test_that("maihda() rejects a fixed interaction among the stratum dimensions", {
  skip_on_cran()
  d <- make_workflow_data(4205)
  # `gender * race` is R shorthand for gender + race + gender:race. The fixed
  # gender:race interaction duplicates the (1 | gender:race) stratum random
  # intercept: the old behaviour stripped only the main effects, leaving gender:race
  # in BOTH the derived null and adjusted formulas (NULL/invalid PCV). maihda() must
  # reject it up front rather than return a corrupt decomposition.
  expect_error(
    suppressMessages(suppressWarnings(
      maihda(y ~ age + gender * race + (1 | gender:race), data = d))),
    "interaction term"
  )
  # The explicit colon form (gender:race written out) is the same expansion.
  expect_error(
    suppressMessages(suppressWarnings(
      maihda(y ~ age + gender + race + gender:race + (1 | gender:race), data = d))),
    "interaction term"
  )
  # Variable order in the interaction must not matter (race:gender == gender:race).
  expect_error(
    suppressMessages(suppressWarnings(
      maihda(y ~ age + race * gender + (1 | gender:race), data = d))),
    "interaction term"
  )
  # The additive form is unaffected (no false positive).
  a <- suppressMessages(maihda(y ~ age + gender + race + (1 | gender:race), data = d))
  expect_true(is.finite(a$pcv$pcv))
})

test_that("maihda_dimension_interaction_terms() separates the two interaction scopes", {
  sv <- c("gender", "race")
  # A dimension-by-dimension interaction is flagged, in either variable order.
  expect_length(
    maihda_dimension_interaction_terms(y ~ age + gender:race + (1 | gender:race), sv),
    1)
  expect_length(
    maihda_dimension_interaction_terms(y ~ age + race:gender + (1 | gender:race), sv),
    1)
  # A covariate-by-dimension interaction (age:gender) is not a stratum-cell term, so
  # the default "all" scope leaves it -- but it survives the main-effect stripping into
  # the derived NULL model just the same, so scope = "any" must see it.
  expect_length(
    maihda_dimension_interaction_terms(y ~ age * gender + race + (1 | gender:race), sv),
    0)
  expect_equal(
    maihda_dimension_interaction_terms(y ~ age * gender + race + (1 | gender:race), sv,
                                       scope = "any"),
    "age:gender")
  # The purely additive adjusted formula is clean under BOTH scopes.
  expect_length(
    maihda_dimension_interaction_terms(y ~ age + gender + race + (1 | gender:race), sv),
    0)
  expect_length(
    maihda_dimension_interaction_terms(y ~ age + gender + race + (1 | gender:race), sv,
                                       scope = "any"),
    0)
  # A covariate-by-covariate interaction involves no dimension: clean under both.
  expect_length(
    maihda_dimension_interaction_terms(y ~ age * income + gender + race, sv,
                                       scope = "any"),
    0)
  # Non-syntactic dimension names are matched in their backtick-quoted form.
  expect_length(
    maihda_dimension_interaction_terms(
      y ~ age + `gender var` * race + (1 | `gender var`:race),
      c("gender var", "race")),
    1)
})

test_that("compare_maihda_groups() rejects a fixed dimension interaction", {
  d <- make_workflow_data(4207)
  expect_error(
    suppressWarnings(compare_maihda_groups(
      y ~ age + gender * race + (1 | gender:race), data = d,
      group = "country", min_group_n = 10)),
    "interaction term"
  )
})

test_that("maihda_interactions() warns on a model carrying a fixed dimension interaction", {
  d <- make_workflow_data(4208)
  m <- suppressMessages(suppressWarnings(
    fit_maihda(y ~ age + gender * race + (1 | gender:race), data = d)))
  expect_warning(
    maihda_interactions(m),
    "absorbs the intersectional effect"
  )
})

test_that("maihda() adds the dimensions' main effects with a message when omitted", {
  d <- make_workflow_data(4202)
  expect_message(
    maihda(y ~ age + (1 | gender:race), data = d),
    "added the additive main effect"
  )
})

test_that("maihda() handles a partially-specified formula (some dimensions present)", {
  d <- make_workflow_data(4203)
  res <- maihda_capture_messages(
    maihda(y ~ age + gender + (1 | gender:race), data = d))
  cc <- res$value
  # The message names only the MISSING dimension (race), not the supplied one (gender).
  expect_true(any(grepl("race", res$messages)))
  expect_false(any(grepl("gender", res$messages)))

  null_terms <- attr(stats::terms(reformulas::nobars(cc$formula)), "term.labels")
  adj_terms  <- attr(stats::terms(reformulas::nobars(cc$adjusted_formula)), "term.labels")
  expect_false(any(c("gender", "race") %in% null_terms))   # null excludes ALL dimensions
  expect_true(all(c("gender", "race") %in% adj_terms))      # adjusted includes ALL of them
})

test_that("maihda() group decomposition is the same with or without dims in the formula", {
  skip_on_cran()
  d <- make_workflow_data(4204)
  g_dims   <- suppressMessages(maihda(y ~ age + gender + race + (1 | gender:race), data = d,
                                      group = "country", min_group_n = 10))
  g_nodims <- suppressMessages(maihda(y ~ age + (1 | gender:race), data = d,
                                      group = "country", min_group_n = 10))
  expect_equal(g_dims$groups$vpc, g_nodims$groups$vpc, tolerance = 1e-8)
  expect_equal(g_dims$groups$pcv, g_nodims$groups$pcv, tolerance = 1e-8)
})
