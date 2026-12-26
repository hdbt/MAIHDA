# 2026-12-26 (GitHub issue #87): fit_maihda() takes a family object whose VPC the package cannot
# compute, such as Gamma("log"), binomial("cauchit") or poisson("sqrt"), and only summary()
# said so. maihda() fitted its models before it stopped (four glmer() calls for Gamma("log") on
# maihda_health_data), and compare_maihda_groups() returned a table in which every group was a
# failed fit, with a warning.
#
# The user's decision: maihda() and compare_maihda_groups(), whose results are VPCs, stop
# before any fit and name the families and links with a VPC. fit_maihda() goes on fitting such
# a model, and says before the fit that summary() will stop on it. stepwise_pcv() and
# pcv_importance() compare stratum variances only: they go on working, without that message.
#
# maihda_vpc_links() holds the families and links with a VPC, for the refusal, for the message
# and for the level-1 variance functions, so none of them can know a pair the others do not.
#
# The data hold no random numbers and lme4 and brm(empty = TRUE) draw none, so this file leaves
# the stream the later test files read as it found it (see setup-seed.R).

# 6 strata of g (3 levels) x r (2 levels) with 20 rows each: the same 20 quantiles of the
# outcome's distribution in every stratum, around a stratum's own level.
uf26_data <- function() {
  p <- stats::ppoints(20)
  d <- expand.grid(i = seq_along(p), g = c("a", "b", "c"), r = c("u", "v"))
  stratum <- c(-0.9, 0.2, 0.7, -0.3, 1, -0.7)[as.integer(interaction(d$g, d$r))]
  d$x <- (7 * d$i) %% 20 / 20
  d$pos <- stats::qgamma(p[d$i], shape = 5, rate = 5 / exp(1 + stratum))
  d$cnt <- stats::qpois(p[d$i], exp(1 + stratum))
  d$bin <- as.integer(p[d$i] < stats::plogis(stratum))
  d$grp <- c("g1", "g2")[d$i %% 2 + 1]
  d$id <- (d$i - 1) %/% 4 + 5 * (as.integer(interaction(d$g, d$r)) - 1)
  d$time <- (d$i - 1) %% 4
  d$w <- 1
  d
}

# What a call signalled: its error message ("" without one), its messages and warnings, how
# many of the messages say that summary() will stop on the model, and its value.
uf26_observe <- function(expr) {
  seen <- list(error = "", messages = character(0), warnings = character(0), notes = 0L)
  value <- tryCatch(
    withCallingHandlers(
      expr,
      message = function(m) {
        seen$messages <<- c(seen$messages, conditionMessage(m))
        seen$notes <<- seen$notes + inherits(m, "maihda_no_vpc_note")
        invokeRestart("muffleMessage")
      },
      warning = function(w) {
        seen$warnings <<- c(seen$warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }),
    error = function(e) {
      seen$error <<- conditionMessage(e)
      NULL
    })
  c(seen, value = list(value))
}

# The families and links a refusal names on lme4 and on brms.
uf26_named_lme4 <- paste("gaussian(identity), binomial(logit, probit, cloglog), poisson(log),",
                         "negbinomial(log) and cumulative(logit, probit).")
uf26_named_brms <- paste("gaussian(identity), binomial(logit, probit, cloglog),",
                         "bernoulli(logit, probit, cloglog), poisson(log), negbinomial(log),",
                         "cumulative(logit, probit), sratio(logit, probit, cloglog),",
                         "cratio(logit, probit, cloglog) and acat(logit, probit, cloglog).")

test_that("the level-1 variance is defined for exactly the families and links with a VPC", {
  # The engines' parts of the variance, at a level-1 SD of 2, a mean count of 2 and theta 1.5.
  draws <- data.frame(sigma = c(2, 2), shape = c(1.5, 1.5))
  local_mocked_bindings(
    maihda_family = function(model) model,
    maihda_gaussian_residual_variance_lme4 = function(model, vc) 4,
    maihda_count_marginal_mu_lme4 = function(model) c(2, 2, 2),
    maihda_negbin_theta_lme4 = function(model) 1.5,
    maihda_fit_prior_weights = function(model) NULL,
    maihda_posterior_draws_brms = function(model) draws,
    maihda_count_marginal_mu_brms = function(model, draws = NULL) c(2, 2, 2),
    maihda_count_residual_variance_draws_brms_perdraw = function(...) NULL)

  pairs <- expand.grid(
    link = c("identity", "log", "inverse", "sqrt", "logit", "probit", "cloglog", "cauchit"),
    family = c("gaussian", "binomial", "bernoulli", "quasibinomial", "cumulative", "sratio",
               "cratio", "acat", "poisson", "negbinomial", "quasipoisson", "Gamma", "gamma",
               "inverse.gaussian", "student", "lognormal", "geometric"),
    stringsAsFactors = FALSE)
  pair <- paste0(pairs$family, "(", pairs$link, ")")

  # The pairs with a VPC and their level-1 variances, written out here.
  want <- stats::setNames(rep(NA_real_, length(pair)), pair)
  want["gaussian(identity)"] <- 4
  want["poisson(log)"] <- log(1 + 1 / 2)
  want["negbinomial(log)"] <- log(1 + 1 / 2 + 1 / 1.5)
  for (family in c("binomial", "bernoulli", "quasibinomial", "cumulative", "sratio",
                   "cratio", "acat")) {
    want[paste0(family, c("(logit)", "(probit)", "(cloglog)"))] <- c(pi^2 / 3, 1, pi^2 / 6)
  }
  want["cumulative(cloglog)"] <- NA  # refused by every fit of a cumulative model

  # The variance of each pair by `level1`, NA where it stops with the reason for that pair.
  got <- function(level1) {
    vapply(seq_along(pair), function(k) {
      fam <- list(family = pairs$family[k], link = pairs$link[k])
      reason <- if (fam$family == "gaussian") {
        paste0("non-identity link (here '", fam$link, "')")
      } else {
        paste0("family '", fam$family, "' with link '", fam$link, "'")
      }
      tryCatch(as.numeric(level1(fam)), error = function(e) {
        if (grepl(reason, conditionMessage(e), fixed = TRUE)) NA_real_ else -1
      })
    }, numeric(1))
  }
  expect_equal(got(function(fam) maihda_residual_variance_lme4(fam, vc = NULL)),
               unname(want))
  expect_equal(got(function(fam) unique(maihda_residual_variance_draws_brms(fam, draws))),
               unname(want))
  # Its Gaussian SD comes from brms itself, so that pair is left out.
  other <- pair != "gaussian(identity)"
  expect_equal(got(function(fam) {
    if (identical(fam, list(family = "gaussian", link = "identity"))) 4 else
      maihda_residual_variance_brms(fam)
  })[other], unname(want)[other])

  has <- vapply(seq_along(pair), function(k) {
    maihda_family_has_vpc(list(family = pairs$family[k], link = pairs$link[k]))
  }, logical(1))
  expect_identical(pair[has], pair[!is.na(want)])
})

test_that("maihda() refuses a family without a VPC before any fit", {
  d <- uf26_data()
  fits <- 0L
  local_mocked_bindings(fit_maihda = function(...) {
    fits <<- fits + 1L
    stop("a fit was attempted")
  })

  cases <- list(
    list(pos ~ x + (1 | g:r), stats::Gamma(link = "log"), "family 'Gamma' with link 'log'"),
    list(pos ~ x + (1 | g:r), stats::Gamma, "family 'Gamma' with link 'inverse'"),
    list(bin ~ x + (1 | g:r), stats::binomial(link = "cauchit"),
         "family 'binomial' with link 'cauchit'"),
    list(cnt ~ x + (1 | g:r), stats::poisson(link = "sqrt"),
         "family 'poisson' with link 'sqrt'"))
  for (case in cases) {
    for (engine in c("lme4", "brms")) {
      seen <- uf26_observe(maihda(case[[1]], d, engine = engine, family = case[[2]]))
      expect_match(seen$error, paste0("^maihda\\(\\): VPC residual variance is not implemented ",
                                      "for ", if (engine == "brms") "brms ", case[[3]]))
      expect_match(seen$error, if (engine == "brms") uf26_named_brms else uf26_named_lme4,
                   fixed = TRUE)
      expect_match(seen$error, paste0("No model was fitted. fit_maihda() fits a model without ",
                                      "a VPC, if ", engine, " can."), fixed = TRUE)
      expect_identical(seen$warnings, character(0))
    }
  }
  # A Gaussian model lacks a VPC for another reason, which the message gives.
  seen <- uf26_observe(maihda(pos ~ x + (1 | g:r), d, family = stats::gaussian(link = "log")))
  expect_match(seen$error, "^maihda\\(\\): .*non-identity link \\(here 'log'\\).*identity link")

  # Every form of the analysis.
  forms <- list(list(decomposition = "crossed-dimensions"), list(group = "grp"),
                list(context = "grp"))
  for (form in forms) {
    seen <- uf26_observe(do.call(maihda, c(list(pos ~ x + (1 | g:r), d,
                                                family = stats::Gamma(link = "log")), form)))
    expect_match(seen$error, "^maihda\\(\\): VPC residual variance is not implemented")
  }
  seen <- uf26_observe(maihda(pos ~ time + (1 | g:r), d, id = "id", time = "time",
                              family = stats::Gamma(link = "log")))
  expect_match(seen$error, "^maihda\\(\\): VPC residual variance is not implemented")
  expect_identical(fits, 0L)
})

test_that("compare_maihda_groups() refuses a family without a VPC once, before any fit", {
  d <- uf26_data()
  fits <- 0L
  local_mocked_bindings(fit_maihda = function(...) {
    fits <<- fits + 1L
    stop("a fit was attempted")
  })
  for (engine in c("lme4", "brms")) {
    seen <- uf26_observe(compare_maihda_groups(pos ~ x + (1 | g:r), d, group = "grp",
                                               engine = engine,
                                               family = stats::Gamma(link = "log")))
    expect_match(seen$error, paste0("^compare_maihda_groups\\(\\): VPC residual variance is ",
                                    "not implemented for ", if (engine == "brms") "brms ",
                                    "family 'Gamma' with link 'log'"))
    expect_identical(seen$warnings, character(0))
  }
  seen <- uf26_observe(compare_maihda_groups(bin ~ x + (1 | g:r), d, group = "grp",
                                             family = stats::binomial(link = "cauchit")))
  expect_match(seen$error, uf26_named_lme4, fixed = TRUE)
  expect_identical(seen$warnings, character(0))

  # The links fit_maihda() refuses itself are refused in its words.
  cumulative <- list(family = "cumulative", link = "cloglog")
  expect_error(compare_maihda_groups(cnt ~ x + (1 | g:r), d, group = "grp", engine = "brms",
                                     family = cumulative),
               "supports the logit and probit links")
  expect_error(maihda(cnt ~ x + (1 | g:r), d, engine = "brms", family = cumulative),
               "supports the logit and probit links")
  negbin <- structure(list(family = "Negative Binomial(2)", link = "sqrt"), class = "family")
  expect_error(compare_maihda_groups(cnt ~ x + (1 | g:r), d, group = "grp", family = negbin),
               "only supported with the log link")
  expect_error(maihda(cnt ~ x + (1 | g:r), d, family = negbin),
               "only supported with the log link")
  expect_identical(fits, 0L)
})

test_that("a family with a VPC is still fitted, without a message about it", {
  d <- uf26_data()
  fits <- 0L
  local_mocked_bindings(fit_maihda = function(...) {
    fits <<- fits + 1L
    stop("a fit was attempted")
  })
  supported <- list(list(pos ~ x + (1 | g:r), "gaussian"),
                    list(pos ~ x + (1 | g:r), stats::gaussian),
                    list(bin ~ x + (1 | g:r), "binomial"),
                    list(bin ~ x + (1 | g:r), stats::binomial(link = "probit")),
                    list(bin ~ x + (1 | g:r), stats::binomial(link = "cloglog")),
                    list(cnt ~ x + (1 | g:r), "poisson"),
                    list(cnt ~ x + (1 | g:r), stats::poisson(link = "log")),
                    list(cnt ~ x + (1 | g:r), "negbinomial"))
  # This object calls its family "Negative Binomial(2)", not "negbinomial".
  if (requireNamespace("MASS", quietly = TRUE)) {
    supported <- c(supported, list(list(cnt ~ x + (1 | g:r), MASS::negative.binomial(2))))
  }
  for (case in supported) {
    expect_error(maihda(case[[1]], d, family = case[[2]]), "a fit was attempted")
    seen <- uf26_observe(maihda_note_no_vpc(maihda_resolve_family_spec(case[[2]]), "lme4"))
    expect_identical(seen$error, "")
    expect_identical(seen$messages, character(0))
  }
  expect_identical(fits, length(supported))
  # Without a family, as before.
  expect_error(maihda(pos ~ x + (1 | g:r), d), "a fit was attempted")
})

test_that("fit_maihda() says before the fit that summary() will stop on it, and fits it", {
  d <- uf26_data()
  gamma_log <- stats::Gamma(link = "log")

  # glmer() stops on a Gamma outcome of 0, by when the message has come.
  seen <- uf26_observe(fit_maihda(pos ~ x + (1 | g:r), transform(d, pos = pos * (i > 1)),
                                  family = gamma_log))
  expect_true(nzchar(seen$error))
  expect_false(grepl("VPC", seen$error, fixed = TRUE))
  expect_identical(seen$notes, 1L)

  root <- stats::poisson(link = "sqrt")
  seen <- uf26_observe(fit_maihda(cnt ~ x + (1 | g:r), d, family = root))
  expect_identical(seen$error, "")
  expect_identical(seen$notes, 1L)
  note <- grep("^fit_maihda\\(\\): summary\\(\\) will stop on this model\\.", seen$messages,
               value = TRUE)
  expect_length(note, 1L)
  expect_match(note, "family 'poisson' with link 'sqrt'", fixed = TRUE)
  expect_match(note, uf26_named_lme4, fixed = TRUE)

  # The fit is glmer()'s own, summary() stops on it and predictions work.
  d$s <- interaction(d$g, d$r)
  reference <- lme4::glmer(cnt ~ x + (1 | s), d, family = root)
  expect_equal(unname(lme4::fixef(seen$value$model)), unname(lme4::fixef(reference)),
               tolerance = 1e-3)
  expect_error(summary(seen$value), "not implemented for family 'poisson' with link 'sqrt'",
               fixed = TRUE)
  expect_true(all(is.finite(predict_maihda(seen$value, type = "individual"))))

  # A design summary fits nothing and needs no VPC.
  seen <- uf26_observe(maihda_describe(pos ~ x + (1 | g:r), d, family = gamma_log))
  expect_identical(seen$error, "")
  expect_identical(seen$notes, 0L)
})

test_that("the PCV functions take a family without a VPC and leave the message out", {
  s <- make_strata(uf26_data(), c("g", "r"))$data
  root <- stats::poisson(link = "sqrt")
  steps <- uf26_observe(stepwise_pcv(s, "cnt", c("g", "r"), family = root))
  expect_identical(steps$error, "")
  expect_identical(steps$notes, 0L)
  expect_identical(nrow(steps$value), 3L)
  expect_true(all(is.finite(steps$value$Variance)))

  shares <- uf26_observe(pcv_importance(s, "cnt", c("g", "r"), family = root))
  expect_identical(shares$error, "")
  expect_identical(shares$notes, 0L)

  # Only that message is left out.
  kept <- uf26_observe(maihda_without_vpc_note({
    message("another message")
    maihda_note_no_vpc(root, "lme4")
    "the fit"
  }))
  expect_identical(kept$messages, "another message\n")
  expect_identical(kept$value, "the fit")
})

test_that("the WeMix and ordinal engines refuse such a family in their own words", {
  d <- uf26_data()
  gamma_log <- stats::Gamma(link = "log")
  expect_error(suppressMessages(compare_maihda_groups(pos ~ x + (1 | g:r), d, group = "grp",
                                                      sampling_weights = "w",
                                                      family = gamma_log)),
               "engine = \"wemix\" supports", fixed = TRUE)
  expect_error(compare_maihda_groups(cnt ~ x + (1 | g:r), d, group = "grp",
                                     engine = "ordinal", family = gamma_log),
               "engine = \"ordinal\" fits cumulative (ordinal) models", fixed = TRUE)
  expect_error(maihda(cnt ~ x + (1 | g:r), d, engine = "ordinal", family = gamma_log),
               "engine = \"ordinal\" fits cumulative (ordinal) models", fixed = TRUE)
  skip_if_not_installed("WeMix")
  expect_error(suppressMessages(maihda(pos ~ x + (1 | g:r), d, sampling_weights = "w",
                                       family = gamma_log)),
               "engine = \"wemix\" supports", fixed = TRUE)
})

test_that("fit_maihda() says the same of a brms family without a VPC", {
  skip_if_not_installed("brms")
  d <- uf26_data()
  seen <- uf26_observe(fit_maihda(pos ~ x + (1 | g:r), d, engine = "brms",
                                  family = brms::student(), empty = TRUE))
  expect_identical(seen$error, "")
  expect_identical(seen$notes, 1L)
  note <- grep("^fit_maihda\\(\\): summary\\(\\) will stop on this model\\.", seen$messages,
               value = TRUE)
  expect_match(note, "brms family 'student' with link 'identity'", fixed = TRUE)
  expect_match(note, uf26_named_brms, fixed = TRUE)
  # brms fits a Bernoulli outcome of a binomial family under brms::bernoulli().
  expect_identical(uf26_observe(fit_maihda(bin ~ x + (1 | g:r), d, engine = "brms",
                                           family = stats::binomial(link = "probit"),
                                           empty = TRUE))$notes, 0L)
})
