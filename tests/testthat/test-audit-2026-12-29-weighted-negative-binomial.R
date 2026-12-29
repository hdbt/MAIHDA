# 2026-12-29: lme4 multiplies only the first term of the negative binomial log density by the
# prior weights (negativeBinomialDist::aic() in its src/glmFamily.cpp), so glmer.nb(), and glmer()
# with MASS::negative.binomial(theta), maximise something that is no likelihood when a weight is
# not 1. fit_maihda(weights = ) returned such a model, with at most lme4's message on a singular
# fit: for the counts below, weighted by k, a between-stratum variance of 0 where maximum
# likelihood gives 0.14, and a theta of 0.32 where it gives 5.9. maihda() reported a VPC of 0, and
# compare_maihda_groups() one of 0 for every group.
#
# The user's decision: refuse such weights before a model is fitted, and name what works instead,
# the rows repeated or engine = "brms". Weights that are all 1 are still accepted.
#
# That lme4 does this is not asserted here: the refusal may go once lme4 has it right.
#
# Random numbers are drawn only inside with_seed(), which puts the suite's stream back.

with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv(), inherits = FALSE) else NULL
  on.exit({
    if (had) {
      assign(".Random.seed", old, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  })
  set.seed(seed)
  force(expr)
}

quiet <- function(e) suppressWarnings(suppressMessages(e))

# Counts of 14 strata, 2 x 7, of 8 rows each, with a weight k of 2 to 9 per row. The other
# columns are for a comparison of groups, a context and a growth model.
counts <- function() {
  with_seed(3, {
    cell <- rep(1:14, each = 8)
    d <- data.frame(a = factor((cell - 1) %% 2), b = factor((cell - 1) %/% 2),
                    x = round(stats::rnorm(112), 2), k = sample(2:9, 112, TRUE))
    d$y <- stats::rnbinom(112, size = 4, mu = exp(0.8 + 0.2 * d$x + stats::rnorm(14, 0, 0.4)[cell]))
    d$region <- rep(c("north", "south"), 56)
    d$id <- rep(1:28, each = 4)
    d$wave <- rep(0:3, 28)
    d$two <- 2
    d$half <- 0.5
    d$text <- "2"
    d
  })
}

model <- y ~ x + (1 | a:b)

# A control that would report a fit: its optimiser stops at once.
no_fit <- lme4::glmerControl(
  optimizer = function(fn, par, lower, upper, control) stop("a model was fitted"))

refusal <- "cannot fit a negative-binomial model with 'weights' other than 1"

expect_refused <- function(call) {
  expect_error(call, refusal, fixed = TRUE)
}

test_that("weights other than 1 stop a negative binomial lme4 model before it is fitted", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  d <- counts()
  outside <- d$k
  for (family in list("negbinomial", MASS::negative.binomial(4))) {
    fit <- function(...) fit_maihda(model, d, family = family, control = no_fit, ...)
    expect_refused(fit(weights = k))
    expect_refused(fit(weights = outside))
    expect_refused(fit(weig = k))
    # One number for every row is no weighting to lmer(), but it is one here.
    expect_refused(fit(weights = two))
    expect_refused(fit(weights = half))
    # lme4 reads text as numbers.
    expect_refused(fit(weights = text))
    # It takes the codes of a factor. Which check stops them does not matter here.
    coded <- tryCatch(fit(weights = ordered(k - 2)), error = conditionMessage)
    expect_false(grepl("a model was fitted", coded, fixed = TRUE))
    # One weight is enough.
    expect_refused(fit(weights = replace(rep(1, 112), 50, 3)))
    expect_refused(fit(weights = k, nAGQ = 0))
    expect_refused(fit(weights = k, context = "region"))
    expect_refused(fit(weights = k, id = "id", time = "wave"))
    # An engine with a name, as one taken from a vector of settings.
    expect_refused(fit(weights = k, engine = c(engine = "lme4")))
  }
  # Before 2.1-0 lme4 has the estimates of this one right, but not its AIC.
  expect_refused(fit_maihda(model, d, family = MASS::negative.binomial(4), weights = k, nAGQ = 7,
                            control = no_fit))
})

test_that("maihda() and compare_maihda_groups() refuse them once, before any model", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  d <- counts()
  for (family in list("negbinomial", MASS::negative.binomial(4))) {
    analysis <- function(...) {
      maihda(model, d, family = family, weights = k, control = no_fit, ...)
    }
    expect_refused(analysis())
    expect_refused(analysis(group = "region"))
    expect_refused(analysis(decomposition = "crossed-dimensions"))
    expect_refused(analysis(engine = c(engine = "lme4")))
    # Not a failed fit for every group.
    for (engine in list("lme4", c(engine = "lme4"))) {
      expect_refused(compare_maihda_groups(model, d, group = "region", family = family,
                                           weights = k, control = no_fit, engine = engine))
    }
  }
  # A family function is resolved first, as in fit_maihda().
  expect_refused(compare_maihda_groups(model, d, group = "region", weights = k, control = no_fit,
                                       family = function() MASS::negative.binomial(4)))
})

test_that("weights that are 1 on every row of the model leave it as it is without weights", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  d <- counts()
  given <- MASS::negative.binomial(4)
  estimates <- function(data, ...) {
    fit <- quiet(fit_maihda(model, data, family = given, nAGQ = 0, ...))
    list(lme4::fixef(fit$model), lme4::getME(fit$model, "theta"), nrow(fit$data))
  }
  plain <- estimates(d)
  for (ones in list(rep(1, 112), rep(1L, 112), rep("1", 112))) {
    expect_identical(estimates(d, weights = ones), plain)
  }
  # Equal weights divided by their mean need not come out as exactly 1.
  expect_equal(estimates(d, weights = rep(1 + 2^-50, 112)), plain, tolerance = 1e-6)

  # Other weights on rows that the model leaves out.
  out <- seq_len(112) %% 9 == 0
  kept <- estimates(d[!out, ])
  d$w <- ifelse(out, d$k, 1)
  expect_identical(estimates(d, weights = w, subset = !out), kept)
  expect_identical(estimates(d, weights = ifelse(out, NA, 1)), kept)
  expect_identical(estimates(d, weights = ifelse(out, 0, 1)), kept)
  # TRUE and FALSE are 1 and 0 to lme4, which does not leave out the rows of weight 0: either
  # those rows are gone, or the call is refused.
  filtered <- tryCatch(estimates(d, weights = !out), error = conditionMessage)
  if (is.character(filtered)) {
    expect_match(filtered, refusal, fixed = TRUE)
  } else {
    expect_identical(filtered, kept)
  }
})

test_that("a weight counts on every row that the call selects", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  d <- counts()
  out <- seq_len(112) %% 9 == 0
  d$w <- ifelse(out, d$k, 1)
  lacking <- function(column) {
    d[[column]][out] <- NA
    d
  }
  for (family in list("negbinomial", MASS::negative.binomial(4))) {
    fit <- function(formula, data, ...) {
      quiet(fit_maihda(formula, data, family = family, weights = w, control = no_fit, ...))
    }
    compared <- function(data, ...) {
      quiet(compare_maihda_groups(model, data, group = "region", family = family, weights = w,
                                  control = no_fit, ...))$status
    }
    # In the first two calls lme4 fits the rows with the missing value, which the package's own
    # mask of the analytic rows leaves out. So the rule does not ask what is missing.
    strata <- transform(lacking("x"), stratum = interaction(a, b))
    expect_refused(fit(y ~ is.na(x) + (1 | stratum) + diag(1 + wave | region), strata))
    expect_refused(fit(model, lacking("b"), na.action = stats::na.pass))
    expect_refused(fit(model, lacking("x")))
    expect_refused(compared(lacking("x")))
    # Rows outside `subset`, in any of its forms, and rows without a group are not fitted.
    for (keep in list(!out, which(!out), -which(out), rownames(d)[!out])) {
      expect_error(fit(model, d, subset = keep), "a model was fitted")
      expect_match(compared(d, subset = keep), "a model was fitted")
    }
    expect_match(compared(lacking("region")), "a model was fitted")
  }
})

test_that("the ways the refusal names fit the weighted model", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  d <- counts()
  refused <- tryCatch(fit_maihda(model, d, family = "negbinomial", weights = k),
                      error = conditionMessage)
  expect_match(refused, "data[rep(seq_len(nrow(data)), w), ]", fixed = TRUE)
  expect_match(refused, "y | weights(w)", fixed = TRUE)

  # The rows repeated, as the refusal writes it, beside the maximum of the weighted likelihood of
  # the rows as they are. The effect of each stratum is integrated out over a fine grid.
  data <- d
  w <- d$k
  repeated <- quiet(fit_maihda(model, data[rep(seq_len(nrow(data)), w), ],
                               family = MASS::negative.binomial(4)))
  rows <- split(seq_len(112), interaction(d$a, d$b))
  deviance <- function(par) {
    effect <- seq(-6, 6, length.out = 301) * exp(par[[3]])
    per_stratum <- vapply(rows, function(i) {
      mu <- exp(outer(par[[1]] + par[[2]] * d$x[i], effect, "+"))
      log_density <- matrix(stats::dnbinom(d$y[i], size = 4, mu = mu, log = TRUE), length(i))
      joint <- colSums(d$k[i] * log_density) +
        stats::dnorm(effect, 0, exp(par[[3]]), log = TRUE)
      max(joint) + log(sum(exp(joint - max(joint))) * (effect[2] - effect[1]))
    }, numeric(1))
    -2 * sum(per_stratum)
  }
  best <- stats::optim(c(0, 0, 0), deviance, method = "BFGS", control = list(reltol = 1e-12))
  fitted <- repeated$model
  expect_equal(as.numeric(-2 * stats::logLik(fitted)), best$value, tolerance = 0.05)
  expect_equal(unname(c(lme4::fixef(fitted), lme4::getME(fitted, "theta"))),
               c(best$par[1:2], exp(best$par[3])), tolerance = 0.01)

  # brms gets the weights in the formula, with the rows as they are.
  skip_if_not_installed("brms")
  sent <- NULL
  local_mocked_bindings(
    brm = function(formula, data, family, ...) {
      sent <<- list(formula = formula, data = data, family = family)
      structure(list(), class = "brmsfit")
    }, .package = "brms")
  quiet(fit_maihda(y | weights(k) ~ x + (1 | a:b), d, engine = "brms", family = "negbinomial"))
  expect_identical(sent$formula[[2]], quote(y | weights(k)))
  expect_identical(sent$data$k, d$k)
  expect_identical(sent$family$family, "negbinomial")
})

test_that("weights of other families and engines are not refused", {
  skip_on_cran()
  skip_if_not_installed("MASS")
  d <- counts()
  # Their fits start.
  for (family in list("poisson", stats::Gamma("log"), MASS::neg.bin(4))) {
    expect_error(quiet(fit_maihda(I(y + 1) ~ x + (1 | a:b), d, family = family, weights = k,
                                  control = no_fit)), "a model was fitted")
  }
  refuse <- maihda_refuse_negbin_weights
  given <- MASS::negative.binomial(4)
  for (family in list(stats::gaussian(), stats::poisson(), stats::binomial(), MASS::neg.bin(4))) {
    expect_true(refuse("lme4", family, d$k))
  }
  for (engine in c("brms", "wemix", "ordinal")) {
    expect_true(refuse(engine, given, d$k))
  }
  expect_true(refuse("lme4", given, NULL))
  expect_true(refuse("lme4", given, c(1, 1, NA, 1)))
  for (weights in list(d$k, c(1, 1.001), c(TRUE, FALSE), ordered(d$k))) {
    expect_refused(refuse("lme4", given, weights))
  }
  # lme4's own error for a list.
  expect_true(refuse("lme4", given, as.list(d$k)))
})
