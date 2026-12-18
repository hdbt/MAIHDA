# The stratum-prediction views of a maihda() analysis and their bars.
#
# plot(analysis, type = "predicted" / "upset") and maihda_table(analysis) read the
# adjusted model of a null / adjusted pair; model = "null" / which = "null" read the
# null model; an analysis with a single model reads that model.
#
# On an lme4 fit the bar of a stratum's predicted value m_j = sum_i a_ji g^-1(eta_i)
# (a_ji the row's share of the stratum's weighted mean, eta_i the fixed part plus the
# stratum effect) is a delta-method interval from Var(m_j) = d_j' C d_j, with
# d_j = sum_i a_ji mu.eta(eta_i) [z_i; x_i] over the random effects the prediction
# keeps, and C the covariance of (b - b_true, beta-hat - beta) given the variance
# parameters: sigma^2 times the inverse of the mixed-model-equations matrix
# (Henderson 1975, doi:10.2307/2529430). The reference below builds C densely from
# that definition. On a brms fit the bar is the 2.5% / 97.5% quantile of the per-draw
# stratum means.

pva_with_seed <- function(seed, expr) {
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv()) else NULL
  on.exit(if (had) assign(".Random.seed", old, envir = globalenv()) else
    if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
      rm(".Random.seed", envir = globalenv()), add = TRUE)
  set.seed(seed)
  expr
}

# Every block runs inside pva_with_seed(), so the file leaves the suite's random
# stream where it found it whatever the fits and plots draw.

pva_data <- function() {
  pva_with_seed(20261218, {
    n <- 420
    g1 <- sample(c("a", "b", "c"), n, replace = TRUE, prob = c(0.6, 0.3, 0.1))
    g2 <- sample(c("p", "q", "r", "s"), n, replace = TRUE, prob = c(0.5, 0.3, 0.15, 0.05))
    key <- paste(g1, g2)
    u <- stats::rnorm(length(unique(key)), 0, 0.6)
    names(u) <- unique(key)
    x <- stats::rnorm(n)
    site <- sample(sprintf("s%d", 1:6), n, replace = TRUE)
    v <- stats::rnorm(6, 0, 0.5)
    names(v) <- sprintf("s%d", 1:6)
    lin <- 1 + 0.8 * (g1 == "b") - 0.5 * (g1 == "c") + 0.4 * (g2 == "q") +
      0.9 * (g2 == "r") - 0.7 * (g2 == "s") + 0.3 * x + u[key]
    out <- data.frame(y = lin + v[site] + stats::rnorm(n), g1 = g1, g2 = g2, x = x,
                      site = site, w = sample(c(1, 4, 16), n, replace = TRUE),
                      yb = stats::rbinom(n, 1, stats::plogis(lin - 1.5)),
                      stringsAsFactors = FALSE)
    # A count with an exposure, drawn after every other column so those stay as they are.
    out$expo <- stats::runif(n, 0.5, 2)
    out$cnt <- stats::rpois(n, out$expo * exp(lin))
    out
  })
}

# The balanced 3 x 3 design of test-interactions.R with a planted 2 x 2 interaction
# block: four strata carry a clearly non-zero interaction, five carry none.
pva_interaction_analysis <- function(d = 2.5) {
  dat <- pva_with_seed(123, {
    combos <- expand.grid(A = 1:3, B = 1:3)
    inter <- function(ai, bi) {
      if (ai == 1 && bi == 1) d
      else if (ai == 2 && bi == 2) d
      else if (ai == 1 && bi == 2) -d
      else if (ai == 2 && bi == 1) -d
      else 0
    }
    do.call(rbind, lapply(seq_len(nrow(combos)), function(k) {
      ai <- combos$A[k]
      bi <- combos$B[k]
      data.frame(A = factor(ai), B = factor(bi),
                 y = 2 * ai + 1.5 * bi + inter(ai, bi) + stats::rnorm(60))
    }))
  })
  suppressMessages(suppressWarnings(maihda(y ~ A + B + (1 | A:B), data = dat)))
}

# Dense reference: bars of the per-stratum predictions of an lme4 fit, keeping the
# random effects of the grouping factors in `keep`.
pva_dense_bars <- function(obj, keep = "stratum", scale = "response") {
  m <- obj$model
  X <- as.matrix(lme4::getME(m, "X"))
  Z <- as.matrix(lme4::getME(m, "Z"))
  Lam <- as.matrix(lme4::getME(m, "Lambda"))
  q <- ncol(Z)
  p <- ncol(X)
  w <- if (lme4::isGLMM(m)) m@pp$Xwts^2 else as.numeric(stats::weights(m))
  ZL <- Z %*% Lam
  M <- rbind(cbind(crossprod(ZL, w * ZL) + diag(q), crossprod(ZL, w * X)),
             cbind(crossprod(X, w * ZL), crossprod(X, w * X)))
  Tm <- rbind(cbind(Lam, matrix(0, q, p)), cbind(matrix(0, p, q), diag(p)))
  C <- stats::sigma(m)^2 * Tm %*% solve(M) %*% t(Tm)
  cn <- lme4::getME(m, "cnms")
  kept <- rep(names(cn) %in% keep, diff(lme4::getME(m, "Gp")))
  Zk <- Z
  Zk[, !kept] <- 0
  fam <- stats::family(m)
  eta <- as.numeric(Zk %*% lme4::getME(m, "b") + X %*% lme4::fixef(m)) + m@resp$offset
  val <- if (scale == "response") fam$linkinv(eta) else eta
  slope <- if (scale == "response") fam$mu.eta(eta) else rep(1, length(eta))
  key <- as.character(obj$data$stratum)
  pw <- if (lme4::isGLMM(m)) rep(1, length(key)) else as.numeric(stats::weights(m))
  z <- stats::qnorm(0.975)
  out <- t(vapply(sort(unique(key)), function(s) {
    r <- key == s
    a <- pw[r] / sum(pw[r])
    centre <- sum(a * val[r])
    d <- c(crossprod(Zk[r, , drop = FALSE], a * slope[r]),
           crossprod(X[r, , drop = FALSE], a * slope[r]))
    se <- sqrt(as.numeric(t(d) %*% C %*% d))
    if (scale == "response" && fam$family == "binomial") {
      h <- z * se / (centre * (1 - centre))
      c(centre, stats::plogis(stats::qlogis(centre) + c(-h, h)))
    } else if (scale == "response" && fam$link == "log") {
      h <- z * se / centre
      c(centre, exp(log(centre) + c(-h, h)))
    } else {
      c(centre, centre - z * se, centre + z * se)
    }
  }, numeric(3)))
  data.frame(stratum = rownames(out), centre = out[, 1], lower = out[, 2],
             upper = out[, 3], stringsAsFactors = FALSE)
}

pva_rel <- function(got, want) {
  stopifnot(length(want) > 0, length(got) == length(want))
  max(abs(got - want) / (1 + abs(want)))
}

pva_points <- function(p) {
  d <- p$data
  o <- order(as.character(d$stratum))
  data.frame(stratum = as.character(d$stratum)[o], predicted = d$predicted[o],
             lower = d$lower[o], upper = d$upper[o], stringsAsFactors = FALSE)
}

test_that("the helpers behind the bars: weights, attachment, choice of bounds", pva_with_seed(1, {
  sm <- maihda_stratum_mean_weights(c("b", "a", "b", "a", "c"), c(1, 2, 3, 2, 5),
                                    c(TRUE, TRUE, TRUE, TRUE, FALSE))
  expect_identical(sm$groups, c("a", "b", "c"))
  A <- as.matrix(sm$A)
  expect_equal(unname(A[, 1]), c(0, 0.5, 0, 0.5, 0))
  expect_equal(unname(A[, 2]), c(0.25, 0, 0.75, 0, 0))
  expect_equal(unname(A[, 3]), rep(0, 5))

  agg <- data.frame(stratum = c("a", "b", "c"), predicted_row = c(1, 2, 3),
                    lower_row = c(0.5, 1.5, 2.5), upper_row = c(1.5, 2.5, 3.5))
  joint <- data.frame(stratum = c("c", "a", "b"), centre = c(3, 1, 2.1),
                      lower = c(2, 0, 1), upper = c(4, 2, 3))
  out <- maihda_attach_joint_interval(agg, joint)
  # "b": the joint centre is not the plotted point, so its bar is not taken.
  expect_equal(out$lower_joint, c(0, NA, 2))
  expect_equal(out$upper_joint, c(2, NA, 4))
  expect_equal(out$lower_row, agg$lower_row)
  none <- maihda_attach_joint_interval(agg, NULL)
  expect_true(all(is.na(none$lower_joint)) && all(is.na(none$upper_joint)))

  b <- maihda_prediction_bounds(out)
  expect_equal(b$lower, c(0, 1.5, 2))
  expect_equal(b$upper, c(2, 2.5, 4))
  expect_identical(b$joint, c(TRUE, FALSE, TRUE))
  b0 <- maihda_prediction_bounds(agg)
  expect_equal(b0$lower, agg$lower_row)
  expect_identical(b0$joint, c(FALSE, FALSE, FALSE))

  # A point that is not finite keeps no joint bar, whether or not the bar names its
  # centre: the bar leaves out the rows that made the point infinite.
  agg_inf <- data.frame(stratum = c("a", "b", "c"), predicted_row = c(1, Inf, -Inf),
                        lower_row = c(0.5, 1.5, 2.5), upper_row = c(1.5, 2.5, 3.5))
  joint_inf <- data.frame(stratum = c("a", "b", "c"), centre = c(1, 2, 3),
                          lower = c(0, 1, 2), upper = c(2, 3, 4))
  out_inf <- maihda_attach_joint_interval(agg_inf, joint_inf)
  expect_equal(out_inf$lower_joint, c(0, NA, NA))
  expect_equal(out_inf$upper_joint, c(2, NA, NA))
  out_inf2 <- maihda_attach_joint_interval(agg_inf, joint_inf[, c("stratum", "lower", "upper")])
  expect_equal(out_inf2$lower_joint, c(0, NA, NA))
}))

test_that("brms bars are the quantiles of the per-draw stratum means", pva_with_seed(1, {
  # 4 draws, 3 rows: rows 1 and 2 in stratum "s1" with weights 1 and 3, row 3 in "s2".
  base <- rbind(c(0.0, 0.4, 1.0), c(0.2, 0.0, 1.5), c(-0.2, 0.8, 0.5), c(0.1, 0.1, 2.0))
  u <- cbind(s2 = c(0.5, -0.5, 0.0, 1.0), s1 = c(0.1, 0.3, -0.1, 0.0))
  key <- c("s1", "s1", "s2")
  w <- c(1, 3, 1)
  got <- maihda_brms_stratum_joint_interval(base, u, key, w, stats::plogis)
  m1 <- vapply(1:4, function(d) sum(c(0.25, 0.75) *
    stats::plogis(base[d, 1:2] + u[d, "s1"])), numeric(1))
  m2 <- stats::plogis(base[, 3] + u[, "s2"])
  expect_identical(got$stratum, c("s1", "s2"))
  expect_equal(got$lower, c(stats::quantile(m1, 0.025, names = FALSE),
                            stats::quantile(m2, 0.025, names = FALSE)), tolerance = 1e-12)
  expect_equal(got$upper, c(stats::quantile(m1, 0.975, names = FALSE),
                            stats::quantile(m2, 0.975, names = FALSE)), tolerance = 1e-12)
  # Row blocks of any size give the same bars.
  for (b in c(1L, 2L)) {
    expect_equal(maihda_brms_stratum_joint_interval(base, u, key, w, stats::plogis,
                                                    block = b),
                 got, tolerance = 1e-12)
  }
  # A row with a non-finite weight or value drops out of its stratum's mean; a stratum
  # left with no row gets no bar.
  w_na <- c(1, NA, 1)
  got_na <- maihda_brms_stratum_joint_interval(base, u, key, w_na, stats::plogis, block = 1L)
  m1_na <- stats::plogis(base[, 1] + u[, "s1"])
  expect_equal(got_na$lower[1], stats::quantile(m1_na, 0.025, names = FALSE),
               tolerance = 1e-12)
  inf_t <- function(e) ifelse(e > 1.9, Inf, e)
  got_inf <- maihda_brms_stratum_joint_interval(base, u, key, w, inf_t)
  expect_true(is.na(got_inf$lower[2]) && is.na(got_inf$upper[2]))
  expect_false(is.na(got_inf$lower[1]))
  # Draws that do not line up give no bar rather than a wrong one.
  expect_null(maihda_brms_stratum_joint_interval(base[1:3, ], u, key, w, identity))
  expect_null(maihda_brms_stratum_joint_interval(base, unname(u), key, w, identity))
  expect_null(maihda_brms_stratum_joint_interval(base[, 1:2], u, key, w, identity))
}))

test_that("brms stratum predictions carry the joint bars (Stan-free)", pva_with_seed(1, {
  skip_if_not_installed("brms")
  eta_fixed <- c(0.10, 0.30, -0.20, 0.50)
  strata <- c("s1", "s1", "s2", "s2")
  shift <- c(-0.3, -0.1, 0.1, 0.3)
  u_draws <- array(c(0.2 + shift, -0.3 - 2 * shift), dim = c(4, 2, 1),
                   dimnames = list(NULL, c("s1", "s2"), "Intercept"))
  base <- outer(shift, rep(1, 4)) * 0.5 + matrix(eta_fixed, 4, 4, byrow = TRUE)
  # Records the random effects each call asks for: the base of the bar must leave the
  # stratum effect out (re_formula = NA), or it would be counted twice.
  seen_re <- list()
  local_mocked_bindings(
    posterior_linpred = function(object, re_formula = NULL, ...) {
      seen_re[length(seen_re) + 1L] <<- list(re_formula)
      base
    },
    ranef = function(object, summary = TRUE, ...) list(stratum = u_draws),
    .package = "brms"
  )
  mk <- function(family) {
    structure(list(model = structure(list(family = family), class = "brmsfit"),
                   engine = "brms", formula = y ~ x + (1 | stratum),
                   data = data.frame(stratum = strata, stringsAsFactors = FALSE),
                   family = family, sampling_weights = NULL),
              class = "maihda_model")
  }
  summ <- list(stratum_estimates = data.frame(
    stratum = c("s1", "s2"), random_effect = c(0.2, -0.3),
    lower_95 = c(-0.1, -0.9), upper_95 = c(0.5, 0.3), stringsAsFactors = FALSE))

  got <- maihda_stratum_predictions_brms(mk(list(family = "gaussian", link = "identity")),
                                         summ, scale = "response")
  # One call: its draws give the bar and, through their column means, the point.
  expect_identical(length(seen_re), 1L)
  expect_true(all(vapply(seen_re, function(r) identical(r, NA), logical(1))))
  means <- cbind(s1 = rowMeans(base[, 1:2]) + u_draws[, "s1", 1],
                 s2 = rowMeans(base[, 3:4]) + u_draws[, "s2", 1])
  expect_equal(got$lower_joint, unname(apply(means, 2, stats::quantile, 0.025)),
               tolerance = 1e-12)
  expect_equal(got$upper_joint, unname(apply(means, 2, stats::quantile, 0.975)),
               tolerance = 1e-12)
  # The stratum effect's own interval stays beside it.
  expect_equal(got$lower_row, c(mean(eta_fixed[1:2]) - 0.1, mean(eta_fixed[3:4]) - 0.9),
               tolerance = 1e-12)
  expect_true(all(maihda_prediction_bounds(got)$joint))
  plain <- maihda_stratum_predictions_brms(mk(list(family = "gaussian", link = "identity")),
                                           summ, scale = "response", joint = FALSE)
  expect_false(any(c("lower_joint", "upper_joint") %in% names(plain)))
  expect_identical(plain, got[, setdiff(names(got), c("lower_joint", "upper_joint"))])

  # The response-scale interaction reads only the points and the stratum effect's
  # interval, so it does not compute the joint bars. (local(): the counting stand-in
  # ends with it.)
  local({
    calls <- 0L
    local_mocked_bindings(
      maihda_brms_stratum_joint_interval = function(...) {
        calls <<- calls + 1L
        NULL
      },
      .package = "MAIHDA"
    )
    invisible(maihda_interaction_response_values(
      mk(list(family = "gaussian", link = "identity")), summ, c("s1", "s2"),
      c(0.2, -0.3), c(-0.1, -0.9), c(0.5, 0.3)))
    expect_identical(calls, 0L)
    invisible(maihda_stratum_predictions_brms(mk(list(family = "gaussian", link = "identity")),
                                              summ, scale = "response"))
    expect_identical(calls, 1L)
  })

  # A cumulative fit's score is built from point thresholds: it keeps the stratum
  # effect's interval and gets no joint bar.
  local_mocked_bindings(
    fixef = function(object, ...) {
      matrix(c(-0.5, 0.8), ncol = 1,
             dimnames = list(c("Intercept[1]", "Intercept[2]"), "Estimate"))
    },
    .package = "brms"
  )
  ord <- maihda_stratum_predictions_brms(mk(list(family = "cumulative", link = "logit")),
                                         summ, scale = "response")
  expect_true(all(is.na(ord$lower_joint)) && all(is.na(ord$upper_joint)))
  expect_false(any(maihda_prediction_bounds(ord)$joint))
}))

test_that("brms joint bars are the per-draw stratum means of brms's own predictions", pva_with_seed(1, {
  skip_on_cran()
  skip_if(Sys.getenv("MAIHDA_TEST_BRMS") != "true",
          "brms Stan tests are opt-in; set MAIHDA_TEST_BRMS=true to run them")
  skip_if_not_installed("brms")
  d <- pva_data()
  # Each assertion sets two summaries of the same posterior draws against each other,
  # so it holds whether or not the chains have converged: the fits need no
  # convergence guard (stan_fixture()). The reference takes the stratum means of
  # brms's full prediction, every random effect of the fit included, which is the
  # stratum prediction on a fit whose only other random effects are its dimensions'.
  draw_bars <- function(obj) {
    full <- brms::posterior_linpred(obj$model, re_formula = NULL, transform = TRUE)
    k <- as.character(obj$data$stratum)
    out <- t(vapply(sort(unique(k)), function(s) {
      stats::quantile(rowMeans(full[, k == s, drop = FALSE]), c(0.025, 0.975),
                      names = FALSE)
    }, numeric(2)))
    data.frame(stratum = rownames(out), lower = out[, 1], upper = out[, 2],
               stringsAsFactors = FALSE)
  }
  a <- suppressWarnings(suppressMessages(
    maihda(yb ~ g1 + g2 + (1 | g1:g2), data = d, family = "binomial", engine = "brms",
           chains = 2, iter = 1000, refresh = 0, seed = 11, interactions = FALSE)))
  for (k in c("adjusted", "null")) {
    obj <- if (k == "adjusted") a$model_adjusted else a$model
    so <- if (k == "adjusted") a$summary_adjusted else a$summary
    got <- maihda_stratum_predictions_brms(obj, so)
    ref <- draw_bars(obj)
    i <- match(ref$stratum, got$stratum)
    expect_lt(pva_rel(got$lower_joint[i], ref$lower), 1e-10)
    expect_lt(pva_rel(got$upper_joint[i], ref$upper), 1e-10)
    p <- pva_points(plot(a, type = "predicted", model = k))
    expect_lt(pva_rel(p$lower, ref$lower[match(p$stratum, ref$stratum)]), 1e-10)
    expect_lt(pva_rel(p$upper, ref$upper[match(p$stratum, ref$stratum)]), 1e-10)
  }
  expect_identical(maihda_table(a)$strata_interval, "joint")

  cc <- suppressWarnings(suppressMessages(
    maihda(y ~ g1 + g2 + (1 | g1:g2), data = d, decomposition = "crossed-dimensions",
           engine = "brms", chains = 2, iter = 1000, refresh = 0, seed = 12,
           interactions = FALSE)))
  got <- maihda_stratum_predictions_brms(cc$model, cc$summary)
  ref <- draw_bars(cc$model)
  i <- match(ref$stratum, got$stratum)
  expect_lt(pva_rel(got$lower_joint[i], ref$lower), 1e-10)
  expect_lt(pva_rel(got$upper_joint[i], ref$upper), 1e-10)
}))

test_that("lme4 bars equal the dense joint-covariance definition", pva_with_seed(1, {
  d <- pva_data()
  expect_no_warning(a <- suppressMessages(
    maihda(y ~ x + g1 + g2 + (1 | g1:g2), data = d)))
  for (which in c("null", "adjusted")) {
    obj <- if (which == "null") a$model else a$model_adjusted
    so <- if (which == "null") a$summary else a$summary_adjusted
    for (sc in c("response", "link")) {
      got <- maihda_stratum_predictions_lme4(obj, so, scale = sc)
      ref <- pva_dense_bars(obj, scale = sc)
      i <- match(ref$stratum, got$stratum)
      expect_false(anyNA(got$lower_joint))
      expect_lt(pva_rel(got$predicted_row[i], ref$centre), 1e-8)
      expect_lt(pva_rel(got$lower_joint[i], ref$lower), 1e-6)
      expect_lt(pva_rel(got$upper_joint[i], ref$upper), 1e-6)
    }
  }
  # The stratum effect's own interval is still returned, and is not the joint one: on
  # the adjusted model it leaves the main effects' uncertainty out.
  got <- maihda_stratum_predictions_lme4(a$model_adjusted, a$summary_adjusted)
  se <- a$summary_adjusted$stratum_estimates
  k <- match(got$stratum, as.character(se$stratum))
  expect_equal(got$upper_row - got$lower_row, se$upper_95[k] - se$lower_95[k],
               tolerance = 1e-8)
  ratio <- (got$upper_joint - got$lower_joint) / (got$upper_row - got$lower_row)
  expect_true(all(ratio > 1))
  expect_true(all(ratio[got$n < 10] > 1.1))

  # joint = FALSE returns the same table without the joint columns.
  plain <- maihda_stratum_predictions_lme4(a$model_adjusted, a$summary_adjusted,
                                           joint = FALSE)
  expect_false(any(c("lower_joint", "upper_joint") %in% names(plain)))
  expect_identical(plain, got[, setdiff(names(got), c("lower_joint", "upper_joint"))])

  # A stratum term with a slope is not described by the intercept effect the
  # prediction adds: no joint bar is built for it.
  d$stratum <- factor(paste(d$g1, d$g2))
  slope_fit <- suppressWarnings(suppressMessages(
    lme4::lmer(y ~ x + (1 + x | stratum), data = d)))
  eta <- as.numeric(stats::predict(slope_fit))
  expect_null(maihda_lme4_stratum_joint_interval(
    list(model = slope_fit, cc_info = NULL), eta, as.character(d$stratum),
    rep(1, nrow(d))))
  plain_fit <- lme4::lmer(y ~ x + (1 | stratum), data = d)
  expect_s3_class(maihda_lme4_stratum_joint_interval(
    list(model = plain_fit, cc_info = NULL), as.numeric(stats::predict(plain_fit)),
    as.character(d$stratum), rep(1, nrow(d))), "data.frame")
}))

test_that("lme4 bars follow prior weights, a binomial link and a context effect", pva_with_seed(1, {
  d <- pva_data()
  expect_no_warning(aw <- suppressMessages(
    maihda(y ~ x + g1 + g2 + (1 | g1:g2), data = d, weights = w)))
  got <- maihda_stratum_predictions_lme4(aw$model_adjusted, aw$summary_adjusted)
  ref <- pva_dense_bars(aw$model_adjusted)
  i <- match(ref$stratum, got$stratum)
  expect_lt(pva_rel(got$predicted_row[i], ref$centre), 1e-8)
  expect_lt(pva_rel(got$lower_joint[i], ref$lower), 1e-6)
  expect_lt(pva_rel(got$upper_joint[i], ref$upper), 1e-6)

  ab <- suppressWarnings(suppressMessages(
    maihda(yb ~ g1 + g2 + (1 | g1:g2), data = d, family = "binomial")))
  for (sc in c("response", "link")) {
    got <- maihda_stratum_predictions_lme4(ab$model_adjusted, ab$summary_adjusted, scale = sc)
    ref <- pva_dense_bars(ab$model_adjusted, scale = sc)
    i <- match(ref$stratum, got$stratum)
    expect_lt(pva_rel(got$predicted_row[i], ref$centre), 1e-8)
    expect_lt(pva_rel(got$lower_joint[i], ref$lower), 1e-5)
    expect_lt(pva_rel(got$upper_joint[i], ref$upper), 1e-5)
  }
  got <- maihda_stratum_predictions_lme4(ab$model_adjusted, ab$summary_adjusted)
  expect_true(all(got$lower_joint > 0 & got$upper_joint < 1))

  # A context effect is not part of the stratum prediction, so it adds nothing to the
  # bar: the reference keeps the stratum term only.
  ac <- suppressWarnings(suppressMessages(
    maihda(y ~ g1 + g2 + (1 | g1:g2), data = d, context = "site")))
  got <- maihda_stratum_predictions_lme4(ac$model_adjusted, ac$summary_adjusted)
  ref <- pva_dense_bars(ac$model_adjusted, keep = "stratum")
  all_terms <- pva_dense_bars(ac$model_adjusted, keep = c("stratum", "site"))
  i <- match(ref$stratum, got$stratum)
  expect_lt(pva_rel(got$predicted_row[i], ref$centre), 1e-8)
  expect_lt(pva_rel(got$lower_joint[i], ref$lower), 1e-6)
  expect_lt(pva_rel(got$upper_joint[i], ref$upper), 1e-6)
  expect_gt(pva_rel(all_terms$lower, ref$lower), 1e-3)

  # A log-link count model with an exposure offset: a delta interval on the log scale
  # of the stratum's mean count.
  ap <- suppressWarnings(suppressMessages(
    fit_maihda(cnt ~ g1 + g2 + offset(log(expo)) + (1 | g1:g2), data = d,
               family = "poisson")))
  got <- maihda_stratum_predictions_lme4(ap, summary(ap))
  ref <- pva_dense_bars(ap)
  i <- match(ref$stratum, got$stratum)
  expect_lt(pva_rel(got$predicted_row[i], ref$centre), 1e-8)
  expect_lt(pva_rel(got$lower_joint[i], ref$lower), 1e-5)
  expect_lt(pva_rel(got$upper_joint[i], ref$upper), 1e-5)
  expect_true(all(got$lower_joint > 0))
  # Not the symmetric interval of the identity scale.
  sym <- got$predicted_row[i] - (got$upper_joint[i] - got$predicted_row[i])
  expect_gt(max(abs(got$lower_joint[i] - sym)), 1e-3)
}))

test_that("plot() on an analysis draws the prediction views from the adjusted model", pva_with_seed(1, {
  d <- pva_data()
  a <- suppressMessages(maihda(y ~ x + g1 + g2 + (1 | g1:g2), data = d))
  adj <- pva_points(plot(a$model_adjusted, type = "predicted",
                         summary_obj = a$summary_adjusted))
  nul <- pva_points(plot(a$model, type = "predicted", summary_obj = a$summary))
  expect_gt(max(abs(adj$predicted - nul$predicted)), 0.01)

  expect_equal(pva_points(plot(a, type = "predicted")), adj)
  expect_equal(pva_points(plot(a, type = "predicted", model = "adjusted")), adj)
  expect_equal(pva_points(plot(a, type = "predicted", model = "null")), nul)

  # The drawn bars are the joint ones of that model.
  ref <- pva_dense_bars(a$model_adjusted)
  ld <- ggplot2::layer_data(plot(a, type = "predicted", order_by = "stratum"), 2)
  shown <- pva_points(plot(a, type = "predicted", order_by = "stratum"))
  expect_lt(pva_rel(sort(ld$ymin), sort(ref$lower)), 1e-6)
  expect_lt(pva_rel(shown$lower, ref$lower[match(shown$stratum, ref$stratum)]), 1e-6)
  expect_lt(pva_rel(shown$upper, ref$upper[match(shown$stratum, ref$stratum)]), 1e-6)

  # The UpSet view shows the same model's values.
  est_panel <- function(p) {
    parts <- c(p$patches$plots, list(p))
    hit <- Filter(function(q) all(c("predicted", "lower") %in% names(q$data)), parts)
    dd <- hit[[1]]$data
    dd$predicted[order(as.character(dd$stratum))]
  }
  expect_equal(est_panel(plot(a, type = "upset")), adj$predicted)
  expect_equal(est_panel(plot(a, type = "upset", model = "null")), nul$predicted)

  # type = "all": the predicted panel is the adjusted model's, the VPC the null's;
  # model = "null" draws the montage's predicted panel from the null model. The null
  # device closes when local() ends, whether or not plot() fails.
  montage <- local({
    grDevices::pdf(NULL)
    on.exit(grDevices::dev.off(), add = TRUE)
    expect_no_warning(all_plots <- plot(a))
    expect_no_warning(all_null <- plot(a, model = "null"))
    list(adjusted = all_plots, null = all_null)
  })
  expect_equal(pva_points(montage$adjusted$predicted), adj)
  expect_equal(pva_points(montage$null$predicted), nul)
  expect_identical(montage$adjusted$predicted$labels$subtitle, "Adjusted model")
  expect_identical(montage$null$predicted$labels$subtitle, "Null model")
  expect_identical(plot(a, type = "vpc")$labels$subtitle, "Null model")

  # The prediction views say which model drew them, as the VPC view does.
  expect_identical(plot(a, type = "predicted")$labels$subtitle, "Adjusted model")
  expect_identical(plot(a, type = "predicted", model = "null")$labels$subtitle, "Null model")
  pu <- plot(a, type = "upset")
  expect_identical(pu$patches$annotation$subtitle, "Adjusted model")
  expect_identical(pu$patches$annotation$title, "Predicted Subgroup Values by Intersection")
  expect_identical(plot(a, type = "upset", model = "null")$patches$annotation$subtitle,
                   "Null model")

  # Every choice at once, as a wrapper forwarding the old formal default passes,
  # leaves the choice to the view.
  every <- c("null", "adjusted", "both")
  expect_equal(pva_points(plot(a, type = "predicted", model = every)), adj)
  expect_identical(plot(a, type = "vpc", model = every)$labels$subtitle, "Null model")
  ovs <- plot(a, type = "obs_vs_shrunken")
  expect_equal(ggplot2::layer_data(ovs, 1), ggplot2::layer_data(
    plot(a$model, type = "obs_vs_shrunken", summary_obj = a$summary), 1))
}))

test_that("only the views that draw the joint bars compute them", pva_with_seed(1, {
  d <- pva_data()
  a <- suppressMessages(maihda(y ~ x + g1 + g2 + (1 | g1:g2), data = d))
  calls <- 0L
  local_mocked_bindings(
    maihda_lme4_stratum_joint_interval = function(...) {
      calls <<- calls + 1L
      NULL
    },
    .package = "MAIHDA"
  )
  invisible(maihda_interactions(a, scale = "response"))
  invisible(plot(a, type = "obs_vs_shrunken"))
  # The UpSet interaction panel draws the stratum effect's own interval, and an
  # only_flagged view with nothing highlighted draws an empty panel.
  invisible(plot(a, type = "upset", quantity = "interaction"))
  pe <- plot(a, type = "predicted", highlight_by = "rope", rope = 100, only_flagged = TRUE)
  expect_false(".maihda_flag" %in% names(pe$data))
  invisible(plot(a, type = "upset", highlight_by = "rope", rope = 100, only_flagged = TRUE))
  expect_identical(calls, 0L)
  invisible(plot(a, type = "predicted"))
  expect_identical(calls, 1L)
  invisible(maihda_table(a))
  expect_identical(calls, 2L)
}))

test_that("the null model's prediction views carry the analysis's highlight", pva_with_seed(1, {
  a <- pva_interaction_analysis()
  mi <- maihda_interactions(a)
  flagged <- sort(as.character(mi$stratum[mi$flagged]))
  expect_true(length(flagged) > 0L && length(flagged) < 9L)
  mr <- maihda_interactions(a, rope = 0.5)
  relevant <- sort(as.character(mr$stratum[mr$decision == "relevant"]))
  expect_true(length(relevant) > 0L && length(relevant) < 9L)
  nul <- pva_points(plot(a$model, type = "predicted", summary_obj = a$summary))
  flags_of <- function(d) sort(as.character(d$stratum[d$.maihda_flag]))

  # The flags come from the analysis's own (adjusted-model) screen and reach the null
  # model's view without the screen being recomputed on the null model, which warns.
  expect_no_warning(p <- plot(a, type = "predicted", model = "null",
                              highlight_interactions = TRUE))
  expect_equal(pva_points(p)$predicted, nul$predicted)
  expect_identical(flags_of(p$data), flagged)
  expect_no_warning(pr <- plot(a, type = "predicted", model = "null",
                               highlight_interactions = TRUE, highlight_by = "rope",
                               rope = 0.5))
  expect_identical(flags_of(pr$data), relevant)

  # only_flagged keeps the flagged strata, and the n_strata cap keeps every flagged one.
  expect_no_warning(po <- plot(a, type = "predicted", model = "null", only_flagged = TRUE))
  expect_identical(sort(as.character(po$data$stratum)), flagged)
  expect_true(all(po$data$.maihda_flag))
  pc <- plot(a, type = "predicted", model = "null", n_strata = 2,
             highlight_interactions = TRUE)
  expect_true(all(flagged %in% as.character(pc$data$stratum)))
  pe <- plot(a, type = "predicted", model = "null", highlight_by = "rope", rope = 100,
             only_flagged = TRUE)
  expect_false(".maihda_flag" %in% names(pe$data))
  expect_identical(pe$labels$subtitle, "Null model")

  # The UpSet view, drawn as the BRFSS case study draws it.
  expect_no_warning(pu <- plot(a, type = "upset", model = "null",
                               highlight_interactions = TRUE, highlight_by = "rope",
                               rope = 0.5))
  panels <- Filter(function(q) all(c("predicted", ".maihda_flag") %in% names(q$data)),
                   c(pu$patches$plots, list(pu)))
  est <- panels[[1]]$data
  expect_identical(flags_of(est), relevant)
  expect_equal(est$predicted[order(as.character(est$stratum))], nul$predicted)
}))

test_that("`model` is refused where it does not apply", pva_with_seed(1, {
  d <- pva_data()
  a <- suppressMessages(maihda(y ~ x + g1 + g2 + (1 | g1:g2), data = d))
  expect_error(plot(a, type = "predicted", model = "both"), "model = \"both\"")
  expect_error(plot(a, type = "upset", model = "both"), "model = \"both\"")
  expect_error(plot(a, type = "obs_vs_shrunken", model = "adjusted"), "predicted")
  expect_error(plot(a, type = "effect_decomp", model = "adjusted"), "predicted")
  expect_error(plot(a, model = "adjusted"), "predicted")
  expect_error(plot(a, type = "predicted", model = "nope"))

  # A single-model analysis predicts from its one model and has no "adjusted" to ask for.
  cc <- suppressWarnings(suppressMessages(
    maihda(y ~ g1 + g2 + (1 | g1:g2), data = d, decomposition = "crossed-dimensions")))
  one <- pva_points(plot(cc$model, type = "predicted", summary_obj = cc$summary))
  expect_equal(pva_points(plot(cc, type = "predicted")), one)
  expect_equal(pva_points(plot(cc, type = "predicted", model = "null")), one)
  expect_error(plot(cc, type = "predicted", model = "adjusted"), "crossed-dimensions")
  # Its one model needs no "Null model" / "Adjusted model" subtitle.
  expect_null(plot(cc, type = "predicted")$labels$subtitle)
  # Its table's bars and footer name the dimension effects the prediction carries.
  tcc <- maihda_table(cc)
  expect_true(tcc$strata_crossed)
  expect_output(print(tcc), "the dimension effects and the stratum effect together")
  expect_output(print(tcc), "interaction BLUP")
  # Its bars keep the dimension effects the prediction carries.
  ref <- pva_dense_bars(cc$model, keep = c("stratum", "g1", "g2"))
  expect_lt(pva_rel(one$predicted, ref$centre[match(one$stratum, ref$stratum)]), 1e-8)
  expect_lt(pva_rel(one$lower, ref$lower[match(one$stratum, ref$stratum)]), 1e-6)
}))

test_that("maihda_table() ranks by the adjusted model and shows the view's bars", pva_with_seed(1, {
  d <- pva_data()
  a <- suppressMessages(maihda(y ~ x + g1 + g2 + (1 | g1:g2), data = d))
  tab <- maihda_table(a)
  expect_identical(tab$ranked_by, "adjusted")
  expect_identical(maihda_table(a, which = "adjusted")$strata, tab$strata)
  tn <- maihda_table(a, which = "null")
  expect_identical(tn$ranked_by, "null")
  expect_identical(tn$models, tab$models)

  for (k in c("adjusted", "null")) {
    t <- if (k == "adjusted") tab else tn
    p <- pva_points(plot(a, type = "predicted", model = k))
    i <- match(p$stratum, t$strata$stratum)
    expect_equal(t$strata$predicted[i], p$predicted)
    expect_equal(t$strata$predicted_lower[i], p$lower)
    expect_equal(t$strata$predicted_upper[i], p$upper)
    expect_identical(t$strata_interval, "joint")
    expect_null(attr(t$strata, "predicted_interval"))
  }
  expect_false(tab$strata_crossed)
  expect_output(print(tab), "adjusted model")
  expect_output(print(tab), "fixed effects and the stratum effect together, given the variance")
  expect_output(print(tab), "adjusted model's stratum BLUP")
  expect_output(print(tn), "null model")
  expect_output(print(tn), "null model's stratum BLUP")

  # Both choices at once, as a wrapper forwarding the old formal default passes,
  # leave the choice to maihda_table().
  expect_identical(maihda_table(a, which = c("null", "adjusted"))$ranked_by, "adjusted")
  expect_error(maihda_table(a, which = "nope"))

  # A summary stratum with no prediction row stays in the table as an empty row and
  # does not change which interval the others carry.
  so <- a$summary_adjusted
  extra <- so$stratum_estimates[1, , drop = FALSE]
  extra$stratum <- "999"
  so$stratum_estimates <- rbind(so$stratum_estimates, extra)
  a2 <- a
  a2$summary_adjusted <- so
  t2 <- maihda_table(a2)
  expect_identical(nrow(t2$strata), nrow(tab$strata) + 1L)
  expect_true(is.na(t2$strata$predicted[t2$strata$stratum == "999"]))
  expect_identical(t2$strata_interval, "joint")

  # The footer names the interval each engine draws.
  fake <- tab
  fake$strata_interval <- "effect"
  expect_output(print(fake), "random-effect\\) only")
  fake$strata_interval <- "mixed"
  expect_output(print(fake),
                "given the variance estimates where available, otherwise the stratum effect")
  fake$strata_interval <- NULL
  expect_output(print(fake), "random-effect\\) only")
  fake$strata_interval <- "joint"
  fake$engine <- "brms"
  expect_output(print(fake), "posterior intervals over the fixed effects and the stratum effect")
  expect_false(any(grepl("given the variance estimates", utils::capture.output(print(fake)),
                         fixed = TRUE)))
  fake$strata_crossed <- TRUE
  expect_output(print(fake), "the fixed effects, the dimension effects and the stratum effect")
}))
