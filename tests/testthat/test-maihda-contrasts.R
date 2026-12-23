# maihda_contrasts(): linear combinations of the predicted stratum means that
# maihda_table() ranks, with standard errors from the joint uncertainty of the fixed
# and random effects.
#
# A stratum's predicted mean is m_j = sum_i a_ji (x_i'beta + z_i,keep'b), the weighted
# mean over its rows (a_ji = w_i / sum_{i in j} w_i, w the prior weights) of the fixed
# part plus the stratum effect, plus the dimension effects of a crossed-dimensions fit;
# context effects are left out. A contrast k has estimate k'm and variance k' D C D' k,
# with D = [A'X, A'Z_keep] and C the covariance of (beta_hat - beta, b_hat - b) given
# the variance parameters (Henderson 1975):
#   C11 = (X'V^-1 X)^-1, C21 = -G Z'V^-1 X C11, C22 = G - G Z'P Z G,
#   P = V^-1 - V^-1 X C11 X'V^-1, V = Z G Z' + sigma^2 W^-1.
# The interval is k'm -/+ c SE. The reference below builds V densely, with the random-
# effect design rebuilt from indicator matrices of the grouping columns; the package
# solves with lme4's sparse factor. On a balanced null model with n rows per stratum,
# the difference of two strata is lambda (ybar_B - ybar_A), lambda = n s_u^2 /
# (n s_u^2 + s^2), with standard error sqrt(2 s_u^2 s^2 / (n s_u^2 + s^2)).
#
# The multiplier c is the normal quantile for one contrast or interval = "pointwise". A
# set of contrasts shares the point of max_h |Z_h|, Z normal with the contrasts'
# correlation matrix (Hothorn, Bretz and Westfall 2008). With bootstrap = TRUE it is the
# critical value of max_h |k_h'(m* - m(b*))| / SE*_h over draws that take new random
# effects b* and residuals from the fit and refit the model, SE*_h from the refit
# (Chatterjee, Lahiri and Li 2008) and counted as at least half the fit's.

# Evaluate `expr` under a fixed seed and put the caller's RNG state back, so this file
# leaves the random stream the later test files read as it found it (see setup-seed.R).
mc_with_seed <- function(seed, expr) {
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

# Twelve unbalanced strata (5 to 70 rows) of three dimensions, a covariate, prior
# weights, an offset and a context of eight levels.
mc_data <- function() {
  mc_with_seed(20261220, {
    d <- expand.grid(gender = c("f", "m"), race = c("a", "b", "c"), edu = c("lo", "hi"),
                     KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    d <- d[rep(seq_len(nrow(d)), c(60, 8, 45, 12, 70, 5, 30, 15, 50, 9, 40, 20)), ]
    cell <- interaction(d$gender, d$race, d$edu, drop = TRUE)
    d$x <- stats::rnorm(nrow(d))
    d$w <- stats::runif(nrow(d), 0.5, 2)
    d$o <- stats::runif(nrow(d), -1, 1)
    d$ctx <- sample(paste0("k", 1:8), nrow(d), replace = TRUE)
    u <- stats::rnorm(nlevels(cell), 0, 0.7)[cell]
    v <- stats::rnorm(8, 0, 0.6)[as.integer(factor(d$ctx))]
    dims <- c(f = 0, m = 1.2)[d$gender] + c(a = 0, b = -1, c = 1.1)[d$race] +
      c(lo = 0, hi = 0.8)[d$edu]
    d$y <- 1 + 0.5 * d$x + dims + u + v + stats::rnorm(nrow(d))
    rownames(d) <- NULL
    d
  })
}

# The same strata, 30 rows each, with additive dimension effects and no stratum effect:
# the interaction mean square is 0.28 times the residual one, so the adjusted model's
# stratum variance is estimated at zero.
mc_boundary_data <- function() {
  mc_with_seed(18, {
    d <- expand.grid(gender = c("f", "m"), race = c("a", "b", "c"), edu = c("lo", "hi"),
                     rep = 1:30, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    d$y <- c(f = 0, m = 1)[d$gender] + c(a = 0, b = 1, c = -1)[d$race] +
      c(lo = 0, hi = 0.5)[d$edu] + stats::rnorm(nrow(d))
    d
  })
}

# An lmer optimiser for the fixtures whose REML optimum puts a variance on its bound:
# lme4's own, then each variance parameter it leaves within 0.01 of zero put on zero.
# lme4 can stop just short of the bound on another processor or build, so these fits
# are placed on it.
mc_on_bound <- function(fn, par, lower, upper, control) {
  opt <- lme4::nloptwrap(par, fn, lower, upper, control = control)
  theta <- opt$par
  theta[lower == 0 & theta < 0.01] <- 0
  list(par = theta, fval = fn(theta), conv = opt$conv, feval = opt$feval,
       message = opt$message)
}

# The same strata, 20 rows each, with race, education and stratum effects and the
# response centred within gender: the data carry no gender difference, so a
# crossed-dimensions fit puts the gender variance at zero and the others above it.
mc_crossed_boundary_data <- function() {
  mc_with_seed(20261222, {
    d <- expand.grid(gender = c("f", "m"), race = c("a", "b", "c"), edu = c("lo", "hi"),
                     rep = 1:20, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    cell <- interaction(d$gender, d$race, d$edu, drop = TRUE)
    d$y <- c(a = 0, b = -1, c = 1.1)[d$race] + c(lo = 0, hi = 0.8)[d$edu] +
      stats::rnorm(nlevels(cell), 0, 0.6)[cell] + stats::rnorm(nrow(d))
    d$y <- d$y - stats::ave(d$y, d$gender) + mean(d$y)
    d
  })
}

# Contrasts named by the stratum IDs of `object` (a maihda_model), found from the
# dimension values so that they name the same strata in every fit.
mc_contrasts <- function(object) {
  si <- object$strata_info
  id <- function(gender, race, edu) {
    as.character(si$stratum[si$gender == gender & si$race == race & si$edu == edu])
  }
  A <- id("f", "a", "lo")
  B <- id("f", "b", "lo")
  C <- id("m", "a", "lo")
  D <- id("m", "b", "lo")
  list(difference = stats::setNames(c(-1, 1), c(A, B)),
       reversed = stats::setNames(c(1, -1), c(A, B)),
       did = stats::setNames(c(1, -1, -1, 1), c(A, B, C, D)),
       single = stats::setNames(1, id("m", "c", "lo")),
       average = stats::setNames(c(0.5, 0.5), c(id("f", "a", "hi"), id("m", "c", "hi"))),
       mixed = stats::setNames(c(2, -0.5, 1.25),
                               c(id("f", "c", "lo"), id("m", "a", "hi"), id("f", "c", "hi"))))
}

# The value of `expr` with its warnings counted and muffled, and its message() texts in
# `notes`.
mc_warnings <- function(expr) {
  messages <- character()
  notes <- character()
  value <- withCallingHandlers(expr, warning = function(w) {
    messages <<- c(messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  }, message = function(m) {
    notes <<- c(notes, conditionMessage(m))
    invokeRestart("muffleMessage")
  })
  list(value = value, n = length(messages), messages = messages, notes = notes)
}

# The reference: the contrasts' estimates (less the offset's part) and covariance matrix
# from the dense V of a Gaussian lmer fit, keeping the random effects of the grouping
# terms in `keep`. A standard deviation below `tiny` residual ones is taken as zero.
mc_reference <- function(object, contrasts, keep = "stratum", tiny = 0) {
  model <- object$model
  frame <- object$data
  X <- as.matrix(lme4::getME(model, "X"))
  y <- as.numeric(lme4::getME(model, "y")) - as.numeric(lme4::getME(model, "offset"))
  w <- as.numeric(stats::weights(model))
  vc <- as.data.frame(lme4::VarCorr(model))
  vc <- vc[vc$grp != "Residual", , drop = FALSE]
  s2 <- stats::sigma(model)^2
  vc$vcov[sqrt(vc$vcov / s2) < tiny] <- 0
  Zs <- lapply(vc$grp, function(g) stats::model.matrix(~ 0 + factor(frame[[g]])))
  Z <- do.call(cbind, Zs)
  g <- unlist(Map(function(Zg, v) rep(v, ncol(Zg)), Zs, vc$vcov))
  kept <- unlist(Map(function(Zg, grp) rep(grp %in% keep, ncol(Zg)), Zs, vc$grp))
  G <- diag(g, length(g))
  Vi <- solve(Z %*% G %*% t(Z) + diag(s2 / w))
  C11 <- solve(t(X) %*% Vi %*% X)
  beta <- C11 %*% t(X) %*% Vi %*% y
  b <- G %*% t(Z) %*% Vi %*% (y - X %*% beta)
  P <- Vi - Vi %*% X %*% C11 %*% t(X) %*% Vi
  C21 <- -G %*% t(Z) %*% Vi %*% X %*% C11
  C22 <- G - G %*% t(Z) %*% P %*% Z %*% G
  C <- rbind(cbind(C11, t(C21)), cbind(C21, C22))
  key <- as.character(frame$stratum)
  ids <- unique(key)
  A <- vapply(ids, function(j) ifelse(key == j, w, 0) / sum(w[key == j]),
              numeric(length(key)))
  D <- cbind(crossprod(A, X), crossprod(A, Z %*% diag(as.numeric(kept), length(kept))))
  m <- stats::setNames(drop(D %*% rbind(beta, b)), ids)
  K <- t(vapply(contrasts, function(k) {
    r <- stats::setNames(numeric(length(ids)), ids)
    r[names(k)] <- k
    r
  }, numeric(length(ids))))
  list(estimate = drop(K %*% m), vcov = K %*% D %*% C %*% t(D) %*% t(K))
}

# The largest absolute difference of the estimates and of the standard errors, and the
# relative one of the covariance matrix, between maihda_contrasts() and the reference.
mc_gap <- function(p, ref) {
  ref_se <- sqrt(pmax(diag(ref$vcov), 0))[p$contrast]
  c(estimate = max(abs(p$estimate - ref$estimate[p$contrast])),
    se = max(abs(p$std_error - ref_se)),
    se_relative = max(abs(p$std_error - ref_se) / ref_se),
    vcov = max(abs(attr(p, "vcov") - ref$vcov[p$contrast, p$contrast])) /
      max(abs(ref$vcov)))
}

# The point c with P(max |Z_h| <= c) = conf for H differences from one common reference,
# all means independent with equal variances: a one-dimensional integral (Dunnett 1955).
mc_common_reference_point <- function(H, conf) {
  coverage <- function(c) {
    stats::integrate(function(z) {
      (stats::pnorm(z + c * sqrt(2)) - stats::pnorm(z - c * sqrt(2)))^H * stats::dnorm(z)
    }, -10, 10, rel.tol = 1e-10, subdivisions = 500L)$value
  }
  stats::uniroot(function(c) coverage(c) - conf, c(0.5, 8), tol = 1e-9)$root
}

# maihda_contrasts(..., bootstrap = TRUE) under `seed`: its value, its warnings and the
# response and refit of every draw. `refit` stands in for the package's refit helper.
mc_bootstrap <- function(..., seed, refit = maihda_refit_draw) {
  force(refit)
  draws <- list()
  testthat::local_mocked_bindings(maihda_refit_draw = function(model, newresp) {
    fit <- refit(model, newresp)
    draws[[length(draws) + 1L]] <<- list(y = as.numeric(newresp), refit = fit)
    fit
  }, .package = "MAIHDA")
  res <- mc_with_seed(seed, mc_warnings(maihda_contrasts(..., bootstrap = TRUE)))
  c(res, list(draws = draws))
}

# The draws of mc_bootstrap() from the dense reference, draw by contrast: `error`, the
# distance of the refit's prediction from the draw's own true contrasts, and `se`, its
# standard error at the refit's variance parameters; `fit_se`, the fit's standard errors, in
# the same shape. The normals are drawn again under the seed; `y_gap` is the largest
# difference between the responses they give and those the package refitted. `draw_of`
# numbers the draws among those made under the seed, for refits that failed.
mc_bootstrap_reference <- function(object, contrasts, draws, seed, keep = "stratum",
                                   draw_of = seq_along(draws)) {
  model <- object$model
  frame <- object$data
  X <- as.matrix(lme4::getME(model, "X"))
  w <- as.numeric(stats::weights(model))
  sigma <- stats::sigma(model)
  vc <- as.data.frame(lme4::VarCorr(model))
  vc <- vc[vc$grp != "Residual", , drop = FALSE]
  Zs <- lapply(vc$grp, function(g) stats::model.matrix(~ 0 + factor(frame[[g]])))
  term <- rep(vc$grp, vapply(Zs, ncol, integer(1)))
  Z <- do.call(cbind, Zs)
  sd_b <- vc$sdcor[match(term, vc$grp)]
  key <- as.character(frame$stratum)
  ids <- sort(unique(key))
  A <- vapply(ids, function(j) ifelse(key == j, w, 0) / sum(w[key == j]), numeric(nrow(X)))
  K <- t(vapply(contrasts, function(k) {
    r <- stats::setNames(numeric(length(ids)), ids)
    r[names(k)] <- k
    r
  }, numeric(length(ids))))
  fixed <- drop(X %*% lme4::fixef(model))
  offset <- as.numeric(lme4::getME(model, "offset"))
  empty <- matrix(NA_real_, length(draws), length(contrasts))
  fit_se <- sqrt(pmax(diag(mc_reference(object, contrasts, keep)$vcov), 0))
  out <- list(error = empty, se = empty, y_gap = 0,
              fit_se = matrix(fit_se, length(draws), length(contrasts), byrow = TRUE))
  mc_with_seed(seed, for (draw in seq_len(max(draw_of))) {
    b <- sd_b * stats::rnorm(ncol(Z))
    residual <- sigma / sqrt(w) * stats::rnorm(nrow(X))
    i <- match(draw, draw_of)
    if (is.na(i)) next
    y <- offset + fixed + drop(Z %*% b) + residual
    out$y_gap <- max(out$y_gap, abs(y - draws[[i]]$y))
    own <- mc_reference(list(model = draws[[i]]$refit, data = frame), contrasts, keep,
                        tiny = 1e-4)
    truth <- fixed + drop(Z %*% ifelse(term %in% keep, b, 0))
    out$error[i, ] <- abs(own$estimate - drop(K %*% crossprod(A, truth)))
    out$se[i, ] <- sqrt(pmax(diag(own$vcov), 0))
  })
  out
}

# The studentized errors of mc_bootstrap_reference(): a refit's standard error counts as at
# least the share `floor` of the fit's.
mc_studentized <- function(ref, floor = 0.5) {
  ref$error / pmax(ref$se, floor * ref$fit_se)
}

# The critical value of `draws` at `conf`: the r-th largest of n, r = (1 - conf)(n + 1)
# rounded down.
mc_critical <- function(draws, conf) {
  sort(draws, decreasing = TRUE)[floor((1 - conf) * (length(draws) + 1) + 1e-9)]
}

# Twelve strata of 15 rows with additive dimension effects and stratum effects whose mean
# square is 1 / (1 - r) times the residual one, so that the adjusted model's REML estimates
# give every stratum mean the reliability r exactly. At 0.25 about a third of its refits
# put the stratum variance at zero.
mc_weak_data <- function(r = 0.25) {
  mc_with_seed(5, {
    g <- expand.grid(gender = c("f", "m"), race = c("a", "b", "c"), edu = c("lo", "hi"),
                     KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    cell <- rep(seq_len(12L), each = 15L)
    additive <- stats::model.matrix(~ gender + race + edu, g)
    u <- stats::lm.fit(additive, stats::rnorm(12L))$residuals
    u <- u * sqrt(1 / (1 - r) / 15 / (sum(u^2) / (12L - ncol(additive))))
    e <- stats::rnorm(length(cell))
    e <- e - stats::ave(e, cell)
    e <- e / sqrt(sum(e^2) / (length(e) - 12L))
    d <- g[cell, ]
    d$y <- (additive %*% c(1, 0.8, -0.5, 0.6, 0.4) + u)[cell] + e
    rownames(d) <- NULL
    d
  })
}

test_that("a difference of two strata on a balanced null model has its closed form", {
  skip_on_cran()
  d <- mc_with_seed(20261221, {
    d <- expand.grid(g1 = c("a", "b", "c", "d"), g2 = c("p", "q", "r"), rep = 1:25,
                     KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    cell <- interaction(d$g1, d$g2, drop = TRUE)
    d$y <- 2 + stats::rnorm(nlevels(cell), 0, 0.8)[cell] + stats::rnorm(nrow(d), 0, 1.5)
    d
  })
  a <- suppressMessages(maihda(y ~ 1 + (1 | g1:g2), data = d))
  si <- a$model$strata_info
  A <- as.character(si$stratum[si$g1 == "a" & si$g2 == "p"])
  B <- as.character(si$stratum[si$g1 == "c" & si$g2 == "r"])
  res <- mc_warnings(maihda_contrasts(a, list(forward = stats::setNames(c(-1, 1), c(A, B)),
                                              back = stats::setNames(c(1, -1), c(A, B))),
                                      which = "null", interval = "pointwise"))
  expect_identical(res$n, 0L)
  p <- res$value
  vc <- as.data.frame(lme4::VarCorr(a$model$model))
  su2 <- vc$vcov[vc$grp == "stratum"]
  s2 <- vc$vcov[vc$grp == "Residual"]
  n <- 25
  ybar <- tapply(a$model$data$y, as.character(a$model$data$stratum), mean)
  lambda <- n * su2 / (n * su2 + s2)
  se <- sqrt(2 * su2 * s2 / (n * su2 + s2))
  expect_lt(abs(p$estimate[1] - lambda * (ybar[[B]] - ybar[[A]])), 1e-8)
  expect_lt(abs(p$std_error[1] / se - 1), 1e-8)
  expect_lt(abs(p$lower[1] - (p$estimate[1] - stats::qnorm(0.975) * se)), 1e-8)
  expect_lt(abs(p$upper[1] - (p$estimate[1] + stats::qnorm(0.975) * se)), 1e-8)
  # Reversing the weights reverses the sign and keeps the standard error.
  expect_lt(abs(p$estimate[2] + p$estimate[1]), 1e-12)
  expect_lt(abs(p$std_error[2] - p$std_error[1]), 1e-12)
  expect_identical(p$model, c("null", "null"))
  expect_identical(p$method, c("joint Wald", "joint Wald"))
  expect_identical(p$interval, c("pointwise", "pointwise"))
  expect_identical(p$conf_level, c(0.95, 0.95))
})

test_that("contrasts on the null and adjusted models match the mixed-model equations", {
  skip_on_cran()
  d <- mc_data()
  fits <- list(
    unweighted = suppressMessages(maihda(y ~ x + (1 | gender:race:edu), data = d)),
    weighted = suppressMessages(maihda(y ~ x + (1 | gender:race:edu), data = d, weights = w)))
  est <- list()
  for (nm in names(fits)) {
    a <- fits[[nm]]
    K <- mc_contrasts(a$model)
    for (which in c("adjusted", "null")) {
      object <- if (which == "adjusted") a$model_adjusted else a$model
      res <- mc_warnings(maihda_contrasts(a, K, which = which))
      expect_identical(res$n, 0L)
      p <- res$value
      expect_s3_class(p, "maihda_contrasts")
      expect_identical(names(p), c("contrast", "estimate", "std_error", "lower", "upper",
                                   "conf_level", "model", "method", "interval",
                                   "boundary"))
      expect_identical(p$contrast, names(K))
      expect_identical(p$model, rep(which, length(K)))
      expect_false(any(p$boundary))
      expect_identical(attr(p, "boundary_terms"), character())
      gap <- mc_gap(p, mc_reference(object, K))
      expect_lt(gap[["estimate"]], 1e-8)
      expect_lt(gap[["se_relative"]], 1e-8)
      expect_lt(gap[["vcov"]], 1e-8)
      est[[paste(nm, which)]] <- p$estimate
    }
  }
  # The prior weights weight the means.
  expect_gt(max(abs(est[["weighted adjusted"]] - est[["unweighted adjusted"]])), 0.01)
})

test_that("context effects are left out and dimension effects kept, as maihda_table() does", {
  skip_on_cran()
  d <- mc_data()
  ac <- suppressMessages(maihda(y ~ x + (1 | gender:race:edu), data = d, context = "ctx"))
  K <- mc_contrasts(ac$model)
  for (which in c("adjusted", "null")) {
    object <- if (which == "adjusted") ac$model_adjusted else ac$model
    res <- mc_warnings(maihda_contrasts(ac, K, which = which))
    expect_identical(res$n, 0L)
    gap <- mc_gap(res$value, mc_reference(object, K, keep = "stratum"))
    expect_lt(gap[["estimate"]], 1e-8)
    expect_lt(gap[["se_relative"]], 1e-8)
    expect_lt(gap[["vcov"]], 1e-8)
  }
  # Keeping the context effects would move the estimates.
  with_context <- mc_reference(ac$model, K, keep = c("stratum", "ctx"))
  expect_gt(max(abs(with_context$estimate - res$value$estimate)), 0.01)

  cx <- suppressMessages(maihda(y ~ x + (1 | gender:race:edu), data = d,
                                decomposition = "crossed-dimensions"))
  K <- mc_contrasts(cx$model)
  res <- mc_warnings(maihda_contrasts(cx, K))
  expect_identical(res$n, 0L)
  p <- res$value
  expect_identical(p$model, rep("crossed-dimensions", length(K)))
  expect_false(any(p$boundary))
  gap <- mc_gap(p, mc_reference(cx$model, K, keep = c("gender", "race", "edu", "stratum")))
  expect_lt(gap[["estimate"]], 1e-8)
  expect_lt(gap[["se_relative"]], 1e-8)
  expect_lt(gap[["vcov"]], 1e-8)
  # Leaving out the dimension effects would move the estimates; which = "null" has no
  # model to choose on a crossed-dimensions analysis.
  stratum_only <- mc_reference(cx$model, K, keep = "stratum")
  expect_gt(max(abs(stratum_only$estimate - p$estimate)), 0.01)
  expect_identical(maihda_contrasts(cx, K, which = "null")$estimate, p$estimate)
})

test_that("one stratum gives its maihda_table() value and interval, whatever the order", {
  skip_on_cran()
  d <- mc_data()
  a <- suppressMessages(maihda(y ~ x + (1 | gender:race:edu), data = d))
  for (which in c("adjusted", "null")) {
    tab <- maihda_table(a, which = which)$strata
    for (j in c(1L, 6L, 12L)) {
      one <- list(one = stats::setNames(1, as.character(tab$stratum[j])))
      p <- maihda_contrasts(a, one, which = which)
      expect_lt(abs(p$estimate - tab$predicted[j]), 1e-10)
      expect_lt(abs(p$lower - tab$predicted_lower[j]), 1e-10)
      expect_lt(abs(p$upper - tab$predicted_upper[j]), 1e-10)
    }
  }
  K <- mc_contrasts(a$model)
  p <- maihda_contrasts(a, K)
  # Neither the order of the weights in a contrast nor that of the contrasts matters.
  p_rev <- maihda_contrasts(a, lapply(rev(K), rev))
  expect_identical(p_rev$contrast, rev(names(K)))
  expect_lt(max(abs(p_rev$estimate - rev(p$estimate))), 1e-12)
  expect_lt(max(abs(p_rev$std_error - rev(p$std_error))), 1e-12)
  # A stratum a contrast does not name has weight zero.
  W <- attr(p, "weights")
  expect_identical(dim(W), c(length(K), 12L))
  expect_setequal(colnames(W), as.character(a$model_adjusted$strata_info$stratum))
  for (h in names(K)) {
    expect_identical(unname(W[h, names(K[[h]])]), unname(K[[h]]))
    expect_identical(sum(W[h, ] != 0), length(K[[h]]))
  }
  expect_lt(max(abs(diag(attr(p, "vcov")) - p$std_error^2)), 1e-12)
  expect_identical(dimnames(attr(p, "vcov")), list(names(K), names(K)))
  # The level, a single vector and unnamed contrasts.
  p90 <- maihda_contrasts(a, K["difference"], conf_level = 0.9)
  expect_identical(p90$conf_level, 0.9)
  expect_lt(abs(p90$upper - (p90$estimate + stats::qnorm(0.95) * p90$std_error)), 1e-12)
  expect_lt(abs(p90$std_error - p$std_error[p$contrast == "difference"]), 1e-12)
  one <- maihda_contrasts(a, K$difference)
  expect_identical(one$contrast, "contrast_1")
  expect_lt(abs(one$estimate - p$estimate[p$contrast == "difference"]), 1e-12)
  unnamed <- maihda_contrasts(a, list(K$difference, did = K$did))
  expect_identical(unnamed$contrast, c("contrast_1", "did"))
  # Both choices of `which`, in either order, choose the adjusted model, as in
  # maihda_table().
  both <- maihda_contrasts(a, K, which = c("null", "adjusted"))
  expect_identical(both$model, p$model)
  expect_lt(max(abs(both$estimate - p$estimate)), 1e-12)
  # A bare model gives the analysis's numbers.
  pm <- maihda_contrasts(a$model_adjusted, K)
  expect_identical(pm$model, rep("model", length(K)))
  expect_lt(max(abs(pm$estimate - p$estimate)), 1e-12)
  expect_lt(max(abs(pm$std_error - p$std_error)), 1e-12)
})

test_that("the dimension main effects cancel in a difference-in-differences", {
  skip_on_cran()
  d <- mc_data()
  a <- suppressMessages(maihda(y ~ x + (1 | gender:race:edu), data = d))
  did <- mc_contrasts(a$model)$did
  p <- maihda_contrasts(a, list(did = did))
  # On the adjusted model, the difference-in-differences of the stratum effects plus
  # the covariate's coefficient times that of the strata's mean covariate: the
  # intercept and the dimension effects drop out.
  re <- a$summary_adjusted$stratum_estimates
  u <- stats::setNames(re$random_effect, as.character(re$stratum))
  rows <- a$model_adjusted$data
  xbar <- tapply(rows$x, as.character(rows$stratum), mean)
  beta_x <- lme4::fixef(a$model_adjusted$model)[["x"]]
  expected <- sum(did * u[names(did)]) + beta_x * sum(did * xbar[names(did)])
  expect_lt(abs(p$estimate - expected), 1e-10)
})

test_that("a boundary fit is computed, flagged and warned about", {
  skip_on_cran()
  d <- mc_boundary_data()
  a <- suppressMessages(maihda(y ~ (1 | gender:race:edu), data = d,
                               control = lme4::lmerControl(optimizer = mc_on_bound)))
  K <- mc_contrasts(a$model)
  res <- mc_warnings(maihda_contrasts(a, K))
  expect_identical(res$n, 1L)
  expect_true(grepl("variance of stratum is estimated at zero", res$messages, fixed = TRUE))
  expect_true(grepl("difference-in-differences", res$messages, fixed = TRUE))
  p <- res$value
  expect_true(all(p$boundary))
  expect_identical(attr(p, "boundary_terms"), "stratum")
  # The fixed effects cancel in the difference-in-differences and the stratum effects
  # are zero with no uncertainty; a difference across a dimension keeps that
  # dimension's uncertainty.
  expect_lt(abs(p$estimate[p$contrast == "did"]), 1e-10)
  expect_lt(p$std_error[p$contrast == "did"], 1e-8)
  expect_gt(p$std_error[p$contrast == "difference"], 0.05)
  gap <- mc_gap(p, mc_reference(a$model_adjusted, K))
  expect_lt(gap[["estimate"]], 1e-8)
  expect_lt(gap[["se"]], 1e-8)
  out <- capture.output(print(p))
  expect_true(grepl("is estimated at zero (a boundary fit)", paste(out, collapse = " "),
                    fixed = TRUE))
  expect_false(any(grepl("-0.000", out, fixed = TRUE)))
  # The null model is not at the boundary.
  resn <- mc_warnings(maihda_contrasts(a, K, which = "null"))
  expect_identical(resn$n, 0L)
  expect_false(any(resn$value$boundary))
  expect_gt(resn$value$std_error[resn$value$contrast == "did"], 0.1)
})

test_that("a zero variance of a term the means leave out is not flagged", {
  skip_on_cran()
  d <- mc_data()
  # A context grouping with no effect: its variance is estimated at zero (the one-way F
  # of the residuals on it is 0.09), the stratum variance is not.
  d$site <- mc_with_seed(34, sample(paste0("s", 1:6), nrow(d), replace = TRUE))
  a <- suppressMessages(maihda(y ~ x + (1 | gender:race:edu), data = d, context = "site",
                               control = lme4::lmerControl(optimizer = mc_on_bound)))
  expect_identical(maihda_singular_terms_lme4(a$model_adjusted$model), "site")
  res <- mc_warnings(maihda_contrasts(a, mc_contrasts(a$model)))
  expect_identical(res$n, 0L)
  expect_false(any(res$value$boundary))
  expect_identical(attr(res$value, "boundary_terms"), character())
})

test_that("a dimension variance at zero is flagged on a crossed-dimensions fit", {
  skip_on_cran()
  cx <- suppressMessages(maihda(y ~ (1 | gender:race:edu), data = mc_crossed_boundary_data(),
                                decomposition = "crossed-dimensions",
                                control = lme4::lmerControl(optimizer = mc_on_bound)))
  expect_identical(maihda_singular_terms_lme4(cx$model$model), "gender")
  K <- mc_contrasts(cx$model)
  res <- mc_warnings(maihda_contrasts(cx, K))
  expect_identical(res$n, 1L)
  expect_true(grepl("variance of gender is estimated at zero", res$messages, fixed = TRUE))
  # The stratum variance is not at zero, so the note does not say that a contrast
  # loses its uncertainty.
  expect_false(grepl("difference-in-differences", res$messages, fixed = TRUE))
  p <- res$value
  expect_true(all(p$boundary))
  expect_identical(attr(p, "boundary_terms"), "gender")
  expect_gt(min(p$std_error), 0.05)
  # Every contrast keeps its uncertainty and takes part in the set.
  expect_length(unique(attr(p, "multiplier")), 1L)
  expect_gt(attr(p, "multiplier")[[1]], 2.2)
  gap <- mc_gap(p, mc_reference(cx$model, K, keep = c("gender", "race", "edu", "stratum")))
  expect_lt(gap[["estimate"]], 1e-8)
  expect_lt(gap[["se_relative"]], 1e-8)
})

test_that("the boundary note says what follows from a zero stratum variance", {
  dims_only <- maihda_contrasts_boundary_text("gender", "stratum")
  expect_true(grepl("variance of gender is estimated at zero", dims_only, fixed = TRUE))
  expect_false(grepl("difference-in-differences", dims_only, fixed = TRUE))
  with_stratum <- maihda_contrasts_boundary_text(c("gender", "stratum"), "stratum")
  expect_true(grepl("variance of gender, stratum is", with_stratum, fixed = TRUE))
  expect_true(grepl("difference-in-differences", with_stratum, fixed = TRUE))
})

test_that("an offset in either spelling enters the means as maihda_table() reads it", {
  skip_on_cran()
  d <- mc_data()
  af <- suppressMessages(maihda(y ~ x + offset(o) + (1 | gender:race:edu), data = d))
  aa <- suppressMessages(maihda(y ~ x + (1 | gender:race:edu), data = d, offset = o))
  d$y_o <- d$y - d$o
  ar <- suppressMessages(maihda(y_o ~ x + (1 | gender:race:edu), data = d))
  K <- mc_contrasts(af$model)
  expect_identical(mc_contrasts(ar$model), K)
  obar <- tapply(d$o, as.character(af$model$data$stratum), mean)
  shift <- vapply(K, function(k) sum(k * obar[names(k)]), numeric(1))
  expect_gt(max(abs(shift)), 0.05)
  for (which in c("adjusted", "null")) {
    pf <- maihda_contrasts(af, K, which = which)
    pa <- maihda_contrasts(aa, K, which = which)
    pr <- maihda_contrasts(ar, K, which = which)
    expect_lt(max(abs(pa$estimate - pf$estimate)), 1e-8)
    expect_lt(max(abs(pa$std_error / pf$std_error - 1)), 1e-8)
    # The same model as the fit of y - o, with each stratum's mean offset added back.
    expect_lt(max(abs(pf$estimate - (pr$estimate + shift))), 1e-4)
    expect_lt(max(abs(pf$std_error / pr$std_error - 1)), 1e-4)
  }
})

test_that("rows the fit drops for missing values are left out of the means", {
  skip_on_cran()
  d <- mc_data()
  d$x[c(1, 61, 200, 333)] <- NA
  a_na <- suppressMessages(maihda(y ~ x + (1 | gender:race:edu), data = d))
  a_cc <- suppressMessages(maihda(y ~ x + (1 | gender:race:edu), data = d[!is.na(d$x), ]))
  expect_identical(nrow(a_na$model_adjusted$data), nrow(d) - 4L)
  p_na <- maihda_contrasts(a_na, mc_contrasts(a_na$model))
  p_cc <- maihda_contrasts(a_cc, mc_contrasts(a_cc$model))
  expect_lt(max(abs(p_na$estimate - p_cc$estimate)), 1e-7)
  expect_lt(max(abs(p_na$std_error / p_cc$std_error - 1)), 1e-7)
})

test_that("the joint normal multiplier matches its exact values", {
  before <- get(".Random.seed", envir = globalenv())
  # H differences from one common reference: a matrix whose columns have their covariance.
  common <- function(H) rbind(1, diag(H))
  for (H in c(2, 23, 60)) {
    expect_lt(abs(maihda_max_abs_normal_point(common(H), 0.95) -
                    mc_common_reference_point(H, 0.95)), 0.01)
  }
  for (conf in c(0.6, 0.99)) {
    expect_lt(abs(maihda_max_abs_normal_point(common(11), conf) -
                    mc_common_reference_point(11, conf)), 0.01)
  }
  # All pairs of 12 means with equal variances, a matrix of rank 11: the studentized range.
  pairs <- utils::combn(12, 2, function(i) {
    k <- numeric(12)
    k[i] <- c(1, -1)
    k
  })
  all_pairs <- maihda_max_abs_normal_point(pairs, 0.95)
  expect_lt(abs(all_pairs - stats::qtukey(0.95, 12, Inf) / sqrt(2)), 0.01)
  # The columns' scales do not matter, and a change in the last digits changes little.
  expect_lt(abs(maihda_max_abs_normal_point(sweep(pairs, 2L, seq_len(66), "*"), 0.95) -
                  all_pairs), 1e-7)
  nudged <- pairs + 1e-9 * cos(seq_along(pairs))
  expect_lt(abs(maihda_max_abs_normal_point(nudged[, 1:11], 0.95) -
                  maihda_max_abs_normal_point(pairs[, 1:11], 0.95)), 1e-6)
  # Independent contrasts, and one contrast with its own reverse.
  independent <- stats::qnorm(1 - (1 - 0.95^(1 / 8)) / 2)
  expect_lt(abs(maihda_max_abs_normal_point(diag(8), 0.95) - independent), 0.01)
  expect_lte(maihda_max_abs_normal_point(diag(8), 0.95), independent)
  expect_identical(maihda_max_abs_normal_point(rbind(c(1, -1), c(2, -2)), 0.95),
                   stats::qnorm(1 - (1 - 0.95) / 2))
  # No random numbers are used.
  expect_identical(get(".Random.seed", envir = globalenv()), before)
  expect_identical(maihda_first_primes(12), c(2L, 3L, 5L, 7L, 11L, 13L, 17L, 19L, 23L, 29L,
                                              31L, 37L))
  for (n in c(1, 2, 50, 400)) {
    primes <- maihda_first_primes(n)
    expect_length(primes, n)
    expect_false(anyNA(primes))
  }
})

test_that("two or more contrasts have intervals that hold together", {
  skip_on_cran()
  d <- mc_data()
  a <- suppressMessages(maihda(y ~ x + (1 | gender:race:edu), data = d))
  K <- mc_contrasts(a$model)
  ref <- mc_reference(a$model_adjusted, K)
  e <- eigen(ref$vcov, symmetric = TRUE)
  root <- t(e$vectors) * sqrt(pmax(e$values, 0)) # t(root) %*% root is the covariance matrix
  largest <- mc_with_seed(1, {
    z <- matrix(stats::rnorm(6 * 3e5), ncol = 6) %*% root
    do.call(pmax, as.data.frame(abs(sweep(z, 2L, sqrt(diag(ref$vcov)), "/"))))
  })
  for (conf in c(0.95, 0.8)) {
    res <- mc_warnings(maihda_contrasts(a, K, conf_level = conf))
    expect_identical(res$n, 0L)
    p <- res$value
    expect_identical(p$interval, rep("simultaneous", 6L))
    expect_identical(p$method, rep("joint Wald", 6L))
    multiplier <- attr(p, "multiplier")
    expect_identical(names(multiplier), names(K))
    expect_length(unique(multiplier), 1L)
    # The Monte Carlo standard error of this quantile is about 0.003.
    expect_lt(abs(multiplier[[1]] - stats::quantile(largest, conf, names = FALSE)), 0.02)
    half <- unname(multiplier) * p$std_error
    expect_lt(max(abs(p$lower - (p$estimate - half))), 1e-12)
    expect_lt(max(abs(p$upper - (p$estimate + half))), 1e-12)
    # The pointwise intervals differ in the multiplier alone.
    q <- maihda_contrasts(a, K, conf_level = conf, interval = "pointwise")
    expect_identical(q$interval, rep("pointwise", 6L))
    expect_identical(q[c("contrast", "estimate", "std_error", "method", "boundary")],
                     p[c("contrast", "estimate", "std_error", "method", "boundary")])
    expect_lt(max(abs(attr(q, "multiplier") - stats::qnorm(1 - (1 - conf) / 2))), 1e-12)
    expect_true(all(p$lower < q$lower & p$upper > q$upper))
  }
  # The multiplier belongs to the contrasts of one call, whatever their order: a smaller set
  # has a smaller one, a contrast with its reverse that of one contrast, and one contrast is
  # pointwise.
  p <- maihda_contrasts(a, K)
  expect_lt(abs(attr(maihda_contrasts(a, rev(K)), "multiplier")[[1]] -
                  attr(p, "multiplier")[[1]]), 1e-7)
  expect_lt(attr(maihda_contrasts(a, K[c("difference", "did", "single")]), "multiplier")[[1]],
            attr(p, "multiplier")[[1]] - 0.02)
  pair <- maihda_contrasts(a, K[c("difference", "reversed")])
  expect_identical(pair$interval, rep("simultaneous", 2L))
  expect_lt(max(abs(attr(pair, "multiplier") - stats::qnorm(0.975))), 1e-12)
  one <- maihda_contrasts(a, K["did"])
  expect_identical(one$interval, "pointwise")
  expect_identical(one, maihda_contrasts(a, K["did"], interval = "pointwise"))
  for (nm in c("n_boot", "n_boot_ok", "n_boot_singular", "interval_reliable")) {
    expect_null(attr(p, nm))
  }
})

test_that("a contrast without uncertainty takes no part in the set's multiplier", {
  skip_on_cran()
  a <- suppressMessages(maihda(y ~ (1 | gender:race:edu), data = mc_boundary_data(),
                               control = lme4::lmerControl(optimizer = mc_on_bound)))
  K <- mc_contrasts(a$model)
  res <- mc_warnings(maihda_contrasts(a, K))
  expect_identical(res$n, 1L)
  multiplier <- attr(res$value, "multiplier")
  expect_lt(abs(multiplier[["did"]] - stats::qnorm(0.975)), 1e-12)
  rest <- mc_warnings(maihda_contrasts(a, K[names(K) != "did"]))$value
  expect_lt(max(abs(multiplier[names(K) != "did"] - attr(rest, "multiplier"))), 1e-6)
  expect_gt(attr(rest, "multiplier")[[1]], 2.2)
  uncertain <- maihda_contrasts_uncertain(
    a$model_adjusted$model,
    maihda_lme4_stratum_mean_directions(a$model_adjusted,
                                        a$summary_adjusted$stratum_estimates),
    attr(res$value, "weights"), "stratum")
  expect_identical(unname(uncertain), names(K) != "did")
  # The table names the multiplier of the set, not the pointwise one of the difference-in-
  # differences.
  expect_true(grepl(sprintf("the estimate -/+ %.2f standard errors", max(multiplier)),
                    gsub(" +", " ", paste(capture.output(print(res$value)), collapse = " ")),
                    fixed = TRUE))
  # lme4 can stop just short of the bound: a standard deviation of 5e-5 residual ones counts
  # as zero, and the little standard error it leaves does not bring the contrast in.
  just_above <- function(fn, par, lower, upper, control) {
    opt <- mc_on_bound(fn, par, lower, upper, control)
    opt$par[lower == 0 & opt$par == 0] <- 5e-5
    opt$fval <- fn(opt$par)
    opt
  }
  near <- suppressMessages(maihda(y ~ (1 | gender:race:edu), data = mc_boundary_data(),
                                  control = lme4::lmerControl(optimizer = just_above)))
  expect_lt(abs(lme4::getME(near$model_adjusted$model, "theta")[[1]] - 5e-5), 1e-10)
  close <- mc_warnings(maihda_contrasts(near, K))$value
  expect_gt(close$std_error[close$contrast == "did"], 1e-5)
  expect_lt(max(abs(attr(close, "multiplier") - multiplier)), 0.02)
})

test_that("the bootstrap leaves the interval of a contrast without uncertainty alone", {
  skip_on_cran()
  skip_slow_test()
  a <- suppressMessages(maihda(y ~ (1 | gender:race:edu), data = mc_boundary_data(),
                               control = lme4::lmerControl(optimizer = mc_on_bound)))
  K <- mc_contrasts(a$model)
  # lme4's refit() cannot take over an optimiser given as a function: the refits start from
  # a fit without one.
  free <- suppressMessages(lme4::lmer(stats::formula(a$model_adjusted$model),
                                      data = a$model_adjusted$data))
  again <- function(model, newresp) lme4::refit(free, newresp = newresp)
  boot <- mc_bootstrap(a, K, conf_level = 0.6, n_boot = 19, seed = 5, refit = again)
  expect_length(boot$draws, 19L)
  expect_identical(boot$value$method, rep("parametric bootstrap", 6L))
  multiplier <- attr(boot$value, "multiplier")
  expect_lt(abs(multiplier[["did"]] - stats::qnorm(0.8)), 1e-12)
  live <- mc_bootstrap(a, K[names(K) != "did"], conf_level = 0.6, n_boot = 19, seed = 5,
                       refit = again)
  expect_lt(max(abs(multiplier[names(K) != "did"] / attr(live$value, "multiplier") - 1)),
            1e-6)
  expect_gt(multiplier[["single"]], 1)
  # Alone it has nothing to refit for.
  none <- mc_bootstrap(a, K["did"], conf_level = 0.6, n_boot = 19, seed = 5, refit = again)
  expect_length(none$draws, 0L)
  expect_identical(none$value$method, "joint Wald")
  expect_null(attr(none$value, "n_boot"))
})

test_that("the reliability is the strata's average share of signal", {
  skip_on_cran()
  d <- mc_data()
  by_hand <- function(object, contrasts, size) {
    vc <- as.data.frame(lme4::VarCorr(object$model))
    tau2 <- vc$vcov[vc$grp == "stratum"]
    used <- unique(unlist(lapply(contrasts, names)))
    mean(tau2 / (tau2 + vc$vcov[vc$grp == "Residual"] / size[used]))
  }
  rows <- function(object) table(as.character(object$data$stratum))
  a <- suppressMessages(maihda(y ~ x + (1 | gender:race:edu), data = d))
  K <- mc_contrasts(a$model)
  for (which in c("adjusted", "null")) {
    object <- if (which == "adjusted") a$model_adjusted else a$model
    # Only the strata a contrast gives a weight to count.
    for (set in list(K, K["did"], K[c("difference", "single")])) {
      p <- maihda_contrasts(a, set, which = which)
      expect_lt(abs(attr(p, "reliability") - by_hand(object, set, rows(object))), 1e-10)
    }
  }
  zero <- maihda_contrasts(a, list(x = c("1" = 1, "2" = 0)))
  expect_identical(attr(zero, "reliability"),
                   attr(maihda_contrasts(a, list(x = c("1" = 1))), "reliability"))
  # The weights of a stratum's rows stand in for their number, and a crossed-dimensions fit
  # has the interaction's variance.
  aw <- suppressMessages(maihda(y ~ x + (1 | gender:race:edu), data = d, weights = w,
                                context = "ctx"))
  sums <- tapply(stats::weights(aw$model_adjusted$model),
                 as.character(aw$model_adjusted$data$stratum), sum)
  expect_lt(abs(attr(maihda_contrasts(aw, K), "reliability") -
                  by_hand(aw$model_adjusted, K, sums)), 1e-10)
  cx <- suppressMessages(suppressWarnings(
    maihda(y ~ x + (1 | gender:race:edu), data = d, decomposition = "crossed-dimensions")))
  expect_lt(abs(attr(suppressWarnings(maihda_contrasts(cx, K)), "reliability") -
                  by_hand(cx$model, K, rows(cx$model))), 1e-10)
  # A context with more levels than there are strata comes first among lme4's terms.
  area <- seq_len(nrow(d)) %% 20
  d$area <- paste0("a", area)
  d$y <- d$y + cos(area)
  many <- suppressMessages(maihda(y ~ x + (1 | gender:race:edu), data = d,
                                  context = "area"))$model_adjusted
  expect_identical(names(lme4::getME(many$model, "cnms")), c("area", "stratum"))
  expect_lt(abs(attr(maihda_contrasts(many, K), "reliability") -
                  by_hand(many, K, rows(many))), 1e-10)
})

test_that("a set of strata with low reliability gets a message and a printed note", {
  skip_on_cran()
  flat <- function(x) gsub(" +", " ", paste(capture.output(print(x)), collapse = " "))
  told <- paste0("The stratum means in these contrasts have low reliability (0.45 on average), ",
                 "so the intervals are likely too narrow to hold together at 95%. bootstrap = ",
                 "TRUE allows for the uncertainty of the variance estimates.")
  fit <- function(r) {
    suppressMessages(maihda(y ~ (1 | gender:race:edu), data = mc_weak_data(r)))
  }
  a <- fit(0.45)
  K <- mc_contrasts(a$model)
  low <- mc_warnings(maihda_contrasts(a, K))
  expect_lt(abs(attr(low$value, "reliability") - 0.45), 0.02)
  expect_identical(low$n, 0L)
  expect_identical(low$notes, paste0(told, "\n"))
  expect_true(grepl(told, flat(low$value), fixed = TRUE))
  expect_false(grepl("reliability", flat(subset(low$value, estimate > -Inf)), fixed = TRUE))
  expect_true(grepl("hold together at 80%", mc_warnings(
    maihda_contrasts(a, K, conf_level = 0.8))$notes, fixed = TRUE))
  # Not above the limit, for intervals that stand alone, or with the bootstrap.
  b <- fit(0.55)
  high <- mc_warnings(maihda_contrasts(b, K))
  expect_lt(abs(attr(high$value, "reliability") - 0.55), 0.02)
  silent <- list(high, mc_warnings(maihda_contrasts(a, K, interval = "pointwise")),
                 mc_warnings(maihda_contrasts(a, K["difference"])),
                 mc_bootstrap(a, K["difference"], conf_level = 0.6, n_boot = 30, seed = 1),
                 mc_bootstrap(a, K, conf_level = 0.6, n_boot = 30, seed = 1))
  for (res in silent) {
    expect_identical(res$notes, character())
    expect_false(grepl("low reliability", flat(res$value), fixed = TRUE))
  }
  # A stratum variance estimated at zero has its own warning instead.
  z <- suppressMessages(maihda(y ~ (1 | gender:race:edu), data = mc_boundary_data(),
                               control = lme4::lmerControl(optimizer = mc_on_bound)))
  zero <- mc_warnings(maihda_contrasts(z, K))
  expect_identical(attr(zero$value, "reliability"), 0)
  expect_identical(zero$n, 1L)
  expect_identical(zero$notes, character())
})

test_that("the factor of the contrasts gives their covariance", {
  skip_on_cran()
  d <- mc_data()
  a <- suppressMessages(maihda(y ~ x + offset(o) + (1 | gender:race:edu), data = d,
                               context = "ctx", weights = w))
  object <- a$model_adjusted
  model <- object$model
  K <- mc_contrasts(a$model)
  dirs <- maihda_lme4_stratum_mean_directions(object, a$summary_adjusted$stratum_estimates)
  Kd <- t(maihda_contrast_matrix(K, dirs$strata))
  root <- maihda_contrasts_factor(model, dirs$Db %*% Kd, dirs$Dbeta %*% Kd)
  ref <- mc_reference(object, K)
  expect_lt(max(abs(stats::sigma(model)^2 * crossprod(root) - ref$vcov)) /
              max(abs(ref$vcov)), 1e-8)
  expect_identical(length(dirs$b_term), ncol(lme4::getME(model, "Z")))
  expect_identical(as.integer(table(dirs$b_term)[c("ctx", "stratum")]), c(8L, 12L))
})

test_that("the bootstrap multipliers are the critical values of the studentized errors", {
  skip_on_cran()
  skip_slow_test()
  # A covariate, an offset, prior weights and a context at once, on half of the rows.
  d <- mc_data()
  d <- d[seq(1, nrow(d), by = 2), ]
  a <- suppressMessages(maihda(y ~ x + offset(o) + (1 | gender:race:edu), data = d,
                               context = "ctx", weights = w))
  K <- mc_contrasts(a$model)
  B <- 29L
  set <- mc_bootstrap(a, K, conf_level = 0.6, n_boot = B, seed = 71)
  expect_identical(set$n, 0L)
  expect_length(set$draws, B)
  ref <- mc_bootstrap_reference(a$model_adjusted, K, set$draws, seed = 71)
  expect_lt(ref$y_gap, 1e-8)
  studentized <- mc_studentized(ref)
  p <- set$value
  expect_identical(p$method, rep("parametric bootstrap", 6L))
  expect_identical(p$interval, rep("simultaneous", 6L))
  multiplier <- attr(p, "multiplier")
  expect_identical(names(multiplier), names(K))
  expect_length(unique(multiplier), 1L)
  expect_lt(abs(multiplier[[1]] / mc_critical(apply(studentized, 1L, max), 0.6) - 1), 1e-6)
  expect_lt(max(abs(p$upper - (p$estimate + unname(multiplier) * p$std_error))), 1e-12)
  expect_lt(max(abs(p$lower - (p$estimate - unname(multiplier) * p$std_error))), 1e-12)
  singular <- vapply(set$draws, function(x) {
    lme4::getME(x$refit, "theta")[names(lme4::getME(x$refit, "cnms")) == "stratum"] < 1e-4
  }, logical(1))
  expect_identical(attr(p, "n_boot"), B)
  expect_identical(attr(p, "n_boot_ok"), B)
  expect_identical(attr(p, "n_boot_singular"), sum(singular))
  expect_identical(attr(p, "n_boot_nonconverged"), 0L)
  expect_true(attr(p, "interval_reliable"))
  # One multiplier per contrast from the same draws, and one contrast alone.
  each <- mc_bootstrap(a, K, conf_level = 0.6, n_boot = B, interval = "pointwise", seed = 71)
  expect_identical(each$value$interval, rep("pointwise", 6L))
  expect_lt(max(abs(attr(each$value, "multiplier") /
                      apply(studentized, 2L, mc_critical, conf = 0.6) - 1)), 1e-6)
  one <- mc_bootstrap(a, K["did"], conf_level = 0.6, n_boot = B, seed = 71)
  expect_identical(one$value$interval, "pointwise")
  expect_lt(abs(attr(one$value, "multiplier")[[1]] /
                  attr(each$value, "multiplier")[["did"]] - 1), 1e-7)
  # The estimates and standard errors are those without the bootstrap, and the seed
  # reproduces the intervals.
  wald <- maihda_contrasts(a, K, conf_level = 0.6)
  expect_identical(p$estimate, wald$estimate)
  expect_identical(p$std_error, wald$std_error)
  expect_identical(attr(p, "vcov"), attr(wald, "vcov"))
  again <- mc_bootstrap(a, K, conf_level = 0.6, n_boot = B, seed = 71)
  expect_identical(again$value, p)
  other <- mc_bootstrap(a, K, conf_level = 0.6, n_boot = B, seed = 72)
  expect_gt(abs(attr(other$value, "multiplier")[[1]] - multiplier[[1]]), 1e-4)
})

test_that("a refit with only the context variance at zero is not counted as singular", {
  skip_on_cran()
  d <- mc_data()
  d <- d[seq(1, nrow(d), by = 2), ]
  # A context with no effect: most refits put its variance at zero.
  d$site <- mc_with_seed(34, sample(paste0("s", 1:6), nrow(d), replace = TRUE))
  a <- suppressMessages(maihda(y ~ x + (1 | gender:race:edu), data = d, context = "site"))
  res <- mc_bootstrap(a, mc_contrasts(a$model)["difference"], conf_level = 0.6, n_boot = 19,
                      seed = 4)
  at_zero <- function(term) {
    sum(vapply(res$draws, function(x) {
      lme4::getME(x$refit, "theta")[names(lme4::getME(x$refit, "cnms")) == term] < 1e-4
    }, logical(1)))
  }
  expect_gt(at_zero("site"), at_zero("stratum") + 4L)
  expect_identical(attr(res$value, "n_boot_singular"), at_zero("stratum"))
})

test_that("a refit's standard error counts as at least half the fit's", {
  skip_on_cran()
  skip_slow_test()
  a <- suppressMessages(maihda(y ~ (1 | gender:race:edu), data = mc_weak_data()))
  expect_lt(abs(15 * lme4::getME(a$model_adjusted$model, "theta")^2 - 1 / 3), 0.02)
  K <- mc_contrasts(a$model)[c("difference", "did")]
  B <- 49L
  set <- mc_bootstrap(a, K, conf_level = 0.8, n_boot = B, seed = 81)
  singular <- vapply(set$draws, function(x) lme4::getME(x$refit, "theta") < 1e-4, logical(1))
  # More than a fifth of the refits leave the difference-in-differences no standard error:
  # against the refits' own the 80% point of the largest error is infinite.
  expect_gt(sum(singular), 11L)
  ref <- mc_bootstrap_reference(a$model_adjusted, K, set$draws, seed = 81)
  expect_lt(ref$y_gap, 1e-8)
  expect_identical(ref$se < 1e-6 * ref$fit_se, unname(cbind(FALSE, singular)))
  studentized <- mc_studentized(ref)
  p <- set$value
  expect_lt(max(abs(attr(p, "multiplier") /
                      mc_critical(apply(studentized, 1L, max), 0.8) - 1)), 1e-6)
  expect_identical(set$n, 0L)
  expect_identical(attr(p, "n_boot_singular"), sum(singular))
  each <- mc_bootstrap(a, K, conf_level = 0.8, n_boot = B, interval = "pointwise", seed = 81)
  expect_lt(max(abs(attr(each$value, "multiplier") /
                      apply(studentized, 2L, mc_critical, conf = 0.8) - 1)), 1e-6)
  # From the same draws, no contrast's own multiplier is above the set's and a higher level
  # has a larger one.
  expect_true(all(attr(each$value, "multiplier") <= attr(p, "multiplier")))
  higher <- attr(mc_bootstrap(a, K, conf_level = 0.9, n_boot = B, seed = 81)$value,
                 "multiplier")[[1]]
  expect_gt(higher, attr(p, "multiplier")[[1]])
  # Half, and not a little more or less: at 90% the critical value is that of a refit whose
  # own standard error is below it.
  at <- vapply(c(0.45, 0.5, 0.55), function(floor) {
    mc_critical(apply(mc_studentized(ref, floor), 1L, max), 0.9)
  }, numeric(1))
  expect_lt(abs(higher / at[2] - 1), 1e-6)
  expect_true(all(abs(at[c(1, 3)] / at[2] - 1) > 0.03))
  # A covariate whose mean differs between the strata leaves the contrast a little standard
  # error in those refits; against it alone the multiplier would be far larger.
  d <- mc_weak_data()
  d$x <- mc_with_seed(6, stats::rnorm(nrow(d)))
  ax <- suppressMessages(maihda(y ~ x + (1 | gender:race:edu), data = d))
  slight <- mc_bootstrap(ax, K["did"], conf_level = 0.8, n_boot = B, seed = 82)
  ref <- mc_bootstrap_reference(ax$model_adjusted, K["did"], slight$draws, seed = 82)
  floored <- mc_critical(mc_studentized(ref)[, 1L], 0.8)
  expect_lt(abs(attr(slight$value, "multiplier")[["did"]] / floored - 1), 1e-6)
  unfloored <- mc_critical(mc_studentized(ref, 0)[, 1L], 0.8)
  expect_true(is.finite(unfloored))
  expect_gt(unfloored, 1.3 * floored)
})

test_that("the bootstrap of a crossed-dimensions fit keeps the dimension effects", {
  skip_on_cran()
  skip_slow_test()
  cx <- suppressMessages(maihda(y ~ (1 | gender:race:edu), data = mc_crossed_boundary_data(),
                                decomposition = "crossed-dimensions"))
  K <- mc_contrasts(cx$model)[c("difference", "did", "single")]
  res <- mc_bootstrap(cx, K, conf_level = 0.6, n_boot = 29, seed = 91)
  dims <- c("gender", "race", "edu")
  ref <- mc_bootstrap_reference(cx$model, K, res$draws, seed = 91, keep = c(dims, "stratum"))
  expect_lt(ref$y_gap, 1e-8)
  expect_lt(max(abs(attr(res$value, "multiplier") /
                      mc_critical(apply(mc_studentized(ref), 1L, max), 0.6) - 1)), 1e-6)
  # Any variance of the predictions at zero is counted, a dimension's too.
  at_zero <- vapply(res$draws, function(x) {
    zero <- names(lme4::getME(x$refit, "cnms"))[lme4::getME(x$refit, "theta") < 1e-4]
    c(any = length(zero) > 0L, stratum = "stratum" %in% zero)
  }, logical(2))
  expect_gt(sum(at_zero["any", ]), sum(at_zero["stratum", ]))
  expect_identical(attr(res$value, "n_boot_singular"), sum(at_zero["any", ]))
})

test_that("failed and non-converged refits are counted, and too many are refused", {
  skip_on_cran()
  skip_slow_test()
  d <- mc_data()
  a <- suppressMessages(maihda(y ~ x + (1 | gender:race:edu),
                               data = d[seq(1, nrow(d), by = 2), ]))
  K <- mc_contrasts(a$model)
  refit <- maihda_refit_draw
  # Every `every`-th refit fails.
  failing <- function(every) {
    calls <- 0L
    function(model, newresp) {
      calls <<- calls + 1L
      if (calls %% every == 0L) stop("no fit")
      refit(model, newresp)
    }
  }
  some <- mc_bootstrap(a, K, conf_level = 0.6, n_boot = 30, seed = 1, refit = failing(3L))
  expect_identical(attr(some$value, "n_boot"), 30L)
  expect_identical(attr(some$value, "n_boot_ok"), 20L)
  expect_length(some$draws, 20L)
  expect_identical(some$n, 1L)
  expect_true(grepl("10 of 30 eligible contrast bootstrap refits failed (33%)", some$messages,
                    fixed = TRUE))
  # The failed draws are left out, and the others are the draws they would have been.
  ref <- mc_bootstrap_reference(a$model_adjusted, K, some$draws, seed = 1,
                                draw_of = setdiff(1:30, 3 * (1:10)))
  expect_lt(ref$y_gap, 1e-8)
  expect_lt(abs(attr(some$value, "multiplier")[[1]] /
                  mc_critical(apply(mc_studentized(ref), 1L, max), 0.6) - 1), 1e-6)
  few <- mc_bootstrap(a, K, conf_level = 0.6, n_boot = 30, seed = 1, refit = failing(10L))
  expect_identical(attr(few$value, "n_boot_ok"), 27L)
  expect_identical(few$n, 0L)
  expect_error(mc_bootstrap(a, K, conf_level = 0.6, n_boot = 30, seed = 1,
                            refit = failing(1L)),
               "All contrast bootstrap refits failed", fixed = TRUE)
  calls <- 0L
  expect_error(mc_bootstrap(a, K, conf_level = 0.6, n_boot = 30, seed = 1,
                            refit = function(model, newresp) {
                              calls <<- calls + 1L
                              if (calls %% 3L > 0L) stop("no fit")
                              model
                            }),
               "at least 50% must succeed", fixed = TRUE)
  stopped <- mc_bootstrap(a, K, conf_level = 0.6, n_boot = 30, seed = 1,
                          refit = function(model, newresp) {
                            fit <- refit(model, newresp)
                            fit@optinfo$conv$opt <- 5L
                            fit
                          })
  expect_identical(attr(stopped$value, "n_boot_nonconverged"), 30L)
  expect_false(attr(stopped$value, "interval_reliable"))
  expect_identical(stopped$n, 1L)
  expect_true(grepl("30 of 30 contributing contrast bootstrap draw(s) (100%)",
                    stopped$messages, fixed = TRUE))
  printed <- paste(capture.output(print(stopped$value)), collapse = " ")
  expect_true(grepl("30 whose optimiser did not converge", printed, fixed = TRUE))
  expect_true(grepl("treat the intervals as indicative only", printed, fixed = TRUE))
})

test_that("too few draws for the level give unbounded intervals and say so", {
  skip_on_cran()
  d <- mc_data()
  a <- suppressMessages(maihda(y ~ x + (1 | gender:race:edu),
                               data = d[seq(1, nrow(d), by = 2), ]))
  K <- mc_contrasts(a$model)
  res <- mc_bootstrap(a, K, n_boot = 15, seed = 1)
  expect_identical(res$n, 1L)
  expect_true(grepl("n_boot = 15 cannot resolve a 95% contrast interval at all", res$messages,
                    fixed = TRUE))
  expect_identical(res$value$lower, rep(-Inf, 6L))
  expect_identical(res$value$upper, rep(Inf, 6L))
  expect_true(grepl("Too few refits for this confidence level",
                    paste(capture.output(print(res$value)), collapse = " "), fixed = TRUE))
  low <- mc_bootstrap(a, K, conf_level = 0.8, n_boot = 19, seed = 1)
  expect_identical(low$n, 1L)
  expect_true(grepl("puts the 80% contrast interval's critical value at rank 4 of the 19",
                    low$messages, fixed = TRUE))
  expect_true(all(is.finite(low$value$lower)))
  for (bad in list(5, 100.5, NA, "100", c(100, 200))) {
    expect_error(maihda_contrasts(a, K, bootstrap = TRUE, n_boot = bad),
                 "'n_boot' must be a single whole number", fixed = TRUE)
  }
  for (bad in list(NA, "TRUE", 1, c(TRUE, FALSE))) {
    expect_error(maihda_contrasts(a, K, bootstrap = bad), "'bootstrap' must be TRUE or FALSE",
                 fixed = TRUE)
  }
  expect_error(maihda_contrasts(a, K, interval = "both"))
  expect_identical(formals(maihda_contrasts)$n_boot, 1000)
  expect_false(formals(maihda_contrasts)$bootstrap)
})

test_that("contrasts that are not weights named by the fit's stratum IDs are refused", {
  skip_on_cran()
  d <- mc_data()
  a <- suppressMessages(maihda(y ~ x + (1 | gender:race:edu), data = d))
  ok <- list(x = c("1" = 1))
  expect_error(maihda_contrasts(a), "'contrasts' is required", fixed = TRUE)
  expect_error(maihda_contrasts(a, list()), "must be a non-empty list", fixed = TRUE)
  expect_error(maihda_contrasts(a, c(1, -1)), "must be a non-empty list", fixed = TRUE)
  expect_error(maihda_contrasts(a, data.frame(x = 1)), "must be a non-empty list",
               fixed = TRUE)
  expect_error(maihda_contrasts(a, list(x = c("1" = 1), x = c("2" = 1))),
               "Contrast names must be unique; repeated: 'x'", fixed = TRUE)
  expect_error(maihda_contrasts(a, list(x = c("1" = "1"))), "must be a non-empty numeric",
               fixed = TRUE)
  expect_error(maihda_contrasts(a, list(x = numeric(0))), "must be a non-empty numeric",
               fixed = TRUE)
  expect_error(maihda_contrasts(a, list(x = c(1, -1))), "must name every weight",
               fixed = TRUE)
  expect_error(maihda_contrasts(a, list(x = stats::setNames(c(1, -1), c("1", "")))),
               "must name every weight", fixed = TRUE)
  expect_error(maihda_contrasts(a, list(x = c("1" = 1, "1" = -1))),
               "names stratum \"1\" more than once", fixed = TRUE)
  expect_error(maihda_contrasts(a, list(x = c("1" = 1, "2" = NA))),
               "not a finite number", fixed = TRUE)
  expect_error(maihda_contrasts(a, list(x = c("1" = 1, "2" = Inf))),
               "not a finite number", fixed = TRUE)
  expect_error(maihda_contrasts(a, list(x = c("1" = 0, "2" = 0))), "no non-zero weight",
               fixed = TRUE)
  expect_error(maihda_contrasts(a, list(x = c("1" = 1, "99" = -1))),
               "Contrast 'x' names stratum ID \"99\" not in the fitted model", fixed = TRUE)
  expect_error(maihda_contrasts(a, list(x = c("1" = 1, "99" = -1))),
               "'stratum' column of maihda_table(fit)$strata", fixed = TRUE)
  for (bad in list(0, 1, -0.5, NA_real_, c(0.9, 0.95), "0.95")) {
    expect_error(maihda_contrasts(a, ok, conf_level = bad),
                 "'conf_level' must be a single number between 0 and 1", fixed = TRUE)
  }
  expect_error(maihda_contrasts(a, ok, which = "both"))
  expect_error(maihda_contrasts(list(), ok), "'fit' must be a maihda_analysis", fixed = TRUE)
  expect_error(maihda_contrasts(a$summary, ok), "'fit' must be a maihda_analysis",
               fixed = TRUE)
})

test_that("fits other than Gaussian lme4 models with a stratum intercept are refused", {
  skip_on_cran()
  d <- mc_data()
  a <- suppressMessages(maihda(y ~ x + (1 | gender:race:edu), data = d))
  K <- list(x = c("1" = -1, "2" = 1))
  d$yb <- as.integer(d$y > stats::median(d$y))
  ab <- suppressMessages(maihda(yb ~ x + (1 | gender:race:edu), data = d,
                                family = "binomial"))
  for (which in c("adjusted", "null")) {
    expect_error(maihda_contrasts(ab, K, which = which),
                 "supports Gaussian models fitted with lme4; this model has family \"binomial\" with link \"logit\"",
                 fixed = TRUE)
    expect_error(maihda_contrasts(ab, K, which = which, bootstrap = TRUE),
                 "supports Gaussian models fitted with lme4", fixed = TRUE)
  }
  for (engine in c("brms", "wemix", "ordinal")) {
    mock <- a$model_adjusted
    mock$engine <- engine
    expect_error(maihda_contrasts(mock, K), sprintf("fitted with engine = \"%s\"", engine),
                 fixed = TRUE)
    mock_analysis <- a
    mock_analysis$model$engine <- engine
    expect_error(maihda_contrasts(mock_analysis, K, which = "null"),
                 sprintf("fitted with engine = \"%s\"", engine), fixed = TRUE)
  }
  growth <- a$model_adjusted
  growth$longitudinal_info <- list(time = "wave")
  expect_error(maihda_contrasts(growth, K), "not growth (longitudinal) models", fixed = TRUE)
  slope <- a$model
  slope$model <- suppressMessages(suppressWarnings(
    lme4::lmer(y ~ x + (1 + x | stratum), data = slope$data)))
  expect_error(maihda_contrasts(slope, K), "have a random intercept only", fixed = TRUE)
  split <- a$model
  split$model <- suppressMessages(suppressWarnings(
    lme4::lmer(y ~ x + (1 | stratum) + (0 + x | stratum), data = split$data)))
  expect_error(maihda_contrasts(split, K), "have a random intercept only", fixed = TRUE)
  none <- a$model
  none$model <- suppressMessages(suppressWarnings(
    lme4::lmer(y ~ x + (1 | gender), data = cbind(none$data, gender = d$gender))))
  expect_error(maihda_contrasts(none, K), "('stratum'); this model has none", fixed = TRUE)
})

test_that("a growth analysis is refused from both entry points", {
  skip_on_cran()
  skip_slow_test()
  lg <- suppressMessages(suppressWarnings(maihda(
    wellbeing ~ wave + (1 | gender:ethnicity:education),
    data = maihda_long_data, id = "id", time = "wave", decomposition = "longitudinal")))
  K <- list(x = c("1" = 1))
  expect_error(maihda_contrasts(lg, K), "not growth (longitudinal) models", fixed = TRUE)
  expect_error(maihda_contrasts(lg, K, which = "null"), "not growth (longitudinal) models",
               fixed = TRUE)
  expect_error(maihda_contrasts(lg$model, K), "not growth (longitudinal) models",
               fixed = TRUE)
})

test_that("print() shows the contrasts, the model and how the intervals were made", {
  skip_on_cran()
  d <- mc_data()
  a <- suppressMessages(maihda(y ~ x + (1 | gender:race:edu), data = d))
  K <- mc_contrasts(a$model)
  p <- maihda_contrasts(a, K, interval = "pointwise")
  out <- capture.output(shown <- withVisible(print(p)))
  expect_false(shown$visible)
  expect_identical(shown$value, p)
  expect_true(grepl("Contrasts of predicted stratum means", out[1], fixed = TRUE))
  expect_true(any(grepl("Model: adjusted model | Intervals: 95% pointwise", out,
                        fixed = TRUE)))
  did_row <- out[grepl("^ *did ", out)]
  expect_length(did_row, 1L)
  for (v in c(p$estimate[3], p$std_error[3], p$lower[3], p$upper[3])) {
    expect_true(grepl(sprintf("%.3f", v), did_row, fixed = TRUE))
  }
  for (h in names(K)) {
    expect_true(any(grepl(paste0("^ *", h, " "), out)))
  }
  expect_true(grepl("taking the variance estimates as known", paste(out, collapse = " "),
                    fixed = TRUE))
  expect_false(any(grepl("boundary", out, fixed = TRUE)))
  # A value that rounds to zero prints without a sign.
  tiny <- p
  tiny$estimate[1] <- -1e-13
  tiny$lower[1] <- -1e-12
  out_tiny <- capture.output(print(tiny))
  expect_false(any(grepl("-0.000", out_tiny, fixed = TRUE)))
  expect_true(any(grepl("[0.000, ", out_tiny, fixed = TRUE)))
  pn <- maihda_contrasts(a, K, which = "null", conf_level = 0.9, interval = "pointwise")
  outn <- capture.output(print(pn, digits = 2))
  expect_true(any(grepl("Model: null model | Intervals: 90% pointwise", outn, fixed = TRUE)))
  did_row <- outn[grepl("^ *did ", outn)]
  expect_true(grepl(sprintf("%.2f", pn$estimate[3]), did_row, fixed = TRUE))
  expect_false(grepl(sprintf("%.3f", pn$estimate[3]), did_row, fixed = TRUE))
})

test_that("print() says which contrasts were adjusted together and by how much", {
  skip_on_cran()
  d <- mc_data()
  a <- suppressMessages(maihda(y ~ x + (1 | gender:race:edu), data = d))
  p <- maihda_contrasts(a, mc_contrasts(a$model))
  flat <- function(x) gsub(" +", " ", paste(capture.output(print(x)), collapse = " "))
  out <- flat(p)
  expect_true(grepl("Model: adjusted model | Intervals: 95% simultaneous, 6 contrasts", out,
                    fixed = TRUE))
  told <- sprintf(paste0("The 6 contrasts are adjusted together: each interval is the estimate ",
                         "-/+ %.2f standard errors, so that all of them hold at once with 95%% ",
                         "confidence. Contrasts from another call are a separate set."),
                  attr(p, "multiplier")[[1]])
  expect_true(grepl(told, out, fixed = TRUE))
  expect_true(grepl("taking the variance estimates as known", out, fixed = TRUE))
  # Some rows of the table still belong to the set of six.
  expect_true(grepl("95% simultaneous, 6 contrasts", flat(p[1:2, ]), fixed = TRUE))
  expect_true(grepl("hold at once with 90% confidence", fixed = TRUE,
                    flat(maihda_contrasts(a, mc_contrasts(a$model), conf_level = 0.9))))
  # subset() drops the attributes: the table prints without the numbers they hold.
  bare <- flat(subset(p, estimate > 0))
  expect_true(grepl("Intervals: 95% simultaneous Contrast", bare, fixed = TRUE))
  expect_false(grepl("adjusted together", bare, fixed = TRUE))
  expect_true(grepl("as known. Contrasts from another call are a separate set.", bare,
                    fixed = TRUE))
  # A bootstrap set, and one multiplier per contrast.
  b <- p
  b$method <- "parametric bootstrap"
  attr(b, "n_boot") <- 1000L
  attr(b, "n_boot_ok") <- 998L
  attr(b, "n_boot_singular") <- 12L
  attr(b, "n_boot_nonconverged") <- 0L
  attr(b, "interval_reliable") <- TRUE
  out <- flat(b)
  expect_true(grepl(paste0("Parametric-bootstrap intervals from 1000 refits (998 successful, 12 ",
                           "with a random-effect variance of the predictions estimated at zero). ",
                           "The 6 contrasts"),
                    out, fixed = TRUE))
  expect_false(grepl("as known|converge", out))
  b$interval <- "pointwise"
  attr(b, "multiplier") <- stats::setNames(c(2, 2.1, 2.5, 2, 2, 2.2), p$contrast)
  b$lower <- b$estimate - attr(b, "multiplier") * b$std_error
  b$upper <- b$estimate + attr(b, "multiplier") * b$std_error
  expect_true(grepl(paste0("Each interval is the estimate -/+ 2.00 to 2.50 standard errors, ",
                           "with a multiplier of its own for each contrast."), flat(b),
                    fixed = TRUE))
  expect_true(grepl("Parametric-bootstrap intervals.", flat(subset(b, estimate > 0)),
                    fixed = TRUE))
})

test_that("a table put together from several calls prints without one call's numbers", {
  skip_on_cran()
  a <- suppressMessages(maihda(y ~ x + (1 | gender:race:edu), data = mc_data()))
  K <- mc_contrasts(a$model)
  flat <- function(x) gsub(" +", " ", paste(capture.output(print(x)), collapse = " "))
  one <- maihda_contrasts(a, K[1:4])
  # rbind() keeps the attributes of its first table.
  both <- flat(rbind(one, maihda_contrasts(a, K[5:6])))
  expect_true(grepl("Intervals: 95% simultaneous Contrast", both, fixed = TRUE))
  expect_false(grepl("adjusted together", both, fixed = TRUE))
  expect_true(grepl("Contrasts from another call are a separate set.", both, fixed = TRUE))
  # The same contrasts of another model at another level, together and alone.
  other <- maihda_contrasts(a, K[1:4], which = "null", conf_level = 0.9)
  stacked <- rbind(one, other)
  expect_true(grepl("Model: adjusted model, null model | Intervals: 95, 90% simultaneous Con",
                    flat(stacked), fixed = TRUE))
  expect_false(grepl("adjusted together", flat(stacked[5:8, ]), fixed = TRUE))
  expect_true(grepl("The 4 contrasts are adjusted together", flat(stacked[1:4, ]),
                    fixed = TRUE))
  expect_false(grepl("adjusted together", flat(rbind(one, one)), fixed = TRUE))
  capture.output(returned <- print(stacked))
  expect_identical(returned, stacked)
  # Pointwise intervals of a bootstrap under the rows of a call without one.
  drawn <- maihda_contrasts(a, K[5:6], interval = "pointwise")
  drawn$method <- "parametric bootstrap"
  mixed <- flat(rbind(one, drawn))
  expect_true(grepl("Intervals: 95% simultaneous, pointwise Contrast", mixed, fixed = TRUE))
  expect_true(grepl("as known. Parametric-bootstrap intervals. Contrasts from another call",
                    mixed, fixed = TRUE))
  # Some columns, or no rows, print as the data frame they are.
  plain <- as.data.frame(one)
  part <- one[, c("contrast", "estimate")]
  out <- capture.output(shown <- withVisible(print(part)))
  expect_identical(out, capture.output(print(plain[, c("contrast", "estimate")])))
  expect_false(shown$visible)
  expect_identical(shown$value, part)
  expect_identical(capture.output(print(one[0, ])), capture.output(print(plain[0, ])))
})
