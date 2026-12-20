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
# The interval is k'm -/+ z SE. The reference below builds V densely, with the random-
# effect design rebuilt from indicator matrices of the grouping columns; the package
# solves with lme4's sparse factor. On a balanced null model with n rows per stratum,
# the difference of two strata is lambda (ybar_B - ybar_A), lambda = n s_u^2 /
# (n s_u^2 + s^2), with standard error sqrt(2 s_u^2 s^2 / (n s_u^2 + s^2)).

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

# The value of `expr` with its warnings counted and muffled.
mc_warnings <- function(expr) {
  messages <- character()
  value <- withCallingHandlers(expr, warning = function(w) {
    messages <<- c(messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, n = length(messages), messages = messages)
}

# The reference: the contrasts' estimates and covariance matrix from the dense V of a
# Gaussian lmer fit, keeping the random effects of the grouping terms in `keep`.
mc_reference <- function(object, contrasts, keep = "stratum") {
  model <- object$model
  frame <- object$data
  X <- as.matrix(lme4::getME(model, "X"))
  y <- as.numeric(lme4::getME(model, "y"))
  w <- as.numeric(stats::weights(model))
  vc <- as.data.frame(lme4::VarCorr(model))
  vc <- vc[vc$grp != "Residual", , drop = FALSE]
  s2 <- stats::sigma(model)^2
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
                                      which = "null"))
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
  p <- maihda_contrasts(a, K)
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
  pn <- maihda_contrasts(a, K, which = "null", conf_level = 0.9)
  outn <- capture.output(print(pn, digits = 2))
  expect_true(any(grepl("Model: null model | Intervals: 90% pointwise", outn, fixed = TRUE)))
  did_row <- outn[grepl("^ *did ", outn)]
  expect_true(grepl(sprintf("%.2f", pn$estimate[3]), did_row, fixed = TRUE))
  expect_false(grepl(sprintf("%.3f", pn$estimate[3]), did_row, fixed = TRUE))
})
