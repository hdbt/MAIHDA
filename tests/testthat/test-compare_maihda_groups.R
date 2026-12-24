test_that("compare_maihda_groups VPC matches a manual per-subset fit (shared strata)", {
  skip_on_cran()
  set.seed(3001)
  n <- 480
  d <- data.frame(
    country = rep(c("A", "B", "C"), length.out = n),
    gender = sample(c("F", "M"), n, replace = TRUE),
    race = sample(c("X", "Y"), n, replace = TRUE),
    age = rnorm(n)
  )
  strata_key <- interaction(d$gender, d$race, drop = TRUE)
  # Country-specific between-stratum signal so VPCs differ across groups
  u_a <- rnorm(nlevels(strata_key), sd = 1.2)[strata_key]
  u_b <- rnorm(nlevels(strata_key), sd = 0.3)[strata_key]
  base_u <- ifelse(d$country == "A", u_a, u_b)
  d$y <- 1 + 0.4 * d$age + base_u + rnorm(n, sd = 0.5)

  cmp <- compare_maihda_groups(y ~ age + (1 | gender:race), data = d, group = "country")

  expect_s3_class(cmp, "maihda_group_comparison")
  expect_setequal(cmp$group, c("A", "B", "C"))
  expect_true(all(cmp$status == "ok"))

  # Manual anchor: build shared strata once, subset, re-attach attrs, fit.
  strata <- make_strata(d, vars = c("gender", "race"))
  dd <- strata$data
  attr_names <- c("strata_info", "strata_vars", "strata_sep", "strata_autobin_info")

  for (g in c("A", "B", "C")) {
    sub <- dd[dd$country == g, , drop = FALSE]
    for (a in attr_names) attr(sub, a) <- attr(dd, a)
    manual <- fit_maihda(y ~ age + (1 | stratum), data = sub)
    manual_vpc <- summary(manual)$vpc$estimate
    expect_equal(cmp$vpc[cmp$group == g], manual_vpc, tolerance = 1e-8)
  }
})

test_that("compare_maihda_groups reports variance components and strata counts", {
  set.seed(3002)
  n <- 300
  d <- data.frame(
    region = rep(c("North", "South"), each = n / 2),
    gender = sample(c("F", "M"), n, replace = TRUE),
    race = sample(c("X", "Y"), n, replace = TRUE),
    age = rnorm(n)
  )
  strata_key <- interaction(d$gender, d$race, drop = TRUE)
  d$y <- 2 + 0.3 * d$age + rnorm(nlevels(strata_key), sd = 0.7)[strata_key] +
    rnorm(n, sd = 0.4)

  cmp <- compare_maihda_groups(y ~ age + (1 | gender:race), data = d, group = "region")

  expect_true(all(c("group", "n", "n_strata", "vpc", "var_between",
                    "var_residual", "status") %in% names(cmp)))
  # Full crossing of 2x2 is present in both regions
  expect_true(all(cmp$n_strata == 4))
  # VPC equals between / (between + residual) for a single random intercept model
  manual_vpc <- cmp$var_between / (cmp$var_between + cmp$var_residual)
  expect_equal(cmp$vpc, manual_vpc, tolerance = 1e-8)
})

test_that("compare_maihda_groups skips groups below min_group_n with a warning", {
  set.seed(3003)
  big <- data.frame(
    grp = "big",
    gender = sample(c("F", "M"), 200, replace = TRUE),
    race = sample(c("X", "Y"), 200, replace = TRUE),
    age = rnorm(200)
  )
  small <- data.frame(
    grp = "small",
    gender = sample(c("F", "M"), 8, replace = TRUE),
    race = sample(c("X", "Y"), 8, replace = TRUE),
    age = rnorm(8)
  )
  d <- rbind(big, small)
  sk <- interaction(d$gender, d$race, drop = TRUE)
  d$y <- 1 + 0.3 * d$age + rnorm(nlevels(sk), sd = 0.6)[sk] + rnorm(nrow(d), sd = 0.4)

  expect_warning(
    cmp <- compare_maihda_groups(y ~ age + (1 | gender:race), data = d,
                                 group = "grp", min_group_n = 30),
    "min_group_n"
  )
  expect_true(is.na(cmp$vpc[cmp$group == "small"]))
  expect_match(cmp$status[cmp$group == "small"], "skipped")
  expect_true(cmp$status[cmp$group == "big"] == "ok")
})

test_that("compare_maihda_groups reports VPC 0 (not an error) for a singular group", {
  set.seed(3004)
  n <- 240
  d <- data.frame(
    grp = rep(c("signal", "flat"), each = n / 2),
    gender = sample(c("F", "M"), n, replace = TRUE),
    race = sample(c("X", "Y"), n, replace = TRUE),
    age = rnorm(n)
  )
  sk <- interaction(d$gender, d$race, drop = TRUE)
  signal_u <- rnorm(nlevels(sk), sd = 1.0)[sk]
  # "flat" group has no between-stratum variance -> singular fit -> VPC 0
  d$y <- ifelse(
    d$grp == "signal",
    1 + 0.3 * d$age + signal_u + rnorm(n, sd = 0.4),
    1 + 0.3 * d$age + rnorm(n, sd = 0.4)
  )

  cmp <- suppressWarnings(
    compare_maihda_groups(y ~ age + (1 | gender:race), data = d, group = "grp")
  )
  expect_true(all(is.finite(cmp$vpc)))
  expect_equal(cmp$vpc[cmp$group == "flat"], 0, tolerance = 1e-6)
  expect_true(cmp$vpc[cmp$group == "signal"] > cmp$vpc[cmp$group == "flat"])
})

test_that("compare_maihda_groups warns and names groups with a singular fit", {
  skip_on_cran()
  # "flat" carries the identical response pattern in every stratum -> zero
  # between-stratum variance -> a deterministically singular fit; "signal" has
  # real between-stratum variance and must NOT be named in the warning.
  flat <- data.frame(
    grp = "flat",
    gender = rep(c("F", "M"), each = 20),
    race   = rep(rep(c("X", "Y"), each = 10), 2),
    y = rep(c(-2, -1, 0, 1, 2), times = 8)
  )
  set.seed(3105)
  signal <- data.frame(
    grp = "signal",
    gender = sample(c("F", "M"), 200, replace = TRUE),
    race = sample(c("X", "Y"), 200, replace = TRUE)
  )
  sk <- interaction(signal$gender, signal$race, drop = TRUE)
  signal$y <- rnorm(nlevels(sk), sd = 1.0)[sk] + rnorm(200, sd = 0.4)
  d <- rbind(flat, signal)

  w <- testthat::capture_warnings(
    cmp <- compare_maihda_groups(y ~ 1 + (1 | gender:race), data = d, group = "grp")
  )
  fit_warn <- w[grepl("fit problems", w, fixed = TRUE)]
  expect_length(fit_warn, 1)
  expect_match(fit_warn, "singular fit: flat")
  # The non-singular group must not be named in the diagnostics warning.
  expect_false(grepl("signal", fit_warn))
  # The fit still completed, so status stays "ok"; the warning is the signal.
  expect_equal(cmp$status[cmp$group == "flat"], "ok")
  expect_equal(cmp$status[cmp$group == "signal"], "ok")
})

test_that("compare_maihda_groups skips a group with one analytic stratum (two raw)", {
  set.seed(2302)
  N <- 200
  d <- data.frame(
    grp = rep(c("A", "B"), each = N / 2),
    gender = sample(c("F", "M"), N, replace = TRUE),
    ses = sample(c("lo", "hi"), N, replace = TRUE)
  )
  sk <- interaction(d$gender, d$ses, drop = TRUE)
  d$y <- rnorm(nlevels(sk), sd = 0.6)[sk] + rnorm(N, sd = 0.4)
  # Group B has two raw strata (F.lo, F.hi), but every F.hi outcome is missing, so
  # only one stratum survives into the analytic frame. The pre-fit guard must skip
  # it as VPC-undefined rather than letting lme4 fail with "grouping factors must
  # have > 1 sampled level".
  bF <- d$grp == "B"
  d$gender[bF] <- "F"
  d$y[bF & d$ses == "hi"] <- NA_real_

  cmp <- suppressWarnings(
    compare_maihda_groups(y ~ 1 + (1 | gender:ses), data = d, group = "grp",
                          min_group_n = 5)
  )
  expect_equal(cmp$n_strata[cmp$group == "B"], 1L)
  expect_match(cmp$status[cmp$group == "B"], "skipped")
  expect_match(cmp$status[cmp$group == "B"], "VPC undefined")
  expect_true(is.na(cmp$vpc[cmp$group == "B"]))
})

test_that("compare_maihda_groups accepts a data-column weights argument", {
  set.seed(4201)
  n <- 320
  d <- data.frame(
    grp = rep(c("A", "B"), each = n / 2),
    gender = sample(c("F", "M"), n, replace = TRUE),
    ses = sample(c("lo", "hi"), n, replace = TRUE)
  )
  sk <- interaction(d$gender, d$ses, drop = TRUE)
  d$y <- rnorm(nlevels(sk), sd = 0.7)[sk] + rnorm(n, sd = 0.4)
  d$wcol <- runif(n, 0.5, 1.5)

  cmp <- suppressWarnings(
    compare_maihda_groups(y ~ 1 + (1 | gender:ses), data = d, group = "grp",
                          min_group_n = 5, weights = wcol)
  )
  expect_true(all(cmp$status == "ok"))
})

test_that("compare_maihda_groups accepts a family function as well as a string/object", {
  skip_on_cran()
  set.seed(4202)
  n <- 320
  d <- data.frame(
    grp = rep(c("A", "B"), each = n / 2),
    gender = sample(c("F", "M"), n, replace = TRUE),
    ses = sample(c("lo", "hi"), n, replace = TRUE)
  )
  sk <- interaction(d$gender, d$ses, drop = TRUE)
  d$y <- rnorm(nlevels(sk), sd = 0.7)[sk] + rnorm(n, sd = 0.4)

  run <- function(fam) {
    compare_maihda_groups(y ~ 1 + (1 | gender:ses), data = d, group = "grp",
                          min_group_n = 5, family = fam)
  }
  # As documented ("As in fit_maihda"), a name, a family object, and a bare family
  # function are all accepted. The bare function previously crashed when recording
  # the family attribute ("object of type 'closure' is not subsettable").
  cmp_str  <- run("gaussian")
  cmp_obj  <- run(stats::gaussian())
  cmp_fun  <- run(stats::gaussian)            # regression: must not error

  expect_equal(attr(cmp_str, "family"), "gaussian")
  expect_equal(attr(cmp_obj, "family"), "gaussian")
  expect_equal(attr(cmp_fun, "family"), "gaussian")
  # The three forms describe the same model, so the VPCs must coincide.
  expect_equal(cmp_fun$vpc, cmp_str$vpc, tolerance = 1e-10)
  expect_equal(cmp_obj$vpc, cmp_str$vpc, tolerance = 1e-10)
})

test_that("compare_maihda_groups applies an external weights vector per group", {
  skip_on_cran()
  set.seed(4202)
  n <- 320
  d <- data.frame(
    grp = rep(c("A", "B"), each = n / 2),
    gender = sample(c("F", "M"), n, replace = TRUE),
    ses = sample(c("lo", "hi"), n, replace = TRUE)
  )
  sk <- interaction(d$gender, d$ses, drop = TRUE)
  d$y <- rnorm(nlevels(sk), sd = 0.7)[sk] + rnorm(n, sd = 0.4)
  w_ext <- runif(n, 0.5, 1.5)   # external vector, NOT a column of d

  # External weights used to fail every group with a length mismatch.
  cmp_ext <- suppressWarnings(
    compare_maihda_groups(y ~ 1 + (1 | gender:ses), data = d, group = "grp",
                          min_group_n = 5, weights = w_ext)
  )
  expect_true(all(cmp_ext$status == "ok"))

  # The external vector must be applied exactly like the same weights as a column.
  d$wcol <- w_ext
  cmp_col <- suppressWarnings(
    compare_maihda_groups(y ~ 1 + (1 | gender:ses), data = d, group = "grp",
                          min_group_n = 5, weights = wcol)
  )
  expect_equal(cmp_ext$vpc, cmp_col$vpc, tolerance = 1e-8)
  expect_equal(cmp_ext$var_residual, cmp_col$var_residual, tolerance = 1e-8)
})

test_that("compare_maihda_groups slices an external subset to each group's rows", {
  set.seed(4203)
  n <- 240
  d <- data.frame(
    grp = rep(c("A", "B"), each = n / 2),
    gender = sample(c("F", "M"), n, replace = TRUE),
    ses = sample(c("lo", "hi"), n, replace = TRUE)
  )
  sk <- interaction(d$gender, d$ses, drop = TRUE)
  d$y <- rnorm(nlevels(sk), sd = 0.7)[sk] + rnorm(n, sd = 0.4)

  # Non-uniform external subset: keep 80 of group A (rows 1:80) and 30 of group B
  # (rows 121:150). A naive recycle of the full vector onto each group would fit
  # the wrong rows for group B.
  keep_ext <- rep(FALSE, n)
  keep_ext[1:80] <- TRUE
  keep_ext[121:150] <- TRUE

  cmp <- suppressWarnings(
    compare_maihda_groups(y ~ 1 + (1 | gender:ses), data = d, group = "grp",
                          min_group_n = 5, subset = keep_ext)
  )
  expect_equal(cmp$n[cmp$group == "A"], 80L)
  expect_equal(cmp$n[cmp$group == "B"], 30L)
})

test_that("compare_maihda_groups warns when groups have different populated strata", {
  set.seed(2116)
  N <- 400
  g <- data.frame(
    grp = rep(c("A", "B"), each = N / 2),
    gender = sample(c("F", "M"), N, replace = TRUE),
    ses = sample(c("lo", "hi"), N, replace = TRUE)
  )
  # Group B contains only gender == "F", so it populates 2 of the 4 shared strata.
  g$gender[g$grp == "B"] <- "F"
  sk <- interaction(g$gender, g$ses, drop = TRUE)
  g$y <- rnorm(nlevels(sk), sd = 0.6)[sk] + rnorm(N, sd = 0.4)

  w <- testthat::capture_warnings(
    compare_maihda_groups(y ~ 1 + (1 | gender:ses), data = g, group = "grp",
                          min_group_n = 5)
  )
  expect_true(any(grepl("different populated strata", w)))
})

test_that("compare_maihda_groups skips a group whose analytic sample is below min_group_n", {
  set.seed(3111)
  N <- 200
  d <- data.frame(
    grp    = rep(c("ok", "tiny"), each = N / 2),
    gender = sample(c("F", "M"), N, replace = TRUE),
    ses    = sample(c("lo", "hi"), N, replace = TRUE),
    y      = rnorm(N)
  )
  # 'tiny' has 100 raw rows but only 8 non-missing outcomes -> 8 analytic rows.
  tiny_rows <- which(d$grp == "tiny")
  d$y[tiny_rows[seq_len(length(tiny_rows) - 8)]] <- NA_real_

  cmp <- suppressWarnings(
    compare_maihda_groups(y ~ 1 + (1 | gender:ses), data = d, group = "grp",
                          min_group_n = 30)
  )
  # Guard is on the analytic sample, so 'tiny' is skipped despite 100 raw rows.
  expect_match(cmp$status[cmp$group == "tiny"], "skipped")
  expect_true(is.na(cmp$vpc[cmp$group == "tiny"]))
  expect_equal(cmp$n[cmp$group == "tiny"], 8L)
  expect_equal(cmp$status[cmp$group == "ok"], "ok")
})

test_that("compare_maihda_groups reports the analytic n after NA handling", {
  set.seed(3011)
  n <- 160
  d <- data.frame(
    grp = rep(c("A", "B"), each = n / 2),
    gender = sample(c("F", "M"), n, replace = TRUE),
    race = sample(c("X", "Y"), n, replace = TRUE),
    x = rnorm(n)
  )
  sk <- interaction(d$gender, d$race, drop = TRUE)
  d$y <- 1 + 0.3 * d$x + rnorm(nlevels(sk), sd = 0.7)[sk] + rnorm(n, sd = 0.4)
  # Drop 30 covariate values in group A: 80 raw rows -> 50 analytic rows.
  d$x[which(d$grp == "A")[1:30]] <- NA_real_

  cmp <- compare_maihda_groups(y ~ x + (1 | gender:race), data = d, group = "grp")
  expect_equal(cmp$n[cmp$group == "A"], 50L)   # analytic, not the raw 80
  expect_equal(cmp$n[cmp$group == "B"], 80L)
})

test_that("compare_maihda_groups bootstrap returns ordered per-group CIs", {
  skip_on_cran()
  set.seed(3005)
  n <- 300
  d <- data.frame(
    country = rep(c("A", "B"), each = n / 2),
    gender = sample(c("F", "M"), n, replace = TRUE),
    race = sample(c("X", "Y"), n, replace = TRUE),
    age = rnorm(n)
  )
  sk <- interaction(d$gender, d$race, drop = TRUE)
  d$y <- 1 + 0.3 * d$age + rnorm(nlevels(sk), sd = 0.8)[sk] + rnorm(n, sd = 0.4)

  cmp <- suppressWarnings(
    compare_maihda_groups(y ~ age + (1 | gender:race), data = d, group = "country",
                          bootstrap = TRUE, n_boot = 25)
  )
  expect_true(all(c("ci_lower", "ci_upper") %in% names(cmp)))
  ok <- cmp$status == "ok"
  # Percentile bootstrap intervals are well-ordered and finite, but need not contain
  # the per-group point VPC (skewed/small-sample bootstrap distributions), so assert
  # ordering and finiteness rather than containment.
  expect_true(all(is.finite(cmp$ci_lower[ok])) && all(is.finite(cmp$ci_upper[ok])))
  expect_true(all(cmp$ci_lower[ok] <= cmp$ci_upper[ok]))
})

test_that("compare_maihda_groups works with a precomputed stratum column", {
  set.seed(3006)
  n <- 260
  d <- data.frame(
    country = rep(c("A", "B"), each = n / 2),
    gender = sample(c("F", "M"), n, replace = TRUE),
    race = sample(c("X", "Y"), n, replace = TRUE),
    age = rnorm(n)
  )
  sk <- interaction(d$gender, d$race, drop = TRUE)
  d$y <- 1 + 0.3 * d$age + rnorm(nlevels(sk), sd = 0.7)[sk] + rnorm(n, sd = 0.4)

  strata <- make_strata(d, vars = c("gender", "race"))
  cmp <- compare_maihda_groups(y ~ age + (1 | stratum), data = strata$data,
                               group = "country")
  expect_s3_class(cmp, "maihda_group_comparison")
  expect_true(all(cmp$status == "ok"))
})

test_that("compare_maihda_groups validates inputs", {
  d <- data.frame(country = rep(c("A", "B"), 5), gender = "F", race = "X",
                  age = rnorm(10), y = rnorm(10))

  expect_error(compare_maihda_groups("y ~ age + (1 | gender:race)", d, "country"),
               "must be a formula")
  expect_error(compare_maihda_groups(y ~ age + (1 | gender:race), "nope", "country"),
               "must be a data frame")
  expect_error(compare_maihda_groups(y ~ age + (1 | gender:race), d, "missing_col"),
               "Group variable not found")
  expect_error(
    compare_maihda_groups(y ~ age + (1 | gender:race), d, "country",
                          bootstrap = TRUE, engine = "brms"),
    "only supported for the lme4 engine", fixed = TRUE
  )
})

test_that("compare_maihda_groups ignores missing group values", {
  set.seed(3008)
  n <- 300
  d <- data.frame(
    country = rep(c("A", "B"), each = n / 2),
    gender = sample(c("F", "M"), n, replace = TRUE),
    race = sample(c("X", "Y"), n, replace = TRUE),
    age = rnorm(n)
  )
  d$country[c(1, 2, 3)] <- NA  # missing group labels must not become a group
  sk <- interaction(d$gender, d$race, drop = TRUE)
  d$y <- 1 + 0.3 * d$age + rnorm(nlevels(sk), sd = 0.7)[sk] + rnorm(n, sd = 0.4)

  # A group's small additive sample can drive the adjusted fit to the boundary
  # (singular, PCV ~ 100%) -- now recorded silently in pcv_status, with no warning --
  # and a small per-group sample can also leave groups with different populated strata;
  # this test is about NA-group handling, so tolerate any such diagnostic.
  cmp <- suppressWarnings(
    compare_maihda_groups(y ~ age + (1 | gender:race), data = d, group = "country"))
  expect_setequal(cmp$group, c("A", "B"))
  expect_false(any(is.na(cmp$group)))
})

test_that("compare_maihda_groups rejects function-call grouping terms", {
  set.seed(6)
  d <- data.frame(
    country = rep(c("A", "B"), each = 60),
    g = sample(c("a", "b"), 120, replace = TRUE),
    r = sample(c("x", "y"), 120, replace = TRUE),
    age = rnorm(120)
  )
  d$y <- rnorm(120)
  expect_error(
    compare_maihda_groups(y ~ age + (1 | interaction(g, r)), data = d, group = "country"),
    "make_strata", fixed = TRUE
  )
})

test_that("compare_maihda_groups rejects shorthand formula when a stratum column exists", {
  set.seed(3009)
  n <- 200
  d <- data.frame(
    country = rep(c("A", "B"), each = n / 2),
    gender = sample(c("F", "M"), n, replace = TRUE),
    race = sample(c("X", "Y"), n, replace = TRUE),
    age = rnorm(n)
  )
  sk <- interaction(d$gender, d$race, drop = TRUE)
  d$y <- 1 + 0.3 * d$age + rnorm(nlevels(sk), sd = 0.7)[sk] + rnorm(n, sd = 0.4)
  strata <- make_strata(d, vars = c("gender", "race"))

  expect_error(
    compare_maihda_groups(y ~ age + (1 | gender:race), data = strata$data,
                          group = "country"),
    "already has a 'stratum' column", fixed = TRUE
  )
})

test_that("compare_maihda_groups captures other random-effect variance consistently", {
  skip_on_cran()
  set.seed(3010)
  d <- expand.grid(
    country = c("A", "B"), gender = c("F", "M"), race = c("X", "Y"),
    site = factor(1:4), rep = 1:6
  )
  d$age <- rnorm(nrow(d))
  sk <- interaction(d$gender, d$race, drop = TRUE)
  d$y <- 1 + 0.3 * d$age +
    rnorm(nlevels(sk), sd = 0.7)[sk] +
    rnorm(4, sd = 0.9)[d$site] +
    rnorm(nrow(d), sd = 0.3)
  strata <- make_strata(d, vars = c("gender", "race"))

  cmp <- compare_maihda_groups(y ~ age + (1 | site) + (1 | stratum),
                               data = strata$data, group = "country")
  expect_true("var_other" %in% names(cmp))
  ok <- cmp$status == "ok"
  expect_true(all(cmp$var_other[ok] > 0))
  # VPC must use the full denominator: between / (between + other + residual)
  manual <- cmp$var_between / (cmp$var_between + cmp$var_other + cmp$var_residual)
  expect_equal(cmp$vpc[ok], manual[ok], tolerance = 1e-8)
  expect_s3_class(plot(cmp, type = "components"), "ggplot")
})

test_that("plot() on a maihda_group_comparison returns ggplot objects for both types", {
  skip_on_cran()
  set.seed(3007)
  n <- 300
  d <- data.frame(
    country = rep(c("A", "B", "C"), length.out = n),
    gender = sample(c("F", "M"), n, replace = TRUE),
    race = sample(c("X", "Y"), n, replace = TRUE),
    age = rnorm(n)
  )
  sk <- interaction(d$gender, d$race, drop = TRUE)
  d$y <- 1 + 0.3 * d$age + rnorm(nlevels(sk), sd = 0.7)[sk] + rnorm(n, sd = 0.4)

  cmp <- compare_maihda_groups(y ~ age + (1 | gender:race), data = d, group = "country")

  p_vpc <- plot(cmp, type = "vpc")
  p_comp <- plot(cmp, type = "components")
  p_bv <- plot(cmp, type = "between_variance")
  expect_s3_class(p_vpc, "ggplot")
  expect_s3_class(p_comp, "ggplot")
  expect_s3_class(p_bv, "ggplot")
  # between_variance plots the absolute var_between, not the ratio
  expect_identical(p_bv$labels$y, "Between-stratum variance")

  # the method's class guard (reachable via a direct call)
  expect_error(plot.maihda_group_comparison(mtcars), "maihda_group_comparison")
})

test_that("plot() notes omitted groups in the caption instead of dropping silently", {
  skip_on_cran()
  set.seed(3201)
  # Two large groups (estimable) and one tiny group skipped below min_group_n, so the
  # plot must still flag that 'tiny' was dropped rather than omit it without trace.
  big <- data.frame(
    grp = rep(c("A", "B"), each = 200),
    gender = sample(c("F", "M"), 400, replace = TRUE),
    race = sample(c("X", "Y"), 400, replace = TRUE),
    age = rnorm(400)
  )
  tiny <- data.frame(
    grp = "tiny", gender = sample(c("F", "M"), 10, replace = TRUE),
    race = sample(c("X", "Y"), 10, replace = TRUE), age = rnorm(10)
  )
  d <- rbind(big, tiny)
  sk <- interaction(d$gender, d$race, drop = TRUE)
  d$y <- 1 + 0.3 * d$age + rnorm(nlevels(sk), sd = 0.7)[sk] + rnorm(nrow(d), sd = 0.4)

  cmp <- suppressWarnings(
    compare_maihda_groups(y ~ age + (1 | gender:race), data = d, group = "grp",
                          min_group_n = 30)
  )

  for (ty in c("vpc", "components", "between_variance")) {
    cap <- plot(cmp, type = ty)$labels$caption
    expect_match(cap, "omitted")
    expect_match(cap, "tiny")
  }
})

test_that("compare_maihda_groups reports a per-group PCV with >= 2 dimensions", {
  skip_on_cran()
  set.seed(3301)
  n <- 480
  d <- data.frame(
    country = rep(c("A", "B", "C"), length.out = n),
    gender = sample(c("F", "M"), n, replace = TRUE),
    race = sample(c("X", "Y"), n, replace = TRUE),
    age = rnorm(n)
  )
  sk <- interaction(d$gender, d$race, drop = TRUE)
  d$y <- 1 + 0.4 * d$age + rnorm(nlevels(sk), sd = 1.0)[sk] + rnorm(n, sd = 0.5)

  cmp <- suppressWarnings(
    compare_maihda_groups(y ~ age + (1 | gender:race), data = d, group = "country")
  )
  expect_true(all(c("pcv", "var_between_adjusted", "var_between_adjusted_ml") %in%
                    names(cmp)))
  ok <- cmp$status == "ok"
  expect_true(all(is.finite(cmp$pcv[ok])))
  expect_true(all(is.finite(cmp$var_between_adjusted[ok])))
  expect_true(all(is.finite(cmp$var_between_adjusted_ml[ok])))
  # The per-group PCV equals the proportional change in between-stratum variance from
  # the null to the adjusted model (a negative PCV is possible -- suppression -- so
  # we check the identity, not a sign/monotonicity). var_between_adjusted is the
  # derived coherence value, so this identity holds against it exactly.
  expect_equal(cmp$pcv[ok],
               (cmp$var_between[ok] - cmp$var_between_adjusted[ok]) / cmp$var_between[ok],
               tolerance = 1e-8)

  # var_between_adjusted_ml is the adjusted fit's ACTUAL between-stratum variance on
  # the PCV's estimation basis, so it must reproduce the per-group adjusted model
  # fitted on the same sample/strata (var_model2 from calculate_pcv()).
  d_ok <- droplevels(d[d$country == "A", ])
  null_a <- fit_maihda(y ~ age + (1 | gender:race), data = d_ok)
  adj_a  <- fit_maihda(y ~ age + gender + race + (1 | gender:race), data = d_ok)
  vm2    <- calculate_pcv(null_a, adj_a)$var_model2       # default = fitted (REML)
  expect_equal(cmp$var_between_adjusted_ml[cmp$group == "A"], vm2, tolerance = 1e-6)
  # Under the default estimation = "fitted" the derived and actual adjusted variances
  # coincide (both on the REML basis; there is no REML-vs-ML gap to absorb). The
  # "_ml" suffix is retained only for output-schema continuity.
  expect_equal(
    cmp$var_between_adjusted[cmp$group == "A"],
    cmp$var_between_adjusted_ml[cmp$group == "A"],
    tolerance = 1e-6
  )

  expect_s3_class(plot(cmp, type = "pcv"), "ggplot")
})

test_that("compare_maihda_groups strips supplied dimension main effects before the per-group PCV", {
  skip_on_cran()
  # Regression: passing a fully-specified ADJUSTED formula (the dimensions' additive
  # main effects written out) directly to compare_maihda_groups() must give the SAME
  # per-group decomposition as the bare null shorthand. Previously the supplied
  # formula was fitted as the per-group BASE model, then maihda_adjusted_formula()
  # re-added the same main effects, so the "adjusted" model equalled the base: PCV
  # collapsed to 0/NA and the stratum random effect went singular.
  set.seed(3303)
  n <- 600
  d <- data.frame(
    country = rep(c("A", "B", "C"), length.out = n),
    gender = sample(c("F", "M"), n, replace = TRUE),
    ses = sample(c("lo", "mid", "hi"), n, replace = TRUE),
    age = rnorm(n)
  )
  sk <- interaction(d$gender, d$ses, drop = TRUE)
  d$y <- 1 + 0.4 * d$age + rnorm(nlevels(sk), sd = 1.0)[sk] + rnorm(n, sd = 0.5)

  # Bare shorthand: the supplied fit IS the null, the documented base form.
  cmp_null <- suppressWarnings(
    compare_maihda_groups(y ~ age + (1 | gender:ses), data = d, group = "country")
  )
  # Fully-specified adjusted formula: the dimensions' main effects are present and
  # must be stripped so the per-group base stays the null.
  cmp_adj <- suppressWarnings(
    compare_maihda_groups(y ~ age + gender + ses + (1 | gender:ses), data = d,
                          group = "country")
  )

  ok <- cmp_null$status == "ok" & cmp_adj$status == "ok"
  expect_true(any(ok))
  # Identical null base => identical VPC, between-stratum variance, and PCV.
  expect_equal(cmp_adj$vpc[ok], cmp_null$vpc[ok], tolerance = 1e-6)
  expect_equal(cmp_adj$var_between[ok], cmp_null$var_between[ok], tolerance = 1e-6)
  expect_equal(cmp_adj$pcv[ok], cmp_null$pcv[ok], tolerance = 1e-6)
  # Finite and not collapsed to ~0 (the symptom of the unstripped re-added terms).
  expect_true(all(is.finite(cmp_adj$pcv[ok])))
  expect_false(all(abs(cmp_adj$pcv[ok]) < 1e-6))
})

test_that("compare_maihda_groups omits the PCV columns with a single dimension", {
  set.seed(3302)
  n <- 300
  d <- data.frame(
    country = rep(c("A", "B"), each = n / 2),
    gender = sample(c("F", "M"), n, replace = TRUE)
  )
  d$y <- rnorm(2, sd = 0.6)[as.integer(factor(d$gender))] + rnorm(n, sd = 0.4)

  cmp <- suppressWarnings(
    compare_maihda_groups(y ~ 1 + (1 | gender), data = d, group = "country")
  )
  expect_false("pcv" %in% names(cmp))
  expect_false("var_between_adjusted" %in% names(cmp))
  expect_error(plot(cmp, type = "pcv"), "fewer than two")
})

test_that("plot.maihda_analysis dispatches group_between_variance", {
  skip_on_cran()
  set.seed(3202)
  n <- 240
  d <- data.frame(
    country = rep(c("A", "B"), each = n / 2),
    gender = sample(c("F", "M"), n, replace = TRUE),
    ses = sample(c("lo", "hi"), n, replace = TRUE)
  )
  sk <- interaction(d$gender, d$ses, drop = TRUE)
  d$math <- 1 + rnorm(nlevels(sk), sd = 0.7)[sk] + rnorm(n, sd = 0.4)

  a <- suppressWarnings(suppressMessages(
    maihda(math ~ 1 + (1 | gender:ses), data = d, group = "country")
  ))
  expect_s3_class(plot(a, type = "group_between_variance"), "ggplot")

  # Without a group, the group types error rather than silently no-op.
  a_nogroup <- suppressWarnings(suppressMessages(maihda(math ~ 1 + (1 | gender:ses), data = d)))
  expect_error(plot(a_nogroup, type = "group_between_variance"),
               "No group comparison")
})

test_that("supplied dimension main effects strip even for backtick-containing names", {
  # When the formula already lists the stratum dimensions as fixed effects, the
  # two-model decomposition strips them before deriving the null/adjusted models.
  # Detection used maihda_quote_name() (proper backtick escaping) but removal used a
  # bare sprintf("`%s`", .), which mis-parses a dimension name that itself contains a
  # backtick -- so as.formula() would error on the update. Both paths must quote the
  # same way. A backtick in a column name is rare but legal (check.names = FALSE).
  set.seed(3101)
  n <- 600
  d <- data.frame(
    grp  = sample(c("P", "Q"), n, replace = TRUE),
    dimA = sample(c("F", "M"), n, replace = TRUE),
    weird = sample(c("lo", "hi"), n, replace = TRUE),
    stringsAsFactors = FALSE
  )
  names(d)[names(d) == "weird"] <- "a`b"        # backtick-containing legal name
  key <- interaction(d$dimA, d[["a`b"]], drop = TRUE)
  d$y <- 1 + 0.3 * (d$dimA == "M") + rnorm(nlevels(key), sd = 0.6)[key] + rnorm(n, sd = 0.5)

  q <- maihda_quote_name("a`b")
  f <- stats::as.formula(paste("y ~ dimA +", q, "+ (1 | dimA:", q, ")"))

  # Pre-fix this errored in the term-stripping update(); now it completes.
  cmp <- suppressWarnings(suppressMessages(
    compare_maihda_groups(f, data = d, group = "grp", engine = "lme4")))
  expect_s3_class(cmp, "maihda_group_comparison")
  expect_setequal(cmp$group, c("P", "Q"))
})

test_that("compare_maihda_groups rejects a mixed-sign numeric subset like base R", {
  set.seed(9091)
  d <- data.frame(
    grp = rep(c("A", "B"), each = 20),
    gender = rep(c("F", "M"), 20),
    ses = rep(c("lo", "hi"), each = 2, length.out = 40),
    y = rnorm(40)
  )
  # c(-1, 2) mixes positive and negative subscripts: base R and a bare fit error on
  # it, so the comparison must too -- not silently normalise it to an empty (n = 0)
  # mask that reports every group as skipped.
  expect_error(
    compare_maihda_groups(y ~ 1 + (1 | gender:ses), data = d, group = "grp",
                          subset = c(-1, 2)),
    "subset")
})

test_that("subsetting a maihda_group_comparison keeps its print metadata", {
  set.seed(7711)
  n <- 300
  d <- data.frame(
    grp = rep(c("A", "B"), each = n / 2),
    gender = sample(c("F", "M"), n, replace = TRUE),
    ses = sample(c("lo", "hi"), n, replace = TRUE)
  )
  key <- interaction(d$gender, d$ses, drop = TRUE)
  d$y <- rnorm(nlevels(key), sd = 0.7)[key] + rnorm(n, sd = 0.4)

  cmp <- suppressWarnings(suppressMessages(
    compare_maihda_groups(y ~ 1 + (1 | gender:ses), data = d, group = "grp")))

  sub <- cmp[, c("group", "n", "status")]
  expect_s3_class(sub, "maihda_group_comparison")
  # Metadata attributes survive the column subset (regression: `[.data.frame` kept
  # the class but dropped them, blanking the printed header).
  expect_identical(attr(sub, "group_var"), attr(cmp, "group_var"))
  expect_identical(attr(sub, "engine"), attr(cmp, "engine"))
  expect_identical(attr(sub, "family"), attr(cmp, "family"))

  # Printing the column subset still shows the populated header line.
  out <- paste(utils::capture.output(print(sub)), collapse = "\n")
  expect_match(out, "Group variable: grp")

  # A single-column drop returns a bare vector, not a classed object.
  expect_false(is.data.frame(cmp[, "group"]))
})

# ---- the interval of var_between ------------------------------------------------------
#
# var_between_lower / var_between_upper hold each group's interval of var_between at
# conf_level:
#   lme4, bootstrap = TRUE: the alpha / 2 and 1 - alpha / 2 quantiles (type 7) of the
#     between-stratum variance over the group's parametric-bootstrap refits, the refits
#     whose shares give ci_lower / ci_upper;
#   brms: the same quantiles of the posterior draws, without a bootstrap.
# With a context it is the stratum variance alone; a crossed-dimensions comparison sums
# the dimensions and the interaction within each refit or draw first. The references are
# made with lme4 and stats alone. No block moves the random stream of the later files.

gvi_with_seed <- function(seed, expr) {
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

# `expr` without its messages and without the two warnings these small runs are bound to
# raise, on a low n_boot and on the group that is skipped. Any other warning gets through.
gvi_run <- function(expr) {
  withCallingHandlers(suppressMessages(expr), warning = function(cnd) {
    if (grepl("^n_boot = [0-9]+ is low |^Group 'tiny' has 12 analytic rows ",
              conditionMessage(cnd))) {
      invokeRestart("muffleWarning")
    }
  })
}

gvi_q <- function(v, level) {
  stats::quantile(v, c((1 - level) / 2, 1 - (1 - level) / 2), names = FALSE)
}

gvi_cols <- c("ci_lower", "ci_upper", "var_between_lower", "var_between_upper")

gvi_matrix <- function(cmp, cols) unname(as.matrix(as.data.frame(cmp)[cols]))

# Twelve strata (gender x race x edu) in two groups, with effects of every dimension, of
# their combination and of ten sites large enough that no variance is near zero, and a
# third group too small to be modelled.
gvi_data <- function() {
  gvi_with_seed(20261223, {
    g <- expand.grid(gender = c("f", "m"), race = c("a", "b", "c"), edu = c("lo", "hi"),
                     KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
    g$shift <- c(-1, 1)[match(g$gender, c("f", "m"))] +
      c(-1.2, 0.1, 1.1)[match(g$race, c("a", "b", "c"))] +
      c(-0.8, 0.8)[match(g$edu, c("lo", "hi"))] +
      c(0.9, -0.7, 0.6, -1.0, 0.4, -0.3, -0.8, 1.0, -0.5, 0.7, -0.9, 0.6)
    d <- g[rep(seq_len(nrow(g)), each = 32), ]
    d$grp <- rep(c("north", "south"), length.out = nrow(d))
    d$site <- paste0("s", sample(10, nrow(d), replace = TRUE))
    d$x <- stats::rnorm(nrow(d))
    d$y <- ifelse(d$grp == "north", 0.5, 1) * d$shift + 0.3 * d$x +
      c(-0.9, -0.5, -0.2, 0.1, 0.3, 0.5, 0.8, -0.1, 0.6, -0.7)[
        match(d$site, paste0("s", 1:10))] +
      stats::rnorm(nrow(d))
    tiny <- d[1:12, ]
    tiny$grp <- "tiny"
    d <- rbind(d, tiny)
    rownames(d) <- NULL
    d
  })
}

gvi_variances <- function(fit) {
  vc <- as.data.frame(lme4::VarCorr(fit))
  stats::setNames(vc$vcov, vc$grp)
}

# Keeps the engine's fit of every model a comparison fits, in its order, apart from the
# adjusted models, the ones with the dimension gender as a fixed effect.
gvi_record_fits <- function(env = parent.frame()) {
  log <- new.env()
  log$fits <- list()
  real_fit <- fit_maihda
  local_mocked_bindings(fit_maihda = function(formula, ...) {
    m <- real_fit(formula, ...)
    if (!"gender" %in% all.vars(reformulas::nobars(formula))) {
      log$fits[[length(log$fits) + 1L]] <- m$model
    }
    m
  }, .env = env)
  log
}

# Per fit, the variances of its refits to `n_boot` draws from it, a row per refit. The
# fits share one random stream, in their order.
gvi_refits <- function(fits, n_boot, seed) {
  gvi_with_seed(seed, lapply(fits, function(fit) {
    sims <- stats::simulate(fit, nsim = n_boot)
    t(vapply(sims, function(y) {
      gvi_variances(suppressWarnings(suppressMessages(lme4::refit(fit, y))))
    }, gvi_variances(fit)))
  }))
}

# A row per fit: the interval of the share of `parts` in the total variance, then that of
# their summed variance.
gvi_reference <- function(refits, parts, level) {
  t(vapply(refits, function(v) {
    part <- rowSums(v[, parts, drop = FALSE])
    c(gvi_q(part / rowSums(v), level), gvi_q(part, level))
  }, numeric(4)))
}

test_that("a bootstrapped comparison returns each group's interval of var_between", {
  skip_on_cran()
  d <- gvi_data()
  log <- gvi_record_fits()
  compare <- function(...) {
    compare_maihda_groups(y ~ x + (1 | gender:race), data = d, group = "grp", ...)
  }
  cmp <- gvi_with_seed(37, gvi_run(compare(bootstrap = TRUE, n_boot = 12,
                                           conf_level = 0.9)))
  expect_identical(as.character(cmp$group), c("north", "south", "tiny"))
  expect_identical(utils::tail(names(cmp), 5), c(gvi_cols, "status"))

  fits <- log$fits
  expect_length(fits, 2L)
  # No standard deviation is near zero, where the package starts a refit at zero.
  for (f in fits) expect_gt(min(lme4::getME(f, "theta")), 0.05)
  expect_equal(cmp$var_between[1:2],
               vapply(fits, function(f) gvi_variances(f)[["stratum"]], 0), tolerance = 1e-8)
  ref <- gvi_reference(gvi_refits(fits, n_boot = 12, seed = 37), "stratum", 0.9)
  expect_equal(gvi_matrix(cmp, gvi_cols)[1:2, ], ref, tolerance = 1e-8)
  # The groups' intervals differ from each other, and the variance's from the share's, by
  # far more than that tolerance.
  expect_gt(min(abs(ref[1, 3:4] - ref[2, 3:4])), 0.01)
  expect_gt(min(abs(ref[, 3:4] - ref[, 1:2])), 0.01)

  # A skipped group has none.
  expect_match(cmp$status[3], "skipped", fixed = TRUE)
  expect_true(all(is.na(gvi_matrix(cmp, gvi_cols)[3, ])))
  expect_identical(attr(cmp, "conf_level"), 0.9)

  # Without the bootstrap neither pair of columns is there, and nothing else moves.
  plain <- gvi_run(compare())
  expect_identical(names(plain), setdiff(names(cmp), gvi_cols))
  expect_null(attr(plain, "conf_level"))
  for (nm in names(plain)) expect_identical(cmp[[nm]], plain[[nm]], info = nm)
})

test_that("the interval leaves a context out and sums the crossed dimensions per refit", {
  skip_on_cran()
  skip_slow_test()
  d <- gvi_data()
  d <- d[d$grp != "tiny", ]
  log <- gvi_record_fits()
  compare <- function(seed, ...) {
    log$fits <- list()
    gvi_with_seed(seed, gvi_run(
      compare_maihda_groups(y ~ x + (1 | gender:race:edu), data = d, group = "grp",
                            bootstrap = TRUE, n_boot = 12, ...)))
  }

  ctx <- compare(38, context = "site")
  expect_length(log$fits, 2L)
  ref <- gvi_reference(gvi_refits(log$fits, 12, 38), "stratum", 0.95)
  expect_equal(gvi_matrix(ctx, gvi_cols), ref, tolerance = 1e-8)
  expect_gt(min(ctx$var_context), 0.05)

  cc <- compare(39, decomposition = "crossed-dimensions")
  expect_length(log$fits, 2L)
  for (f in log$fits) expect_gt(min(lme4::getME(f, "theta")), 0.05)
  parts <- c("gender", "race", "edu", "stratum")
  refits <- gvi_refits(log$fits, 12, 39)
  ref <- gvi_reference(refits, parts, 0.95)
  expect_equal(gvi_matrix(cc, gvi_cols), ref, tolerance = 1e-8)
  # Not the interval of one part, nor the sum of the parts' bounds.
  each <- lapply(parts, function(p) gvi_reference(refits, p, 0.95)[, 3:4])
  expect_gt(min(abs(Reduce(`+`, each) - ref[, 3:4])), 0.01)
  for (e in each) expect_gt(min(abs(e[, 2] - ref[, 4])), 0.01)
})

# The draws of a brms comparison: SD draws built without random numbers and shuffled, so
# that the components do not rise together. One set per group.
gvi_draws <- function(k) {
  up <- function(from, to, step) {
    seq(from, to, length.out = 401)[order(sin(seq_len(401) * step))]^2
  }
  data.frame(b_Intercept = 0,
             sd_stratum__Intercept = up(0.3 * k, 1.1 * k, 12.9898),
             sd_gender__Intercept = up(0.1 * k, 1.5 * k, 78.233),
             sd_race__Intercept = up(0.2 * k, 1.3 * k, 3.7),
             sd_site__Intercept = up(0.2, 0.9, 5.1),
             sigma = up(0.95, 1.05, 9.3))
}

# compare_maihda_groups(engine = "brms") on those draws: a stand-in for fit_maihda() whose
# draws hold the random effects of the formula and of the context it is given, and for what
# summary() reads off a brms fit.
gvi_mock_brms <- function(env = parent.frame()) {
  local_mocked_bindings(
    fit_maihda = function(formula, data, ...) {
      context <- list(...)$context
      bars <- vapply(reformulas::findbars(formula), function(b) deparse(b[[3]]), "")
      draws <- gvi_draws(if (data$grp[1] == "north") 1 else 1.6)
      draws <- draws[c("b_Intercept", paste0("sd_", union(bars, context), "__Intercept"),
                       "sigma")]
      fam <- list(family = "gaussian", link = "identity")
      structure(
        list(model = structure(list(formula = formula, family = fam, draws = draws,
                                    data = data), class = "brmsfit"),
             engine = "brms", formula = formula, family = fam, data = data,
             context_info = if (length(context)) list(context_vars = context)),
        class = "maihda_model")
    },
    maihda_posterior_draws_brms = function(model) model$draws,
    maihda_stratum_ranef_brms = function(model, group = "stratum", ...) {
      data.frame(stratum = c("1", "2"), stratum_id = 1:2, random_effect = c(-0.1, 0.1),
                 se = 0.1, lower_95 = c(-0.3, -0.1), upper_95 = c(0.1, 0.3))
    },
    maihda_discriminatory_accuracy = function(object, ...) NULL,
    .env = env)
  local_mocked_bindings(
    VarCorr = function(x, ...) {
      sd_cols <- grep("^sd_", names(x$draws), value = TRUE)
      stats::setNames(lapply(sd_cols, function(cn) {
        list(sd = matrix(c(stats::median(x$draws[[cn]]), 0, 0, 0), nrow = 1,
                         dimnames = list("Intercept", c("Estimate", "Est.Error",
                                                         "Q2.5", "Q97.5"))))
      }), sub("__Intercept$", "", sub("^sd_", "", sd_cols)))
    },
    fixef = function(object, ...) {
      matrix(c(0, 0.1, -0.2, 0.2), nrow = 1,
             dimnames = list("Intercept", c("Estimate", "Est.Error", "Q2.5", "Q97.5")))
    },
    .package = "brms", .env = env)
  local_mocked_s3_method("summary", "brmsfit", function(object, ...) NULL, frame = env)
}

test_that("a brms comparison takes the interval of var_between from its draws", {
  skip_if_not_installed("brms")
  skip_if_not(exists("local_mocked_s3_method", envir = asNamespace("testthat")))
  gvi_mock_brms()
  d <- gvi_data()
  with_stratum <- transform(d, stratum = paste(gender, race))
  parts <- c("sd_stratum__Intercept", "sd_gender__Intercept", "sd_race__Intercept")
  want <- function(cols, level) {
    t(vapply(c(1, 1.6), function(k) {
      gvi_q(rowSums(gvi_draws(k)[cols]^2), level)
    }, numeric(2)))
  }
  compare <- function(formula, data, ...) {
    gvi_run(compare_maihda_groups(formula, data = data, group = "grp", engine = "brms",
                                  ...))
  }

  one <- compare(y ~ 1 + (1 | stratum), with_stratum)
  expect_identical(utils::tail(names(one), 5), c(gvi_cols, "status"))
  expect_equal(gvi_matrix(one, gvi_cols[3:4])[1:2, ], want(parts[1], 0.95),
               tolerance = 1e-12)
  expect_true(all(is.na(gvi_matrix(one, gvi_cols)[3, ])))
  expect_identical(attr(one, "conf_level"), 0.95)

  # conf_level is the level of the credible interval, and the context stays out of it.
  ctx <- compare(y ~ 1 + (1 | stratum), with_stratum, context = "site", conf_level = 0.8)
  expect_gt(min(ctx$var_context[1:2]), 0.05)
  expect_equal(gvi_matrix(ctx, gvi_cols[3:4])[1:2, ], want(parts[1], 0.8),
               tolerance = 1e-12)
  expect_identical(attr(ctx, "conf_level"), 0.8)

  cc <- compare(y ~ 1 + (1 | gender:race), d, context = "site",
                decomposition = "crossed-dimensions")
  expect_gt(min(cc$var_context[1:2]), 0.05)
  sums <- want(parts, 0.95)
  expect_equal(gvi_matrix(cc, gvi_cols[3:4])[1:2, ], sums, tolerance = 1e-12)
  # Neither the sum of the parts' bounds nor a sum with the context in it.
  expect_gt(min(abs(Reduce(`+`, lapply(parts, want, level = 0.95)) - sums)), 0.01)
  expect_gt(min(abs(want(c(parts, "sd_site__Intercept"), 0.95) - sums)), 0.01)

  expect_identical(plot(cc, type = "between_variance")$labels$caption,
                   paste0("Error bars: 95% credible intervals.\n",
                          "1 group(s) omitted (no estimable VPC): tiny."))
  out <- utils::capture.output(print(ctx))
  expect_identical(grep("^Intervals: ", out, value = TRUE),
                   paste("Intervals: 80% credible; ci_* for the VPC,",
                         "var_between_lower/_upper for var_between"))
})

# A comparison written out by hand, for the print and the figure.
gvi_comparison <- function(lower = c(0.5, 0.2, 1.1), upper = c(6, 4, 9), vpc = c(0.2, 0.1, 0.3),
                           group = c("A", "B", "C"), between = c(2, 1, 3), engine = "lme4") {
  structure(
    data.frame(group = group, n = 100L, n_strata = 6L, vpc = vpc, var_between = between,
               var_other = 0, var_residual = 8, ci_lower = 0.05, ci_upper = 0.6,
               var_between_lower = lower, var_between_upper = upper, status = "ok",
               stringsAsFactors = FALSE),
    group_var = "grp", engine = engine, family = "gaussian", shared_strata = TRUE,
    decomposition = "two-model", conf_level = 0.95,
    class = c("maihda_group_comparison", "data.frame"))
}

# What the between-variance figure draws: its layers' data and its caption. No warning may
# come from drawing it.
gvi_figure <- function(x) {
  p <- plot(x, type = "between_variance")
  expect_no_warning(b <- ggplot2::ggplot_build(p))
  list(layers = lapply(seq_along(p$layers), function(i) {
         as.data.frame(ggplot2::layer_data(b, i))
       }), caption = p$labels$caption)
}

test_that("the between-variance figure draws the intervals and says what they are", {
  bars <- function(f) f$layers[[1]][order(f$layers[[1]]$x), "y"]
  fig <- gvi_figure(gvi_comparison())
  expect_length(fig$layers, 2L)
  expect_equal(bars(fig), c(1, 2, 3))                 # B, A, C: ordered by var_between
  e <- fig$layers[[2]][order(fig$layers[[2]]$x), ]
  expect_equal(as.numeric(e$x), c(1, 2, 3))
  expect_equal(e$ymin, c(0.2, 0.5, 1.1))
  expect_equal(e$ymax, c(4, 6, 9))
  expect_identical(fig$caption, "Error bars: 95% bootstrap intervals.")

  # A group without an interval, or with one bound only, keeps its bar and is named.
  for (b in list(c(NA, NA), c(NA, 4), c(0.2, NA))) {
    fig <- gvi_figure(gvi_comparison(lower = c(0.5, b[1], 1.1), upper = c(6, b[2], 9)))
    expect_equal(bars(fig), c(1, 2, 3))
    e <- fig$layers[[2]][order(fig$layers[[2]]$x), ]
    expect_equal(as.numeric(e$x), c(2, 3))
    expect_equal(e$ymax, c(6, 9))
    expect_identical(fig$caption, "Error bars: 95% bootstrap intervals.\nNo interval: B.")
  }
  many <- gvi_comparison(lower = c(0.5, rep(NA, 7)), upper = c(6, rep(NA, 7)), vpc = 0.2,
                         group = LETTERS[1:8], between = 1:8)
  expect_identical(gvi_figure(many)$caption,
                   paste0("Error bars: 95% bootstrap intervals.\n",
                          "No interval: B, C, D, E, F, (+2 more)."))

  # No interval at all: point estimates, said so. Without the columns too.
  none <- gvi_comparison(lower = NA_real_, upper = NA_real_)
  for (x in list(none, none[, setdiff(names(none), gvi_cols)])) {
    fig <- gvi_figure(x)
    expect_length(fig$layers, 1L)
    expect_equal(bars(fig), c(1, 2, 3))
    expect_identical(fig$caption, "Point estimates only (no intervals).")
  }

  # The omitted groups are named below, as in the other views.
  gone <- "1 group(s) omitted (no estimable VPC): A."
  expect_identical(gvi_figure(gvi_comparison(vpc = c(NA, 0.1, 0.3)))$caption,
                   paste0("Error bars: 95% bootstrap intervals.\n", gone))
  expect_identical(plot(gvi_comparison(vpc = c(NA, 0.1, 0.3)), type = "vpc")$labels$caption,
                   gone)

  # The kind follows the engine; an object without the level leaves it out.
  expect_identical(gvi_figure(gvi_comparison(engine = "brms"))$caption,
                   "Error bars: 95% credible intervals.")
  old <- gvi_comparison()
  attr(old, "conf_level") <- NULL
  expect_identical(gvi_figure(old)$caption, "Error bars: bootstrap intervals.")
  attr(old, "conf_level") <- 0.999
  expect_identical(gvi_figure(old)$caption, "Error bars: 99.9% bootstrap intervals.")
})

test_that("the printed comparison names its intervals above the table", {
  line <- function(x) {
    out <- utils::capture.output(print(x))
    at <- grep("^Intervals: ", out)
    # In the header, before the table.
    if (length(at)) expect_lt(max(at), grep("^ *group", out)[1])
    out[at]
  }
  cmp <- gvi_comparison()
  expect_identical(line(cmp), paste("Intervals: 95% bootstrap; ci_* for the VPC,",
                                    "var_between_lower/_upper for var_between"))
  # A subset keeps the level and names the pairs it still has.
  expect_identical(line(cmp[2:3, c("group", "vpc", "ci_lower", "ci_upper")]),
                   "Intervals: 95% bootstrap; ci_* for the VPC")
  expect_identical(line(cmp[c("group", "var_between", "var_between_lower",
                              "var_between_upper")]),
                   "Intervals: 95% bootstrap; var_between_lower/_upper for var_between")
  expect_identical(line(cmp[c("group", "vpc", "var_between")]), character(0))
  attr(cmp, "conf_level") <- NULL
  expect_identical(line(cmp[c("group", "vpc", "ci_lower", "ci_upper")]),
                   "Intervals: bootstrap; ci_* for the VPC")
})

test_that("compare_maihda_groups() refuses an impossible conf_level before any fit", {
  fits <- 0L
  real_fit <- fit_maihda
  local_mocked_bindings(fit_maihda = function(...) {
    fits <<- fits + 1L
    real_fit(...)
  })
  d <- gvi_data()
  for (bad in list(95, 0, 1, -0.5, NA_real_, "0.95", c(0.9, 0.95), NULL)) {
    for (boot in c(FALSE, TRUE)) {
      expect_error(
        compare_maihda_groups(y ~ x + (1 | gender:race), data = d, group = "grp",
                              conf_level = bad, bootstrap = boot, n_boot = 200),
        "'conf_level' must be a single number between 0 and 1.", fixed = TRUE)
    }
  }
  expect_identical(fits, 0L)
})

test_that("maihda(group =) carries the interval to its print and its figure", {
  skip_on_cran()
  skip_slow_test()
  d <- gvi_data()
  d <- d[d$grp != "tiny", ]
  a <- gvi_with_seed(40, gvi_run(
    maihda(y ~ x + (1 | gender:race), data = d, group = "grp", bootstrap = TRUE,
           n_boot = 10, conf_level = 0.8)))
  expect_true(all(is.finite(gvi_matrix(a$groups, gvi_cols))))
  out <- utils::capture.output(print(a))
  expect_length(grep("^Intervals: 80% bootstrap; ", out), 1L)
  p <- plot(a, type = "group_between_variance")
  expect_identical(p$labels$caption, "Error bars: 80% bootstrap intervals.")
  e <- ggplot2::layer_data(p, 2L)
  by_size <- a$groups[order(a$groups$var_between), ]
  expect_equal(e$ymin, by_size$var_between_lower)
  expect_equal(e$ymax, by_size$var_between_upper)
})

test_that("a real brms comparison's intervals are the quantiles of its fits' draws", {
  skip_on_cran()
  skip_if(Sys.getenv("MAIHDA_TEST_BRMS") != "true",
          "brms Stan tests are opt-in; set MAIHDA_TEST_BRMS=true to run them")
  skip_if_not_installed("brms")
  d <- gvi_data()
  d <- transform(d[d$grp != "tiny", ], stratum = paste(gender, race, edu))
  log <- gvi_record_fits()
  # The sampler also draws from R's random stream, which this file leaves as it found it.
  # Its warnings on so few iterations are about the sampling, not about the comparison.
  cmp <- gvi_with_seed(41, suppressWarnings(gvi_run(
    compare_maihda_groups(y ~ 1 + (1 | stratum), data = d, group = "grp", engine = "brms",
                          conf_level = 0.9, chains = 2, iter = 1000, warmup = 500,
                          refresh = 0, seed = 41))))
  expect_length(log$fits, 2L)
  ref <- t(vapply(log$fits, function(f) {
    gvi_q(as.data.frame(brms::as_draws_df(f))[["sd_stratum__Intercept"]]^2, 0.9)
  }, numeric(2)))
  expect_equal(gvi_matrix(cmp, gvi_cols[3:4]), ref, tolerance = 1e-10)
  expect_identical(plot(cmp, type = "between_variance")$labels$caption,
                   "Error bars: 90% credible intervals.")
})
