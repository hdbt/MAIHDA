# Factor levels that leave coefficients without a finite estimate (separation).
#
# Where no row of a level has the event, the likelihood keeps rising as the level's linear
# predictor goes to minus infinity, whatever the stratum variance. So it does, up or down,
# where every row has the event, where every count is zero and where an ordinal outcome is in
# its lowest or its highest category on every row. The optimiser stops somewhere on that
# slope, with a standard error as arbitrary as the place. With lme4 it is usually very large,
# and the Wald p-value too, for a level that may differ more clearly than any other.
# summary() names such levels in a warning, and print() under the fixed effects.

# The levels of a maihda_model and the coefficients they leave without a finite estimate:
# NULL where there are none, else a list of `levels`, a data frame with one row per level,
# and `terms`, the names these coefficients have in the fixed-effects table `fixed` and, for
# an ordinal fit, among the cut points in `thresholds`.
maihda_separation <- function(object, fixed, thresholds = NULL) {
  outcome <- maihda_extreme_rows(object)
  if (is.null(outcome) || !any(outcome$low | outcome$high)) {
    return(NULL)
  }
  part <- maihda_fitted_fixed_part(object)
  if (is.null(part)) {
    return(NULL)
  }
  used <- outcome$used
  found <- maihda_find_separation(part$frame[used, , drop = FALSE], part$terms,
                                  part$X[used, , drop = FALSE], part$assign,
                                  outcome$low[used], outcome$high[used], part$shown)
  if (is.null(found)) {
    return(NULL)
  }
  found$levels$outcome <- unname(outcome$words[found$levels$outcome])
  # By position: the table of a growth fit can show a coefficient under another name.
  terms <- as.character(fixed$term)
  if (inherits(object$model, "clmm")) {
    terms <- c(terms[found$coef[-1L]], if (found$coef[1L]) as.character(thresholds$term))
  } else {
    terms <- terms[found$coef]
  }
  list(levels = found$levels, terms = terms)
}

# Which fitted rows have the least outcome the model can give (`low`) and which the greatest
# (`high`), which rows count (`used`), and the words for a level where all of them are `low`
# or `high`. NULL for a family where neither leaves a coefficient without a finite estimate,
# and for a brms fit, where such a coefficient rests on its prior.
maihda_extreme_rows <- function(object) {
  family <- if (!identical(object$engine, "brms")) maihda_model_family(object)$family
  if (is.null(family) ||
      !family %in% c("binomial", "poisson", "negbinomial", "cumulative")) {
    return(NULL)
  }
  # lme4 holds a binomial outcome as the proportion of events, whatever its spelling.
  y <- maihda_da_observed_response(object)
  least <- min(y)
  greatest <- max(y)
  if (identical(family, "cumulative")) {
    categories <- levels(maihda_response_from_frame(object$data, object$formula))
    words <- c(low = sprintf("only the lowest category (%s)", categories[least + 1]),
               high = sprintf("only the highest category (%s)", categories[greatest + 1]))
  } else if (identical(family, "binomial")) {
    least <- 0
    greatest <- 1
    words <- c(low = "no events", high = "only events")
  } else {
    least <- 0
    greatest <- Inf
    words <- c(low = "only zeros")
  }
  w <- maihda_fit_prior_weights(object$model)
  list(low = y == least, high = y == greatest, words = words,
       used = if (length(w) == length(y)) w > 0 else rep(TRUE, length(y)))
}

# The fixed part as it was fitted: its terms, the model frame of the fitted rows, and the
# design matrix with one column per coefficient and the number of each column's term. The
# first column of an ordinal fit is the intercept, for which its cut points stand. `shown`
# gives a variable the name the user knows it by.
#
# What the formula reads from the workspace, a cut-off or a function, can have changed since
# the fit, or be gone, so nothing here evaluates it for lme4 and clmm(), which keep their
# model frames. mix() keeps the design matrix alone: NULL where the design built again from
# the formula is not that one, and for a clmm() fit without its frame (model = FALSE).
maihda_fitted_fixed_part <- function(object) {
  model <- object$model
  if (inherits(model, "merMod")) {
    tt <- stats::terms(model, fixed.only = TRUE)
    frame <- model@frame
    X <- lme4::getME(model, "X")
    assign <- attr(X, "assign")
  } else if (inherits(model, "clmm")) {
    frame <- model$model
    if (is.null(frame)) {
      return(NULL)
    }
    tt <- stats::terms(frame)
    contr <- maihda_object_fixed_coding(object)$contrasts
    design <- stats::model.matrix(tt, frame, contrasts.arg = if (length(contr) > 0L) contr)
    columns <- match(names(model$beta), colnames(design))
    X <- cbind(1, design[, columns, drop = FALSE])
    assign <- c(0L, attr(design, "assign")[columns])
  } else {
    design <- suppressWarnings(tryCatch({
      tt <- maihda_fitted_predict_terms(object$formula, object$data)$terms
      maihda_fixed_design(tt, object$data, maihda_object_fixed_coding(object))
    }, error = function(e) NULL))
    columns <- match(names(model$coef), colnames(design$X))
    if (anyNA(columns)) {
      return(NULL)
    }
    frame <- design$frame
    X <- design$X[, columns, drop = FALSE]
    assign <- attr(design$X, "assign")[columns]
    # mix() sorts the rows by stratum.
    if (!isTRUE(all.equal(X[order(object$data$stratum), , drop = FALSE], model$X,
                          check.attributes = FALSE))) {
      return(NULL)
    }
  }
  lng <- object$longitudinal_info
  if (!is.null(lng)) {
    time <- maihda_lng_time_term(lng)
    frame[[time]] <- frame[[time]] * maihda_lng_time_scale(lng) + maihda_lng_time_center(lng)
  }
  list(terms = tt, frame = frame, X = X, assign = assign, shown = function(variable) {
    if (!is.null(lng) && identical(variable, time)) return(lng$time)
    sub(paste0("^", .maihda_dim_prefix), "", variable)
  })
}

# The levels of the fixed part `terms` whose rows are all `low` or all `high`, and the
# columns of the design matrix `X` whose coefficients they leave without a finite estimate:
# NULL, or a list of `levels` (`level`, as in "region = West"; `outcome`, "low" or "high";
# `n_rows`; `reference`, whether the other levels are compared with it) and `coef`, one
# TRUE / FALSE per column.
#
# A level counts if its rows can be moved alone, that is if X spans its indicator, as it
# does for a factor's main effect under any contrasts and for the cells of an interaction.
# The coefficients concerned are those the rows outside these levels do not determine: the
# level's own; the intercept and every other level's when it is the reference level; every
# contrast of an ordered factor that is not zero at the level. Read off the data alone, never
# off the estimates: where the optimiser stops differs between machines. A level that is all
# `low` or `high` only outside another such level is not looked for, nor is a combination of
# levels that no term of the model holds.
maihda_find_separation <- function(frame, terms, X, assign, low, high, shown = identity) {
  factors <- attr(terms, "factors")
  if (length(factors) == 0L) {
    return(NULL)
  }
  variables <- vapply(as.list(attr(terms, "variables"))[-1L], maihda_frame_label,
                      character(1))
  splits <- lapply(variables, function(v) maihda_row_levels(frame[[v]]))
  is_split <- lengths(splits) > 0L
  sets <- unique(lapply(seq_len(ncol(factors)), function(j) {
    which(factors[, j] > 0 & is_split)
  }))
  sets <- sets[lengths(sets) > 0L]
  sets <- sets[order(lengths(sets))]

  Q <- NULL
  inside <- logical(nrow(X))
  found <- list()
  for (set in sets) {
    size <- vapply(splits[set], function(s) length(s$label), integer(1))
    key <- rep(0, nrow(X))
    for (i in seq_along(set)) key <- key * size[i] + splits[[set[i]]]$code - 1
    keys <- sort(unique(key))
    cell <- match(key, keys)
    n <- tabulate(cell, length(keys))
    all_low <- tabulate(cell[low], length(keys)) == n
    all_high <- tabulate(cell[high], length(keys)) == n
    for (k in which(all_low | all_high)) {
      rows <- cell == k
      # The cells of an interaction inside a level already named add nothing.
      if (length(set) > 1L && all(inside[rows])) next
      if (is.null(Q)) {
        norm <- sqrt(colSums(X^2))
        qx <- qr(X / rep(pmax(norm, .Machine$double.xmin), each = nrow(X)), LAPACK = TRUE)
        Q <- qr.Q(qx)
      }
      if (sum(colSums(Q[rows, , drop = FALSE])^2) < n[k] * (1 - 1e-8)) next
      value <- keys[k]
      label <- character(length(set))
      for (i in rev(seq_along(set))) {
        label[i] <- paste(shown(variables[set[i]]), "=",
                          splits[[set[i]]]$label[value %% size[i] + 1])
        value <- value %/% size[i]
      }
      own <- which(assign == which(colSums(factors > 0) == 1 & factors[set[1L], ] > 0))
      found[[length(found) + 1L]] <- data.frame(
        level = paste(label, collapse = " & "),
        outcome = if (all_low[k]) "low" else "high",
        n_rows = n[k],
        # Without a redundant column that was dropped, which is not the reference level's.
        reference = length(set) == 1L && length(own) == length(keys) - 1L &&
          all(X[rows, own] == 0),
        stringsAsFactors = FALSE)
      inside <- inside | rows
    }
  }
  if (length(found) == 0L) {
    return(NULL)
  }

  # The share of each direction of X outside the levels: none along a direction in which
  # only the rows inside move.
  outside <- eigen(crossprod(Q[!inside, , drop = FALSE]), symmetric = TRUE)
  free <- outside$vectors[, outside$values < 1e-10, drop = FALSE]
  move <- sqrt(rowSums(backsolve(qr.R(qx), free)^2))
  coef <- logical(ncol(X))
  coef[qx$pivot] <- move > 1e-6 * max(move)
  list(levels = do.call(rbind, found), coef = coef)
}

# The levels a variable splits the rows into: the number of each row's level (`code`) and
# the levels' names (`label`). NULL for a number with more than two values and for anything
# that is no factor, text, logical or number. A number with two values, such as 0/1, has an
# effect as a two-level factor has.
maihda_row_levels <- function(x) {
  if (is.factor(x)) {
    return(list(code = as.integer(x), label = levels(x)))
  }
  if (!is.null(dim(x)) || !(is.character(x) || is.logical(x) || is.numeric(x))) {
    return(NULL)
  }
  values <- sort(unique(x))
  if (is.numeric(x) && length(values) != 2L) {
    return(NULL)
  }
  list(code = match(x, values),
       label = vapply(values, format, character(1), USE.NAMES = FALSE))
}

# What the warning, the printed summary, maihda_table() and the app say about it. `help`
# adds where the reader finds more.
maihda_separation_text <- function(separation, help = TRUE) {
  some <- function(x) {
    if (length(x) > 6L) x <- c(x[1:5], paste(length(x) - 5L, "more"))
    maihda_and_list(x)
  }
  levels <- separation$levels
  said <- vapply(unique(levels$outcome), function(outcome) {
    of <- levels[levels$outcome == outcome, ]
    rows <- paste0(" (", of$n_rows, ifelse(of$n_rows == 1L, " row", " rows"),
                   ifelse(of$reference, ", the reference level)", ")"))
    several <- nrow(of) > 1L
    paste(if (several) "levels" else "level", some(paste0(of$level, rows)),
          if (several) "have" else "has", outcome)
  }, character(1))
  one <- length(separation$terms) == 1L
  paste0("The ", paste(said, collapse = ", and the "), ", so the ",
         if (one) "coefficient " else "coefficients ", some(separation$terms),
         if (one) {
           " has no finite estimate: its standard error, p-value and interval mean nothing."
         } else {
           paste(" have no finite estimates: their standard errors, p-values and intervals",
                 "mean nothing.")
         },
         if (help) " See \"Levels without events\" in ?summary.maihda_model.")
}

# The class lets a caller that shows no fixed effects leave the warning out
# (maihda_without_separation_warning()).
maihda_warn_separation <- function(separation) {
  if (!is.null(separation)) {
    warning(warningCondition(maihda_separation_text(separation),
                             class = "maihda_separation_warning", call = NULL))
  }
  invisible(NULL)
}

# Evaluate `expr`, a call of summary() whose fixed effects are not shown, without it.
maihda_without_separation_warning <- function(expr) {
  withCallingHandlers(expr, maihda_separation_warning = function(w) {
    invokeRestart("muffleWarning")
  })
}

maihda_print_separation <- function(separation, pal = maihda_palette()) {
  if (!is.null(separation)) {
    text <- strwrap(maihda_separation_text(separation), width = 80, indent = 2, exdent = 2)
    cat(pal$warn(paste(text, collapse = "\n")), "\n", sep = "")
  }
  invisible(NULL)
}
