# Formula terms that take a constant from the rows they are evaluated on.
#
# R keeps the centre and SD of scale(age) with a fit, as it keeps the basis of poly(), ns()
# and the like (attr(terms, "predvars"), ?makepredictcall), but only where that call is a
# whole term. Inside another call, as in I((age - mean(age))^2), I(scale(age)^2),
# I(age / max(age)) or offset(log(pop / mean(pop))), the constant is worked out again from
# the rows a prediction is for: a row's prediction then depends on the rows that come with
# it, and a grid that sets every row to one time has that time as its mean and no spread.
# maihda_with_fitted_constants() gives a fit back with the constants of the data it was
# fitted on written into those calls. Every prediction the package makes for rows other than
# the engine's own goes through it or through maihda_terms_for_rows(); the fit itself stays as
# the engine returned it. Not reached, in the deviation panels: a bare fit whose predict() does
# not read the terms it is given here, as those of WeMix and glmmTMB, and the expression in a
# smooth of mgcv, which holds it as text.
#
# The levels of factor(land) or toupper(land) come from the rows too, and R gives new rows those
# of the fit (the `xlev` of model.frame()). lme4 does that for a factor but not for text, and
# brms only for the columns of the data: there the term itself is given the levels of the fit
# (maihda_call_with_fitted_levels()).

# Functions that take each row by itself, by construction: a term made of these alone needs
# no check, and neither does factor() of one, which gives a row the same label whichever rows
# come with it (but not the same code, so it is not one of them).
.maihda_rowwise_functions <- c(
  "I", "offset", "(", "+", "-", "*", "/", "^", "%%", "%/%",
  "<", "<=", ">", ">=", "==", "!=", "!", "&", "|", "is.na", "ifelse",
  "abs", "sqrt", "exp", "expm1", "log", "log2", "log10", "log1p",
  "round", "floor", "ceiling", "pmin", "pmax", "cbind", "as.numeric", "as.integer"
)

maihda_is_rowwise_call <- function(e, whole_term = FALSE) {
  if (!is.call(e)) {
    return(TRUE)
  }
  if (!is.name(e[[1L]])) {
    return(FALSE)
  }
  f <- as.character(e[[1L]])
  (f %in% .maihda_rowwise_functions ||
     (whole_term && length(e) == 2L && f %in% c("factor", "as.factor"))) &&
    all(vapply(as.list(e)[-1L], maihda_is_rowwise_call, logical(1)))
}

# The names in a call that may be columns. all.vars() passes over a function that is itself a
# call, and with it over `pop` in ecdf(pop)(age), and over the default arguments of a function
# written inside. The arguments themselves count here (see maihda_has_value()).
maihda_call_vars <- function(e) {
  if (is.name(e)) {
    # An argument left empty, as in m[, 2], is a name without text.
    return(setdiff(as.character(e), ""))
  }
  if (!is.call(e) && !is.pairlist(e)) {
    return(character(0))
  }
  parts <- as.list(e)
  if (is.call(e) && is.name(parts[[1L]])) parts <- parts[-1L]
  as.character(unique(unlist(lapply(parts, maihda_call_vars))))
}

# The value of the call `e` on `rows`, NULL where it cannot be evaluated.
maihda_eval_term <- function(e, rows, env) {
  suppressWarnings(suppressMessages(
    tryCatch(eval(e, rows, env), error = function(cnd) NULL)))
}

# Whether the call `e` has a value for each of `rows`, which may lack some of `columns`. A name in
# `e` need not stand for the column of that name: it may be the m of function(m) m / 2, of
# local({ m <- mean(age); ... }) or of cfg$m. One that does is not looked for anywhere else.
maihda_has_value <- function(e, rows, columns, env) {
  lacking <- setdiff(intersect(maihda_call_vars(e), columns), names(rows))
  if (length(lacking) > 0L) {
    env <- new.env(parent = env)
    for (v in lacking) {
      delayedAssign(v, stop("no such column"), assign.env = env)
    }
  }
  value <- maihda_eval_term(e, rows, env)
  !is.null(value) && NROW(value) == nrow(rows)
}

# Whether two evaluations of a term agree: numbers up to rounding, on the scale of `size`,
# anything else (a factor, text, dates) by its labels.
maihda_same_term_values <- function(x, ref, size = ref) {
  if (is.null(x) || is.null(ref) || NROW(x) != NROW(ref) || NCOL(x) != NCOL(ref)) {
    return(FALSE)
  }
  is_number <- function(v) is.numeric(v) || is.logical(v)
  if (!is_number(x) || !is_number(ref)) {
    return(identical(as.character(x), as.character(ref)))
  }
  x <- as.numeric(x)
  ref <- as.numeric(ref)
  size <- as.numeric(size)
  tol <- 1e-8 * max(0, abs(size[is.finite(size)]))
  identical(is.na(x), is.na(ref)) && all(x == ref | abs(x - ref) <= tol, na.rm = TRUE)
}

# The elements of a vector, or the rows of a matrix, at `i`.
maihda_values_at <- function(value, i) {
  if (is.matrix(value)) value[i, , drop = FALSE] else value[i]
}

# The parts of `rows` on which `e` has no value, NULL where the value it gives a row changes
# with the rows that come with it. It is tried on single rows: some of all, for each column the
# first that lacks it, and those with the smallest and the largest value of `e` and of each
# column. In the order of each of these it is also tried on the second and third fifth of the
# rows (a thousand at most): a part without the extremes, which a maximum could hide behind, and
# lopsided, so that the mean of evenly spread times cannot hide either. As factor(age > 65,
# labels = c("no", "yes")) needs every value of `e`, and other calls every value of a column,
# that part is also tried with a row of each value where these are few, and then without the
# smallest and without the largest of them. A part on which `e` stops, or has another number of
# rows (sapply() over two knots gives one row two), tells nothing of its other values; a call
# that has no value on any part is taken to need the others.
maihda_parts_without_value <- function(e, rows, env) {
  value <- maihda_eval_term(e, rows, env)
  n <- nrow(rows)
  if (is.null(value)) {
    return(list(rows))
  }
  if (NROW(value) != n) {
    return(NULL)
  }
  first <- if (is.matrix(value)) value[, 1L] else value
  vectors <- Filter(function(v) is.atomic(v) && is.null(dim(v)), c(list(first), as.list(rows)))
  # Text in the order its values appear in: by the alphabet order() is slow, or stops on
  # letters without a mark of their encoding. The other two types it does not take.
  sorted <- lapply(vectors, function(v) {
    coded <- typeof(v) %in% c("character", "complex", "raw")
    order(if (coded) match(v, v) else v, method = "radix")
  })
  # The first row of each value, from the smallest value to the largest.
  each <- Map(function(v, i) {
    i <- i[!is.na(v[i])]
    i[!duplicated(v[i])]
  }, vectors, sorted)
  few <- lengths(each) > 1L & lengths(each) <= min(n / 4, 1000)
  of_each <- unlist(each[few])
  from <- n %/% 5L + 1L
  fifths <- unique(round(seq(from, max(from, 3L * n %/% 5L), length.out = 1000L)))

  parts <- c(as.list(round(seq(1, n, length.out = 4L))),
             lapply(vectors, function(v) match(TRUE, is.na(v))))
  for (k in seq_along(vectors)) {
    i <- sorted[[k]][fifths]
    ends <- each[[k]][unique(c(1L, length(each[[k]])))]
    parts <- c(parts, as.list(ends), list(i))
    i <- union(i, of_each)
    if (length(of_each) > 0L && length(i) < n) {
      v <- vectors[[k]]
      parts <- c(parts, list(i), if (few[k]) lapply(ends, function(end) i[!v[i] %in% v[end]]))
    }
  }
  told <- FALSE
  without <- list()
  for (i in setdiff(lapply(parts, sort), list(integer(0)))) {
    part <- rows[i, , drop = FALSE]
    alone <- maihda_eval_term(e, part, env)
    if (is.null(alone) || NROW(alone) != length(i)) {
      without <- c(without, list(part))
    } else if (maihda_same_term_values(alone, maihda_values_at(value, i), size = value)) {
      told <- TRUE
    } else {
      return(NULL)
    }
  }
  if (told) without
}

maihda_term_needs_other_rows <- function(e, rows, env) {
  is.null(maihda_parts_without_value(e, rows, env))
}

# The call `e` with every constant it works out from `rows` written in: a part of it that
# does not have one value per row, as mean(age) or quantile(age, 0:4 / 4), becomes its value,
# and scale(), poly(), ns() and the like get their fitted basis as R gives it to a whole term
# (stats::makepredictcall()). That knows scale() by its bare name only and adds `center` and
# `scale` by name, so that scale(age, TRUE, FALSE) has to name its own first; on a basis from a
# function of the user's own it may stop. A `~`, as in the conditions of case_when(), has no
# value of its own.
maihda_write_constants <- function(e, rows, env) {
  if (!is.call(e) || !any(maihda_call_vars(e) %in% names(rows))) {
    return(e)
  }
  value <- if (!identical(e[[1L]], as.name("~"))) maihda_eval_term(e, rows, env)
  if (!is.null(value) && NROW(value) != nrow(rows)) {
    return(value)
  }
  head <- e[[1L]]
  from_package <- is.call(head) && is.name(head[[1L]]) &&
    as.character(head[[1L]]) %in% c("::", ":::")
  for (i in seq_along(e)) {
    if (is.call(e[[i]]) && !(i == 1L && from_package)) {
      e[i] <- list(maihda_write_constants(e[[i]], rows, env))
    }
  }
  if (!is.null(value)) {
    if (from_package) e[[1L]] <- head[[3L]]
    if (identical(e[[1L]], as.name("scale"))) {
      e <- tryCatch(match.call(base::scale, e), error = function(cnd) e)
    }
    e <- tryCatch(stats::makepredictcall(value, e), error = function(cnd) e)
    if (from_package) e[[1L]] <- head
  }
  e
}

# The call `e` for new rows, evaluated with `rows` of the fit beside them, which it needs:
# relevel(factor(land), ref = "north") stops without that level, and factor(land, labels =
# c("N", "S", "W")) needs all three lands and would give any other three their labels. Stops,
# naming the term `label`, where the new rows bring something the call has no value for, or
# something that moves the values of the fitted rows, as an unknown land moves the codes of
# as.integer(relevel(factor(land), ref = "north")).
maihda_call_beside_rows <- function(e, rows, env, label) {
  force(label)
  own <- maihda_eval_term(e, rows, env)
  evaluate <- function(...) {
    new <- structure(list(...), names = names(rows), row.names = seq_len(NROW(..1)),
                     class = "data.frame")
    new[] <- maihda_columns_as_fitted(new, rows)
    value <- tryCatch(
      eval(e, rbind(rows, new, make.row.names = FALSE), env),
      error = function(cnd) {
        stop("Cannot compute the formula term '", label, "' for the rows to predict: ",
             conditionMessage(cnd), call. = FALSE)
      })
    if (!maihda_same_term_values(maihda_values_at(value, seq_len(nrow(rows))), own)) {
      maihda_stop_needs_other_rows(label)
    }
    maihda_values_at(value, nrow(rows) + seq_len(nrow(new)))
  }
  as.call(c(list(evaluate), lapply(names(rows), as.name)))
}

maihda_stop_needs_other_rows <- function(labels) {
  stop("Cannot compute the formula term(s) '", paste(labels, collapse = "', '"), "' for ",
       "rows the model was not fitted on, because a row's value depends on the other ",
       "rows of the data. Compute such a term as a column of the data before fitting, ",
       "and use that column in the formula.", call. = FALSE)
}

# What has to be evaluated for a fit's variable to have its fitted meaning on `newdata`:
#   * `e`, the fit's own call for it (its "predvars" entry), where that takes each row by
#     itself, where `newdata` is the data the fit was given, or where it lacks a column that `e`
#     needs (the engine or the caller says so);
#   * `e` with the constants of the fitted data written in (maihda_write_constants()), beside the
#     fitted rows where it has no value without some of these (maihda_call_beside_rows());
#   * the values the fit holds, where `newdata` is the rows it holds;
#   * NULL where none of these will do, because a row's value depends on the other rows in
#     another way: rank(age), ave(age, school), a function of the user's own.
# `stored` is the column the fit holds for the variable, `frame` the rows it holds, and `given`
# the data it was given, NULL where they cannot be found (looked up only for a call that has to
# be tried). The constants are taken from those, then from `frame` where it has the raw columns,
# then from `newdata`, which often is the data of a fit made outside the package; they count
# only where they reproduce `stored`, so a fit that holds no values (nlme's) has none.
maihda_term_for_rows <- function(e, stored, newdata, given, frame, env) {
  if (maihda_is_rowwise_call(e, whole_term = TRUE)) {
    return(e)
  }
  columns <- intersect(maihda_call_vars(e), c(names(given), names(frame), names(newdata)))
  here <- intersect(columns, names(newdata))
  has_columns <- function(rows) is.data.frame(rows) && all(columns %in% names(rows))
  has_value <- function(call, rows) maihda_has_value(call, rows, columns, env)
  if (!has_columns(given)) given <- NULL
  # Where in `rows` the rows are that the fit holds.
  held <- function(rows) {
    if (identical(attr(rows, "row.names"), attr(frame, "row.names"))) {
      seq_len(nrow(rows))
    } else {
      match(rownames(frame), rownames(rows))
    }
  }
  sources <- lapply(Filter(has_columns, list(given, frame, newdata)), function(rows) {
    rows <- as.data.frame(rows)[columns]
    # One row alone is its own mean, maximum and rank.
    if (nrow(rows) == 1L) rows[c(1L, 1L), , drop = FALSE] else rows
  })
  if (length(here) == 0L || length(sources) == 0L) {
    return(e)
  }
  for (rows in sources) {
    kept <- maihda_write_constants(e, rows, env)
    # R evaluates a term on all rows it is given, and those it then leaves out may be the only
    # ones with a level that the call names. brms may number the rows it keeps anew: these are
    # then known by their columns alone.
    among_all <- maihda_values_at(maihda_eval_term(kept, rows, env), held(rows))
    fitted <- if (has_columns(frame)) frame[columns] else rows[held(rows), , drop = FALSE]
    without <- if (maihda_same_term_values(among_all, stored) ||
                   maihda_same_term_values(maihda_eval_term(kept, fitted, env), stored)) {
      maihda_parts_without_value(kept, rows, env)
    }
    if (!is.null(without)) {
      needed <- intersect(columns, maihda_call_vars(kept))
      # A column that `newdata` lacks may only share its name with something in the call.
      if (!all(needed %in% here) && has_value(kept, rows[intersect(needed, here)])) {
        needed <- intersect(needed, here)
      }
      if (length(without) == 0L && (!all(needed %in% here) || has_value(kept, newdata))) {
        return(kept)
      }
      beside <- maihda_call_beside_rows(kept, rows[needed], env, maihda_frame_label(e))
      if (!identical(e[[1L]], as.name("offset"))) {
        return(beside)
      }
      # The engines read an offset off the formula, which has no place for a function: the call
      # has to give the new rows the same values without the others.
      alone <- if (maihda_term_needs_other_rows(e, rows, env)) kept else e
      if (all(needed %in% here) && !maihda_same_term_values(maihda_eval_term(alone, newdata, env),
                                                            eval(beside, newdata, env))) {
        return(NULL)
      }
      return(alone)
    }
    if (identical(kept, e)) {
      break
    }
  }
  if (length(here) < length(columns) && !has_value(e, newdata)) {
    return(e)
  }
  # Without the fit's data or raw columns, a small `newdata` cannot show that `e` is row-wise.
  if ((!is.null(given) || has_columns(frame) || identical(kept, e)) &&
      !maihda_term_needs_other_rows(e, sources[[1L]], env)) {
    return(e)
  }

  # `newdata` may be the fit's own rows: all it was given, or those it holds.
  newdata <- as.data.frame(newdata)[here]
  same_rows <- function(rows) {
    nrow(rows) == nrow(newdata) && all(mapply(maihda_same_term_values, newdata, rows[here]))
  }
  if (maihda_same_term_values(maihda_eval_term(e, newdata, env), stored)) {
    return(e)
  }
  if (is.null(stored)) {
    return(if (!is.null(given) && same_rows(sources[[1L]])) e)
  }
  if (!is.null(given)) {
    rows <- sources[[1L]]
    value <- maihda_eval_term(e, rows, env)
    if (maihda_same_term_values(maihda_values_at(value, held(rows)), stored)) {
      if (same_rows(rows)) return(e)
      if (same_rows(rows[held(rows), , drop = FALSE])) return(stored)
    }
  }
  if (has_columns(frame) && same_rows(frame[columns])) {
    return(stored)
  }
  NULL
}

# The value `x` of the term `label` on new rows with the levels of `held`, the fit's own column,
# in their order and with its contrasts.
maihda_with_fitted_levels <- function(x, held, label) {
  x <- as.character(x)
  new <- setdiff(x, c(levels(held), NA))
  if (length(new) > 0L) {
    stop("The formula term '", label, "' has a level in the rows to predict that the model was ",
         "not fitted on: ", paste(utils::head(new, 5L), collapse = ", "), ".", call. = FALSE)
  }
  x <- factor(x, levels = levels(held), exclude = NULL, ordered = is.ordered(held))
  attr(x, "contrasts") <- attr(held, "contrasts")
  x
}

# The columns `new` of the rows to predict as those of the fit, `held`, are. brms makes a factor of
# every text and logical column, and ifelse(land == "south", "other", land) would take its codes;
# it writes zero__ for a missing value.
maihda_columns_as_fitted <- function(new, held) {
  Map(function(x, own) {
    if (!is.factor(x)) {
      return(x)
    }
    if ("zero__" %in% setdiff(levels(x), own)) x <- factor(x, setdiff(levels(x), "zero__"))
    if (is.character(own)) as.character(x) else if (is.logical(own)) as.logical(x) else x
  }, new, held)
}

# The call `e` of the term `label`, a factor or text, for new rows: evaluated on its columns as
# `frame`, that of the fit, has them, and with the levels that the term has there.
maihda_call_with_fitted_levels <- function(e, label, frame) {
  held <- as.factor(frame[[label]])[0L]
  is_level <- function(v) is.factor(v) || is.character(v) || is.logical(v)
  own <- frame[intersect(maihda_level_columns(frame, is_level), maihda_call_vars(e))]
  if (length(own) == 0L) {
    return(as.call(list(maihda_with_fitted_levels, e, held, label)))
  }
  evaluate <- function(...) {
    columns <- maihda_columns_as_fitted(stats::setNames(list(...), names(own)), own)
    value <- as.character(eval(e, columns, parent.frame()))
    # paste("in", land) makes "in NA" of a missing land.
    value[!value %in% levels(held) & Reduce(`|`, lapply(columns, is.na))] <- NA
    maihda_with_fitted_levels(value, held, label)
  }
  as.call(c(list(evaluate), lapply(names(own), as.name)))
}

# The names of the columns of `frame` that hold levels: factors and, by default, text.
maihda_level_columns <- function(frame, is_level = function(v) is.factor(v) || is.character(v)) {
  names(frame)[vapply(frame, is_level, logical(1))]
}

# The model frame of `tt` on `rows`, each factor or text in it with the levels it has in `frame`,
# that of the fit. By `xlev`, R would warn where a term has contrasts of its own.
maihda_frame_with_fitted_levels <- function(tt, rows, frame) {
  mf <- stats::model.frame(tt, rows, na.action = stats::na.pass)
  for (label in intersect(maihda_level_columns(frame), maihda_level_columns(mf))) {
    mf[[label]] <- maihda_with_fitted_levels(mf[[label]], as.factor(frame[[label]])[0L], label)
  }
  mf
}

# The calls by which a terms object evaluates its variables on new rows.
maihda_term_calls <- function(tt) {
  as.list(if (is.null(attr(tt, "predvars"))) attr(tt, "variables") else attr(tt, "predvars"))[-1L]
}

# The columns of `rows` that stand in a factor or text term of the fit `model` where that has no
# level of the fit, as `code` in factor(code) does on a grid that holds it at its mean.
maihda_columns_without_level <- function(model, rows) {
  fit <- maihda_fit_terms(model)
  env <- environment(fit$terms)
  if (is.null(env)) env <- globalenv()
  without <- Map(function(var, call) {
    held <- fit$frame[[maihda_frame_label(var)]]
    columns <- maihda_call_vars(var)
    if (!is.call(var) || !(is.factor(held) || is.character(held)) ||
        !all(columns %in% names(rows))) {
      return(NULL)
    }
    value <- maihda_eval_term(call, rows, env)
    if (is.null(value) || !all(as.character(value) %in% levels(as.factor(held)))) columns
  }, as.list(attr(fit$terms, "variables"))[-1L], maihda_term_calls(fit$terms))
  unique(unlist(without))
}

# The terms object `tt` of a fit with its variables as they have to be evaluated for the rows
# of `newdata` (maihda_term_for_rows()) in its "predvars": `tt` itself where nothing has to
# change. `which` picks the variables, by default all but the response. `fitted_levels` names
# the terms that get the levels of the fit in their order, which a call like factor(land) or
# reorder(land, age) takes from the rows, and are evaluated on the columns as the fit has them.
# Stops where a variable has no value for those rows.
maihda_terms_for_rows <- function(tt, newdata, given, frame, which = NULL,
                                  fitted_levels = character(0)) {
  if (!is.data.frame(newdata) || nrow(newdata) == 0L) {
    return(tt)
  }
  vars <- as.list(attr(tt, "variables"))[-1L]
  calls <- maihda_term_calls(tt)
  if (is.null(which)) {
    which <- setdiff(seq_along(vars), attr(tt, "response"))
  }
  env <- environment(tt)
  if (is.null(env)) env <- globalenv()
  lost <- character(0)
  changed <- FALSE
  for (i in which) {
    # A call with its basis filled in (?makepredictcall), as scale(age, center = 45.2,
    # scale = 11.3) for the formula's scale(age), takes each row by itself.
    if (is.call(calls[[i]]) && !identical(calls[[i]], vars[[i]]) &&
        all(vapply(as.list(calls[[i]])[-1L], maihda_is_rowwise_call, logical(1)))) {
      next
    }
    label <- maihda_frame_label(vars[[i]])
    new <- maihda_term_for_rows(calls[[i]], frame[[label]], newdata, given, frame, env)
    # lme4 and brms read an offset off the formula, where its values cannot stand for it.
    if (is.null(new) || (i %in% attr(tt, "offset") && !is.call(new))) {
      lost <- c(lost, label)
      next
    }
    if (is.call(new) && label %in% fitted_levels) {
      new <- maihda_call_with_fitted_levels(new, label, frame)
    }
    if (!identical(new, calls[[i]])) {
      calls[i] <- list(new)
      changed <- TRUE
    }
  }
  if (length(lost) > 0L) {
    maihda_stop_needs_other_rows(lost)
  }
  if (changed) {
    attr(tt, "predvars") <- as.call(c(list(quote(list)), calls))
  }
  tt
}

# `e` with each call in it that reads as one of `from` replaced by the element of `to` beside
# it. Calls are compared by their text, as a frame names its columns: lme4 holds a term more
# than once, and only in some of the copies does function(u) u / max(age) keep the empty
# element that R's parser puts after its body.
maihda_swap_calls <- function(e, from, to) {
  labels <- vapply(from, maihda_frame_label, "")
  swap <- function(e) {
    hit <- match(maihda_frame_label(e), labels)
    if (!is.na(hit)) {
      return(to[[hit]])
    }
    for (i in seq_along(e)) {
      if (is.call(e[[i]])) e[i] <- list(swap(e[[i]]))
    }
    e
  }
  if (is.call(e)) swap(e) else e
}

# The terms object a fit evaluates new rows with and the rows it holds, for
# maihda_terms_for_rows(); NULL for a fit without a terms object.
maihda_fit_terms <- function(model) {
  if (inherits(model, "merMod")) {
    return(list(terms = attr(model@frame, "terms"), frame = model@frame))
  }
  if (inherits(model, "brmsfit")) {
    return(list(terms = attr(model$data, "terms"), frame = model$data))
  }
  if (is.list(model) && inherits(model$terms, "terms")) {
    frame <- model$model
    if (!is.data.frame(frame)) {
      frame <- tryCatch(stats::model.frame(model), error = function(e) NULL)
    }
    return(list(terms = model$terms, frame = if (is.data.frame(frame)) frame))
  }
  NULL
}

# The data a fit was given, NULL where they cannot be found: what `data` of its call stands
# for in the environment of its formula. A brms fit has no call; fit_maihda() binds the data it
# hands brms as `data` in that environment.
maihda_fit_data <- function(model) {
  if (inherits(model, "brmsfit")) {
    f <- model$formula$formula
    env <- if (inherits(f, "formula")) environment(f)
    data <- if (!is.null(env)) get0("data", envir = env, inherits = FALSE)
  } else {
    env <- environment(maihda_fit_terms(model)$terms)
    call <- if (inherits(model, "merMod")) stats::getCall(model) else model$call
    data <- tryCatch(eval(call$data, if (is.null(env)) globalenv() else env),
                     error = function(e) NULL)
  }
  if (is.data.frame(data)) data
}

# The engine fit `model` as the rows of `newdata` are to be predicted from it: `model` itself
# where no term needs it, else a copy whose terms hold the constants of the fitted data (see
# the top of this file). Stops, naming them, for terms that have no value on those rows. Only
# for predictions: a copy's formula can hold a number where the fit's holds mean(pop).
maihda_with_fitted_constants <- function(model, newdata, given = maihda_fit_data(model)) {
  fit <- maihda_fit_terms(model)
  if (is.null(fit$terms) || !is.data.frame(newdata) || nrow(newdata) == 0L) {
    return(model)
  }
  for_rows <- function(tt, ...) maihda_terms_for_rows(tt, newdata, given, fit$frame, ...)
  calls <- function(tt, of) as.list(attr(tt, of))[-1L]

  if (inherits(model, "merMod")) {
    # lme4 gives a factor the levels of the fit, but not text. A grouping factor may have
    # levels the fit does not know.
    text <- setdiff(maihda_level_columns(fit$frame, is.character), names(model@flist))
    tt <- for_rows(fit$terms, fitted_levels = text)
    if (identical(tt, fit$terms)) {
      return(model)
    }
    from <- calls(fit$terms, "predvars")
    to <- calls(tt, "predvars")
    for (part in c("predvars.fixed", "predvars.random")) {
      attr(tt, part) <- maihda_swap_calls(attr(tt, part), from, to)
    }
    offsets <- attr(tt, "offset")
    if (!identical(from[offsets], to[offsets])) {
      # predict() evaluates an offset as the formula has it. It also reads the names of the
      # frame's fixed columns off the formula, unless the terms hold them as an lmer fit's do.
      f <- attr(model@frame, "formula")
      if (is.null(attr(tt, "varnames.fixed"))) {
        attr(tt, "varnames.fixed") <- vapply(
          calls(stats::terms(maihda_nobars(f)), "variables"), maihda_frame_label, "")
      }
      f[[length(f)]] <- maihda_swap_calls(f[[length(f)]], from[offsets], to[offsets])
      attr(model@frame, "formula") <- f
    }
    attr(model@frame, "terms") <- tt
  } else if (inherits(model, "brmsfit")) {
    # brms takes the levels of a term, and their order, from the new rows.
    attr(model$data, "terms") <- for_rows(fit$terms,
                                          fitted_levels = maihda_level_columns(fit$frame))
    # brms evaluates an offset again from the formula, on the rows it kept, and holds no
    # column of it.
    f <- model$formula$formula
    fixed <- tryCatch(stats::terms(maihda_nobars(f)), error = function(e) NULL)
    offsets <- attr(fixed, "offset")
    if (length(offsets) > 0L) {
      from <- calls(fixed, "variables")
      frame <- model$data
      for (v in from[offsets]) {
        frame[[maihda_frame_label(v)]] <- maihda_eval_term(v, model$data, environment(f))
      }
      tt <- maihda_terms_for_rows(fixed, newdata, model$data, frame, which = offsets)
      if (!identical(tt, fixed)) {
        f[[length(f)]] <- maihda_swap_calls(f[[length(f)]], from[offsets],
                                            calls(tt, "predvars")[offsets])
        model$formula$formula <- f
      }
    }
  } else {
    # A clm has terms of their own for its scale and nominal formulas, and mgcv predicts from
    # `pterms`.
    for (part in intersect(c("terms", "S.terms", "nom.terms", "pterms"), names(model))) {
      tt <- for_rows(model[[part]])
      if (!identical(tt, model[[part]])) {
        # predict() of a clm or a gam evaluates an offset as the terms name it, not by
        # "predvars".
        for (i in attr(tt, "offset") + 1L) {
          attr(tt, "variables")[[i]] <- attr(tt, "predvars")[[i]]
        }
        model[[part]] <- tt
      }
    }
  }
  model
}

# The outcome of `model` in the rows of `newdata` where its expression takes a constant from
# the data, as I(y > median(y)) does: its values with the constant of the fitted data. NULL
# where the expression can be evaluated as it stands.
maihda_outcome_for_rows <- function(model, newdata) {
  fit <- maihda_fit_terms(model)
  response <- attr(fit$terms, "response")
  if (is.null(response) || response == 0L) {
    return(NULL)
  }
  tt <- maihda_terms_for_rows(fit$terms, newdata, maihda_fit_data(model), fit$frame,
                              which = response)
  if (identical(tt, fit$terms)) {
    return(NULL)
  }
  outcome <- attr(tt, "predvars")[[response + 1L]]
  if (is.call(outcome)) maihda_eval_term(outcome, newdata, environment(tt)) else outcome
}
