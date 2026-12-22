# Measurement-formula support for the fixed EIV likelihood.
# These functions parse syntax and validate data; they do not fit a model.

#' Half-scaled sum contrasts for a binary SDT factor
#'
#' The first factor level receives +0.5 and the second -0.5. The intercept
#' is added separately by model.matrix() and remains 1. With contrasts = FALSE,
#' return the ordinary, unscaled indicator matrix, following R's convention.
#' @param n Two factor levels, or the number 2.
#' @param contrasts Whether to return contrasts rather than indicators.
#' @param sparse Whether to return a sparse matrix.
#' @template api-status
#' @export
contr_dprime <- function(n, contrasts = TRUE, sparse = FALSE) {
  out <- stats::contr.sum(n, contrasts = contrasts, sparse = sparse)
  if(nrow(out) != 2L) {
    stop("SDT contrasts require exactly two factor levels.", call. = FALSE)
  }
  if(contrasts) out * .5 else out
}

.eiv_text <- function(x) paste(deparse(x, width.cutoff = 100L), collapse = " ")

.eiv_unwrap <- function(x) {
  while(is.call(x) && identical(x[[1L]], as.name("(")) && length(x) == 2L) {
    x <- x[[2L]]
  }
  x
}

.eiv_is_call <- function(x, name) {
  is.call(x) && identical(x[[1L]], as.name(name))
}

# Exact argument names; named arguments are matched before positional ones.
.eiv_arguments <- function(x, expected, fail) {
  args <- as.list(x)[-1L]
  labels <- names(args)
  if(is.null(labels)) labels <- rep.int("", length(args))
  missing <- vapply(seq_along(args), FUN = function(i) {
    identical(unname(args[i]), unname(alist(. = )))
  }, FUN.VALUE = logical(1L))
  if(length(args) != length(expected) || any(missing)) {
    fail(sprintf("`%s()` requires exactly these arguments: %s."
      , as.character(x[[1L]]), paste(expected, collapse = ", ")))
  }
  named <- nzchar(labels)
  if(any(!labels[named] %in% expected) || anyDuplicated(labels[named])) {
    fail(sprintf("Invalid or repeated argument name in `%s`; use %s."
      , .eiv_text(x), paste(expected, collapse = ", ")))
  }
  positions <- match(labels, expected)
  positions[!named] <- setdiff(seq_along(expected), positions[named])
  setNames(args[match(seq_along(expected), positions)], expected)
}

.eiv_count_expression <- function(x, fail) {
  x <- .eiv_unwrap(x)
  if(is.symbol(x)) return(invisible(NULL))
  if(is.numeric(x) && length(x) == 1L && is.finite(x)) {
    return(invisible(NULL))
  }
  if((.eiv_is_call(x, "+") || .eiv_is_call(x, "-")) &&
     length(x) %in% c(2L, 3L)) {
    invisible(lapply(as.list(x)[-1L], .eiv_count_expression, fail = fail))
    return(invisible(NULL))
  }
  fail(sprintf(paste0("Unsupported count expression `%s`. Use a column, a numeric "
    , "constant, or sums/differences such as `k + e`; compute other expressions in `data` first.")
    , .eiv_text(x)))
}

#' Parse one EIV measurement formula
#'
#' Accepted forms (the intercept may also be written explicitly as `1 +`):
#' * `Binomial(k, n) ~ dprime(visibility, by = stimulus)`
#' * `Binomial(k, n) ~ dprime(task, by = target) + dprime(conditioning, by = cue)`
#'
#' `Binomial()` and `dprime()` are syntax markers and are never evaluated.
#' Counts may use data columns, numeric constants, parentheses and `+`/`-`.
#' `by` must be a named argument identifying a single two-level factor column.
#' The existing backend supplies subject-specific criteria and latent effects;
#' additional predictors, interactions, grouping terms and removal of the
#' criterion intercept are unsupported at this stage and produce errors.
#'
#' @param formula A two-sided measurement formula.
#' @return A `parsed_eiv_formula` containing the component, response expressions,
#'   named contrast columns, intercept flag and original formula.
#' @template api-status
#' @export
parse_eiv_formula <- function(formula) {
  if(!inherits(formula, "formula") || length(formula) != 3L) {
    stop("Supply a two-sided measurement formula: `Binomial(k, n) ~ dprime(visibility, by = stimulus)`.", call. = FALSE)
  }
  fail <- function(message) {
    stop(sprintf("EIV measurement formula `%s`: %s", .eiv_text(formula), message), call. = FALSE)
  }
  lhs <- .eiv_unwrap(formula[[2L]])
  if(!.eiv_is_call(lhs, "Binomial")) {
    fail("The left-hand side must be `Binomial(successes, trials)`. This parser handles measurement formulas only.")
  }
  response <- .eiv_arguments(lhs, c("successes", "trials"), fail)
  invisible(lapply(response, .eiv_count_expression, fail = fail))

  parse_rhs <- function(x) {
    x <- .eiv_unwrap(x)
    if(.eiv_is_call(x, "+") && length(x) == 3L) {
      return(c(parse_rhs(x[[2L]]), parse_rhs(x[[3L]])))
    }
    if(is.numeric(x) && length(x) == 1L && isTRUE(x == 1)) {
      return(setNames(character(), character()))
    }
    if(!.eiv_is_call(x, "dprime")) {
      fail(sprintf(paste0("Unsupported term `%s`. The current likelihood accepts only additive "
        , "`dprime(latent, by = column)` terms and an intercept. Additional predictors, "
        , "interactions, random-effect terms and intercept removal are not supported.")
        , .eiv_text(x)))
    }
    args <- .eiv_arguments(x, c("latent", "by"), fail)
    if(!"by" %in% names(as.list(x)[-1L])) {
      fail(sprintf("Name the contrast argument: `dprime(%s, by = column)`."
        , .eiv_text(args$latent)))
    }
    if(!is.symbol(args$latent) || !is.symbol(args$by)) {
      fail(sprintf("`%s` must name one latent effect and one data column; for example, `dprime(visibility, by = stimulus)`."
        , .eiv_text(x)))
    }
    setNames(as.character(args$by), as.character(args$latent))
  }
  effects <- parse_rhs(formula[[3L]])
  if(anyDuplicated(names(effects))) {
    fail("Each latent effect must occur exactly once; remove the repeated `dprime()` term.")
  }
  if(setequal(names(effects), "visibility")) {
    component <- "visibility"
    effects <- effects["visibility"]
  } else if(setequal(names(effects), c("task", "conditioning"))) {
    component <- "conditioning"
    effects <- effects[c("task", "conditioning")]
  } else {
    fail(paste0("Use either `dprime(visibility, by = stimulus)` or both "
      , "`dprime(task, by = target) + dprime(conditioning, by = cue)`. "
      , "These latent names identify the fixed roles in the Stan model."))
  }
  if(anyDuplicated(unname(effects))) {
    fail("Task and conditioning effects require distinct contrast columns; they cannot use the same `by` column.")
  }
  structure(list(
    component = component, response = response, effects = effects
    , intercept = TRUE, formula = formula
  ), class = "parsed_eiv_formula")
}

#' Validate the data for one EIV measurement formula
#'
#' No rows are dropped or reordered. Each `by` column must be a factor with
#' exactly two declared levels. [contr_dprime()] codes the first level +0.5 and
#' the second -0.5, overriding global options and existing contrast attributes.
#' Unused levels are retained. Constants are expanded to the number of rows,
#' so `Binomial(response, 1)` also works for trial-level data. Counts of zero
#' trials are allowed. Symbols are resolved strictly in `data`, never in the
#' formula environment. Count arithmetic uses doubles before integer conversion.
#'
#' The result is an intermediate frame, not Stan data: the backend still
#' requires aggregation, group alignment and construction of the common
#' five-column SDT design matrix before fitting.
#' Structural regression formulas and distribution/bound choices are separate.
#'
#' @param formula A measurement formula accepted by [parse_eiv_formula()].
#' @param data A data frame containing response and contrast columns.
#' @param row_id Original row numbers used in validation messages after subsetting.
#' @return An `eiv_formula_frame` with the parsed formula, integer `k`/`n`,
#'   a numeric `by` matrix whose columns identify the latent effects, and
#'   `contrasts`, the level-to-contrast matrices indexed by latent effect.
#' @template api-status
#' @export
eiv_formula_frame <- function(formula, data, row_id = seq_len(nrow(data))) {
  parsed <- parse_eiv_formula(formula)
  component <- parsed$component
  fail <- function(message) {
    stop(sprintf("EIV %s data: %s", component, message), call. = FALSE)
  }
  if(!is.data.frame(data) || nrow(data) < 1L ||
     anyNA(names(data)) || any(!nzchar(names(data))) || anyDuplicated(names(data))) {
    fail("Supply a nonempty data frame with unique, nonempty column names.")
  }
  if(!is.numeric(row_id) || length(row_id) != nrow(data) ||
     anyNA(row_id) || any(!is.finite(row_id) | row_id < 1 | row_id != floor(row_id))) {
    fail("'row_id' must contain one positive integer row number per data row.")
  }
  rows <- function(bad) {
    index <- row_id[which(bad)]
    paste0(paste(head(index, 6L), collapse = ", "), if(length(index) > 6L) ", ..." else "")
  }
  column <- function(name) {
    if(!name %in% names(data)) fail(sprintf("Column `%s` is missing from `data`.", name))
    x <- data[[name]]
    if(!is.numeric(x) || !is.null(dim(x)) || length(x) != nrow(data)) {
      fail(sprintf("Column `%s` must be a numeric vector with one value per row.", name))
    }
    if(any(!is.finite(x))) {
      fail(sprintf("Column `%s` contains missing or non-finite values at row(s) %s; no rows are dropped automatically."
        , name, rows(!is.finite(x))))
    }
    as.double(x)
  }
  evaluate_count <- function(x) {
    x <- .eiv_unwrap(x)
    if(is.symbol(x)) return(column(as.character(x)))
    if(is.numeric(x)) return(rep(as.double(x), nrow(data)))
    left <- evaluate_count(x[[2L]])
    if(length(x) == 2L) {
      return(if(.eiv_is_call(x, "+")) left else -left)
    }
    right <- evaluate_count(x[[3L]])
    if(.eiv_is_call(x, "+")) left + right else left - right
  }
  counts <- lapply(parsed$response, FUN = function(expr) {
    x <- evaluate_count(expr)
    bad <- !is.finite(x) | x < 0 | x != floor(x) | x > .Machine$integer.max
    if(any(bad)) {
      fail(sprintf("`%s` must yield finite, nonnegative integer counts no larger than %s; invalid row(s): %s."
        , .eiv_text(expr), .Machine$integer.max, rows(bad)))
    }
    as.integer(x)
  })
  if(any(counts$successes > counts$trials)) {
    fail(sprintf("Successes exceed trials at row(s) %s. The second `Binomial()` argument is the total, not the failure count; use `k + e` if needed."
      , rows(counts$successes > counts$trials)))
  }
  contrasts <- lapply(parsed$effects, FUN = function(name) {
    if(!name %in% names(data)) fail(sprintf("Column `%s` is missing from `data`.", name))
    x <- data[[name]]
    if(!is.factor(x) || !is.null(dim(x)) || length(x) != nrow(data)) {
      fail(sprintf("Contrast column `%s` must be a factor with exactly two levels; set their order explicitly with `factor(..., levels = c(positive, negative))`."
        , name))
    }
    if(nlevels(x) != 2L || anyNA(levels(x))) {
      fail(sprintf("Contrast column `%s` must have exactly two nonmissing declared levels; found %s. Keep both intended levels when subsetting."
        , name, nlevels(x)))
    }
    if(anyNA(x)) {
      fail(sprintf("Contrast column `%s` contains missing values at row(s) %s; no rows are dropped automatically."
        , name, rows(is.na(x))))
    }
    contr_dprime(levels(x))
  })
  by <- Map(function(name, contrast) {
    design <- stats::model.matrix(
      ~ x, data = data.frame(x = data[[name]])
      , contrasts.arg = list(x = contrast)
    )
    unname(design[, 2L])
  }, parsed$effects, contrasts)
  structure(list(
    formula = parsed, k = counts$successes, n = counts$trials
    , by = do.call(cbind, by), contrasts = contrasts
  ), class = "eiv_formula_frame")
}
