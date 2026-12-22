# Parse parameter-specific MPT regression formulas ----------------------------

#' Parse MPT regression formulas
#'
#' Normalize a one-sided formula or a list of parameter-specific formulas.
#' @param formula A formula or formula list accepted by [fit_mpt()].
#' @param model_frame A compiled MPT model frame.
#' @param ... Additional arguments passed to methods.
#' @return A `parsed_mpt_formula` list of one-sided formulas, parameter names,
#'   and parameter indices.
#' @template api-status
#' @keywords internal

parse_mpt_formula <- function(formula, model_frame, ...) {
  UseMethod("parse_mpt_formula", formula)
}

#' @method parse_mpt_formula formula
#' @rdname parse_mpt_formula
#' @export

parse_mpt_formula.formula <- function(formula, model_frame, ...) {


  if(length(formula) != 2L) {
    stop(
      "A single formula must be one-sided and is used as the default for all free MPT parameters."
      , call. = FALSE
    )
  }

  free_parameter_names <- model_frame$parameter_names[model_frame$free_param_idx]

  formulas <- rep(list(formula), length(free_parameter_names))
  names(formulas) <- free_parameter_names

  structure(
    list(
      formulas          = formulas
      , parameter_names = free_parameter_names
      , parameter_idx   = as.integer(model_frame$free_param_idx)
    ),
    class = "parsed_mpt_formula"
  )
}

#' @method parse_mpt_formula list
#' @rdname parse_mpt_formula
#' @export

parse_mpt_formula.list <- function(formula, model_frame, ...) {

  if(length(formula) == 0L) {
    stop("'formula' must not be an empty list.", call. = FALSE)
  }

  if(!all(vapply(formula, inherits, logical(1L), what = "formula"))) {
    stop(
      "Every element of a formula list must be a formula."
      , call. = FALSE
    )
  }

  # Formula-LHS syntax is the only naming mechanism.

  if(!is.null(names(formula)) && any(nzchar(names(formula)))) {
    stop(
      "Do not name elements of a formula list. "
      , "Use a one-sided formula for the default and formulas such as "
      , "'d ~ condition' for parameter-specific overrides."
      , call. = FALSE
    )
  }

  formula_length <- vapply(formula, length, integer(1L))

  if(any(!formula_length %in% c(2L, 3L))) {
    stop(
      "Each formula must either be one-sided ('~ ...') or have the form "
      , "'parameter ~ ...'."
      , call. = FALSE
    )
  }

  is_default <- formula_length == 2L

  if(sum(is_default) != 1L) {
    stop(
      "A formula list must contain exactly one one-sided default formula."
      , call. = FALSE
    )
  }

  default_formula <- formula[[which(is_default)]]
  override_formulas <- formula[!is_default]

  free_parameter_names <- model_frame$parameter_names[model_frame$free_param_idx]

  # Start with the default for every free parameter.
  formulas <- rep(list(default_formula), length(free_parameter_names))
  names(formulas) <- free_parameter_names


  if(length(override_formulas)) {

    override_parameter_names <- vapply(
      override_formulas
      , function(x) {
        lhs <- x[[2L]]

        if(!is.symbol(lhs)) {
          stop(
            "The left-hand side of a parameter-specific formula must be a single MPT parameter name, e.g. 'd ~ condition'."
            , call. = FALSE
          )
        }
        as.character(lhs)
      }
      , FUN.VALUE = character(1L)
    )

    # Check for duplicated parameters
    duplicated_parameters <- unique(
      override_parameter_names[duplicated(override_parameter_names)]
    )

    if(length(duplicated_parameters)) {
      stop(
        "Multiple formulas were supplied for MPT parameter"
        , if(length(duplicated_parameters) > 1L) "s " else " "
        , paste(encodeString(duplicated_parameters, quote = "'"), collapse = ", ")
        , "."
        , call. = FALSE
      )
    }

    # Check for unknown parameters
    unknown_parameters <- setdiff(override_parameter_names, free_parameter_names)

    if(length(unknown_parameters)) {
      stop(
        "Formula",
        , if(length(unknown_parameters) > 1L) "s refer" else " refers"
        , " to unknown or constant MPT parameter"
        , if(length(unknown_parameters) > 1L) "s " else " "
        , paste(encodeString(unknown_parameters, quote = "'"), collapse = ", ")
        , "."
        , call. = FALSE
      )
    }

    # Internally, the compiler only sees one-sided formulas. The LHS merely
    # selects which MPT parameter the formula belongs to.
    override_formulas <- lapply(override_formulas, FUN = rhs_formula)

    formulas[override_parameter_names] <- override_formulas
  }

  structure(
    list(
      formulas          = formulas
      , parameter_names = free_parameter_names
      , parameter_idx   = as.integer(model_frame$free_param_idx)
    ),
    class = "parsed_mpt_formula"
  )
}


#' @method parse_mpt_formula default
#' @rdname parse_mpt_formula
#' @export

parse_mpt_formula.default <- function(formula, model_frame, ...) {
  stop(
    "'formula' must be a formula or a list of formulas."
    , call. = FALSE
  )
}


# Helpers ----

#' @keywords internal

rhs_formula <- function(x) {
  formula(delete.response(terms(x)))
}

