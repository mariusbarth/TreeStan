

# ------------------------------------------------------------------------------
# Compile formulas into model matrices


#' @keywords internal
compile_mpt_formula <- function(x, data, ...) {
  UseMethod("compile_mpt_formula", x)
}


#' @method compile_mpt_formula parsed_mpt_formula
#' @keywords internal

compile_mpt_formula.parsed_mpt_formula <- function(
    x
    , data
    , ...
) {

  data <- as.data.frame(
    data
    , make.names = FALSE
  )

  n_obs <- nrow(data)
  n_params <- length(x$parameter_names)


  # Storage ------------------------------------------------------------------

  fixed_formulas <- vector(
    "list"
    , n_params
  )

  random_formulas <- vector(
    "list"
    , n_params
  )

  names(fixed_formulas) <- x$parameter_names
  names(random_formulas) <- x$parameter_names


  # Store design columns by name. This allows different parameter-specific
  # formulas while constructing only one union X and one union Z.

  X_columns <- list()
  Z_columns <- list()

  beta_terms <- vector(
    "list"
    , n_params
  )

  re_terms_by_parameter <- vector(
    "list"
    , n_params
  )

  names(beta_terms) <- x$parameter_names
  names(re_terms_by_parameter) <- x$parameter_names


  # One grouping factor for now ---------------------------------------------

  group_name <- NULL
  group_values <- NULL


  # Helper: add columns to union design matrix -------------------------------

  add_design_columns <- function(
    store
    , matrix
    , what
  ) {

    if(!ncol(matrix)) {
      return(store)
    }

    matrix_names <- colnames(matrix)

    if(anyDuplicated(matrix_names)) {
      stop(
        "Duplicate column names encountered in "
        , what
        , " design matrix."
        , call. = FALSE
      )
    }


    for(j in seq_len(ncol(matrix))) {

      current_name <- matrix_names[[j]]
      current_column <- unname(matrix[, j])

      if(current_name %in% names(store)) {

        same <- isTRUE(
          all.equal(
            store[[current_name]]
            , current_column
            , check.attributes = FALSE
            , tolerance = 0
          )
        )

        if(!same) {
          stop(
            "Design-matrix column "
            , encodeString(current_name, quote = "'")
            , " has different values in different parameter formulas."
            , call. = FALSE
          )
        }

      } else {

        store[[current_name]] <- current_column
      }
    }

    store
  }


  # Compile each parameter formula ------------------------------------------

  for(p in seq_len(n_params)) {

    current_formula <- x$formulas[[p]]


    # Formulas must be one-sided ---------------------------------------------

    if(length(current_formula) != 2L) {
      stop(
        "MPT regression formulas must be one-sided. Problematic parameter: "
        , encodeString(x$parameter_names[[p]], quote = "'")
        , "."
        , call. = FALSE
      )
    }


    # Random-effects terms ---------------------------------------------------

    bars <- reformulas::findbars(
      current_formula
    )

    # For the first implementation, one random-effects term per MPT parameter
    # is sufficient. Different parameters may nevertheless have different
    # random slopes.

    if(length(bars) > 1L) {
      stop(
        "Currently, at most one random-effects term may be specified per ",
        "MPT parameter. Problematic parameter: "
        , encodeString(x$parameter_names[[p]], quote = "'")
        , "."
        , call. = FALSE
      )
    }


    # Fixed effects ----------------------------------------------------------

    fixed_formula <- reformulas::nobars(
      current_formula
    )

    fixed_formulas[[p]] <- fixed_formula


    fixed_frame <- stats::model.frame(
      formula = fixed_formula
      , data = data
      , na.action = stats::na.fail
      , drop.unused.levels = FALSE
    )

    X_p <- stats::model.matrix(
      object = fixed_formula
      , data = fixed_frame
    )


    if(nrow(X_p) != n_obs) {
      stop(
        "Fixed-effects model matrix has an unexpected number of rows."
        , call. = FALSE
      )
    }


    X_columns <- add_design_columns(
      X_columns
      , X_p
      , what = "fixed-effects"
    )

    beta_terms[[p]] <- colnames(X_p)


    # Random effects ---------------------------------------------------------

    if(!length(bars)) {

      random_formulas[[p]] <- NULL
      re_terms_by_parameter[[p]] <- character(0L)

      next
    }


    bar <- bars[[1L]]

    random_rhs <- bar[[2L]]
    group_expr <- bar[[3L]]


    current_group_name <- paste(
      deparse(group_expr)
      , collapse = ""
    )


    # Enforce one grouping factor across the complete MPT model.

    if(is.null(group_name)) {

      group_name <- current_group_name

    } else if(!identical(group_name, current_group_name)) {

      stop(
        "All random-effects terms must currently use the same grouping factor. ",
        "Found "
        , encodeString(group_name, quote = "'")
        , " and "
        , encodeString(current_group_name, quote = "'")
        , "."
        , call. = FALSE
      )
    }


    # Evaluate grouping factor -----------------------------------------------

    formula_env <- environment(current_formula)

    current_group <- eval(
      group_expr
      , envir = data
      , enclos = formula_env
    )


    if(length(current_group) != n_obs) {
      stop(
        "Grouping factor "
        , encodeString(current_group_name, quote = "'")
        , " does not have one value per row of data."
        , call. = FALSE
      )
    }


    if(anyNA(current_group)) {
      stop(
        "Missing values in grouping factor "
        , encodeString(current_group_name, quote = "'")
        , " are not supported."
        , call. = FALSE
      )
    }


    current_group <- as.character(current_group)


    if(is.null(group_values)) {

      group_values <- current_group

    } else if(!identical(group_values, current_group)) {

      stop(
        "Grouping-factor values differ across parameter formulas."
        , call. = FALSE
      )
    }


    # Build random-effects design matrix -------------------------------------

    random_formula <- structure(
      call("~", random_rhs)
      , class = "formula"
      , .Environment = formula_env
    )

    random_formulas[[p]] <- random_formula


    random_frame <- stats::model.frame(
      formula = random_formula
      , data = data
      , na.action = stats::na.fail
      , drop.unused.levels = FALSE
    )

    Z_p <- stats::model.matrix(
      object = random_formula
      , data = random_frame
    )


    if(nrow(Z_p) != n_obs) {
      stop(
        "Random-effects model matrix has an unexpected number of rows."
        , call. = FALSE
      )
    }


    Z_columns <- add_design_columns(
      Z_columns
      , Z_p
      , what = "random-effects"
    )

    re_terms_by_parameter[[p]] <- colnames(Z_p)
  }


  # Construct union X --------------------------------------------------------

  if(length(X_columns)) {

    X <- do.call(
      cbind
      , X_columns
    )

    colnames(X) <- names(X_columns)

  } else {

    X <- matrix(
      numeric(0L)
      , nrow = n_obs
      , ncol = 0L
    )
  }


  # Construct union Z --------------------------------------------------------

  if(length(Z_columns)) {

    Z <- do.call(
      cbind
      , Z_columns
    )

    colnames(Z) <- names(Z_columns)

  } else {

    Z <- matrix(
      numeric(0L)
      , nrow = n_obs
      , ncol = 0L
    )
  }


  # Fixed-effect coefficient mapping ----------------------------------------
  #
  # beta_param[k] identifies the free MPT parameter and beta_pred[k]
  # identifies the corresponding column of X.

  n_beta_per_param <- lengths(
    beta_terms
  )

  beta_param <- rep.int(
    seq_len(n_params)
    , times = n_beta_per_param
  )

  beta_pred <- match(
    unlist(beta_terms, use.names = FALSE)
    , colnames(X)
  )


  beta_param <- as.integer(beta_param)
  beta_pred <- as.integer(beta_pred)


  # Random-effect coefficient mapping ---------------------------------------
  #
  # re_param[k] identifies the free MPT parameter and re_pred[k] identifies
  # the corresponding column of Z.

  n_re_per_param <- lengths(
    re_terms_by_parameter
  )

  re_param <- rep.int(
    seq_len(n_params)
    , times = n_re_per_param
  )

  re_pred <- match(
    unlist(
      re_terms_by_parameter
      , use.names = FALSE
    )
    , colnames(Z)
  )


  re_param <- as.integer(re_param)
  re_pred <- as.integer(re_pred)


  # Group indexing -----------------------------------------------------------

  if(length(group_values)) {

    group_levels <- unique(
      group_values
    )

    group <- match(
      group_values
      , group_levels
    )

    group <- as.integer(group)

  } else {

    group_levels <- character(0L)
    group <- integer(0L)
  }


  # Human-readable coefficient names ----------------------------------------

  beta_names <- paste(
    x$parameter_names[beta_param]
    , colnames(X)[beta_pred]
    , sep = ":"
  )

  re_names <- paste(
    x$parameter_names[re_param]
    , colnames(Z)[re_pred]
    , sep = ":"
  )


  # Compiled formula representation -----------------------------------------

  structure(
    list(

      # Dimensions
      n_obs = n_obs
      , n_params = n_params

      , n_preds = ncol(X)
      , n_beta = length(beta_param)

      , n_re_preds = ncol(Z)
      , n_re = length(re_param)

      , n_groups = length(group_levels)


      # MPT parameters
      , parameter_names = x$parameter_names
      , parameter_idx = x$parameter_idx


      # Expanded formulas
      , formulas = x$formulas
      , fixed_formulas = fixed_formulas
      , random_formulas = random_formulas


      # Fixed effects
      , X = X

      , beta_param = beta_param
      , beta_pred = beta_pred
      , beta_names = beta_names


      # Random effects
      , Z = Z

      , re_param = re_param
      , re_pred = re_pred
      , re_names = re_names


      # Grouping factor
      , group_name = group_name
      , group = group
      , group_levels = group_levels
    )
    , class = "compiled_mpt_formula"
  )
}
