# Compile parameter-specific formulas for subject-level latent-trait MPTs -----

compile_latent_trait_formula <- function(
    formula_frame
    , data
) {

  if(!inherits(formula_frame, "parsed_mpt_formula")) {
    stop(
      "'formula_frame' must inherit from class 'parsed_mpt_formula'."
      , call. = FALSE
    )
  }

  formulas        <- formula_frame$formulas
  parameter_names <- formula_frame$parameter_names
  parameter_idx   <- formula_frame$parameter_idx

  if(length(formulas) != length(parameter_names)) {
    stop(
      "The parsed formula object is internally inconsistent."
      , call. = FALSE
    )
  }

  has_bars <- vapply(
    formulas
    , function(x) length(reformulas::findbars(x)) > 0L
    , logical(1L)
  )

  if(any(has_bars)) {
    stop(
      "Random-effects terms are not supported by "
      , "'compile_latent_trait_formula()'."
      , call. = FALSE
    )
  }


  # Observed-data design -----------------------------------------------------

  n_obs <- nrow(data)

  terms_list <- lapply(
    formulas
    , FUN = stats::terms
  )

  model_frames <- lapply(
    terms_list
    , FUN = stats::model.frame
    , data = data
    , na.action = stats::na.fail
    , drop.unused.levels = FALSE
  )

  model_matrices <- Map(
    f = stats::model.matrix
    , object = terms_list
    , data = model_frames
  )

  xlevels <- Map(
    f = stats::.getXlevels
    , Terms = terms_list
    , m = model_frames
  )

  contrasts <- lapply(
    model_matrices
    , FUN = attr
    , "contrasts"
  )

  names(terms_list) <-
    names(model_frames) <-
    names(model_matrices) <-
    names(xlevels) <-
    names(contrasts) <-
    parameter_names


  # Reference grid -------------------------------------------------------------

  predictor_names <- unique(
    unlist(
      lapply(
        terms_list
        , function(x) {
          all.vars(stats::delete.response(x))
        }
      )
      , use.names = FALSE
    )
  )

  missing_predictors <- setdiff(
    predictor_names
    , names(data)
  )

  if(length(missing_predictors)) {
    stop(
      "Predictor"
      , if(length(missing_predictors) > 1L) "s " else " "
      , paste(
        encodeString(
          missing_predictors
          , quote = "'"
        )
        , collapse = ", "
      )
      , " not found in 'data'."
      , call. = FALSE
    )
  }

  grid_values <- lapply(
    predictor_names
    , function(name) {

      x <- data[[name]]

      if(is.factor(x)) {

        factor(
          levels(x)
          , levels = levels(x)
          , ordered = is.ordered(x)
        )

      } else if(is.character(x)) {

        lev <- unique(x[!is.na(x)])

        factor(
          lev
          , levels = lev
        )

      } else if(is.logical(x)) {

        c(FALSE, TRUE)

      } else if(is.numeric(x)) {

        mean(
          x
          , na.rm = TRUE
        )

      } else {

        stop(
          "Unsupported predictor type for '"
          , name
          , "'. Predictors must be factor, character, logical, or numeric."
          , call. = FALSE
        )
      }
    }
  )

  names(grid_values) <- predictor_names

  if(length(grid_values)) {

    reference_grid <- do.call(
      expand.grid
      , c(
        grid_values
        , KEEP.OUT.ATTRS = FALSE
        , stringsAsFactors = FALSE
      )
    )

  } else {

    reference_grid <- data.frame(
      .row = 1L
    )[
      , FALSE
      , drop = FALSE
    ]
  }

  # Preserve the original factor classes.
  for(name in predictor_names) {

    x <- data[[name]]

    if(is.factor(x)) {

      reference_grid[[name]] <- factor(
        reference_grid[[name]]
        , levels = levels(x)
        , ordered = is.ordered(x)
      )

    } else if(is.character(x)) {

      reference_grid[[name]] <- factor(
        reference_grid[[name]]
        , levels = unique(x[!is.na(x)])
      )
    }
  }

  n_reference <- nrow(reference_grid)


  # Reference-grid design -----------------------------------------------

  model_frames_reference <- Map(
    f = function(trms, xlev) {
      stats::model.frame(
        trms
        , data = reference_grid
        , xlev = xlev
        , na.action = stats::na.fail
      )
    }
    , trms = terms_list
    , xlev = xlevels
  )

  model_matrices_reference <- Map(
    f = stats::model.matrix
    , object = terms_list
    , data = model_frames_reference
    , contrasts.arg = contrasts
  )

  same_columns <- Map(
    f = identical
    , x = lapply(model_matrices, colnames)
    , y = lapply(model_matrices_reference, colnames)
  ) |>
    unlist(
      use.names = FALSE
    )

  if(!all(same_columns)) {

    bad <- parameter_names[!same_columns]

    stop(
      "Could not reproduce the fixed-effects design for MPT parameter"
      , if(length(bad) > 1L) "s " else " "
      , paste(
        encodeString(
          bad
          , quote = "'"
        )
        , collapse = ", "
      )
      , "."
      , call. = FALSE
    )
  }


  # Assemble coefficient-specific design matrices ---------------------------

  n_beta_per_param <- vapply(
    model_matrices
    , FUN = ncol
    , FUN.VALUE = integer(1L)
  )

  X_beta <- do.call(
    cbind
    , model_matrices
  )

  X_beta_reference <- do.call(
    cbind
    , model_matrices_reference
  )

  beta_param <- rep(
    seq_along(parameter_names)
    , times = n_beta_per_param
  )

  beta_names <- unlist(
    Map(
      f = function(parameter, matrix) {
        paste(
          parameter
          , colnames(matrix)
          , sep = ":"
        )
      }
      , parameter = parameter_names
      , matrix = model_matrices
    )
    , use.names = FALSE
  )

  beta_terms <- unlist(
    lapply(
      model_matrices
      , colnames
    )
    , use.names = FALSE
  )

  colnames(X_beta) <- beta_names
  colnames(X_beta_reference) <- beta_names

  n_beta <- length(beta_param)


  # Return -------------------------------------------------------------------

  structure(
    list(
      n_obs = n_obs
      , n_beta = n_beta
      , n_reference = n_reference

      , parameter_names = parameter_names
      , parameter_idx = parameter_idx
      , formulas = formulas

      , X_beta = X_beta
      , beta_param = beta_param
      , beta_names = beta_names
      , beta_terms = beta_terms

      , reference_grid = reference_grid
      , X_beta_reference = X_beta_reference

      , terms = terms_list
      , xlevels = xlevels
      , contrasts = contrasts
      , predictor_names = predictor_names
    )
    , class = "compiled_latent_trait_formula"
  )
}


#' Compile Trial-Level MPT Formula
#'
#' @param formula_frame A parsed MPT formula object returned by
#'   [parse_mpt_formula()].
#' @param data A data frame containing one row per trial.
#'
#' @return An object of class `"compiled_trial_formula"`.
#'
#' @keywords internal

compile_trial_formula <- function(
    formula_frame
    , data
) {

  if(!inherits(formula_frame, "parsed_mpt_formula")) {
    stop(
      "'formula_frame' must inherit from class 'parsed_mpt_formula'."
      , call. = FALSE
    )
  }

  data <- as.data.frame(
    data
    , make.names = FALSE
  )

  formulas <- formula_frame$formulas
  parameter_names <- formula_frame$parameter_names
  parameter_idx <- formula_frame$parameter_idx

  n_params <- length(parameter_names)
  n_obs <- nrow(data)

  if(length(formulas) != n_params) {
    stop(
      "The number of formulas does not match the number of free MPT parameters."
      , call. = FALSE
    )
  }

  names(formulas) <- parameter_names


  # Split fixed and random effects -------------------------------------------

  formula_parts <- lapply(
    formulas
    , FUN = reformulas::splitForm
  )

  fixed_formulas <- lapply(
    formula_parts
    , FUN = `[[`
    , "fixedFormula"
  )

  random_terms <- lapply(
    formula_parts
    , FUN = function(x) {

      if(is.null(x$reTrmFormulas)) {
        list()
      } else {
        x$reTrmFormulas
      }
    }
  )

  random_classes <- lapply(
    formula_parts
    , FUN = function(x) {

      if(is.null(x$reTrmClasses)) {
        character(0L)
      } else {
        x$reTrmClasses
      }
    }
  )


  # Random-effects restrictions ---------------------------------------------

  n_random_terms <- lengths(
    random_terms
  )

  if(any(n_random_terms > 1L)) {

    p <- parameter_names[
      n_random_terms > 1L
    ]

    stop(
      "Only one random-effects term per MPT parameter is currently supported. "
      , "Parameter"
      , if(length(p) > 1L) "s " else " "
      , paste(
        encodeString(p, quote = "'")
        , collapse = ", "
      )
      , " contain"
      , if(length(p) == 1L) "s" else ""
      , " multiple random-effects terms."
      , call. = FALSE
    )
  }

  unsupported_classes <- setdiff(
    unique(
      unlist(
        random_classes
        , use.names = FALSE
      )
    )
    , "us"
  )

  if(length(unsupported_classes)) {
    stop(
      "Structured random-effects terms are not yet supported. Unsupported ",
      "random-effects structure"
      , if(length(unsupported_classes) > 1L) "s: " else ": "
      , paste(
        encodeString(
          unsupported_classes
          , quote = "'"
        )
        , collapse = ", "
      )
      , "."
      , call. = FALSE
    )
  }


  # Grouping factor ----------------------------------------------------------

  bars <- unlist(
    random_terms
    , recursive = FALSE
    , use.names = FALSE
  )

  if(length(bars)) {

    group_expr <- lapply(
      bars
      , FUN = `[[`
      , 3L
    )

    simple_group <- vapply(
      group_expr
      , FUN = is.symbol
      , FUN.VALUE = logical(1L)
    )

    if(!all(simple_group)) {
      stop(
        "Only a single, simple grouping variable such as '(1 | subject)' ",
        "is currently supported."
        , call. = FALSE
      )
    }

    group_names <- unique(
      vapply(
        group_expr
        , FUN = as.character
        , FUN.VALUE = character(1L)
      )
    )

    if(length(group_names) > 1L) {
      stop(
        "All random-effects terms must currently use the same grouping ",
        "variable. Found: "
        , paste(
          encodeString(
            group_names
            , quote = "'"
          )
          , collapse = ", "
        )
        , "."
        , call. = FALSE
      )
    }

    group_name <- group_names[[1L]]

    if(!group_name %in% names(data)) {
      stop(
        "Grouping variable '"
        , group_name
        , "' not found in 'data'."
        , call. = FALSE
      )
    }

    if(anyNA(data[[group_name]])) {
      stop(
        "Grouping variable '"
        , group_name
        , "' contains missing values."
        , call. = FALSE
      )
    }

    group_factor <- if(is.factor(data[[group_name]])) {

      droplevels(
        data[[group_name]]
      )

    } else {

      factor(
        data[[group_name]]
        , levels = unique(data[[group_name]])
      )
    }

    group <- as.integer(
      group_factor
    )

    group_levels <- levels(
      group_factor
    )

    n_groups <- nlevels(
      group_factor
    )

  } else {

    # Dummy grouping information keeps the eventual Stan data contract simple
    # for fixed-effects-only trial models.

    group_name <- NULL

    group <- rep.int(
      1L
      , n_obs
    )

    group_levels <- "1"

    n_groups <- 1L
  }


  # Fixed-effects model matrices --------------------------------------------

  fixed_terms <- lapply(
    fixed_formulas
    , FUN = stats::terms
  )

  fixed_model_frames <- lapply(
    fixed_terms
    , FUN = stats::model.frame
    , data = data
    , na.action = stats::na.fail
    , drop.unused.levels = FALSE
  )

  fixed_model_matrices <- Map(
    f = stats::model.matrix
    , object = fixed_terms
    , data = fixed_model_frames
  )

  fixed_xlevels <- Map(
    f = stats::.getXlevels
    , Terms = fixed_terms
    , m = fixed_model_frames
  )

  fixed_contrasts <- lapply(
    fixed_model_matrices
    , FUN = attr
    , "contrasts"
  )


  # Assemble fixed-effects design -------------------------------------------

  n_beta_per_param <- vapply(
    fixed_model_matrices
    , FUN = ncol
    , FUN.VALUE = integer(1L)
  )

  n_beta <- sum(
    n_beta_per_param
  )

  X_beta <- if(n_beta) {

    do.call(
      cbind
      , fixed_model_matrices
    )

  } else {

    matrix(
      numeric(0L)
      , nrow = n_obs
      , ncol = 0L
    )
  }

  beta_param <- rep(
    seq_along(parameter_names)
    , times = n_beta_per_param
  )

  beta_terms <- unlist(
    lapply(
      fixed_model_matrices
      , FUN = colnames
    )
    , use.names = FALSE
  )

  beta_names <- paste(
    parameter_names[beta_param]
    , beta_terms
    , sep = ":::"
  )

  colnames(X_beta) <- beta_names


  # Random-effects formulas --------------------------------------------------

  random_formulas <- Map(
    f = function(re_terms, formula) {

      if(!length(re_terms)) {
        return(NULL)
      }

      stats::as.formula(
        call(
          "~"
          , re_terms[[1L]][[2L]]
        )
        , env = environment(formula)
      )
    }
    , re_terms = random_terms
    , formula = formulas
  )

  names(random_formulas) <- parameter_names


  # Random-effects model matrices -------------------------------------------

  random_components <- lapply(
    random_formulas
    , FUN = function(formula) {

      if(is.null(formula)) {

        return(
          list(
            terms = NULL
            , model_frame = NULL
            , model_matrix = matrix(
              numeric(0L)
              , nrow = n_obs
              , ncol = 0L
            )
            , xlevels = list()
            , contrasts = NULL
          )
        )
      }

      terms <- stats::terms(
        formula
      )

      model_frame <- stats::model.frame(
        terms
        , data = data
        , na.action = stats::na.fail
        , drop.unused.levels = FALSE
      )

      model_matrix <- stats::model.matrix(
        terms
        , data = model_frame
      )

      list(
        terms = terms
        , model_frame = model_frame
        , model_matrix = model_matrix
        , xlevels = stats::.getXlevels(
          terms
          , model_frame
        )
        , contrasts = attr(
          model_matrix
          , "contrasts"
        )
      )
    }
  )

  names(random_components) <- parameter_names

  random_terms_compiled <- lapply(
    random_components
    , FUN = `[[`
    , "terms"
  )

  random_model_frames <- lapply(
    random_components
    , FUN = `[[`
    , "model_frame"
  )

  random_model_matrices <- lapply(
    random_components
    , FUN = `[[`
    , "model_matrix"
  )

  random_xlevels <- lapply(
    random_components
    , FUN = `[[`
    , "xlevels"
  )

  random_contrasts <- lapply(
    random_components
    , FUN = `[[`
    , "contrasts"
  )


  # Assemble random-effects design ------------------------------------------

  n_re_per_param <- vapply(
    random_model_matrices
    , FUN = ncol
    , FUN.VALUE = integer(1L)
  )

  n_re <- sum(
    n_re_per_param
  )

  Z_re <- if(n_re) {

    do.call(
      cbind
      , random_model_matrices
    )

  } else {

    matrix(
      numeric(0L)
      , nrow = n_obs
      , ncol = 0L
    )
  }

  re_param <- rep(
    seq_along(parameter_names)
    , times = n_re_per_param
  )

  re_terms <- unlist(
    lapply(
      random_model_matrices
      , FUN = colnames
    )
    , use.names = FALSE
  )

  re_names <- paste(
    parameter_names[re_param]
    , re_terms
    , sep = ":::"
  )

  colnames(Z_re) <- re_names


  # Consistency checks -------------------------------------------------------

  stopifnot(
    nrow(X_beta) == n_obs
    , nrow(Z_re) == n_obs

    , length(beta_param) == n_beta
    , length(beta_terms) == n_beta
    , length(beta_names) == n_beta

    , length(re_param) == n_re
    , length(re_terms) == n_re
    , length(re_names) == n_re

    , length(group) == n_obs

    , all(beta_param >= 1L)
    , all(beta_param <= n_params)

    , !length(re_param) || all(re_param >= 1L)
    , !length(re_param) || all(re_param <= n_params)
  )


  # Return -------------------------------------------------------------------

  structure(
    list(
      # Dimensions
      n_obs = n_obs
      , n_groups = n_groups
      , n_beta = n_beta
      , n_re = n_re

      # MPT parameters
      , parameter_names = parameter_names
      , parameter_idx = parameter_idx

      # Fixed effects
      , X_beta = X_beta
      , beta_param = as.integer(beta_param)
      , beta_terms = beta_terms
      , beta_names = beta_names
      , n_beta_per_param = n_beta_per_param

      # Random effects
      , Z_re = Z_re
      , re_param = as.integer(re_param)
      , re_terms = re_terms
      , re_names = re_names
      , n_re_per_param = n_re_per_param

      # Grouping factor
      , group = group
      , group_name = group_name
      , group_levels = group_levels

      # Original / split formulas
      , formulas = formulas
      , formula_parts = formula_parts

      # Fixed-effects metadata
      , fixed_formulas = fixed_formulas
      , fixed_terms = fixed_terms
      , fixed_model_frames = fixed_model_frames
      , fixed_model_matrices = fixed_model_matrices
      , fixed_xlevels = fixed_xlevels
      , fixed_contrasts = fixed_contrasts

      # Random-effects metadata
      , random_formulas = random_formulas
      , random_terms = random_terms_compiled
      , random_model_frames = random_model_frames
      , random_model_matrices = random_model_matrices
      , random_xlevels = random_xlevels
      , random_contrasts = random_contrasts

      # reformulas metadata
      , random_term_formulas = random_terms
      , random_classes = random_classes
    )
    , class = "compiled_trial_formula"
  )
}



#' @keywords internal

# Compile linear-model formula -----------------------------------------------

compile_lm_formula <- function(
    formula
    , data
    , model_frame
) {

  if(!inherits(formula, "formula") || length(formula) != 3L) {
    stop(
      "'formula' must be a two-sided formula."
      , call. = FALSE
    )
  }

  if(!inherits(model_frame, "compiled_mpt")) {
    stop(
      "'model_frame' must inherit from class 'compiled_mpt'."
      , call. = FALSE
    )
  }

  free_parameter_names <-
    model_frame$parameter_names[model_frame$free_param_idx]


  # theta() terms ------------------------------------------------------------

  theta_calls <- new.env(parent = emptyenv())
  theta_calls$spec <- list()
  theta_calls$lookup <- character(0L)


  register_theta <- function(
    parameter
    , center
  ) {

    parameter_idx <- match(
      parameter
      , free_parameter_names
    )

    key <- paste(
      parameter_idx
      , center
      , sep = ":"
    )

    if(!key %in% names(theta_calls$lookup)) {

      placeholder <- paste0(
        "..treestan_theta_"
        , length(theta_calls$spec) + 1L
      )

      theta_calls$lookup[key] <- placeholder

      theta_calls$spec[[placeholder]] <- list(
        parameter = parameter
        , parameter_idx = parameter_idx
        , center = center
        , label = if(center) {
          paste0(
            "theta("
            , parameter
            , ")"
          )
        } else {
          paste0(
            "theta("
            , parameter
            , ", center = FALSE)"
          )
        }
      )
    }

    as.name(
      theta_calls$lookup[[key]]
    )
  }


  rewrite_theta <- function(x) {

    if(!is.call(x)) {
      return(x)
    }

    call_name <- if(is.symbol(x[[1L]])) {
      as.character(x[[1L]])
    } else {
      ""
    }

    if(call_name == "theta") {

      args <- as.list(x)[-1L]

      if(length(args) < 1L || length(args) > 2L) {
        stop(
          "'theta()' must have the form 'theta(parameter)' or ",
          "'theta(parameter, center = FALSE)'."
          , call. = FALSE
        )
      }

      parameter <- args[[1L]]

      if(!is.symbol(parameter)) {
        stop(
          "The first argument to 'theta()' must be an MPT parameter name."
          , call. = FALSE
        )
      }

      parameter <- as.character(parameter)

      if(!parameter %in% free_parameter_names) {
        stop(
          "Unknown or constant MPT parameter '"
          , parameter
          , "' in 'theta()'."
          , call. = FALSE
        )
      }

      center <- TRUE

      if(length(args) == 2L) {

        arg_names <- names(args)

        if(
          length(arg_names) >= 2L
          && nzchar(arg_names[[2L]])
          && arg_names[[2L]] != "center"
        ) {
          stop(
            "The second argument to 'theta()' must be named 'center'."
            , call. = FALSE
          )
        }

        center <- args[[2L]]

        if(
          !is.logical(center)
          || length(center) != 1L
          || is.na(center)
        ) {
          stop(
            "'center' in 'theta()' must be TRUE or FALSE."
            , call. = FALSE
          )
        }
      }

      return(
        register_theta(
          parameter
          , center
        )
      )
    }

    if(call_name %in% c("delta", "delta_raw")) {
      stop(
        "'"
        , call_name
        , "()' is not supported yet."
        , call. = FALSE
      )
    }

    out <- x

    if(length(x) > 1L) {
      for(i in 2:length(x)) {
        out[[i]] <- rewrite_theta(x[[i]])
      }
    }

    out
  }


  # Rewrite formula ----------------------------------------------------------

  lm_formula <- formula

  lm_formula[[3L]] <- rewrite_theta(
    formula[[3L]]
  )

  environment(lm_formula) <- environment(formula)

  theta_spec <- theta_calls$spec
  theta_placeholders <- names(theta_spec)


  # Add dummy theta variables ------------------------------------------------

  lm_data <- data

  if(length(theta_placeholders)) {

    lm_data[theta_placeholders] <- rep(
      list(rep.int(1, nrow(data)))
      , length(theta_placeholders)
    )
  }


  # Standard R formula machinery --------------------------------------------

  terms <- stats::terms(
    lm_formula
  )

  lm_model_frame <- stats::model.frame(
    terms
    , data = lm_data
    , na.action = stats::na.fail
    , drop.unused.levels = FALSE
  )

  y <- stats::model.response(
    lm_model_frame
  )

  if(!is.numeric(y) || !is.null(dim(y))) {
    stop(
      "The outcome of 'formula' must be a numeric vector."
      , call. = FALSE
    )
  }

  X <- stats::model.matrix(
    terms
    , data = lm_model_frame
  )

  assign <- attr(
    X
    , "assign"
  )

  factors <- attr(
    terms
    , "factors"
  )

  term_labels <- attr(
    terms
    , "term.labels"
  )


  # Validate theta() usage ---------------------------------------------------

  if(length(theta_placeholders)) {

    missing_theta <- setdiff(
      theta_placeholders
      , rownames(factors)
    )

    if(length(missing_theta)) {
      stop(
        "'theta()' may be used as a main effect or in formula interactions, ",
        "but not inside transformations such as 'I()', 'poly()', etc."
        , call. = FALSE
      )
    }
  }


  # Structural mapping of theta terms ---------------------------------------

  n_terms <- length(term_labels)
  n_free_params <- length(free_parameter_names)

  theta_centered_term <- matrix(
    0L
    , nrow = n_terms
    , ncol = n_free_params
  )

  theta_raw_term <- matrix(
    0L
    , nrow = n_terms
    , ncol = n_free_params
  )

  colnames(theta_centered_term) <-
    colnames(theta_raw_term) <-
    free_parameter_names

  for(placeholder in theta_placeholders) {

    spec <- theta_spec[[placeholder]]

    term_idx <- which(
      factors[placeholder, ] > 0L
    )

    if(spec$center) {

      theta_centered_term[
        term_idx
        , spec$parameter_idx
      ] <- 1L

    } else {

      theta_raw_term[
        term_idx
        , spec$parameter_idx
      ] <- 1L
    }
  }


  # Identify columns containing latent predictors ---------------------------

  latent_term <- rowSums(
    theta_centered_term + theta_raw_term
  ) > 0L

  is_lm_beta <- rep(
    FALSE
    , ncol(X)
  )

  non_intercept <- assign > 0L

  is_lm_beta[non_intercept] <-
    latent_term[assign[non_intercept]]

  is_lm_alpha <- !is_lm_beta


  # Human-readable coefficient names ----------------------------------------

  coefficient_names <- colnames(X)

  if(length(theta_placeholders)) {

    coefficient_names <- Reduce(
      f = function(x, placeholder) {

        gsub(
          placeholder
          , theta_spec[[placeholder]]$label
          , x
          , fixed = TRUE
        )
      }
      , x = theta_placeholders
      , init = coefficient_names
    )
  }


  # Ordinary outcome predictors ---------------------------------------------

  X_lm_alpha <- X[
    , is_lm_alpha
    , drop = FALSE
  ]

  lm_alpha_names <- coefficient_names[
    is_lm_alpha
  ]

  colnames(X_lm_alpha) <- lm_alpha_names


  # Terms involving theta() --------------------------------------------------

  X_lm_beta <- X[
    , is_lm_beta
    , drop = FALSE
  ]

  lm_beta_names <- coefficient_names[
    is_lm_beta
  ]

  colnames(X_lm_beta) <- lm_beta_names

  beta_term_idx <- assign[
    is_lm_beta
  ]

  theta_centered_lm <- theta_centered_term[
    beta_term_idx
    ,
    , drop = FALSE
  ]

  theta_raw_lm <- theta_raw_term[
    beta_term_idx
    ,
    , drop = FALSE
  ]

  rownames(theta_centered_lm) <-
    rownames(theta_raw_lm) <-
    lm_beta_names


  # Prediction metadata ------------------------------------------------------

  predictor_names <- setdiff(
    all.vars(
      stats::delete.response(terms)
    )
    , theta_placeholders
  )

  missing_predictors <- setdiff(
    predictor_names
    , names(data)
  )

  if(length(missing_predictors)) {
    stop(
      "Predictor"
      , if(length(missing_predictors) > 1L) "s " else " "
      , paste(
        encodeString(
          missing_predictors
          , quote = "'"
        )
        , collapse = ", "
      )
      , " not found in 'data'."
      , call. = FALSE
    )
  }

  reference_values <- lapply(
    predictor_names
    , function(name) {

      z <- data[[name]]

      if(is.factor(z)) {

        factor(
          levels(z)[1L]
          , levels = levels(z)
          , ordered = is.ordered(z)
        )

      } else if(is.character(z)) {

        lev <- unique(
          z[!is.na(z)]
        )

        factor(
          lev[[1L]]
          , levels = lev
        )

      } else if(is.logical(z)) {

        FALSE

      } else if(is.numeric(z)) {

        mean(
          z
          , na.rm = TRUE
        )

      } else {

        stop(
          "Unsupported predictor type for '"
          , name
          , "'. Predictors must be factor, character, logical, or numeric."
          , call. = FALSE
        )
      }
    }
  )

  names(reference_values) <- predictor_names

  reference_grid <- if(length(reference_values)) {

    as.data.frame(
      reference_values
      , optional = TRUE
    )

  } else {

    data.frame(
      .row = 1L
    )[
      , FALSE
      , drop = FALSE
    ]
  }


  # Return -------------------------------------------------------------------

  structure(
    list(
      n_obs = nrow(data)

      , y = as.numeric(y)

      # Ordinary outcome predictors
      , n_lm_alpha = ncol(X_lm_alpha)
      , X_lm_alpha = X_lm_alpha
      , lm_alpha_names = lm_alpha_names

      # Terms containing MPT parameters
      , n_lm_beta = ncol(X_lm_beta)
      , X_lm_beta = X_lm_beta
      , lm_beta_names = lm_beta_names

      # MPT-parameter structure
      , theta_centered_lm = theta_centered_lm
      , theta_raw_lm = theta_raw_lm

      # Formula metadata
      , formula = formula
      , compiled_formula = lm_formula
      , terms = terms
      , xlevels = stats::.getXlevels(
        terms
        , lm_model_frame
      )
      , contrasts = attr(
        X
        , "contrasts"
      )

      # Prediction metadata
      , theta_spec = theta_spec
      , predictor_names = predictor_names
      , reference_grid = reference_grid
      , lm_alpha_idx = which(is_lm_alpha)
      , lm_beta_idx = which(is_lm_beta)
      , assign = assign
      , term_labels = term_labels
    )
    , class = "compiled_lm_formula"
  )
}
