# - Helper functions:
#   - reference_grid_values() returns values to use in the reference grid
#   - make_reference_grid() constructs the reference grid




reference_grid_values <- function(
    x
    , variable
) {

  if(is.logical(x)) {
    stop(
      "Logical predictor "
      , encodeString(variable, quote = "'")
      , " is not supported when constructing the reference grid. ",
      "Please convert it to a factor or numeric variable."
      , call. = FALSE
    )
  }

  if(is.factor(x)){
    return(factor(levels(droplevels(x)), levels = levels(droplevels(x))))
  }
  if(is.numeric(x)) return(  mean(x))

  stop(
    "Predictor "
    , encodeString(variable, quote = "'")
    , " must be numeric or a factor when constructing the reference grid."
    , call. = FALSE
  )
}

#' @keywords internal

make_reference_grid <- function(
    data
    , predictor_names
) {

  if(!length(predictor_names)) {
    return(data.frame(row.names = 1)) # 1 row, 0 columns data frame
  }

  values <- lapply(
    predictor_names
    , FUN = function(variable) {
      reference_grid_values(
        data[[variable]]
        , variable = variable
      )
    }
  )

  names(values) <- predictor_names

  do.call(
    expand.grid
    , c(
      values
      , list(
        KEEP.OUT.ATTRS = FALSE
        , stringsAsFactors = FALSE
      )
    )
  )
}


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

  data <- as.data.frame(data, make.names = FALSE)
  n_obs <- nrow(data)

  formulas        <- formula_frame$formulas
  parameter_names <- formula_frame$parameter_names
  parameter_idx   <- formula_frame$parameter_idx

  if(length(formulas) != length(parameter_names)) {
    stop(
      "The parsed formula object is internally inconsistent."
      , call. = FALSE
    )
  }

  # Random effects are not supported ----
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


  # Model frames ----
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
    , which = "contrasts"
  )


  # Fixed-effect design ----
  n_beta_per_param <- vapply(
    model_matrices
    , FUN = ncol
    , FUN.VALUE = integer(1L)
  )

  n_beta <- sum(n_beta_per_param)

  X_beta <- do.call("cbind", model_matrices)

  beta_param <- rep(
    seq_along(parameter_names)
    , times = n_beta_per_param
  )

  beta_terms <- unlist(
    lapply(
      model_matrices
      , FUN = colnames
    )
    , use.names = FALSE
  )

  beta_names <- paste(
    parameter_names[beta_param]
    , beta_terms
    , sep = ":::"
  )


  # Predictor metadata ----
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

  # Reference grid ----
  reference_grid <- make_reference_grid(
    data
    , predictor_names = predictor_names
  )

  reference_model_matrices <- Map(
    f = function(terms, xlevels, contrasts) {

      reference_model_frame <- stats::model.frame(
        terms
        , data = reference_grid
        , xlev = xlevels
        , na.action = stats::na.fail
        , drop.unused.levels = FALSE
      )

      stats::model.matrix(
        terms
        , data = reference_model_frame
        , contrasts.arg = contrasts
      )
    }
    , terms = terms_list
    , xlevels = xlevels
    , contrasts = contrasts
  )

  X_beta_reference <- do.call(
    cbind
    , reference_model_matrices
  )




  # Return ----

  structure(
    list(
      n_obs = n_obs
      , n_beta = n_beta
      , n_beta_per_param = n_beta_per_param

      , parameter_names = parameter_names
      , parameter_idx = parameter_idx

      , X_beta = X_beta
      , beta_param = beta_param
      , beta_terms = beta_terms
      , beta_names = beta_names

      , formulas = formulas
      , terms = terms_list
      , model_frames = model_frames
      , model_matrices = model_matrices
      , xlevels = xlevels
      , contrasts = contrasts

      , predictor_names = predictor_names

      , n_reference = nrow(reference_grid)
      , reference_grid = reference_grid
      , X_beta_reference = X_beta_reference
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

  data <- as.data.frame(data, make.names = FALSE)
  n_obs <- nrow(data)

  formulas        <- formula_frame$formulas
  parameter_names <- formula_frame$parameter_names
  parameter_idx   <- formula_frame$parameter_idx

  if(length(formulas) != length(parameter_names)) {
    stop(
      "The parsed formula object is internally inconsistent."
      , call. = FALSE
    )
  }


  # Split formulas -----------------------------------------------------------

  formula_parts <- lapply(
    formulas
    , FUN = reformulas::splitForm
  )

  fixed_formulas <- lapply(
    formula_parts
    , FUN = `[[`
    , "fixedFormula"
  )

  random_term_formulas <- lapply(
    formula_parts
    , FUN = `[[`
    , "reTrmFormulas"
  )

  n_random_terms <- lengths(
    random_term_formulas
  )

  if(any(n_random_terms > 1L)) {
    stop(
      "At most one random-effects term per MPT parameter is currently supported."
      , call. = FALSE
    )
  }


  # Fixed effects ------------------------------------------------------------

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
    , which = "contrasts"
  )


  # Random effects -----------------------------------------------------------

  bars <- unlist(
    random_term_formulas
    , recursive = FALSE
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
        "All random-effects terms must currently use the same grouping variable."
        , call. = FALSE
      )
    }

    group_name <- group_names[[1L]]

    if(!group_name %in% names(data)) {
      stop(
        "Grouping variable "
        , encodeString(group_name, quote = "'")
        , " not found in 'data'."
        , call. = FALSE
      )
    }

    group_factor <- factor(
      data[[group_name]]
    )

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

    group_name <- NULL
    group_levels <- NULL
    n_groups <- 1L
    group <- rep.int(
      1L
      , n_obs
    )
  }


  # Random-effect design -----------------------------------------------------

  random_components <- Map(
    f = function(re_terms, formula) {

      if(!length(re_terms)) {
        return(
          list(
            formula = NULL
            , terms = NULL
            , model_frame = NULL
            , model_matrix = matrix(
              numeric(0L)
              , nrow = n_obs
              , ncol = 0L
            )
            , xlevels = list()
            , contrasts = NULL
            , predictor_names = character(0L)
          )
        )
      }

      re_term <- re_terms[[1L]]

      re_formula <- stats::as.formula(
        call(
          "~"
          , re_term[[2L]]
        )
        , env = environment(formula)
      )

      terms <- stats::terms(
        re_formula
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
        formula = re_formula
        , terms = terms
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
        , predictor_names = all.vars(
          stats::delete.response(terms)
        )
      )
    }
    , re_terms = random_term_formulas
    , formula = formulas
  )

  random_formulas <- lapply(
    random_components
    , FUN = `[[`
    , "formula"
  )

  random_terms <- lapply(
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


  # Fixed-effect design ------------------------------------------------------

  n_beta_per_param <- vapply(
    fixed_model_matrices
    , FUN = ncol
    , FUN.VALUE = integer(1L)
  )

  n_beta <- sum(
    n_beta_per_param
  )

  X_beta <- do.call(
    cbind
    , fixed_model_matrices
  )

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


  # Random-effect design -----------------------------------------------------

  n_re_per_param <- vapply(
    random_model_matrices
    , FUN = ncol
    , FUN.VALUE = integer(1L)
  )

  n_re <- sum(
    n_re_per_param
  )

  Z_re <- do.call(
    cbind
    , random_model_matrices
  )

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
  ) |>
    as.character()

  re_names <- paste(
    parameter_names[re_param]
    , re_terms
    , sep = ":::"
  )


  # Predictor metadata -------------------------------------------------------

  fixed_predictor_names <- unique(
    unlist(
      lapply(
        fixed_terms
        , function(x) {
          all.vars(
            stats::delete.response(x)
          )
        }
      )
      , use.names = FALSE
    )
  )

  random_predictor_names <- unique(
    unlist(
      lapply(
        random_components
        , FUN = `[[`
        , "predictor_names"
      )
      , use.names = FALSE
    )
  ) |>
    as.character()

  predictor_names <- unique(
    c(
      fixed_predictor_names
      , random_predictor_names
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


  # Reference grid -----------------------------------------------------------

  reference_grid <- make_reference_grid(
    data
    , predictor_names = predictor_names
  )


  # Fixed-effects reference design ------------------------------------------

  fixed_reference_model_matrices <- Map(
    f = function(terms, xlevels, contrasts) {

      reference_model_frame <- stats::model.frame(
        terms
        , data = reference_grid
        , xlev = xlevels
        , na.action = stats::na.fail
        , drop.unused.levels = FALSE
      )

      stats::model.matrix(
        terms
        , data = reference_model_frame
        , contrasts.arg = contrasts
      )
    }
    , terms = fixed_terms
    , xlevels = fixed_xlevels
    , contrasts = fixed_contrasts
  )

  X_beta_reference <- do.call(
    cbind
    , fixed_reference_model_matrices
  )


  # Random-effects reference design -----------------------------------------

  random_reference_model_matrices <- Map(
    f = function(terms, xlevels, contrasts) {

      if(is.null(terms)) {
        return(
          matrix(
            numeric(0L)
            , nrow = nrow(reference_grid)
            , ncol = 0L
          )
        )
      }

      reference_model_frame <- stats::model.frame(
        terms
        , data = reference_grid
        , xlev = xlevels
        , na.action = stats::na.fail
        , drop.unused.levels = FALSE
      )

      stats::model.matrix(
        terms
        , data = reference_model_frame
        , contrasts.arg = contrasts
      )
    }
    , terms = random_terms
    , xlevels = random_xlevels
    , contrasts = random_contrasts
  )

  Z_re_reference <- do.call(
    cbind
    , random_reference_model_matrices
  )


  # Return -------------------------------------------------------------------

  structure(
    list(
      n_obs = n_obs
      , n_groups = n_groups

      , n_beta = n_beta
      , n_re = n_re
      , n_beta_per_param = n_beta_per_param
      , n_re_per_param = n_re_per_param

      , parameter_names = parameter_names
      , parameter_idx = parameter_idx

      # Fixed effects
      , X_beta = X_beta
      , beta_param = beta_param
      , beta_terms = beta_terms
      , beta_names = beta_names

      # Random effects
      , Z_re = Z_re
      , re_param = re_param
      , re_terms = re_terms
      , re_names = re_names

      # Grouping
      , group = group
      , group_name = group_name
      , group_levels = group_levels

      # Formula metadata
      , formulas = formulas
      , formula_parts = formula_parts

      , fixed_formulas = fixed_formulas
      , fixed_terms = fixed_terms
      , fixed_model_frames = fixed_model_frames
      , fixed_model_matrices = fixed_model_matrices
      , fixed_xlevels = fixed_xlevels
      , fixed_contrasts = fixed_contrasts

      , random_term_formulas = random_term_formulas
      , random_formulas = random_formulas
      , random_terms = random_terms
      , random_model_frames = random_model_frames
      , random_model_matrices = random_model_matrices
      , random_xlevels = random_xlevels
      , random_contrasts = random_contrasts

      # Predictors
      , predictor_names = predictor_names
      , fixed_predictor_names = fixed_predictor_names
      , random_predictor_names = random_predictor_names

      # Reference grid
      , n_reference = nrow(reference_grid)
      , reference_grid = reference_grid
      , X_beta_reference = X_beta_reference
      , Z_re_reference = Z_re_reference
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
    stop("'formula' must be a two-sided formula.", call. = FALSE)
  }

  if(!inherits(model_frame, "compiled_mpt")) {
    stop("'model_frame' must inherit from class 'compiled_mpt'.", call. = FALSE)
  }

  data <- as.data.frame(data, make.names = FALSE)

  free_parameter_names <- model_frame$parameter_names[
    model_frame$free_param_idx
  ]

  n_free_params <- length(free_parameter_names)
  n_obs <- nrow(data)


  # Latent theta(), delta(), and mu() terms ----------------------------------

  theta_calls <- new.env(parent = emptyenv())
  theta_calls$spec <- list()
  theta_calls$lookup <- character(0L)


  register_theta <- function(
    parameter
    , center
    , type = "theta"
  ) {

    parameter_idx <- match(parameter, free_parameter_names)
    key <- paste(type, parameter_idx, center, sep = ":")

    if(!key %in% names(theta_calls$lookup)) {

      placeholder <- paste0(
        "..treestan_", type, "_"
        , length(theta_calls$spec) + 1L
      )

      theta_calls$lookup[key] <- placeholder

      theta_calls$spec[[placeholder]] <- list(
        parameter = parameter
        , parameter_idx = parameter_idx
        , center = center
        , type = type
        , label = if(type %in% c("delta", "mu")) {
          paste0(type, "(", parameter, ")")
        } else if(center) {
          paste0("theta(", parameter, ")")
        } else {
          paste0("theta(", parameter, ", center = FALSE)")
        }
      )
    }

    as.name(theta_calls$lookup[[key]])
  }


  rewrite_theta <- function(x) {

    if(!is.call(x)) return(x)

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

        if(!is.logical(center) || length(center) != 1L || is.na(center)) {
          stop(
            "'center' in 'theta()' must be TRUE or FALSE."
            , call. = FALSE
          )
        }
      }

      return(register_theta(parameter, center))
    }

    if(call_name %in% c("delta", "mu")) {
      args <- as.list(x)[-1L]
      if(length(args) != 1L || !is.symbol(args[[1L]])) {
        stop("'", call_name, "()' must have the form '", call_name, "(parameter)'.", call. = FALSE)
      }
      parameter <- as.character(args[[1L]])
      if(!parameter %in% free_parameter_names) {
        stop(
          "Unknown or constant MPT parameter '", parameter, "' in '", call_name, "()'."
          , call. = FALSE
        )
      }
      return(register_theta(parameter, center = FALSE, type = call_name))
    }

    if(call_name == "delta_raw") {
      stop(
        "'"
        , call_name
        , "()' is not supported yet."
        , call. = FALSE
      )
    }

    out <- as.list(x)
    out[-1L] <- lapply(out[-1L], FUN = rewrite_theta)

    as.call(out)
  }


  # Rewrite complete formula -------------------------------------------------

  lm_formula <- formula
  lm_formula[[3L]] <- rewrite_theta(formula[[3L]])
  environment(lm_formula) <- environment(formula)

  theta_spec <- theta_calls$spec
  theta_placeholders <- names(theta_spec)


  # Temporary theta variables ------------------------------------------------

  lm_data <- data

  if(length(theta_placeholders)) {
    lm_data[theta_placeholders] <- rep(
      list(rep.int(1, n_obs))
      , length(theta_placeholders)
    )
  }


  # Split fixed and random effects -------------------------------------------

  formula_parts <- reformulas::splitForm(lm_formula)
  fixed_formula <- reformulas::nobars(lm_formula)

  random_term_formulas <- if(is.null(formula_parts$reTrmFormulas)) {
    list()
  } else {
    formula_parts$reTrmFormulas
  }

  random_classes <- if(is.null(formula_parts$reTrmClasses)) {
    character(0L)
  } else {
    formula_parts$reTrmClasses
  }

  random_add_args <- if(is.null(formula_parts$reTrmAddArgs)) {
    list()
  } else {
    formula_parts$reTrmAddArgs
  }


  # Random-effects restrictions ---------------------------------------------

  if(length(random_term_formulas) > 1L) {
    stop(
      "Only one random-effects term is currently supported in 'lm_formula'."
      , call. = FALSE
    )
  }

  unsupported_classes <- setdiff(unique(random_classes), "us")

  if(length(unsupported_classes)) {
    stop(
      "Structured random-effects terms are not yet supported in 'lm_formula'."
      , call. = FALSE
    )
  }


  # Helper: human-readable theta names ---------------------------------------

  replace_theta_names <- function(x) {

    Reduce(
      f = function(x, placeholder) {
        gsub(
          placeholder
          , theta_spec[[placeholder]]$label
          , x
          , fixed = TRUE
        )
      }
      , x = theta_placeholders
      , init = x
    )
  }


  # Helper: map model-matrix columns to theta parameters ---------------------

  theta_column_map <- function(
    terms
    , assign
  ) {

    n_columns <- length(assign)

    centered <- matrix(
      0L
      , nrow = n_columns
      , ncol = n_free_params
    )

    raw <- matrix(
      0L
      , nrow = n_columns
      , ncol = n_free_params
    )
    delta <- raw
    mu <- raw

    colnames(centered) <-
      colnames(raw) <-
      colnames(delta) <-
      colnames(mu) <-
      free_parameter_names

    if(
      !length(theta_placeholders)
      || !length(attr(terms, "term.labels"))
    ) {
      return(list(centered = centered, raw = raw, delta = delta, mu = mu))
    }

    variables <- all.vars(stats::formula(terms))

    component_placeholders <- intersect(
      theta_placeholders
      , variables
    )

    if(!length(component_placeholders)) {
      return(list(centered = centered, raw = raw, delta = delta, mu = mu))
    }

    factors <- attr(terms, "factors")

    missing_theta <- setdiff(
      component_placeholders
      , rownames(factors)
    )

    if(length(missing_theta)) {
      stop(
        "'theta()', 'delta()', and 'mu()' may be used as main effects or in formula interactions, ",
        "but not inside transformations such as 'I()', 'poly()', etc."
        , call. = FALSE
      )
    }

    n_terms <- ncol(factors)

    incidence <- t(
      factors[
        component_placeholders
        ,
        , drop = FALSE
      ] > 0L
    )

    spec <- theta_spec[component_placeholders]

    spec_param <- vapply(
      spec
      , FUN = `[[`
      , FUN.VALUE = integer(1L)
      , "parameter_idx"
    )

    spec_center <- vapply(
      spec
      , FUN = `[[`
      , FUN.VALUE = logical(1L)
      , "center"
    )
    spec_type <- vapply(spec, `[[`, character(1L), "type")

    make_term_map <- function(center, type = "theta") {

      out <- vapply(
        seq_len(n_free_params)
        , FUN = function(p) {

          idx <- spec_param == p & spec_center == center & spec_type == type

          if(!any(idx)) {
            return(rep.int(0L, n_terms))
          }

          as.integer(
            rowSums(
              incidence[
                , idx
                , drop = FALSE
              ]
            )
          )
        }
        , FUN.VALUE = integer(n_terms)
      )

      matrix(
        out
        , nrow = n_terms
        , ncol = n_free_params
      )
    }

    centered_term <- make_term_map(TRUE)
    raw_term <- make_term_map(FALSE)
    delta_term <- make_term_map(FALSE, type = "delta")
    mu_term <- make_term_map(FALSE, type = "mu")

    non_intercept <- which(assign > 0L)

    if(length(non_intercept)) {

      centered[
        non_intercept
        ,
      ] <- centered_term[
        assign[non_intercept]
        ,
        , drop = FALSE
      ]

      raw[
        non_intercept
        ,
      ] <- raw_term[
        assign[non_intercept]
        ,
        , drop = FALSE
      ]
      delta[non_intercept, ] <- delta_term[assign[non_intercept], , drop = FALSE]
      mu[non_intercept, ] <- mu_term[assign[non_intercept], , drop = FALSE]
    }

    list(
      centered = centered
      , raw = raw
      , delta = delta
      , mu = mu
    )
  }


  # Fixed-effects model matrix ----------------------------------------------

  fixed_terms <- stats::terms(fixed_formula)

  fixed_model_frame <- stats::model.frame(
    fixed_terms
    , data = lm_data
    , na.action = stats::na.fail
    , drop.unused.levels = FALSE
  )

  y <- stats::model.response(fixed_model_frame)

  if(!is.numeric(y) || !is.null(dim(y))) {
    stop(
      "The outcome of 'formula' must be a numeric vector."
      , call. = FALSE
    )
  }

  X <- stats::model.matrix(
    fixed_terms
    , data = fixed_model_frame
  )

  fixed_assign <- attr(X, "assign")

  fixed_theta_map <- theta_column_map(
    fixed_terms
    , fixed_assign
  )

  fixed_coefficient_names <- replace_theta_names(
    colnames(X)
  )


  # Separate ordinary and theta-containing fixed effects --------------------

  is_lm_beta <- rowSums(
    fixed_theta_map$centered + fixed_theta_map$raw + fixed_theta_map$delta + fixed_theta_map$mu
  ) > 0L

  is_lm_alpha <- !is_lm_beta

  X_lm_alpha <- X[
    , is_lm_alpha
    , drop = FALSE
  ]

  lm_alpha_names <- fixed_coefficient_names[
    is_lm_alpha
  ]

  colnames(X_lm_alpha) <- lm_alpha_names


  X_lm_beta <- X[
    , is_lm_beta
    , drop = FALSE
  ]

  lm_beta_names <- fixed_coefficient_names[
    is_lm_beta
  ]

  colnames(X_lm_beta) <- lm_beta_names


  theta_centered_lm <- fixed_theta_map$centered[
    is_lm_beta
    ,
    , drop = FALSE
  ]

  theta_raw_lm <- fixed_theta_map$raw[
    is_lm_beta
    ,
    , drop = FALSE
  ]
  delta_lm <- fixed_theta_map$delta[is_lm_beta, , drop = FALSE]
  mu_lm <- fixed_theta_map$mu[is_lm_beta, , drop = FALSE]

  rownames(theta_centered_lm) <-
    rownames(theta_raw_lm) <-
    rownames(delta_lm) <-
    rownames(mu_lm) <-
    lm_beta_names


  # LM random effects --------------------------------------------------------

  if(length(random_term_formulas)) {

    random_term <- random_term_formulas[[1L]]
    group_expr <- random_term[[3L]]

    if(!is.symbol(group_expr)) {
      stop(
        "Only a single, simple grouping variable such as '(1 | subject)' ",
        "is currently supported in 'lm_formula'."
        , call. = FALSE
      )
    }

    lm_group_name <- as.character(group_expr)

    if(!lm_group_name %in% names(data)) {
      stop(
        "Grouping variable '"
        , lm_group_name
        , "' not found in 'data'."
        , call. = FALSE
      )
    }

    if(anyNA(data[[lm_group_name]])) {
      stop(
        "Grouping variable '"
        , lm_group_name
        , "' contains missing values."
        , call. = FALSE
      )
    }

    lm_group_factor <- if(is.factor(data[[lm_group_name]])) {
      droplevels(data[[lm_group_name]])
    } else {
      factor(
        data[[lm_group_name]]
        , levels = unique(data[[lm_group_name]])
      )
    }

    lm_group <- as.integer(lm_group_factor)
    lm_group_levels <- levels(lm_group_factor)
    n_lm_groups <- nlevels(lm_group_factor)


    # Random-effect design excludes grouping expression ----------------------

    random_formula <- stats::as.formula(
      call("~", random_term[[2L]])
      , env = environment(formula)
    )

    random_terms <- stats::terms(random_formula)

    random_model_frame <- stats::model.frame(
      random_terms
      , data = lm_data
      , na.action = stats::na.fail
      , drop.unused.levels = FALSE
    )

    Z_lm_re <- stats::model.matrix(
      random_terms
      , data = random_model_frame
    )

    random_assign <- attr(Z_lm_re, "assign")

    random_theta_map <- theta_column_map(
      random_terms
      , random_assign
    )

    lm_re_terms <- replace_theta_names(
      colnames(Z_lm_re)
    )

    colnames(Z_lm_re) <- lm_re_terms

    theta_centered_lm_re <- random_theta_map$centered
    theta_raw_lm_re <- random_theta_map$raw
    delta_lm_re <- random_theta_map$delta
    mu_lm_re <- random_theta_map$mu

    rownames(theta_centered_lm_re) <-
      rownames(theta_raw_lm_re) <-
      rownames(delta_lm_re) <-
      rownames(mu_lm_re) <-
      lm_re_terms

    random_xlevels <- stats::.getXlevels(
      random_terms
      , random_model_frame
    )

    random_contrasts <- attr(
      Z_lm_re
      , "contrasts"
    )

  } else {

    lm_group_name <- NULL
    lm_group <- rep.int(1L, n_obs)
    lm_group_levels <- "1"
    n_lm_groups <- 1L

    random_formula <- NULL
    random_terms <- NULL
    random_model_frame <- NULL

    Z_lm_re <- matrix(
      numeric(0L)
      , nrow = n_obs
      , ncol = 0L
    )

    lm_re_terms <- character(0L)

    theta_centered_lm_re <- matrix(
      0L
      , nrow = 0L
      , ncol = n_free_params
      , dimnames = list(NULL, free_parameter_names)
    )

    theta_raw_lm_re <- matrix(
      0L
      , nrow = 0L
      , ncol = n_free_params
      , dimnames = list(NULL, free_parameter_names)
    )
    delta_lm_re <- theta_raw_lm_re
    mu_lm_re <- theta_raw_lm_re

    random_xlevels <- list()
    random_contrasts <- NULL
  }


  # Prediction metadata ------------------------------------------------------

  fixed_xlevels <- stats::.getXlevels(
    fixed_terms
    , fixed_model_frame
  )

  fixed_contrasts <- attr(
    X
    , "contrasts"
  )

  predictor_names <- setdiff(
    all.vars(
      stats::formula(
        stats::delete.response(fixed_terms)
      )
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
        encodeString(missing_predictors, quote = "'")
        , collapse = ", "
      )
      , " not found in 'data'."
      , call. = FALSE
    )
  }

  reference_values <- lapply(
    predictor_names
    , FUN = function(name) {

      z <- data[[name]]

      if(is.factor(z)) {

        factor(
          levels(z)[1L]
          , levels = levels(z)
          , ordered = is.ordered(z)
        )

      } else if(is.character(z)) {

        lev <- unique(z[!is.na(z)])

        factor(
          lev[[1L]]
          , levels = lev
        )

      } else if(is.logical(z)) {

        FALSE

      } else if(is.numeric(z)) {

        mean(z, na.rm = TRUE)

      } else {

        stop(
          "Unsupported predictor type for '"
          , name
          , "'."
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

    data.frame(.row = 1L)[
      , FALSE
      , drop = FALSE
    ]
  }


  # Random-effects prediction metadata --------------------------------------

  random_predictor_names <- if(is.null(random_terms)) {

    character(0L)

  } else {

    setdiff(
      all.vars(stats::formula(random_terms))
      , theta_placeholders
    )
  }


  # Consistency --------------------------------------------------------------

  stopifnot(
    nrow(X_lm_alpha) == n_obs
    , nrow(X_lm_beta) == n_obs
    , nrow(Z_lm_re) == n_obs
    , nrow(theta_centered_lm) == ncol(X_lm_beta)
    , nrow(theta_raw_lm) == ncol(X_lm_beta)
    , nrow(delta_lm) == ncol(X_lm_beta)
    , nrow(mu_lm) == ncol(X_lm_beta)
    , nrow(theta_centered_lm_re) == ncol(Z_lm_re)
    , nrow(theta_raw_lm_re) == ncol(Z_lm_re)
    , nrow(delta_lm_re) == ncol(Z_lm_re)
    , nrow(mu_lm_re) == ncol(Z_lm_re)
    , length(lm_group) == n_obs
  )


  # Return -------------------------------------------------------------------

  structure(
    list(
      # Dimensions
      n_obs = n_obs
      , n_lm_alpha = ncol(X_lm_alpha)
      , n_lm_beta = ncol(X_lm_beta)
      , n_lm_re = ncol(Z_lm_re)
      , n_lm_groups = n_lm_groups

      # Outcome
      , y = as.numeric(y)

      # Ordinary fixed effects
      , X_lm_alpha = X_lm_alpha
      , lm_alpha_names = lm_alpha_names

      # Fixed effects involving theta()
      , X_lm_beta = X_lm_beta
      , lm_beta_names = lm_beta_names
      , theta_centered_lm = theta_centered_lm
      , theta_raw_lm = theta_raw_lm
      , delta_lm = delta_lm
      , mu_lm = mu_lm

      # LM random effects
      , Z_lm_re = Z_lm_re
      , lm_re_terms = lm_re_terms
      , theta_centered_lm_re = theta_centered_lm_re
      , theta_raw_lm_re = theta_raw_lm_re
      , delta_lm_re = delta_lm_re
      , mu_lm_re = mu_lm_re

      # LM grouping factor
      , lm_group = lm_group
      , lm_group_name = lm_group_name
      , lm_group_levels = lm_group_levels

      # Original / rewritten formulas
      , formula = formula
      , compiled_formula = lm_formula
      , formula_parts = formula_parts
      , fixed_formula = fixed_formula
      , random_formula = random_formula

      # Fixed-effects metadata
      , terms = fixed_terms
      , xlevels = fixed_xlevels
      , contrasts = fixed_contrasts
      , assign = fixed_assign
      , term_labels = attr(fixed_terms, "term.labels")

      # theta() metadata
      , theta_spec = Filter(function(x) x$type == "theta", theta_spec)
      , latent_spec = theta_spec

      # Reference prediction metadata
      , predictor_names = predictor_names
      , reference_grid = reference_grid
      , lm_alpha_idx = which(is_lm_alpha)
      , lm_beta_idx = which(is_lm_beta)

      # Random-effects metadata
      , random_term_formula = if(length(random_term_formulas)) {
        random_term_formulas[[1L]]
      } else {
        NULL
      }
      , random_class = random_classes
      , random_add_args = random_add_args
      , random_terms = random_terms
      , random_model_frame = random_model_frame
      , random_xlevels = random_xlevels
      , random_contrasts = random_contrasts
      , random_predictor_names = random_predictor_names
    )
    , class = "compiled_lm_formula"
  )
}
