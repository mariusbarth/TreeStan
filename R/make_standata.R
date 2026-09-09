
make_latent_trait_standata <- function(
    model_frame
    , formula_frame
    , data
    , lm_formula_frame = NULL
    , show_data = TRUE
    , make_predictions = TRUE
    , set_priors = TRUE
    , joint_prior = TRUE
    , mean_probability_parameterization = TRUE
    , theta_clamp = 1e-12
    , lm_beta_prior_sd = 2
) {

  stopifnot(
    inherits(model_frame, "compiled_mpt")
    , inherits(formula_frame, "compiled_latent_trait_formula")
  )

  do_lm <- !is.null(lm_formula_frame)

  if(do_lm) {
    stopifnot(
      inherits(lm_formula_frame, "compiled_lm_formula")
    )
  }


  # Observed category counts -------------------------------------------------

  y <- as.matrix(
    data[, model_frame$category_names, drop = FALSE]
  )

  storage.mode(y) <- "integer"

  if(nrow(y) != formula_frame$n_obs) {
    stop(
      "The MPT data and formula data contain different numbers of subjects."
      , call. = FALSE
    )
  }

  if(do_lm && lm_formula_frame$n_obs != formula_frame$n_obs) {
    stop(
      "The MPT and linear-model formulas contain different numbers of subjects."
      , call. = FALSE
    )
  }


  # Constants ----------------------------------------------------------------

  constants <- model_frame$constants
  constants[is.na(constants)] <- 0


  # Latent-trait model -------------------------------------------------------

  standata <- list(
    n_subjs = nrow(y)
    , n_params = model_frame$n_params
    , n_free_params = length(model_frame$free_param_idx)
    , n_branches = model_frame$n_branches
    , n_cats = model_frame$n_cats
    , n_trees = model_frame$n_trees
    , y = y

    # Parameter-specific fixed effects
    , n_beta = formula_frame$n_beta
    , X_beta = formula_frame$X_beta
    , beta_param = as.integer(formula_frame$beta_param)

    # Reference-grid predictions
    , n_reference = formula_frame$n_reference
    , X_beta_reference = formula_frame$X_beta_reference

    # Tree structure
    , n_cats_per_tree = as.integer(model_frame$n_cats_per_tree)
    , first_cat_per_tree = as.integer(model_frame$first_cat_per_tree)

    # MPT structure
    , theta_to_branch_a = model_frame$a
    , theta_to_branch_b = model_frame$b
    , branches_to_cats = model_frame$c

    # Constants
    , is_constant = as.integer(model_frame$is_constant)
    , constants = as.numeric(constants)

    # Switches
    , show_data = as.integer(show_data)
    , make_predictions = as.integer(make_predictions)
    , set_priors = as.integer(set_priors)
    , joint_prior = as.integer(joint_prior)
    , mean_probability_parameterization =
      as.integer(mean_probability_parameterization)
    , theta_clamp = theta_clamp
  )


  # Continuous-outcome model -------------------------------------------------

  if(do_lm) {

    lm_y <- lm_formula_frame$y
    lm_y_sd <- stats::sd(lm_y)

    if(!is.finite(lm_y_sd) || lm_y_sd <= 0) {
      stop(
        "The continuous outcome must have positive finite standard deviation."
        , call. = FALSE
      )
    }

    theta_centered_lm <- lm_formula_frame$theta_centered_lm
    theta_raw_lm <- lm_formula_frame$theta_raw_lm

    storage.mode(theta_centered_lm) <- "integer"
    storage.mode(theta_raw_lm) <- "integer"

    standata <- c(
      standata
      , list(
        # Outcome
        lm_y = lm_y
        , lm_y_m = mean(lm_y)
        , lm_y_sd = lm_y_sd

        # Ordinary observed predictors
        , n_lm_alpha = lm_formula_frame$n_lm_alpha
        , X_lm_alpha = lm_formula_frame$X_lm_alpha
        , lm_alpha_scale = ifelse(
          lm_formula_frame$lm_alpha_names == "(Intercept)"
          , 1
          , 1 / 4
        ) |> array(dim = lm_formula_frame$n_lm_alpha) # needs to be a 1-D array

        # Terms containing latent MPT predictors
        , n_lm_beta = lm_formula_frame$n_lm_beta
        , X_lm_beta = lm_formula_frame$X_lm_beta

        # Which latent probabilities enter each lm_beta term
        , theta_centered_lm = theta_centered_lm
        , theta_raw_lm = theta_raw_lm

        # Priors
        , lm_beta_prior_sd = lm_beta_prior_sd
      )
    )
  }

  standata
}








#' Compile trial-level TreeStan data
#'
#' Internal bridge between compiled_mpt / compiled_mpt_formula and the
#' trial-level Stan backend. `y` may be either canonical integer category
#' indices or category names from the compiled MPT object.
#'
#' @keywords internal
make_trial_standata <- function(
  model_frame
  , formula_frame
  , y
  , parameterization = c("marginal_mean", "latent_location")
  , joint_prior = TRUE
  , theta_clamp = 1e-12
  , show_data = TRUE
  , set_priors = TRUE
) {

  parameterization <- match.arg(parameterization)

  if(!inherits(model_frame, "compiled_mpt")) {
    stop("Argument 'model_frame' must be a compiled_mpt object.", call. = FALSE)
  }

  if(!inherits(formula_frame, "compiled_mpt_formula")) {
    stop(
      "Argument 'formula_frame' must be a compiled_mpt_formula object."
      , call. = FALSE
    )
  }

  n_obs <- formula_frame$n_obs

  if(length(y) != n_obs) {
    stop(
      "Argument 'y' must contain one value per trial."
      , call. = FALSE
    )
  }

  # The formula compiler indexes only free MPT parameters, in precisely the
  # canonical order supplied by compiled_model_frame$free_param_idx.
  expected_parameter_names <- model_frame$parameter_names[model_frame$free_param_idx]

  if(!identical(formula_frame$parameter_names, expected_parameter_names)) {
    stop(
      "Formula and MPT parameter mappings are inconsistent."
      , call. = FALSE
    )
  }

  if(formula_frame$n_re < 1L) {
    stop(
      "The trial-level mixed backend currently requires at least one random-effects term."
      , call. = FALSE
    )
  }

  if(formula_frame$n_groups < 1L || length(formula_frame$group) != n_obs) {
    stop(
      "The compiled formula does not contain a valid grouping factor."
      , call. = FALSE
    )
  }


  # Response/category indices ------------------------------------------------

  if(is.factor(y)) y <- as.character(y)

  if(is.character(y)) {
    unknown <- setdiff(unique(y), model_frame$category_names)

    if(length(unknown)) {
      stop(
        "Categor"
        , if(length(unknown) > 1L) "ies " else "y "
        , paste(encodeString(unknown, quote = "'"), collapse = ", ")
        , " not found in the compiled MPT model."
        , call. = FALSE
      )
    }

    y <- match(y, model_frame$category_names)
  }

  y <- as.integer(y)

  if(anyNA(y) || any(y < 1L | y > model_frame$n_cats)) {
    stop("Invalid trial-level category indices in 'y'.", call. = FALSE)
  }


  # Constants ----------------------------------------------------------------

  constants <- model_frame$constants
  constants[is.na(constants)] <- 0


  # Stan data ----------------------------------------------------------------

  list(
    # Trials / subjects
    n_obs = as.integer(n_obs)
    , n_subjs = as.integer(formula_frame$n_groups)
    , subj = as.integer(formula_frame$group)
    , y = y

    # MPT structure
    , n_trees = as.integer(model_frame$n_trees)
    , n_cats = as.integer(model_frame$n_cats)
    , n_params = as.integer(model_frame$n_params)
    , n_free_params = as.integer(length(model_frame$free_param_idx))
    , n_branches = as.integer(model_frame$n_branches)

    , first_cat_per_tree = as.integer(model_frame$first_cat_per_tree)
    , n_cats_per_tree = as.integer(model_frame$n_cats_per_tree)
    , category_tree = as.integer(model_frame$category_tree)
    , first_branch_per_cat = as.integer(model_frame$first_branch_per_cat)
    , n_branches_per_cat = as.integer(model_frame$n_branches_per_cat)

    , theta_to_branch_a = model_frame$a
    , theta_to_branch_b = model_frame$b

    , is_constant = as.integer(model_frame$is_constant)
    , constants = unname(constants)
    , free_param_idx = as.integer(model_frame$free_param_idx)

    # Fixed effects
    , n_preds = as.integer(ncol(formula_frame$X))
    , X = formula_frame$X
    , n_beta = as.integer(length(formula_frame$beta_param))
    , beta_param = as.integer(formula_frame$beta_param)
    , beta_pred = as.integer(formula_frame$beta_pred)

    # Random effects
    , n_re_preds = as.integer(ncol(formula_frame$Z))
    , Z = formula_frame$Z
    , n_re = as.integer(length(formula_frame$re_param))
    , re_param = as.integer(formula_frame$re_param)
    , re_pred = as.integer(formula_frame$re_pred)

    # Switches
    , show_data = as.integer(isTRUE(show_data))
    , set_priors = as.integer(isTRUE(set_priors))
    , joint_prior = as.integer(isTRUE(joint_prior))
    , mean_probability_parameterization =
        as.integer(parameterization == "marginal_mean")
    , theta_clamp = theta_clamp
  )
}
