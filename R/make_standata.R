

#' @keywords internal

as_stan_array <- function(
    x
    , mode = c("integer", "numeric")
) {

  mode <- match.arg(mode)

  x <- switch(
    mode
    , integer = as.integer(x)
    , numeric = as.numeric(x)
  )

  array(
    unname(x)
    , dim = length(x)
  )
}


#' @keywords internal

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
    , beta_prior_sd = NULL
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

  if(do_lm && lm_formula_frame$n_lm_re > 0L) {
    stop(
      "Random effects in 'lm_formula' are only supported by the trial-level model."
      , call. = FALSE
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


  # Prior scale for MPT parameters
  if(is.null(beta_prior_sd)) {
    beta_prior_sd <- .25
  }
  if(length(beta_prior_sd) == 1L) {
    beta_prior_sd <- ifelse(formula_frame$beta_terms == "(Intercept)", 1, beta_prior_sd)
  } else {
    stop("Currently, only a single value may be supplied as the scale of beta -- this one only applies to non-intercept terms.")
  }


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
    , beta_prior_sd = beta_prior_sd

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
    , do_lm = as.integer(do_lm)
    , show_data = as.integer(show_data)
    , make_predictions = as.integer(make_predictions)
    , set_priors = as.integer(set_priors)
    , joint_prior = as.integer(joint_prior)
    , mean_probability_parameterization = as.integer(mean_probability_parameterization)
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

    lm_standata <- list(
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
      , delta_lm = unname(lm_formula_frame$delta_lm)
      , mu_lm = unname(lm_formula_frame$mu_lm)

      # Priors
      , lm_beta_prior_sd = lm_beta_prior_sd
    )
  } else {
    lm_standata <- list(
      lm_y = rep(0, formula_frame$n_obs)
      , lm_y_m = 0
      , lm_y_sd = 1

      , n_lm_alpha = 0L
      , X_lm_alpha = matrix(
        numeric(0L)
        , nrow = formula_frame$n_obs
        , ncol = 0L
      )
      , lm_alpha_scale = array(
        numeric(0L)
        , dim = 0L
      )

      , n_lm_beta = 0L
      , X_lm_beta = matrix(
        numeric(0L)
        , nrow = formula_frame$n_obs
        , ncol = 0L
      )

      , theta_centered_lm = matrix(
        integer(0L)
        , nrow = 0L
        , ncol = length(model_frame$free_param_idx)
      )
      , theta_raw_lm = matrix(
        integer(0L)
        , nrow = 0L
        , ncol = length(model_frame$free_param_idx)
      )

      , lm_beta_prior_sd = lm_beta_prior_sd
    )
  }

  if(!do_lm) {
    lm_standata$delta_lm <- matrix(
      integer(0L), nrow = 0L, ncol = length(model_frame$free_param_idx)
    )
    lm_standata$mu_lm <- lm_standata$delta_lm
  }

  c(standata, lm_standata)
}


#' @keywords internal

make_trial_standata <- function(
    model_frame
    , formula_frame
    , data
    , response = "category"
    , lm_formula_frame = NULL
    , show_data = TRUE
    , make_predictions = TRUE
    , set_priors = TRUE
    , joint_prior = TRUE
    , mean_probability_parameterization = TRUE
    , theta_clamp = 1e-12
    , lm_beta_prior_sd = 2
) {

  # Input validation ---------------------------------------------------------

  if(!inherits(model_frame, "compiled_mpt")) {
    stop(
      "'model_frame' must inherit from class 'compiled_mpt'."
      , call. = FALSE
    )
  }

  if(!inherits(formula_frame, "compiled_trial_formula")) {
    stop(
      "'formula_frame' must inherit from class 'compiled_trial_formula'."
      , call. = FALSE
    )
  }

  if(
    length(response) != 1L
    || !is.character(response)
    || !response %in% names(data)
  ) {
    stop(
      "'response' must name a column in 'data'."
      , call. = FALSE
    )
  }

  do_lm <- !is.null(lm_formula_frame)

  if(
    do_lm
    && !inherits(lm_formula_frame, "compiled_lm_formula")
  ) {
    stop(
      "'lm_formula_frame' must inherit from class 'compiled_lm_formula'."
      , call. = FALSE
    )
  }

  data <- as.data.frame(data, make.names = FALSE)

  n_trials <- nrow(data)

  if(formula_frame$n_obs != n_trials) {
    stop(
      "'formula_frame' does not match the number of rows in 'data'."
      , call. = FALSE
    )
  }

  if(
    do_lm
    && lm_formula_frame$n_obs != n_trials
  ) {
    stop(
      "'lm_formula_frame' does not match the number of rows in 'data'."
      , call. = FALSE
    )
  }




  # Parameter mapping --------------------------------------------------------

  free_parameter_names <- model_frame$parameter_names[
    model_frame$free_param_idx
  ]

  if(!identical(formula_frame$parameter_names, free_parameter_names)) {
    stop(
      "'formula_frame' does not match the free parameters in 'model_frame'."
      , call. = FALSE
    )
  }


  # Trial responses ----------------------------------------------------------

  category <- as.character(
    data[[response]]
  )

  y <- match(
    category
    , model_frame$category_names
  )

  if(anyNA(y)) {

    unknown <- unique(
      category[is.na(y)]
    )

    stop(
      "Unknown or missing MPT categor"
      , if(length(unknown) > 1L) "ies: " else "y: "
      , paste(
        encodeString(unknown, quote = "'")
        , collapse = ", "
      )
      , "."
      , call. = FALSE
    )
  }

  y <- as.integer(y)

  trial_tree <- as.integer(
    model_frame$category_tree[y]
  )


  # Constants ---------------------------------------------------------------

  constants <- model_frame$constants
  constants[is.na(constants)] <- 0


  # Random-effect blocks -----------------------------------------------------

  n_re_per_param <- unname(formula_frame$n_re_per_param)

  first_re_per_param <- cumsum(
    c(1L, head(n_re_per_param, -1L))
  )


  # MPT component ------------------------------------------------------------

  standata <- list(
    # Trial structure
    n_trials = n_trials
    , n_groups = formula_frame$n_groups
    , group = as_stan_array(formula_frame$group)
    , y = as_stan_array(y)
    , trial_tree = as_stan_array(trial_tree)

    # MPT dimensions
    , n_params = model_frame$n_params
    , n_free_params = length(model_frame$free_param_idx)
    , n_branches = model_frame$n_branches
    , n_cats = model_frame$n_cats
    , n_trees = model_frame$n_trees

    # Fixed effects
    , n_beta = formula_frame$n_beta
    , X_beta = unname(formula_frame$X_beta)
    , beta_param = as_stan_array(formula_frame$beta_param)

    # Random effects
    , n_re = formula_frame$n_re
    , Z_re = unname(formula_frame$Z_re)
    , re_param = as_stan_array(formula_frame$re_param)
    , n_re_per_param = as_stan_array(n_re_per_param)
    , first_re_per_param = as_stan_array(first_re_per_param)

    # Reference-grid predictions
    , n_reference = formula_frame$n_reference
    , X_beta_reference = unname(formula_frame$X_beta_reference)
    , Z_re_reference = unname(formula_frame$Z_re_reference)

    # Sparse category -> branch structure
    , first_branch_per_cat = as_stan_array(model_frame$first_branch_per_cat)
    , n_branches_per_cat   = as_stan_array(model_frame$n_branches_per_cat)

    # Tree -> category structure
    , first_cat_per_tree = as_stan_array(model_frame$first_cat_per_tree)
    , n_cats_per_tree    = as_stan_array(model_frame$n_cats_per_tree)

    # MPT equations
    , theta_to_branch_a = unname(model_frame$a)
    , theta_to_branch_b = unname(model_frame$b)

    # Constants
    , is_constant = as_stan_array(model_frame$is_constant)
    , constants = as_stan_array(constants, mode = "numeric")

    # Options
    , do_lm = as.integer(do_lm)
    , show_data = as.integer(isTRUE(show_data))
    , make_predictions = as.integer(isTRUE(make_predictions))
    , set_priors = as.integer(isTRUE(set_priors))
    , joint_prior = as.integer(isTRUE(joint_prior))
    , mean_probability_parameterization =
      as.integer(isTRUE(mean_probability_parameterization))
    , theta_clamp = theta_clamp
  )


  # Continuous outcome -------------------------------------------------------

  n_free_params <- length(model_frame$free_param_idx)

  if(do_lm) {

    lm_y <- lm_formula_frame$y

    lm_y_m <- mean(lm_y)
    lm_y_sd <- stats::sd(lm_y)

    if(
      !is.finite(lm_y_sd)
      || lm_y_sd <= 0
    ) {
      stop(
        "The continuous outcome must have non-zero finite variance."
        , call. = FALSE
      )
    }

    lm_alpha_scale <- ifelse(
      lm_formula_frame$lm_alpha_names == "(Intercept)"
      , 1
      , 1 / 4
    ) |>
      as.numeric() |>
      array(dim = lm_formula_frame$n_lm_alpha)

    lm_standata <- list(
      # Outcome
      lm_y = unname(lm_y)
      , lm_y_m = lm_y_m
      , lm_y_sd = lm_y_sd

      # Ordinary fixed effects
      , n_lm_alpha = lm_formula_frame$n_lm_alpha
      , X_lm_alpha = unname(lm_formula_frame$X_lm_alpha)
      , lm_alpha_scale = lm_alpha_scale

      # Fixed effects involving theta()
      , n_lm_beta = lm_formula_frame$n_lm_beta
      , X_lm_beta = unname(lm_formula_frame$X_lm_beta)
      , theta_centered_lm = unname(
        lm_formula_frame$theta_centered_lm
      )
      , theta_raw_lm = unname(
        lm_formula_frame$theta_raw_lm
      )
      , delta_lm = unname(lm_formula_frame$delta_lm)
      , mu_lm = unname(lm_formula_frame$mu_lm)
      , lm_beta_prior_sd = array(
        rep(lm_beta_prior_sd, length.out = lm_formula_frame$n_lm_beta)
        , dim = lm_formula_frame$n_lm_beta
      )

      # LM random effects
      , n_lm_re = lm_formula_frame$n_lm_re
      , Z_lm_re = unname(lm_formula_frame$Z_lm_re)
      , n_lm_groups = lm_formula_frame$n_lm_groups
      , lm_group = as_stan_array(lm_formula_frame$lm_group)

      # theta() terms in LM random effects
      , theta_centered_lm_re = unname(
        lm_formula_frame$theta_centered_lm_re
      )
      , theta_raw_lm_re = unname(
        lm_formula_frame$theta_raw_lm_re
      )
      , delta_lm_re = unname(lm_formula_frame$delta_lm_re)
      , mu_lm_re = unname(lm_formula_frame$mu_lm_re)
    )

  } else {

    lm_standata <- list(
      # Dummy outcome
      lm_y = rep(0, n_trials)
      , lm_y_m = 0
      , lm_y_sd = 1

      # No ordinary fixed effects
      , n_lm_alpha = 0L
      , X_lm_alpha = matrix(
        numeric(0L)
        , nrow = n_trials
        , ncol = 0L
      )
      , lm_alpha_scale = array(
        numeric(0L)
        , dim = 0L
      )

      # No theta() fixed effects
      , n_lm_beta = 0L
      , X_lm_beta = matrix(
        numeric(0L)
        , nrow = n_trials
        , ncol = 0L
      )
      , theta_centered_lm = matrix(
        integer(0L)
        , nrow = 0L
        , ncol = n_free_params
      )
      , theta_raw_lm = matrix(
        integer(0L)
        , nrow = 0L
        , ncol = n_free_params
      )
      , lm_beta_prior_sd = lm_beta_prior_sd

      # No LM random effects
      , n_lm_re = 0L
      , Z_lm_re = matrix(
        numeric(0L)
        , nrow = n_trials
        , ncol = 0L
      )
      , n_lm_groups = 1L
      , lm_group = as_stan_array(
        rep.int(1L, n_trials)
      )

      # No theta() random slopes
      , theta_centered_lm_re = matrix(
        integer(0L)
        , nrow = 0L
        , ncol = n_free_params
      )
      , theta_raw_lm_re = matrix(
        integer(0L)
        , nrow = 0L
        , ncol = n_free_params
      )
    )
  }

  if(!do_lm) {
    lm_standata$delta_lm <- matrix(integer(0L), nrow = 0L, ncol = n_free_params)
    lm_standata$delta_lm_re <- matrix(integer(0L), nrow = 0L, ncol = n_free_params)
    lm_standata$mu_lm <- lm_standata$delta_lm
    lm_standata$mu_lm_re <- lm_standata$delta_lm_re
    lm_standata$lm_beta_prior_sd <- array(numeric(0L), dim = 0L)
  }

  standata <- c(
    standata
    , lm_standata
  )


  # Final consistency checks -------------------------------------------------

  stopifnot(
    length(standata$y) == n_trials
    , length(standata$trial_tree) == n_trials
    , length(standata$group) == n_trials

    , nrow(standata$X_beta) == n_trials
    , ncol(standata$X_beta) == standata$n_beta
    , length(standata$beta_param) == standata$n_beta

    , nrow(standata$Z_re) == n_trials
    , ncol(standata$Z_re) == standata$n_re
    , length(standata$re_param) == standata$n_re

    # Reference-grid designs
    , nrow(standata$X_beta_reference) ==
      standata$n_reference
    , ncol(standata$X_beta_reference) ==
      standata$n_beta

    , nrow(standata$Z_re_reference) ==
      standata$n_reference
    , ncol(standata$Z_re_reference) ==
      standata$n_re

    , length(standata$n_re_per_param) ==
      standata$n_free_params
    , length(standata$first_re_per_param) ==
      standata$n_free_params

    , length(standata$lm_y) == n_trials

    , nrow(standata$X_lm_alpha) == n_trials
    , ncol(standata$X_lm_alpha) == standata$n_lm_alpha

    , nrow(standata$X_lm_beta) == n_trials
    , ncol(standata$X_lm_beta) == standata$n_lm_beta

    , nrow(standata$theta_centered_lm) ==
      standata$n_lm_beta
    , nrow(standata$theta_raw_lm) ==
      standata$n_lm_beta
    , identical(dim(standata$delta_lm), c(standata$n_lm_beta, n_free_params))
    , identical(dim(standata$mu_lm), c(standata$n_lm_beta, n_free_params))

    , nrow(standata$Z_lm_re) == n_trials
    , ncol(standata$Z_lm_re) == standata$n_lm_re
    , length(standata$lm_group) == n_trials

    , nrow(standata$theta_centered_lm_re) ==
      standata$n_lm_re
    , nrow(standata$theta_raw_lm_re) ==
      standata$n_lm_re
    , identical(dim(standata$delta_lm_re), c(standata$n_lm_re, n_free_params))
    , identical(dim(standata$mu_lm_re), c(standata$n_lm_re, n_free_params))
  )

  standata
}



