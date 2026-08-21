#' Estimate Latent-Trait Multinomial Processing Tree Models
#'
#' This function fits a latent-trait MPT model to the provided data using Stan.
#' It allows for the inclusion of predictors for the latent traits and can also
#' perform mediation analysis if an outcome variable is provided.
#'
#' @param model Character. Path to a file containing the MPT model equations.
#' @param restrictions A list of parameter restrictions. See details.
#' @param data A data frame containing the observed data. The column names must match the category names in the MPT model
#' @param formula An optional formula specifying the predictors for the latent traits. Default is ~ 1 (intercept only).
#' @param lm_y An optional numeric vector containing the outcome variable for mediation analysis. Default is NULL (no mediation).
#' @param chains Integer. Number of Markov chains to run. Default is 4.
#' @param cores Integer. Number of CPU cores to use for parallel processing. Default is 4.
#'
#' @param verbose Logical. If TRUE, prints additional information during processing. Default is FALSE.
#' @param ... Further arguments passed to [rstan::sampling()].
#'
#'
#' @export

fit_mpt <- function(
  model
  , data
  , restrictions
  , formula = ~ 1
  , lm_y = NULL
  , chains = 4L
  , cores  = 4L
  , refresh = 0L
  , verbose = FALSE
  , parameterization = c("marginal_mean", "latent_location")
  , joint_prior = TRUE
  , ...
) {

  args <- list(...)

  eqn_file <- args$eqn_file

  # Input validation ----
  if(length(eqn_file)) stop("Argument 'eqn_file' is deprecated. Please use 'model' instead.")
  if(missing(data)     || is.null(data    )) stop("Argument 'data' not set.")

  data <- as.data.frame(data, make.names = FALSE)



  if(missing(restrictions)) restrictions <- NULL


  parameterization <- match.arg(parameterization, several.ok = FALSE)
  joint_prior <- as.integer(isTRUE(joint_prior))

  do_lm <- isFALSE(is.null(lm_y))



  # process eqn file ----
  model_frame <- mpt_frame(
    eqn_file = model
  ) |>
    add_restrictions(restrictions = restrictions, verbose = verbose)

  which_column <- function(x, data) {
    y <- rep(NA, length(x))
    for (i in seq_along(x)) {
      y[i] <- which(colnames(data) == x[i])
    }
    y
  }

  # process data ----

  if(TRUE) {
    agg_data <- data[, colnames(model_frame$a), drop = FALSE]

    tree_indices <- lapply(
      X = model_frame$trees
      , FUN = which_column
      , data = agg_data
    )

    X <- model.matrix(object = formula, data = data)
    mf <- model.frame(formula = formula, data = data)

    if( ncol(mf) > 0L ) {
      marginal_means <- mf |>
        lapply(levels) |>
        do.call(what = "expand.grid")
      for (i in colnames(mf)) {
        contrasts(marginal_means[[i]]) <- attr(data[[i]], "contrasts")
      }
      X_marginal <- model.matrix(object = formula, data = marginal_means)
    } else {
      marginal_means <- data.frame()
      X_marginal <- matrix(1, nrow = 1L, ncol = 1L)
    }

    fake_constants <- model_frame$constants
    fake_constants[is.na(fake_constants)] <- 0

    standata <- list(
      n_subjs = nrow(agg_data)
      , n_preds = ncol(X)
      , n_params      = length(model_frame$constants)
      , n_free_params = sum(is.na(model_frame$constants))
      , n_branches = nrow(model_frame$a)
      , n_cats = length(unlist(tree_indices))
      , n_trees = length(tree_indices)
      , y = agg_data
      , X = X
      , X_marginal = X_marginal
      , n_marginal = nrow(X_marginal)
      # , matrix_a = model_frame$a
      # , matrix_b = model_frame$b
      , theta_to_branch_a = apply(X = model_frame$a, c(1, 3), FUN = sum)
      , theta_to_branch_b = apply(X = model_frame$b, c(1, 3), FUN = sum)
      , branches_to_cats = model_frame$c
      , show_data = 1
      , make_predictions = 1
      , set_priors = 1
      , joint_prior = joint_prior
      , is_constant = as.integer(!is.na(model_frame$constants))
      , constants = fake_constants
      , theta_clamp = 1e-12
      , mean_probability_parameterization = as.integer(parameterization == "marginal_mean")
    )

    if(do_lm) {
      standata <- c(standata, list(
          lm_y = unname(unlist(lm_y))
        , lm_y_m = mean(lm_y)
        , lm_y_sd = sd(lm_y)
        , lm_alpha_scale = array(c(0, rep(1/4, length.out = standata$n_preds - 1)), dim = standata$n_preds)
        , lm_beta_prior_sd = 2
      ))
    }

    # create empty indices
    # for(i in 1:9) {
    #   standata[[paste0("n_cats", i)]] <- 2
    #   standata[[paste0("idx", i)]] <- 1:2
    # }

    standata$n_cats_per_tree <- vector(mode = "integer", length = length(tree_indices))
    for(i in seq_along(tree_indices)) {
      standata$n_cats_per_tree[i] <- length(tree_indices[[i]])
      standata$first_cat_per_tree[i] <- as.integer(min(tree_indices[[i]]))
    }
  }
  # print(tree_indices)

  init_list <- lapply(
    X = seq_len(chains)
    , function(chain_id) {

      with(standata, {
        y <- list(
          beta       = matrix(runif(n_preds * n_free_params, -1, 1), n_preds, n_free_params)
          , sigma    = runif(n = n_free_params, min =  0.1, max = 0.8)
        )

        if(do_lm) {
          y$lm_beta  <- runif(n = n_free_params, min = -1  , max = 1  )
          y$lm_sigma <- runif(n = 1       , min =  0.2, max = 1  )
        }
        y
      })
    }
  )

  compiled_model <- if(do_lm) "mediation" else "latent_trait"

  out <- rstan::sampling(
    object = stanmodels[[compiled_model]]
    , data = standata
    , init = init_list
    , include = FALSE
    , pars = c(
      "eta"
      , if(compiled_model == "latent_trait") "phi_eta" else NULL
      , "L_Omega"
      , "probabilities"
      , "branch_probabilities"
    )
    , chains = chains
    , cores  = cores
    , refresh = refresh
    , ...
  )

  # Post-processing ----
  parameter_index <- seq_along(colnames(apply(X = model_frame$a, c(1, 3), FUN = sum)))
  names(parameter_index) <- colnames(apply(X = model_frame$a, c(1, 3), FUN = sum))


  # return object ----
  new(
    "treestanfit"
    , out
    , parameter_index = parameter_index
    # , X_marginal = X_marginal
    , marginal_means = marginal_means
    , standata = standata
    , model_frame = mf
  )
}
