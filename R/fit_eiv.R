#' Estimate Latent-Trait Multinomial Processing Tree Models
#'
#' This function fits a latent-trait MPT model to the provided data using Stan.
#' It allows for the inclusion of predictors for the latent traits and can also
#' perform mediation analysis if an outcome variable is provided.
#'
#' @param eqn_file Character. Path to a file containing the MPT model equations.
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

fit_eiv <- function(
    eqn_file
    , restrictions
    , data
    , formula = ~ 1
    , lm_y = NULL
    , chains = 4L
    , cores  = 4L
    , refresh = 0L
    , verbose = FALSE
    , model = c("eiv_regression")
    , link = c("gamma", "lognormal", "exponential")
    , ...
) {

  args <- list(...)

  # Input validation ----
  if(missing(eqn_file) || is.null(eqn_file)) stop("Argument 'eqn_file' not set.")
  if(missing(data)     || is.null(data    )) stop("Argument 'data' not set.")
  if(missing(restrictions)) restrictions <- NULL

  model <- match.arg(model, several.ok = FALSE) # ensures length one
  link <- match.arg(link, several.ok = FALSE)

  do_lm <-as.integer(model == "mediation")



  # process eqn file ----
  model_frame <- mpt_frame(
    eqn_file = eqn_file
    # , restrictions = restrictions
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
      , n_params = dim(model_frame$a)[3]
      , n_branches = nrow(model_frame$a)
      , n_cats = length(unlist(tree_indices))
      , n_trees = length(tree_indices)
      , n_crit = 1L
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
      , is_constant = as.integer(!is.na(model_frame$constants))
      , constants = fake_constants
      , code = c("gamma" = 1L, "lognormal" = 2L, "exponential" = 3L)[link]
    )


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
        list(
          beta       = matrix(runif(n_preds * n_params, -1, 1), n_preds, n_params)
          , sigma    = runif(n = n_params, min =  0.1, max = 0.8)
        )
        # list(
          # dprime_visibility = runif(n = n_subjs, min = .01, max = 1)
          # , criterion_visibility = runif(n = n_subjs, min = -1, max = 1)
          # , theta = matrix(runif(n = n_subjs * n_params, min = .01, max = .99), nrow = n_subjs, ncol = n_params)
          # , probabilities = matrix(runif(n = n_subjs * n_cats, min = .01, max = .99), nrow = n_subjs, ncol = n_cats)
        # )
      })
    }
  )

  out <- rstan::sampling(
    object = stanmodels[[model]]
    , data = standata
    , init = init_list
    # , include = FALSE
    # , pars = c("deltahat_tilde", "eta", "L_Omega", "probabilities", "branch_probabilities")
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
    "eiv_regression"
    , out
    , parameter_index = parameter_index
    # , X_marginal = X_marginal
    , marginal_means = data.frame()
    , standata = standata
    , model_frame = data.frame()
  )
}
