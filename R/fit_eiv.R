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
#' @param chains Integer. Number of Markov chains to run. Default is 4.
#' @param cores Integer. Number of CPU cores to use for parallel processing. Default is 4.
#'
#' @param ... Further arguments passed to [rstan::sampling()].
#'
#'
#' @export

fit_eiv <- function(
    eqn_file
    , restrictions
    , data
    , formula = ~ 1
    , chains = 4L
    , cores  = min(chains, parallel::detectCores())
    , refresh = 0L
    , link = c("gamma", "lognormal", "exponential", "inv_gamma", "gamma_zi", "positive_normal_zi")
    , priors = c(
      set_prior("mu_d_prime_vis", family = "exponential", rate = 2.2)
      , set_prior("sigma_d_prime_vis", family = "gamma", shape = 1.5, rate = 1.1)
      , set_prior("phi_d_prime_vis", family = "logit_logistic", location = .6, scale = .8)
    )
    , ...
) {

  args <- list(...)

  # Input validation ----
  if(missing(eqn_file) || is.null(eqn_file)) stop("Argument 'eqn_file' not set.")
  if(missing(data)     || is.null(data    )) stop("Argument 'data' not set.")
  if(missing(restrictions)) restrictions <- NULL

  link <- match.arg(link, several.ok = FALSE)

  do_lm <- 0L



  # process eqn file ----
  model_frame <- mpt_frame(
    eqn_file = eqn_file
    # , restrictions = restrictions
  ) |>
    add_restrictions(restrictions = restrictions, verbose = FALSE)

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
      , n_crit = 2L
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
      , code = c(
        "gamma" = 1L
        , "lognormal" = 2L
        , "exponential" = 3L
        , "inv_gamma" = 4L
        , "gamma_zi" = 5L
        , "positive_normal_zi" = 6L
      )[link]
      , new_x = matrix(seq(-1, 6, length.out = 2e2L), ncol = 1L)
      , n_new = 2e2L
    ) |>
      c(lapply(priors, unname))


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
          # , theta = matrix(runif(n_params*n_subjs), nrow = n_subjs, ncol = n_params)
          # , d_prime_vis_pos = abs(rnorm(n_subjs))
          , d_prime_vis = matrix(runif(n = n_subjs), nrow = n_subjs, ncol = 1L)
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
    object = stanmodels[["eiv_regression"]]
    , data = standata
    , init = init_list
    , include = FALSE
    , pars = c("deltahat_tilde", "L_Omega", "probabilities", "branch_probabilities")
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


# utils

#' @export

set_prior <- function(
    x
    , family = c("normal", "lognormal", "exponential", "gamma", "logit_logistic", "beta")
    , ...
  ) {

  family_name <- match.arg(family, several.ok = FALSE)

  normal <- function(mu, sigma)
    list(code = 1, c(mu = mu, sigma = sigma))
  lognormal <- function(mu, sigma)
    list(code = 2, c(mu = mu, sigma = sigma))
  exponential <- function(rate)
    list(code = 3, c(rate = rate, .dummy = 0L))
  gamma <- function(shape, rate)
    list(code = 4, c(shape = shape, rate = rate))
  logit_logistic <- function(location, scale)
    list(code = 5, c(location = location, scale = scale))
  beta <- function(alpha, beta)
    list(code = 6, c(alpha = alpha, beta = beta))

  y <- do.call(family_name, list(...))
  names(y) <- paste0(c("code_", "prior_"), x)
  class(y) <- "prior_specification"
  y
}
