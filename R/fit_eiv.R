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
  formula = ~ 1
  , data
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
  if(missing(data)     || is.null(data    )) stop("Argument 'data' not set.")

  link <- match.arg(link, several.ok = FALSE)




  # process data ----
  response_cells <- c("p", "u", "pp", "pu", "up", "uu")

  y <- as.matrix(data[, paste0("k_", response_cells), drop = FALSE])
  e <- as.matrix(data[, paste0("e_", response_cells), drop = FALSE])

  storage.mode(y) <- storage.mode(e) <- "double"
  n <- y + e

  stopifnot(
    all(is.finite(y)), all(is.finite(e))
    , all(y >= 0), all(e >= 0)
    , all(y == floor(y)), all(e == floor(e))
    , all(n <= .Machine$integer.max)
  )

  storage.mode(y) <- storage.mode(n) <- "integer"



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


  standata <- list(
    n_subjs = nrow(data)
    , n_preds = ncol(X)
    , n_crit = 2L
    , y = y
    , n = n
    , X = X
    , X_marginal = X_marginal
    , n_marginal = nrow(X_marginal)
    , show_data = 1L
    , make_predictions = 1L
    , set_priors = 1L
    , code = unname(c(
      gamma = 1L
      , lognormal = 2L
      , exponential = 3L
      , inv_gamma = 4L
      , gamma_zi = 5L
      , positive_normal_zi = 6L
    )[link])
    , new_x = matrix(seq(-1, 6, length.out = 200L), ncol = 1L)
    , n_new = 200L
  ) |>
    c(lapply(priors, unname))

  init_list <- lapply(seq_len(chains), FUN = function(chain_id) {
    list(
      d_prime_vis = matrix(runif(nrow(data)), ncol = 1L)
    )
  })



  out <- rstan::sampling(
    object = stanmodels[["eiv_regression"]]
    , data = standata
    , init = init_list
    , chains = chains
    , cores  = cores
    , refresh = refresh
    , ...
  )

  # Post-processing ----
  parameter_index <- setNames(
    seq_len(6L)
    , c("vis_pos", "vis_neg", "con_pp", "con_pn", "con_np", "con_nn")
  )

  parameter_names <- paste0("pleas_", response_cells)
  colnames(y) <- colnames(n) <- parameter_names

  parameter_index <- setNames(
    seq_along(parameter_names)
    , parameter_names
  )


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
