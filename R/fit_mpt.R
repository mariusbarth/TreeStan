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
  , lm_formula = NULL
  , chains = 4L
  , cores  = 4L
  , refresh = 0L
  , verbose = interactive()
  , parameterization = c("marginal_mean", "latent_location")
  , joint_prior = TRUE
  , ...
) {

  args <- list(...)

  if(length(args$lm_y)) stop("Argument 'lm_y' is deprecated. Please check ?fit_mpt for remedies.")

  # Input validation ----

  eqn_file <- args$eqn_file
  if(length(eqn_file)) stop("Argument 'eqn_file' is deprecated. Please use 'model' instead.")
  if(missing(data)     || is.null(data    )) stop("Argument 'data' not set.")

  data <- as.data.frame(data, make.names = FALSE)

  if(missing(restrictions)) restrictions <- NULL

  parameterization <- match.arg(parameterization, several.ok = FALSE)
  joint_prior <- isTRUE(joint_prior)
  do_lm <- !is.null(lm_formula)



  # Process eqn file ----
  model_frame <- mpt_frame(
    eqn_file = model
    , restrictions = restrictions
    , verbose = verbose
  )


  # Process formulas ----
  formula_frame <- parse_mpt_formula(
    formula
    , model_frame = model_frame
  ) |>
    compile_latent_trait_formula(
      data = data
    )



  # Continuous-outcome formula ----
  lm_formula_frame <- if(do_lm) {
    compile_lm_formula(
      lm_formula
      , data = data
      , model_frame = model_frame
    )
  } else {
    NULL
  }


  standata <- make_latent_trait_standata(
    model_frame = model_frame
    , formula_frame = formula_frame
    , data = data
    , lm_formula_frame = lm_formula_frame
    , show_data = TRUE
    , make_predictions = TRUE
    , set_priors = TRUE
    , joint_prior = joint_prior
    , mean_probability_parameterization = (parameterization == "marginal_mean")
    , theta_clamp = 1e-12
  )



  init_list <- lapply(
    X = seq_len(chains)
    , function(chain_id) {

      with(standata, {
        y <- list(
          beta       = runif(n_beta, -1, 1)
          , sigma    = runif(n = n_free_params, min =  0.1, max = 0.8)
        )

        if(do_lm) {
          y$lm_alpha_tilde <- runif(n = n_lm_alpha, min = -1  , max = 1) |>
            array(dim = n_lm_alpha)
          y$lm_beta        <- runif(n = n_lm_beta , min = -1  , max = 1) |>
            array(dim = n_lm_beta)
          y$lm_sigma       <- runif(n = 1L        , min =  0.2, max = 1)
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
      "linear_predictor"
      , "mean_probability_s"
      , "L_Omega"
      , "probabilities"
    )
    , chains = chains
    , cores  = cores
    , refresh = refresh
    , ...
  )


  # Post-processing ----
  parameter_index <- seq_along(model_frame$parameter_names)
  names(parameter_index) <- model_frame$parameter_names


  # return object ----
  new(
  "treestanfit"
    , out
    , parameter_index = parameter_index
    , model_frame = model_frame
    , formula_frame = formula_frame
    , lm_formula_frame = lm_formula_frame
    , standata = standata
  )
}
