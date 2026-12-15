#' Estimate Latent-Trait Multinomial Processing Tree Models
#'
#' This function fits a latent-trait MPT model to the provided data using Stan.
#' It allows for the inclusion of predictors for the latent traits and can also
#' perform mediation analysis if an outcome variable is provided.
#'
#' @param model Character. Path to a file containing the MPT model equations.
#' @param restrictions A list of parameter restrictions. See details.
#' @param data A data frame containing the observed data.
#' @param response Optional character naming the MPT response column.
#'   If supplied, `data` is interpreted as trial-level data with one row per
#'   trial. If `NULL`, category counts are expected in separate columns.
#' @param formula An optional formula specifying the predictors for the latent traits. Default is ~ 1 (intercept only).
#' @param lm_formula Optional formula specifying the continuous-outcome model.
#'   Use `theta(D)` for a centered process-probability predictor,
#'   `theta(D, center = FALSE)` for its uncentered value, `delta(D)` for
#'   the correlated latent-normal deviation of free MPT parameter `D`, or
#'   `mu(D)` for its latent normal location before adding that deviation.
#'   These terms can be combined with observed predictors and formula
#'   interactions. Trial-level models also support them in outcome random slopes.
#' @param chains Integer. Number of Markov chains to run. Default is 4.
#' @param cores Integer. Number of CPU cores to use for parallel processing. Default is 4.
#' @param refresh Integer. Number of sampling iterations between progress updates.
#'   Default is 0, which suppresses sampling progress output.
#' @param verbose Logical. If `TRUE`, print additional information during
#'   processing. Defaults to `interactive()`.
#' @param parameterization Character. Parameterization of the MPT regression.
#'   With `"marginal_mean"` (the default), the standard-normal cumulative
#'   distribution function applied to the fixed-effects linear predictor gives
#'   the population mean process probability after integrating over random
#'   effects. With `"latent_location"`, the linear predictor is the location of
#'   the latent normal distribution; its standard-normal cumulative distribution
#'   function gives the population median process probability, and the population
#'   mean also depends on random-effect variance.
#' @param joint_prior Logical. Whether to attenuate random-effect standard
#'   deviations by `sqrt(4 * m * (1 - m))`, where `m` is the population mean
#'   process probability. Default is `FALSE`. This reduces heterogeneity near
#'   probabilities of zero and one while preserving the specified population
#'   mean. Only applies when `parameterization = "marginal_mean"`; ignored for
#'   `"latent_location"`.
#' @param save_trial_parameters Logical. Save posterior draws of trial-specific
#'   `theta`, `delta`, and `latent_location`? Default is `FALSE` to reduce memory
#'   use. Set to `TRUE` to extract these draws or plot continuous-outcome
#'   relationships from a trial-level fit. These quantities are still computed
#'   during sampling and can be used in `lm_formula` regardless of this option.
#'   Only applies to trial-level models.
#' @param beta_prior_sd Scale of fixed-effects prior. Experimental, might
#'   be removed in a future release.
#' @param ... Further arguments passed to [rstan::sampling()].
#'
#' @returns An S4 object of class `treestanfit`, extending [rstan::stanfit-class],
#'   containing posterior draws, the model and formula specifications, and the
#'   data supplied to Stan. Use `summary()` to summarize the fitted model and
#'   `coef()` to extract posterior draws of model parameters.
#'
#' @details
#' In `lm_formula`, `delta(parameter)` uses the effective random contribution
#' that enters the probit predictor of the MPT process probability. It includes
#' correlated random effects and any attenuation induced by `joint_prior`.
#' For subject-level models this is the subject's latent deviation; for
#' trial-level models it is the sum of the trial's random-intercept and
#' random-slope contributions. It is not recentered over the observed sample.
#' A parameter without trial-level MPT random effects has a zero `delta()`
#' predictor. Only free MPT parameters can be used in latent predictor terms.
#'
#' The `mu(parameter)` predictor always uses `latent_location`, under either
#' MPT parameterization. Under `"marginal_mean"`, this includes the variance
#' adjustment that preserves the specified population mean probability and
#' any dependence of that adjustment on `joint_prior`. Under `"latent_location"`,
#' it is the fixed-effects linear predictor. Thus, apart from the numerical
#' boundary adjustment, `theta(D, center = FALSE) = pnorm(mu(D) + delta(D))`.
#' The `mu()` term is not empirically centered. Its value under `"marginal_mean"`
#' differs from `summary(fit)$mu`, which reports the unadjusted reference-grid
#' fixed-effects predictor. For example, `lm_formula = y ~ mu(D) + delta(D)`
#' includes the latent location and individual deviation as separate predictors.
#'
#' Outcome coefficients for `mu()` and `delta()` express effects per unit on
#' their latent-normal scale, with the outcome standardized. For continuous-outcome plots,
#' use `plot(fit, component = "lm", pars = "D", predictor = "delta")`.
#' Conditional plots hold other latent deviations at zero unless specified in
#' `delta_at`, and hold probability predictors at their draw-wise means unless
#' specified in `theta_at`. Each plot varies its selected predictor while
#' holding the other latent predictors fixed. Use `predictor = "mu"` to plot
#' latent locations. Other latent locations are held at their draw-wise means
#' unless specified in `mu_at`.
#'
#' @export

fit_mpt <- function(
  model
  , restrictions
  , data
  , response = NULL
  , formula = ~ 1
  , lm_formula = NULL
  , chains = 4L
  , cores  = 4L
  , refresh = 0L
  , verbose = interactive()
  , parameterization = c("marginal_mean", "latent_location")
  , joint_prior = FALSE
  , save_trial_parameters = FALSE
  , beta_prior_sd = NULL
  , ...
) {

  args <- list(...)


  # Filter deprecated arguments
  if(length(args$lm_y)) stop("Argument 'lm_y' is deprecated. Please check ?fit_mpt for remedies.")
  if(length(args$eqn_file)) stop("Argument 'eqn_file' is deprecated. Please use 'model' instead.")

  # Input validation ----
  if(missing(data)     || is.null(data    )) stop("Argument 'data' not set.")
  data <- as.data.frame(data, make.names = FALSE)

  if(
    !is.null(response)
    && (
      !is.character(response)
      || length(response) != 1L
      || is.na(response)
      || !nzchar(response)
    )
  ) {
    stop(
      "Argument 'response' must be NULL or a length-one character."
      , call. = FALSE
    )
  }

  if(missing(restrictions)) restrictions <- NULL

  parameterization <- match.arg(parameterization, several.ok = FALSE)
  if(!is.logical(save_trial_parameters) || length(save_trial_parameters) != 1L || is.na(save_trial_parameters)) {
    stop("Argument 'save_trial_parameters' must be TRUE or FALSE.", call. = FALSE)
  }
  joint_prior <- isTRUE(joint_prior)
  do_lm <- !is.null(lm_formula)
  trial_level <- !is.null(response)



  # Process eqn file ----
  model_frame <- mpt_frame(
    eqn_file = model
    , restrictions = restrictions
    , verbose = verbose
  )


  # Process MPT formulas ----
  parsed_formula <- parse_mpt_formula(
    formula
    , model_frame = model_frame
  )

  has_random_terms <- any(
    lengths(
      lapply(parsed_formula$formulas, FUN = reformulas::findbars)
    ) > 0L
  )

  if(!trial_level && has_random_terms) {
    stop(
      "Random effects in 'formula' require trial-level data. ",
      "Specify the MPT response column via 'response'."
      , call. = FALSE
    )
  }

  if(trial_level) {
    formula_frame <- compile_trial_formula(parsed_formula, data = data)
  } else {
    formula_frame <- compile_latent_trait_formula(parsed_formula, data = data)
  }


  # Process continuous-outcome formula ----
  if(do_lm) {
    lm_formula_frame <- compile_lm_formula(
      lm_formula
      , data = data
      , model_frame = model_frame
    )
  } else {
    lm_formula_frame <- NULL
  }

  # Stan data ----
  if(trial_level) {
    standata <- make_trial_standata(
      model_frame = model_frame
      , formula_frame = formula_frame
      , data = data
      , response = response
      , lm_formula_frame = lm_formula_frame
      , show_data = TRUE
      , make_predictions = TRUE
      , set_priors = TRUE
      , joint_prior = joint_prior
      , mean_probability_parameterization = (parameterization == "marginal_mean")
      , theta_clamp = 1e-12
      # , beta_prior_sd = beta_prior_sd
    )
  } else {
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
      , beta_prior_sd = beta_prior_sd
    )
  }

  # Initial values ----
  init_list <- make_mpt_inits(
    standata
    , n_chains = chains
    , trial_level = trial_level
    , do_lm = do_lm
  )

  # Stan backend ----
  compiled_model <- if(trial_level) "trial_mediation" else "mediation"

  # Included/excluded parameters ----
  pars <- if(trial_level) {

    c(
      # For summary() method
      "reference_mean_probability", "reference_predictor", "re_sigma"
      , "rho_lower"
      , "t1_observed", "t1_rep", "t2_observed", "t2_rep"
      , "t1_individual_rep", "t1_individual_observed"
      , count_effect_size_pars()
      , "beta"
      , "lm_beta"
      , if(save_trial_parameters) c("theta", "delta", "latent_location")
      , if(do_lm) c("lm_alpha", "lm_y_predicted", "lm_y_rep")
    )

  } else {

    c(
      "linear_predictor"
      , "mean_probability_s"
      , "L_Omega"
      , "probabilities"
    )
  }




  out <- rstan::sampling(
    object = stanmodels[[compiled_model]]
    , data = standata
    , init = init_list
    , include = if(trial_level) TRUE else FALSE # whitelist for trial-level, blacklist for subject-level m
    , pars = pars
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
    , data = data
  )
}
