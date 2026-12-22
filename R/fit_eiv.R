#' Fit the subject-level errors-in-variables model
#'
#' @param formula Three latent and two measurement formulas. The shared grouping
#'   column is inferred from the latent formulas; see [parse_eiv_model()].
#' @param data One data frame containing trial-level or aggregated counts for
#'   both measurements. All response columns for an absent measurement are NA.
#' @param chains,cores,refresh Arguments passed to [rstan::sampling()].
#' @param link Distribution of the nonnegative visibility effects. Appending
#'   `_zi` selects the corresponding spike-and-slab distribution.
#' @param ... Further arguments passed to [rstan::sampling()].
#' @template api-status
#' @export
fit_eiv <- function(
  formula = list(
    dprime(visibility) ~ 1 + (1 | subject)
    , dprime(task) ~ 1 + (1 | subject)
    , dprime(conditioning) ~ dprime(visibility) + (1 | subject)
    , Binomial(k_vis, n_vis) ~ dprime(visibility, by = prime)
    , Binomial(k_con, n_con) ~
      dprime(task, by = target) + dprime(conditioning, by = prime)
  )
  , data
  , chains = 4L
  , cores = min(chains, parallel::detectCores())
  , refresh = 0L
  , link = c(
    "gamma"
    , "lognormal"
    , "positive_normal"
    , "gamma_zi"
    , "lognormal_zi"
    , "positive_normal_zi"
  )
  , ...
) {
  if(missing(data)) {
    stop("Argument 'data' is required.", call. = FALSE)
  }
  link <- match.arg(link)
  if("subject" %in% names(list(...))) {
    stop("Declare grouping in the latent formulas with `(1 | group)`; 'subject' is not a fit_eiv() argument.", call. = FALSE)
  }
  prepared <- make_eiv_data(formula = formula, data = data)
  n_subjs <- prepared$standata$n_subjs

  standata <- c(prepared$standata, list(
    show_data = 1L
    , regress = 1L
    , code = unname(c(
      gamma = 1L
      , lognormal = 2L
      , positive_normal = 3L
      , gamma_zi = 4L
      , lognormal_zi = 5L
      , positive_normal_zi = 6L
    )[link])
  ))

  init_list <- lapply(seq_len(chains), FUN = function(chain_id) {
    list(visibility = stats::runif(n_subjs))
  })

  keep_pars <- c(
    # Population-level parameters
    "mu_visibility"
    , "sigma_visibility"
    , "phi"
    , "mu_task_proficiency"
    , "sigma_task_proficiency"
    , "mu_criteria"
    , "sigma_criteria"
    , "L_criteria"
    , "lm_alpha"
    , "lm_beta"
    , "lm_sigma"
    # subject-level parameters
    , "visibility"
    , "task_proficiency"
    , "conditioning"
    , "conditioning_mean"
    # Generated quantities
    , "p_spike_subject"
  )


  out <- rstan::sampling(
    object = stanmodels[["eiv_regression"]]
    , data = standata
    , init = init_list
    , chains = chains
    , cores = cores
    , refresh = refresh
    , pars = keep_pars
    , include = TRUE
    , ...
  )

  parameter_index <- setNames(
    seq_len(ncol(standata$X))
    , c(
      "criterion_visibility"
      , "visibility"
      , "criterion_conditioning"
      , "task"
      , "conditioning"
    )
  )

  new(
    "eiv_regression"
    , out
    , parameter_index = parameter_index
    , marginal_means = data.frame()
    , standata = standata
    , model_frame = prepared$model_frame
  )
}
