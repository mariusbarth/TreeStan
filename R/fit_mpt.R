#' Estimate a Hierarchical Multinomial Processing Tree Model
#'
#'
#'
#' @export

fit_mpt <- function(
  eqn_file
  , restrictions
  , data
  , ...
) {

  args <- list(...)

  # Input validation ----
  if(missing(eqn_file) || is.null(eqn_file)) stop("Argument `eqn_file` not set.")
  if(missing(data) || is.null(data)) stop("Argument `data` not set.")

  # process eqn file ----
  model_frame <- TreeStan:::create_frame(
    eqn_file = eqn_file
    , restrictions = restrictions
  )
  cats_in_eqn <- model_frame$mergedTree$Category

  # create a Stan representation of the model frame ----
  stan_code <- create_stan_code(model_frame)
  if(isTRUE(debug))  cat(stan_code, file = "debug-model.stan") # cat to inspect


  # create a `stanmodel` object, compile code ----
  message("Compling Stan code (if necessary)...")
  stanmodel <- rstan::stan_model(model_code = stan_code)



  # process data ----

  if(TRUE) {
    agg_data <- data[, model_frame$mergedTree$Category, drop = FALSE]

    standata <- list(
      n_subjs = nrow(agg_data)
      , n_conds = 1L
      , n_params = length(unique(model_frame$SubPar$theta))
      , n_cats = length(unique(model_frame$mergedTree$Category))
      , y = agg_data
      , show_data = 1
      , make_predictions = 1
      , set_priors = 1
    )

    for(i in seq_along(model_frame$cats_by_tree)) {
      standata[[paste0("idx", i)]] <- model_frame$cats_by_tree[[i]]
    }

  }

  # sample from model ----
  message("Sampling...")

  args$object <- stanmodel
  args$data <- standata
  args$cores <- treestan_options("cores")
  args$refresh <- treestan_options("refresh")

  sampling <- rstan::sampling
  out <- do.call("sampling", args)



  # Post-processing ----
  parameter_index <- model_frame$SubPar$theta
  names(parameter_index) <- model_frame$SubPar$Parameter


  # return object ----
  new(
    "treestanfit"
    , out
    , parameter_index = parameter_index
  )
}
