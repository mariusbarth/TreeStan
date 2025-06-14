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
  if(missing(restrictions)) restrictions <- NULL



  # process eqn file ----
  model_frame <- mpt_frame(
    eqn_file = eqn_file
    , restrictions = restrictions
  )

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

    standata <- list(
      n_subjs = nrow(agg_data)
      , n_conds = 1L
      , n_params = dim(model_frame$a)[3]
      , n_branches = nrow(model_frame$a)
      , n_cats = length(unlist(tree_indices))
      , n_trees = length(tree_indices)
      , y = agg_data
      # , matrix_a = model_frame$a
      # , matrix_b = model_frame$b
      , theta_to_branch_a = apply(X = model_frame$a, c(1, 3), FUN = sum)
      , theta_to_branch_b = apply(X = model_frame$b, c(1, 3), FUN = sum)
      , branches_to_cats = model_frame$c
      , show_data = 1
      , make_predictions = 1
      , set_priors = 1
    )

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
  print(tree_indices)

  out <- rstan::sampling(
    stanmodels$latent_trait
    , data = standata
    , include = FALSE
    , pars = c("L_Omega", "deltahat_tilde")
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
  )
}
