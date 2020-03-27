

setMethod(
  "summary"
  , signature = c(object = "treestanfit")
  , definition = function(object, ...) {

    parameter_names <- names(sort(object@parameter_index[!duplicated(object@parameter_index)]))

    means <- callNextMethod(object, pars = "means")$summary
    rownames(means) <- parameter_names

    mu <- callNextMethod(object, pars = "mu")$summary
    rownames(mu) <- parameter_names

    sigma <- callNextMethod(object, pars = "sigma")$summary
    rownames(sigma) <- parameter_names

    # Variances/Covariances
    Sigma <- callNextMethod(object, pars = "Sigma")$summary
    rownames(Sigma) <- paste0(
      "cov["
      , rep(parameter_names, each = length(parameter_names))
      , ","
      , rep(parameter_names, times = length(parameter_names))
      , "]"
    )

    # Correlations
    # correlations <- callNextMethod(object, pars = "correlations")$summary
    # rownames(correlations) <- paste0(
    #   "cor["
    #   , rep(parameter_names, each = length(parameter_names))
    #   , ","
    #   , rep(parameter_names, times = length(parameter_names))
    #   , "]"
    # )

    # return
    list(
      "mean" = means
      , "mu" = mu
      , "sigma" = sigma
      , "Sigma" = Sigma
      # , "rho" = correlations
      # only for compatibility with print.stanfit(), will be removed
      , "summary" = means
    )
  }
)
