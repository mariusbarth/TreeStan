
#' @exportMethod summary

setMethod(
  "summary"
  , signature = c(object = "treestanfit")
  , definition = function(object, ...) {

    parameter_names <- names(sort(object@parameter_index[!duplicated(object@parameter_index)]))

    means <- as.data.frame(
      callNextMethod(object, pars = "means")$summary
      , make.names = FALSE
      , check.names = FALSE
    )
    split_names <- strsplit(rownames(means), split = "\\[|\\]|,")
    cond <- as.integer(vapply(split_names, FUN = "[[", i = 2L, FUN.VALUE = character(1L)))
    param <- as.integer(vapply(split_names, FUN = "[[", i = 3L, FUN.VALUE = character(1L)))

    means <- cbind(
      object@marginal_means[cond, , drop = FALSE]
      , parameter = parameter_names[param]
      , means
    )
    rownames(means) <- NULL


    mu <- callNextMethod(object, pars = "mu")$summary
    # rownames(mu) <- parameter_names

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
    # rho <- callNextMethod(object, pars = "rho")$summary
    # rownames(rho) <- paste0(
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
      # , "rho" = rho
      # only for compatibility with print.stanfit(), will be removed
      , "summary" = callNextMethod(object, pars = c("mu", "sigma", "Sigma"))$summary
    )
  }
)
