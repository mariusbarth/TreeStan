#' Extract Model Coefficients
#'
#' Extract posterior samples of model parameters from an object of class `treestanfit`.
#'
#' @param object An object of class `treestanfit`.
#' @param pars A length-one character determining which model parameter to return.
#' @returns
#'   An object of class `posterior::rvar` that contains the posterior samples of
#'   the specified model parameters as random variables.
#'   See [posterior::rvar()] for details.
#' @method coef treestanfit
#' @export

coef.treestanfit <- function(
    object
    , pars = c("theta", "delta", "delta_raw")
    , ...
  ) {

  pars <- match.arg(pars, several.ok = FALSE)

  # x <- as.data.frame(object, pars = pars, ...) |>
  #   vapply(FUN = FUN, FUN.VALUE = numeric(1L))
  #
  # idx <- get_idx(names(x))
  # sizes <- apply(idx, MARGIN = 2L, FUN = max)
  # stopifnot(prod(sizes) == length(x))
  #
  # as.data.frame(
  #   matrix(x, nrow = sizes[[1L]], ncol = sizes[[2L]], dimnames = list(
  #     subject = rownames(object@standata$y)
  #     , parameter = names(object@parameter_index)
  #   ))
  #   , make.names = FALSE
  # )

  dimnames <- switch(
    pars
    , "theta" = list(
      subject = rownames(object@standata$y)
      , parameter = names(object@parameter_index)
    )
    , "delta" = list(
      subject = rownames(object@standata$y)
      , parameter = names(object@parameter_index)
    )
    , "delta_raw" = list(
      subject = rownames(object@standata$y)
      , parameter = names(object@parameter_index)
    )
  )

  posterior::rvar(
    rstan::extract(object, pars = pars)[[1L]]
    , dimnames = dimnames
  )
}
