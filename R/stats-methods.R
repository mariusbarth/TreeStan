#' Extract Model Coefficients
#'
#' Extract model coefficients from an object returned by [fit_mpt()]. This is
#' the [stats::coef()] method for objects of class `treestanfit`;
#' [stats::coefficients()] is an alias for the same generic.
#'
#' @inheritParams stats::coef object
#' @param pars Character. The group of model parameters to extract. One of:
#'   * `"theta"` (the default): subject-specific MPT process probabilities,
#'     arranged as subjects by MPT parameters.
#'   * `"delta"`: subject-specific deviations on the latent normal scale,
#'     arranged as subjects by free MPT parameters.
#'   * `"delta_raw"`: standardized subject effects with independent
#'     standard-normal priors, arranged as free MPT parameters by subjects.
#'   * `"beta"`: the vector of MPT fixed-effect regression coefficients.
#' @param ... Other arguments. Currently ignored.
#'
#' @returns Model coefficients extracted from `object`, represented as a
#'   [posterior::rvar()] containing their posterior draws. Each element of this
#'   random vector or array represents the posterior distribution of one model
#'   parameter. The dimensions index model parameters; draws are stored
#'   internally rather than as an additional visible dimension.
#'
#' @details
#' The parameter groups `"delta"` and `"delta_raw"` refer to the subject-level
#' latent-trait model.
#'
#' The returned random variables support array-style subsetting and draw-wise
#' arithmetic; see [posterior::rvar()] for their behavior. Use [posterior::E()]
#' for posterior means, [posterior::sd()] for posterior standard deviations,
#' and [stats::quantile()] for posterior quantiles. Use [posterior::draws_of()]
#' to obtain an ordinary array whose first dimension indexes posterior draws.
#' Draws are extracted with [rstan::extract()] using its default settings, so
#' warmup is excluded and chains are merged.
#'
#' @seealso [stats::coef()] for the generic, [fit_mpt()] for model fitting,
#'   [posterior::rvar()] for the return type, and [posterior::draws_of()] for
#'   access to the underlying draws.
#'
#' @examples
#' \dontrun{
#' # Given a fitted subject-level model returned by fit_mpt():
#' theta <- coef(fit, pars = "theta")
#' coefficients(fit, pars = "theta") # equivalent generic alias
#' dim(theta) # subjects by MPT parameters
#' posterior::E(theta)
#' posterior::sd(theta)
#' quantile(theta, probs = c(0.025, 0.975))
#' draws <- posterior::draws_of(theta) # draws by subjects by MPT parameters
#' }
#'
#' @method coef treestanfit
#' @export

coef.treestanfit <- function(
    object
    , pars = c("theta", "delta", "delta_raw", "beta", "sigma")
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

  free_param_idx <- object@standata$is_constant == 0L

  dimnames <- switch(
    pars
    , "theta" = list(
      subject = rownames(object@standata$y)
      , parameter = names(object@parameter_index)
    )
    , "delta" = list(
      subject = rownames(object@standata$y)
      , parameter = names(object@parameter_index)[free_param_idx]
    )
    , "beta" = list(
      term = object@formula_frame$term_names
    )
    , "sigma" = list(
      term = object@formula_frame$term_names
    )
    , "reference_mean_probabiliy" = list(
      reference = rownames(object@formula_frame)
      , parameter = names(object@parameter_index)[free_param_idx]
    )
  )

  posterior::rvar(
    rstan::extract(object, pars = pars)[[1L]]
    , dimnames = dimnames
  )
}
