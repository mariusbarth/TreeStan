.eiv_rvar <- function(object, variable) {
  if(!methods::is(object, "eiv_regression")) {
    stop("'object' must be an eiv_regression fit.", call. = FALSE)
  }
  if(!is.character(variable) || length(variable) != 1L || is.na(variable) ||
     !nzchar(variable)) {
    stop("'variable' must be one nonempty parameter name.", call. = FALSE)
  }

  draws <- rstan::extract(
    object
    , pars = variable
    , permuted = FALSE
    , inc_warmup = FALSE
  )

  if(dim(draws)[3L] == 1L) {
    draws <- matrix(
      draws[, , 1L]
      , nrow = dim(draws)[1L]
      , ncol = dim(draws)[2L]
    )
  }

  posterior::rvar(draws, with_chains = TRUE)
}


#' Extract participant-level EIV estimates as random variables
#'
#' Returns one row per level of the grouping factor declared in the EIV
#' formulas. Posterior uncertainty is retained in `posterior::rvar` columns.
#'
#' `conditioning` is the participant's latent conditioning effect, whereas
#' `conditioning_mean` is its fitted value on the regression line. Their
#' difference is returned as the participant-level regression residual.
#'
#' @param object An `eiv_regression` fit.
#' @return A data frame containing the grouping column and `rvar` columns for
#'   visibility, conditioning, fitted conditioning, the regression residual,
#'   and spike membership.
#' @template api-status
#' @export
eiv_individual_rvars <- function(object) {
  if(!methods::is(object, "eiv_regression")) {
    stop("'object' must be an eiv_regression fit.", call. = FALSE)
  }

  out <- object@model_frame
  n_subjs <- object@standata$n_subjs

  if(!is.data.frame(out) || nrow(out) != n_subjs) {
    stop(
      "The stored model frame does not match the number of grouping levels."
      , call. = FALSE
    )
  }

  out$visibility            <- .eiv_rvar(object, "visibility")
  out$conditioning          <- .eiv_rvar(object, "conditioning")
  out$conditioning_mean     <- .eiv_rvar(object, "conditioning_mean")
  out$conditioning_residual <- out$conditioning - out$conditioning_mean
  out$p_spike               <- .eiv_rvar(object, "p_spike_subject")
  out
}

#' Extract individual posterior spike probabilities
#'
#' Extract saved subject-specific probabilities of belonging to the spike
#' component of a fitted zero-inflated EIV model.
#' @param x An `eiv_regression` fit containing `p_spike_subject` draws.
#' @param ... Reserved for additional arguments. Currently unused.
#' @return A [posterior::rvar()] with additional class
#'   `eiv_spike_probability`, with one probability per subject.
#' @seealso [eiv_individual_rvars()], [plot.eiv_spike_probability()]
#' @template api-status
#' @export
p_spike <- function(x, ...) {
  out <- .eiv_rvar(x, "p_spike_subject")
  class(out) <- c("eiv_spike_probability", class(out))
  out
}

#' Extract the EIV regression line as random variables
#'
#' Computes the posterior conditional mean of the latent conditioning effect,
#' `lm_alpha + lm_beta[1] * visibility`, without adding residual variation.
#'
#' @param object An `eiv_regression` fit.
#' @param visibility Numeric visibility values at which to evaluate the line.
#'   If `NULL`, a grid from zero through the largest posterior mean of the
#'   participant-level visibility effects is constructed.
#' @param length_out Number of points in the automatically constructed grid.
#' @return A data frame with numeric `visibility` and an `rvar` column named
#'   `conditioning_mean`.
#' @template api-status
#' @export
eiv_regression_rvars <- function(
  object
  , visibility = NULL
  , length_out = 100L
) {
  if(!methods::is(object, "eiv_regression")) {
    stop("'object' must be an eiv_regression fit.", call. = FALSE)
  }
  if(!identical(object@standata$regress, 1L)) {
    stop("The fitted model does not include the visibility regression.", call. = FALSE)
  }

  if(is.null(visibility)) {
    if(!is.numeric(length_out) || length(length_out) != 1L ||
       is.na(length_out) || !is.finite(length_out) ||
       length_out < 2 || length_out != floor(length_out)) {
      stop("'length_out' must be one integer of at least 2.", call. = FALSE)
    }

    # mean.rvar() summarizes every participant-specific rvar over draws.
    # rvar_mean() would average participants within each draw.
    visibility_mean <- mean(.eiv_rvar(object, "visibility"))

    upper <- max(visibility_mean)
    if(!is.finite(upper) || upper <= 0) upper <- 1

    visibility <- seq(0, upper, length.out = length_out)
  } else if(
    !is.numeric(visibility) || !length(visibility) ||
    anyNA(visibility) || any(!is.finite(visibility))
  ) {
    stop("'visibility' must contain finite numeric values.", call. = FALSE)
  }

  lm_alpha <- .eiv_rvar(object, "lm_alpha")
  lm_beta <- .eiv_rvar(object, "lm_beta")

  out <- data.frame(visibility = as.double(visibility))
  out$conditioning_mean <- lm_alpha + lm_beta[1L] * visibility

  out
}
