#' Estimate a model's marginal likelihood
#'
#' Pass a fitted model to [bridgesampling::bridge_sampler()].
#' @param object A fitted model supported by [bridgesampling::bridge_sampler()].
#' @param ... Additional arguments passed to [bridgesampling::bridge_sampler()].
#' @return A `bridge` or `bridge_list` object, as returned by
#'   [bridgesampling::bridge_sampler()].
#' @seealso [bf()]
#' @template api-status
#' @export

setGeneric(
  name = "marginal_likelihood"
  , def = function(object, ...) {
    bridgesampling::bridge_sampler(
      samples = object
      , ...
    )
  }
)

#' Compare models using Bayes factors
#'
#' Compare bridge-sampling estimates, or estimate marginal likelihoods first
#' when both arguments are `treestanfit` models.
#' @param object1,object2 Bridge-sampling results, or fitted `treestanfit` models.
#' @param ... Additional arguments passed to [bridgesampling::bayes_factor()]
#'   by the default method. Currently ignored by the `treestanfit` method.
#' @return A `bf` object containing the Bayes factor in favor of `object1`
#'   over `object2`, as returned by [bridgesampling::bayes_factor()].
#' @details The `treestanfit` method calls [marginal_likelihood()] with its
#'   defaults for each model. Follow the parameter-saving requirements in
#'   [bridgesampling::bridge_sampler()] when fitting models for this purpose.
#' @seealso [marginal_likelihood()]
#' @template api-status
#' @export

setGeneric(
  "bf"
  , def = function(object1, object2, ...) {
    bridgesampling::bayes_factor(x1 = object1, x2 = object2, ...)
  }
)



#' @rdname bf
#' @export
setMethod(
  "bf"
  , signature = c(object1 = "treestanfit", object2 = "treestanfit")
  , definition = function(object1, object2, ...) {
    bridgesampling::bayes_factor(
      x1 = marginal_likelihood(object1)
      , x2 = marginal_likelihood(object2)
    )
  }
)


