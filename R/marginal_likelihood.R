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

#' @export

setGeneric(
  "bf"
  , def = function(object1, object2, ...) {
    bridgesampling::bayes_factor(x1 = object1, x2 = object2, ...)
  }
)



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


