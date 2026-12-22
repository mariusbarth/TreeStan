

#' Show a fitted MPT model
#'
#' @param object A fitted `treestanfit` model.
#' @return The population-mean summary, invisibly, as returned by [base::print()].
#' @rdname show-treestanfit-method
setMethod("show", signature = "treestanfit", definition = function(object) {
  print(summary(object, pars = "mean")$mean)
})
