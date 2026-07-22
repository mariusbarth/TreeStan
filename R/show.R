

setMethod("show", signature = "treestanfit", definition = function(object) {
  print(summary(object, pars = "mean")$mean)
})
