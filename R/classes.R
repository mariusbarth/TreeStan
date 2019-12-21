#' @import methods
#' @importClassesFrom rstan stanfit

setClass(
  "treestanfit"
  , contains = "stanfit"
  , slots = c(
    parameter_index = "integer"
  )
)
