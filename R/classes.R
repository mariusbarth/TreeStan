#' @import methods
#' @importClassesFrom rstan stanfit

setClass(
  "treestanfit"
  , contains = "stanfit"
  , slots = c(
    parameter_index = "integer"
    # , X_marginal = "matrix"
    , marginal_means = "data.frame"
    , standata = "list"
    , model_frame = "data.frame"
  )
)

setClass(
  "eiv_regression"
  , contains = "stanfit"
  , slots = c(
    parameter_index = "integer"
    # , X_marginal = "matrix"
    , marginal_means = "data.frame"
    , standata = "list"
    , model_frame = "data.frame"
  )
)
