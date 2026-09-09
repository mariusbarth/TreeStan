
setOldClass("compiled_mpt")
setOldClass("compiled_latent_trait_formula")
setOldClass("compiled_lm_formula")

setClassUnion(
  "compiled_lm_formula_OR_NULL"
  , c("compiled_lm_formula", "NULL")
)


#' @import methods
#' @importClassesFrom rstan stanfit

setClass(
  "treestanfit"
  , contains = "stanfit"
  , slots = c(
    parameter_index = "integer"
    , model_frame = "compiled_mpt"
    , formula_frame = "compiled_latent_trait_formula"
    , lm_formula_frame = "compiled_lm_formula_OR_NULL"
    , standata = "list"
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

