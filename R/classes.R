
setOldClass("compiled_mpt")
setOldClass("compiled_latent_trait_formula")
setOldClass("compiled_trial_formula")
setOldClass("compiled_lm_formula")

setClassUnion(
  "compiled_lm_formula_OR_NULL"
  , c("compiled_lm_formula", "NULL")
)

setClassUnion(
  "compiled_mpt_formula"
  , c("compiled_latent_trait_formula", "compiled_trial_formula")
)


#' @import methods
#' @importClassesFrom rstan stanfit

setClass(
  "treestanfit"
  , contains = "stanfit"
  , slots = c(
    parameter_index = "integer"
    , model_frame = "compiled_mpt"
    , formula_frame = "compiled_mpt_formula"
    , lm_formula_frame = "compiled_lm_formula_OR_NULL"
    , standata = "list"
    , data = "data.frame"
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

