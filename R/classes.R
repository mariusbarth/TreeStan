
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


#' Fitted TreeStan models
#'
#' S4 classes extending [rstan::stanfit-class] with the model specification,
#' input data, and parameter indices used by TreeStan's extraction methods.
#'
#' @slot parameter_index Integer indices of model parameters.
#' @slot model_frame Compiled MPT equations for `treestanfit`, or an input
#'   data frame for `eiv_regression`.
#' @slot formula_frame Compiled subject-level or trial-level MPT formulas.
#' @slot lm_formula_frame Compiled continuous-outcome formula, or `NULL`.
#' @slot standata List of data supplied to Stan.
#' @slot data Original data frame used to fit a `treestanfit` model.
#' @slot marginal_means Reference data frame for an `eiv_regression` model.
#' @seealso [fit_mpt()], [fit_eiv()]
#' @name treestanfit-class
#' @rdname treestanfit-class
#' @template api-status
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

#' @rdname treestanfit-class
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

