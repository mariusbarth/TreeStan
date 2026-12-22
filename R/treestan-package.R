#' TreeStan: Hierarchical Multinomial Processing Tree Models Using Stan
#'
#' @description
#' Estimate hierarchical multinomial processing tree (MPT) models using
#' Hamiltonian Monte Carlo through [rstan][rstan::rstan-package]. TreeStan
#' combines MPT model equations with regression formulas to describe variation
#' in process probabilities across experimental conditions and individuals.
#' The original latent-trait MPT model is described by Klauer (2010).
#'
#' @section Fitting models:
#' [fit_mpt()] is the main entry point. Supply an equation file defining the
#' MPT branches and a data frame containing either subject-level category
#' counts or one response per trial. Setting `response` to the name of the
#' response column selects the trial-level model.
#'
#' Use `restrictions` to equate parameters or fix them to constants, and
#' `formula` to specify predictors for the MPT parameters. A single one-sided
#' formula applies to all free parameters. A formula list can combine a
#' one-sided default with parameter-specific formulas, such as
#' `list(~ 1, D ~ condition)`. Trial-level models also support random
#' intercepts and slopes specified with grouping terms such as `(1 | subject)`.
#'
#' An optional `lm_formula` jointly models a continuous outcome. Terms such as
#' `theta(D)` include an MPT process probability as a predictor while accounting
#' for uncertainty in that probability. Use `delta(D)` instead to predict the
#' outcome from the correlated latent-normal deviation of that MPT parameter.
#' The `mu(D)` term uses its latent normal location, including the variance
#' adjustment under the marginal-mean parameterization. The uncentered process
#' probability is approximately `pnorm(mu(D) + delta(D))`.
#'
#' @section Parameterization and interpretation:
#' By default, `parameterization = "marginal_mean"` defines the regression on
#' the probit scale of population mean process probabilities, integrating over
#' random effects. The alternative `"latent_location"` defines the regression
#' on the location of the latent normal distribution; population mean
#' probabilities then also depend on random-effect variance.
#'
#' The optional `joint_prior` attenuates latent heterogeneity near probability
#' boundaries when using the marginal-mean parameterization. It is disabled
#' by default. See [fit_mpt()] for the available arguments and defaults.
#'
#' @section Summaries and posterior draws:
#' Fitted models have class `treestanfit`, extending [rstan::stanfit-class].
#' The [summary method][summary,treestanfit-method] reports population mean
#' probabilities on a reference grid, latent predictors, random-effect
#' summaries, regression effects with Bayes factors, and posterior predictive
#' checks. Regression coefficients describe effects on the probit predictor
#' scale.
#'
#' The [coef method][coef.treestanfit] (also available through
#' [stats::coefficients()]) extracts posterior draws as [posterior::rvar()]
#' objects. These random vectors and arrays support subsetting and draw-wise
#' arithmetic. Use [posterior::E()] for posterior means and
#' [posterior::draws_of()] to access the underlying arrays of draws.
#'
#' @section Vignettes:
#' * `vignette("estimating-latent-trait", package = "TreeStan")` introduces
#'   model fitting, experimental conditions, and continuous outcomes.
#' * `vignette("trial-level-model", package = "TreeStan")` describes the
#'   trial-level model, random effects, priors, and model checks.
#' * `vignette("marginal-means-and-effect-scales", package = "TreeStan")`
#'   explains the parameterizations and contrasts on probability, log-probability,
#'   logit, and probit scales.
#'
#' @seealso [fit_mpt()], [summary()][summary,treestanfit-method],
#'   [coef()][coef.treestanfit], [posterior::rvar()].
#'
#'   Source code: <https://github.com/mariusbarth/TreeStan>.
#'   Report bugs: <https://github.com/mariusbarth/TreeStan/issues>.
#'
#' @references
#' Klauer, K. C. (2010). Hierarchical multinomial processing tree models:
#' A latent-trait approach. *Psychometrika, 75*, 70--98.
#' \doi{10.1007/s11336-009-9141-0}.
#'
#' Stan Development Team. RStan: the R interface to Stan.
#' <https://mc-stan.org/rstan/>.
#'
#' @name TreeStan-package
#' @aliases TreeStan
#' @useDynLib TreeStan, .registration = TRUE
#' @importFrom methods setClass setClassUnion setGeneric setMethod setOldClass
#' @importFrom Rcpp loadModule
#' @importFrom RcppParallel RcppParallelLibs
#' @importFrom graphics arrows points
#' @importFrom stats delete.response formula runif setNames terms
#' @importFrom utils head read.table tail
#' @importFrom rstan sampling
#' @importFrom rstantools rstan_config
#' @keywords package models
"_PACKAGE"
