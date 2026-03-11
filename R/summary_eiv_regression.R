
#' @exportMethod summary

setMethod(
  "summary"
  , signature = c(object = "eiv_regression")
  , definition = function(object, pars = "d_prime_vis", ...) {

    # return
    list(
      visibility = callNextMethod(object, pars = c("mu_d_prime_vis", "sigma_d_prime_vis", "phi"))$summary
      , conditioning = callNextMethod(object, pars = c("lm_alpha", "lm_beta", "lm_sigma"))$summary
      , task = callNextMethod(object, pars = c("mu_d_prime_task", "sigma_d_prime_task"))$summary
      # , Individuals = callNextMethod(object, pars = c("d_prime_vis"))$summary
      # only for compatibility with print.stanfit(), will be removed
      , "summary" = callNextMethod(object, pars = pars)$summary
    )
  }
)
