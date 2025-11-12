
#' @exportMethod summary

setMethod(
  "summary"
  , signature = c(object = "eiv_regression")
  , definition = function(object, pars...) {

    # return
    list(
      Population = callNextMethod(object, pars = c("mu_d_prime_vis", "sigma_d_prime_vis", "mu_crit", "sigma_crit"))$summary
      # , Individuals = callNextMethod(object, pars = c("d_prime_vis"))$summary
      # only for compatibility with print.stanfit(), will be removed
      , "summary" = callNextMethod(object, pars = c("d_prime_vis"))$summary
    )
  }
)
