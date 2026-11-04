
#' @keywords internal

savage_dickey <- function(x, prior_sd) {

  posterior_log_densities <- vapply(
    x
    , FUN = function(y) {
      logspline::dlogspline(
        q     = 0
        , fit = logspline::logspline(y)
        , log = TRUE
      )
    }
    , FUN.VALUE = numeric(1L)
  )

  prior_log_density <- stats::dnorm(
    x     = 0
    , sd  = prior_sd
    , log = TRUE
  )

  logBF <- prior_log_density - posterior_log_densities

  list(
    logBF   = logBF
    , BF_10 = exp(logBF)
    , BF_01 = exp(-logBF)
  )
}
