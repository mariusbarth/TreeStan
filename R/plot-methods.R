
#' @export

plot.eiv_regression <- function(x, ...) {
  pars <- rstan::extract(x, pars = c("d_prime_vis", "crit"))
  means <- lapply(pars, colMeans)
  quantiles <- lapply(pars, function(x) {
    apply(X = x, MARGIN = 2L, FUN = quantile, prob = c(.025, .975))
  })
  idx <- order(means$d_prime_vis)

  plot.new()
  plot.window(xlim = range(quantiles$d_prime_vis), ylim = range(quantiles$crit))

  arrows(
    x0 = as.numeric(quantiles$d_prime_vis[1, idx])
    , x1 = as.numeric(quantiles$d_prime_vis[2, idx])
    , y0 = means$crit
    , col = "grey"
    , angle = 90
    , code = 3
    , length = .02
  )
  arrows(
    x0 = means$d_prime_vis
    , y0 = as.numeric(quantiles$crit[1, idx])
    , y1 = as.numeric(quantiles$crit[2, idx])
    , col = "grey"
    , angle = 90
    , code = 3
    , length = .02
  )


  points(x = means$d_prime_vis[idx], y = means$crit, pch = 16, ...)
  axis(side = 1)
  axis(side = 2)
  title(xlab = "d'", ylab = "criterion c", main = "CS discrimination")

}
