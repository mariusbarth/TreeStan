
#' @export

plot.eiv_regression <- function(
    x
    , xlim = NULL
    , ylim = NULL
    , ...
) {
  pars <- rstan::extract(x, pars = c("d_prime_vis", "d_prime_con", "d_prime_con_hat"))
  means <- lapply(pars, colMeans)
  quantiles <- lapply(pars, function(x) {
    apply(X = x, MARGIN = 2L, FUN = quantile, prob = c(.025, .975))
  })


  plot.new()
  plot.window(
    xlim   = if(length(xlim)) xlim else range(quantiles$d_prime_vis)
    , ylim = if(length(ylim)) ylim else range(quantiles$d_prime_con)
  )

  arrows(
    x0 = as.numeric(quantiles$d_prime_vis[1, ])
    , x1 = as.numeric(quantiles$d_prime_vis[2, ])
    , y0 = means$d_prime_con
    , col = "grey"
    , angle = 90
    , code = 3
    , length = .02
  )
  arrows(
    x0 = means$d_prime_vis
    , y0 = as.numeric(quantiles$d_prime_con[1L, ])
    , y1 = as.numeric(quantiles$d_prime_con[2L, ])
    , col = "grey"
    , angle = 90
    , code = 3
    , length = .02
  )
  lines(
    x = as.numeric(x@standata$new_x)
    , y = means$d_prime_con_hat
    , col = 1
  )
  lines(
    x = as.numeric(x@standata$new_x)
    , y = as.numeric(quantiles$d_prime_con_hat[1L, ])
    , lty = "dashed"
    , col = 1
  )
  lines(
    x = as.numeric(x@standata$new_x)
    , y = as.numeric(quantiles$d_prime_con_hat[2L, ])
    , lty = "dashed"
    , col = 1
  )


  points(x = means$d_prime_vis, y = means$d_prime_con, pch = 21, col = "black", bg = 1L, ...)
  axis(side = 1)
  axis(side = 2)
  title(
    xlab = "Visibility d'"
    , sub = paste0(c("gamma", "log-normal", "exponential", "inv_gamma")[x@standata$code], " link")
    , ylab = "Conditioning effect d'"
  )

}
