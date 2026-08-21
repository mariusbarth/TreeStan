
#' @export

plot.eiv_regression <- function(
    x
    , xlim = NULL
    , ylim = NULL
    , tolerance = 1e-2
    , ...
) {

  if(length(tolerance) != 1L || is.na(tolerance) || !is.numeric(tolerance)) stop("Argument 'tolerance' must be a scalar numeric.")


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

  ql <- as.numeric(quantiles$d_prime_vis[1, ])
  qu <- as.numeric(quantiles$d_prime_vis[2, ])

  idx_nonzero_length <- (qu - ql) > tolerance

  arrows(
    x0 = ql[idx_nonzero_length]
    , x1 = qu[idx_nonzero_length]
    , y0 = means$d_prime_con[idx_nonzero_length]
    , col = "grey"
    , angle = 90
    , code = 3
    , length = .02
  )

  ql <- as.numeric(quantiles$d_prime_con[1L, ])
  qu <- as.numeric(quantiles$d_prime_con[2L, ])

  idx_nonzero_length <- (qu - ql) > tolerance

  arrows(
    x0 = means$d_prime_vis[idx_nonzero_length]
    , y0 = ql[idx_nonzero_length]
    , y1 = qu[idx_nonzero_length]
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



  # , "gamma_zi" = 5L
  # , "positive_normal_zi" = 6L
  extracted <- rstan::extract(x, pars = c("p_spike_subject"))[[1L]] |>
    colMeans()
  #   lapply(mean)
  # m <- extracted$mu
  # s <- extracted$sigma
  #
  # if(x@standata$code == 5L) {
  #   d <- dgamma(x, shape, rate)
  # } else if (x@standata$code == 6L) {
  #   d <- dnorm(x, mean = m, sd = s)
  # }

  rgb_now <- palette()[[1L]] |> col2rgb()
  bg <- rgb(rgb_now["red", 1L], rgb_now["green", 1L], rgb_now["blue", 1], alpha = extracted * 255, maxColorValue = 255L)

  points(x = means$d_prime_vis, y = means$d_prime_con, pch = 21, col = "black", bg = bg, ...)
  axis(side = 1)
  axis(side = 2)
  title(
    xlab = "Visibility d'"
    , sub = paste0(c("gamma", "log-normal", "exponential", "inv_gamma", "gamma_zi", "positive_normal_zi")[x@standata$code], " link")
    , ylab = "Conditioning effect d'"
  )
}

#' @method plot p_spike
#' @export

plot.p_spike <- function(x, ylim = c(0, 1), tolerance = 1e-2, ...) {

  means <- colMeans(x)
  limits <- coda::HPDinterval(coda::as.mcmc(x), prob = .95)

  # reorder
  idx <- order(means, decreasing = TRUE)
  means <- means[idx]
  limits <- limits[idx, ]

  N <- length(means)

  interval_width <- limits[, 2L] - limits[, 1L]
  idx_nonzero_length <- interval_width > tolerance

  plot.new()
  plot.window(xlim = c(.5, N + .5), ylim = ylim)

  arrows(
    x0 = seq_len(N)[idx_nonzero_length]
    , y0 = limits[, 1L][idx_nonzero_length]
    , y1 = limits[, 2L][idx_nonzero_length]
    , col = "grey"
    , angle = 90
    , code = 3
    , length = .02
  )

  rgb_now <- palette()[[1L]] |> col2rgb()
  bg <- rgb(rgb_now["red", 1L], rgb_now["green", 1L], rgb_now["blue", 1], alpha = means * 255, maxColorValue = 255L)
  points(
    x = seq_len(N)
    , y = means
    , pch = 21, col = "black", bg = bg, ...
  )

  axis(side = 1, at = c(1, N))
  axis(side = 2)
  title(xlab = "subject", ylab = expression(italic(P)(paste(italic(d), "'")== 0)))
}


#' @method plot treestanfit
#' @export

plot.treestanfit <- function(
  x
  , pars
  , component = c("mpt", "lm")
  , conf.int = .95
  , pt.col = "black"
  , xlim = NULL
  , ylim = NULL
  , xlab = NULL
  , ylab = NULL
  , main = NULL
  , ...
) {

  # Input validation ----
  if (length(conf.int) != 1L || anyNA(conf.int) || !inherits(conf.int, "numeric")) stop("Argument 'conf.int' must be a length-one numeric.")

  component <- match.arg(component, several.ok = FALSE)
  if(component == "mpt") stop("Plots of the MPT model component are not yet implemented.")


  # Parameter indexing -------------------------------------------------------
  parameter_names <- names(x@parameter_index)

  free_parameter_names <- parameter_names[
    x@standata$is_constant == 0L
  ]

  if (missing(pars)) {
    pars <- free_parameter_names
  }

  constant_pars <- setdiff(
    pars
    , free_parameter_names
  )

  if (length(constant_pars)) {
    warning(
      "Ignoring constant parameters: "
      , paste(constant_pars, collapse = ", ")
      , call. = FALSE
    )

    pars <- intersect(
      pars
      , free_parameter_names
    )
  }


    # Posterior summaries ------------------------------------------------------
    three_stats <- function(z) {
      qs <- stats::quantile(z, probs = c(1 - conf.int, 1 + conf.int) / 2, names = FALSE)

      c(
        lower = qs[[1L]]
        , mean = mean(z)
        , upper = qs[[2L]]
      )
    }


  theta_draws <- rstan::extract(x, pars = "theta")[[1L]]
  marginal_draws <- rstan::extract(x, pars = "lm_y_marginal_theta")[[1L]]
  lm_y_predicted_draws <- rstan::extract(x, pars = "lm_y_predicted")[[1L]]
  lm_beta_draws <- rstan::extract(x, pars = "lm_beta")[[1L]]


  # Full-model residual for each participant and posterior draw
  residual_draws <- sweep(
    lm_y_predicted_draws
    , MARGIN = 2L
    , STATS = x@standata$lm_y
    , FUN = function(predicted, observed) observed - predicted
  )


  # Add the full-model residual back to each focal marginal prediction.
  #
  # Dimensions:
  #   marginal_draws : draws x subjects x free parameters
  #   residual_draws : draws x subjects
  adjusted_draws <- sweep(
    marginal_draws
    , MARGIN = c(1L, 2L)
    , STATS = residual_draws
    , FUN = "+"
  )


  theta <- apply(
    theta_draws
    , MARGIN = 2:3
    , FUN = three_stats
  )

  marginal <- apply(
    marginal_draws
    , MARGIN = 2:3
    , FUN = three_stats
  )

  adjusted <- apply(
    adjusted_draws
    , MARGIN = 2:3
    , FUN = three_stats
  )


    # Plot ---------------------------------------------------------------------
    theta_new <- seq(
      0
      , 1
      , length.out = 100L
    )

    for (p in pars) {

      # p: index in full theta
      # q: corresponding index among freely estimated parameters
      i <- x@parameter_index[[p]]
      q <- match(
        p
        , free_parameter_names
      )


      # Marginal regression curve ---------------------------------------------
      #
      # In Stan:
      #
      # y_marginal =
      #   marginal_baseline
      #   + (theta - mean(theta)) * lm_beta * lm_y_sd
      #
      # Since theta is centered, the mean over participants of
      # lm_y_marginal_theta is exactly marginal_baseline for each draw.

      marginal_baseline <- rowMeans(
        marginal_draws[, , q, drop = FALSE]
        , dims = 1L
      )

      theta_mean <- rowMeans(
        theta_draws[, , i, drop = FALSE]
        , dims = 1L
      )

      slope <- lm_beta_draws[, q] *
        x@standata$lm_y_sd


      newdata_predicted <- vapply(
        theta_new
        , FUN = function(theta_value) {

          y <- marginal_baseline +
            (theta_value - theta_mean) * slope

          three_stats(y)
        }
        , FUN.VALUE = c(
          lower = 0
          , mean = 0
          , upper = 0
        )
      )


      # Plot limits ------------------------------------------------------------
      if(is.null(ylim)) {
        ylim <- range(
          marginal[c(1L, 3L), , q]
          , newdata_predicted[c(1L, 3L), ]
          , finite = TRUE
        )
      }

      plot.new()

      plot.window(
        xlim = if(is.null(xlim)) c(0, 1) else xlim
        , ylim = ylim
        , ...
      )


      # Participant-level posterior uncertainty -------------------------------
      arrows(
        x0 = theta[2L, , i]
        , y0 = adjusted[1L, , q]
        , y1 = adjusted[3L, , q]
        , length = .02
        , code = 3
        , angle = 90
        , col = "grey70"
      )

      arrows(
        x0 = theta[1L, , i]
        , x1 = theta[3L, , i]
        , y0 = adjusted[2L, , q]
        , length = .02
        , code = 3
        , angle = 90
        , col = "grey70"
      )


      # Marginal regression ----------------------------------------------------
      lines(
        x = theta_new
        , y = newdata_predicted[2L, ]
      )

      lines(
        x = theta_new
        , y = newdata_predicted[1L, ]
        , lty = "dashed"
      )

      lines(
        x = theta_new
        , y = newdata_predicted[3L, ]
        , lty = "dashed"
      )


      # Participant points -----------------------------------------------------
      mf <- x@model_frame

      if (ncol(mf) > 0L) {
        bg <- mf[[1L]]
      } else {
        bg <- 1
      }

      points(
        x = theta[2L, , i]
        , y = adjusted[2L, , q]
        , pch = 21
        , col = pt.col
        , bg = bg
      )


      # Axes and labels --------------------------------------------------------
      axis(side = 1)
      axis(side = 2)

      if (is.null(main)) main <- names(x@parameter_index)[p]

      title(
        xlab = if(length(xlab) > 1L) xlab[[p]] else xlab
        , ylab = ylab
      )

      title(
        main = if(length(main) > 1L) main[[p]] else main
        , line = 0
      )
    }

    invisible(NULL)
  }
