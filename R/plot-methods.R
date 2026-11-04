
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
    , type = c("conditional", "bivariate")
    , at = NULL
    , theta_at = NULL
    , residuals = c("partial", "predictive", "none")
    , conf.int = .95
    , pt.col = "black"
    , xlim = NULL
    , ylim = NULL
    , xlab = NULL
    , ylab = NULL
    , main = NULL
    , predictor = c("theta", "delta", "mu")
    , delta_at = NULL
    , mu_at = NULL
    , ...
) {

  predictor <- match.arg(predictor)
  if(
    length(conf.int) != 1L
    || anyNA(conf.int)
    || !inherits(conf.int, "numeric")
  ) {
    stop(
      "Argument 'conf.int' must be a length-one numeric."
    )
  }

  component <- match.arg(
    component
    , several.ok = FALSE
  )

  type <- match.arg(
    type
    , several.ok = FALSE
  )

  residuals <- match.arg(
    residuals
    , several.ok = FALSE
  )

  if(component == "mpt") {
    stop(
      "Plots of the MPT model component are not yet implemented."
    )
  }


  # Parameter indexing -------------------------------------------------------

  free_parameter_names <- x@model_frame$parameter_names[
    x@model_frame$free_param_idx
  ]

  if(missing(pars)) {
    pars <- free_parameter_names
  }

  constant_pars <- setdiff(
    pars
    , free_parameter_names
  )

  if(length(constant_pars)) {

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


  # Plot ---------------------------------------------------------------------

  for(j in seq_along(pars)) {

    p <- pars[[j]]

    prediction <- lm_parameter_prediction(
      x
      , parameter = p
      , at = at
      , theta_at = theta_at
      , predictor = predictor
      , delta_at = delta_at
      , mu_at = mu_at
      , type = type
      , residuals = residuals
      , conf.int = conf.int
      , theta_range = if(is.null(xlim)) {
        if(predictor == "theta") c(0, 1) else NULL
      } else {
        xlim
      }
    )

    ylim_p <- if(is.null(ylim)) {

      range(
        prediction$line$lower
        , prediction$line$upper
        , prediction$points$y_lower
        , prediction$points$y_upper
        , finite = TRUE
      )

    } else {

      ylim
    }

    plot.new()

    plot.window(
      xlim = if(is.null(xlim)) {
        range(prediction$line$theta)
      } else {
        xlim
      }
      , ylim = ylim_p
      , ...
    )


    # Participant-level uncertainty -----------------------------------------

    arrows(
      x0 = prediction$points$theta_lower
      , x1 = prediction$points$theta_upper
      , y0 = prediction$points$y
      , length = .02
      , code = 3
      , angle = 90
      , col = "grey70"
    )

    if(type == "conditional") {

      arrows(
        x0 = prediction$points$theta
        , y0 = prediction$points$y_lower
        , y1 = prediction$points$y_upper
        , length = .02
        , code = 3
        , angle = 90
        , col = "grey70"
      )
    }


    # Regression relationship ------------------------------------------------

    lines(
      x = prediction$line$theta
      , y = prediction$line$mean
    )

    lines(
      x = prediction$line$theta
      , y = prediction$line$lower
      , lty = "dashed"
    )

    lines(
      x = prediction$line$theta
      , y = prediction$line$upper
      , lty = "dashed"
    )


    # Participant points -----------------------------------------------------

    points(
      x = prediction$points$theta
      , y = prediction$points$y
      , pch = 21
      , col = pt.col
      , bg = pt.col
    )


    # Axes and labels --------------------------------------------------------

    axis(side = 1)
    axis(side = 2)

    xlab_p <- if(is.null(xlab)) {
      if(predictor == "theta") p else paste0(predictor, "(", p, ")")
    } else if(length(xlab) > 1L) {
      xlab[[j]]
    } else {
      xlab
    }

    ylab_p <- if(is.null(ylab)) {
      deparse(x@lm_formula_frame$formula[[2L]])
    } else {
      ylab
    }

    main_p <- if(is.null(main)) {
      p
    } else if(length(main) > 1L) {
      main[[j]]
    } else {
      main
    }

    title(
      xlab = xlab_p
      , ylab = ylab_p
      , main = main_p
    )
  }

  invisible(NULL)
}
