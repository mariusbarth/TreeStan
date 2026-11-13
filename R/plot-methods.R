

#' @import graphics
#' @import grDevices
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

  rgb_now <- palette()[[1L]] |>
    col2rgb()
  bg <- rgb(
    rgb_now["red", 1L], rgb_now["green", 1L], rgb_now["blue", 1]
    , alpha = means * 255
    , maxColorValue = 255L
  )
  points(
    x = seq_len(N)
    , y = means
    , pch = 21, col = "black", bg = bg, ...
  )

  axis(side = 1, at = c(1, N))
  axis(side = 2)
  title(xlab = "subject", ylab = expression(italic(P)(paste(italic(d), "'")== 0)))
}


#' Plot Continuous-Outcome Relationships with MPT Parameters
#'
#' Plot the relationship between a latent MPT predictor and a continuous outcome
#' from a model fitted with [fit_mpt()]. Creates one base graphics plot per
#' selected MPT parameter, showing a posterior mean curve, uncertainty intervals,
#' and observation-level points.
#'
#' @param x A `treestanfit` object fitted with an `lm_formula`.
#' @param pars Character vector of free MPT parameter names to plot. Defaults to
#'   all free parameters. Unknown or constant parameters are ignored with a
#'   warning.
#' @param component Character. The model component to plot. Currently only
#'   `"lm"` is implemented and must be supplied explicitly; the default `"mpt"`
#'   raises an error.
#' @param type Character. `"conditional"` (the default) evaluates the fitted
#'   outcome model while holding other predictors at reference values.
#'   `"bivariate"` shows the unadjusted linear association between the selected
#'   latent predictor and the observed outcome. See Details.
#' @param at Named list of observed predictor values for conditional plots,
#'   with one value per predictor. Unspecified numeric predictors are held at
#'   their observed means. Terms involving unspecified factors are set to zero
#'   on the design-matrix scale. With an intercept and sum contrasts this is the
#'   grand-mean condition; with treatment contrasts it is the reference level.
#'   Supply factor levels explicitly to plot a particular condition.
#' @param theta_at Named list of process probabilities, between zero and one,
#'   for conditional plots, keyed by free MPT parameter name. Unspecified
#'   probabilities are held at their means within each posterior draw. When
#'   `predictor = "theta"`, the parameter being plotted must not be fixed here.
#' @param residuals Character. How points are constructed for conditional
#'   plots: `"partial"` (the default) adds observed-minus-fitted residuals to
#'   conditional predictions; `"predictive"` adds replicated-minus-fitted
#'   residuals; `"none"` shows conditional predictions without residuals.
#'   Does not change the curve. Ignored for bivariate plots.
#' @param conf.int Numeric scalar between zero and one. Probability covered by
#'   the equal-tailed posterior intervals for the curve and points. Defaults
#'   to `0.95`.
#' @param pt.col Color for point outlines and fills. May be a single color or
#'   a vector of colors for the observations.
#' @param xlim Numeric vector of length two giving the horizontal limits and
#'   the range over which the curve is evaluated. Defaults to `c(0, 1)` for
#'   `predictor = "theta"`, or the pooled 2.5th and 97.5th posterior percentiles
#'   of the selected latent predictor for `"delta"` and `"mu"`.
#' @param ylim Numeric vector of length two giving the vertical limits.
#'   Defaults to the range of the curve and point intervals.
#' @param xlab Horizontal axis label. Defaults to the MPT parameter name for
#'   `predictor = "theta"`, or to `delta(parameter)` or `mu(parameter)` otherwise.
#'   May be a vector with one label per selected parameter.
#' @param ylab Vertical axis label. Defaults to the outcome expression in
#'   `lm_formula`.
#' @param main Plot title. Defaults to the MPT parameter name. May be a vector
#'   with one title per selected parameter.
#' @param predictor Character. The latent predictor to vary on the horizontal
#'   axis: `"theta"` (the default) for process probabilities, `"delta"` for
#'   effective latent-normal deviations, or `"mu"` for latent normal locations
#'   before adding those deviations. See [fit_mpt()] for their definitions.
#' @param delta_at Named list of finite numeric latent-normal deviations for
#'   conditional plots, keyed by free MPT parameter name. Unspecified deviations
#'   are held at zero. When `predictor = "delta"`, the parameter being plotted
#'   must not be fixed here.
#' @param mu_at Named list of finite numeric latent normal locations for
#'   conditional plots, keyed by free MPT parameter name. Unspecified locations
#'   are held at their means within each posterior draw. When `predictor = "mu"`,
#'   the parameter being plotted must not be fixed here.
#' @param ... Further graphical arguments passed to [graphics::plot.window()],
#'   such as `xaxs`, `yaxs`, or `asp`.
#'
#' @returns `NULL`, invisibly. Plots are drawn on the current graphics device.
#'
#' @details
#' For trial-level models, fit with `save_trial_parameters = TRUE` to retain
#' the trial-specific posterior draws required by these plots.
#'
#' Conditional plots evaluate the fixed-effects part of the fitted outcome
#' model at the values specified by `at`, `theta_at`, `delta_at`, and `mu_at`.
#' Interactions in `lm_formula` are respected. The selected predictor varies
#' while all other latent predictors are held fixed, including other predictor
#' types for the same MPT parameter. For example, varying `delta(D)` does not
#' also change `theta(D)` or `mu(D)`. Centered `theta()` terms retain the
#' centering used by the fitted model, although the horizontal axis shows
#' uncentered probabilities. Default probability and location means give equal
#' weight to subjects in subject-level models and to MPT grouping units in
#' trial-level models.
#'
#' For each posterior draw, conditional points are evaluated at each
#' observation's latent predictor value. With `residuals = "partial"`, the
#' observed outcome minus its full fitted prediction is added to that
#' conditional prediction. With `"predictive"`, a posterior predictive
#' replicate minus the full fitted prediction is added instead. With `"none"`,
#' only the conditional prediction is shown. Full fitted predictions include
#' outcome random effects when present; the conditional curve excludes them.
#'
#' Bivariate plots fit a least-squares line to the observed outcome and the
#' latent predictor values separately within each posterior draw. Points show
#' observed outcomes against posterior mean latent predictor values. The curve
#' and its intervals summarize these draw-wise lines; they do not represent
#' the adjusted outcome-model coefficients or a separately fitted Bayesian
#' regression. The reference-value and residual arguments do not affect
#' bivariate plots.
#'
#' The solid curve and points show posterior means. Dashed curves and grey
#' horizontal bars show equal-tailed posterior intervals. Conditional plots
#' also show vertical intervals for the adjusted points. Curve intervals
#' describe uncertainty in the mean relationship, rather than prediction
#' intervals for new outcomes. Outcomes are shown on their original scale.
#' There is one point per subject for subject-level data and per trial for
#' trial-level data. When several parameters are selected, plots are drawn
#' sequentially; use [graphics::par()] to arrange multiple panels if desired.
#'
#' @seealso [fit_mpt()] for outcome-model formulas and latent predictor
#'   definitions, [coef.treestanfit()] for posterior draws, and
#'   [graphics::plot()] for the generic.
#'
#' @examples
#' \dontrun{
#' # Given a model fitted with
#' # lm_formula = y ~ condition * theta(D) + theta(d):
#' plot(fit, component = "lm", pars = "D")
#' plot(fit, component = "lm", pars = "D",
#'      at = list(condition = "control"), theta_at = list(d = 0.5),
#'      residuals = "none")
#' plot(fit, component = "lm", pars = "D", type = "bivariate")
#'
#' # Given a model fitted with lm_formula = y ~ mu(D) + delta(D):
#' plot(fit_probit, component = "lm", pars = "D", predictor = "delta")
#' plot(fit_probit, component = "lm", pars = "D", predictor = "mu",
#'      delta_at = list(D = 0), conf.int = 0.90)
#' }
#'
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
