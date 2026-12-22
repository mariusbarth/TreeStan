#' Plot an EIV regression fit
#'
#' Displays participant-level posterior means and marginal credible intervals
#' for visibility and conditioning, together with the posterior regression line
#' and its pointwise credible interval.
#'
#' @param x An `eiv_regression` fit.
#' @param y Missing; included for the `plot()` generic.
#' @param probs Two probabilities defining the credible intervals.
#' @param visibility Numeric visibility values for the regression line. If
#'   `NULL`, an evenly spaced grid covering the participant estimates is used.
#' @param length_out Number of points in the automatically generated grid.
#' @param xlim,ylim Plot limits. By default, all participant intervals and the
#'   regression line are included.
#' @param xlab,ylab Axis labels.
#' @param interval_col Color of participant and regression intervals.
#' @param col,bg,pch,cex Parameters for plotting points.
#' @param interval_lty Line type of the regression credible limits.
#' @param regression_lty Line type of the posterior mean regression line.
#' @param error_length Length of the error-bar caps; passed to [graphics::arrows()].
#' @param ... Further arguments passed to [graphics::plot.default()].
#'
#' @return Invisibly, a list containing the participant and regression data
#'   used for plotting.
#' @template api-status
#' @exportMethod plot
methods::setMethod(
  "plot"
  , signature = c(x = "eiv_regression", y = "missing")
  , definition = function(
      x
      , y
      , probs = c(.025, .975)
      , visibility = NULL
      , length_out = 200L
      , xlim = NULL
      , ylim = NULL
      , xlab = expression("Visibility"~italic(d)*minute)
      , ylab = expression("Conditioning"~italic(d)*minute)
      , col = "black"
      , bg = 1
      , pch = 21
      , cex = 1
      , interval_col = "grey"
      , interval_lty = "dashed"
      , regression_lty = "solid"
      , error_length = .02
      , ...
  ) {

    if(
      !is.numeric(probs)
      || length(probs) != 2L
      || anyNA(probs)
      || any(probs <= 0 | probs >= 1)
      || probs[1L] >= probs[2L]
    ) {
      stop(
        "'probs' must contain two increasing probabilities between 0 and 1."
        , call. = FALSE
      )
    }

    if(
      !is.numeric(length_out)
      || length(length_out) != 1L
      || is.na(length_out)
      || !is.finite(length_out)
      || length_out < 2
      || length_out != floor(length_out)
    ) {
      stop("'length_out' must be one integer of at least 2.", call. = FALSE)
    }

    interval_matrix <- function(value, n) {
      # quantile.rvar() summarizes each element over posterior draws.
      # rvar_quantile() instead summarizes array elements within each draw.
      out <- stats::quantile(value, probs = probs)

      if(identical(dim(out), c(n, 2L))) {
        out <- t(out)
      }

      if(!identical(dim(out), c(2L, n))) {
        out <- matrix(out, nrow = 2L, ncol = n)
      }

      out
    }

    individual <- eiv_individual_rvars(x)
    n_individual <- nrow(individual)

    visibility_mean <- mean(individual$visibility)
    conditioning_mean <- mean(individual$conditioning)

    visibility_interval <- interval_matrix(
      individual$visibility
      , n = n_individual
    )
    conditioning_interval <- interval_matrix(
      individual$conditioning
      , n = n_individual
    )

    if(is.null(visibility)) {
      visibility <- seq(
        0
        , max(visibility_interval[2L, ])
        , length.out = length_out
      )
    }

    regression <- eiv_regression_rvars(
      x
      , visibility = visibility
    )

    regression_mean <- mean(
      regression$conditioning_mean
    )
    regression_interval <- interval_matrix(
      regression$conditioning_mean
      , n = nrow(regression)
    )

    if(is.null(xlim)) {
      xlim <- range(
        visibility_interval
        , regression$visibility
        , finite = TRUE
      )
    }

    if(is.null(ylim)) {
      ylim <- range(
        conditioning_interval
        , regression_interval
        , finite = TRUE
      )
    }

    graphics::plot.default(
      x = visibility_mean
      , y = conditioning_mean
      , type = "n"
      , xlim = xlim
      , ylim = ylim
      , xlab = xlab
      , ylab = ylab
      , ...
    )

    graphics::arrows(
      x0 = visibility_mean
      , y0 = conditioning_interval[1L, ]
      , x1 = visibility_mean
      , y1 = conditioning_interval[2L, ]
      , code = 3
      , length = error_length
      , angle = 90
      , col = interval_col
    )

    graphics::arrows(
      x0 = visibility_interval[1L, ]
      , y0 = conditioning_mean
      , x1 = visibility_interval[2L, ]
      , y1 = conditioning_mean
      , code = 3
      , length = error_length
      , angle = 90
      , col = interval_col
    )

    graphics::matlines(
      x = regression$visibility
      , y = t(regression_interval)
      , lty = "dashed"
      , col = "black"
    )

    graphics::lines(
      x = regression$visibility
      , y = regression_mean
    )

    graphics::points(
      x = visibility_mean
      , y = conditioning_mean
      , pch = pch
      , col = col
      , bg = bg
      , cex = cex
    )

    invisible(list(
      individual = individual
      , regression = regression
    ))
  }
)

#' Plot individual posterior spike probabilities
#'
#' Display posterior means and equal-tailed intervals, ordered by decreasing
#' posterior mean spike probability.
#' @param x An `eiv_spike_probability` object returned by [p_spike()].
#' @param probs Two probabilities defining the posterior interval.
#' @param xlim,ylim Axis limits.
#' @param xlab,ylab Axis labels.
#' @param pch,col,bg Point symbol, outline color, and background color.
#' @param ... Reserved for additional graphical arguments. Currently unused.
#' @return `NULL`, invisibly, as returned by [graphics::points()].
#' @method plot eiv_spike_probability
#' @template api-status
#' @export

plot.eiv_spike_probability <- function(
    x
    , probs = c(0.025, .975)
    , xlim = NULL
    , ylim = c(0, 1)
    , xlab = "Subject"
    , ylab = "Posterior spike probability"
    , pch = 21L
    , col = "black"
    , bg = 1L
    , ...
) {
  means <- mean(x)
  quantiles <- stats::quantile(x, probs = probs)
  # return(quantiles)
  idx <- order(means, decreasing = TRUE)

  plot(
    x = seq_along(means)
    , y = means[idx]
    , type = "n"
    , xlim = xlim
    , ylim = ylim
    , xlab = xlab
    , ylab = ylab
  )

  gt0 <- (quantiles[2L, idx] - quantiles[1L, idx]) > sqrt(.Machine$double.eps)

  if(any(gt0)) {
    arrows(
      x0 = seq_along(means)[gt0]
      , y0 = quantiles[1L, idx][gt0]
      , y1 = quantiles[2L, idx][gt0]
      , code = 3L
      , angle = 90
      , length = .02
      , col = "grey"
    )
  }

  points(
    x = seq_along(means)
    , y = means[idx]
    , pch = pch
    , col = col
    , bg = bg
  )
}
