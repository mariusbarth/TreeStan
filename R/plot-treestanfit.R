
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
    , ...
) {

  component <- match.arg(component)
  type <- match.arg(type)
  residuals <- match.arg(residuals)

  if(component == "mpt") {
    stop(
      "Plots of the MPT model component are not yet implemented."
      , call. = FALSE
    )
  }


  # Parameter indexing -------------------------------------------------------

  parameter_names <- x@model_frame$parameter_names
  free_names <- parameter_names[x@standata$is_constant == 0L]

  if(missing(pars)) pars <- free_names

  if(!is.character(pars) || anyNA(pars) || any(!nzchar(pars))) {
    stop("'pars' must contain MPT parameter names.", call. = FALSE)
  }

  unknown <- setdiff(pars, parameter_names)

  if(length(unknown)) {
    stop(
      "Unknown MPT parameters: "
      , paste(unknown, collapse = ", ")
      , call. = FALSE
    )
  }

  constants <- setdiff(pars, free_names)

  if(length(constants)) {
    warning(
      "Ignoring constant parameters: "
      , paste(constants, collapse = ", ")
      , call. = FALSE
    )
  }

  pars <- unique(pars[pars %in% free_names])

  if(!length(pars)) {
    stop("No free MPT parameters to plot.", call. = FALSE)
  }

  if(
    !is.null(ylim)
    && (
      !is.numeric(ylim) || length(ylim) != 2L
      || any(!is.finite(ylim)) || ylim[1L] >= ylim[2L]
    )
  ) {
    stop(
      "'ylim' must contain two increasing finite numbers."
      , call. = FALSE
    )
  }


  # Predictions --------------------------------------------------------------

  theta_range <- if(is.null(xlim)) c(0, 1) else xlim

  prediction_data <- lm_prediction_data(
    x
    , type = type
    , residuals = residuals
  )

  predictions <- setNames(
    lapply(pars, FUN = function(p) {
      lm_parameter_prediction(
        x
        , parameter = p
        , at = at
        , theta_at = theta_at
        , type = type
        , residuals = residuals
        , conf.int = conf.int
        , theta_range = theta_range
        , prediction_data = prediction_data
      )
    })
    , pars
  )

  label_at <- function(value, j, default) {
    if(is.null(value)) {
      default
    } else if(length(value) > 1L) {
      value[[j]]
    } else {
      value
    }
  }


  # Plot ---------------------------------------------------------------------

  for(j in seq_along(pars)) {

    p <- pars[[j]]
    prediction <- predictions[[j]]
    pts <- prediction$points
    line <- prediction$line

    ylim_p <- if(is.null(ylim)) {
      range(
        line$lower, line$upper
        , pts$y_lower, pts$y_upper
        , finite = TRUE
      )
    } else {
      ylim
    }

    graphics::plot.new()

    graphics::plot.window(
      xlim = theta_range
      , ylim = ylim_p
      , ...
    )


    # Observation-level uncertainty ------------------------------------------
    # Skip zero-width intervals to avoid warnings from arrows().

    idx <- which(pts$theta_upper > pts$theta_lower)

    if(length(idx)) {
      graphics::arrows(
        x0 = pts$theta_lower[idx]
        , x1 = pts$theta_upper[idx]
        , y0 = pts$y[idx]
        , length = .02
        , code = 3
        , angle = 90
        , col = "grey70"
      )
    }

    idx <- which(pts$y_upper > pts$y_lower)

    if(type == "conditional" && length(idx)) {
      graphics::arrows(
        x0 = pts$theta[idx]
        , y0 = pts$y_lower[idx]
        , y1 = pts$y_upper[idx]
        , length = .02
        , code = 3
        , angle = 90
        , col = "grey70"
      )
    }


    # Regression relationship and observations -------------------------------

    graphics::lines(line$theta, line$mean)
    graphics::lines(line$theta, line$lower, lty = "dashed")
    graphics::lines(line$theta, line$upper, lty = "dashed")

    graphics::points(
      pts$theta, pts$y
      , pch = 21
      , col = pt.col
      , bg = pt.col
    )


    # Axes and labels --------------------------------------------------------

    graphics::axis(side = 1)
    graphics::axis(side = 2)

    graphics::title(
      xlab = label_at(xlab, j, p)
      , ylab = if(is.null(ylab)) {
        paste(
          deparse(x@lm_formula_frame$formula[[2L]])
          , collapse = " "
        )
      } else {
        ylab
      }
      , main = label_at(main, j, p)
    )
  }

  invisible(predictions)
}
