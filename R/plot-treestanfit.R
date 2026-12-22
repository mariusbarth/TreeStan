#' Plot Continuous-Outcome Relationships with MPT Parameters
#'
#' Plot the relationship between a latent MPT predictor and a continuous outcome
#' from a model fitted with [fit_mpt()]. Creates one base graphics plot per
#' selected MPT parameter, showing a posterior mean curve, uncertainty intervals,
#' and observation-level points.
#'
#' @param x A `treestanfit` object fitted with an `lm_formula`.
#' @param pars Character vector of free MPT parameter names to plot. Defaults to
#'   all free parameters. Unknown parameters raise an error; constant parameters are ignored with a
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
#' @returns Invisibly, a named list of the predictions used for each parameter.
#'   Plots are drawn on the current graphics device.
#'
#' @details
#' For trial-level models, fit with `save_trial_parameters = TRUE` to retain
#' trial-specific `delta` and `mu` draws. Process probabilities can also be
#' reconstructed from the saved model coefficients and random effects.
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
#' regression. Reference-value arguments apply only to conditional plots;
#' supplying them for bivariate plots raises an error. Residual arguments do
#' not affect bivariate plots.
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
#' @template api-status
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

  component <- match.arg(component)
  type <- match.arg(type)
  residuals <- match.arg(residuals)
  predictor <- match.arg(predictor)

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

  theta_range <- xlim

  prediction_data <- lm_prediction_data(
    x
    , type = type
    , residuals = residuals
    , predictor = predictor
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
        , predictor = predictor
        , delta_at = delta_at
        , mu_at = mu_at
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
      xlim = range(line$theta)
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
      xlab = label_at(xlab, j, if(predictor == "theta") p else paste0(predictor, "(", p, ")"))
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


#' @rdname plot.treestanfit
#' @param y Missing; included for the S4 `plot()` generic.
#' @exportMethod plot

methods::setMethod(
  "plot"
  , signature = c(x = "treestanfit", y = "missing")
  , definition = function(x, y, ...) plot.treestanfit(x, ...)
)
