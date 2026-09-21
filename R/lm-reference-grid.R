
#' @keywords internal

make_lm_reference_design <- function(
    formula_frame
    , at = NULL
) {

  if(!inherits(formula_frame, "compiled_lm_formula")) {
    stop(
      "'formula_frame' must inherit from class 'compiled_lm_formula'."
      , call. = FALSE
    )
  }

  if(is.null(at)) at <- list()

  if(!is.list(at) || (length(at) && (
    is.null(names(at)) || anyNA(names(at))
    || any(!nzchar(names(at))) || anyDuplicated(names(at))
  ))) {
    stop(
      "'at' must be a named list."
      , call. = FALSE
    )
  }


  # Reference values ---------------------------------------------------------

  reference_grid <- formula_frame$reference_grid

  unknown <- setdiff(
    names(at)
    , formula_frame$predictor_names
  )

  if(length(unknown)) {
    stop(
      "Unknown predictor"
      , if(length(unknown) > 1L) "s: " else ": "
      , paste(
        encodeString(unknown, quote = "'")
        , collapse = ", "
      )
      , call. = FALSE
    )
  }


  # Explicit predictor values ------------------------------------------------

  for(name in names(at)) {

    value <- at[[name]]

    if(length(value) != 1L || anyNA(value)) {
      stop(
        "Values supplied through 'at' must have length one and be nonmissing."
        , call. = FALSE
      )
    }

    if(is.factor(reference_grid[[name]])) {

      reference_grid[[name]] <- factor(
        value
        , levels = levels(reference_grid[[name]])
        , ordered = is.ordered(reference_grid[[name]])
      )

      if(anyNA(reference_grid[[name]])) {
        stop(
          "Invalid factor level for predictor '"
          , name
          , "'."
          , call. = FALSE
        )
      }

    } else {

      reference_grid[[name]] <- value
    }
  }


  # Add theta() placeholders -------------------------------------------------
  #
  # The placeholders are set to one because their actual values are inserted
  # later using theta_centered_lm and theta_raw_lm. Thus, model.matrix()
  # constructs only the observed-variable part of each latent term.

  model_data <- reference_grid

  theta_placeholders <- names(
    formula_frame$theta_spec
  )

  if(length(theta_placeholders)) {

    model_data[theta_placeholders] <- rep(
      list(1)
      , length(theta_placeholders)
    )
  }


  # Reconstruct model matrix -------------------------------------------------

  trms <- stats::delete.response(
    formula_frame$terms
  )

  mf <- stats::model.frame(
    trms
    , data = model_data
    , xlev = formula_frame$xlevels
    , na.action = stats::na.fail
  )

  X <- stats::model.matrix(
    trms
    , data = mf
    , contrasts.arg = formula_frame$contrasts
  )


  # Unspecified factors at design-matrix origin ------------------------------
  #
  # Numeric predictors retain the values in reference_grid (their observed
  # means by default). For factors not supplied through 'at', all terms
  # involving that factor are set to zero on the design-matrix scale.
  #
  # Thus, with sum contrasts this corresponds to the grand-mean condition;
  # with treatment contrasts it corresponds to the reference condition.

  factor_names <- intersect(
    formula_frame$predictor_names
    , names(Filter(is.factor, formula_frame$reference_grid))
  )

  factor_names <- setdiff(
    factor_names
    , names(at)
  )

  if(length(factor_names)) {

    term_variables <- lapply(
      formula_frame$term_labels
      , FUN = function(term) {

        setdiff(
          all.vars(
            stats::as.formula(
              paste("~", term)
            )
          )
          , theta_placeholders
        )
      }
    )

    zero_terms <- which(
      vapply(
        term_variables
        , FUN = function(x) {
          any(x %in% factor_names)
        }
        , FUN.VALUE = logical(1L)
      )
    )

    if(length(zero_terms)) {

      assign <- attr(
        X
        , "assign"
      )

      X[
        , assign %in% zero_terms
      ] <- 0
    }
  }


  # Split ordinary and theta-containing terms --------------------------------

  X_lm_alpha <- X[
    , formula_frame$lm_alpha_idx
    , drop = FALSE
  ]

  X_lm_beta <- X[
    , formula_frame$lm_beta_idx
    , drop = FALSE
  ]

  colnames(X_lm_alpha) <-
    formula_frame$lm_alpha_names

  colnames(X_lm_beta) <-
    formula_frame$lm_beta_names


  # Return -------------------------------------------------------------------

  list(
    X_lm_alpha = X_lm_alpha
    , X_lm_beta = X_lm_beta
    , reference_grid = reference_grid
  )
}


#' @keywords internal

lm_extract_draws <- function(x, pars) {

  missing_pars <- setdiff(pars, x@sim$pars_oi)
  if(length(missing_pars)) {
    stop(
      "Required posterior draws were not saved: "
      , paste(missing_pars, collapse = ", ")
      , ". Refit while retaining these quantities."
      , call. = FALSE
    )
  }

  rstan::extract(x, pars = pars)
}


#' @keywords internal

lm_theta_draws <- function(x) {

  standata <- x@standata
  free_idx <- which(standata$is_constant == 0L)
  trial_level <- !is.null(standata$n_trials)
  n_obs <- if(trial_level) standata$n_trials else standata$n_subjs
  n_free <- length(free_idx)

  if("theta" %in% x@sim$pars_oi) {
    theta <- lm_extract_draws(x, "theta")$theta
    if(length(dim(theta)) != 3L || dim(theta)[2L] != n_obs
       || dim(theta)[3L] != length(standata$is_constant)) {
      stop("Unexpected dimensions of saved 'theta' draws.", call. = FALSE)
    }
    return(theta[, , free_idx, drop = FALSE])
  }


  # Reconstruct exactly the free probabilities used by the supplied backends.
  # lp__ supplies the draw count, including for models without MPT coefficients.

  pars <- c(
    "lp__"
    , if(standata$n_beta > 0L) "beta"
    , if(trial_level && standata$n_re > 0L) {
      c("re_sigma", "L_re", "re_raw")
    }
    , if(!trial_level) c("sigma", "L_Omega", "delta_raw")
  )
  draws <- lm_extract_draws(x, pars)
  n_draws <- length(draws$lp__)
  theta <- array(0, dim = c(n_draws, n_obs, n_free))
  beta <- matrix(
    if(standata$n_beta > 0L) draws$beta else numeric()
    , nrow = n_draws, ncol = standata$n_beta
  )

  for(s in seq_len(n_draws)) {

    predictor <- matrix(0, nrow = n_obs, ncol = n_free)
    for(k in seq_len(standata$n_beta)) {
      q <- standata$beta_param[[k]]
      predictor[, q] <- predictor[, q] + standata$X_beta[, k] * beta[s, k]
    }

    if(trial_level) {

      random_effect <- random_variance <- matrix(0, n_obs, n_free)
      n_re <- standata$n_re

      if(n_re > 0L) {
        L <- sweep(
          matrix(draws$L_re[s, , ], nrow = n_re, ncol = n_re)
          , MARGIN = 1L, STATS = draws$re_sigma[s, ], FUN = "*"
        )
        effect <- t(L %*% matrix(
          draws$re_raw[s, , ], nrow = n_re, ncol = standata$n_groups
        ))
        Sigma <- tcrossprod(L)

        for(q in seq_len(n_free)) {
          idx <- which(standata$re_param == q)
          if(!length(idx)) next
          Z <- standata$Z_re[, idx, drop = FALSE]
          random_effect[, q] <- rowSums(
            Z * effect[standata$group, idx, drop = FALSE]
          )
          random_variance[, q] <- rowSums(
            (Z %*% Sigma[idx, idx, drop = FALSE]) * Z
          )
        }
      }

      if(standata$mean_probability_parameterization) {
        attenuation <- if(standata$joint_prior) {
          probability <- stats::pnorm(predictor)
          sqrt(4 * probability * (1 - probability))
        } else {
          matrix(1, n_obs, n_free)
        }
        predictor <- predictor * sqrt(1 + attenuation^2 * random_variance)
        random_effect <- attenuation * random_effect
      }

    } else {

      effective_sigma <- matrix(
        draws$sigma[s, ], nrow = n_obs, ncol = n_free, byrow = TRUE
      )
      if(standata$mean_probability_parameterization) {
        if(standata$joint_prior) {
          probability <- stats::pnorm(predictor)
          effective_sigma <- effective_sigma * sqrt(4 * probability * (1 - probability))
        }
        predictor <- predictor * sqrt(1 + effective_sigma^2)
      }
      random_effect <- t(
        matrix(draws$L_Omega[s, , ], n_free, n_free) %*%
          matrix(draws$delta_raw[s, , ], n_free, n_obs)
      ) * effective_sigma
    }

    theta[s, , ] <- stats::pnorm(predictor + random_effect) *
      (1 - 2 * standata$theta_clamp) + standata$theta_clamp
  }

  theta
}


#' @keywords internal

lm_prediction_data <- function(x, type, residuals) {

  standata <- x@standata
  if(!isTRUE(standata$do_lm == 1L)) {
    stop("This fit has no LM component.", call. = FALSE)
  }
  if(type == "conditional" && residuals == "predictive"
     && !isTRUE(standata$make_predictions == 1L)) {
    stop("Predictive residuals require a fit with 'make_predictions = TRUE'.", call. = FALSE)
  }

  theta <- lm_theta_draws(x)
  n_draws <- dim(theta)[1L]
  n_obs <- dim(theta)[2L]
  n_free <- dim(theta)[3L]

  if(length(standata$lm_y) != n_obs) {
    stop("LM outcomes and theta draws have different observation counts.", call. = FALSE)
  }


  # The trial backend centers at the unweighted mean of group-specific means.
  # Subject-level data give each observation equal weight.

  weights <- rep(1 / n_obs, n_obs)
  if(!is.null(standata$n_trials)) {
    group <- standata$group
    if(length(group) != n_obs || anyNA(group)
       || any(group < 1L | group > standata$n_groups | group != trunc(group))) {
      stop("Invalid MPT grouping indices.", call. = FALSE)
    }
    group_n <- tabulate(group, nbins = standata$n_groups)
    if(any(group_n == 0L)) {
      stop("Every MPT group must have observations for theta centering.", call. = FALSE)
    }
    weights <- 1 / (standata$n_groups * group_n[group])
  }

  theta_mean <- vapply(
    seq_len(n_free)
    , FUN = function(q) {
      drop(matrix(theta[, , q], n_draws, n_obs) %*% weights)
    }
    , FUN.VALUE = numeric(n_draws)
  )
  theta_mean <- matrix(theta_mean, n_draws, n_free)

  pars <- if(type == "conditional") {
    c(
      if(standata$n_lm_alpha > 0L) "lm_alpha"
      , if(standata$n_lm_beta > 0L) "lm_beta"
      , if(residuals != "none") "lm_y_predicted"
      , if(residuals == "predictive") "lm_y_rep"
    )
  } else {
    character()
  }
  draws <- if(length(pars)) lm_extract_draws(x, pars) else list()

  list(
    theta = theta, theta_mean = theta_mean, draws = draws
    , n_draws = n_draws, n_obs = n_obs
  )
}


#' @keywords internal

lm_parameter_prediction <- function(
    x
    , parameter
    , at = NULL
    , theta_at = NULL
    , type = c("conditional", "bivariate")
    , residuals = c("partial", "predictive", "none")
    , conf.int = .95
    , theta_range = c(0, 1)
    , n = 100L
    , prediction_data = NULL
) {

  type <- match.arg(type)
  residuals <- match.arg(residuals)
  if(!is.numeric(conf.int) || length(conf.int) != 1L
     || !is.finite(conf.int) || conf.int <= 0 || conf.int >= 1) {
    stop("'conf.int' must be a number strictly between 0 and 1.", call. = FALSE)
  }
  if(!is.numeric(theta_range) || length(theta_range) != 2L
     || any(!is.finite(theta_range)) || theta_range[1L] >= theta_range[2L]
     || any(theta_range < 0 | theta_range > 1)) {
    stop("'theta_range' must contain two increasing values in [0, 1].", call. = FALSE)
  }
  if(!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 2 || n != trunc(n)) {
    stop("'n' must be an integer of at least two.", call. = FALSE)
  }

  standata <- x@standata
  free_names <- x@model_frame$parameter_names[standata$is_constant == 0L]
  if(length(parameter) != 1L || is.na(parameter) || !parameter %in% free_names) {
    stop("'parameter' must name one free MPT parameter.", call. = FALSE)
  }
  q <- match(parameter, free_names)

  if(is.null(theta_at)) theta_at <- list()
  if(!is.list(theta_at) || (length(theta_at) && (
    is.null(names(theta_at)) || anyNA(names(theta_at))
    || any(!nzchar(names(theta_at))) || anyDuplicated(names(theta_at))
  ))) {
    stop("'theta_at' must be a uniquely named list.", call. = FALSE)
  }
  if(length(setdiff(names(theta_at), free_names))) {
    stop("'theta_at' contains unknown or constant MPT parameters.", call. = FALSE)
  }
  if(parameter %in% names(theta_at)) {
    stop("'theta_at' must not fix the focal parameter.", call. = FALSE)
  }
  valid <- vapply(theta_at, FUN = function(value) {
    is.numeric(value) && length(value) == 1L && is.finite(value) &&
      value >= 0 && value <= 1
  }, FUN.VALUE = logical(1L))
  if(!all(valid)) {
    stop("Each 'theta_at' value must be a finite number in [0, 1].", call. = FALSE)
  }
  if(type == "bivariate" && (length(at) || length(theta_at))) {
    stop("'at' and 'theta_at' apply only to conditional predictions.", call. = FALSE)
  }

  if(is.null(prediction_data)) {
    prediction_data <- lm_prediction_data(x, type, residuals)
  }
  n_draws <- prediction_data$n_draws
  n_obs <- prediction_data$n_obs
  draws <- prediction_data$draws
  theta_mean <- prediction_data$theta_mean
  theta_focal <- matrix(prediction_data$theta[, , q], n_draws, n_obs)
  theta_new <- seq(theta_range[1L], theta_range[2L], length.out = n)
  observed <- standata$lm_y
  design <- NULL

  three_stats <- function(z) {
    qs <- stats::quantile(z, probs = c((1 - conf.int) / 2, (1 + conf.int) / 2), names = FALSE)
    c(lower = qs[1L], mean = mean(z), upper = qs[2L])
  }
  summarize <- function(z) t(vapply(
    seq_len(ncol(z)), FUN = function(i) three_stats(z[, i])
    , FUN.VALUE = c(lower = 0, mean = 0, upper = 0)
  ))

  if(type == "bivariate") {

    # Descriptive OLS across LM observations, separately for each theta draw.
    theta_bar <- rowMeans(theta_focal)
    centered <- theta_focal - theta_bar
    denominator <- rowSums(centered^2)
    if(any(!is.finite(denominator) | denominator <= 0)) {
      stop("Bivariate slopes require variation in theta in every draw.", call. = FALSE)
    }
    slope <- drop(centered %*% (observed - mean(observed))) / denominator
    intercept <- mean(observed) - slope * theta_bar
    line_draws <- outer(slope, theta_new) + intercept
    adjusted_summary <- cbind(lower = observed, mean = observed, upper = observed)

  } else {

    design <- make_lm_reference_design(x@lm_formula_frame, at = at)
    if(!nrow(design$X_lm_alpha) || !nrow(design$X_lm_beta)) {
      stop("The LM reference design has no rows.", call. = FALSE)
    }
    same_rows <- function(z) all(vapply(
      seq_len(nrow(z)), FUN = function(i) all(z[i, ] == z[1L, ])
      , FUN.VALUE = logical(1L)
    ))
    if(!same_rows(design$X_lm_alpha) || !same_rows(design$X_lm_beta)) {
      stop("The reference design has multiple distinct rows; specify predictors through 'at'.", call. = FALSE)
    }

    n_alpha <- standata$n_lm_alpha
    n_beta <- standata$n_lm_beta
    lm_alpha <- matrix(if(n_alpha) draws$lm_alpha else numeric(), n_draws, n_alpha)
    lm_beta <- matrix(if(n_beta) draws$lm_beta else numeric(), n_draws, n_beta)
    if(ncol(design$X_lm_alpha) != n_alpha || ncol(design$X_lm_beta) != n_beta) {
      stop("The reference design does not match the fitted LM.", call. = FALSE)
    }
    reference_predictor <- if(n_alpha) {
      drop(lm_alpha %*% as.numeric(design$X_lm_alpha[1L, ]))
    } else {
      rep(0, n_draws)
    }


    # One evaluator for the curve and adjusted observations. Keep the original
    # centering constants fixed when changing the hypothetical focal theta.
    # LM random effects are zero in this reference relationship.

    predict_at_theta <- function(focal) {

      n_points <- ncol(focal)
      predictor <- matrix(reference_predictor, n_draws, n_points)
      for(k in seq_len(n_beta)) {
        multiplier <- matrix(design$X_lm_beta[1L, k], n_draws, n_points)
        active <- which(standata$theta_centered_lm[k, ] > 0L
                        | standata$theta_raw_lm[k, ] > 0L)

        for(j in active) {
          raw_theta <- if(j == q) {
            focal
          } else {
            value <- if(free_names[j] %in% names(theta_at)) {
              theta_at[[free_names[j]]]
            } else {
              theta_mean[, j]
            }
            matrix(value, n_draws, n_points)
          }
          exponent <- standata$theta_centered_lm[k, j]
          if(exponent > 0L) {
            multiplier <- multiplier * (raw_theta - theta_mean[, j])^exponent
          }
          exponent <- standata$theta_raw_lm[k, j]
          if(exponent > 0L) multiplier <- multiplier * raw_theta^exponent
        }
        predictor <- predictor + multiplier * lm_beta[, k]
      }

      predictor * standata$lm_y_sd + standata$lm_y_m
    }

    line_draws <- predict_at_theta(matrix(theta_new, n_draws, n, byrow = TRUE))
    reference_draws <- predict_at_theta(theta_focal)
    full_prediction <- if(residuals != "none") {
      if(length(draws$lm_y_predicted) != n_draws * n_obs) {
        stop("Unexpected dimensions of 'lm_y_predicted'.", call. = FALSE)
      }
      matrix(draws$lm_y_predicted, n_draws, n_obs)
    }
    residual_draws <- switch(
      residuals
      , partial = matrix(observed, n_draws, n_obs, byrow = TRUE) - full_prediction
      , predictive = {
        if(length(draws$lm_y_rep) != n_draws * n_obs) {
          stop("Unexpected dimensions of 'lm_y_rep'.", call. = FALSE)
        }
        matrix(draws$lm_y_rep, n_draws, n_obs) - full_prediction
      }
      , none = 0
    )
    adjusted_summary <- summarize(reference_draws + residual_draws)
  }

  line <- as.data.frame(summarize(line_draws))
  line$theta <- theta_new
  theta_summary <- summarize(theta_focal)
  points <- data.frame(
    theta_lower = theta_summary[, "lower"]
    , theta = theta_summary[, "mean"]
    , theta_upper = theta_summary[, "upper"]
    , y_lower = adjusted_summary[, "lower"]
    , y = adjusted_summary[, "mean"]
    , y_upper = adjusted_summary[, "upper"]
  )

  list(
    line = line, points = points, reference_grid = design$reference_grid
    , type = type, residuals = if(type == "bivariate") "none" else residuals
    , observation_unit = if(is.null(standata$n_trials)) "subject" else "trial"
  )
}


#' Plot the continuous-outcome relationship with MPT probabilities
#'
#' Conditional curves set LM random effects to zero and nonfocal MPT
#' parameters to their draw-wise centering means unless supplied in theta_at.
#' Trial fits use equal weights for MPT group means when centering; points
#' remain individual trials. Partial residuals subtract the full fitted LM
#' prediction, including its random effects, on the original outcome scale.
#' Bivariate curves are descriptive OLS regressions across LM observations.
#' Their intervals reflect posterior uncertainty in theta, not a separate
#' bivariate outcome model. Unspecified factors retain the reference-design
#' convention: their associated columns are zero, not averaged over levels.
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
    , ...
) {

  component <- match.arg(component)
  type <- match.arg(type)
  residuals <- match.arg(residuals)
  if(component == "mpt") {
    stop("Plots of the MPT model component are not yet implemented.", call. = FALSE)
  }

  parameter_names <- x@model_frame$parameter_names
  free_names <- parameter_names[x@standata$is_constant == 0L]
  if(missing(pars)) pars <- free_names
  if(!is.character(pars) || anyNA(pars) || any(!nzchar(pars))) {
    stop("'pars' must contain MPT parameter names.", call. = FALSE)
  }
  unknown <- setdiff(pars, parameter_names)
  if(length(unknown)) {
    stop("Unknown MPT parameters: ", paste(unknown, collapse = ", "), call. = FALSE)
  }
  constants <- setdiff(pars, free_names)
  if(length(constants)) {
    warning("Ignoring constant parameters: ", paste(constants, collapse = ", "), call. = FALSE)
  }
  pars <- unique(pars[pars %in% free_names])
  if(!length(pars)) stop("No free MPT parameters to plot.", call. = FALSE)
  if(!is.null(ylim) && (!is.numeric(ylim) || length(ylim) != 2L
     || any(!is.finite(ylim)) || ylim[1L] >= ylim[2L])) {
    stop("'ylim' must contain two increasing finite numbers.", call. = FALSE)
  }

  theta_range <- if(is.null(xlim)) c(0, 1) else xlim
  prediction_data <- lm_prediction_data(x, type, residuals)
  predictions <- setNames(lapply(pars, FUN = function(p) {
    lm_parameter_prediction(
      x, parameter = p, at = at, theta_at = theta_at, type = type
      , residuals = residuals, conf.int = conf.int, theta_range = theta_range
      , prediction_data = prediction_data
    )
  }), pars)

  label_at <- function(value, j, default) {
    if(is.null(value)) default else if(length(value) > 1L) value[[j]] else value
  }
  for(j in seq_along(pars)) {
    p <- pars[j]
    prediction <- predictions[[j]]
    pts <- prediction$points
    line <- prediction$line
    ylim_p <- if(is.null(ylim)) {
      range(line$lower, line$upper, pts$y_lower, pts$y_upper, finite = TRUE)
    } else {
      ylim
    }

    graphics::plot.new()
    graphics::plot.window(xlim = theta_range, ylim = ylim_p, ...)

    # Skip degenerate intervals; arrows() otherwise warns about zero length.
    idx <- which(pts$theta_upper > pts$theta_lower)
    if(length(idx)) graphics::arrows(
      x0 = pts$theta_lower[idx], x1 = pts$theta_upper[idx], y0 = pts$y[idx]
      , length = .02, code = 3, angle = 90, col = "grey70"
    )
    idx <- which(pts$y_upper > pts$y_lower)
    if(type == "conditional" && length(idx)) graphics::arrows(
      x0 = pts$theta[idx], y0 = pts$y_lower[idx], y1 = pts$y_upper[idx]
      , length = .02, code = 3, angle = 90, col = "grey70"
    )

    graphics::lines(line$theta, line$mean)
    graphics::lines(line$theta, line$lower, lty = "dashed")
    graphics::lines(line$theta, line$upper, lty = "dashed")
    graphics::points(pts$theta, pts$y, pch = 21, col = pt.col, bg = pt.col)
    graphics::axis(side = 1)
    graphics::axis(side = 2)
    graphics::title(
      xlab = label_at(xlab, j, p)
      , ylab = if(is.null(ylab)) {
        paste(deparse(x@lm_formula_frame$formula[[2L]]), collapse = " ")
      } else ylab
      , main = label_at(main, j, p)
    )
  }

  invisible(predictions)
}
