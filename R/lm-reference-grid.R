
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

  if(length(at) && is.null(names(at))) {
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

    if(length(value) != 1L) {
      stop(
        "Values supplied through 'at' must have length one."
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

  latent_spec <- formula_frame$latent_spec
  if(is.null(latent_spec)) latent_spec <- formula_frame$theta_spec
  theta_placeholders <- names(latent_spec)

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

  factor_names <- formula_frame$predictor_names[
    vapply(
      formula_frame$reference_grid
      , FUN = is.factor
      , FUN.VALUE = logical(1L)
    )
  ]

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

lm_parameter_prediction <- function(
    x
    , parameter
    , at = NULL
    , theta_at = NULL
    , type = c("conditional", "bivariate")
    , residuals = c("partial", "predictive", "none")
    , conf.int = .95
    , theta_range = NULL
    , n = 100L
    , predictor = c("theta", "delta", "mu")
    , delta_at = NULL
    , mu_at = NULL
) {

  latent_predictor <- match.arg(predictor)
  type <- match.arg(
    type
    , several.ok = FALSE
  )

  residuals <- match.arg(
    residuals
    , several.ok = FALSE
  )

  free_parameter_names <- x@model_frame$parameter_names[
    x@model_frame$free_param_idx
  ]

  if(!parameter %in% free_parameter_names) {
    stop(
      "Unknown or constant MPT parameter '"
      , parameter
      , "'."
      , call. = FALSE
    )
  }

  q <- match(
    parameter
    , free_parameter_names
  )

  if(is.null(theta_at)) {
    theta_at <- list()
  }

  unknown <- setdiff(
    names(theta_at)
    , free_parameter_names
  )

  if(length(unknown)) {
    stop(
      "Unknown MPT parameter"
      , if(length(unknown) > 1L) "s: " else ": "
      , paste(unknown, collapse = ", ")
      , call. = FALSE
    )
  }

  if(latent_predictor == "theta" && parameter %in% names(theta_at)) {
    stop(
      "'theta_at' must not fix the focal parameter."
      , call. = FALSE
    )
  }

  if(is.null(delta_at)) delta_at <- list()
  if(
    length(delta_at)
    && (
      is.null(names(delta_at))
      || any(!names(delta_at) %in% free_parameter_names)
      || !all(vapply(delta_at, function(z) is.numeric(z) && length(z) == 1L && is.finite(z), logical(1L)))
    )
  ) {
    stop("'delta_at' must be a named list of finite numeric values for free MPT parameters.", call. = FALSE)
  }
  if(latent_predictor == "delta" && parameter %in% names(delta_at)) {
    stop("'delta_at' must not fix the focal parameter.", call. = FALSE)
  }
  if(is.null(mu_at)) mu_at <- list()
  if(
    length(mu_at)
    && (
      is.null(names(mu_at))
      || any(!names(mu_at) %in% free_parameter_names)
      || !all(vapply(mu_at, function(z) is.numeric(z) && length(z) == 1L && is.finite(z), logical(1L)))
    )
  ) {
    stop("'mu_at' must be a named list of finite numeric values for free MPT parameters.", call. = FALSE)
  }
  if(latent_predictor == "mu" && parameter %in% names(mu_at)) {
    stop("'mu_at' must not fix the focal parameter.", call. = FALSE)
  }

  if(
    length(theta_at)
    && any(
      unlist(theta_at) < 0
      | unlist(theta_at) > 1
    )
  ) {
    stop(
      "Values in 'theta_at' must be between 0 and 1."
      , call. = FALSE
    )
  }


  # Posterior draws ----------------------------------------------------------

  need_mu <- latent_predictor == "mu" || any(x@lm_formula_frame$mu_lm > 0L)
  pars <- c(
    "theta"
    , if(latent_predictor == "delta") "delta"
    , if(need_mu) "latent_location"
    , if(type == "conditional" && x@standata$n_lm_alpha) {
      "lm_alpha"
    }
    , if(type == "conditional" && x@standata$n_lm_beta) {
      "lm_beta"
    }
    , if(type == "conditional") {
      "lm_y_predicted"
    }
    , if(type == "conditional" && residuals == "predictive") {
      "lm_y_rep"
    }
  )

  if(
    inherits(x@formula_frame, "compiled_trial_formula")
    && length(setdiff(pars, x@sim$pars_oi))
  ) {
    stop(
      "Trial-specific posterior draws are required for continuous-outcome plots. ",
      "Refit with 'save_trial_parameters = TRUE'."
      , call. = FALSE
    )
  }

  draws <- rstan::extract(
    x
    , pars = pars
  )

  theta_draws <- draws$theta

  n_draws <- dim(theta_draws)[1L]
  n_subjs <- dim(theta_draws)[2L]
  n_free_params <- length(free_parameter_names)

  theta_free <- theta_draws[
    ,
    ,
    x@model_frame$free_param_idx
    , drop = FALSE
  ]

  theta_mean <- matrix(
    apply(
      theta_free
      , MARGIN = c(1L, 3L)
      , FUN = mean
    )
    , nrow = n_draws
    , ncol = n_free_params
  )
  if(inherits(x@formula_frame, "compiled_trial_formula")) {
    group <- x@standata$group
    weights <- 1 / (x@standata$n_groups * tabulate(group)[group])
    for(j in seq_len(n_free_params)) {
      theta_mean[, j] <- matrix(theta_free[, , j], nrow = n_draws) %*% weights
    }
  }
  mu_mean <- matrix(0, nrow = n_draws, ncol = n_free_params)
  if(need_mu) {
    observation_weights <- if(inherits(x@formula_frame, "compiled_trial_formula")) {
      weights
    } else {
      rep(1 / n_subjs, n_subjs)
    }
    for(j in seq_len(n_free_params)) {
      mu_mean[, j] <- matrix(draws$latent_location[, , j], nrow = n_draws) %*% observation_weights
    }
  }

  theta_focal <- matrix(
    theta_free[
      ,
      ,
      q
    ]
    , nrow = n_draws
    , ncol = n_subjs
  )
  focal_draws <- if(latent_predictor == "delta") {
    matrix(draws$delta[, , q], nrow = n_draws, ncol = n_subjs)
  } else if(latent_predictor == "mu") {
    matrix(draws$latent_location[, , q], nrow = n_draws, ncol = n_subjs)
  } else {
    theta_focal
  }
  if(is.null(theta_range)) {
    theta_range <- if(latent_predictor != "theta") {
      as.numeric(stats::quantile(focal_draws, c(.025, .975)))
    } else {
      c(0, 1)
    }
    if(diff(theta_range) == 0) theta_range <- theta_range + c(-1, 1)
  }


  # Posterior summary --------------------------------------------------------

  three_stats <- function(z) {

    qs <- stats::quantile(
      z
      , probs = c(
        (1 - conf.int) / 2
        , (1 + conf.int) / 2
      )
      , names = FALSE
    )

    c(
      lower = qs[[1L]]
      , mean = mean(z)
      , upper = qs[[2L]]
    )
  }


  # Bivariate relationship ---------------------------------------------------

  if(type == "bivariate") {

    observed <- x@standata$lm_y

    theta_bar <- rowMeans(
      focal_draws
    )

    theta_c <- sweep(
      focal_draws
      , MARGIN = 1L
      , STATS = theta_bar
      , FUN = "-"
    )

    y_c <- observed - mean(observed)

    slope <- rowSums(
      theta_c *
        matrix(
          y_c
          , nrow = n_draws
          , ncol = n_subjs
          , byrow = TRUE
        )
    ) /
      rowSums(theta_c^2)

    intercept <- mean(observed) -
      slope * theta_bar

    theta_new <- seq(
      theta_range[[1L]]
      , theta_range[[2L]]
      , length.out = n
    )

    line_draws <-
      outer(intercept, rep(1, n)) +
      outer(slope, theta_new)

    line <- t(
      apply(
        line_draws
        , MARGIN = 2L
        , FUN = three_stats
      )
    ) |>
      as.data.frame()

    line$theta <- theta_new

    theta_summary <- t(
      apply(
        focal_draws
        , MARGIN = 2L
        , FUN = three_stats
      )
    )

    points <- data.frame(
      theta_lower = theta_summary[, "lower"]
      , theta = theta_summary[, "mean"]
      , theta_upper = theta_summary[, "upper"]
      , y_lower = observed
      , y = observed
      , y_upper = observed
    )

    return(
      list(
        line = line
        , points = points
        , type = type
      )
    )
  }


  # Conditional relationship -------------------------------------------------

  design <- make_lm_reference_design(
    x@lm_formula_frame
    , at = at
  )

  n_lm_alpha <- x@standata$n_lm_alpha
  n_lm_beta <- x@standata$n_lm_beta
  delta_map <- x@lm_formula_frame$delta_lm
  if(is.null(delta_map)) delta_map <- matrix(0L, n_lm_beta, n_free_params)
  mu_map <- x@lm_formula_frame$mu_lm
  if(is.null(mu_map)) mu_map <- matrix(0L, n_lm_beta, n_free_params)

  lm_alpha <- if(n_lm_alpha) {
    matrix(
      draws$lm_alpha
      , nrow = n_draws
      , ncol = n_lm_alpha
    )
  } else {
    matrix(
      numeric(0L)
      , nrow = n_draws
      , ncol = 0L
    )
  }

  lm_beta <- if(n_lm_beta) {
    matrix(
      draws$lm_beta
      , nrow = n_draws
      , ncol = n_lm_beta
    )
  } else {
    matrix(
      numeric(0L)
      , nrow = n_draws
      , ncol = 0L
    )
  }


  # Ordinary fixed contribution ---------------------------------------------

  reference_predictor <- if(n_lm_alpha) {

    drop(
      lm_alpha %*%
        as.numeric(
          design$X_lm_alpha[1L, ]
        )
    )

  } else {

    rep(
      0
      , n_draws
    )
  }


  # Evaluator for one focal theta value -------------------------------------

  predict_at_theta <- function(theta_value) {

    predictor <- reference_predictor

    for(k in seq_len(n_lm_beta)) {

      multiplier <- rep(
        design$X_lm_beta[1L, k]
        , n_draws
      )

      for(j in seq_len(n_free_params)) {

        raw_theta <- if(latent_predictor == "theta" && j == q) {

          rep(
            theta_value
            , n_draws
          )

        } else if(
          free_parameter_names[[j]] %in% names(theta_at)
        ) {

          rep(
            theta_at[[free_parameter_names[[j]]]]
            , n_draws
          )

        } else {

          theta_mean[, j]
        }

        centered_theta <-
          raw_theta - theta_mean[, j]

        exponent <- x@lm_formula_frame$
          theta_centered_lm[k, j]

        if(exponent > 0L) {
          multiplier <-
            multiplier * centered_theta^exponent
        }

        exponent <- x@lm_formula_frame$
          theta_raw_lm[k, j]

        if(exponent > 0L) {
          multiplier <-
            multiplier * raw_theta^exponent
        }

        exponent <- delta_map[k, j]
        if(exponent > 0L) {
          delta_value <- if(latent_predictor == "delta" && j == q) {
            theta_value
          } else if(free_parameter_names[[j]] %in% names(delta_at)) {
            delta_at[[free_parameter_names[[j]]]]
          } else {
            0
          }
          multiplier <- multiplier * delta_value^exponent
        }
        exponent <- mu_map[k, j]
        if(exponent > 0L) {
          mu_value <- if(latent_predictor == "mu" && j == q) {
            rep(theta_value, n_draws)
          } else if(free_parameter_names[[j]] %in% names(mu_at)) {
            rep(mu_at[[free_parameter_names[[j]]]], n_draws)
          } else {
            mu_mean[, j]
          }
          multiplier <- multiplier * mu_value^exponent
        }
      }

      predictor <-
        predictor +
        multiplier * lm_beta[, k]
    }

    predictor * x@standata$lm_y_sd +
      x@standata$lm_y_m
  }


  # Regression line ----------------------------------------------------------

  theta_new <- seq(
    theta_range[[1L]]
    , theta_range[[2L]]
    , length.out = n
  )

  line_draws <- vapply(
    theta_new
    , FUN = predict_at_theta
    , FUN.VALUE = numeric(n_draws)
  )


  # Conditional prediction at participant theta -----------------------------

  reference_draws <- matrix(
    reference_predictor
    , nrow = n_draws
    , ncol = n_subjs
  )

  for(k in seq_len(n_lm_beta)) {

    multiplier <- matrix(
      design$X_lm_beta[1L, k]
      , nrow = n_draws
      , ncol = n_subjs
    )

    for(j in seq_len(n_free_params)) {

      raw_theta <- if(latent_predictor == "theta" && j == q) {

        theta_focal

      } else if(
        free_parameter_names[[j]] %in% names(theta_at)
      ) {

        matrix(
          theta_at[[free_parameter_names[[j]]]]
          , nrow = n_draws
          , ncol = n_subjs
        )

      } else {

        matrix(
          theta_mean[, j]
          , nrow = n_draws
          , ncol = n_subjs
        )
      }

      centered_theta <- sweep(
        raw_theta
        , MARGIN = 1L
        , STATS = theta_mean[, j]
        , FUN = "-"
      )

      exponent <- x@lm_formula_frame$
        theta_centered_lm[k, j]

      if(exponent > 0L) {
        multiplier <-
          multiplier * centered_theta^exponent
      }

      exponent <- x@lm_formula_frame$
        theta_raw_lm[k, j]

      if(exponent > 0L) {
        multiplier <-
          multiplier * raw_theta^exponent
      }

      exponent <- delta_map[k, j]
      if(exponent > 0L) {
        delta_value <- if(latent_predictor == "delta" && j == q) {
          focal_draws
        } else if(free_parameter_names[[j]] %in% names(delta_at)) {
          delta_at[[free_parameter_names[[j]]]]
        } else {
          0
        }
        multiplier <- multiplier * delta_value^exponent
      }
      exponent <- mu_map[k, j]
      if(exponent > 0L) {
        mu_value <- if(latent_predictor == "mu" && j == q) {
          focal_draws
        } else if(free_parameter_names[[j]] %in% names(mu_at)) {
          mu_at[[free_parameter_names[[j]]]]
        } else {
          matrix(mu_mean[, j], nrow = n_draws, ncol = n_subjs)
        }
        multiplier <- multiplier * mu_value^exponent
      }
    }

    reference_draws <-
      reference_draws +
      multiplier *
      matrix(
        lm_beta[, k]
        , nrow = n_draws
        , ncol = n_subjs
      )
  }

  reference_draws <-
    reference_draws * x@standata$lm_y_sd +
    x@standata$lm_y_m


  # Residuals ---------------------------------------------------------------

  full_prediction <- matrix(
    draws$lm_y_predicted
    , nrow = n_draws
    , ncol = n_subjs
  )

  residual_draws <- switch(
    residuals

    , partial = sweep(
      full_prediction
      , MARGIN = 2L
      , STATS = x@standata$lm_y
      , FUN = function(predicted, observed) {
        observed - predicted
      }
    )

    , predictive =
      matrix(
        draws$lm_y_rep
        , nrow = n_draws
        , ncol = n_subjs
      ) -
      full_prediction

    , none = matrix(
      0
      , nrow = n_draws
      , ncol = n_subjs
    )
  )

  adjusted_draws <-
    reference_draws + residual_draws


  # Summaries ---------------------------------------------------------------

  line <- t(
    apply(
      line_draws
      , MARGIN = 2L
      , FUN = three_stats
    )
  ) |>
    as.data.frame()

  line$theta <- theta_new

  theta_summary <- t(
    apply(
      focal_draws
      , MARGIN = 2L
      , FUN = three_stats
    )
  )

  adjusted_summary <- t(
    apply(
      adjusted_draws
      , MARGIN = 2L
      , FUN = three_stats
    )
  )

  points <- data.frame(
    theta_lower = theta_summary[, "lower"]
    , theta = theta_summary[, "mean"]
    , theta_upper = theta_summary[, "upper"]
    , y_lower = adjusted_summary[, "lower"]
    , y = adjusted_summary[, "mean"]
    , y_upper = adjusted_summary[, "upper"]
  )

  list(
    line = line
    , points = points
    , reference_grid = design$reference_grid
    , type = type
    , residuals = residuals
  )
}
