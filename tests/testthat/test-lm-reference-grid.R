make_lm_prediction_fixture <- function() {
  eqn <- tempfile(fileext = ".eqn")
  on.exit(unlink(eqn))
  writeLines(c("# Test MPT", "T A D*d", "T B D*(1-d)", "T C (1-D)"), eqn)
  model <- TreeStan:::mpt_frame(eqn)
  frame <- TreeStan:::compile_lm_formula(
    y ~ theta(D, center = FALSE) * delta(D) + mu(D) +
      theta(d, center = FALSE):mu(d)
    , data = data.frame(y = c(4, 1, 3, 8))
    , model_frame = model
  )
  standata <- list(
    do_lm = 1L, make_predictions = 1L, n_trials = 4L, n_groups = 2L
    , group = c(1L, 1L, 1L, 2L), is_constant = c(0L, 0L)
    , lm_y = c(4, 1, 3, 8), lm_y_m = 10, lm_y_sd = 2
    , n_lm_alpha = frame$n_lm_alpha, n_lm_beta = frame$n_lm_beta
    , theta_centered_lm = frame$theta_centered_lm
    , theta_raw_lm = frame$theta_raw_lm
    , delta_lm = frame$delta_lm, mu_lm = frame$mu_lm
  )
  theta <- delta <- mu <- array(0, c(2L, 4L, 2L))
  theta[1L, , 1L] <- c(.1, .2, .3, .8)
  theta[2L, , 1L] <- c(.2, .3, .4, .9)
  theta[1L, , 2L] <- c(.4, .4, .4, .6)
  theta[2L, , 2L] <- c(.5, .5, .5, .7)
  delta[1L, , 1L] <- c(-2, -1, 1, 2)
  delta[2L, , 1L] <- c(-1, 0, 2, 3)
  mu[1L, , 1L] <- c(1, 1, 1, 3)
  mu[2L, , 1L] <- c(2, 2, 2, 4)
  mu[1L, , 2L] <- c(.2, .2, .2, .6)
  mu[2L, , 2L] <- c(.4, .4, .4, .8)
  draws <- list(
    theta = theta, delta = delta, latent_location = mu
    , lm_alpha = matrix(c(1, 2), 2L, 1L)
    , lm_beta = matrix(rep(c(2, 3, 7, 5, 11), each = 2L), 2L)
    , lm_y_predicted = matrix(1:8, 2L)
    , lm_y_rep = matrix(1:8, 2L) + 2
  )
  fit <- methods::new(
    "treestanfit", model_frame = model, lm_formula_frame = frame
    , formula_frame = structure(list(), class = "compiled_trial_formula")
    , standata = standata, sim = list(pars_oi = names(draws))
  )
  list(fit = fit, draws = draws)
}

test_that("missing trial draws explain how to retain them", {
  fixture <- make_lm_prediction_fixture()
  fixture$fit@sim$pars_oi <- "theta"
  expect_error(TreeStan:::lm_extract_draws(fixture$fit, "delta"), "save_trial_parameters = TRUE")
})

test_that("conditional plots combine theta, delta and mu without changing other predictors", {
  fixture <- make_lm_prediction_fixture()
  local_mocked_bindings(
    lm_extract_draws = function(x, pars) fixture$draws[pars]
    , .package = "TreeStan"
  )
  # Unequal trial counts give each MPT group equal weight in reference means.
  means <- TreeStan:::lm_prediction_data(fixture$fit, "conditional", "none", "mu")
  expect_equal(means$theta_mean, cbind(c(.5, .6), c(.5, .6)))
  expect_equal(means$mu_mean, cbind(c(2, 3), c(.4, .6)))

  for(predictor in c("theta", "delta", "mu")) {
    out <- TreeStan:::lm_parameter_prediction(
      fixture$fit, "D", predictor = predictor, residuals = "none"
      , theta_range = if(predictor == "theta") c(0, 1) else c(-2, 2)
      , n = 3L
    )
    grid <- out$line$theta
    expected <- vapply(grid, function(value) {
      theta <- if(predictor == "theta") value else c(.5, .6)
      delta <- if(predictor == "delta") value else 0
      mu <- if(predictor == "mu") value else c(2, 3)
      mean((c(1, 2) + 2*theta + 3*delta + 7*mu + 5*theta*delta +
              11*c(.5, .6)*c(.4, .6))*2 + 10)
    }, numeric(1L))
    expect_equal(out$line$mean, expected)
    expect_equal(out$observation_unit, "trial")
  }

  fixed <- TreeStan:::lm_parameter_prediction(
    fixture$fit, "D", predictor = "delta", residuals = "none"
    , theta_at = list(D = .25, d = .5), mu_at = list(D = 1, d = 2)
    , theta_range = c(-1, 1), n = 3L
  )
  expect_equal(fixed$line$mean, (1.5 + .5 + 7 + 11 + 4.25*fixed$line$theta)*2 + 10)
})

test_that("residual choices affect adjusted points while preserving the curve", {
  fixture <- make_lm_prediction_fixture()
  local_mocked_bindings(
    lm_extract_draws = function(x, pars) fixture$draws[pars]
    , .package = "TreeStan"
  )
  predict <- function(residuals) TreeStan:::lm_parameter_prediction(
    fixture$fit, "D", predictor = "delta", residuals = residuals
  )
  none <- predict("none")
  partial <- predict("partial")
  predictive <- predict("predictive")
  expect_equal(none$line, partial$line)
  expect_equal(none$line, predictive$line)
  expect_equal(partial$points$y - none$points$y,
               fixture$fit@standata$lm_y - colMeans(fixture$draws$lm_y_predicted))
  expect_equal(predictive$points$y - none$points$y, rep(2, 4L))
})

test_that("bivariate plots use the selected latent predictor and automatic limits", {
  fixture <- make_lm_prediction_fixture()
  local_mocked_bindings(
    lm_extract_draws = function(x, pars) fixture$draws[pars]
    , .package = "TreeStan"
  )
  for(predictor in c("theta", "delta", "mu")) {
    focal <- fixture$draws[[switch(predictor, theta = "theta", delta = "delta", mu = "latent_location")]][, , 1L]
    out <- TreeStan:::lm_parameter_prediction(
      fixture$fit, "D", predictor = predictor, type = "bivariate"
    )
    lines <- vapply(seq_len(2L), function(s) {
      model <- stats::lm(fixture$fit@standata$lm_y ~ focal[s, ])
      unname(coef(model)[1L] + coef(model)[2L]*out$line$theta)
    }, numeric(100L))
    expect_equal(out$line$mean, rowMeans(lines))
    expect_equal(out$points$theta, colMeans(focal))
    expect_equal(out$points$y, fixture$fit@standata$lm_y)
    limits <- if(predictor == "theta") c(0, 1) else as.numeric(quantile(focal, c(.025, .975)))
    expect_equal(range(out$line$theta), limits)
  }
})

test_that("the public plotting method forwards latent predictor options", {
  fixture <- make_lm_prediction_fixture()
  local_mocked_bindings(
    lm_extract_draws = function(x, pars) fixture$draws[pars]
    , .package = "TreeStan"
  )
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file)
  on.exit({grDevices::dev.off(); unlink(file)})
  for(predictor in c("theta", "delta", "mu")) {
    out <- plot(fixture$fit, component = "lm", pars = "D", predictor = predictor, residuals = "none")
    expected <- TreeStan:::lm_parameter_prediction(fixture$fit, "D", predictor = predictor, residuals = "none")
    expect_named(out, "D")
    expect_equal(out$D, expected)
  }
})
