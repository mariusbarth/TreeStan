test_that("fit_mpt fits a trial-level latent-trait model", {

  skip_on_cran()


  # Diagnostic MPT -----------------------------------------------------------

  eqn_file <- tempfile(fileext = ".eqn")

  writeLines(
    c(
      "# Diagnostic MPT"
      , "T A D*d"
      , "T B D*(1-d)"
      , "T C (1-D)*g"
      , "T D (1-D)*(1-g)"
    )
    , con = eqn_file
  )


  # Trial-level data ---------------------------------------------------------

  category <- rep(
    c(
      rep("A", 9L)
      , rep("B", 4L)
      , rep("C", 3L)
      , rep("D", 4L)
    )
    , times = 6L
  )

  data <- data.frame(
    subject = factor(rep(seq_len(6L), each = 20L))
    , category = category
  )


  # Fit ----------------------------------------------------------------------

  fit <- fit_mpt(
    eqn_file
    , data = data
    , response = "category"
    , formula = ~ 1 + (1 | subject)
    , chains = 3L
    , cores = 3L
    , seed = 123
  )


  # Fit object ---------------------------------------------------------------

  expect_s4_class(
    fit
    , "treestanfit"
  )

  expect_s3_class(
    fit@model_frame
    , "compiled_mpt"
  )

  expect_s3_class(
    fit@formula_frame
    , "compiled_trial_formula"
  )

  expect_null(
    fit@lm_formula_frame
  )


  # Trial standata -----------------------------------------------------------

  expect_equal(
    fit@standata$n_trials
    , nrow(data)
  )

  expect_equal(
    fit@standata$n_groups
    , 6L
  )

  expect_equal(
    as.vector(fit@standata$group)
    , rep(seq_len(6L), each = 20L)
  )

  expect_equal(
    as.vector(fit@standata$y)
    , match(
      data$category
      , fit@model_frame$category_names
    )
  )


  # Fixed/random-effect structure -------------------------------------------

  expect_equal(
    fit@formula_frame$beta_terms
    , rep("(Intercept)", 3L)
  )

  expect_equal(
    fit@formula_frame$re_terms
    , rep("(Intercept)", 3L)
  )

  expect_equal(
    fit@formula_frame$beta_param
    , seq_len(3L)
  )

  expect_equal(
    fit@formula_frame$re_param
    , seq_len(3L)
  )

  expect_equal(
    fit@standata$n_re
    , 3L
  )

  expect_equal(
    as.vector(fit@standata$n_re_per_param)
    , rep(1L, 3L)
  )

})

