test_that("compile_latent_trait_formula compiles parameter-specific fixed effects", {

  # Diagnostic MPT -----------------------------------------------------------

  eqn_file <- tempfile(fileext = ".eqn")

  writeLines(
    c(
      "T A D*d"
      , "T B D*(1-d)"
      , "T C (1-D)*a"
      , "T D (1-D)*(1-a)"
    )
    , con = eqn_file
  )

  model_frame <- mpt_frame(
    eqn_file
  )


  # Data ---------------------------------------------------------------------

  data <- data.frame(
    condition = factor(
      rep(c("control", "experimental"), each = 3L)
    )
    , trial_c = c(-2, -1, 0, 1, 2, 3)
  )

  contrasts(data$condition) <- contr.sum(2L)


  # Formula ------------------------------------------------------------------

  formula_frame <- parse_mpt_formula(
    list(
      ~ condition
      , d ~ condition * trial_c
      , a ~ trial_c
    )
    , model_frame = model_frame
  )

  out <- compile_latent_trait_formula(
    formula_frame
    , data = data
  )


  # Expected parameter order -------------------------------------------------

  parameter_names <- model_frame$parameter_names[
    model_frame$free_param_idx
  ]


  # Independent fixed-effect design -----------------------------------------

  expected_terms <- list(
    D = terms(~ condition)
    , d = terms(~ condition * trial_c)
    , a = terms(~ trial_c)
  )[
    parameter_names
  ]

  expected_model_frames <- lapply(
    expected_terms
    , FUN = model.frame
    , data = data
    , na.action = na.fail
    , drop.unused.levels = FALSE
  )

  expected_model_matrices <- Map(
    f = model.matrix
    , object = expected_terms
    , data = expected_model_frames
  )

  expected_xlevels <- Map(
    f = stats::.getXlevels
    , Terms = expected_terms
    , m = expected_model_frames
  )

  expected_contrasts <- lapply(
    expected_model_matrices
    , FUN = attr
    , which = "contrasts"
  )

  X_beta <- do.call(
    cbind
    , expected_model_matrices
  )

  n_beta_per_param <- vapply(
    expected_model_matrices
    , FUN = ncol
    , FUN.VALUE = integer(1L)
  )


  # Basic structure ----------------------------------------------------------

  expect_s3_class(
    out
    , "compiled_latent_trait_formula"
  )

  expect_equal(
    out$n_obs
    , nrow(data)
  )

  expect_equal(
    out$parameter_names
    , parameter_names
  )

  expect_equal(
    out$n_beta_per_param
    , n_beta_per_param
  )

  expect_equal(
    out$n_beta
    , ncol(X_beta)
  )


  # Fixed-effect design ------------------------------------------------------

  expect_equal(
    unname(out$X_beta)
    , unname(X_beta)
  )

  expect_equal(
    out$beta_param
    , rep(
      seq_along(parameter_names)
      , times = n_beta_per_param
    )
  )

  expect_equal(
    out$beta_terms
    , unlist(
      lapply(
        expected_model_matrices
        , FUN = colnames
      )
      , use.names = FALSE
    )
  )

  expect_equal(
    out$beta_names
    , paste(
      out$parameter_names[out$beta_param]
      , out$beta_terms
      , sep = ":::"
    )
  )


  # Formula metadata ---------------------------------------------------------

  expect_equal(
    out$predictor_names
    , c("condition", "trial_c")
  )

  expect_equal(
    out$xlevels
    , expected_xlevels
  )

  expect_equal(
    out$contrasts
    , expected_contrasts
  )

  expect_equal(
    names(out$terms)
    , parameter_names
  )

  expect_equal(
    names(out$model_frames)
    , parameter_names
  )

  expect_equal(
    names(out$model_matrices)
    , parameter_names
  )


  # Reference grid -----------------------------------------------------------

  expect_equal(
    out$n_reference
    , 2L
  )

  expect_equal(
    names(out$reference_grid)
    , c("condition", "trial_c")
  )

  expect_true(
    is.factor(out$reference_grid$condition)
  )

  expect_equal(
    out$reference_grid$condition
    , factor(
      c("control", "experimental")
      , levels = c("control", "experimental")
    )
  )

  expect_equal(
    out$reference_grid$trial_c
    , rep(
      mean(data$trial_c)
      , 2L
    )
  )


  # Independent reference design --------------------------------------------

  expected_reference_model_matrices <- Map(
    f = function(terms, xlevels, contrasts) {

      reference_model_frame <- model.frame(
        terms
        , data = out$reference_grid
        , xlev = xlevels
        , na.action = na.fail
        , drop.unused.levels = FALSE
      )

      model.matrix(
        terms
        , data = reference_model_frame
        , contrasts.arg = contrasts
      )
    }
    , terms = expected_terms
    , xlevels = expected_xlevels
    , contrasts = expected_contrasts
  )

  X_beta_reference <- do.call(
    cbind
    , expected_reference_model_matrices
  )

  expect_equal(
    unname(out$X_beta_reference)
    , unname(X_beta_reference)
  )
})

test_that("compile_latent_trait_formula creates one reference row for intercept-only models", {

  eqn_file <- tempfile(fileext = ".eqn")

  writeLines(
    c(
      "T A D"
      , "T B (1-D)"
    )
    , con = eqn_file
  )

  model_frame <- mpt_frame(
    eqn_file
  )

  data <- data.frame(
    irrelevant = seq_len(5L)
  )

  formula_frame <- parse_mpt_formula(
    ~ 1
    , model_frame = model_frame
  )

  out <- compile_latent_trait_formula(
    formula_frame
    , data = data
  )

  expect_equal(
    out$predictor_names
    , character(0L)
  )

  expect_equal(
    dim(out$reference_grid)
    , c(1L, 0L)
  )

  expect_equal(
    out$n_reference
    , 1L
  )

  expect_equal(
    unname(out$X_beta_reference)
    , matrix(
      1
      , nrow = 1L
      , ncol = 1L
    )
  )
})

test_that("compile_latent_trait_formula rejects logical predictors in the reference grid", {

  eqn_file <- tempfile(fileext = ".eqn")

  writeLines(
    c(
      "T A D"
      , "T B (1-D)"
    )
    , con = eqn_file
  )

  model_frame <- mpt_frame(
    eqn_file
  )

  data <- data.frame(
    condition = c(
      TRUE
      , FALSE
      , TRUE
      , FALSE
    )
  )

  formula_frame <- parse_mpt_formula(
    ~ condition
    , model_frame = model_frame
  )

  expect_error(
    compile_latent_trait_formula(
      formula_frame
      , data = data
    )
    , "Please convert it to a factor or numeric variable"
  )
})
