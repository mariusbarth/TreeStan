
test_that("compile_trial_formula compiles fixed and random effects", {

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
    subject = factor(rep(seq_len(4L), each = 2L))
    , condition = factor(rep(c("control", "experimental"), 4L))
    , x = seq(-1.75, 1.75, length.out = 8L)
    , trial_c = rep(c(-0.5, 0.5), 4L)
  )

  contrasts(data$condition) <- contr.sum(2L)


  # Formula ------------------------------------------------------------------

  formula_frame <- parse_mpt_formula(
    list(
      ~ condition + (1 | subject)
      , d ~ condition * x + (1 + trial_c | subject)
      , a ~ x + (1 | subject)
    )
    , model_frame = model_frame
  )

  out <- compile_trial_formula(
    formula_frame
    , data = data
  )


  # Expected parameter order -------------------------------------------------

  parameter_names <- model_frame$parameter_names[
    model_frame$free_param_idx
  ]


  # Independent fixed-effect design -----------------------------------------

  expected_fixed_terms <- list(
    D = terms(~ condition)
    , d = terms(~ condition * x)
    , a = terms(~ x)
  )[
    parameter_names
  ]

  expected_fixed_model_frames <- lapply(
    expected_fixed_terms
    , FUN = model.frame
    , data = data
    , na.action = na.fail
    , drop.unused.levels = FALSE
  )

  expected_fixed_model_matrices <- Map(
    f = model.matrix
    , object = expected_fixed_terms
    , data = expected_fixed_model_frames
  )

  expected_fixed_xlevels <- Map(
    f = stats::.getXlevels
    , Terms = expected_fixed_terms
    , m = expected_fixed_model_frames
  )

  expected_fixed_contrasts <- lapply(
    expected_fixed_model_matrices
    , FUN = attr
    , which = "contrasts"
  )

  X_beta <- do.call(
    cbind
    , expected_fixed_model_matrices
  )

  n_beta_per_param <- vapply(
    expected_fixed_model_matrices
    , FUN = ncol
    , FUN.VALUE = integer(1L)
  )


  # Independent random-effect design ----------------------------------------

  expected_random_terms <- list(
    D = terms(~ 1)
    , d = terms(~ 1 + trial_c)
    , a = terms(~ 1)
  )[
    parameter_names
  ]

  expected_random_model_frames <- lapply(
    expected_random_terms
    , FUN = model.frame
    , data = data
    , na.action = na.fail
    , drop.unused.levels = FALSE
  )

  expected_random_model_matrices <- Map(
    f = model.matrix
    , object = expected_random_terms
    , data = expected_random_model_frames
  )

  expected_random_xlevels <- Map(
    f = stats::.getXlevels
    , Terms = expected_random_terms
    , m = expected_random_model_frames
  )

  expected_random_contrasts <- lapply(
    expected_random_model_matrices
    , FUN = attr
    , which = "contrasts"
  )

  Z_re <- do.call(
    cbind
    , expected_random_model_matrices
  )

  n_re_per_param <- vapply(
    expected_random_model_matrices
    , FUN = ncol
    , FUN.VALUE = integer(1L)
  )


  # Basic structure ----------------------------------------------------------

  expect_s3_class(
    out
    , "compiled_trial_formula"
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
    out$n_beta
    , ncol(X_beta)
  )

  expect_equal(
    out$n_re
    , ncol(Z_re)
  )

  expect_equal(
    out$n_beta_per_param
    , n_beta_per_param
  )

  expect_equal(
    out$n_re_per_param
    , n_re_per_param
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
        expected_fixed_model_matrices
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


  # Random-effect design -----------------------------------------------------

  expect_equal(
    unname(out$Z_re)
    , unname(Z_re)
  )

  expect_equal(
    out$re_param
    , rep(
      seq_along(parameter_names)
      , times = n_re_per_param
    )
  )

  expect_equal(
    out$re_terms
    , unlist(
      lapply(
        expected_random_model_matrices
        , FUN = colnames
      )
      , use.names = FALSE
    )
  )

  expect_equal(
    out$re_names
    , paste(
      out$parameter_names[out$re_param]
      , out$re_terms
      , sep = ":::"
    )
  )


  # Grouping structure -------------------------------------------------------

  expect_equal(
    out$group_name
    , "subject"
  )

  expect_equal(
    out$n_groups
    , nlevels(data$subject)
  )

  expect_equal(
    out$group
    , as.integer(data$subject)
  )

  expect_equal(
    out$group_levels
    , levels(data$subject)
  )


  # Formula metadata ---------------------------------------------------------

  expect_equal(
    out$fixed_xlevels
    , expected_fixed_xlevels
  )

  expect_equal(
    out$fixed_contrasts
    , expected_fixed_contrasts
  )

  expect_equal(
    out$random_xlevels
    , expected_random_xlevels
  )

  expect_equal(
    out$random_contrasts
    , expected_random_contrasts
  )

  expect_equal(
    names(out$fixed_terms)
    , parameter_names
  )

  expect_equal(
    names(out$random_terms)
    , parameter_names
  )

  expect_equal(
    names(out$fixed_model_matrices)
    , parameter_names
  )

  expect_equal(
    names(out$random_model_matrices)
    , parameter_names
  )


  # Predictor metadata -------------------------------------------------------

  expect_equal(
    out$fixed_predictor_names
    , c("condition", "x")
  )

  expect_equal(
    out$random_predictor_names
    , "trial_c"
  )

  expect_equal(
    out$predictor_names
    , c("condition", "x", "trial_c")
  )


  # Reference grid -----------------------------------------------------------

  expect_equal(
    out$n_reference
    , 2L
  )

  expect_equal(
    names(out$reference_grid)
    , c("condition", "x", "trial_c")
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
    out$reference_grid$x
    , rep(mean(data$x), 2L)
  )

  expect_equal(
    out$reference_grid$trial_c
    , rep(mean(data$trial_c), 2L)
  )


  # Independent fixed reference design --------------------------------------

  expected_fixed_reference <- Map(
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
    , terms = expected_fixed_terms
    , xlevels = expected_fixed_xlevels
    , contrasts = expected_fixed_contrasts
  )

  X_beta_reference <- do.call(
    cbind
    , expected_fixed_reference
  )

  expect_equal(
    unname(out$X_beta_reference)
    , unname(X_beta_reference)
  )


  # Independent random reference design -------------------------------------

  expected_random_reference <- Map(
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
    , terms = expected_random_terms
    , xlevels = expected_random_xlevels
    , contrasts = expected_random_contrasts
  )

  Z_re_reference <- do.call(
    cbind
    , expected_random_reference
  )

  expect_equal(
    unname(out$Z_re_reference)
    , unname(Z_re_reference)
  )
})

test_that("compile_trial_formula supports models without random effects", {

  eqn_file <- tempfile(fileext = ".eqn")

  writeLines(
    c(
      "T A D*d"
      , "T B D*(1-d)"
      , "T C (1-D)"
    )
    , con = eqn_file
  )

  model_frame <- mpt_frame(
    eqn_file
  )

  data <- data.frame(
    condition = factor(
      rep(c("control", "experimental"), each = 3L)
    )
  )

  contrasts(data$condition) <- contr.sum(2L)

  formula_frame <- parse_mpt_formula(
    ~ condition
    , model_frame = model_frame
  )

  out <- compile_trial_formula(
    formula_frame
    , data = data
  )


  # General structure --------------------------------------------------------

  expect_s3_class(
    out
    , "compiled_trial_formula"
  )

  expect_equal(
    out$n_re
    , 0L
  )

  expect_true(
    all(out$n_re_per_param == 0L)
  )

  expect_equal(
    out$re_param
    , integer(0L)
  )

  expect_equal(
    out$re_terms
    , character(0L)
  )

  expect_equal(
    out$re_names
    , character(0L)
  )


  # No grouping variable -----------------------------------------------------

  expect_null(
    out$group_name
  )

  expect_null(
    out$group_levels
  )

  expect_equal(
    out$n_groups
    , 1L
  )

  expect_equal(
    out$group
    , rep.int(1L, nrow(data))
  )


  # Random-effect matrices ---------------------------------------------------

  expect_equal(
    dim(out$Z_re)
    , c(nrow(data), 0L)
  )

  expect_equal(
    dim(out$Z_re_reference)
    , c(out$n_reference, 0L)
  )


  # Reference grid -----------------------------------------------------------

  expect_equal(
    out$n_reference
    , 2L
  )

  expect_equal(
    names(out$reference_grid)
    , "condition"
  )

  expect_equal(
    out$reference_grid$condition
    , factor(
      c("control", "experimental")
      , levels = levels(data$condition)
    )
  )

  expect_equal(
    nrow(out$X_beta_reference)
    , out$n_reference
  )

  expect_equal(
    ncol(out$X_beta_reference)
    , out$n_beta
  )
})


test_that("compile_trial_formula creates one reference row for intercept-only models", {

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

  out <- compile_trial_formula(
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

  expect_equal(
    dim(out$Z_re_reference)
    , c(1L, 0L)
  )
})


test_that("compile_trial_formula validates random effects and reference predictors", {

  eqn_file <- tempfile(fileext = ".eqn")

  writeLines(
    c(
      "T A D*d"
      , "T B D*(1-d)"
      , "T C (1-D)"
    )
    , con = eqn_file
  )

  model_frame <- mpt_frame(
    eqn_file
  )

  data <- data.frame(
    subject = factor(rep(seq_len(4L), each = 2L))
    , item = factor(rep(seq_len(2L), times = 4L))
    , x = seq_len(8L)
    , flag = rep(c(TRUE, FALSE), 4L)
  )


  # More than one random term per parameter ---------------------------------

  formula_frame <- parse_mpt_formula(
    ~ x + (1 | subject) + (0 + x | subject)
    , model_frame = model_frame
  )

  expect_error(
    compile_trial_formula(
      formula_frame
      , data = data
    )
    , "At most one random-effects term"
  )


  # Different grouping variables --------------------------------------------

  formula_frame <- parse_mpt_formula(
    list(
      ~ x + (1 | subject)
      , d ~ x + (1 | item)
    )
    , model_frame = model_frame
  )

  expect_error(
    compile_trial_formula(
      formula_frame
      , data = data
    )
    , "same grouping variable"
  )


  # Constructed grouping variables ------------------------------------------

  formula_frame <- parse_mpt_formula(
    ~ x + (1 | interaction(subject, item))
    , model_frame = model_frame
  )

  expect_error(
    compile_trial_formula(
      formula_frame
      , data = data
    )
    , "single, simple grouping variable"
  )


  # Logical fixed predictor --------------------------------------------------

  formula_frame <- parse_mpt_formula(
    ~ flag + (1 | subject)
    , model_frame = model_frame
  )

  expect_error(
    compile_trial_formula(
      formula_frame
      , data = data
    )
    , "Please convert it to a factor or numeric variable"
  )


  # Logical predictor appearing only in a random slope -----------------------

  formula_frame <- parse_mpt_formula(
    ~ 1 + (1 + flag | subject)
    , model_frame = model_frame
  )

  expect_error(
    compile_trial_formula(
      formula_frame
      , data = data
    )
    , "Please convert it to a factor or numeric variable"
  )
})
