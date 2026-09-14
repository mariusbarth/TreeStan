
test_that("make_trial_standata includes reference-grid designs", {

  # Diagnostic MPT -----------------------------------------------------------

  eqn_file <- tempfile(fileext = ".eqn")

  writeLines(
    c(
      "# Diagnostic MPT"
      , "T A D*d"
      , "T B D*(1-d)"
      , "T C (1-D)*a"
      , "T D (1-D)*(1-a)"
    )
    , con = eqn_file
  )

  model_frame <- TreeStan:::mpt_frame(
    eqn_file
  )


  # Trial-level data ---------------------------------------------------------

  data <- data.frame(
    subject = factor(rep(seq_len(4L), each = 4L))
    , condition = factor(rep(c("control", "experimental"), 8L))
    , trial_c = rep(c(-1.5, -0.5, 0.5, 1.5), 4L)
    , category = rep(LETTERS[1:4], 4L)
  )

  contrasts(data$condition) <- contr.sum(2L)


  # Trial formula ------------------------------------------------------------

  formula_frame <- TreeStan:::parse_mpt_formula(
    list(
      ~ condition + (1 | subject)
      , d ~ condition + (1 + trial_c | subject)
      , a ~ trial_c + (1 | subject)
    )
    , model_frame = model_frame
  ) |>
    TreeStan:::compile_trial_formula(
      data = data
    )


  # Stan data ----------------------------------------------------------------

  standata <- TreeStan:::make_trial_standata(
    model_frame = model_frame
    , formula_frame = formula_frame
    , data = data
    , response = "category"
  )


  # Reference-grid structure -------------------------------------------------

  expect_equal(
    standata$n_reference
    , formula_frame$n_reference
  )

  expect_equal(
    standata$n_reference
    , nrow(formula_frame$reference_grid)
  )

  expect_equal(
    standata$X_beta_reference
    , unname(formula_frame$X_beta_reference)
  )

  expect_equal(
    standata$Z_re_reference
    , unname(formula_frame$Z_re_reference)
  )


  # Dimensions ---------------------------------------------------------------

  expect_equal(
    dim(standata$X_beta_reference)
    , c(
      standata$n_reference
      , standata$n_beta
    )
  )

  expect_equal(
    dim(standata$Z_re_reference)
    , c(
      standata$n_reference
      , standata$n_re
    )
  )


  # Random-effect blocks -----------------------------------------------------

  expect_equal(
    as.integer(standata$n_re_per_param)
    , unname(formula_frame$n_re_per_param)
  )

  expect_equal(
    as.integer(standata$first_re_per_param)
    , cumsum(
      c(
        1L
        , head(
          unname(formula_frame$n_re_per_param)
          , -1L
        )
      )
    )
  )


  # Reference-grid semantics -------------------------------------------------

  expect_equal(
    names(formula_frame$reference_grid)
    , c(
      "condition"
      , "trial_c"
    )
  )

  expect_equal(
    formula_frame$reference_grid$trial_c
    , rep(
      mean(data$trial_c)
      , formula_frame$n_reference
    )
  )

  expect_equal(
    formula_frame$reference_grid$condition
    , factor(
      c(
        "control"
        , "experimental"
      )
      , levels = levels(data$condition)
    )
  )


  expect_equal(
    standata$do_lm
    , 0L
  )

  expect_equal(
    c(
      standata$n_lm_alpha
      , standata$n_lm_beta
      , standata$n_lm_re
    )
    , c(0L, 0L, 0L)
  )

  expect_equal(
    dim(standata$X_lm_alpha)
    , c(standata$n_trials, 0L)
  )

  expect_equal(
    dim(standata$X_lm_beta)
    , c(standata$n_trials, 0L)
  )

  expect_equal(
    dim(standata$Z_lm_re)
    , c(standata$n_trials, 0L)
  )

})

test_that("make_trial_standata supports reference grids without random effects", {

  eqn_file <- tempfile(fileext = ".eqn")

  writeLines(
    c(
      "# Diagnostic MPT"
      , "T A D"
      , "T B (1-D)"
    )
    , con = eqn_file
  )

  model_frame <- TreeStan:::mpt_frame(
    eqn_file
  )

  data <- data.frame(
    condition = factor(
      rep(c("control", "experimental"), each = 3L)
    )
    , category = rep(c("A", "B"), 3L)
  )

  formula_frame <- parse_mpt_formula(
    ~ condition
    , model_frame = model_frame
  ) |>
    compile_trial_formula(
      data = data
    )

  standata <- make_trial_standata(
    model_frame = model_frame
    , formula_frame = formula_frame
    , data = data
    , response = "category"
  )

  expect_equal(
    standata$n_re
    , 0L
  )

  expect_equal(
    dim(standata$Z_re_reference)
    , c(
      standata$n_reference
      , 0L
    )
  )

  expect_equal(
    dim(standata$X_beta_reference)
    , c(
      standata$n_reference
      , standata$n_beta
    )
  )
})
