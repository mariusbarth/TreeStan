
test_that("compile_trial_formula compiles parameter-specific mixed formulas", {

  # Diagnostic MPT -----------------------------------------------------------

  eqn_file <- tempfile(
    fileext = ".eqn"
  )

  writeLines(
    c(
      "# Diagnostic MPT"
      , "T A D*d"
      , "T A D*(1-d)"
      , "T B (1-D)*g"
      , "T C (1-D)*(1-g)"
    )
    , con = eqn_file
  )

  model_frame <- TreeStan:::mpt_frame(
    eqn_file
  )

  expect_equal(
    model_frame$parameter_names
    , c("D", "d", "g")
  )


  # Trial-level data ---------------------------------------------------------

  data <- data.frame(
    subject = factor(
      rep(
        c("s2", "s1", "s3")
        , each = 2L
      )
      , levels = c("s2", "s1", "s3")
    )
    , condition = factor(
      rep(
        c("control", "experimental")
        , times = 3L
      )
    )
    , trial_c = c(
      -.5, .5
      , -.3, .3
      , -.8, .8
    )
  )

  contrasts(data$condition) <- contr.sum(2L)


  # Formula pipeline ---------------------------------------------------------

  formula_frame <- TreeStan:::parse_mpt_formula(
    formula = list(
      ~ condition + (1 | subject)
      , d ~ condition * trial_c + (1 + trial_c | subject)
    )
    , model_frame = model_frame
  )

  out <- TreeStan:::compile_trial_formula(
    formula_frame
    , data = data
  )


  # Object structure ---------------------------------------------------------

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
    , c("D", "d", "g")
  )

  expect_equal(
    out$parameter_idx
    , model_frame$free_param_idx
  )


  # Fixed effects ------------------------------------------------------------

  X_default <- stats::model.matrix(
    ~ condition
    , data = data
  )

  X_d <- stats::model.matrix(
    ~ condition * trial_c
    , data = data
  )

  X_beta_expected <- cbind(
    X_default
    , X_d
    , X_default
  )

  expect_equal(
    unname(out$X_beta)
    , unname(X_beta_expected)
  )

  expect_equal(
    out$n_beta_per_param
    , c(D = 2L, d = 4L, g = 2L)
  )

  expect_equal(
    out$n_beta
    , 8L
  )

  expect_equal(
    out$beta_param
    , c(1L, 1L, 2L, 2L, 2L, 2L, 3L, 3L)
  )

  expect_equal(
    out$beta_terms
    , c(
      "(Intercept)"
      , "condition1"

      , "(Intercept)"
      , "condition1"
      , "trial_c"
      , "condition1:trial_c"

      , "(Intercept)"
      , "condition1"
    )
  )

  expect_equal(
    out$beta_names
    , c(
      "D:::(Intercept)"
      , "D:::condition1"

      , "d:::(Intercept)"
      , "d:::condition1"
      , "d:::trial_c"
      , "d:::condition1:trial_c"

      , "g:::(Intercept)"
      , "g:::condition1"
    )
  )

  expect_false(
    any(
      grepl(":::", out$beta_terms, fixed = TRUE)
    )
  )

  expect_identical(
    out$fixed_contrasts$D
    , attr(X_default, "contrasts")
  )

  expect_identical(
    out$fixed_contrasts$d
    , attr(X_d, "contrasts")
  )

  expect_equal(
    out$fixed_xlevels$D$condition
    , levels(data$condition)
  )

  expect_equal(
    attr(out$fixed_terms$d, "term.labels")
    , c("condition", "trial_c", "condition:trial_c")
  )


  # Random effects -----------------------------------------------------------

  Z_default <- stats::model.matrix(
    ~ 1
    , data = data
  )

  Z_d <- stats::model.matrix(
    ~ 1 + trial_c
    , data = data
  )

  Z_re_expected <- cbind(
    Z_default
    , Z_d
    , Z_default
  )

  expect_equal(
    unname(out$Z_re)
    , unname(Z_re_expected)
  )

  expect_equal(
    out$n_re_per_param
    , c(D = 1L, d = 2L, g = 1L)
  )

  expect_equal(
    out$n_re
    , 4L
  )

  expect_equal(
    out$re_param
    , c(1L, 2L, 2L, 3L)
  )

  expect_equal(
    out$re_terms
    , c(
      "(Intercept)"
      , "(Intercept)"
      , "trial_c"
      , "(Intercept)"
    )
  )

  expect_equal(
    out$re_names
    , c(
      "D:::(Intercept)"
      , "d:::(Intercept)"
      , "d:::trial_c"
      , "g:::(Intercept)"
    )
  )

  expect_false(
    any(
      grepl(":::", out$re_terms, fixed = TRUE)
    )
  )

  expect_equal(
    attr(out$random_terms$d, "term.labels")
    , "trial_c"
  )

  expect_identical(
    out$random_contrasts$d
    , attr(Z_d, "contrasts")
  )


  # Grouping -----------------------------------------------------------------

  expect_equal(
    out$group_name
    , "subject"
  )

  expect_equal(
    out$n_groups
    , 3L
  )

  expect_equal(
    out$group_levels
    , c("s2", "s1", "s3")
  )

  expect_equal(
    out$group
    , c(1L, 1L, 2L, 2L, 3L, 3L)
  )


  # Parameter-specific override semantics -----------------------------------

  expect_equal(
    attr(out$fixed_terms$D, "term.labels")
    , "condition"
  )

  expect_equal(
    attr(out$fixed_terms$g, "term.labels")
    , "condition"
  )

  expect_equal(
    attr(out$fixed_terms$d, "term.labels")
    , c("condition", "trial_c", "condition:trial_c")
  )

  expect_identical(
    attr(out$random_terms$D, "term.labels")
    , character(0L)
  )

  expect_equal(
    attr(out$random_terms$d, "term.labels")
    , "trial_c"
  )
})
