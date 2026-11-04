
make_test_mpt <- function(
    restrictions = NULL
) {

  eqn_file <- tempfile(fileext = ".eqn")

  writeLines(
    c(
      "# Diagnostic MPT"
      , "T A D*d"
      , "T A D*(1-d)"
      , "T B (1-D)*a"
      , "T C (1-D)*(1-a)"
    )
    , con = eqn_file
  )

  TreeStan:::mpt_frame(
    eqn_file
    , restrictions = restrictions
  )
}


test_that("compile_lm_formula compiles mixed outcome models with theta terms", {

  model_frame <- make_test_mpt()

  data <- data.frame(
    subject = factor(rep(c("s1", "s2", "s3"), each = 2L))
    , condition = factor(rep(c("control", "experimental"), 3L))
    , y = c(-.8, -.2, -.3, .4, .2, 1)
  )

  contrasts(data$condition) <- contr.sum(2L)

  out <- TreeStan:::compile_lm_formula(
    y ~ condition * theta(d) +
      theta(a, center = FALSE) +
      (1 + condition + theta(d) | subject)
    , data = data
    , model_frame = model_frame
  )


  # Basic structure ----------------------------------------------------------

  expect_s3_class(out, "compiled_lm_formula")

  expect_equal(out$n_obs, nrow(data))
  expect_equal(out$y, data$y)

  expect_equal(out$n_lm_alpha, 2L)
  expect_equal(out$n_lm_beta, 3L)
  expect_equal(out$n_lm_re, 3L)
  expect_equal(out$n_lm_groups, 3L)


  # Ordinary fixed effects ---------------------------------------------------

  X_condition <- stats::model.matrix(
    ~ condition
    , data = data
  )

  expect_equivalent(
    unname(out$X_lm_alpha)
    , unname(X_condition)
  )

  expect_equal(
    out$lm_alpha_names
    , c(
      "(Intercept)"
      , "condition1"
    )
  )


  # Fixed effects involving theta() -----------------------------------------

  expect_equal(
    out$lm_beta_names
    , c(
      "theta(d)"
      , "theta(a, center = FALSE)"
      , "condition1:theta(d)"
    )
  )

  expect_equal(
    unname(out$X_lm_beta)
    , unname(
      cbind(
        rep.int(1, nrow(data))
        , rep.int(1, nrow(data))
        , X_condition[, "condition1"]
      )
    )
  )


  # theta() mapping ----------------------------------------------------------

  theta_centered_expected <- matrix(
    c(
      0L, 1L, 0L
      , 0L, 0L, 0L
      , 0L, 1L, 0L
    )
    , nrow = 3L
    , byrow = TRUE
    , dimnames = list(
      out$lm_beta_names
      , c("D", "d", "a")
    )
  )

  theta_raw_expected <- matrix(
    c(
      0L, 0L, 0L
      , 0L, 0L, 1L
      , 0L, 0L, 0L
    )
    , nrow = 3L
    , byrow = TRUE
    , dimnames = list(
      out$lm_beta_names
      , c("D", "d", "a")
    )
  )

  expect_equal(
    out$theta_centered_lm
    , theta_centered_expected
  )

  expect_equal(
    out$theta_raw_lm
    , theta_raw_expected
  )


  # Random-effects design ----------------------------------------------------

  Z_condition <- stats::model.matrix(
    ~ condition
    , data = data
  )

  Z_expected <- cbind(
    Z_condition
    , theta.d = 1
  )

  expect_equivalent(
    unname(out$Z_lm_re)
    , unname(Z_expected)
  )

  expect_equal(
    out$lm_re_terms
    , c(
      "(Intercept)"
      , "condition1"
      , "theta(d)"
    )
  )


  # theta() mapping in random effects ----------------------------------------

  theta_centered_re_expected <- matrix(
    c(
      0L, 0L, 0L
      , 0L, 0L, 0L
      , 0L, 1L, 0L
    )
    , nrow = 3L
    , byrow = TRUE
    , dimnames = list(
      out$lm_re_terms
      , c("D", "d", "a")
    )
  )

  expect_equal(
    out$theta_centered_lm_re
    , theta_centered_re_expected
  )

  expect_equal(
    out$theta_raw_lm_re
    , matrix(
      0L
      , nrow = 3L
      , ncol = 3L
      , dimnames = dimnames(theta_centered_re_expected)
    )
  )


  # Grouping -----------------------------------------------------------------

  expect_equal(out$lm_group_name, "subject")

  expect_equal(
    out$lm_group_levels
    , c("s1", "s2", "s3")
  )

  expect_equal(
    out$lm_group
    , c(
      1L, 1L
      , 2L, 2L
      , 3L, 3L
    )
  )


  # Retained formula metadata ------------------------------------------------

  expect_equal(
    attr(out$terms, "term.labels")
    , c(
      "condition"
      , "..treestan_theta_1"
      , "..treestan_theta_2"
      , "condition:..treestan_theta_1"
    )
  )

  expect_equal(
    attr(out$random_terms, "term.labels")
    , c(
      "condition"
      , "..treestan_theta_1"
    )
  )

  expect_equal(
    out$xlevels$condition
    , levels(data$condition)
  )

  expect_identical(
    out$contrasts
    , attr(X_condition, "contrasts")
  )

  expect_identical(
    out$random_contrasts
    , attr(Z_condition, "contrasts")
  )


  # theta() metadata ---------------------------------------------------------

  expect_equal(
    vapply(
      out$theta_spec
      , FUN = `[[`
      , FUN.VALUE = character(1L)
      , "parameter"
      , USE.NAMES = FALSE
    )
    , c("d", "a")
  )

  expect_equal(
    vapply(
      out$theta_spec
      , FUN = `[[`
      , FUN.VALUE = logical(1L)
      , USE.NAMES = FALSE
      , "center"
    )
    , c(TRUE, FALSE)
  )


  # Reference metadata -------------------------------------------------------

  expect_equal(
    out$predictor_names
    , "condition"
  )

  expect_equal(
    out$random_predictor_names
    , "condition"
  )

  expect_equal(
    levels(out$reference_grid$condition)
    , levels(data$condition)
  )
})


test_that("compile_lm_formula supports outcome models without random effects", {

  model_frame <- make_test_mpt()

  data <- data.frame(
    x = seq(-1, 1, length.out = 6L)
    , y = seq(-.5, .5, length.out = 6L)
  )

  out <- TreeStan:::compile_lm_formula(
    y ~ x + theta(d) * theta(a)
    , data = data
    , model_frame = model_frame
  )

  expect_equal(out$n_lm_re, 0L)
  expect_equal(out$n_lm_groups, 1L)

  expect_equal(
    dim(out$Z_lm_re)
    , c(nrow(data), 0L)
  )

  expect_length(out$lm_re_terms, 0L)
  expect_null(out$lm_group_name)
  expect_equal(out$lm_group, rep.int(1L, nrow(data)))

  expect_equal(
    out$lm_beta_names
    , c(
      "theta(d)"
      , "theta(a)"
      , "theta(d):theta(a)"
    )
  )

  expect_equal(
    out$theta_centered_lm[
      "theta(d):theta(a)"
      ,
    ]
    , c(D = 0L, d = 1L, a = 1L)
  )
})


test_that("compile_lm_formula validates unsupported theta and random effects", {

  data <- data.frame(
    subject = factor(rep(1:3, each = 2L))
    , x = rep(c(-.5, .5), 3L)
    , y = rnorm(6L)
  )


  # Constant MPT parameters cannot enter via theta() -------------------------

  model_frame <- make_test_mpt(
    restrictions = list(a = .5)
  )

  expect_error(
    TreeStan:::compile_lm_formula(
      y ~ theta(a)
      , data = data
      , model_frame = model_frame
    )
    , regexp = "Unknown or constant MPT parameter"
  )


  # Multiple LM random-effect terms are not supported yet -------------------

  model_frame <- make_test_mpt()

  expect_error(
    TreeStan:::compile_lm_formula(
      y ~ theta(d) +
        (1 | subject) +
        (0 + x | subject)
      , data = data
      , model_frame = model_frame
    )
    , regexp = "Only one random-effects term"
  )


  # Constructed grouping factors are not supported yet ----------------------

  data$item <- factor(rep(1:2, 3L))

  expect_error(
    TreeStan:::compile_lm_formula(
      y ~ theta(d) + (1 | subject:item)
      , data = data
      , model_frame = model_frame
    )
    , regexp = "single, simple grouping variable"
  )
})
