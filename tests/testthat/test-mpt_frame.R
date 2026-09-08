

context("mpt_frame() compiles equations and restrictions correctly")


test_that("mpt_frame() compiles equations and restrictions correctly", {

  eqn_file <- tempfile(fileext = ".eqn")
  on.exit(unlink(eqn_file), add = TRUE)

  writeLines(
    c(
      "# Diagnostic MPT"
      , "T1 A D1*d1"
      , "T2 C D2*0.5"
      , "T1 B D1*(1-d1)"
      , "T3 E 1"
      , "T2 D (1-D2)*g"
      , "T1 A (1-D1)*a"
      , "T3 F 0"
      , "T2 C (1-D2)*(1-g)"
    )
    , con = eqn_file
  )

  x <- TreeStan:::mpt_frame(
    eqn_file
    , restrictions = list(
      D = "D1=D2"
      , a = 0.25
    )
  )


  # Overall dimensions and ordering ----------------------------------------

  with(x, {
    expect_identical(n_trees   , 3L)
    expect_identical(n_cats    , 6L)
    expect_identical(n_branches, 8L)
    expect_identical(n_params  , 7L)
  })

  expect_identical(
    x$tree_names
    , c("T1", "T2", "T3")
  )

  expect_identical(
    x$category_names
    , c("A", "B", "C", "D", "E", "F")
  )

  expect_identical(
    x$branch_tree
    , c(1L, 1L, 1L, 2L, 2L, 2L, 3L, 3L)
  )

  expect_identical(
    x$branch_category
    , c(1L, 1L, 2L, 3L, 3L, 4L, 5L, 6L)
  )

  expect_identical(
    x$first_branch_per_cat
    , c(1L, 3L, 4L, 6L, 7L, 8L)
  )

  expect_identical(
    x$n_branches_per_cat
    , c(2L, 1L, 2L, 1L, 1L, 1L)
  )

  expect_identical(
    x$first_cat_per_tree
    , c(1L, 3L, 5L)
  )

  expect_identical(
    x$n_cats_per_tree
    , c(2L, 2L, 2L)
  )


  # Restrictions and constants ---------------------------------------------

  expect_identical(
    x$parameter_names
    , c("D", "d1", "a", "0.5", "g", "1", "0")
  )

  expect_identical(
    x$constants
    , c(
      D = NA_real_, d1 = NA_real_, a = .25, "0.5" = .5
      , g = NA_real_, "1" = 1, "0" = 0
    )
  )

  expect_identical(
    x$free_param_idx
    , c(1L, 2L, 5L)
  )


  # Complete A and B matrices ----------------------------------------------

  expect_identical(
    x$a
    , structure(
      c(
          1L, 0L, 1L, 1L, 0L, 0L, 0L
        , 0L, 1L, 0L, 0L, 0L, 0L, 0L
        , 0L, 0L, 0L, 1L, 0L, 0L, 0L
        , 0L, 0L, 0L, 0L, 0L, 0L, 1L
        , 0L, 0L, 0L, 0L, 0L, 0L, 0L
        , 0L, 0L, 1L, 0L, 0L, 0L, 0L
        , 0L, 0L, 0L, 0L, 1L, 0L, 0L
        , 0L, 0L, 0L, 0L, 0L, 0L, 1L
      )
      , dim = 8:7
      , dimnames = list(
        branch = NULL
        , theta = c("D", "d1", "a", "0.5", "g", "1", "0")
      )
    )
  )

  expect_identical(
    x$b
    , structure(
      c(
          0L, 1L, 0L, 0L, 1L, 1L, 0L
        , 0L, 0L, 0L, 1L, 0L, 0L, 0L
        , 0L, 0L, 0L, 0L, 0L, 0L, 0L
        , 0L, 0L, 0L, 0L, 0L, 0L, 0L
        , 0L, 0L, 0L, 0L, 0L, 0L, 0L
        , 0L, 1L, 0L, 0L, 0L, 0L, 0L
        , 0L, 0L, 0L, 0L, 0L, 0L, 0L
        , 0L, 0L, 0L, 0L, 0L, 0L, 0L
      )
      , dim = 8:7
      , dimnames = list(
        branch = NULL
        , theta = c("D", "d1", "a", "0.5", "g", "1", "0")
      )
    )
  )


  # C matrix invariants -----------------------------------------------------

  expect_identical(
    rowSums(x$c) # rowSums() coerces to numeric
    , rep(1, x$n_branches)
  )

  expect_identical(
    max.col(x$c, ties.method = "first")
    , x$branch_category
  )
})
