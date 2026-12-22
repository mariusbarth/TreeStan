

#' @keywords internal

parse_eqn <- function(eqn_file) {

  df <- read.table(
    file = eqn_file
    , skip = 1L
    , stringsAsFactors = FALSE
    , row.names = NULL
    , col.names = c("tree", "category", "equation")
    , header = FALSE
  ) |>
    lapply(FUN = as.character) |>
    lapply(FUN = gsub, pattern = "[ \t\r\n]", replacement = "") |>
    list2DF()

  # Sorting and indexing of categories and trees ----

  df$tree_idx <- as.integer(factor(df$tree, levels = unique(df$tree)))
  df$category_idx <- as.integer(factor(df$category, levels = unique(df$category)))


  # Sort by tree and category
  df <- df[order(df$tree_idx, df$category_idx), , drop = FALSE]
  rownames(df) <- NULL

  # Re-create category_idx
  df$category_idx <- as.integer(factor(df$category, levels = unique(df$category)))


  # Create abstract tree representation of equations ----
  terms <- strsplit(df$equation, split = "*", fixed = TRUE)

  abstract_tree <- lapply(
    X = terms
    , FUN = function(x) {
      is_complement <- grepl(pattern = "^\\(1-(.+)\\)$", fixed = F, x)

      x[is_complement] <- sub(
        pattern = "^\\(1-(.+)\\)$"
        , replacement = "\\1"
        , x = x[is_complement]
      )

      list(
        a = x[!is_complement]
        , b = x[is_complement]
      )
    }
  )

  # This somewhat complex code preserves ordering of parameters
  parameter_names <- unique(
    unlist(
      Map(
        f = c
        , lapply(abstract_tree, FUN = `[[`, "a")
        , lapply(abstract_tree, FUN = `[[`, "b")
      )
      , use.names = FALSE
    )
  )

  # Detect numerical constants ----
  numerical_values <- suppressWarnings(as.numeric(parameter_names))
  is_numerical <- !is.na(numerical_values)

  if(any(numerical_values[is_numerical] > 1 | numerical_values[is_numerical] < 0)) {
    stop("Found numerical constants in model equations that exceed the unit interval.", call. = FALSE)
  }

  constants <- numerical_values[is_numerical]
  names(constants) <- parameter_names[is_numerical]

  # Return ----
  structure(
    list(
      df = df
      , a = lapply(abstract_tree, FUN = `[[`, "a")
      , b = lapply(abstract_tree, FUN = `[[`, "b")
      , constants = constants
    )
    , class = "parsed_eqn"
  )
}




#' Apply restrictions to parsed MPT equations
#'
#' @param x Parsed MPT equations.
#' @param restrictions A list of equality or constant restrictions.
#' @param ... Additional arguments passed to methods.
#' @param verbose Print the updated parameter mapping.
#' @return Parsed MPT equations with restrictions applied.
#' @template api-status
#' @keywords internal
add_restrictions <- function(x, restrictions = NULL, ...) {
  UseMethod("add_restrictions", x)
}




# Apply parameter restrictions to abstract MPT
#
# Equality restrictions are applied by renaming terms.
# Numerical constants are simply recorded.

#' @method add_restrictions parsed_eqn
#' @rdname add_restrictions
#' @export

add_restrictions.parsed_eqn <- function(x, restrictions = NULL, verbose = FALSE, ...) {

  if(!length(restrictions)) return(x)
  verbose <- isTRUE(verbose)

  for (i in seq_along(restrictions)) {

    current_parameter_names <- unique(unlist(x[c("a", "b")], recursive = TRUE, use.names = FALSE))
    p_new <- names(restrictions[i])


    if(is.character(restrictions[[i]])) { # equality constraints

      p_old <- trimws(unlist(strsplit(unname(restrictions[[i]]), split = "=", fixed = TRUE)))

      if(is.null(p_new) || !nzchar(p_new)) p_new <- p_old[[1L]] # default to first parameter's name if no new name is specified

      not_in_eqn <- setdiff(p_old, current_parameter_names)

      if(length(not_in_eqn)) {
        stop(
          "Parameter"
          , if(length(not_in_eqn) > 1L) "s " else " "
          , paste(encodeString(not_in_eqn, quote = "'"), collapse = ", ")
          , " (used in restrictions) not found in model equations (i.e., .eqn file)."
          , call. = FALSE
        )
      }

      # Rename parameters directly in abstract tree representation
      x$a <- lapply(
        x$a
        , FUN = function(y) {
          y[y %in% p_old] <- p_new
          y
        }
      )

      x$b <- lapply(
        x$b
        , FUN = function(y) {
          y[y %in% p_old] <- p_new
          y
        }
      )

    } else { # Fixations
      if(is.null(p_new) || !nzchar(p_new)) stop("No parameter name specified for constant parameter.")

      not_in_eqn <- setdiff(p_new, current_parameter_names)

      if(length(not_in_eqn)) {
        stop(
          "Parameter "
          , paste(encodeString(not_in_eqn, quote = "'"), collapse = ", ")
          , " (used in restrictions) not found in model equations (i.e., .eqn file)."
          , call. = FALSE
        )
      }

      value <- as.numeric(restrictions[[i]])
      if(length(value) != 1L || is.na(value) || value < 0 || value > 1) {
        stop("Constant parameter values must be a single numeric between 0 and 1.")
      }

      if(verbose) message("Setting parameter ", encodeString(p_new, quote = "'"), " to a constant value of ", value, ".")
      x$constants[p_new] <- value
    }
  }
  x
}


compile_mpt <- function(x) {

  parameter_names <- unique(unlist(x[c("a", "b")], recursive = TRUE, use.names = FALSE))
  n_params <- length(parameter_names)

  tree_names <- unique(x$df$tree)
  n_trees <- length(tree_names)

  category_names <- unique(x$df$category)
  n_cats <- length(category_names)
  n_branches <- nrow(x$df)


  # branch x parameter exponent matrices ----
  a <- lapply(
    parameter_names
    , FUN = function(p){
      vapply(x$a, FUN = function(a, p) {sum(a == p)}, FUN.VALUE = integer(1L), p = p)
    }
  ) |>
    unlist(use.names = FALSE) |>
    matrix(nrow = n_branches, ncol = n_params, dimnames = list(branch = NULL, theta = parameter_names))

  b <-lapply(parameter_names, function(p){
    vapply(x$b, FUN = function(b, p) {sum(b == p)}, FUN.VALUE = integer(1L), p = p)
  }) |>
    unlist(use.names = FALSE) |>
    matrix(nrow = n_branches, ncol = n_params, dimnames = list(branch = NULL, theta = parameter_names))

  # Constants ----
  constants <- rep(NA_real_, n_params)
  names(constants) <- parameter_names

  if(length(x$constants)) {
    constants[names(x$constants)] <- x$constants
  }

  is_constant <- !is.na(constants)
  free_param_idx <- which(!is_constant)


  # Branch structure ----
  #
  # parse_eqn() guarantees that branches are already ordered by
  #
  # tree -> category -> branch

  branch_tree     <- x$df$tree_idx
  branch_category <- x$df$category_idx

  n_branches_per_cat <- tabulate(branch_category, nbins = n_cats)

  first_branch_per_cat <- cumsum(
    c(1L, n_branches_per_cat[-length(n_branches_per_cat)])
  )

  mc <- matrix(
    as.integer(branch_category == rep(seq_len(n_cats), each = n_branches))
    , nrow = n_branches
    , ncol = n_cats
    , dimnames = list(
      branch = NULL
      , category = category_names
    )
  )



  # Category -> tree --------------------------------------------------------
  #
  # Because every category occupies one contiguous block, the first occurrence
  # gives its tree.

  first_category_row <- match(
    seq_len(n_cats)
    , branch_category
  )

  category_tree <- branch_tree[
    first_category_row
  ]


  # Tree -> category ranges -------------------------------------------------

  n_cats_per_tree <- tabulate(category_tree, nbins = n_trees)

  first_cat_per_tree <- cumsum(
    c(1L, n_cats_per_tree[-length(n_cats_per_tree)])
  )


  # Trees as human-readable category lists ---------------------------------

  trees <- lapply(
    seq_len(n_trees)
    , FUN = function(tree_idx) {

      category_names[
        category_tree == tree_idx
      ]
    }
  )

  names(trees) <- tree_names


  # Sanity checks -----------------------------------------------------------

  stopifnot(
    all(diff(branch_tree) >= 0L)
    , all(diff(branch_category) >= 0L)
    , sum(n_branches_per_cat) == n_branches
    , sum(n_cats_per_tree) == n_cats
    , length(first_branch_per_cat) == n_cats
    , length(first_cat_per_tree) == n_trees
  )


  # Canonical compiled MPT --------------------------------------------------

  structure(
    list(
      # Dimensions
      n_trees      = n_trees
      , n_cats     = n_cats
      , n_branches = n_branches
      , n_params   = n_params

      # Names
      , tree_names      = tree_names
      , category_names  = category_names
      , parameter_names = parameter_names

      # Human-readable tree structure
      , trees = trees

      # Branch equations
      , a = a
      , b = b
      , c = mc

      # Parameters
      , constants      = constants
      , is_constant    = is_constant
      , free_param_idx = as.integer(free_param_idx)

      # Branch membership
      , branch_tree     = branch_tree
      , branch_category = branch_category

      # Category membership
      , category_tree = category_tree

      # Contiguous category -> branch ranges
      , first_branch_per_cat = first_branch_per_cat
      , n_branches_per_cat   = n_branches_per_cat

      # Contiguous tree -> category ranges
      , first_cat_per_tree = first_cat_per_tree
      , n_cats_per_tree    = n_cats_per_tree
    )
    , class = "compiled_mpt"
  )
}





# ------------------------------------------------------------------------------
# Build model matrices from eqn file and data

mpt_frame <-function(
  eqn_file
  , restrictions = NULL
  , verbose = FALSE
) {

  parse_eqn(eqn_file) |>
    add_restrictions(restrictions = restrictions, verbose = verbose) |>
    compile_mpt()
}




