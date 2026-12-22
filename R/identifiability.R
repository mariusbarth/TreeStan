#' Check Local Identifiability of an MPT Model
#'
#' Evaluate the category-probability Jacobian at every saved posterior draw of
#' the population mean MPT probabilities, separately for each reference-grid row.
#'
#' @param x A `treestanfit` model fitted with [fit_mpt()]
#' @param tol Relative numerical rank tolerance, strictly between zero and one.
#'   Singular values greater than `tol` times the largest singular value count
#'   towards the rank.
#' @return A `treestan_identifiability` list with `summary` (one row per
#'   reference-grid row), `ranks` (an integer matrix, posterior draws by
#'   reference-grid rows), `reference_grid`, and `tol`. The summary contains
#'   `reference_row`, `n_free_params`, `max_possible_rank` (categories minus
#'   trees), `min_rank`, `max_rank`, and `proportion_full_rank`.
#' @details
#' The analytical Jacobian uses the probability scale and has one column per
#' free MPT parameter. Fixed parameters contribute to branch probabilities but
#' have no Jacobian columns. All categories of all trees are included. Numerical
#' ranks are bounded by the number of categories minus the number of trees.
#'
#' Full column rank at every evaluated draw supports local identifiability at
#' those population mean probabilities; it does not establish global
#' identifiability. Rank deficiency indicates a failure of this local rank
#' diagnostic, which depends on `tol`.
#'
#' Trial-level models and the latent-location parameterization
#' are currently unsupported. Warmup is excluded and chains are merged using
#' [rstan::extract()].
#' @examples
#' \dontrun{
#' diagnostic <- identifiability(x)
#' diagnostic$summary
#' diagnostic$ranks
#' }
#' @export
identifiability <- function(x, tol = 1e-8) {
  if(!inherits(x, "treestanfit")) {
    stop("'x' must be a treestanfit object.", call. = FALSE)
  }
  if(inherits(x@formula_frame, "compiled_trial_formula")) {
    stop("Identifiability checks currently support subject-level models only.", call. = FALSE)
  }
  if(!isTRUE(x@standata$mean_probability_parameterization == 1L)) {
    stop("Identifiability checks require parameterization = 'marginal_mean'.", call. = FALSE)
  }
  if(!is.numeric(tol) || length(tol) != 1L || !is.finite(tol) ||
     tol <= 0 || tol >= 1) {
    stop("'tol' must be a number strictly between zero and one.", call. = FALSE)
  }

  data <- x@standata
  free <- which(data$is_constant == 0L)
  n_free <- length(free)
  reference_grid <- x@formula_frame$reference_grid
  n_reference <- nrow(reference_grid)
  draws <- rstan::extract(x, pars = "reference_mean_probability")[[1L]]
  sizes <- dim(draws)
  if(length(sizes) != 3L || sizes[1L] < 1L ||
     sizes[2L] != n_reference || sizes[3L] != n_free ||
     any(!is.finite(draws)) || any(draws < 0 | draws > 1)) {
    stop("Expected finite population mean probability draws with dimensions draws by reference rows by free parameters.", call. = FALSE)
  }

  max_possible_rank <- ncol(data$branches_to_cats) - data$n_trees
  ranks <- matrix(0L, sizes[1L], n_reference)
  theta <- data$constants
  for(r in seq_len(n_reference)) {
    for(m in seq_len(sizes[1L])) {
      theta[free] <- draws[m, r, ]
      jacobian <- mpt_probability_jacobian(
        theta
        , data$theta_to_branch_a
        , data$theta_to_branch_b
        , data$branches_to_cats
        , free
      )
      if(n_free) {
        singular_values <- svd(jacobian, nu = 0L, nv = 0L)$d
        ranks[m, r] <- as.integer(min(
          max_possible_rank
          , sum(singular_values > tol * max(singular_values))
        ))
      }
    }
  }
  summary <- data.frame(
    reference_row = seq_len(n_reference)
    , n_free_params = rep(n_free, n_reference)
    , max_possible_rank = rep(max_possible_rank, n_reference)
    , min_rank = apply(ranks, 2L, min)
    , max_rank = apply(ranks, 2L, max)
    , proportion_full_rank = colMeans(ranks == n_free)
  )
  structure(
    list(summary = summary, ranks = ranks, reference_grid = reference_grid, tol = tol)
    , class = "treestan_identifiability"
  )
}

# Differentiate the polynomial directly, avoiding division by theta or 1-theta
# so that fixed and free probabilities at the boundaries remain well defined.
mpt_probability_jacobian <- function(
    theta
    , a
    , b
    , branches_to_cats
    , free = seq_along(theta)
) {

  factors <- matrix(1, nrow(a), ncol(a))
  for(p in seq_along(theta)) {
    factors[, p] <- theta[p]^a[, p] * (1 - theta[p])^b[, p]
  }

  derivatives <- matrix(0, nrow(a), length(free))
  for(i in seq_along(free)) {
    p <- free[i]
    positive <- a[, p] > 0
    negative <- b[, p] > 0
    derivative <- numeric(nrow(a))
    derivative[positive] <- a[positive, p] * theta[p]^(a[positive, p] - 1) * (1 - theta[p])^b[positive, p]
    derivative[negative] <- derivative[negative] - b[negative, p] * theta[p]^a[negative, p] * (1 - theta[p])^(b[negative, p] - 1)
    others <- setdiff(seq_along(theta), p)
    derivatives[, i] <- derivative * apply(factors[, others, drop = FALSE], 1L, prod)
  }
  jacobian <- crossprod(branches_to_cats, derivatives)
  colnames(jacobian) <- colnames(a)[free]
  jacobian
}

#' @rdname check_identifiability
#' @param x An object returned by `check_identifiability()`.
#' @param ... Further arguments passed to [print.data.frame()].
#' @export
print.treestan_identifiability <- function(x, ...) {
  print(cbind(x$reference_grid, x$summary), row.names = FALSE, ...)
  if(all(x$summary$proportion_full_rank == 1)) {
    cat("Model is locally identifiable at all evaluated posterior draws.\n")
  } else {
    cat("Full column rank was not found at all evaluated posterior draws.\n")
  }
  invisible(x)
}
