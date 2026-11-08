#' Graphical Posterior Predictive Checks of Category Counts
#'
#' Compare observed category-count standard deviations and correlations with
#' posterior predictive replications from [fit_mpt()]. All categories are kept,
#' including the redundant last category of every tree.
#'
#' @param object A fitted `treestanfit` model.
#' @param ndraws Maximum number of posterior draws to use. Defaults to 1000.
#' @param seed Optional random seed for reproducible replicated counts. When
#'   supplied, the caller's random-number state is restored on exit.
#' @param ... Further arguments. For `plot()`, graphical arguments passed to
#'   [graphics::boxplot()] for `"sd"`, or [graphics::plot.default()] for
#'   `"correlations"`.
#' @return `adequacy()` returns a `treestan_adequacy` list containing `observed`
#'   and `replicated` statistics (`sd` and `correlations`), and category labels.
#'   Replicated SDs are a draws-by-categories matrix; replicated correlations
#'   are a draws-by-categories-by-categories array. The plot method returns
#'   the object invisibly and draws on the current graphics device.
#' @details
#' Statistics are computed across subjects for subject-level models. They
#' describe absolute counts, so differences in numbers of trials contribute to both
#' statistics. SDs use the sample denominator (number of units minus one).
#'
#' Category probabilities are reconstructed from saved subject-specific `theta`
#' draws and the fitted MPT equations. A new product-multinomial replication is
#' sampled for each selected draw, preserving each subject's observed total
#' for each tree. These are new posterior predictive samples, not the exact
#' earlier replications used for T1/T2. Existing subject-level fits can be used
#' without refitting. At least two subjects and saved `theta` draws are required.
#' Trial-level models are not supported. If fewer than `ndraws` posterior draws
#' are available, all are used; otherwise draws are selected at evenly spaced
#' indices from the extracted, permuted draws.
#'
#' Correlation panels show regressions of standardized counts: the intercept
#' is zero and the slope equals the Pearson correlation. The blue line is the
#' posterior predictive mean correlation; shading is a pointwise equal-tailed
#' posterior predictive interval for the replicated lines. The red dashed line
#' is the observed correlation. These intervals describe replicated sample
#' correlations, rather than uncertainty in a population regression coefficient.
#' Only off-diagonal panels in the lower triangle are shown. Categories follow
#' their model order, grouped by tree, with extra space between trees.
#' Correlations involving zero-variance
#' categories are undefined, stored as `NA`, and omitted from summaries. Panels
#' with undefined observed correlations are labeled accordingly. SD boxplots
#' show replicated SDs with observed SDs overlaid as red triangles.
#'
#' @examples
#' \dontrun{
#' model |> adequacy() |> plot("correlations")
#' model |> adequacy() |> plot("sd")
#' checks <- adequacy(model)
#' plot(checks, "correlations", categories = c("A", "B", "C"), conf.int = .90)
#' plot(checks, "correlations", panel.spacing = .5, tree.spacing = .4)
#' }
#' @export
adequacy <- function(object, ...) {
  UseMethod("adequacy")
}

#' @rdname adequacy
#' @export
adequacy.treestanfit <- function(object, ndraws = 1000L, seed = NULL, ...) {
  data <- object@standata
  categories <- object@model_frame$category_names
  k <- length(categories)
  if(inherits(object@formula_frame, "compiled_trial_formula")) {
    stop("Adequacy plots currently support subject-level models only.", call. = FALSE)
  }
  counts <- as.matrix(data$y)
  if(nrow(counts) < 2L) {
    stop("Adequacy plots require at least two subjects.",
         call. = FALSE)
  }
  if(!is.numeric(ndraws) || length(ndraws) != 1L || !is.finite(ndraws) ||
     ndraws < 1 || ndraws != floor(ndraws)) {
    stop("'ndraws' must be a positive integer.", call. = FALSE)
  }
  if(!is.null(seed)) {
    had_seed <- exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
    if(had_seed) old_seed <- get(".Random.seed", envir = .GlobalEnv)
    on.exit({
      if(had_seed) assign(".Random.seed", old_seed, envir = .GlobalEnv)
      else if(exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
        rm(".Random.seed", envir = .GlobalEnv)
    }, add = TRUE)
    set.seed(seed)
  }
  theta <- adequacy_theta_draws(object)
  n <- dim(theta)[1L]
  idx <- unique(as.integer(seq(1L, n, length.out = min(ndraws, n))))
  covariances <- array(NA_real_, c(length(idx), k, k))
  trees <- lapply(seq_along(data$first_cat_per_tree), function(t) {
    seq.int(data$first_cat_per_tree[t], length.out = data$n_cats_per_tree[t])
  })
  totals <- lapply(trees, function(cats) rowSums(counts[, cats, drop = FALSE]))
  for(i in seq_along(idx)) {
    probabilities <- adequacy_category_probabilities(
      matrix(theta[idx[i], , ], nrow = nrow(counts)), object@model_frame
    )
    replicated <- matrix(0, nrow(counts), k)
    for(t in seq_along(trees)) {
      cats <- trees[[t]]
      for(s in seq_len(nrow(counts))) {
        replicated[s, cats] <- stats::rmultinom(
          1L, size = totals[[t]][s], prob = probabilities[s, cats]
        )[, 1L]
      }
    }
    covariances[i, , ] <- stats::cov(replicated)
  }
  category_count_adequacy(counts, covariances, categories,
                          object@model_frame$category_tree)
}

# Kept separate so extraction errors do not mask errors in the statistics.
adequacy_theta_draws <- function(object) {
  if(!"theta" %in% object@sim$pars_oi) {
    stop("Saved subject-specific 'theta' draws are required for adequacy plots.",
         call. = FALSE)
  }
  rstan::extract(object, pars = "theta")$theta
}

adequacy_category_probabilities <- function(theta, model_frame) {
  branches <- matrix(1, nrow(theta), nrow(model_frame$a))
  for(p in seq_len(ncol(theta))) {
    branches <- branches * outer(theta[, p], model_frame$a[, p], `^`) *
      outer(1 - theta[, p], model_frame$b[, p], `^`)
  }
  branches %*% model_frame$c
}

category_count_adequacy <- function(counts, covariances, categories,
                                     category_tree = rep(1L, length(categories))) {
  k <- length(categories)
  if(length(dim(covariances)) != 3L ||
     !identical(as.integer(dim(covariances)[2:3]), c(k, k)) ||
     dim(covariances)[1L] < 1L) {
    stop("Expected posterior covariance draws for every category.", call. = FALSE)
  }
  observed_cov <- stats::cov(counts)
  observed_sd <- sqrt(diag(observed_cov))
  observed_cor <- observed_cov / outer(observed_sd, observed_sd)
  observed_cor[!is.finite(observed_cor)] <- NA_real_
  n <- dim(covariances)[1L]
  replicated_sd <- matrix(NA_real_, n, k, dimnames = list(NULL, categories))
  replicated_cor <- array(NA_real_, c(n, k, k),
                          dimnames = list(NULL, categories, categories))
  for(d in seq_len(n)) {
    covariance <- matrix(covariances[d, , ], k, k)
    sds <- sqrt(pmax(0, diag(covariance)))
    correlations <- covariance / outer(sds, sds)
    correlations[!is.finite(correlations)] <- NA_real_
    replicated_sd[d, ] <- sds
    replicated_cor[d, , ] <- pmax(-1, pmin(1, correlations))
  }
  names(observed_sd) <- categories
  dimnames(observed_cor) <- list(categories, categories)
  structure(list(
    categories = categories,
    category_tree = stats::setNames(category_tree, categories),
    observed = list(sd = observed_sd, correlations = observed_cor),
    replicated = list(sd = replicated_sd, correlations = replicated_cor)
  ), class = "treestan_adequacy")
}

#' @rdname adequacy
#' @param x An object returned by `adequacy()`.
#' @param type Plot type: `"correlations"` (default) or `"sd"`.
#' @param categories Category names to include. Defaults to all categories from
#'   all trees. Correlation panels follow the fitted model's category order,
#'   grouped by tree. At least two categories are required for correlations.
#' @param conf.int Probability covered by the correlation bands; default `.95`.
#' @param observed.col Color for the observed statistics.
#' @param replicated.col Color for replicated lines and SD boxplots.
#' @param panel.spacing Nonnegative multiplier for the margins between
#'   correlation panels. Defaults to `0` (no interior margins); larger values
#'   add space between panels. Overall margins and space for axis labels are
#'   independent of this setting. Ignored for `"sd"`.
#' @param tree.spacing Extra gap between trees in correlation plots, relative
#'   to a panel's layout cell size. Defaults to `.25`; `0` removes the extra
#'   gap. Must be a finite nonnegative number. Ignored for `"sd"`.
#' @export
plot.treestan_adequacy <- function(
    x, type = c("correlations", "sd"), categories = x$categories,
    conf.int = .95, observed.col = "firebrick", replicated.col = "steelblue",
    panel.spacing = 0, tree.spacing = .25, ...
) {
  type <- match.arg(type)
  if(!is.character(categories) || !length(categories) || anyNA(categories) ||
     anyDuplicated(categories) || !all(categories %in% x$categories)) {
    stop("'categories' must contain unique category names from the fitted model.",
         call. = FALSE)
  }
  if(!is.numeric(conf.int) || length(conf.int) != 1L ||
     !is.finite(conf.int) || conf.int <= 0 || conf.int >= 1) {
    stop("'conf.int' must be a number strictly between zero and one.", call. = FALSE)
  }
  if(type == "correlations") {
    for(argument in c("panel.spacing", "tree.spacing")) {
      value <- get(argument)
      if(!is.numeric(value) || length(value) != 1L ||
         !is.finite(value) || value < 0) {
        stop("'", argument, "' must be a finite nonnegative number.", call. = FALSE)
      }
    }
    categories <- x$categories[x$categories %in% categories]
    if(length(categories) < 2L) {
      stop("Correlation plots require at least two categories.", call. = FALSE)
    }
  }
  if(type == "sd") {
    args <- utils::modifyList(list(
      x = x$replicated$sd[, categories, drop = FALSE],
      col = replicated.col, ylab = "Category-count standard deviation",
      main = "Replicated SDs (boxes) and observed SDs (triangles)",
      ylim = range(c(0, x$replicated$sd[, categories], x$observed$sd[categories]),
                   finite = TRUE)
    ), list(...))
    do.call(graphics::boxplot, args)
    graphics::points(seq_along(categories), x$observed$sd[categories],
                     col = observed.col, pch = 17)
    return(invisible(x))
  }

  old_par <- graphics::par(c("mfrow", "mar", "oma", "cex", "mex"))
  on.exit(graphics::par(old_par), add = TRUE)
  k <- length(categories)
  tree <- if(is.null(x$category_tree)) rep(1L, k) else x$category_tree[categories]
  panel_layout <- adequacy_correlation_layout(tree, tree.spacing = tree.spacing)
  graphics::layout(panel_layout$matrix, widths = panel_layout$widths,
                   heights = panel_layout$heights)
  # Reserve axis-label space around the entire matrix, so changing interior
  # margins cannot move the outside edges or shrink the surrounding margins.
  graphics::par(oma = c(5.8, 5.8, 3.5, .5))
  grid <- seq(-2, 2, length.out = 101L)
  probs <- c((1 - conf.int) / 2, (1 + conf.int) / 2)
  for(i in seq.int(2L, k)) {
    for(j in seq_len(i - 1L)) {
      graphics::par(mar = c(
        if(i == k) 0 else 2.8 * panel.spacing,
        if(j == 1L) 0 else 2.8 * panel.spacing,
        if(i == 2L) 0 else .5 * panel.spacing,
        if(j == k - 1L) 0 else .5 * panel.spacing
      ))
      args <- utils::modifyList(list(
        x = grid, y = grid, type = "n", xlim = c(-2, 2), ylim = c(-2, 2),
        xlab = "", ylab = "", axes = FALSE
      ), list(...))
      do.call(graphics::plot, args)
      graphics::box()
      r <- x$replicated$correlations[, categories[i], categories[j]]
      r <- r[is.finite(r)]
      if(length(r)) {
        interval <- stats::quantile(r, probs = probs, names = FALSE)
        band <- outer(grid, interval)
        lower <- apply(band, 1L, min)
        upper <- apply(band, 1L, max)
        graphics::polygon(c(grid, rev(grid)), c(lower, rev(upper)),
                          col = grDevices::adjustcolor(replicated.col, .2),
                          border = NA)
        graphics::lines(grid, grid * mean(r), col = replicated.col, lwd = 2)
      } else {
        graphics::text(0, 1.5, "Replicated r undefined", cex = .65)
      }
      observed <- x$observed$correlations[categories[i], categories[j]]
      if(is.finite(observed)) {
        graphics::lines(grid, grid * observed, col = observed.col,
                        lty = 2, lwd = 2)
      } else {
        graphics::text(0, -1.5, "Observed r undefined", cex = .65)
      }
      if(i == k) graphics::axis(1, at = c(-2, 0, 2), cex.axis = .7, xpd = NA)
      if(j == 1L) graphics::axis(2, at = c(-2, 0, 2), cex.axis = .7, xpd = NA)
      if(i == k) graphics::mtext(categories[j], side = 1, line = 1.8, cex = .7,
                                xpd = NA)
      if(j == 1L) graphics::mtext(categories[i], side = 2, line = 1.8, cex = .7,
                                 xpd = NA)
    }
  }
  graphics::mtext("Standardized category counts", side = 1, outer = TRUE,
                  line = 3.8, xpd = NA)
  graphics::mtext("Standardized category counts", side = 2, outer = TRUE,
                  line = 3.8, xpd = NA)
  graphics::mtext(paste0("Replicated: solid + ", format(100 * conf.int),
                        "% band; observed: dashed"), side = 3,
                  outer = TRUE, line = 1.5, xpd = NA)
  invisible(x)
}

# Leave the diagonal and upper triangle empty. Spacer rows/columns separate
# trees independently on the two axes (whose first/last categories differ).
adequacy_correlation_layout <- function(category_tree, tree.spacing = .25) {
  k <- length(category_tree)
  positions <- function(tree) {
    seq_along(tree) + cumsum(c(0L, as.integer(tree[-1L] != tree[-length(tree)])))
  }
  rows <- positions(category_tree[-1L])
  cols <- positions(category_tree[-k])
  panels <- matrix(0L, max(rows), max(cols))
  panel <- 0L
  for(i in seq.int(2L, k)) {
    for(j in seq_len(i - 1L)) {
      panel <- panel + 1L
      panels[rows[i - 1L], cols[j]] <- panel
    }
  }
  widths <- rep(tree.spacing, ncol(panels))
  heights <- rep(tree.spacing, nrow(panels))
  widths[cols] <- 1
  heights[rows] <- 1
  list(matrix = panels, widths = widths, heights = heights)
}
