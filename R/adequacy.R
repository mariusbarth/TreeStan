#' Posterior Predictive Checks of Category Counts
#'
#' Compare observed category-count means, standard deviations, and correlations with
#' posterior predictive replications from [fit_mpt()].
#'
#' **These functions are not yet reviewed by a human.**
#'
#' @param object A fitted `treestanfit` model.
#' @param ndraws Maximum number of posterior draws to use. Defaults to 1000.
#' @param seed Optional random seed for reproducible replicated counts. When
#'   supplied, the caller's random-number state is restored on exit.
#' @param ... Further arguments. For `plot()`, arguments passed to
#'   [papaja::apa_violinplot()], such as `ylim`, `ylab`, or `args_violins`.
#' @return `adequacy()` returns a `treestan_adequacy` list containing `observed`
#'   and `replicated` statistics (`mean`, `sd`, and `correlations`), category
#'   labels, and tree names. Replicated means and SDs are draws-by-categories
#'   matrices; replicated correlations
#'   are a draws-by-categories-by-categories array. The plot method returns
#'   the object invisibly and draws on the current graphics device.
#'   `as.data.frame()` returns one row per replication and quantity, with columns
#'   `draw`, `quantity` (a factor with unique full category or pair names),
#'   `label` (a shortened display label), `group` (tree or tree pair), `observed`,
#'   `replicated`, and `type`. Undefined values remain `NA` in this table.
#' @details
#' Statistics are computed across subjects for subject-level models. They
#' describe absolute counts, so differences in numbers of trials contribute to all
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
#' All three plot types use the same data preparation as `as.data.frame()`.
#' Violins show posterior predictive distributions, black horizontal marks show
#' equal-tailed predictive intervals, and red triangles show observed statistics.
#' The intervals are quantiles of the replications, not confidence intervals for
#' their means. Draw IDs identify replications, not participants.
#' Correlations use exactly one entry per unordered category pair, excluding
#' the diagonal. Correlations involving zero-variance categories are undefined.
#' Only finite values enter densities and intervals; a density requires at least
#' two finite replications. Quantities without a density appear after the others,
#' retaining their observed points and labels. With no remaining pairs, an empty
#' plot is drawn. Display labels omit a shared tree prefix when possible; full
#' category names remain available in `quantity`.
#'
#' @examples
#' \dontrun{
#' model |> adequacy() |> plot("correlations")
#' model |> adequacy() |> plot("sd")
#' checks <- adequacy(model)
#' plot(checks, "mean", include_redundant = FALSE)
#' plot(checks, "correlations", conf.int = .90)
#' report_data <- as.data.frame(checks, type = "sd", include_redundant = FALSE)
#' }
#' @template api-status
#' @export
adequacy <- function(object, ...) {
  UseMethod("adequacy")
}

#' @rdname adequacy
#' @export
adequacy.treestanfit <- function(object, ndraws = 1000L, seed = NULL, ...) {
  data <- object@standata
  categories <- object@model_frame$category_names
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
  observed <- adequacy_count_statistics(counts, categories)
  replicated_counts <- adequacy_replicated_counts(object, ndraws = ndraws)
  replicated <- lapply(
    adequacy_count_statistics(replicated_counts, categories),
    function(x) {
      draws <- posterior::draws_of(x)
      dimnames(draws)[1L] <- list(NULL)
      draws
    }
  )
  structure(list(
    categories = categories,
    category_tree = stats::setNames(object@model_frame$category_tree, categories),
    tree_names = stats::setNames(object@model_frame$tree_names,
                                 seq_along(object@model_frame$tree_names)),
    observed = observed, replicated = replicated
  ), class = "treestan_adequacy")
}

# Interface for future extraction of saved counts: a subjects-by-categories rvar.
# For now, generate these counts from the saved process probabilities.
adequacy_replicated_counts <- function(object, ndraws) {
  data <- object@standata
  counts <- as.matrix(data$y)
  categories <- object@model_frame$category_names
  k <- length(categories)
  theta <- adequacy_theta_draws(object)
  n <- posterior::ndraws(theta)
  idx <- unique(as.integer(seq(1L, n, length.out = min(ndraws, n))))
  theta <- posterior::subset_draws(theta, draw = idx)
  probabilities <- posterior::draws_of(
    adequacy_category_probabilities(theta, object@model_frame)
  )
  replicated <- array(NA_real_, c(length(idx), nrow(counts), k),
                      dimnames = list(NULL, rownames(counts), categories))
  trees <- lapply(seq_along(data$first_cat_per_tree), function(t) {
    seq.int(data$first_cat_per_tree[t], length.out = data$n_cats_per_tree[t])
  })
  totals <- lapply(trees, function(cats) rowSums(counts[, cats, drop = FALSE]))
  for(i in seq_along(idx)) {
    y <- matrix(0, nrow(counts), k)
    for(t in seq_along(trees)) {
      cats <- trees[[t]]
      for(s in seq_len(nrow(counts))) {
        y[s, cats] <- stats::rmultinom(
          1L, size = totals[[t]][s], prob = probabilities[i, s, cats]
        )[, 1L]
      }
    }
    replicated[i, , ] <- y
  }
  posterior::rvar(replicated)
}

# Kept separate so extraction errors do not mask errors in the statistics.
adequacy_theta_draws <- function(object) {
  if(!"theta" %in% object@sim$pars_oi) {
    stop(
      "Saved subject-specific 'theta' draws are required for adequacy plots."
      , call. = FALSE
    )
  }
  stats::coef(object, pars = "theta")
}

adequacy_category_probabilities <- function(theta, model_frame) {
  # Saved theta draws are clamped strictly inside (0, 1) by the Stan model.
  log_branches <-
    posterior::`%**%`(log  ( theta), t(model_frame$a)) +
    posterior::`%**%`(log1p(-theta), t(model_frame$b))

  posterior::`%**%`(exp(log_branches), model_frame$c)
}

adequacy_count_statistics <- function(counts, categories) {
  random <- posterior::is_rvar(counts)
  if(!random) counts <- posterior::as_rvar(counts)
  dimnames(counts) <- list(rownames(counts), categories)

  means <- posterior::rvar_apply(counts, 2L, posterior::rvar_mean)
  sds <- sqrt(posterior::rvar_apply(counts, 2L, posterior::rvar_var))

  # Broadcast the category means and SDs along the subject dimension.
  mean_row <- means
  dim(mean_row) <- c(1L, ncol(counts))
  centered <- counts - mean_row
  covariance <- posterior::`%**%`(t(centered), centered) / (nrow(counts) - 1L)
  sd_row <- sds
  dim(sd_row) <- c(1L, ncol(counts))
  correlations <- covariance / posterior::`%**%`(t(sd_row), sd_row)
  correlations <- posterior::rvar_ifelse(
    posterior::rvar_is_finite(correlations), correlations, NA_real_
  )
  correlations <- posterior::rvar_ifelse(
    abs(correlations) > 1, sign(correlations), correlations
  )
  dimnames(correlations) <- list(categories, categories)
  statistics <- list(mean = means, sd = sds, correlations = correlations)
  # Observations are constants with one draw; keep their public numeric format.
  if(!random) statistics <- lapply(statistics, posterior::E)
  statistics
}

#' @rdname adequacy
#' @param x An object returned by `adequacy()`.
#' @param type Statistic to prepare or plot: `"correlations"` (default),
#'   `"sd"`, or `"mean"`.
#' @param categories Unique category names to include. Defaults to all categories.
#'   Selection preserves model order.
#' @param include_redundant Keep the last category of each tree? Defaults to
#'   `TRUE`. If `FALSE`, remove each tree's last category from the full model,
#'   even when `categories` selects a subset.
#' @param row.names Optional row names for the data frame.
#' @param optional Passed to [base::as.data.frame()].
#' @export
as.data.frame.treestan_adequacy <- function(
    x, row.names = NULL, optional = FALSE,
    type = c("correlations", "sd", "mean"), categories = x$categories,
    include_redundant = TRUE, ...
) {
  type <- match.arg(type)
  if(!is.character(categories) || !length(categories) || anyNA(categories) ||
     anyDuplicated(categories) || !all(categories %in% x$categories)) {
    stop("'categories' must contain unique category names from the fitted model.",
         call. = FALSE)
  }
  if(!is.logical(include_redundant) || length(include_redundant) != 1L ||
     is.na(include_redundant)) {
    stop("'include_redundant' must be TRUE or FALSE.", call. = FALSE)
  }
  if(is.null(x$replicated[[type]])) {
    stop("Replicated ", type, " unavailable; recompute adequacy() from the fit.",
         call. = FALSE)
  }
  metadata <- adequacy_category_labels(x)
  keep <- metadata$category %in% categories
  if(!include_redundant) {
    keep <- keep & duplicated(metadata$tree, fromLast = TRUE)
  }
  metadata <- metadata[keep, , drop = FALSE]
  categories <- metadata$category
  k <- length(categories)
  n <- dim(x$replicated[[type]])[1L]
  if(type == "correlations") {
    pairs <- which(lower.tri(matrix(0, k, k)), arr.ind = TRUE)
    pairs <- pairs[order(metadata$tree[pairs[, 1L]], metadata$tree[pairs[, 2L]],
                         pairs[, 1L], pairs[, 2L]), , drop = FALSE]
    pair_labels <- function(values) {
      paste(values[pairs[, 1L]], values[pairs[, 2L]], sep = " \u00d7 ")
    }
    quantities <- pair_labels(categories)
    labels <- pair_labels(metadata$label)
    groups <- pair_labels(metadata$group)
    indices <- cbind(match(categories[pairs[, 1L]], x$categories),
                     match(categories[pairs[, 2L]], x$categories))
    observed <- x$observed$correlations[indices]
    # Flatten only the category dimensions; the first dimension stays draws.
    columns <- indices[, 1L] + (indices[, 2L] - 1L) * length(x$categories)
    replicated <- matrix(x$replicated$correlations, nrow = n)[, columns, drop = FALSE]
  } else {
    quantities <- categories
    labels <- metadata$label
    groups <- metadata$group
    observed <- x$observed[[type]][categories]
    replicated <- x$replicated[[type]][, categories, drop = FALSE]
  }
  quantity <- rep(seq_along(quantities), each = n)
  as.data.frame(list(
    draw = rep(seq_len(n), times = length(quantities)),
    quantity = factor(quantity, levels = seq_along(quantities),
                      labels = make.unique(quantities)),
    label = labels[quantity], group = groups[quantity],
    observed = unname(observed[quantity]), replicated = as.vector(replicated),
    type = rep(type, length(quantity))
  ), row.names = row.names, optional = optional, stringsAsFactors = FALSE)
}

# Compute display labels before subsetting so they do not change with selection.
adequacy_category_labels <- function(x) {
  categories <- x$categories
  tree <- if(is.null(x$category_tree)) rep(1L, length(categories)) else
    unname(x$category_tree[categories])
  groups <- if(is.null(x$tree_names)) paste("Tree", tree) else
    unname(x$tree_names[as.character(tree)])
  labels <- categories
  for(t in unique(tree)) {
    i <- which(tree == t)
    prefix <- groups[i[1L]]
    if(!all(startsWith(categories[i], prefix))) {
      prefix <- if(length(i) > 1L) categories[i[1L]] else ""
      while(nzchar(prefix) && !all(startsWith(categories[i], prefix))) {
        prefix <- substr(prefix, 1L, nchar(prefix) - 1L)
      }
    }
    labels[i] <- substring(categories[i], nchar(prefix) + 1L)
  }
  labels[!nzchar(labels)] <- categories[!nzchar(labels)]
  data.frame(category = categories, tree = tree, label = labels,
             group = groups, stringsAsFactors = FALSE)
}

#' @rdname adequacy
#' @param conf.int Probability covered by the predictive intervals; default `.95`.
#' @param observed.col Color for the observed statistics.
#' @param replicated.col Color for replicated violins.
#' @param observed.cex Size of observed triangles.
#' @method plot treestan_adequacy
#' @rawNamespace export(plot.treestan_adequacy)
#' @export
plot.treestan_adequacy <- function(
    x, type = c("correlations", "sd", "mean"), categories = x$categories,
    conf.int = .95, observed.col = "firebrick", replicated.col = "steelblue",
    include_redundant = TRUE, observed.cex = 1.4, ...
) {
  type <- match.arg(type)
  if(!is.numeric(conf.int) || length(conf.int) != 1L ||
     !is.finite(conf.int) || conf.int <= 0 || conf.int >= 1) {
    stop("'conf.int' must be a number strictly between zero and one.", call. = FALSE)
  }
  d <- as.data.frame(x, type = type, categories = categories,
                     include_redundant = include_redundant)
  if(!nrow(d)) {
    graphics::plot.new()
    graphics::text(.5, .5, if(type == "correlations")
      "No category pairs remain after category selection." else
      "No categories remain after category selection.")
    return(invisible(x))
  }
  quantities <- d[!duplicated(d$quantity), , drop = FALSE]
  values <- lapply(split(d$replicated, d$quantity), function(z) z[is.finite(z)])
  drawable <- lengths(values) >= 2L
  varying <- vapply(values, function(z) {
    length(z) > 1L && !isTRUE(all.equal(min(z), max(z)))
  }, logical(1))
  # Roundoff in an otherwise constant statistic can produce a near-zero
  # bandwidth and squeeze every other violin under papaja's shared scaling.
  # Collapse it only for density estimation; quantiles retain the original draws.
  density_values <- Map(function(z, varies) {
    if(length(z) && !varies) z[] <- mean(z)
    z
  }, values, varying)
  n <- nrow(quantities)
  # papaja drops unused factor levels. Keep observations without densities in
  # their own slots after the violins, rather than silently dropping them.
  display_order <- c(which(drawable), which(!drawable))
  positions <- numeric(n)
  positions[display_order] <- seq_len(n) - .5
  dat <- d[is.finite(d$replicated) & drawable[as.integer(d$quantity)], , drop = FALSE]
  for(i in which(drawable & !varying)) {
    dat$replicated[as.integer(dat$quantity) == i] <- density_values[[i]]
  }
  ylab <- switch(type, correlations = "Category-count correlation",
                  sd = "Category-count standard deviation", mean = "Mean category count")
  ylim <- if(type == "correlations") c(-1, 1) else
    range(c(0, d$replicated, d$observed), finite = TRUE)
  old_par <- graphics::par(mar = c(13, 4.5, 3, 1), mgp = c(2.7, .7, 0))
  on.exit(graphics::par(old_par), add = TRUE)
  args <- utils::modifyList(list(
    xlim = c(0, n), ylim = ylim, xaxs = "i", xlab = "", ylab = ylab,
    jit = .4, args_x_axis = list(xaxt = "n"),
    args_violins = list(col = replicated.col, border = replicated.col),
    args_density = list(na.rm = TRUE, cut = 0)
  ), list(...))
  if(nrow(dat)) {
    # With one remaining quantity, omit the factor to avoid papaja's warning
    # about a factor with only one level. Its position is still .5.
    # Quote the dispersion function because papaja inspects its expression.
    do.call(papaja::apa_violinplot, c(list(
      data = dat, id = "draw", dv = "replicated",
      factors = if(sum(drawable) > 1L) "quantity" else NULL,
      dispersion = quote(function(z, ...) 0), plot = "violins"
    ), args))
  } else {
    graphics::plot(NA, xlim = args$xlim, ylim = args$ylim, xaxt = "n",
                    xlab = args$xlab, ylab = args$ylab)
  }
  graphics::points(positions, quantities$observed, col = observed.col,
                    pch = 17, cex = observed.cex)
  if(any(drawable)) {
    densities <- lapply(density_values[drawable], function(z) {
      do.call(stats::density, utils::modifyList(args$args_density, list(x = z)))
    })
    max_density <- max(vapply(densities, function(z) max(z$y), numeric(1)))
    intervals <- vapply(values[drawable], stats::quantile, numeric(2),
                         probs = c((1 - conf.int) / 2, (1 + conf.int) / 2),
                         names = FALSE)
    half_widths <- vapply(densities, function(z) max(z$y), numeric(1)) /
      max_density * args$jit
    # Numerically constant statistics have no vertical interval to mark.
    mark <- varying[drawable]
    at <- positions[drawable][mark]
    widths <- half_widths[mark]
    graphics::segments(rep(at - widths, each = 2L), intervals[, mark],
                        rep(at + widths, each = 2L), intervals[, mark],
                        col = "black", lwd = 1.2, lend = "butt")
  }
  graphics::axis(1, at = positions[display_order],
                  labels = quantities$label[display_order], las = 2, cex.axis = .65)
  runs <- rle(quantities$group[display_order])
  ends <- cumsum(runs$lengths)
  starts <- c(1L, head(ends, -1L) + 1L)
  for(g in seq_along(ends)) {
    at <- range(seq.int(starts[g], ends[g]) - .5)
    graphics::axis(1, at = at + c(-.35, .35), labels = FALSE, line = 9, tck = 0)
    graphics::mtext(runs$values[g], side = 1, at = mean(at), line = 10,
                     cex = .7, font = 2)
  }
  graphics::legend("topright", legend = c("Posterior predictive", "Observed"),
                    pch = c(15, 17), col = c(replicated.col, observed.col),
                    bty = "n", cex = .8, pt.cex = c(1, observed.cex / .8))
  if(any(!drawable) || any(!is.finite(d$replicated)) ||
     any(!is.finite(quantities$observed))) {
    graphics::mtext("Undefined statistics omitted; violins require two finite replications.",
                     side = 3, line = .5, cex = .7)
  }
  invisible(x)
}
