# This print() method is AI-derived from HMMTreeC and can be overwritten without
# any bad feelings.

#' Print a TreeStan summary
#'
#' @param x A summary_treestanfit object.
#' @param digits Decimal places for posterior summaries; significant digits
#'   for Bayes factors.
#' @param individual Print individual posterior predictive T1 checks.
#' @param ... Additional arguments passed to print.data.frame().
#' @return The original summary, invisibly.
#' @export
print.summary_treestanfit <- function(x, digits = 3L, individual = FALSE, ...) {

  print_table <- function(table, heading, row_names = FALSE) {

    if (is.null(table) || NROW(table) == 0L) return(invisible(NULL))
    table <- as.data.frame(table, optional = TRUE)

    quantiles <- grep("^[0-9]+([.][0-9]+)?%$", names(table), value = TRUE)
    quantiles <- quantiles[order(as.numeric(sub("%$", "", quantiles)))]
    limits <- unique(c(head(quantiles, 1L), tail(quantiles, 1L)))

    if (all(c("mean", "sd", "n_eff", "Rhat") %in% names(table))) {
      labels <- setdiff(
        names(table), c("mean", "se_mean", "sd", quantiles, "n_eff", "Rhat")
      )
      table <- table[
        , c(labels, "mean", "sd", limits, "n_eff", "Rhat"), drop = FALSE
      ]
    } else if ("mean" %in% names(table)) {
      table <- table[
        , !names(table) %in% setdiff(quantiles, limits), drop = FALSE
      ]
    }

    posterior_columns <- intersect(
      names(table)
      , c("mean", "median", "sd", "estimate", "logBF", "Rhat")
    )
    posterior_columns <- union(
      posterior_columns
      , grep("^[0-9]+([.][0-9]+)?%$", names(table), value = TRUE)
    )
    table[posterior_columns] <- lapply(
      table[posterior_columns], fmt, digits = digits
    )

    statistic_columns <- intersect(names(table), c("observed", "replicated"))
    table[statistic_columns] <- lapply(
      table[statistic_columns], fmt, digits = 2L
    )

    if ("n_eff" %in% names(table))
      table$n_eff <- fmt(table$n_eff, digits = 0L)

    if ("p.value" %in% names(table))
      table$p.value <- fmt(
        table$p.value, digits = 3L, leading.zeros = 0L
        , open.interval = c(.001, .999)
      )

    bf_columns <- intersect(names(table), c("BF10", "BF_10", "BF_01"))
    table[bf_columns] <- lapply(
      table[bf_columns], fmt, format = "g", digits = digits
    )

    cat("\n", heading, "\n", sep = "")
    print(table, row.names = row_names, right = TRUE, ...)
    invisible(NULL)
  }

  cat("TreeStan summary\n")

  headings <- c(
    mean = "Reference-grid mean probabilities E[\u03B8|x]"
    , mu = switch(
      attr(x, "parameterization")
      , "mean_probability" = "Reference-grid probit predictors \u03B7(x)"
      , "latent_location"  = "Reference-grid probit predictors \u03BC(x)"
      , "Reference-grid probit predictors"
    )
    , sigma = "Random-effect standard deviations \u03C3"
    , rho = "Random-effect correlations \u03C1"
    , fixed_effects = "MPT regression coefficients \u03B2"
    , fixed_effects_posterior = "MPT coefficient posterior probabilities (p_gt_zero = Pr(beta > 0), p_lt_zero = Pr(beta < 0))"
    , lm_alpha = "Outcome intercept and observed-predictor coefficients"
    , b_path = "Outcome regression coefficients"
  )

  invisible(Map(function(name) {
    print_table(x[[name]], headings[[name]], row_names = name == "rho")
  }, names(headings)))

  adequacy <- x$model_adequacy
  if (!is.null(adequacy)) {
    overall <- Filter(Negate(is.null), adequacy[c("T1", "T2")])
    if (length(overall)) {
      overall <- do.call(rbind, overall)
      print_table(overall, "Posterior predictive checks", row_names = TRUE)
      # cat("p.value = Pr(T_rep > T_observed | data)\n")
    }

    effects <- Filter(Negate(is.null), adequacy[c("w", "d_cov", "d_cov_diag", "d_cov_offdiag")])
    if (length(effects)) {
      print_table(do.call(rbind, effects),
                  "Descriptive effect sizes and replicated sampling baseline", row_names = TRUE)
    }

    if (individual) {
      print_table(
        adequacy$individual_T1, "Individual posterior predictive T1 checks"
        , row_names = TRUE
      )
    } else if (NROW(adequacy$individual_T1) > 0L) {
      cat("\nUse print(x, individual = TRUE) to show individual T1 checks.\n")
    }
  }

  invisible(x)
}


#' @keywords internal
fmt <- function(
    x, format = "f", digits = 2L, na.print = "", leading.zeros = 1L
    , open.interval = NULL, ...
) {

  if (!length(x)) return(NULL)
  if (is.character(x)) return(x)

  # Round fixed-decimal output only; retain small values in general format.
  displayed <- if (format == "f") round(x, digits = digits) else x
  displayed[!is.na(displayed) & displayed == 0] <- 0
  y <- formatC(displayed, format = format, digits = digits, ...)

  if (!is.null(open.interval)) {
    bounds <- formatC(open.interval, format = format, digits = digits, ...)
    below <- !is.na(x) & x < open.interval[[1L]]
    above <- !is.na(x) & x > open.interval[[2L]]
    y[below] <- paste("<", bounds[[1L]])
    y[above] <- paste(">", bounds[[2L]])
  }

  if (leading.zeros == 0L)
    y <- sub("^([[:space:]]*([<>] )?-?)0[.]", "\\1.", y)
  else if (leading.zeros != 1L)
    stop("leading.zeros must be 0 or 1")

  y[is.na(x)] <- na.print
  y
}
