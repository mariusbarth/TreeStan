#' Print a coefficient table
#'
#' @param x A `coefficient_table` returned by `summary()`.
#' @param digits Decimal places for posterior summaries; significant digits
#'   for Bayes factors.
#' @param row.names Display row names.
#' @param ... Additional arguments passed to [base::print.data.frame()].
#' @return The original table, invisibly.
#' @method print coefficient_table
#' @template api-status
#' @export
print.coefficient_table <- function(x, digits = 3L, row.names = TRUE, ...) {

  if (NROW(x) == 0L) return(invisible(x))
  original <- x
  heading <- attr(x, "heading")

  quantiles <- grep("^[0-9]+([.][0-9]+)?%$", names(x), value = TRUE)
  quantiles <- quantiles[order(as.numeric(sub("%$", "", quantiles)))]
  limits <- unique(c(head(quantiles, 1L), tail(quantiles, 1L)))

  if (all(c("mean", "sd", "n_eff", "Rhat") %in% names(x))) {
    labels <- setdiff(
      names(x), c("mean", "se_mean", "sd", quantiles, "n_eff", "Rhat")
    )
    x <- x[
      , c(labels, "mean", "sd", limits, "n_eff", "Rhat"), drop = FALSE
    ]
  } else if ("mean" %in% names(x)) {
    x <- x[
      , !names(x) %in% setdiff(quantiles, limits), drop = FALSE
    ]
  }

  posterior_columns <- intersect(
    names(x)
    , c("mean", "median", "sd", "estimate", "logBF", "Rhat")
  )
  posterior_columns <- union(
    posterior_columns
    , grep("^[0-9]+([.][0-9]+)?%$", names(x), value = TRUE)
  )
  x[posterior_columns] <- lapply(
    x[posterior_columns], fmt, digits = digits
  )

  statistic_columns <- intersect(names(x), c("observed", "replicated"))
  x[statistic_columns] <- lapply(
    x[statistic_columns], fmt, digits = 2L
  )

  if ("n_eff" %in% names(x))
    x$n_eff <- fmt(x$n_eff, digits = 0L)

  if ("p.value" %in% names(x))
    x$p.value <- fmt(
      x$p.value, digits = 3L, leading.zeros = 0L
      , open.interval = c(.001, .999)
    )

  bf_columns <- intersect(names(x), c("BF_10", "BF_01"))
  x[bf_columns] <- lapply(
    x[bf_columns], fmt, digits = 3L, open.interval = c(.001, 1000)
  )

  if (!is.null(heading)) cat("\n", heading, "\n", sep = "")
  NextMethod("print", row.names = row.names, right = TRUE, ...)
  invisible(original)
}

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
#' @template api-status
#' @export
print.summary_treestanfit <- function(x, digits = 3L, individual = FALSE, ...) {

  cat("TreeStan summary\n")

  for(name in setdiff(names(x), "model_adequacy")) {
    if(is.null(x[[name]])) next
    print(x[[name]], digits = digits, row.names = name == "rho", ...)
  }

  adequacy <- x$model_adequacy
  if (!is.null(adequacy)) {
    overall <- Filter(Negate(is.null), adequacy[c("T1", "T2")])
    if (length(overall)) {
      overall <- do.call(rbind, overall)
      print(overall, digits = digits, row.names = TRUE, ...)
    }

    effects <- Filter(Negate(is.null), adequacy[c("w", "d_cov", "d_cov_diag", "d_cov_offdiag")])
    if (length(effects)) {
      print(do.call(rbind, effects), digits = digits, row.names = TRUE, ...)
    }

    if (individual) {
      if(!is.null(adequacy$individual_T1)) {
        print(adequacy$individual_T1, digits = digits, row.names = TRUE, ...)
      }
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

# A small helper to efficiently and consistently create results objects

#' @keywords internal

coefficient_table <- function(..., heading = NULL) {

  structure(
    data.frame(..., check.names = FALSE)
    , class = c("coefficient_table", "data.frame")
    , heading = heading
  )
}
