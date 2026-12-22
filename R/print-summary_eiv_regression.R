
#' Print an EIV regression summary
#'
#' @param x A `summary_eiv_regression` object.
#' @param digits Decimal places for posterior summaries.
#' @param ... Additional arguments passed to [print.data.frame()].
#' @return The original summary, invisibly.
#' @template api-status
#' @export
print.summary_eiv_regression <- function(x, digits = 3L, ...) {

  print_table <- function(table, heading) {

    if(is.null(table) || NROW(table) == 0L)
      return(invisible(NULL))

    table <- as.data.frame(table, optional = TRUE)

    quantiles <- grep(
      "^[0-9]+([.][0-9]+)?%$"
      , names(table)
      , value = TRUE
    )
    quantiles <- quantiles[
      order(as.numeric(sub("%$", "", quantiles)))
    ]
    limits <- unique(c(
      head(quantiles, 1L)
      , tail(quantiles, 1L)
    ))

    labels <- setdiff(
      names(table)
      , c("mean", "se_mean", "sd", quantiles, "n_eff", "Rhat")
    )

    table <- table[
      , c(labels, "mean", "sd", limits, "n_eff", "Rhat")
      , drop = FALSE
    ]

    posterior_columns <- intersect(
      names(table)
      , c("mean", "sd", "Rhat", limits)
    )
    table[posterior_columns] <- lapply(
      table[posterior_columns]
      , fmt
      , digits = digits
    )

    table$n_eff <- fmt(table$n_eff, digits = 0L)

    cat("\n", heading, "\n", sep = "")
    print(table, row.names = FALSE, right = TRUE, ...)

    invisible(NULL)
  }

  distribution <- switch(
    attr(x, "visibility_distribution")
    , gamma = "Gamma"
    , lognormal = "Lognormal"
    , positive_normal = "Positive normal"
    , gamma_zi = "Zero-inflated gamma"
    , lognormal_zi = "Zero-inflated lognormal"
    , positive_normal_zi = "Zero-inflated positive normal"
    , attr(x, "visibility_distribution")
  )

  cat("TreeStan errors-in-variables regression summary\n")
  cat("Visibility distribution: ", distribution, "\n", sep = "")

  headings <- c(
    visibility = "Visibility distribution of d\u2032"
    , task = "Task-proficiency distribution of d\u2032"
    , conditioning = "Conditioning regression"
    , criteria = "Response-criterion distributions"
    , criterion_correlation = "Response-criterion correlation \u03c1"
  )

  invisible(Map(function(name) {
    print_table(x[[name]], headings[[name]])
  }, names(headings)))

  invisible(x)
}
