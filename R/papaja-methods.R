#' Typeset statistical results
#'
#' *This method is experimental.*
#'
#' @importFrom papaja apa_print
#' @method apa_print treestanfit
#' @export

apa_print.treestanfit <- function(
    x
    , pars = c("mean", "model_adequacy")
    , wide = FALSE
    , conf.int = .95
    , digits = 3L
    , ...
  ) {

  wide <- isTRUE(wide)

  pars <- match.arg(pars, several.ok = FALSE)

  summ <- summary(x)
  y <- summ[[pars]]

  colnames_y <- colnames(y)
  parameter_column <- which(colnames_y == "parameter")
  ci_columns <- grep(pattern = "%$", colnames_y)
  ci_columns <- ci_columns[ci_columns > parameter_column]
  stopifnot(
    length(parameter_column) == 1L
    , length(ci_columns) == 2L
  )
  n_factors <- parameter_column - 1L
  factors <- colnames_y[seq_len(n_factors)]

  z <- y[, seq_len(parameter_column), drop = FALSE]
  term_names <-papaja::sanitize_terms(as.character(interaction(z, sep = "_")))

  z$estimate <- papaja::apa_num(y$mean, digits = digits)
  z$conf.int <- papaja::apa_interval(
    y[, ci_columns, drop = FALSE]
    , digits = digits
    , conf.int = conf.int
  )

  est_label <- switch(
    pars
    , "mean" = "$\\hat{E}(\\theta)$"
    , "posterior_differences" = "$\\Delta \\mu$"
  )

  tinylabels::variable_labels(z) <- list(
    estimate = est_label
    , conf.int = "95\\% CI"
    , parameter = "Parameter"
  )

  tinylabels::variable_labels(z) <- tinylabels::variable_labels(x@data[, factors, drop = FALSE])

  zz <- papaja::glue_apa_results(
    z
    , term_names = term_names
    , est_glue = papaja:::est_glue(z)
    , stat_glue = NULL
    , simplify = FALSE
  )

  if(wide) {
    zy <- split(zz$table, zz$table[, factors, drop = FALSE])
    zz$table <- Map(
      f = function(x, i) {
        if(i == 1) return(x)
        x[, c("estimate", "conf.int")]
      }
      , x = zy
      , i = seq_along(zy)
    ) |>
      unname() |>
      do.call(what = "cbind")
  }
  class(zz$table) <- c("apa_results_table", "data.frame")
  zz
}
