#' Typeset statistical results
#'
#' *This method is experimental.*
#'
#' @param x A fitted `treestanfit` model.
#' @param pars Results to typeset: population means or model adequacy.
#' @param wide Arrange population means in wide format.
#' @param conf.int Probability covered by the equal-tailed credible intervals.
#' @param digits Number of decimal places.
#' @param ... Additional arguments. Currently unused.
#' @return An `apa_results` object. Model adequacy reports posterior
#'   means and credible intervals for observed and expected (posterior
#'   predictive replicated) T1 and T2 discrepancies, and posterior predictive
#'   p values, defined as the proportion of draws with replicated discrepancy
#'   strictly greater than observed discrepancy.
#'
#' @importFrom papaja apa_print
#' @method apa_print treestanfit
#' @template api-status
#' @export

apa_print.treestanfit <- function(
    x
    , pars = c("mean", "model_adequacy", "rho")
    , wide = FALSE
    , conf.int = .95
    , digits = NULL
    , ...
  ) {

  wide <- isTRUE(wide)

  pars <- match.arg(pars, several.ok = FALSE)

  if(is.null(digits)) {
    digits <- if(pars == "mean") 3L else 2L
  }

  stopifnot(
    is.numeric(conf.int)
    , length(conf.int) == 1L
    , is.finite(conf.int)
    , conf.int > 0
    , conf.int < 1
  )
  probs <- c((1 - conf.int) / 2, (1 + conf.int) / 2)
  ci_label <- paste0(100 * conf.int, "\\% CI")


  summ <- summary(x, probs = probs)
  y <- summ[[pars]]

  if(pars == "model_adequacy") {


    z <- cbind(
      parameter = c("$T_1$", "$T_2$")
      , do.call("rbind", y[c("T1", "T2")])
    )
    z$observed <- papaja::apa_num(z$observed, digits = digits)
    z$replicated <- papaja::apa_num(z$replicated, digits = digits)
    z$p.value <- papaja::apa_p(z$p.value)
    tinylabels::variable_labels(z) <- list(
      parameter = "Statistic"
      , observed = "Observed"
      , replicated = "Replicated"
      , p.value = "$p$"
    )
    zz <- papaja::glue_apa_results(
      z
      , term_names = c("T1", "T2")
      , est_glue = ""
      , stat_glue = "$<<strip_math_tags(parameter)>>^\\mathrm{observed} = <<observed>>$, $<<strip_math_tags(parameter)>>^\\mathrm{replicated} = <<replicated>>$, $p <<add_equals(p.value)>>$"
      , simplify = FALSE
    )
    class(zz$table) <- c("apa_results_table", "data.frame")
    return(zz)
  }

  if(pars == "rho") {
    z <- rownames(y) |>
      gsub(pattern = "\\[|\\]", replacement = "") |>
      strsplit(split = ",", fixed = TRUE)

    y <- cbind(
      parameter_1 = vapply(z, FUN = `[[`, i = 2L, FUN.VALUE = character(1L))
      , parameter_2 = vapply(z, FUN = `[[`, i = 1L, FUN.VALUE = character(1L))
      , as.data.frame(y, make.names = FALSE, row.names = FALSE, optional = FALSE)
    )
    colnames_y <- colnames(y)
    ci_columns <- grep(pattern = "%$", colnames_y)

    z <- y[, paste0("parameter_", 1:2), drop = FALSE]
    term_names <-papaja::sanitize_terms(as.character(interaction(z, sep = "_")))

    z$estimate <- papaja::apa_num(y$mean, digits = digits, ...) |>
      sub(pattern = "^0[.]", replacement = ".")
    z$conf.int <- papaja::apa_interval(
      y[, ci_columns, drop = FALSE]
      , digits = digits
      , conf.int = conf.int
      , ...
    ) |>
      gsub(pattern = "0[.]", replacement = ".")
    est_label <- "$\\rho$"

    tinylabels::variable_labels(z) <- list(
      estimate = est_label
      , conf.int = ci_label
      , parameter_1 = "Parameter 1"
      , parameter_2 = "Parameter 2"
    )

    zz <- papaja::glue_apa_results(
      z
      , term_names = term_names
      , est_glue = papaja:::est_glue(z)
      , stat_glue = NULL
      , simplify = FALSE
    )
    if(!wide) return(zz)

    parameters <- union(zz$table$parameter_1, zz$table$parameter_2)
    n_parameters <- length(parameters)

    zzz <- matrix(character(1L), nrow = n_parameters, ncol = n_parameters)

    zzz[lower.tri(zzz, diag = FALSE)] <- paste(zz$table$estimate, zz$table$conf.int, sep = " ")
    # diag(zzz) <- 1
    rownames(zzz) <- colnames(zzz) <- parameters
    zz$table <- zzz[-1, -n_parameters]
    return(zz)
  }


  colnames_y <- colnames(y)
  parameter_column <- which(colnames_y ==  "parameter")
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

  z$estimate <- papaja::apa_num(y$mean, digits = digits, ...)
  z$conf.int <- papaja::apa_interval(
    y[, ci_columns, drop = FALSE]
    , digits = digits
    , conf.int = conf.int
    , ...
  )

  est_label <- switch(
    pars
    , "mean" = "$E(\\theta)$"
    , "posterior_differences" = "$\\Delta \\mu$"
  )

  tinylabels::variable_labels(z) <- list(
    estimate = est_label
    , conf.int = ci_label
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
    zy <- split(zz$table[, c("parameter", "estimate", "conf.int")], zz$table[, factors, drop = FALSE])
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
