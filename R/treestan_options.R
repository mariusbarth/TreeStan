
#' Get or set TreeStan options
#'
#' Read the `treestan` option or replace it with a list of settings.
#' @param ... Named arguments set options. Unnamed character arguments select
#'   options to retrieve. With no arguments, return the complete option list.
#' @return With no arguments, the current option list, possibly `NULL`.
#'   A single unnamed argument returns the selected values as a vector;
#'   multiple unnamed arguments return the full list. Setting options returns
#'   the previous option value invisibly, as returned by [base::options()].
#' @details Each setter call starts from defaults (`cores` from
#'   [parallel::detectCores()], `refresh = 0L`, and `messages = TRUE`) and
#'   replaces the named entries. Previously stored custom entries are not
#'   retained unless supplied again.
#' @examples
#' treestan_options()
#' @template api-status
#' @export

treestan_options <- function(...) {

  args <- list(...)

  if(!is.null(names(args))) {
    # set options
    treestan <- list(
      cores = parallel::detectCores()
      , refresh = 0L
      , messages = TRUE
    )
    treestan[names(args)] <- args
    do.call("options", list("treestan" = treestan))
  } else {
    # get options
    out <- getOption("treestan")

    if(length(args) == 0L) return(out)
    if(length(args) == 1L) return(unlist(out[unlist(args)]))
    out
  }
}
