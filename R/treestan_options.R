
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
