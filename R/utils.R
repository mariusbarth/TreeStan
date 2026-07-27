
#' @keywords internal

get_idx <- function(x, parameter_index = NULL) {

  do.call(
    what = "rbind"
    , lapply(
      strsplit(
        gsub(x, pattern = ".*\\[|\\]$", replacement = "")
        , split = ","
        , fixed = TRUE
      )
      , FUN = as.integer
    )
  )
}
