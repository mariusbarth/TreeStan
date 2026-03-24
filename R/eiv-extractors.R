

#' @export

p_spike <- function(x, ...) {
  structure(
    rstan::extract(x, pars = "p_spike_subject")[[1L]]
    , class = "p_spike"
  )
}
