count_effect_size_pars <- function() {
  as.vector(outer(c("w", "d_cov", "d_cov_diag", "d_cov_offdiag"),
                  c("observed", "rep"), paste, sep = "_"))
}

# Older fits need no refitting to retain their original summary fields.
summarize_count_effect_sizes <- function(object, probs = c(.025, .975)) {
  pars <- intersect(count_effect_size_pars(), object@sim$pars_oi)
  draws <- if(length(pars)) rstan::extract(object, pars = pars) else list()
  summarize_count_effect_draws(draws, probs)
}

summarize_count_effect_draws <- function(draws, probs = c(.025, .975)) {
  summarize <- function(x) {
    x <- x[is.finite(x) & x >= 0]
    quantiles <- if(length(x)) stats::quantile(x, probs = probs) else
      stats::setNames(rep(NA_real_, length(probs)),
                      names(stats::quantile(0, probs = probs)))
    c(median = if(length(x)) stats::median(x) else NA_real_, quantiles)
  }
  stats::setNames(lapply(c("w", "d_cov", "d_cov_diag", "d_cov_offdiag"), function(stat) {
    values <- rbind(observed = summarize(draws[[paste0(stat, "_observed")]]),
                    replicated = summarize(draws[[paste0(stat, "_rep")]]))
    data.frame(data = rownames(values), values, row.names = NULL,
               check.names = FALSE)
  }), c("w", "d_cov", "d_cov_diag", "d_cov_offdiag"))
}
