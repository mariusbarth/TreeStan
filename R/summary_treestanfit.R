
#' @exportMethod summary

setMethod(
  "summary"
  , signature = c(object = "treestanfit")
  , definition = function(object, pars = "theta", ...) {

    parameter_names <- names(sort(object@parameter_index[!duplicated(object@parameter_index)]))
    pnames_matrix <- outer(parameter_names, parameter_names, FUN = paste, sep = ",")
    pnames <- pnames_matrix[lower.tri(pnames_matrix)]

    means <- as.data.frame(
      callNextMethod(object, pars = "means")$summary
      , make.names = FALSE
      , check.names = FALSE
    )
    split_names <- strsplit(rownames(means), split = "\\[|\\]|,")
    cond <- as.integer(vapply(split_names, FUN = "[[", i = 2L, FUN.VALUE = character(1L)))
    param <- as.integer(vapply(split_names, FUN = "[[", i = 3L, FUN.VALUE = character(1L)))

    means <- cbind(
      object@marginal_means[cond, , drop = FALSE]
      , parameter = parameter_names[param]
      , means
    )
    rownames(means) <- NULL


    mu <- callNextMethod(object, pars = "mu")$summary
    # rownames(mu) <- parameter_names

    sigma <- callNextMethod(object, pars = "sigma")$summary
    rownames(sigma) <- parameter_names

    # Variances/Covariances
    Sigma <- callNextMethod(object, pars = "Sigma")$summary
    rownames(Sigma) <- paste0("[", pnames_matrix, "]")

    # Correlations ---
    rho <- callNextMethod(object, pars = "rho_lower")$summary
    rownames(rho) <- paste0("[", pnames, "]")



    # Model fit ----
    t_stats <- rstan::extract(object, pars = c("t1_observed", "t1_rep", "t2_observed", "t2_rep"))
    t_means <- lapply(t_stats, mean)

    individual_t <- rstan::extract(object, pars = c("t1_individual_rep", "t1_individual_observed"))

    adequacy <- list(
      T1 = list2DF(list(
        observed  = t_means$t1_observed
        , rep     = t_means$t1_rep
        , p.value = mean(t_stats$t1_observed < t_stats$t1_rep)
      ))
      , T2 = list2DF(list(
        observed  = t_means$t2_observed
        , rep     = t_means$t2_rep
        , p.value = mean(t_stats$t2_observed < t_stats$t2_rep)
      ))
      , individual_T1 = list2DF(list(
        observed  = colMeans(individual_t$t1_individual_observed)
        , rep     = colMeans(individual_t$t1_individual_rep)
        , p.value = colMeans(individual_t$t1_individual_observed < individual_t$t1_individual_rep)
      ))
    )




    # return
    list(
      "mean" = means
      , "mu" = mu
      , "sigma" = sigma
      , "Sigma" = Sigma
      , "rho" = rho
      , adequacy = adequacy
      # only for compatibility with print.stanfit(), will be removed
      , "summary" = callNextMethod(object, pars = pars)$summary
    )
  }
)
