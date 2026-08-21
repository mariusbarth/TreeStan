
#' @exportMethod summary

setMethod(
  "summary"
  , signature = c(object = "treestanfit")
  , definition = function(object, pars = "theta", ...) {

    parameter_names <- names(object@parameter_index)
    free_parameter_names <- parameter_names[object@standata$is_constant == 0L]
    pnames_matrix <- outer(free_parameter_names, free_parameter_names, FUN = paste, sep = ",")
    pnames <- pnames_matrix[lower.tri(pnames_matrix)]

    means <- as.data.frame(
      callNextMethod(object, pars = "mean_probability")$summary
      , make.names = FALSE
      , check.names = FALSE
    )
    split_names <- strsplit(rownames(means), split = "\\[|\\]|,")
    cond <- as.integer(vapply(split_names, FUN = "[[", i = 2L, FUN.VALUE = character(1L)))
    param <- as.integer(vapply(split_names, FUN = "[[", i = 3L, FUN.VALUE = character(1L)))

    means <- cbind(
      object@marginal_means[cond, , drop = FALSE]
      , parameter = free_parameter_names[param]
      , means
    )
    rownames(means) <- NULL

    mu <- cbind(
      object@marginal_means[cond, , drop = FALSE]
      , parameter = free_parameter_names[param]
      , as.data.frame(
        callNextMethod(object, pars = "marginal_predictor")$summary
        , make.names = FALSE
        , check.names = FALSE
      )
    )
    rownames(mu) <- NULL

    sigma <- cbind(
      parameter = free_parameter_names
      , as.data.frame(
        callNextMethod(object, pars = "sigma")$summary
        , make.names = FALSE
        , check.names = FALSE
      )
    )
    rownames(sigma) <- NULL

    # Variances/Covariances ----
    # Sigma <- callNextMethod(object, pars = "Sigma")$summary
    # rownames(Sigma) <- paste0("[", pnames_matrix, "]")

    # Correlations ----
    rho <- callNextMethod(object, pars = "rho_lower")$summary
    rownames(rho) <- paste0("[", pnames, "]")



    # Model adequacy ----
    t_stats <- rstan::extract(object, pars = c("t1_observed", "t1_rep", "t2_observed", "t2_rep"))
    t_means <- lapply(t_stats, mean)

    individual_t <- rstan::extract(object, pars = c("t1_individual_rep", "t1_individual_observed"))

    adequacy <- list(
      T1 = list2DF(list(
        observed     = t_means$t1_observed
        , replicated = t_means$t1_rep
        , p.value    = mean(t_stats$t1_observed < t_stats$t1_rep)
      ))
      , T2 = list2DF(list(
        observed     = t_means$t2_observed
        , replicated = t_means$t2_rep
        , p.value    = mean(t_stats$t2_observed < t_stats$t2_rep)
      ))
      , individual_T1 = list2DF(list(
          observed   = colMeans(individual_t$t1_individual_observed)
        , replicated = colMeans(individual_t$t1_individual_rep)
        , p.value    = colMeans(individual_t$t1_individual_observed < individual_t$t1_individual_rep)
      ))
    )

    # Fixed effects: a paths -----------------------------------------------------
    beta <- as.data.frame(object, pars = "beta")
    beta_BF <- savage_dickey(
      beta
      , prior_sd = 1
    )

    split_names <- gsub(
      colnames(beta)
      , pattern     = "beta\\[|\\]"
      , replacement = ""
    ) |>
      strsplit(
        split = ","
        , fixed = TRUE
      )

    fixed_effects <- list2DF(list(
      term = colnames(object@standata$X)[
        vapply(
          split_names
          , FUN = function(x) as.integer(x[[1L]])
          , FUN.VALUE = integer(1L)
        )
      ]
      , parameter = free_parameter_names[
        vapply(
          split_names
          , FUN = function(x) as.integer(x[[2L]])
          , FUN.VALUE = integer(1L)
        )
      ]
      , estimate = colMeans(beta)
      , logBF    = beta_BF$logBF
      , BF_10    = beta_BF$BF_10
      , BF_01    = beta_BF$BF_01
    )) |>
      subset(term != "(Intercept)")


    # Outcome effects: b paths --------------------------------------------------
    b_path <- NULL

    if (!is.null(object@standata$lm_beta_prior_sd)) {

      lm_beta <- as.data.frame(
        object
        , pars = "lm_beta"
      )

      lm_beta_BF <- savage_dickey(
        lm_beta
        , prior_sd = object@standata$lm_beta_prior_sd
      )

      parameter_index <- gsub(
        colnames(lm_beta)
        , pattern     = "lm_beta\\[|\\]"
        , replacement = ""
      ) |>
        as.integer()

      b_path <- list2DF(list(
        parameter = free_parameter_names[parameter_index]
        , estimate = colMeans(lm_beta)
        , logBF    = lm_beta_BF$logBF
        , BF_10    = lm_beta_BF$BF_10
        , BF_01    = lm_beta_BF$BF_01
      ))
    }



    # return
    list(
      "mean" = means
      , "mu" = mu
      , "sigma" = sigma
      # , "Sigma" = Sigma
      , "rho" = rho
      , model_adequacy = adequacy
      , fixed_effects = fixed_effects
      , b_path = b_path
    )
  }
)
