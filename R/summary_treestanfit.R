#' Summarize a Fitted Latent-Trait MPT Model
#'
#' Produce summaries of posterior distributions, regression effects, and
#' posterior predictive checks for a model returned by [fit_mpt()]. This is
#' the [base::summary()] method for objects of class `treestanfit`.
#'
#' @inheritParams base::summary object
#' @param pars Components to compute: `"mean"`, `"mu"`, `"sigma"`, `"rho"`,
#'   `"adequacy"`, `"fixed_effects"`, `"lm_alpha"`, or `"b_path"`.
#'   `"adequacy"` selects the `model_adequacy` component.
#' @param probs Numeric vector of probabilities in `[0, 1]` specifying the
#'   posterior quantiles to compute. Defaults to `c(0.025, 0.975)`.
#' @param ... Additional arguments. Currently unused.
#'
#' @returns An object of class `summary_treestanfit`, a named list with the
#'   following components. Unrequested or inapplicable components are `NULL`.
#'   Each non-NULL table, including tables within `model_adequacy`, has class
#'   `coefficient_table` and a `heading` attribute used when printing.
#'   \describe{
#'     \item{mean}{A data frame of population mean process probabilities for
#'       each reference-grid row and free MPT parameter.}
#'     \item{mu}{A data frame of fixed-effects linear predictors on the probit
#'       scale, evaluated on the same reference grid.}
#'     \item{sigma}{A data frame of base random-effect standard deviations on
#'       the latent normal scale, identified by MPT parameter and random-effect
#'       term. With the joint prior active, effective standard deviations also
#'       depend on the population mean process probability.}
#'     \item{rho}{A data frame summarizing MPT random-effect correlations. In
#'       subject-level models, rows identify pairs of free MPT parameters.
#'       In trial-level models, rows identify pairs of random-effect
#'       coefficients by MPT parameter and term. `NULL` when fewer than two
#'       random-effect coefficients are present.}
#'     \item{model_adequacy}{A list of data frames named `T1`, `T2`, and
#'       `individual_T1`. Each contains posterior mean observed and replicated
#'       discrepancies (`observed` and `replicated`), and the posterior
#'       predictive probability that the replicated discrepancy exceeds the
#'       observed discrepancy (`p.value`). `T1` checks mean category counts,
#'       `T2` checks their covariance structure, and `individual_T1` contains
#'       checks for individual subjects or grouping units. Additional tables
#'       `w`, `d_cov`, `d_cov_diag`, and `d_cov_offdiag` contain observed and
#'       replicated draw medians and the requested `probs` quantiles. Unavailable
#'       draws are omitted; all-unavailable quantities and older fits without
#'       saved effect sizes return `NA` summaries.}
#'     \item{fixed_effects}{A data frame of non-intercept MPT regression
#'       effects, with columns `term`, `parameter`, `mean`, the requested
#'       `probs` quantiles, `logBF`, `BF_10`, and `BF_01`. Means and quantiles
#'       summarize the MPT regression coefficients `beta` on the probit
#'       predictor scale.}
#'     \item{lm_alpha}{A data frame of continuous-outcome intercept and
#'       observed-predictor effects when an `lm_formula` was supplied, with
#'       columns `term`, `estimate`, `logBF`, `BF_10`, and `BF_01`. Estimates
#'       are posterior means of `lm_alpha` on the standardized-outcome scale.}
#'     \item{b_path}{A data frame of continuous-outcome regression effects
#'       when an `lm_formula` was supplied, with columns `term`, `estimate`,
#'       `logBF`, `BF_10`, and `BF_01`. Estimates are posterior means of the
#'       outcome slope coefficients `lm_beta`.}
#'   }
#'   The `mean`, `mu`, `sigma`, and `rho` tables contain posterior means,
#'   Monte Carlo standard errors (`se_mean`), posterior standard deviations
#'   (`sd`), the requested quantiles, effective sample sizes (`n_eff`), and
#'   convergence diagnostics (`Rhat`), as computed by
#'   [RStan's summary method][rstan::summary,stanfit-method].
#'   The `parameterization` attribute is `"mean_probability"` or
#'   `"latent_location"`, according to the fitted model.
#'
#' @details
#' Cohen's `w` is the square root of the pooled Pearson discrepancy divided
#' by the total number of responses, reusing T1's denominator floor.
#' `d_cov` is the RMS covariance residual standardized by the product of
#' expected standard deviations before squaring. It uses each upper-triangle
#' entry once, including cross-tree pairs. `d_cov_diag` uses only variances;
#' `d_cov_offdiag` uses only covariances. Expected nonpositive variances are
#' excluded. Covariance summaries require at least two participants or grouping
#' units; `w` requires a positive total response count. All require predictions.
#'
#' Observed effect sizes are descriptive discrepancies. Their draw quantiles
#' describe variation over fitted draws. Replicated values use the existing PPC
#' replicate and provide the model's sampling baseline at the observed design.
#' No automatic fit cutoffs are applied. The covariance measure is a
#' model-standardized adaptation of RMS residuals, not a correlation difference
#' unless observed and expected marginal variances agree.
#'
#' The reference grid contains all combinations of factor levels, with numeric
#' predictors held at their observed means. The `mean` component summarizes
#' population mean probabilities after integrating over random effects.
#' The `mu` component summarizes the fixed-effects linear predictor: the probit
#' of the population mean under `parameterization = "marginal_mean"`, or the
#' latent normal location under `parameterization = "latent_location"`.
#'
#' Bayes factors are computed using the Savage--Dickey density ratio for a
#' zero-coefficient null hypothesis. `BF_10`
#' compares the unrestricted effect with the zero effect, `BF_01` is its
#' reciprocal, and `logBF` is the natural logarithm of this Bayes factor.
#'
#' With a two-level factor coded `+1` and `-1` (as in [stats::contr.sum()]),
#' its coefficient is half the difference between the two probit predictors,
#' in the direction of the `+1` level minus the `-1` level. In models with
#' interactions, this interpretation applies where the other interacting
#' predictors are zero.
#'
#' The print method displays the outermost requested quantiles and omits
#' Monte Carlo standard errors. Use `print(x, individual = TRUE)` to display the individual
#' posterior predictive checks, where `x` is the returned summary.
#'
#' @seealso [base::summary()] for the generic, [fit_mpt()] for model fitting,
#'   [RStan's summary method][rstan::summary,stanfit-method] for the underlying
#'   posterior summaries,
#'   and [coef.treestanfit()] for extracting posterior draws as
#'   [posterior::rvar()] objects.
#'
#' @examples
#' \dontrun{
#' # Given a fitted model returned by fit_mpt():
#' s <- summary(fit, pars = c("mean", "fixed_effects", "lm_alpha", "adequacy"))
#' s$mean
#' s$fixed_effects
#' s$lm_alpha
#' s$model_adequacy
#' print(s, individual = TRUE)
#'
#' # Request a central 90% interval and the posterior median:
#' s <- summary(fit, probs = c(0.05, 0.5, 0.95))
#' s$mean
#' }
#'
#' @exportMethod summary

setMethod(
  "summary"
  , signature = c(object = "treestanfit")
  , definition = function(
    object
    , pars = c("mean", "mu","sigma", "rho", "adequacy", "fixed_effects", "lm_alpha", "b_path")
    , probs = c(.025, .975)
    , ...
  ) {

    pars <- match.arg(pars, several.ok = TRUE)

    # for now, we branch wrt model, but will make this fully consistent.
    trial_level <- inherits(object@formula_frame, "compiled_trial_formula")

    parameter_names <- names(object@parameter_index)
    free_parameter_names <- parameter_names[object@standata$is_constant == 0L]


    means <- mu <- sigma <- rho <- adequacy <- fixed_effects <- lm_alpha <- b_path <- NULL

    for(component in intersect(c("mean", "mu"), pars)) {
      stan_parameter <- c(
        mean = "reference_mean_probability"
        , mu = "reference_predictor"
      )[[component]]

      table <- as.data.frame(
        callNextMethod(
          object
          , pars = stan_parameter
          , probs = probs
        )$summary
        , make.names = FALSE
        , check.names = FALSE
      )
      split_names <- strsplit(rownames(table), split = "\\[|\\]|,")
      grid_idx <- as.integer(vapply(split_names, `[[`, character(1L), 2L))
      param <- as.integer(vapply(split_names, `[[`, character(1L), 3L))
      table <- cbind(
        object@formula_frame$reference_grid[grid_idx, , drop = FALSE]
        , parameter = free_parameter_names[param]
        , table
      )
      rownames(table) <- NULL
      if(component == "mean") means <- table else mu <- table
    }

    if("sigma" %in% pars) {
      if(trial_level) {
        sigma <- cbind(
          parameter = free_parameter_names[object@formula_frame$re_param]
          , term = object@formula_frame$re_terms
          , as.data.frame(
            callNextMethod(
              object
              , pars = "re_sigma"
              , probs = probs
            )$summary
            , make.names = FALSE
            , check.names = FALSE
          )
        )
      } else {
        sigma <- cbind(
          parameter = free_parameter_names
          , term = "(Intercept)"
          , as.data.frame(
            callNextMethod(
              object
              , pars = "sigma"
              , probs = probs
            )$summary
            , make.names = FALSE
            , check.names = FALSE
          )
        )
      }
      rownames(sigma) <- NULL
    }

    # Correlations ----
    re_names <- if(trial_level) object@formula_frame$re_names else free_parameter_names
    if("rho" %in% pars && length(re_names) > 1L) {
      pnames_matrix <- outer(re_names, re_names, FUN = paste, sep = ",")
      pnames <- pnames_matrix[lower.tri(pnames_matrix)]
      rho <- callNextMethod(
        object
        , pars = "rho_lower"
        , probs = probs
      )$summary
      rownames(rho) <- paste0("[", pnames, "]")
    }



    # Model adequacy ----


    if("adequacy" %in% pars) {
      t_stats <- rstan::extract(object, pars = c("t1_observed", "t1_rep", "t2_observed", "t2_rep"))
      t_means <- lapply(t_stats, FUN = mean)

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

      adequacy <- c(adequacy, summarize_count_effect_sizes(object, probs = probs))
    }

    # Fixed effects: a paths -----------------------------------------------------
    if("fixed_effects" %in% pars) {
      beta <- as.data.frame(object, pars = "beta")

      beta_idx <- gsub(
        colnames(beta)
        , pattern = "beta\\[|\\]"
        , replacement = ""
      ) |>
        as.integer()

      beta_BF <- savage_dickey(
        beta
        , prior_sd = if(trial_level) 1 else object@standata$beta_prior_sd[beta_idx]
      )

      beta_summary <- as.data.frame(
        callNextMethod(object, pars = "beta", probs = probs)$summary
        , check.names = FALSE
      )

      fixed_effects <- cbind(
        list2DF(list(
          term = object@formula_frame$beta_terms[beta_idx]
          , parameter = free_parameter_names[object@formula_frame$beta_param[beta_idx]]
        ))
        , beta_summary[
          , c("mean", grep("%$", names(beta_summary), value = TRUE))
          , drop = FALSE
        ]
        , logBF = beta_BF$logBF
        , BF_10 = beta_BF$BF_10
        , BF_01 = beta_BF$BF_01
      ) |>
        subset(term != "(Intercept)")
      rownames(fixed_effects) <- NULL
    }



    # Outcome effects: observed predictors -------------------------------------


    if("lm_alpha" %in% pars && object@standata$do_lm && object@standata$n_lm_alpha > 0L) {

      lm_alpha_draws <- as.data.frame(object, pars = "lm_alpha")

      lm_alpha_index <- gsub(
        colnames(lm_alpha_draws)
        , pattern = "lm_alpha\\[|\\]"
        , replacement = ""
      ) |>
        as.integer()

      lm_alpha_BF <- savage_dickey(
        lm_alpha_draws
        , prior_sd = object@standata$lm_alpha_scale[lm_alpha_index]
      )

      lm_alpha <- list2DF(list(
        term = object@lm_formula_frame$lm_alpha_names[lm_alpha_index]
        , estimate = colMeans(lm_alpha_draws)
        , logBF = lm_alpha_BF$logBF
        , BF_10 = lm_alpha_BF$BF_10
        , BF_01 = lm_alpha_BF$BF_01
      ))
    }


    # Outcome effects: b paths --------------------------------------------------


    if("b_path" %in% pars && object@standata$do_lm && object@standata$n_lm_beta > 0L) {

      lm_beta <- as.data.frame(
        object
        , pars = "lm_beta"
      )

      lm_beta_BF <- savage_dickey(
        lm_beta
        , prior_sd = object@standata$lm_beta_prior_sd
      )

      lm_beta_index <- gsub(
        colnames(lm_beta)
        , pattern = "lm_beta\\[|\\]"
        , replacement = ""
      ) |>
        as.integer()

      b_path <- list2DF(list(
        term = object@lm_formula_frame$lm_beta_names[lm_beta_index]
        , estimate = colMeans(lm_beta)
        , logBF = lm_beta_BF$logBF
        , BF_10 = lm_beta_BF$BF_10
        , BF_01 = lm_beta_BF$BF_01
      ))
    }



    parameterization <- c("latent_location", "mean_probability")[object@standata$mean_probability_parameterization + 1L]
    headings <- c(
      mean = "Reference-grid mean probabilities E[\u03B8|x]"
      , mu = switch(
        parameterization
        , mean_probability = "Reference-grid probit predictors \u03B7(x)"
        , latent_location = "Reference-grid probit predictors \u03BC(x)"
      )
      , sigma = "Random-effect standard deviations \u03C3"
      , rho = "Random-effect correlations \u03C1"
      , fixed_effects = "MPT regression coefficients \u03B2"
      , lm_alpha = "Outcome intercept and observed-predictor coefficients"
      , b_path = "Outcome regression coefficients"
    )

    if(!is.null(adequacy)) {
      for(name in names(adequacy)) {
        if(is.null(adequacy[[name]])) next
        heading <- if(name == "individual_T1") {
          "Individual posterior predictive T1 checks"
        } else if(name %in% c("T1", "T2")) {
          "Posterior predictive checks"
        } else {
          "Descriptive effect sizes and replicated sampling baseline"
        }
        adequacy[[name]] <- coefficient_table(adequacy[[name]], heading = heading)
      }
    }

    out <- list(
      "mean" = means
      , "mu" = mu
      , "sigma" = sigma
      # , "Sigma" = Sigma
      , "rho" = rho
      , model_adequacy = adequacy
      , fixed_effects = fixed_effects
      , lm_alpha = lm_alpha
      , b_path = b_path
    )
    for(name in names(headings)) {
      if(is.null(out[[name]])) next
      out[[name]] <- coefficient_table(out[[name]], heading = headings[[name]])
    }

    structure(out, class = c("summary_treestanfit", "list"),
              parameterization = parameterization)
  }
)


