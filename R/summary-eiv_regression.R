#' Summarize an EIV regression fit
#'
#' The visibility summaries refer to the effective mean and standard deviation
#' of the complete visibility distribution, including the spike component for
#' zero-inflated models.
#'
#' @param object An `eiv_regression` fit.
#' @param probs Two posterior interval probabilities.
#' @param ... Further arguments passed to the `stanfit` summary method.
#'
#' @return An object of class `summary_eiv_regression`.
#' @template api-status
#' @exportMethod summary
methods::setMethod(
  "summary"
  , signature = c(object = "eiv_regression")
  , definition = function(object, probs = c(.025, .975), ...) {

    if(
      !is.numeric(probs)
      || length(probs) != 2L
      || anyNA(probs)
      || any(probs <= 0 | probs >= 1)
      || probs[1L] >= probs[2L]
    ) {
      stop(
        "'probs' must contain two increasing probabilities between 0 and 1."
        , call. = FALSE
      )
    }

    stanfit_summary <- methods::selectMethod("summary", "stanfit")

    summarize <- function(pars) {
      out <- stanfit_summary(
        object
        , pars = pars
        , probs = probs
        , ...
      )$summary

      interval <- grep("%$", colnames(out), value = TRUE)
      columns <- c("mean", "sd", interval, "n_eff", "Rhat")

      as.data.frame(
        out[, columns, drop = FALSE]
        , make.names = FALSE
        , check.names = FALSE
      )
    }

    visibility_pars <- c(
      "mu_visibility"
      , "sigma_visibility"
    )
    visibility_quantity <- c("\u03BC", "\u03C3")

    if(object@standata$code >= 4L) {
      visibility_pars <- c(visibility_pars, "phi")
      visibility_quantity <- c(visibility_quantity, "Spike probability \u03C6")
    }

    visibility <- cbind(
      quantity = visibility_quantity
      , summarize(visibility_pars)
    )
    rownames(visibility) <- NULL

    task <- cbind(
      quantity = c("\u03BC", "\u03C3")
      , summarize(c(
          "mu_task_proficiency"
          , "sigma_task_proficiency"
        ))
    )
    rownames(task) <- NULL

    criteria <- cbind(
      parameter = rep(
        c("visibility", "conditioning")
        , each = 2L
      )
      , quantity = rep(c("\u03BC", "\u03C3"), times = 2L)
      , summarize(c(
          "mu_criteria[1]"
          , "sigma_criteria[1]"
          , "mu_criteria[2]"
          , "sigma_criteria[2]"
        ))
    )
    rownames(criteria) <- NULL

    criterion_correlation <- cbind(
      parameter_1 = "visibility"
      , parameter_2 = "conditioning"
      # With two criteria, the off-diagonal Cholesky element equals rho.
      , summarize("L_criteria[2,1]")
    )
    rownames(criterion_correlation) <- NULL

    conditioning <- NULL

    if(object@standata$regress == 1L) {
      conditioning <- cbind(
        quantity = c("Coefficient", "Coefficient", "Residual SD")
        , term = c("(Intercept)", "dprime(visibility)", "Residual")
        , summarize(c("lm_alpha", "lm_beta[1]", "lm_sigma"))
      )
      rownames(conditioning) <- NULL
    }

    list(
      visibility = visibility
      , conditioning = conditioning
      , task = task
      , criteria = criteria
      , criterion_correlation = criterion_correlation
    ) |>
      Filter(f = Negate(is.null)) |>
      structure(
        class = c("summary_eiv_regression", "list")
        , visibility_distribution = c(
            "gamma"
            , "lognormal"
            , "positive_normal"
            , "gamma_zi"
            , "lognormal_zi"
            , "positive_normal_zi"
          )[object@standata$code]
      )
  }
)
