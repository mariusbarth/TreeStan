
library(TreeStan)
test_that(
  "Basic setup"
  , {

    data <- TreeBUGS::genTraitMPT(
      N = 60
      , numItems = c(Typical = 80, Untypical = 40, New = 40)
      , eqnfile =  "inst/2HTSM_Submodel4.eqn"
      , mu = c(D = 1, d = -1, g = 0, b = .5)
      , sigma = c(D = .2, d = .2, g = .2, b = .2)
    )$data

    model <- fit_mpt(
      eqn_file = "inst/2HTSM_Submodel4.eqn"
      , data = data
      , cores = 4L
      , open_progress = FALSE
      , control = list(
        adapt_delta = .8
      )
    )

    summary(model)

    theta <- c(.7, .3)

    branches <- c(.06, .3, .1)
    branches_to_cats <- matrix(
      c(
        1, 0
        , 0, 1
        , 0, 1
      )
      , ncol = 2
      , byrow = TRUE
    )

    branches %*% branches_to_cats

    theta_to_branch_a <- apply(X = model_frame$a, c(1, 3), FUN = sum)
    theta_to_branch_b <- apply(X = model_frame$b, c(1, 3), FUN = sum)
    branches_to_cats <- model_frame$c

    theta <- runif(n = 8)
    branch_probabilities <- exp(theta_to_branch_a %*% log(theta) + theta_to_branch_b %*% log(1 - theta))

    cat_probs <- t(branch_probabilities) %*% branches_to_cats
    sum(cat_probs[1:3])
    sum(cat_probs[4:6])
    sum(cat_probs[7:9])

    model_frame$c


  }
)
