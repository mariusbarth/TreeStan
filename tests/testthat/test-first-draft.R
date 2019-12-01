library(rstan)
library(TreeBUGS)
library(microbenchmark)

# int<lower=1> n_subjs;  // subjects
# int<lower=1> n_conds;  // within-Ss conditions
# int<lower=1> n_params; // MPT parameters
# int<lower=1> n_cats;   // categories
# int<lower=0> y[n_subjs, n_cats];
#
# int<lower=0, upper=1> show_data;
# int<lower=0, upper=1> make_predictions;
# int<lower=0, upper=1> set_priors;

rstan_options(auto_write = TRUE)
data <- TreeBUGS::genTraitMPT(
  N = 80
  , numItems = c(E = 40, N = 40, U = 40)
  , eqnfile = system.file("MPTmodels/2htsm.eqn", package = "TreeBUGS")
  , restrictions = list("D1 = D2 = D3", "d1 = d2", "a = g")
  , mean = c(D1 = .6, d1 = .2, a = .4, b = .8)
)$data

model <- stan(
  file = "test.stan"
  , data = list(
    n_subjs = 80L
    , n_conds = 1L
    , n_params = 4L
    , n_cats = 9L
    , y = data
    , show_data = 1
    , make_predictions = 1
    , set_priors = 1
    , idx1 = 1:3
    , idx2 = 4:6
    , idx3 = 7:9
  )
  # Stan options
  , cores = 4L
  , refresh = 0
)
summary(model, pars = "means")
# shinystan::launch_shinystan(model)


out_TreeBUGS <- traitMPT(
  eqnfile = system.file("MPTmodels/2htsm.eqn", package = "TreeBUGS")
  , data = data
  , restrictions = list("D1 = D2 = D3", "d1 = d2", "a = g")
)
summary(out_TreeBUGS)



bench <- microbenchmark(
  model <- stan(
    file = "test.stan"
    , data = list(
      "n_subjs" = 40L
      , n_conds = 1L
      , n_params = 4L
      , n_cats = 9L
      , y = data
      , show_data = 1
      , make_predictions = 1
      , set_priors = 1
    )
    , cores = 4L
    , verbose = FALSE
    , open_progress = FALSE
    , refresh = 0
  )
  , out_TreeBUGS <- traitMPT(
    eqnfile = system.file("MPTmodels/2htsm.eqn", package = "TreeBUGS")
    , data = data
    , restrictions = list("D1 = D2 = D3", "d1 = d2", "a = g")
  )
  , times = 5e1
)


