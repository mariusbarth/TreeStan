
library(microbenchmark)
library(TreeStan)

data <- TreeBUGS::genTraitMPT(
  N = 80
  , numItems = c(E = 40, N = 40, U = 40)
  , eqnfile = system.file("MPTmodels/2htsm.eqn", package = "TreeBUGS")
  , restrictions = list("D1 = D2 = D3", "d1 = d2", "a = g")
  , mean = c(D1 = .6, d1 = .2, a = .4, b = .8)
  , sigma = c(D1 = .1, d1 = .1, a = .1, b = .1)
)$data



treestan_options(refresh = 0L)

out <- fit_mpt(
  model = system.file("MPTmodels/2htsm.eqn", package = "TreeBUGS")
  , restrictions = list(D = "D1 = D2 = D3", d = "d1 = d2", g = "a = g")
  , data = data
)
out2 <- fit_mpt(
  model = system.file("MPTmodels/2htsm.eqn", package = "TreeBUGS")
  , restrictions = list("D1 = D2 = D3", "d1 = d2", "a = g", b = .7)
  , data = data
)

bayes_factor <- bf(out, out2)







# model_equations <- TreeBUGS::readEQN(system.file("MPTmodels/2htsm.eqn", package = "TreeBUGS"))
# merged_equations <- TreeBUGS:::mergeBranches(model_equations)
# TreeBUGS:::thetaHandling(merged_equations, restriction = list("D1 = D2"))
#
# shinystan::launch_shinystan(out)
#
#
# out_TreeBUGS <- traitMPT(
#   eqnfile = system.file("MPTmodels/2htsm.eqn", package = "TreeBUGS")
#   , data = data
#   , restrictions = list("D1 = D2 = D3", "d1 = d2", "a = g")
# )
# summary(out_TreeBUGS)
#
#
#
# bench <- microbenchmark(
#   out <- fit_mpt(
#     model = system.file("MPTmodels/2htsm.eqn", package = "TreeBUGS")
#     , restrictions = list("D1 = D2 = D3", "d1 = d2", "a = g")
#     , data = data
#   )
#     , out_TreeBUGS <- traitMPT(
#       eqnfile = system.file("MPTmodels/2htsm.eqn", package = "TreeBUGS")
#       , data = data
#       , restrictions = list("D1 = D2 = D3", "d1 = d2", "a = g")
#     )
#   , times = 2e1
# )


