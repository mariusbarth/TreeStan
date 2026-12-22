## code to prepare `TreeBUGS_reference` dataset goes here

kuhlmann <- read.csv2(
  system.file("extdata/Kuhlmann_dl7.csv", package = "TreeStan")
) |>
  within({
    ExpCond <- factor(ExpCond, levels = 1:2, labels = LETTERS[1:2])
  })


model <- TreeBUGS::traitMPT(
  eqnfile = system.file("extdata/2HTSM_Submodel4.eqn", package = "TreeStan")
  , data = kuhlmann[, -c(1, 2)]
  , covData = subset(kuhlmann, select = ExpCond)
  , predStructure = list("D d b g ; ExpCond")
  , n.burnin = 2e4L
  , n.iter   = 4e4L
  , n.thin   = 1e1L
  , ppp      = 4e3L
)

TreeBUGS_reference <- summary(model)

usethis::use_data(TreeBUGS_reference, overwrite = TRUE)


