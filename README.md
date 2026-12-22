
<!-- README.md is generated from README.Rmd. Please edit that file -->

# TreeStan

<!-- badges: start -->

[![Project Status: WIP – Initial development is in progress, but there
has not yet been a stable, usable release suitable for the
public.](https://www.repostatus.org/badges/latest/wip.svg)](https://www.repostatus.org/#wip)
<!-- badges: end -->

TreeStan is an R package for estimating and comparing hierarchical
multinomial processing tree (MPT) models. It is aimed at providing
convenient user-level functions on top of [Stan](https://mc-stan.org)
and the
[bridgesampling](https://github.com/quentingronau/bridgesampling)
package. It is currently in active development and should be considered
alpha.

## Installation

TreeStan can be installed from GitHub with:

``` r
if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes")
remotes::install_github("mariusbarth/TreeStan")
```

## Basic usage

For subject-level models, supply a data frame with one row per subject
and category counts in columns matching the category names in an MPT
equation file. The package includes example data and model equations:

``` r
library(TreeStan)

kuhlmann <- read.csv2(
  system.file("extdata/Kuhlmann_dl7.csv", package = "TreeStan")
) |>
  within({
    ExpCond <- factor(ExpCond, levels = 1:2, labels = c("A", "B"))
  })
```

Use `fit_mpt()` to estimate a latent-trait MPT model (Klauer, 2010). The
optional `formula` argument adds predictors for the MPT parameters;
here, parameters can differ between the two experimental conditions.
Omit it to fit an intercept-only model.

``` r
model <- fit_mpt(
    model = system.file("extdata/2HTSM_Submodel4.eqn", package = "TreeStan")
    , data = kuhlmann
    , formula = ~ ExpCond
)
```

Use `summary()` for parameter estimates and posterior-predictive checks,
and `coef()` to extract posterior draws as `posterior::rvar` objects:

``` r
summary(model)
theta <- coef(model, pars = "theta")
```

## Vignettes

The vignettes cover the detailed workflows and model interpretation:

- [Estimating a Latent-Trait MPT
  Model](vignettes/estimating-latent-trait.Rmd): model specification,
  parameter restrictions, predictors, posterior extraction, and
  continuous outcomes.
- [Marginal Means and Effect
  Scales](vignettes/marginal-means-and-effect-scales.Rmd):
  parameterizations, marginal means, contrasts, and Bayes factors.
- [Evaluating Model Adequacy](vignettes/evaluating-model-adequacy.Rmd):
  posterior-predictive checks and graphical comparisons of observed and
  replicated category counts.
- [The Trial-Level Latent-Trait MPT
  Model](vignettes/trial-level-model.Rmd): trial-level data, random
  effects, and the model’s mathematical formulation.

If vignettes were built during installation, browse them in R with:

``` r
browseVignettes("TreeStan")
```
