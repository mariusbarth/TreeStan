# TreeStan

[![Project Status: WIP – Initial development is in progress, but there has not yet been a stable, usable release suitable for the public.](https://www.repostatus.org/badges/latest/wip.svg)](https://www.repostatus.org/#wip)

TreeStan is an R package for estimating and comparing hierarchical MPT models.
It is aimed at providing convenient user-level functions on top of [Stan](https://mc-stan.org) and
the [bridgesampling](https://github.com/quentingronau/bridgesampling) package.
It is currently in active development and should be considered alpha.

## Installation

TreeStan can be installed from GitHub with:

```r
if(!requireNamespace("remotes", quietly = TRUE))) install.packages("remotes")
remotes::install_github("mariusbarth/TreeStan")
```

## Basic usage
