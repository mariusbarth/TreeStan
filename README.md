
<!-- README.md is generated from README.Rmd. Please edit that file -->

# TreeStan

<!-- badges: start -->

[![Project Status: WIP – Initial development is in progress, but there
has not yet been a stable, usable release suitable for the
public.](https://www.repostatus.org/badges/latest/wip.svg)](https://www.repostatus.org/#wip)
<!-- badges: end -->

TreeStan is an R package for estimating and comparing hierarchical MPT
models. It is aimed at providing convenient user-level functions on top
of [Stan](https://mc-stan.org) and the
[bridgesampling](https://github.com/quentingronau/bridgesampling)
package. It is currently in active development and should be considered
alpha.

## Installation

TreeStan can be installed from GitHub with:

``` r
if(!requireNamespace("remotes", quietly = TRUE))) install.packages("remotes")
remotes::install_github("mariusbarth/TreeStan")
```

``` r
library(TreeStan)

treestan_options(refresh = 0L)
set.seed(42)
```

This vignette illustrates how to estimate latent-trait multinomial
processing tree models with **TreeStan**. We first estimate separate
models for two experimental conditions and then fit both conditions
jointly using a model formula.

## Separate models by condition

The data set contains observations from two experimental conditions.
After importing the data, we convert the condition variable to a factor.

``` r
kuhlmann <- read.csv2(
  system.file("extdata/Kuhlmann_dl7.csv", package = "TreeStan")
) |>
  within({
    ExpCond <- factor(ExpCond, levels = 1:2, labels = LETTERS[1:2])
  })
```

Separate models can be estimated by fitting the same MPT model to each
subset of the data.

``` r
condition_1 <- fit_mpt(
  eqn_file = system.file("extdata/2HTSM_Submodel4.eqn", package = "TreeStan")
  , data   = subset(kuhlmann, ExpCond == "A")
)

condition_2 <- fit_mpt(
  eqn_file = system.file("extdata/2HTSM_Submodel4.eqn", package = "TreeStan")
  , data   = subset(kuhlmann, ExpCond == "B")
)
```

The `summary()` provides a detailed overview of parameter estimates and
posterior-predictive checks.

``` r
summary(condition_1)
#> $mean
#>   parameter      mean      se_mean         sd      2.5%       25%       50%
#> 1         D 0.6126230 0.0003986792 0.02590427 0.5607513 0.5959388 0.6134546
#> 2         d 0.6003608 0.0008628831 0.05279394 0.4969148 0.5648037 0.6001632
#> 3         g 0.5241009 0.0009608757 0.05379900 0.4187987 0.4871972 0.5240488
#> 4         b 0.3642852 0.0008152098 0.04851408 0.2679631 0.3322236 0.3635997
#>         75%     97.5%    n_eff     Rhat
#> 1 0.6298826 0.6606344 4221.780 1.000498
#> 2 0.6374759 0.7010804 3743.382 1.001135
#> 3 0.5616470 0.6269660 3134.830 1.000438
#> 4 0.3959053 0.4636285 3541.578 1.001357
#> 
#> $mu
#>   parameter        mean     se_mean         sd         2.5%         25%
#> 1         D  0.28681184 0.001042349 0.06772657  0.152874211  0.24284900
#> 2         d  0.25670617 0.002257991 0.13810126 -0.007733484  0.16315981
#> 3         g  0.06101742 0.002436191 0.13633376 -0.204967582 -0.03209741
#> 4         b -0.35000318 0.002189712 0.13054583 -0.618985187 -0.43378132
#>           50%        75%       97.5%    n_eff     Rhat
#> 1  0.28833429  0.3315425  0.41419527 4221.744 1.000484
#> 2  0.25376959  0.3517201  0.52751029 3740.682 1.001159
#> 3  0.06031793  0.1551463  0.32382835 3131.728 1.000436
#> 4 -0.34885342 -0.2639601 -0.09129642 3554.283 1.001354
#> 
#> $sigma
#>   parameter      mean     se_mean         sd       2.5%       25%       50%
#> 1         D 0.1634771 0.001827473 0.07631043 0.03417649 0.1084533 0.1585952
#> 2         d 0.4916206 0.004008154 0.19004048 0.15875998 0.3672888 0.4760082
#> 3         g 0.6807198 0.002612786 0.13941370 0.44763701 0.5844912 0.6635651
#> 4         b 0.5829668 0.003695851 0.15615313 0.32146831 0.4726931 0.5669651
#>         75%     97.5%    n_eff     Rhat
#> 1 0.2129785 0.3257254 1743.677 1.002524
#> 2 0.6013129 0.9062909 2248.036 1.001054
#> 3 0.7630012 0.9881237 2847.103 1.000283
#> 4 0.6749522 0.9325375 1785.141 1.001180
#> 
#> $rho
#>             mean     se_mean        sd       2.5%          25%         50%
#> [d,D]  0.1115178 0.011390799 0.3896399 -0.6566244 -0.168489439  0.12291803
#> [g,D] -0.3619443 0.012458137 0.3373578 -0.8887629 -0.616812514 -0.40670250
#> [b,D] -0.1774580 0.014039933 0.3736763 -0.7925507 -0.458022295 -0.20695299
#> [g,d]  0.1921200 0.006879507 0.2838967 -0.3917926  0.008768417  0.20485521
#> [b,d] -0.0358471 0.008883336 0.3085735 -0.6527142 -0.249288012 -0.02726955
#> [b,g]  0.2380770 0.005352584 0.2595865 -0.3018382  0.062641271  0.25717564
#>               75%     97.5%     n_eff     Rhat
#> [d,D]  0.41376700 0.7835574 1170.0878 1.003233
#> [g,D] -0.15795001 0.4016283  733.2892 1.007142
#> [b,D]  0.07077289 0.6190606  708.3714 1.008641
#> [g,d]  0.39517304 0.7064395 1702.9658 1.001397
#> [b,d]  0.18136876 0.5401972 1206.6053 1.004291
#> [b,g]  0.42946659 0.6967258 2351.9992 1.001004
#> 
#> $model_adequacy
#> $model_adequacy$T1
#>   observed replicated p.value
#> 1 0.295448  0.2388449 0.36475
#> 
#> $model_adequacy$T2
#>   observed replicated p.value
#> 1 22.06002   19.74373   0.391
#> 
#> $model_adequacy$individual_T1
#>    observed replicated p.value
#> 1  4.480591   6.085132 0.64500
#> 2  5.027925   6.004670 0.59075
#> 3  9.907398   5.907882 0.22475
#> 4  5.335505   6.224221 0.49475
#> 5  3.816912   5.972265 0.68075
#> 6  8.004259   5.927975 0.34150
#> 7  5.562461   5.993085 0.52525
#> 8  3.750964   6.050038 0.69800
#> 9  4.963631   5.856872 0.54050
#> 10 4.955459   5.992511 0.59300
#> 11 4.732679   6.075857 0.62600
#> 12 3.714782   5.944151 0.71975
#> 13 4.836019   6.033671 0.56475
#> 14 9.517702   6.027659 0.24900
#> 15 7.219947   6.001977 0.37750
#> 16 5.827709   6.039249 0.49825
#> 17 7.006284   6.029145 0.38050
#> 18 8.697020   6.097168 0.29600
#> 19 5.106859   5.959509 0.57800
#> 20 6.508340   6.084743 0.43125
#> 21 4.052653   6.047740 0.68950
#> 22 4.635334   6.022342 0.62075
#> 23 6.881945   5.890482 0.35025
#> 24 5.896414   5.928265 0.49900
#> 
#> 
#> $fixed_effects
#> [1] term      parameter estimate  logBF     BF_10     BF_01    
#> <0 Zeilen> (oder row.names mit Länge 0)
```

In this example the posterior-predictive checks developed by
@klauer_hierarchical_2010 may be reported as
$\bar{T}_1^\mathrm{obs} = .29$, $\bar{T}_1^\mathrm{rep} = .24$,
$p_B = .361$ and $\bar{T}_2^\mathrm{obs} = 21.59$,
$\bar{T}_2^\mathrm{rep} = 19.89$, $p_B = .410$, respectively.

## Multiple conditions

For between-subjects designs, the `formula` argument can be used to
estimate condition-specific parameter values within a single model.
Here, all model parameters are allowed to differ between the two
experimental conditions.

Main effects and interactions can be specified in the formula in the
same way as for `lm()`. Currently, formula predictors must be factors;
support for continuous predictors is planned.

``` r
# We use sum-to-zero contrasts (i.e., effects coding)
options(contrasts = c("contr.sum", "contr.poly"))

all_conditions <- fit_mpt(
  data         = kuhlmann
  , eqn_file   = system.file("extdata/2htsm.eqn", package = "TreeStan")
  , restrictions = list(
      D = c("D1", "D2", "D3")
    , d = c("d1", "d2")
    , g = c("g", "a")
  )
  , formula    = ~ ExpCond
)
```

The `summary()` method reports estimated marginal means on the
probability scale.

``` r
summary(all_conditions)$mean
#>   ExpCond parameter      mean      se_mean         sd        2.5%        25%
#> 1       A         D 0.6099819 0.0006032215 0.02822225 0.553042118 0.59136990
#> 2       A         d 0.6037847 0.0008206727 0.05229186 0.495337053 0.57054615
#> 3       A         b 0.3599799 0.0011601021 0.05032678 0.264848814 0.32452586
#> 4       A         g 0.5174742 0.0013069250 0.05577817 0.407740260 0.48029321
#> 5       B         D 0.1960898 0.0006178829 0.03021011 0.139933235 0.17572836
#> 6       B         d 0.1593219 0.0021547638 0.09703751 0.004162639 0.08688142
#> 7       B         b 0.5517246 0.0011060345 0.04607461 0.460667336 0.52038092
#> 8       B         g 0.6792713 0.0011756348 0.04985009 0.573785768 0.64718699
#>         50%       75%     97.5%    n_eff      Rhat
#> 1 0.6106447 0.6292488 0.6622057 2188.919 1.0000969
#> 2 0.6049096 0.6403150 0.7050299 4060.020 0.9994226
#> 3 0.3588903 0.3935734 0.4620311 1881.940 1.0014186
#> 4 0.5182203 0.5559359 0.6253742 1821.491 1.0013534
#> 5 0.1952398 0.2156368 0.2573138 2390.519 1.0004533
#> 6 0.1534056 0.2201909 0.3718957 2028.056 1.0011301
#> 7 0.5517871 0.5836631 0.6401045 1735.345 0.9995228
#> 8 0.6815623 0.7143489 0.7709045 1797.989 1.0016002
```

Moreover, Bayes Factors for fixed effects are calculated using the
Savage-Dickey density ratio.

``` r
summary(all_conditions)$fixed_effects
#>       term parameter   estimate      logBF        BF_10        BF_01
#> 2 ExpCond1         D  0.5704553 16.2795222 1.175186e+07 8.509291e-08
#> 4 ExpCond1         d  0.7006642  4.0109525 5.519942e+01 1.811613e-02
#> 6 ExpCond1         b -0.2463683  1.4310082 4.182914e+00 2.390678e-01
#> 8 ExpCond1         g -0.2129728  0.1314081 1.140433e+00 8.768598e-01
```

## Extracting model parameters

Parameters may be extracted using the `coef()` method (or its alias
`coefficients()`). An object of class `posterior::rvar` is returned.

``` r
coef(all_conditions, pars = "theta")
#> rvar<4000>[48,4] mean ± sd:
#>        parameter
#> subject D             d             b             g            
#>      1  0.66 ± 0.062  0.42 ± 0.132  0.34 ± 0.129  0.16 ± 0.072 
#>      2  0.61 ± 0.058  0.56 ± 0.134  0.45 ± 0.111  0.37 ± 0.099 
#>      3  0.63 ± 0.059  0.51 ± 0.128  0.36 ± 0.113  0.27 ± 0.095 
#>      4  0.74 ± 0.057  0.56 ± 0.108  0.16 ± 0.107  0.10 ± 0.074 
#>      5  0.62 ± 0.055  0.56 ± 0.120  0.18 ± 0.095  0.52 ± 0.124 
#>      6  0.65 ± 0.053  0.77 ± 0.107  0.27 ± 0.106  0.50 ± 0.153 
#>      7  0.57 ± 0.056  0.57 ± 0.135  0.44 ± 0.106  0.56 ± 0.105 
#>      8  0.68 ± 0.055  0.66 ± 0.107  0.19 ± 0.112  0.40 ± 0.134 
#>      9  0.63 ± 0.056  0.70 ± 0.124  0.12 ± 0.069  0.42 ± 0.170 
#>      10 0.56 ± 0.062  0.61 ± 0.133  0.57 ± 0.101  0.66 ± 0.093 
#>      11 0.60 ± 0.061  0.50 ± 0.137  0.52 ± 0.120  0.45 ± 0.094 
#>      12 0.60 ± 0.054  0.58 ± 0.124  0.39 ± 0.108  0.49 ± 0.110 
#>      13 0.62 ± 0.056  0.60 ± 0.120  0.16 ± 0.086  0.51 ± 0.137 
#>      14 0.55 ± 0.070  0.37 ± 0.149  0.52 ± 0.111  0.48 ± 0.086 
#>      15 0.70 ± 0.064  0.69 ± 0.111  0.37 ± 0.158  0.35 ± 0.121 
#>      16 0.63 ± 0.055  0.74 ± 0.111  0.37 ± 0.112  0.52 ± 0.130 
#>      17 0.69 ± 0.055  0.75 ± 0.104  0.24 ± 0.114  0.40 ± 0.147 
#>      18 0.52 ± 0.066  0.75 ± 0.126  0.74 ± 0.086  0.88 ± 0.071 
#>      19 0.56 ± 0.060  0.62 ± 0.132  0.25 ± 0.088  0.67 ± 0.122 
#>      20 0.54 ± 0.062  0.53 ± 0.142  0.30 ± 0.098  0.73 ± 0.098 
#>      21 0.61 ± 0.061  0.67 ± 0.120  0.44 ± 0.125  0.68 ± 0.113 
#>      22 0.61 ± 0.058  0.73 ± 0.112  0.35 ± 0.114  0.73 ± 0.123 
#>      23 0.59 ± 0.066  0.60 ± 0.126  0.25 ± 0.116  0.77 ± 0.109 
#>      24 0.49 ± 0.069  0.51 ± 0.153  0.56 ± 0.099  0.87 ± 0.061 
#>      25 0.23 ± 0.065  0.17 ± 0.170  0.79 ± 0.064  0.39 ± 0.069 
#>      26 0.33 ± 0.070  0.23 ± 0.180  0.19 ± 0.079  0.25 ± 0.105 
#>      27 0.28 ± 0.067  0.13 ± 0.125  0.45 ± 0.086  0.20 ± 0.069 
#>      28 0.32 ± 0.074  0.11 ± 0.100  0.30 ± 0.092  0.14 ± 0.064 
#>      29 0.25 ± 0.057  0.13 ± 0.112  0.33 ± 0.081  0.45 ± 0.093 
#>      30 0.23 ± 0.054  0.14 ± 0.120  0.39 ± 0.079  0.55 ± 0.090 
#>      31 0.23 ± 0.054  0.19 ± 0.167  0.48 ± 0.079  0.58 ± 0.083 
#>      32 0.21 ± 0.049  0.14 ± 0.124  0.40 ± 0.073  0.60 ± 0.088 
#>      33 0.20 ± 0.050  0.12 ± 0.114  0.62 ± 0.070  0.56 ± 0.073 
#>      34 0.11 ± 0.042  0.15 ± 0.149  0.92 ± 0.035  0.94 ± 0.032 
#>      35 0.17 ± 0.054  0.15 ± 0.137  0.31 ± 0.073  0.90 ± 0.060 
#>      36 0.24 ± 0.057  0.19 ± 0.162  0.32 ± 0.079  0.62 ± 0.099 
#>      37 0.17 ± 0.046  0.13 ± 0.120  0.64 ± 0.066  0.67 ± 0.071 
#>      38 0.23 ± 0.060  0.17 ± 0.143  0.37 ± 0.085  0.71 ± 0.085 
#>      39 0.19 ± 0.046  0.15 ± 0.128  0.52 ± 0.073  0.68 ± 0.077 
#>      40 0.19 ± 0.048  0.19 ± 0.165  0.52 ± 0.072  0.74 ± 0.075 
#>      41 0.13 ± 0.043  0.12 ± 0.112  0.84 ± 0.049  0.87 ± 0.043 
#>      42 0.12 ± 0.042  0.15 ± 0.138  0.74 ± 0.057  0.95 ± 0.030 
#>      43 0.11 ± 0.040  0.14 ± 0.133  0.87 ± 0.042  0.94 ± 0.029 
#>      44 0.20 ± 0.053  0.21 ± 0.170  0.45 ± 0.078  0.81 ± 0.072 
#>      45 0.12 ± 0.045  0.15 ± 0.138  0.70 ± 0.062  0.98 ± 0.022 
#>      46 0.11 ± 0.043  0.15 ± 0.139  0.69 ± 0.062  0.98 ± 0.021 
#>      47 0.19 ± 0.052  0.17 ± 0.158  0.74 ± 0.062  0.73 ± 0.064 
#>      48 0.16 ± 0.048  0.17 ± 0.143  0.62 ± 0.070  0.89 ± 0.048
```
