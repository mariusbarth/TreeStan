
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
coef(condition_1, pars = "mean")
#> rvar<4000>[1,4] mean ± sd:
#>          parameter
#> condition D             d             g             b            
#>      [1,] 0.61 ± 0.025  0.60 ± 0.052  0.52 ± 0.052  0.36 ± 0.049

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
#> 1         D 0.6132013 0.0004007137 0.02457507 0.5652753 0.5967745 0.6139843
#> 2         d 0.5993884 0.0008668316 0.05192652 0.4943102 0.5644863 0.6007054
#> 3         g 0.5218409 0.0009634800 0.05186507 0.4167013 0.4875613 0.5240501
#> 4         b 0.3641986 0.0008180973 0.04870666 0.2663291 0.3315180 0.3643471
#>         75%     97.5%    n_eff      Rhat
#> 1 0.6295148 0.6602857 3761.154 1.0001540
#> 2 0.6334558 0.6993158 3588.467 1.0006816
#> 3 0.5571093 0.6236517 2897.774 0.9996407
#> 4 0.3972440 0.4619350 3544.595 0.9998900
#> 
#> $mu
#>   parameter        mean     se_mean         sd        2.5%         25%
#> 1         D  0.28826472 0.001046670 0.06430438  0.16435795  0.24500709
#> 2         d  0.25409626 0.002268788 0.13584162 -0.01426264  0.16235361
#> 3         g  0.05521026 0.002439931 0.13127871 -0.21033970 -0.03118417
#> 4         b -0.35026504 0.002209587 0.13110324 -0.62395352 -0.43572549
#>           50%        75%       97.5%    n_eff      Rhat
#> 1  0.28971876  0.3305686  0.41324289 3774.520 1.0001460
#> 2  0.25517330  0.3410202  0.52243372 3584.908 1.0006630
#> 3  0.06032128  0.1436443  0.31508559 2894.899 0.9996376
#> 4 -0.34686294 -0.2604872 -0.09555997 3520.503 0.9999110
#> 
#> $sigma
#>   parameter      mean     se_mean         sd       2.5%       25%       50%
#> 1         D 0.1651828 0.001775383 0.07551484 0.03534409 0.1098680 0.1591151
#> 2         d 0.4923275 0.004235811 0.19097162 0.15701539 0.3628626 0.4756444
#> 3         g 0.6780803 0.002831159 0.14201369 0.43974419 0.5762656 0.6649113
#> 4         b 0.5864929 0.003488300 0.15318899 0.33935783 0.4755709 0.5690068
#>         75%     97.5%    n_eff     Rhat
#> 1 0.2130356 0.3244935 1809.174 1.000958
#> 2 0.6071703 0.9152251 2032.659 1.003000
#> 3 0.7637374 0.9889753 2516.123 1.000120
#> 4 0.6774638 0.9361611 1928.534 1.001031
#> 
#> $rho
#>              mean     se_mean        sd       2.5%         25%         50%
#> [d,D]  0.12910907 0.011350033 0.3844837 -0.6335295 -0.15445278  0.14645703
#> [g,D] -0.37802033 0.014313781 0.3356509 -0.8903220 -0.63461335 -0.42264016
#> [b,D] -0.23001671 0.013667702 0.3478991 -0.7830775 -0.49543793 -0.27407111
#> [g,d]  0.18152996 0.008005890 0.2899068 -0.3937733 -0.01430055  0.19004754
#> [b,d] -0.02420548 0.008132509 0.3024364 -0.5972896 -0.24238223 -0.01799831
#> [b,g]  0.24262744 0.005974325 0.2520668 -0.2830929  0.07348265  0.25100430
#>                75%     97.5%     n_eff     Rhat
#> [d,D]  0.424831296 0.8017983 1147.5237 1.001190
#> [g,D] -0.166297417 0.3662404  549.8786 1.000011
#> [b,D] -0.006376013 0.5518538  647.9114 1.003251
#> [g,d]  0.389351611 0.7133694 1311.2862 1.000907
#> [b,d]  0.183463601 0.5545884 1382.9893 1.002586
#> [b,g]  0.428315566 0.6890275 1780.1383 1.001380
#> 
#> $model_adequacy
#> $model_adequacy$T1
#>    observed replicated p.value
#> 1 0.2931261  0.2393306 0.35925
#> 
#> $model_adequacy$T2
#>   observed replicated p.value
#> 1 21.95607   19.69331  0.3965
#> 
#> $model_adequacy$individual_T1
#>    observed replicated p.value
#> 1  4.481945   5.939184 0.62025
#> 2  4.994914   5.977116 0.58800
#> 3  9.675878   6.092317 0.24650
#> 4  5.212912   6.027765 0.50600
#> 5  3.714080   5.954897 0.69150
#> 6  7.952116   6.065684 0.35475
#> 7  5.607664   5.970979 0.52300
#> 8  3.782824   5.935882 0.68225
#> 9  5.138635   5.945094 0.52425
#> 10 5.060328   5.916708 0.57850
#> 11 4.758915   5.938890 0.61225
#> 12 3.664487   5.932479 0.73400
#> 13 4.847834   6.046084 0.56650
#> 14 9.623490   6.120979 0.24600
#> 15 7.343263   6.119994 0.38275
#> 16 5.882478   6.022224 0.49000
#> 17 6.986445   5.932957 0.38900
#> 18 8.531017   5.964290 0.29300
#> 19 5.046176   6.090354 0.57250
#> 20 6.489171   5.954154 0.42375
#> 21 4.164985   5.947220 0.66850
#> 22 4.596012   6.043387 0.62575
#> 23 6.762739   6.079036 0.36050
#> 24 5.862220   6.136093 0.50950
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

We use sum-to-zero contrasts, also known as effect coding. Main effects
and interactions can be specified in the formula in the same way as for
`lm()`. Currently, formula predictors must be factors; support for
continuous predictors is planned.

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
#> 1       A         D 0.6095266 0.0005256257 0.02857381 0.552749441 0.59068043
#> 2       A         d 0.6038939 0.0008135544 0.05040347 0.501799571 0.57099667
#> 3       A         b 0.3606884 0.0009308325 0.05019779 0.263527579 0.32677127
#> 4       A         g 0.5174456 0.0010641733 0.05759142 0.406287183 0.47865963
#> 5       B         D 0.1964596 0.0004909314 0.03091140 0.135835036 0.17647967
#> 6       B         d 0.1570663 0.0016815947 0.09521333 0.004499972 0.08452398
#> 7       B         b 0.5517539 0.0008403754 0.04510397 0.461800166 0.52289290
#> 8       B         g 0.6784535 0.0009150908 0.04958983 0.578698691 0.64670077
#>         50%       75%     97.5%    n_eff      Rhat
#> 1 0.6103389 0.6288330 0.6642044 2955.175 1.0003335
#> 2 0.6043102 0.6369184 0.7021556 3838.377 0.9997060
#> 3 0.3600646 0.3945047 0.4579255 2908.212 0.9994996
#> 4 0.5178800 0.5566994 0.6305349 2928.807 1.0005951
#> 5 0.1958172 0.2161421 0.2584481 3964.567 0.9994092
#> 6 0.1519018 0.2182512 0.3584008 3205.921 0.9997733
#> 7 0.5523768 0.5818841 0.6420675 2880.600 0.9998329
#> 8 0.6800854 0.7142475 0.7682481 2936.681 1.0006971
```

Moreover, Bayes Factors for fixed effects are calculated using the
Savage-Dickey density ratio.

``` r
summary(all_conditions)$fixed_effects
#>       term parameter   estimate       logBF        BF_10        BF_01
#> 2 ExpCond1         D  0.5693400 -16.6101238 1.635630e+07 6.113852e-08
#> 4 ExpCond1         d  0.7032557  -3.8316132 4.613691e+01 2.167462e-02
#> 6 ExpCond1         b -0.2454373  -1.4073445 4.085093e+00 2.447925e-01
#> 8 ExpCond1         g -0.2118162   0.0121261 9.879471e-01 1.012200e+00
```

## Extracting model parameters

Parameters may be extracted using the `coef()` method (or its alias
`coefficients()`).

``` r
coef(all_conditions, pars = "theta")
#> rvar<4000>[48,4] mean ± sd:
#>        parameter
#> subject D              d              b              g             
#>      1  0.660 ± 0.062  0.415 ± 0.129  0.343 ± 0.124  0.161 ± 0.072 
#>      2  0.610 ± 0.059  0.554 ± 0.128  0.454 ± 0.111  0.365 ± 0.101 
#>      3  0.629 ± 0.057  0.512 ± 0.125  0.362 ± 0.111  0.270 ± 0.092 
#>      4  0.738 ± 0.056  0.559 ± 0.106  0.151 ± 0.105  0.098 ± 0.074 
#>      5  0.622 ± 0.056  0.563 ± 0.124  0.186 ± 0.096  0.525 ± 0.126 
#>      6  0.653 ± 0.053  0.771 ± 0.107  0.273 ± 0.105  0.508 ± 0.153 
#>      7  0.572 ± 0.056  0.568 ± 0.130  0.444 ± 0.103  0.561 ± 0.104 
#>      8  0.683 ± 0.054  0.657 ± 0.108  0.193 ± 0.111  0.395 ± 0.136 
#>      9  0.626 ± 0.055  0.691 ± 0.126  0.121 ± 0.070  0.429 ± 0.174 
#>      10 0.558 ± 0.060  0.612 ± 0.134  0.573 ± 0.102  0.662 ± 0.094 
#>      11 0.604 ± 0.062  0.500 ± 0.135  0.520 ± 0.123  0.451 ± 0.094 
#>      12 0.603 ± 0.055  0.582 ± 0.127  0.385 ± 0.110  0.489 ± 0.111 
#>      13 0.619 ± 0.056  0.597 ± 0.122  0.160 ± 0.085  0.511 ± 0.135 
#>      14 0.556 ± 0.069  0.364 ± 0.148  0.514 ± 0.112  0.477 ± 0.086 
#>      15 0.698 ± 0.062  0.691 ± 0.110  0.371 ± 0.156  0.354 ± 0.125 
#>      16 0.637 ± 0.056  0.736 ± 0.113  0.373 ± 0.112  0.514 ± 0.133 
#>      17 0.687 ± 0.055  0.751 ± 0.104  0.240 ± 0.115  0.395 ± 0.149 
#>      18 0.519 ± 0.066  0.756 ± 0.125  0.740 ± 0.085  0.877 ± 0.070 
#>      19 0.558 ± 0.060  0.618 ± 0.136  0.246 ± 0.086  0.669 ± 0.120 
#>      20 0.540 ± 0.061  0.530 ± 0.139  0.301 ± 0.099  0.735 ± 0.100 
#>      21 0.607 ± 0.060  0.668 ± 0.120  0.440 ± 0.121  0.675 ± 0.108 
#>      22 0.605 ± 0.057  0.737 ± 0.112  0.354 ± 0.113  0.731 ± 0.121 
#>      23 0.589 ± 0.063  0.604 ± 0.126  0.251 ± 0.115  0.772 ± 0.107 
#>      24 0.493 ± 0.069  0.513 ± 0.153  0.562 ± 0.100  0.870 ± 0.062 
#>      25 0.232 ± 0.065  0.169 ± 0.173  0.787 ± 0.063  0.386 ± 0.069 
#>      26 0.323 ± 0.071  0.223 ± 0.179  0.191 ± 0.081  0.255 ± 0.104 
#>      27 0.281 ± 0.066  0.130 ± 0.124  0.452 ± 0.087  0.202 ± 0.067 
#>      28 0.321 ± 0.074  0.110 ± 0.101  0.302 ± 0.094  0.142 ± 0.063 
#>      29 0.250 ± 0.059  0.125 ± 0.107  0.331 ± 0.081  0.455 ± 0.091 
#>      30 0.232 ± 0.055  0.140 ± 0.121  0.394 ± 0.080  0.547 ± 0.090 
#>      31 0.226 ± 0.054  0.192 ± 0.166  0.483 ± 0.077  0.584 ± 0.084 
#>      32 0.208 ± 0.051  0.138 ± 0.124  0.401 ± 0.074  0.604 ± 0.087 
#>      33 0.198 ± 0.051  0.121 ± 0.112  0.616 ± 0.070  0.564 ± 0.075 
#>      34 0.114 ± 0.041  0.148 ± 0.144  0.921 ± 0.036  0.936 ± 0.031 
#>      35 0.173 ± 0.054  0.153 ± 0.131  0.309 ± 0.073  0.900 ± 0.062 
#>      36 0.238 ± 0.058  0.191 ± 0.163  0.317 ± 0.080  0.622 ± 0.097 
#>      37 0.171 ± 0.046  0.125 ± 0.120  0.637 ± 0.066  0.669 ± 0.070 
#>      38 0.232 ± 0.062  0.172 ± 0.139  0.368 ± 0.084  0.713 ± 0.083 
#>      39 0.191 ± 0.049  0.143 ± 0.126  0.522 ± 0.072  0.682 ± 0.076 
#>      40 0.191 ± 0.048  0.183 ± 0.166  0.518 ± 0.074  0.743 ± 0.073 
#>      41 0.131 ± 0.043  0.113 ± 0.110  0.843 ± 0.048  0.871 ± 0.043 
#>      42 0.124 ± 0.041  0.152 ± 0.139  0.738 ± 0.058  0.949 ± 0.031 
#>      43 0.113 ± 0.040  0.138 ± 0.131  0.875 ± 0.043  0.944 ± 0.029 
#>      44 0.198 ± 0.052  0.210 ± 0.171  0.445 ± 0.077  0.815 ± 0.071 
#>      45 0.119 ± 0.045  0.153 ± 0.137  0.703 ± 0.061  0.975 ± 0.022 
#>      46 0.112 ± 0.043  0.146 ± 0.136  0.686 ± 0.060  0.977 ± 0.021 
#>      47 0.188 ± 0.053  0.174 ± 0.159  0.744 ± 0.063  0.726 ± 0.063 
#>      48 0.165 ± 0.048  0.169 ± 0.144  0.618 ± 0.069  0.891 ± 0.048
```
