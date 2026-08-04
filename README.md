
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
#>      [1,] 0.61 ± 0.026  0.60 ± 0.052  0.52 ± 0.053  0.36 ± 0.048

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
#> 1         D 0.6145242 0.0004147808 0.02545597 0.5598509 0.5984659 0.6153899
#> 2         d 0.6127844 0.0011003993 0.06002314 0.4991368 0.5737775 0.6130715
#> 3         g 0.5251026 0.0012219938 0.06437731 0.3967034 0.4834340 0.5256313
#> 4         b 0.3432691 0.0010527821 0.05642459 0.2333753 0.3056556 0.3438334
#>         75%     97.5%    n_eff      Rhat
#> 1 0.6319173 0.6620101 3766.537 0.9996748
#> 2 0.6515796 0.7325789 2975.342 0.9998516
#> 3 0.5676283 0.6511340 2775.413 1.0003643
#> 4 0.3805606 0.4530353 2872.499 0.9999620
#> 
#> $mu
#>   parameter        mean     se_mean         sd         2.5%         25%
#> 1         D  0.29176584 0.001082747 0.06660585  0.150591105  0.24937830
#> 2         d  0.29033332 0.002942796 0.15982398 -0.002163754  0.18599966
#> 3         g  0.06381989 0.003115882 0.16405963 -0.261889327 -0.04153663
#> 4         b -0.40856195 0.002926613 0.15625049 -0.727776357 -0.50820272
#>          50%        75%      97.5%    n_eff      Rhat
#> 1  0.2933951  0.3369357  0.4179552 3784.169 0.9996877
#> 2  0.2873336  0.3895886  0.6206313 2949.602 0.9998441
#> 3  0.0642924  0.1703391  0.3883839 2772.309 1.0003846
#> 4 -0.4020234 -0.3040089 -0.1179962 2850.441 0.9999718
#> 
#> $sigma
#>   parameter      mean     se_mean         sd       2.5%       25%       50%
#> 1         D 0.1633465 0.001903044 0.07504856 0.03291516 0.1113737 0.1578298
#> 2         d 0.4981571 0.004792768 0.19463817 0.15363440 0.3639070 0.4841892
#> 3         g 0.6864888 0.003098995 0.14551294 0.44631744 0.5809763 0.6709492
#> 4         b 0.5934518 0.003679409 0.15394618 0.34032237 0.4855886 0.5773388
#>         75%     97.5%    n_eff     Rhat
#> 1 0.2109194 0.3235669 1555.202 1.000011
#> 2 0.6164814 0.9126295 1649.237 1.001048
#> 3 0.7770497 1.0106282 2204.761 1.002043
#> 4 0.6848848 0.9439216 1750.579 1.000972
#> 
#> $rho
#>              mean     se_mean        sd       2.5%          25%         50%
#> [d,D]  0.13132435 0.011090478 0.3767463 -0.6023989 -0.135692082  0.14027442
#> [g,D] -0.37336677 0.015133535 0.3408450 -0.8911469 -0.627996218 -0.42127170
#> [b,D] -0.21869122 0.013878191 0.3575113 -0.8048224 -0.492731535 -0.25014914
#> [g,d]  0.18974440 0.008618597 0.2893580 -0.4053546 -0.005902142  0.20041698
#> [b,d] -0.02106893 0.008957915 0.3092966 -0.6342858 -0.238994111 -0.01230522
#> [b,g]  0.24672345 0.005407630 0.2516061 -0.2709530  0.081384024  0.25798310
#>               75%     97.5%     n_eff     Rhat
#> [d,D]  0.41463178 0.8146513 1153.9781 1.001066
#> [g,D] -0.16348342 0.4138395  507.2630 1.008028
#> [b,D]  0.01779902 0.5513116  663.6114 1.002588
#> [g,d]  0.39823177 0.7154983 1127.1921 1.003746
#> [b,d]  0.20292896 0.5502096 1192.1655 1.001935
#> [b,g]  0.42840442 0.6896745 2164.8525 1.001536
#> 
#> $adequacy
#> $adequacy$T1
#>    observed replicated p.value
#> 1 0.2922732  0.2371004   0.361
#> 
#> $adequacy$T2
#>   observed replicated p.value
#> 1 21.59068    19.8911    0.41
#> 
#> $adequacy$individual_T1
#>    observed replicated p.value
#> 1  4.416939   5.975605 0.64625
#> 2  4.989644   6.019794 0.59725
#> 3  9.855015   5.941412 0.23525
#> 4  5.205628   5.951905 0.49875
#> 5  3.786059   5.876281 0.69450
#> 6  7.884322   6.020806 0.34725
#> 7  5.543702   6.040776 0.53975
#> 8  3.833983   6.082584 0.69250
#> 9  5.070052   5.819592 0.52125
#> 10 4.904182   5.925409 0.58850
#> 11 4.642078   6.016209 0.62750
#> 12 3.703160   5.968020 0.72750
#> 13 4.797944   6.074018 0.57450
#> 14 9.550011   6.022043 0.24150
#> 15 7.283494   5.973092 0.38425
#> 16 5.967125   5.900416 0.47225
#> 17 6.811010   5.943112 0.39675
#> 18 8.546567   5.886209 0.30275
#> 19 4.999284   6.115939 0.57875
#> 20 6.473572   6.097636 0.43450
#> 21 4.192444   5.963505 0.66375
#> 22 4.657894   6.070987 0.61775
#> 23 6.855962   6.088376 0.36475
#> 24 5.844537   6.005801 0.50250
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
#> 1       A         D 0.6129793 0.0005819791 0.02941667 0.554031482 0.59380807
#> 2       A         d 0.6162328 0.0010081824 0.06002027 0.494502812 0.57810786
#> 3       A         b 0.3390471 0.0012420965 0.05607016 0.231350297 0.30137822
#> 4       A         g 0.5236126 0.0016415139 0.07360794 0.377912088 0.47394445
#> 5       B         D 0.1891871 0.0006412724 0.03209374 0.127319337 0.16691400
#> 6       B         d 0.1413794 0.0017903520 0.09591270 0.003577066 0.06955328
#> 7       B         b 0.5597016 0.0012296102 0.05308936 0.453449336 0.52335701
#> 8       B         g 0.7230945 0.0013704235 0.05959082 0.595908960 0.68460447
#>         50%       75%     97.5%    n_eff      Rhat
#> 1 0.6133765 0.6333991 0.6685730 2554.891 0.9998555
#> 2 0.6164589 0.6544287 0.7341607 3544.195 0.9994120
#> 3 0.3381870 0.3763083 0.4479214 2037.759 1.0004895
#> 4 0.5244047 0.5738098 0.6648635 2010.760 1.0008794
#> 5 0.1888769 0.2107693 0.2530941 2504.699 1.0007209
#> 6 0.1254392 0.1978009 0.3676142 2869.957 1.0001351
#> 7 0.5608576 0.5958346 0.6630607 1864.147 1.0022640
#> 8 0.7269936 0.7639226 0.8304299 1890.816 1.0032822
```

Moreover, Bayes Factors for fixed effects are calculated using the
Savage-Dickey density ratio.

``` r
summary(all_conditions)$fixed_effects
#>       term parameter   estimate       logBF        BF_10        BF_01
#> 2 ExpCond1         D  0.5668914 -13.2963286 5.950071e+05 1.680652e-06
#> 4 ExpCond1         d  0.7085986  -4.0594040 5.793977e+01 1.725930e-02
#> 6 ExpCond1         b -0.2463860  -1.3310531 3.785027e+00 2.641989e-01
#> 8 ExpCond1         g -0.2080634   0.1651119 8.477988e-01 1.179525e+00
```

## Extracting model parameters

Parameters may be extracted using the `coef()` method (or its alias
`coefficients()`).

``` r
coef(all_conditions, pars = "theta")
#> rvar<4000>[48,4] mean ± sd:
#>        parameter
#> subject D             d             b             g            
#>      1  0.66 ± 0.064  0.42 ± 0.132  0.34 ± 0.128  0.16 ± 0.074 
#>      2  0.61 ± 0.057  0.56 ± 0.128  0.45 ± 0.111  0.37 ± 0.098 
#>      3  0.63 ± 0.060  0.52 ± 0.131  0.37 ± 0.112  0.27 ± 0.095 
#>      4  0.74 ± 0.056  0.56 ± 0.108  0.15 ± 0.106  0.10 ± 0.076 
#>      5  0.62 ± 0.056  0.56 ± 0.126  0.18 ± 0.096  0.53 ± 0.128 
#>      6  0.65 ± 0.053  0.77 ± 0.107  0.27 ± 0.103  0.50 ± 0.152 
#>      7  0.57 ± 0.059  0.57 ± 0.132  0.44 ± 0.105  0.56 ± 0.104 
#>      8  0.68 ± 0.055  0.66 ± 0.105  0.19 ± 0.110  0.39 ± 0.131 
#>      9  0.63 ± 0.056  0.69 ± 0.124  0.12 ± 0.069  0.43 ± 0.176 
#>      10 0.56 ± 0.059  0.61 ± 0.131  0.57 ± 0.104  0.66 ± 0.095 
#>      11 0.60 ± 0.063  0.50 ± 0.138  0.52 ± 0.123  0.45 ± 0.095 
#>      12 0.60 ± 0.056  0.58 ± 0.124  0.39 ± 0.111  0.49 ± 0.112 
#>      13 0.62 ± 0.056  0.60 ± 0.120  0.16 ± 0.087  0.51 ± 0.136 
#>      14 0.56 ± 0.068  0.37 ± 0.152  0.52 ± 0.110  0.48 ± 0.085 
#>      15 0.70 ± 0.063  0.69 ± 0.112  0.37 ± 0.159  0.35 ± 0.122 
#>      16 0.64 ± 0.054  0.74 ± 0.111  0.38 ± 0.114  0.51 ± 0.133 
#>      17 0.69 ± 0.054  0.75 ± 0.103  0.24 ± 0.110  0.40 ± 0.149 
#>      18 0.52 ± 0.067  0.75 ± 0.125  0.74 ± 0.086  0.88 ± 0.070 
#>      19 0.56 ± 0.059  0.62 ± 0.133  0.25 ± 0.089  0.67 ± 0.120 
#>      20 0.54 ± 0.062  0.53 ± 0.139  0.30 ± 0.098  0.73 ± 0.098 
#>      21 0.61 ± 0.061  0.67 ± 0.117  0.44 ± 0.124  0.68 ± 0.115 
#>      22 0.61 ± 0.057  0.74 ± 0.111  0.35 ± 0.113  0.73 ± 0.123 
#>      23 0.59 ± 0.062  0.60 ± 0.126  0.25 ± 0.114  0.77 ± 0.108 
#>      24 0.49 ± 0.068  0.51 ± 0.153  0.56 ± 0.100  0.87 ± 0.063 
#>      25 0.23 ± 0.063  0.17 ± 0.172  0.79 ± 0.064  0.39 ± 0.068 
#>      26 0.33 ± 0.070  0.22 ± 0.177  0.19 ± 0.080  0.25 ± 0.104 
#>      27 0.28 ± 0.066  0.13 ± 0.118  0.45 ± 0.085  0.20 ± 0.069 
#>      28 0.32 ± 0.073  0.11 ± 0.101  0.30 ± 0.094  0.14 ± 0.065 
#>      29 0.25 ± 0.059  0.13 ± 0.107  0.33 ± 0.080  0.46 ± 0.092 
#>      30 0.23 ± 0.055  0.13 ± 0.117  0.39 ± 0.080  0.55 ± 0.088 
#>      31 0.23 ± 0.055  0.19 ± 0.166  0.48 ± 0.078  0.58 ± 0.084 
#>      32 0.21 ± 0.051  0.14 ± 0.123  0.40 ± 0.073  0.60 ± 0.088 
#>      33 0.20 ± 0.050  0.12 ± 0.114  0.62 ± 0.071  0.56 ± 0.073 
#>      34 0.11 ± 0.042  0.15 ± 0.149  0.92 ± 0.036  0.93 ± 0.032 
#>      35 0.17 ± 0.053  0.15 ± 0.132  0.31 ± 0.073  0.90 ± 0.059 
#>      36 0.24 ± 0.058  0.19 ± 0.157  0.31 ± 0.081  0.62 ± 0.099 
#>      37 0.17 ± 0.045  0.12 ± 0.119  0.64 ± 0.066  0.67 ± 0.070 
#>      38 0.23 ± 0.063  0.17 ± 0.136  0.37 ± 0.085  0.71 ± 0.083 
#>      39 0.19 ± 0.047  0.14 ± 0.130  0.52 ± 0.072  0.68 ± 0.078 
#>      40 0.19 ± 0.048  0.18 ± 0.161  0.52 ± 0.072  0.74 ± 0.074 
#>      41 0.13 ± 0.042  0.11 ± 0.112  0.84 ± 0.048  0.87 ± 0.043 
#>      42 0.12 ± 0.042  0.15 ± 0.134  0.74 ± 0.058  0.95 ± 0.032 
#>      43 0.11 ± 0.040  0.14 ± 0.137  0.87 ± 0.043  0.94 ± 0.030 
#>      44 0.20 ± 0.052  0.20 ± 0.170  0.44 ± 0.076  0.81 ± 0.070 
#>      45 0.12 ± 0.045  0.15 ± 0.138  0.70 ± 0.061  0.97 ± 0.022 
#>      46 0.11 ± 0.043  0.14 ± 0.138  0.68 ± 0.061  0.98 ± 0.021 
#>      47 0.19 ± 0.051  0.17 ± 0.160  0.74 ± 0.064  0.73 ± 0.065 
#>      48 0.17 ± 0.048  0.17 ± 0.143  0.62 ± 0.069  0.89 ± 0.049
```
