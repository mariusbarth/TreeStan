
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
  model = system.file("extdata/2HTSM_Submodel4.eqn", package = "TreeStan")
  , data   = subset(kuhlmann, ExpCond == "A")
)

condition_2 <- fit_mpt(
  model = system.file("extdata/2HTSM_Submodel4.eqn", package = "TreeStan")
  , data   = subset(kuhlmann, ExpCond == "B")
)
```

The `summary()` provides a detailed overview of parameter estimates and
posterior-predictive checks.

``` r
summary(condition_1)
#> TreeStan summary
#> 
#> Reference-grid mean probabilities E[θ|x]
#>  parameter  mean    sd  2.5% 97.5% n_eff  Rhat
#>          D 0.613 0.026 0.562 0.662  3752 0.999
#>          d 0.601 0.051 0.498 0.699  3549 1.000
#>          g 0.524 0.051 0.424 0.622  2950 1.000
#>          b 0.364 0.048 0.268 0.459  2755 1.000
#> 
#> Reference-grid probit predictors η(x)
#>  parameter   mean    sd   2.5%  97.5% n_eff  Rhat
#>          D  0.289 0.067  0.155  0.418  3773 0.999
#>          d  0.258 0.134 -0.005  0.522  3542 1.000
#>          g  0.061 0.130 -0.192  0.310  2956 1.000
#>          b -0.351 0.129 -0.619 -0.103  2737 1.001
#> 
#> Random-effect standard deviations σ
#>  parameter        term  mean    sd  2.5% 97.5% n_eff  Rhat
#>          D (Intercept) 0.169 0.078 0.036 0.339  1585 1.003
#>          d (Intercept) 0.499 0.199 0.151 0.917  1770 1.000
#>          g (Intercept) 0.685 0.144 0.436 1.006  2895 1.000
#>          b (Intercept) 0.608 0.162 0.337 0.976  1837 1.001
#> 
#> Random-effect correlations ρ
#>         mean    sd   2.5% 97.5% n_eff  Rhat
#> [d,D]  0.125 0.390 -0.656 0.808  1081 1.004
#> [g,D] -0.381 0.340 -0.905 0.375   646 1.009
#> [b,D] -0.200 0.365 -0.806 0.577   578 1.008
#> [g,d]  0.191 0.293 -0.419 0.712  1337 1.002
#> [b,d] -0.037 0.306 -0.646 0.527  1163 1.002
#> [b,g]  0.247 0.256 -0.273 0.713  2022 1.003
#> 
#> Posterior predictive checks
#>    observed replicated p.value
#> T1     0.29       0.24    .364
#> T2    21.93      19.88    .391
#> 
#> Use print(x, individual = TRUE) to show individual T1 checks.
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
same way as for `lm()`. It is possible to include both categorical and
continuous predictors for MPT parameters.

``` r
# We use sum-to-zero contrasts (i.e., effects coding)
options(contrasts = c("contr.sum", "contr.poly"))

all_conditions <- fit_mpt(
  model = system.file("extdata/2htsm.eqn", package = "TreeStan")
  , data = kuhlmann
  , restrictions = list(
      D = c("D1", "D2", "D3")
    , d = c("d1", "d2")
    , g = c("g", "a")
  )
  , formula = ~ ExpCond
)
```

The `summary()` method reports estimated marginal means on the
probability scale.

``` r
summary(all_conditions)$mean
#>   ExpCond parameter      mean      se_mean         sd        2.5%     97.5%
#> 1       A         D 0.6102073 0.0005437876 0.02934482 0.550526388 0.6666847
#> 2       A         d 0.6065608 0.0007990372 0.05379896 0.492459682 0.7105046
#> 3       A         g 0.5170579 0.0011784780 0.05964587 0.397811022 0.6345003
#> 4       A         b 0.3626571 0.0009078879 0.04814896 0.270040265 0.4589610
#> 5       B         D 0.2053261 0.0004834720 0.02848558 0.152066382 0.2627717
#> 6       B         d 0.1453572 0.0019132777 0.09364154 0.002054746 0.3526435
#> 7       B         g 0.6656290 0.0008738335 0.04855271 0.566781752 0.7544739
#> 8       B         b 0.5443482 0.0008475946 0.04607774 0.452216572 0.6304325
#>      n_eff      Rhat
#> 1 2912.087 1.0007297
#> 2 4533.292 1.0002362
#> 3 2561.638 0.9995462
#> 4 2812.609 1.0003160
#> 5 3471.424 0.9999793
#> 6 2395.417 1.0009337
#> 7 3087.235 0.9997238
#> 8 2955.329 1.0012335
```

Moreover, Bayes Factors for fixed effects are calculated using the
Savage-Dickey density ratio.

``` r
summary(all_conditions)$fixed_effects
#>       term parameter   estimate      logBF        BF_10        BF_01
#> 2 ExpCond1         D  0.5538035 17.4234559 3.689018e+07 2.710749e-08
#> 4 ExpCond1         d  0.7451897  5.7451219 3.126617e+02 3.198345e-03
#> 6 ExpCond1         g -0.1942126 -0.3080752 7.348600e-01 1.360803e+00
#> 8 ExpCond1         b -0.2331915  1.0049189 2.731686e+00 3.660743e-01
```

## Extracting model parameters

Parameters may be extracted using the `coef()` method (or its alias
`coefficients()`). An object of class `posterior::rvar` is returned.

``` r
coef(all_conditions, pars = "theta")
#> rvar<4000>[48,4] mean ± sd:
#>        parameter
#> subject D              d              g              b             
#>    [1,] 0.661 ± 0.065  0.421 ± 0.133  0.158 ± 0.072  0.346 ± 0.122 
#>    [2,] 0.608 ± 0.060  0.557 ± 0.132  0.368 ± 0.098  0.455 ± 0.112 
#>    [3,] 0.627 ± 0.061  0.514 ± 0.126  0.266 ± 0.095  0.365 ± 0.110 
#>    [4,] 0.737 ± 0.058  0.564 ± 0.111  0.096 ± 0.074  0.162 ± 0.106 
#>    [5,] 0.622 ± 0.058  0.565 ± 0.123  0.527 ± 0.126  0.192 ± 0.096 
#>    [6,] 0.654 ± 0.053  0.775 ± 0.107  0.506 ± 0.157  0.273 ± 0.104 
#>    [7,] 0.571 ± 0.061  0.570 ± 0.131  0.563 ± 0.103  0.445 ± 0.104 
#>    [8,] 0.684 ± 0.058  0.660 ± 0.108  0.397 ± 0.137  0.201 ± 0.110 
#>    [9,] 0.625 ± 0.058  0.697 ± 0.120  0.421 ± 0.175  0.125 ± 0.070 
#>   [10,] 0.558 ± 0.062  0.612 ± 0.134  0.664 ± 0.094  0.573 ± 0.101 
#>   [11,] 0.606 ± 0.064  0.502 ± 0.136  0.450 ± 0.093  0.518 ± 0.120 
#>   [12,] 0.601 ± 0.057  0.582 ± 0.123  0.488 ± 0.112  0.387 ± 0.109 
#>   [13,] 0.616 ± 0.057  0.602 ± 0.122  0.512 ± 0.137  0.168 ± 0.086 
#>   [14,] 0.554 ± 0.073  0.369 ± 0.154  0.477 ± 0.087  0.518 ± 0.108 
#>   [15,] 0.703 ± 0.063  0.688 ± 0.111  0.348 ± 0.128  0.361 ± 0.153 
#>   [16,] 0.636 ± 0.056  0.735 ± 0.113  0.518 ± 0.135  0.374 ± 0.112 
#>   [17,] 0.688 ± 0.055  0.755 ± 0.104  0.394 ± 0.152  0.243 ± 0.112 
#>   [18,] 0.521 ± 0.069  0.753 ± 0.126  0.879 ± 0.070  0.735 ± 0.086 
#>   [19,] 0.556 ± 0.061  0.624 ± 0.130  0.669 ± 0.123  0.250 ± 0.085 
#>   [20,] 0.539 ± 0.064  0.533 ± 0.137  0.735 ± 0.100  0.304 ± 0.097 
#>   [21,] 0.611 ± 0.060  0.668 ± 0.116  0.680 ± 0.112  0.438 ± 0.124 
#>   [22,] 0.609 ± 0.060  0.736 ± 0.112  0.735 ± 0.121  0.350 ± 0.113 
#>   [23,] 0.593 ± 0.064  0.604 ± 0.127  0.776 ± 0.108  0.255 ± 0.114 
#>   [24,] 0.495 ± 0.072  0.516 ± 0.156  0.871 ± 0.062  0.561 ± 0.102 
#>   [25,] 0.232 ± 0.059  0.151 ± 0.148  0.387 ± 0.067  0.789 ± 0.062 
#>   [26,] 0.310 ± 0.068  0.191 ± 0.165  0.255 ± 0.100  0.192 ± 0.080 
#>   [27,] 0.276 ± 0.062  0.128 ± 0.112  0.202 ± 0.070  0.451 ± 0.086 
#>   [28,] 0.311 ± 0.071  0.113 ± 0.096  0.144 ± 0.066  0.305 ± 0.093 
#>   [29,] 0.249 ± 0.054  0.124 ± 0.102  0.457 ± 0.093  0.328 ± 0.080 
#>   [30,] 0.234 ± 0.051  0.132 ± 0.107  0.546 ± 0.089  0.392 ± 0.079 
#>   [31,] 0.229 ± 0.049  0.172 ± 0.154  0.580 ± 0.085  0.479 ± 0.079 
#>   [32,] 0.214 ± 0.047  0.134 ± 0.113  0.601 ± 0.087  0.398 ± 0.075 
#>   [33,] 0.205 ± 0.045  0.120 ± 0.105  0.563 ± 0.073  0.616 ± 0.070 
#>   [34,] 0.129 ± 0.041  0.137 ± 0.129  0.935 ± 0.031  0.921 ± 0.036 
#>   [35,] 0.184 ± 0.050  0.143 ± 0.120  0.896 ± 0.063  0.304 ± 0.073 
#>   [36,] 0.239 ± 0.053  0.171 ± 0.148  0.619 ± 0.095  0.315 ± 0.078 
#>   [37,] 0.181 ± 0.041  0.124 ± 0.110  0.667 ± 0.070  0.636 ± 0.067 
#>   [38,] 0.234 ± 0.055  0.156 ± 0.128  0.710 ± 0.086  0.370 ± 0.085 
#>   [39,] 0.199 ± 0.044  0.136 ± 0.117  0.682 ± 0.076  0.518 ± 0.071 
#>   [40,] 0.196 ± 0.044  0.161 ± 0.140  0.739 ± 0.074  0.519 ± 0.073 
#>   [41,] 0.146 ± 0.040  0.111 ± 0.097  0.869 ± 0.043  0.842 ± 0.048 
#>   [42,] 0.139 ± 0.039  0.142 ± 0.124  0.948 ± 0.031  0.737 ± 0.059 
#>   [43,] 0.128 ± 0.039  0.132 ± 0.122  0.943 ± 0.030  0.873 ± 0.044 
#>   [44,] 0.204 ± 0.048  0.182 ± 0.154  0.808 ± 0.073  0.444 ± 0.078 
#>   [45,] 0.136 ± 0.043  0.139 ± 0.119  0.974 ± 0.022  0.703 ± 0.062 
#>   [46,] 0.129 ± 0.042  0.135 ± 0.117  0.976 ± 0.021  0.683 ± 0.063 
#>   [47,] 0.193 ± 0.047  0.155 ± 0.140  0.727 ± 0.065  0.745 ± 0.062 
#>   [48,] 0.175 ± 0.044  0.153 ± 0.129  0.891 ± 0.048  0.617 ± 0.070
```

## Predicting a continuous outcome

``` r
# We use sum-to-zero contrasts (i.e., effects coding)
options(contrasts = c("contr.sum", "contr.poly"))

kuhlmann$dv <- rnorm(nrow(kuhlmann))

continuous_outcome_model <- fit_mpt(
  model = system.file("extdata/2htsm.eqn", package = "TreeStan")
  , data = kuhlmann
  , restrictions = list(
      D = c("D1", "D2", "D3")
    , d = c("d1", "d2")
    , g = c("g", "a")
  )
  , formula    = ~ ExpCond
  , lm_formula = dv ~ 0 + ExpCond + theta(D) + theta(d)
)
summary(continuous_outcome_model)
#> TreeStan summary
#> 
#> Reference-grid mean probabilities E[θ|x]
#>  ExpCond parameter  mean    sd  2.5% 97.5% n_eff  Rhat
#>        A         D 0.610 0.029 0.549 0.664  2924 1.000
#>        A         d 0.607 0.050 0.507 0.704  3956 1.000
#>        A         g 0.517 0.060 0.401 0.636  2565 1.000
#>        A         b 0.361 0.048 0.274 0.459  3021 1.000
#>        B         D 0.206 0.030 0.148 0.267  3830 1.000
#>        B         d 0.150 0.097 0.003 0.366  2487 1.000
#>        B         g 0.667 0.048 0.566 0.755  2985 1.000
#>        B         b 0.547 0.046 0.454 0.636  2939 1.000
#> 
#> Reference-grid probit predictors η(x)
#>  ExpCond parameter   mean    sd   2.5%  97.5% n_eff  Rhat
#>        A         D  0.279 0.077  0.124  0.423  2922 1.000
#>        A         d  0.273 0.132  0.018  0.537  3925 1.000
#>        A         g  0.044 0.153 -0.250  0.346  2562 1.000
#>        A         b -0.357 0.128 -0.602 -0.104  3006 1.000
#>        B         D -0.826 0.106 -1.043 -0.623  3812 1.000
#>        B         d -1.193 0.607 -2.767 -0.342  1726 1.001
#>        B         g  0.435 0.131  0.166  0.689  2997 1.000
#>        B         b  0.118 0.117 -0.117  0.349  2936 1.000
#> 
#> Random-effect standard deviations σ
#>  parameter        term  mean    sd  2.5% 97.5% n_eff  Rhat
#>          D (Intercept) 0.274 0.075 0.138 0.433  1905 1.004
#>          d (Intercept) 0.468 0.194 0.130 0.894  1410 1.001
#>          g (Intercept) 0.870 0.112 0.681 1.117  1977 1.001
#>          b (Intercept) 0.633 0.089 0.484 0.824  2378 1.000
#> 
#> Random-effect correlations ρ
#>         mean    sd   2.5%  97.5% n_eff  Rhat
#> [d,D]  0.135 0.349 -0.585  0.760  1603 1.002
#> [g,D] -0.680 0.170 -0.933 -0.277   631 1.008
#> [b,D] -0.547 0.199 -0.860 -0.095   484 1.004
#> [g,d]  0.126 0.307 -0.481  0.716  1295 1.002
#> [b,d] -0.075 0.302 -0.650  0.519   713 1.001
#> [b,g]  0.412 0.143  0.107  0.663  2262 1.001
#> 
#> MPT regression coefficients β
#>      term parameter estimate  logBF    BF_10    BF_01
#>  ExpCond1         D    0.553 14.101 1.33e+06 7.52e-07
#>  ExpCond1         d    0.733  4.635      103  0.00971
#>  ExpCond1         g   -0.196 -0.379    0.685     1.46
#>  ExpCond1         b   -0.238  1.135     3.11    0.321
#> 
#> Outcome regression coefficients
#>      term estimate  logBF BF_10 BF_01
#>  theta(D)   -0.544 -0.300 0.741  1.35
#>  theta(d)    0.308 -0.493 0.611  1.64
#> 
#> Posterior predictive checks
#>    observed replicated p.value
#> T1     0.16       0.11    .230
#> T2    13.09      11.57    .415
#> 
#> Use print(x, individual = TRUE) to show individual T1 checks.
```

``` r
plot(
  continuous_outcome_model
  , component = "lm"
  , pars = "d"
)
```

<img src="man/figures/README-unnamed-chunk-14-1.png" alt="" width="100%" />

``` r
# TreeStan:::mediation_bayes_factors(all_conditions, term = "ExpCond1")
```

## Trial-level model

``` r
# We use sum-to-zero contrasts (i.e., effects coding)
options(contrasts = c("contr.sum", "contr.poly"))

model <- system.file(
  "extdata/2htsm.eqn"
  , package = "TreeStan"
)

restrictions <- list(
  D = c("D1", "D2", "D3")
  , d = c("d1", "d2")
  , g = c("g", "a")
)

model_frame <- TreeStan:::mpt_frame(
  model
  , restrictions = restrictions
)
```

``` r
trial_data <- kuhlmann |>
  tidyr::pivot_longer(
    cols = tidyselect::all_of(model_frame$category_names)
    , names_to = "category"
    , values_to = "n"
  ) |>
  tidyr::uncount(
    weights = n
  )
```

``` r
all_conditions_trial <- fit_mpt(
  model = model
  , data = trial_data
  , response = "category"
  , restrictions = restrictions
  , formula = ~ ExpCond + (1 | Subject)
  , iter = 5e2
)
#> Warning: The largest R-hat is NA, indicating chains have not mixed.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#r-hat
#> Warning: Bulk Effective Samples Size (ESS) is too low, indicating posterior means and medians may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#bulk-ess
#> Warning: Tail Effective Samples Size (ESS) is too low, indicating posterior variances and tail quantiles may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#tail-ess
summary(all_conditions_trial)
#> TreeStan summary
#> 
#> Reference-grid mean probabilities E[θ|x]
#>  ExpCond parameter  mean    sd  2.5% 97.5% n_eff  Rhat
#>        A         D 0.609 0.030 0.545 0.663   688 0.999
#>        A         d 0.607 0.051 0.510 0.708   881 1.001
#>        A         g 0.519 0.056 0.407 0.626   666 1.002
#>        A         b 0.364 0.046 0.283 0.461   765 1.004
#>        B         D 0.206 0.028 0.150 0.263   891 1.002
#>        B         d 0.139 0.090 0.002 0.329   709 0.999
#>        B         g 0.666 0.047 0.570 0.755   649 1.004
#>        B         b 0.546 0.045 0.457 0.632   850 0.999
#> 
#> Reference-grid probit predictors η(x)
#>  ExpCond parameter   mean    sd   2.5%  97.5% n_eff  Rhat
#>        A         D  0.277 0.078  0.113  0.421   685 0.999
#>        A         d  0.274 0.134  0.026  0.546   895 1.000
#>        A         g  0.048 0.143 -0.236  0.323   667 1.002
#>        A         b -0.350 0.123 -0.573 -0.098   766 1.003
#>        B         D -0.824 0.100 -1.037 -0.634   895 1.002
#>        B         d -1.247 0.608 -2.848 -0.442   471 1.003
#>        B         g  0.432 0.129  0.175  0.692   651 1.004
#>        B         b  0.116 0.114 -0.109  0.337   850 0.999
#> 
#> Random-effect standard deviations σ
#>  parameter        term  mean    sd  2.5% 97.5% n_eff  Rhat
#>          D (Intercept) 0.263 0.071 0.129 0.408   565 0.999
#>          d (Intercept) 0.499 0.212 0.113 0.942   310 1.023
#>          g (Intercept) 0.866 0.113 0.660 1.095   632 1.003
#>          b (Intercept) 0.626 0.086 0.480 0.813   553 1.009
#> 
#> MPT regression coefficients β
#>      term parameter estimate  logBF    BF_10    BF_01
#>  ExpCond1         D    0.551 11.999 1.63e+05 6.15e-06
#>  ExpCond1         d    0.760  4.610      101  0.00995
#>  ExpCond1         g   -0.192 -0.354    0.702     1.42
#>  ExpCond1         b   -0.233  1.224      3.4    0.294
#> 
#> Posterior predictive checks
#>    observed replicated p.value
#> T1     0.16       0.10    .239
#> T2    13.20      11.70    .409
#> 
#> Use print(x, individual = TRUE) to show individual T1 checks.
```

## Trial-level model with continuous outcome

``` r
trial_data$continuous_outcome <- rnorm(n = nrow(trial_data))

continuous_outcome_trial <- fit_mpt(
  model = model
  , data = trial_data
  , response = "category"
  , restrictions = restrictions
  , formula = ~ ExpCond + (1 | Subject)
  , lm_formula = continuous_outcome ~ theta(D)
  , iter = 5e2
)
#> Warning: The largest R-hat is NA, indicating chains have not mixed.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#r-hat
#> Warning: Bulk Effective Samples Size (ESS) is too low, indicating posterior means and medians may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#bulk-ess
#> Warning: Tail Effective Samples Size (ESS) is too low, indicating posterior variances and tail quantiles may be unreliable.
#> Running the chains for more iterations may help. See
#> https://mc-stan.org/misc/warnings.html#tail-ess
summary(continuous_outcome_trial)
#> TreeStan summary
#> 
#> Reference-grid mean probabilities E[θ|x]
#>  ExpCond parameter  mean    sd  2.5% 97.5% n_eff  Rhat
#>        A         D 0.610 0.031 0.551 0.667   499 1.005
#>        A         d 0.608 0.052 0.501 0.708   981 0.998
#>        A         g 0.513 0.059 0.400 0.632   382 1.012
#>        A         b 0.361 0.049 0.272 0.463   456 1.011
#>        B         D 0.204 0.028 0.151 0.261   697 1.003
#>        B         d 0.140 0.086 0.005 0.322   493 1.007
#>        B         g 0.670 0.046 0.577 0.750   540 1.003
#>        B         b 0.548 0.045 0.458 0.637   384 1.005
#> 
#> Reference-grid probit predictors η(x)
#>  ExpCond parameter   mean    sd   2.5%  97.5% n_eff  Rhat
#>        A         D  0.280 0.080  0.129  0.432   501 1.005
#>        A         d  0.276 0.136  0.004  0.548   980 0.998
#>        A         g  0.033 0.149 -0.255  0.336   380 1.012
#>        A         b -0.359 0.131 -0.608 -0.092   457 1.011
#>        B         D -0.831 0.100 -1.034 -0.640   705 1.003
#>        B         d -1.210 0.534 -2.560 -0.463   436 1.009
#>        B         g  0.443 0.128  0.193  0.676   543 1.003
#>        B         b  0.122 0.115 -0.105  0.349   383 1.005
#> 
#> Random-effect standard deviations σ
#>  parameter        term  mean    sd  2.5% 97.5% n_eff  Rhat
#>          D (Intercept) 0.269 0.077 0.131 0.433   512 1.004
#>          d (Intercept) 0.478 0.200 0.113 0.911   309 1.014
#>          g (Intercept) 0.868 0.113 0.682 1.128   451 1.005
#>          b (Intercept) 0.630 0.093 0.471 0.827   371 1.011
#> 
#> MPT regression coefficients β
#>      term parameter estimate  logBF    BF_10   BF_01
#>  ExpCond1         D    0.556 11.928 1.51e+05 6.6e-06
#>  ExpCond1         d    0.743  4.278     72.1  0.0139
#>  ExpCond1         g   -0.205 -0.050    0.951    1.05
#>  ExpCond1         b   -0.240  1.130      3.1   0.323
#> 
#> Outcome regression coefficients
#>      term estimate  logBF  BF_10 BF_01
#>  theta(D)   -0.021 -3.184 0.0414  24.2
#> 
#> Posterior predictive checks
#>    observed replicated p.value
#> T1     0.16       0.11    .233
#> T2    13.51      11.98    .423
#> 
#> Use print(x, individual = TRUE) to show individual T1 checks.
```
