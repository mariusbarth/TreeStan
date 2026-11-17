# TreeStan 0.1.2

* Added `check_identifiability()` for subject-level mean-probability models.
  It evaluates analytical category-probability Jacobian ranks at every saved
  population mean draw and reference-grid row, retaining draw-specific ranks
  and summarizing evidence for local identifiability.

* Trial-level models omit posterior draws of `theta`, `delta`, and
  `latent_location` by default to reduce memory use. Use
  `save_trial_parameters = TRUE` in `fit_mpt()` to retain these draws for
  extraction and continuous-outcome plots.

* Added observed and replicated Cohen's `w` and standardized RMS covariance
  discrepancies (overall, diagonal, and off-diagonal) to model-check summaries
  for subject-level and trial-level models. Existing PPC statistics are preserved.

* Added `adequacy()` and plots of category-count correlations and standard
  deviations, including the last category of every tree. Correlation matrices
  compare observed standardized regression lines with replicated lines and
  posterior predictive intervals. Replicated subject-level counts are sampled
  from saved parameter draws, so existing fits can be used without refitting.
  Correlation plots show only off-diagonal lower-triangle panels, grouped by
  tree with extra space at tree boundaries.


# Earlier development

These entries summarize the Git history by year. They describe development
milestones rather than tagged releases.

## 2026

* Added extraction of random-effect standard deviations with
  `coef(fit, pars = "sigma")` and posterior intervals for MPT regression
  coefficients in `summary()` (November).

* Added `delta()` and `mu()` predictors to continuous-outcome formulas, alongside
  `theta()`, to distinguish latent deviations, latent locations, and process
  probabilities. Added corresponding continuous-outcome plots (November).

* Added storage and summaries of trial-level random-effect correlations, and
  summaries of continuous-outcome intercepts and observed-predictor effects
  (November).

* Added trial-level models through the `response` argument to `fit_mpt()`, with
  random intercepts and slopes, parameter-specific formulas, and joint models
  of MPT responses and continuous outcomes. Added a trial-level modeling
  vignette (September).

* Reworked parsing of MPT equations and parameter restrictions, corrected
  category ordering, and improved recognition of numerical constants in
  equation files (September).

* Added a choice between marginal-mean and latent-location parameterizations
  through the `parameterization` argument. Added a vignette explaining
  marginal means and effect scales (August).

* Added posterior extraction through `coef()` and `coefficients()`, returning
  `posterior::rvar` objects, and plots of marginal continuous-outcome predictions
  (August).

* Added Klauer's posterior-predictive checks, including participant-level T1
  statistics, and Savage--Dickey Bayes factors for MPT regression effects
  (July).

* Added joint priors on population locations and random-effect standard
  deviations, and improved handling of parameters fixed to zero or one
  (January).

## 2025

* Added experimental errors-in-variables regression, with several distributional
  options including inverse-gamma and zero-inflated gamma models
  (November--December).

* Added formula-based predictors for MPT parameters, supporting factorial
  designs, and experimental regression of continuous outcomes on MPT parameters
  (September).

* Improved parameter restrictions, revised priors, and addressed divergent
  transitions in the mediation model (September--October).

* Completed the move to precompiled Stan models (June).

## 2020

* Began the transition to precompiled Stan models using `rstantools` (March).

## 2019

* Added bridge-sampling support for marginal likelihoods and Bayes factors
  through `marginal_likelihood()` and `bf()`, together with the first vignette
  (December).

* Introduced the `treestanfit` class, `treestan_options()`, and a `summary()`
  method. Removed the dependency on TreeBUGS (December).

* Created the package and the first implementation of hierarchical MPT models
  using Stan (November--December).
