# TreeStan 0.1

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

* Added a `NEWS.md` file to track changes to the package.
