// Errors-in-Variables Regression model ----
functions {

  // Helpers
  vector zi_slab_mv(
    real mixture_mean
    , real mixture_sd
    , real phi
    , real spike_scale
  ) {
    real slab_weight = 1 - phi;
    real spike_mean = spike_scale * sqrt(2 / pi());
    real spike_second_moment = square(spike_scale);

    vector[2] slab;

    slab[1] =
      (mixture_mean - phi * spike_mean) /
      slab_weight;

    slab[2] =
      (
        square(mixture_sd)
        + square(mixture_mean)
        - phi * spike_second_moment
      ) /
      slab_weight
      - square(slab[1]);

    return slab;
  }

  vector positive_normal_ls(
    real m
    , real s
  ) {
    real target_cv = s / m;
    real target_cv_squared = square(target_cv);
    real alpha;
    vector[2] location_scale;
    real inverse_mills;

    if(target_cv <= 0 || target_cv >= 1) {
      reject("positive_normal_ls: require 0 < s / m < 1; found ", target_cv);
    }

    // Starting values based on the limiting behavior of a truncated normal.
    if(target_cv < 0.5) {
      alpha = 1 / target_cv;
    } else if(target_cv > 0.85) {
      alpha = -1 / sqrt(1 - target_cv);
    } else {
      alpha = 0;
    }

    // Fixed iterations preserve autodiff through the scalar Newton solution.
    // The analytic derivatives avoid the SUNDIALS-based algebraic solver.
    for(iteration in 1:15) {
      real standardized_mean;
      real standardized_variance;
      real cv_squared;
      real d_variance;
      real d_cv_squared;
      real step;

      inverse_mills =
        exp(
          std_normal_lpdf(alpha)
          - std_normal_lcdf(alpha)
        );

      standardized_mean = alpha + inverse_mills;
      standardized_variance =
        1 - inverse_mills * standardized_mean;

      cv_squared =
        standardized_variance /
        square(standardized_mean);

      // d(mean) / d(alpha) = variance.
      d_variance =
        inverse_mills
        * (
            square(standardized_mean)
            - standardized_variance
          );

      d_cv_squared =
        d_variance / square(standardized_mean)
        - 2
          * square(standardized_variance)
          / (
              standardized_mean
              * square(standardized_mean)
            );

      step =
        (cv_squared - target_cv_squared) /
        d_cv_squared;

      // Prevent an early Newton update from crossing the stable region.
      step = fmin(5, fmax(-5, step));
      alpha -= step;
    }

    inverse_mills =
      exp(
        std_normal_lpdf(alpha)
        - std_normal_lcdf(alpha)
      );

    location_scale[2] =
      m / (alpha + inverse_mills);

    location_scale[1] =
      alpha * location_scale[2];

    return location_scale;
  }


  real visibility_slab_lpdf(
    real y
    , real mixture_mean
    , real mixture_sd
    , real phi
    , int code
  ) {
    real spike_scale = 0.05;
    vector[2] slab =
      zi_slab_mv(
        mixture_mean
        , mixture_sd
        , phi
        , spike_scale
      );

    real slab_mean = slab[1];
    real slab_variance = slab[2];

    if(slab_mean <= 0 || slab_variance <= 0) {
      return negative_infinity();
    }

    if(code == 4) {
      real shape = square(slab_mean) / slab_variance;
      real rate = slab_mean / slab_variance;

      return gamma_lpdf(y | shape, rate);

    } else if(code == 5) {
      real mu_log =
        log(
          square(slab_mean)
          / sqrt(square(slab_mean) + slab_variance)
        );

      real sigma_log =
        sqrt(
          log1p(
            slab_variance / square(slab_mean)
          )
        );

      return lognormal_lpdf(y | mu_log, sigma_log);

    } else if(code == 6) {
      real slab_sd = sqrt(slab_variance);
      vector[2] location_scale;

      if(slab_sd >= slab_mean) {
        return negative_infinity();
      }

      location_scale =
        positive_normal_ls(slab_mean, slab_sd);

      return normal_lpdf(
        y |
        location_scale[1]
        , location_scale[2]
      ) - normal_lccdf(
        0 |
        location_scale[1]
        , location_scale[2]
      );
    }

    reject(
      "visibility_slab_lpdf: code must be 4, 5, or 6; found "
      , code
    );

    return negative_infinity();
  }


  // New densities
  real spike_lpdf(real y, real spike_scale) {
    return normal_lpdf(y | 0, spike_scale) - normal_lccdf(0 | 0, spike_scale);
  }

  real gamma_msd_lpdf(vector y, real m, real s) {
    return gamma_lpdf(y | square(m / s), m / square(s));  // shape, rate
  }

  real lognormal_msd_lpdf(vector y, real m, real s) {
    real mu_log = log(square(m) / sqrt(square(m) + square(s)));
    real sigma_log = sqrt(log1p(square(s) / square(m)));
    return lognormal_lpdf(y | mu_log, sigma_log);
  }

  real positive_normal_msd_lpdf(vector y, real m, real s) {
    vector[2] location_scale;

    if(
      m <= 0
      || s <= 0
      || s >= m
      || min(y) < 0
    ) {
      return negative_infinity();
    }

    location_scale = positive_normal_ls(m, s);

    return normal_lpdf(y | location_scale[1] , location_scale[2])
      - num_elements(y) * normal_lccdf(0 | location_scale[1], location_scale[2]);
  }





  real gamma_zi_msd_lpdf(
    vector y
    , real m
    , real s
    , real phi
  ) {
    real spike_scale = 0.05;
    real slab_weight = 1 - phi;
    vector[2] slab;
    real shape;
    real rate;
    real lp = 0;

    if(slab_weight <= 0) {
      return negative_infinity();
    }

    slab = zi_slab_mv(m, s, phi, spike_scale);

    if(slab[1] <= 0 || slab[2] <= 0) {
      return negative_infinity();
    }

    shape = square(slab[1]) / slab[2];
    rate = slab[1] / slab[2];

    for(i in 1:num_elements(y)) {
      lp += log_mix(
        phi
        , spike_lpdf(y[i] | spike_scale)
        , gamma_lpdf(y[i] | shape, rate)
      );
    }

    return lp;
  }

  real lognormal_zi_msd_lpdf(
    vector y
    , real m
    , real s
    , real phi
  ) {
    real spike_scale = 0.05;
    real slab_weight = 1 - phi;
    vector[2] slab;
    real mu_log;
    real sigma_log;
    real lp = 0;

    if(slab_weight <= 0) {
      return negative_infinity();
    }

    slab = zi_slab_mv(m, s, phi, spike_scale);

    if(slab[1] <= 0 || slab[2] <= 0) {
      return negative_infinity();
    }

    // Convert slab mean and variance to lognormal parameters.
    mu_log =
      log(
        square(slab[1]) /
        sqrt(square(slab[1]) + slab[2])
      );

    sigma_log =
      sqrt(
        log1p(slab[2] / square(slab[1]))
      );

    for(i in 1:num_elements(y)) {
      lp += log_mix(
        phi
        , spike_lpdf(y[i] | spike_scale)
        , lognormal_lpdf(y[i] | mu_log, sigma_log)
      );
    }

    return lp;
  }





  real positive_normal_zi_msd_lpdf(
    vector y
    , real m
    , real s
    , real phi
  ) {
    real spike_scale = 0.05;
    real slab_weight = 1 - phi;

    vector[2] slab;
    vector[2] location_scale;

    real slab_sd;
    real lp = 0;

    if(
      slab_weight <= 0
      || min(y) < 0
    ) {
      return negative_infinity();
    }

    slab = zi_slab_mv(
      m
      , s
      , phi
      , spike_scale
    );

    if(
      slab[1] <= 0
      || slab[2] <= 0
      || slab[2] >= square(slab[1])
    ) {
      return negative_infinity();
    }

    slab_sd = sqrt(slab[2]);

    location_scale = positive_normal_ls(slab[1], slab_sd);

    for(i in 1:num_elements(y)) {
      lp += log_mix(
        phi
        , spike_lpdf(y[i] | spike_scale)
        , normal_lpdf(
            y[i] |
            location_scale[1]
            , location_scale[2]
          )
          - normal_lccdf(
              0 |
              location_scale[1]
              , location_scale[2]
            )
      );
    }

    return lp;
  }



  real switch_msd_lpdf(vector y, real m, real s, real phi, int code) {
    if(code == 1)
      return gamma_msd_lpdf(y | m, s);
    else if(code == 2)
      return lognormal_msd_lpdf(y | m, s);
    else if(code == 3)
      return positive_normal_msd_lpdf(y | m, s);
    else if(code == 4)
      return gamma_zi_msd_lpdf(y | m, s, phi);
    else if(code == 5)
      return lognormal_zi_msd_lpdf(y | m, s, phi);
    else if(code == 6)
      return positive_normal_zi_msd_lpdf(y | m, s, phi);
    else
      reject("switch_msd_lpdf: unsupported code = ", code);

    return negative_infinity();
  }
}


data {
  int<lower=1> n_obs;
  int<lower=1> n_subjs;

  array[n_obs] int<lower=1, upper=n_subjs> subject;
  array[n_obs] int<lower=0> k;
  array[n_obs] int<lower=0> n;

  matrix[n_obs, 5] X;

  int<lower=1, upper=6> code;
  int<lower=0, upper=1> regress;
  int<lower=0, upper=1> show_data;
}

transformed data {
  int n_crit = 2;

  real spike_scale = 0.05;
  real spike_mean = spike_scale * sqrt(2 / pi());
  real spike_variance = square(spike_scale) * (1 - 2 / pi());
}


parameters {



  // Subject-level parameters
  vector<lower=0>[n_subjs] visibility;
  vector         [n_subjs] task_proficiency;
  vector         [n_subjs] conditioning_z;

  // Population-level parameters
  real<lower=0>      mu_visibility_excess;
  real               mu_task_proficiency;
  row_vector[n_crit] mu_criteria;

  real<lower=0>           sigma_visibility_excess;
  real<lower=0>           sigma_task_proficiency;
  vector<lower=0>[n_crit] sigma_criteria;

  matrix[n_crit, n_subjs] delta_raw_criteria;
  cholesky_factor_corr[n_crit]   L_criteria;

  // True-zero component
  real<lower = 0, upper = 1> phi_raw;

  // Regression
  real lm_alpha_centered_scaled;
  vector[1] lm_beta_scaled;
  real<lower=0> lm_sigma_scaled;
}

transformed parameters {

  real<lower=0, upper=1> phi = code >= 4 ? phi_raw : 0;

  real<lower=0> mu_visibility;
  real<lower=0> sigma_visibility;

  if(code <= 2) {
    // Gamma and lognormal without a spike.
    mu_visibility =
      mu_visibility_excess;

    sigma_visibility =
      sigma_visibility_excess;

  } else if(code == 3 || code == 6) {
    // Positive normal, with or without a spike.
    real slab_weight = 1 - phi;
    real slab_mean =
      mu_visibility_excess / slab_weight;

    // Maps (0, Inf) onto (0, 1).
    // Keep the moment inversion away from the exponential limit CV = 1.
    real slab_cv =
      0.995
      * sigma_visibility_excess
      / (1 + sigma_visibility_excess);

    real slab_variance = square(slab_cv * slab_mean);

    mu_visibility = phi * spike_mean + slab_weight * slab_mean;

    sigma_visibility =
      sqrt(
        phi * spike_variance
        + slab_weight * slab_variance
        + phi * slab_weight
          * square(spike_mean - slab_mean)
      );

  } else {
    // Gamma-ZI and lognormal-ZI.
    real minimum_variance;

    mu_visibility =
      phi * spike_mean
      + mu_visibility_excess;

    minimum_variance =
      phi * spike_variance
      + phi / (1 - phi)
        * square(mu_visibility - spike_mean);

    sigma_visibility =
      sqrt(
        minimum_variance
        + square(sigma_visibility_excess)
      );
  }


  // Correlated participant effects
  matrix[n_subjs, 2] criteria =
    rep_matrix(mu_criteria, n_subjs) +
    (diag_pre_multiply(sigma_criteria, L_criteria) * delta_raw_criteria)';


  // Original-scale conditioning effects
  vector[n_subjs] conditioning_mean_scaled =
    lm_alpha_centered_scaled
    + lm_beta_scaled[1]
      * (visibility - mu_visibility) / 1.5;

  vector[n_subjs] conditioning_mean = 0.1 * conditioning_mean_scaled;
  vector[n_subjs] conditioning = 0.1 * (conditioning_mean_scaled + lm_sigma_scaled * conditioning_z);


  vector<lower=0, upper=1>[n_obs] p_success;


  {
    matrix[n_subjs, 5] par;
    par[:, 1] = criteria[:, 1];
    par[:, 2] = visibility;
    par[:, 3] = criteria[:, 2];
    par[:, 4] = task_proficiency;
    par[:, 5] = conditioning;

    p_success = Phi(rows_dot_product(X, par[subject]));
  }

  // lm_alpha is a transformed parameter that we can assign a prior to:
  // counterintuitive but great
  real lm_alpha;
  vector[1] lm_beta;
  real<lower=0> lm_sigma = 0.1 * lm_sigma_scaled;

  lm_alpha =
    0.1 * (
      lm_alpha_centered_scaled
      - lm_beta_scaled[1] * mu_visibility / 1.5
    );

  lm_beta[1] =
    0.1 / 1.5 * lm_beta_scaled[1];

  conditioning_mean =
    0.1 * (
      lm_alpha_centered_scaled
      + lm_beta_scaled[1]
        * (visibility - mu_visibility) / 1.5
    );
}

model {
  // Means
  target += gamma_lpdf(mu_visibility_excess | 3, 1.5);
  target += normal_lpdf(mu_task_proficiency | 0, 2.0);
  target += normal_lpdf(mu_criteria         | 0, 1.0);

  // Standard deviations
  target += gamma_lpdf(sigma_visibility_excess | 2, 1.5);
  target += gamma_lpdf(sigma_task_proficiency  | 2, 3.0);
  target += gamma_lpdf(sigma_criteria          | 2, 4.0);

  // Multivariate normal for criteria
  target += std_normal_lpdf(to_vector(delta_raw_criteria));
  target += lkj_corr_cholesky_lpdf(L_criteria | 2);

  // True-zero component
  target += beta_lpdf(phi_raw | 1, 1);


  // Subject-level parameters
  target += switch_msd_lpdf(visibility | mu_visibility, sigma_visibility, phi, code);
  target += normal_lpdf(task_proficiency | mu_task_proficiency, sigma_task_proficiency);


  // Regression
  target += normal_lpdf(lm_alpha | 0, .25);
  target += normal_lpdf(lm_beta  | 0, .25);
  target += gamma_lpdf(lm_sigma | 3, 20);

  if(regress) {
    target += std_normal_lpdf(conditioning_z);
  }


  // Likelihood
  if(show_data) {
    target += binomial_lpmf(k | n, p_success);
  }
}

generated quantities {
  vector[n_subjs] p_spike_subject;

  for(s in 1:n_subjs) {
    if(code >= 4) {
      real log_spike =
        log(phi)
        + spike_lpdf(visibility[s] | spike_scale);

      real log_slab =
        log1m(phi)
        + visibility_slab_lpdf(
            visibility[s] |
            mu_visibility
            , sigma_visibility
            , phi
            , code
          );

      p_spike_subject[s] =
        inv_logit(log_spike - log_slab);

    } else {
      p_spike_subject[s] = 0;
    }
  }
}
