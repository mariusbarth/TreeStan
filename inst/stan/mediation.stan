// Latent-Trait MPT Mediation Model ------------------------------------------

functions {
  #include include/count_discrepancies.stan
}

data {
  int<lower=1> n_subjs;   // subjects
  int<lower=1> n_beta;    // active parameter-specific fixed effects
  int<lower=1> n_params;  // MPT parameters
  int<lower=1, upper=n_params> n_free_params; // freely estimated MPT parameters
  int<lower=1> n_branches;// branches
  int<lower=1> n_cats;    // categories
  int<lower=1> n_trees;
  array[n_subjs, n_cats] int<lower=0> y;
  int<lower=1> n_reference;
  matrix[n_subjs, n_beta] X_beta;
  array[n_beta] int<lower=1, upper=n_free_params> beta_param;
  matrix[n_reference, n_beta] X_beta_reference;

  array[n_trees] int n_cats_per_tree;
  array[n_trees] int first_cat_per_tree;

  // real matrix_a[n_branches, n_cats, n_params];
  // real matrix_b[n_branches, n_cats, n_params];

  matrix<lower=0>[n_branches, n_params] theta_to_branch_a;
  matrix<lower=0>[n_branches, n_params] theta_to_branch_b;
  matrix<lower=0>[n_branches, n_cats] branches_to_cats;

  array[n_params] int<lower=0, upper=1> is_constant;
  array[n_params] real<lower=0, upper=1> constants;

  int<lower=0, upper=1> do_lm;
  int<lower=0, upper=1> show_data;
  int<lower=0, upper=1> make_predictions;
  int<lower=0, upper=1> set_priors;
  int<lower=0, upper=1> joint_prior;
  int<lower=0, upper=1> mean_probability_parameterization;

  real<lower=0, upper=1> theta_clamp;

  // Continuous outcome ----
  vector[n_subjs] lm_y;
  real lm_y_m;
  real<lower=0> lm_y_sd;

  // Purely observed terms in the outcome regression.
  int<lower=0> n_lm_alpha;
  matrix[n_subjs, n_lm_alpha] X_lm_alpha;
  vector[n_lm_alpha] lm_alpha_scale;

  // Terms containing one or more latent MPT probabilities. X_lm_beta
  // contains the observed-data multiplier; the two incidence arrays describe
  // which centered/raw theta values multiply each coefficient.
  int<lower=0> n_lm_beta;
  matrix[n_subjs, n_lm_beta] X_lm_beta;
  array[n_lm_beta, n_free_params] int<lower=0> theta_centered_lm;
  array[n_lm_beta, n_free_params] int<lower=0> theta_raw_lm;
  array[n_lm_beta, n_free_params] int<lower=0> delta_lm;
  array[n_lm_beta, n_free_params] int<lower=0> mu_lm;

  real<lower=0> lm_beta_prior_sd;
  vector<lower=0>[n_beta] beta_prior_sd;
}

transformed data {
  vector[n_subjs] lm_y_z = rep_vector(0.0, n_subjs);

  matrix[n_subjs, n_cats] observed_counts;
  array[n_subjs, n_trees] int<lower=0> n_trials;
  row_vector[n_cats] mean_observed;
  matrix[n_subjs, n_cats] centered_observed;
  matrix[n_cats, n_cats] covariance_observed;

  real theta_low = theta_clamp;
  real theta_shrink = 1 - 2 * theta_clamp;

  // Compact indexing for nonconstant MPT parameters. Constant parameters
  // remain in theta, but are absent from all estimated fixed- and
  // random-effects quantities.
  array[n_params] int<lower=0, upper=n_params> param_to_free;

  array[n_free_params * (n_free_params - 1) / 2] int lower_tri_idx;

  {
    int q = 0;

    for (p in 1:n_params) {
      if (is_constant[p]) {
        param_to_free[p] = 0;
      } else {
        q += 1;
        param_to_free[p] = q;
      }
    }
  }

  {
    int k = 1;

    if (n_free_params > 1) {
      for (j in 1:(n_free_params - 1)) {
        for (i in (j + 1):n_free_params) {
          lower_tri_idx[k] = (j - 1) * n_free_params + i;
          k += 1;
        }
      }
    }
  }


  // These quantities depend only on the data and are therefore computed
  // once per chain rather than once per retained posterior draw.
  observed_counts = to_matrix(y);

  for (s in 1:n_subjs) {
    for (t in 1:n_trees) {
      int first = first_cat_per_tree[t];
      int last  = first + n_cats_per_tree[t] - 1;

      n_trials[s, t] = sum(y[s, first:last]);
    }
  }

  mean_observed =
    rep_row_vector(1.0, n_subjs) * observed_counts / n_subjs;

  centered_observed =
    observed_counts - rep_matrix(mean_observed, n_subjs);

  // Klauer's covariance convention uses divisor T rather than T - 1.
  covariance_observed = crossprod(centered_observed) / n_subjs;

  // Standardize the continuous outcome using center and scale supplied by R.
  if (do_lm) {
    lm_y_z = (lm_y - lm_y_m) / lm_y_sd;
  }
}


parameters {
  matrix[n_free_params, n_subjs] delta_raw;
  cholesky_factor_corr[n_free_params] L_Omega;
  vector<lower=0>[n_free_params] sigma;
  vector[n_beta] beta_raw;

  // Continuous-outcome regression
  vector[n_lm_alpha] lm_alpha_tilde;
  vector[n_lm_beta] lm_beta;
  vector<lower=0>[do_lm] lm_sigma;
}

transformed parameters {

  matrix[n_subjs, n_free_params]
    linear_predictor
    , mean_probability_s
    , effective_sigma
    , latent_location
    , delta;

  // Level 1 parameter estimates
  array[n_subjs] vector<lower = 0, upper = 1>[n_params] theta;

  // Probability of category
  array[n_subjs] vector<lower=0, upper=1>[n_cats] probabilities;

  vector[n_beta] beta = beta_raw .* beta_prior_sd;


  // Rescale parameters ----
  // Assemble parameter-specific fixed effects. beta_param maps each active
  // coefficient to one freely estimated MPT parameter.
  linear_predictor = rep_matrix(0.0, n_subjs, n_free_params);

  for (k in 1:n_beta) {
    int p = beta_param[k];
    linear_predictor[:, p] += X_beta[:, k] * beta[k];
  }

  // Start with condition-independent participant-effect scales.
  effective_sigma = rep_matrix(sigma', n_subjs);

  if (mean_probability_parameterization) {
    // eta is the probit-scale representation of the marginal mean.
    mean_probability_s = Phi(linear_predictor);

    // Optionally attenuate heterogeneity near the probability boundaries.
    if (joint_prior) {
      effective_sigma = effective_sigma .* sqrt(
        4 * mean_probability_s .* (1 - mean_probability_s)
      );
    }

    // eta_tilde: conditional latent location that preserves Phi(eta)
    // as the marginal mean.
    latent_location = linear_predictor .* sqrt(
      1 + square(effective_sigma)
    );
  } else {
    // Klauer's original parameterization: the linear predictor is mu,
    // which is also the conditional latent location.
    latent_location = linear_predictor;

    // Phi(mu) is the median; the marginal mean also depends on sigma.
    mean_probability_s = Phi(
      linear_predictor ./ sqrt(
        1 + square(effective_sigma)
      )
    );
  }

  // Correlated participant effects
  delta = (L_Omega * delta_raw)' .* effective_sigma;



  // Probitize parameters ----
  for (p in 1:n_params) {
    if (is_constant[p]) {
      for (s in 1:n_subjs) {
        theta[s, p] =
          constants[p] * theta_shrink + theta_low;
      }
    } else {
      int q = param_to_free[p];

      for (s in 1:n_subjs) {
        theta[s, p] = Phi(
          latent_location[s, q] + delta[s, q]
        ) * theta_shrink + theta_low;
      }
    }
  }

  // Data generating model ----
  for(s in 1:n_subjs) {
    vector [n_branches] branch_probabilities;
    branch_probabilities = exp(theta_to_branch_a * log(theta[s]) + theta_to_branch_b * log1m(theta[s]));
    probabilities[s] = ((branch_probabilities)' * branches_to_cats)';
  }
}

model {
  // Level 2 prior ----

    if (set_priors && n_free_params > 0) {
      // Means of multivariate normal
      target += std_normal_lpdf(beta_raw);

      // Correlations of multivariate normal
      target += lkj_corr_cholesky_lpdf(L_Omega | 1); // L_Omega ~ lkj_corr_cholesky(1);

      // Standard deviation of multivariate normal
      target += gamma_lpdf(sigma | 2, 3); // sigma ~ gamma(2, 3);
    }

  if (n_free_params > 0) {
    target += std_normal_lpdf(to_vector(delta_raw)); // to_vector(deltahat_tilde) ~ normal(0, 1);
  }


  // Likelihood ----
  if(show_data) {
    for(s in 1:n_subjs) {
      for (t in 1:n_trees) {
        target += multinomial_lpmf(
          segment(y[s], first_cat_per_tree[t], n_cats_per_tree[t]) |
          segment(probabilities[s], first_cat_per_tree[t], n_cats_per_tree[t])
        );
      }
    }
  }


  // Continuous-outcome model ----
  if(do_lm){
    matrix[n_subjs, n_free_params] theta_free;
    matrix[n_subjs, n_free_params] theta_centered;
    vector[n_lm_alpha] lm_alpha = lm_alpha_tilde .* lm_alpha_scale;
    vector[n_subjs] lm_predictor = rep_vector(0.0, n_subjs);

    // Extract free theta parameters and center them draw-by-draw. theta() in
    // the R formula uses theta_centered by default; theta(..., center = FALSE)
    // uses theta_free.
    for (p in 1:n_params) {
      if (!is_constant[p]) {
        int q = param_to_free[p];

        for (s in 1:n_subjs) {
          theta_free[s, q] = theta[s, p];
        }

        theta_centered[:, q] = theta_free[:, q] - rep_vector(
          mean(theta_free[:, q])
          , n_subjs
        );
      }
    }

    if (n_lm_alpha > 0) {
      lm_predictor += X_lm_alpha * lm_alpha;
    }

    // Each latent-containing regression column is the ordinary design
    // multiplier in X_lm_beta times all theta quantities encoded for it.
    // Multiple theta multipliers therefore implement theta-by-theta
    // interactions without introducing special cases in Stan.
    if (n_lm_beta > 0) {
      for (k in 1:n_lm_beta) {
        vector[n_subjs] x_k = X_lm_beta[:, k];

        for (q in 1:n_free_params) {
          if (theta_centered_lm[k, q] > 0) {
            for (j in 1:theta_centered_lm[k, q]) {
              x_k .*= theta_centered[:, q];
            }
          }

          if (theta_raw_lm[k, q] > 0) {
            for (j in 1:theta_raw_lm[k, q]) {
              x_k .*= theta_free[:, q];
            }
          }
          if (delta_lm[k, q] > 0) {
            for (j in 1:delta_lm[k, q]) {
              x_k .*= delta[:, q];
            }
          }
          if (mu_lm[k, q] > 0) {
            for (j in 1:mu_lm[k, q]) {
              x_k .*= latent_location[:, q];
            }
          }
        }

        lm_predictor += x_k * lm_beta[k];
      }
    }

    if (show_data) {
      target += normal_lpdf(lm_y_z | lm_predictor, lm_sigma[1]);
    }
    if (set_priors) {
      // Slopes for predictors represented in X
      target += std_normal_lpdf(lm_alpha_tilde);

      // Slopes for freely estimated MPT parameters
      target += normal_lpdf(lm_beta | 0, lm_beta_prior_sd);

      // Residual standard deviation: half-Student-t(3, 0, 0.5).
      target += student_t_lpdf(lm_sigma[1] | 3, 0, 0.5);
      target += - student_t_lccdf(0 | 3, 0, 0.5);
    }
  }
}


generated quantities {
  matrix[n_reference, n_free_params] reference_predictor =
    rep_matrix(0.0, n_reference, n_free_params);
  matrix[n_reference, n_free_params] reference_mean_probability;

  for (k in 1:n_beta) {
    int p = beta_param[k];
    reference_predictor[:, p] += X_beta_reference[:, k] * beta[k];
  }

  if (mean_probability_parameterization) {
    reference_mean_probability = Phi(reference_predictor);
  } else {
    reference_mean_probability = Phi(
      reference_predictor ./ sqrt(
        1 + rep_matrix(square(sigma)', n_reference)
      )
    );
  }


  matrix[n_free_params, n_free_params] Sigma =
    multiply_lower_tri_self_transpose(
      diag_pre_multiply(sigma, L_Omega)
    );

  // Lower triangle of correlation matrix for nonconstant parameters ----
  vector[n_free_params * (n_free_params - 1) / 2] rho_lower;
  {
    matrix[n_free_params, n_free_params] Omega =
      multiply_lower_tri_self_transpose(L_Omega);

    rho_lower = to_vector(Omega)[lower_tri_idx];
  }


  // Continuous-outcome summaries ----
  vector[n_lm_alpha] lm_alpha = lm_alpha_tilde .* lm_alpha_scale;
  vector[n_subjs] lm_y_predicted = rep_vector(0.0, n_subjs);
  vector[n_subjs] lm_y_rep = rep_vector(0.0, n_subjs);

  if(do_lm){
    matrix[n_subjs, n_free_params] theta_free;
    matrix[n_subjs, n_free_params] theta_centered;
    vector[n_subjs] lm_predictor = rep_vector(0.0, n_subjs);

    for (p in 1:n_params) {
      if (!is_constant[p]) {
        int q = param_to_free[p];

        for (s in 1:n_subjs) {
          theta_free[s, q] = theta[s, p];
        }

        theta_centered[:, q] = theta_free[:, q] - rep_vector(
          mean(theta_free[:, q])
          , n_subjs
        );
      }
    }

    if (n_lm_alpha > 0) {
      lm_predictor += X_lm_alpha * lm_alpha;
    }

    if (n_lm_beta > 0) {
      for (k in 1:n_lm_beta) {
        vector[n_subjs] x_k = X_lm_beta[:, k];

        for (q in 1:n_free_params) {
          if (theta_centered_lm[k, q] > 0) {
            for (j in 1:theta_centered_lm[k, q]) {
              x_k .*= theta_centered[:, q];
            }
          }

          if (theta_raw_lm[k, q] > 0) {
            for (j in 1:theta_raw_lm[k, q]) {
              x_k .*= theta_free[:, q];
            }
          }
          if (delta_lm[k, q] > 0) {
            for (j in 1:delta_lm[k, q]) {
              x_k .*= delta[:, q];
            }
          }
          if (mu_lm[k, q] > 0) {
            for (j in 1:mu_lm[k, q]) {
              x_k .*= latent_location[:, q];
            }
          }
        }

        lm_predictor += x_k * lm_beta[k];
      }
    }

    lm_y_predicted =
      lm_predictor * lm_y_sd + rep_vector(lm_y_m, n_subjs);

    if (make_predictions) {
      for (s in 1:n_subjs) {
        lm_y_rep[s] = normal_rng(
          lm_y_predicted[s]
          , lm_sigma[1] * lm_y_sd
        );
      }
    }
  }


  // corr_matrix[n_params] rho = multiply_lower_tri_self_transpose(L_Omega);

  // Klauer's posterior-predictive model checks ----
  real<lower=0> t1_observed = 0;
  real<lower=0> t1_rep      = 0;
  real<lower=0> t2_observed = 0;
  real<lower=0> t2_rep      = 0;

  // Negative sentinels remain when predictions or a discrepancy are unavailable.
  real w_observed = -1;
  real w_rep = -1;
  real d_cov_observed = -1;
  real d_cov_rep = -1;
  real d_cov_diag_observed = -1;
  real d_cov_diag_rep = -1;
  real d_cov_offdiag_observed = -1;
  real d_cov_offdiag_rep = -1;

  vector<lower=0>[n_subjs] t1_individual_observed = rep_vector(0.0, n_subjs);
  vector<lower=0>[n_subjs] t1_individual_rep      = rep_vector(0.0, n_subjs);

  if (make_predictions) {
    matrix[n_subjs, n_cats] probability_matrix;
    matrix[n_subjs, n_cats] expected_counts =
      rep_matrix(0.0, n_subjs, n_cats);
    matrix[n_subjs, n_cats] replicated_counts =
      rep_matrix(0.0, n_subjs, n_cats);

    row_vector[n_cats] mean_expected;
    row_vector[n_cats] mean_rep;
    row_vector[n_cats] inverse_mean_expected;

    matrix[n_subjs, n_cats] centered_expected;
    matrix[n_subjs, n_cats] centered_rep;

    matrix[n_cats, n_cats] covariance_expected;
    matrix[n_cats, n_cats] covariance_rep;

    vector[n_cats] inverse_sd_expected;
    matrix[n_cats, n_cats] covariance_weights;

    matrix[n_subjs, n_cats] inverse_expected_counts;

    // Convert the array of participant-specific probability vectors to a
    // matrix. A single row assignment avoids traversing individual cells.
    for (s in 1:n_subjs) {
      probability_matrix[s] = probabilities[s]';
    }

    // Construct expected counts and one product-multinomial replicate.
    // The RNG call itself cannot be vectorized across participants.
    for (t in 1:n_trees) {
      int first = first_cat_per_tree[t];
      int last  = first + n_cats_per_tree[t] - 1;
      int n_tree_cats = n_cats_per_tree[t];

      matrix[n_subjs, n_tree_cats] p_tree =
        probability_matrix[:, first:last];
      vector[n_subjs] p_tree_sums =
        p_tree * rep_vector(1.0, n_tree_cats);
      matrix[n_subjs, n_tree_cats] expected_tree;

      // Remove negligible deviations from a unit row sum before calling
      // multinomial_rng().
      p_tree = diag_pre_multiply(1.0 ./ p_tree_sums, p_tree);
      probability_matrix[:, first:last] = p_tree;

      expected_tree = diag_pre_multiply(
        to_vector(n_trials[:, t])
        , p_tree
      );
      expected_counts[:, first:last] = expected_tree;

      for (s in 1:n_subjs) {
        if (n_trials[s, t] > 0) {
          replicated_counts[s, first:last] = to_row_vector(
            multinomial_rng(to_vector(p_tree[s]), n_trials[s, t])
          );
        }
      }
    }

    inverse_expected_counts = elt_divide(
      rep_matrix(1.0, n_subjs, n_cats)
      , expected_counts + rep_matrix(1e-12, n_subjs, n_cats)
    );

    t1_individual_observed = (
      square(observed_counts - expected_counts)
      .* inverse_expected_counts
    ) * rep_vector(1.0, n_cats);

    t1_individual_rep = (
      square(replicated_counts - expected_counts)
      .* inverse_expected_counts
    ) * rep_vector(1.0, n_cats);



    mean_expected =
      rep_row_vector(1.0, n_subjs) * expected_counts / n_subjs;
    mean_rep =
      rep_row_vector(1.0, n_subjs) * replicated_counts / n_subjs;

    // T1: Pearson discrepancy of mean category counts. The short loop only
    // handles potentially degenerate categories; the discrepancy itself is
    // evaluated as one vector operation.
    for (c in 1:n_cats) {
      inverse_mean_expected[c] =
        1.0 / fmax(mean_expected[c], 1e-12);
    }

    t1_observed = sum(
      square(mean_observed - mean_expected) .* inverse_mean_expected
    );
    t1_rep = sum(
      square(mean_rep - mean_expected) .* inverse_mean_expected
    );

    w_observed = count_cohen_w(t1_observed, n_subjs, sum(observed_counts));
    w_rep = count_cohen_w(t1_rep, n_subjs, sum(observed_counts));

    if (n_subjs > 1) {
      centered_expected =
        expected_counts - rep_matrix(mean_expected, n_subjs);
      centered_rep =
        replicated_counts - rep_matrix(mean_rep, n_subjs);

      covariance_expected = crossprod(centered_expected) / n_subjs;
      covariance_rep      = crossprod(centered_rep) / n_subjs;

      // For one tree and participant s, the conditional covariance is
      // N_s * (diag(p_s) - p_s * p_s'). Averaging this expression over
      // participants can be written using one matrix product per tree:
      //
      // diag(mean(N_s * p_s)) - P' * diag(N_s) * P / T.
      for (t in 1:n_trees) {
        int first = first_cat_per_tree[t];
        int last  = first + n_cats_per_tree[t] - 1;
        int n_tree_cats = n_cats_per_tree[t];

        matrix[n_subjs, n_tree_cats] p_tree =
          probability_matrix[:, first:last];
        matrix[n_subjs, n_tree_cats] expected_tree =
          expected_counts[:, first:last];
        matrix[n_tree_cats, n_tree_cats] mean_within_covariance;

        mean_within_covariance =
          diag_matrix(to_vector(mean_expected[first:last]))
          - p_tree' * expected_tree / n_subjs;

        covariance_expected[first:last, first:last] +=
          (n_subjs - 1.0) / n_subjs * mean_within_covariance;
      }

      // T2: form all standardization weights as an outer product, then
      // evaluate the full matrix sum in one operation. Setting an inverse
      // standard deviation to zero preserves the previous behavior of
      // omitting cells involving a zero expected variance.
      for (c in 1:n_cats) {
        if (covariance_expected[c, c] > 0) {
          inverse_sd_expected[c] =
            1.0 / sqrt(covariance_expected[c, c]);
        } else {
          inverse_sd_expected[c] = 0;
        }
      }

      covariance_weights =
        inverse_sd_expected * inverse_sd_expected';

      t2_observed = sum(
        square(covariance_observed - covariance_expected)
        .* covariance_weights
      );
      t2_rep = sum(
        square(covariance_rep - covariance_expected)
        .* covariance_weights
      );

      {
        vector[3] rms_observed = count_covariance_rms(
          covariance_observed, covariance_expected, inverse_sd_expected
        );
        vector[3] rms_rep = count_covariance_rms(
          covariance_rep, covariance_expected, inverse_sd_expected
        );
        d_cov_observed = rms_observed[1];
        d_cov_diag_observed = rms_observed[2];
        d_cov_offdiag_observed = rms_observed[3];
        d_cov_rep = rms_rep[1];
        d_cov_diag_rep = rms_rep[2];
        d_cov_offdiag_rep = rms_rep[3];
      }
    }
  }
}
