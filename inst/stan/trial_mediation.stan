// Trial-Level Latent-Trait MPT Model with Continuous Outcome -----------------

functions {
  #include include/count_discrepancies.stan
}

data {
  int<lower=1> n_trials;
  int<lower=1> n_groups;

  int<lower=1> n_params;
  int<lower=1, upper=n_params> n_free_params;
  int<lower=1> n_branches;
  int<lower=1> n_cats;
  int<lower=1> n_trees;

  // One observed MPT category per trial
  array[n_trials] int<lower=1, upper=n_cats> y;
  array[n_trials] int<lower=1, upper=n_trees> trial_tree;

  // MPT fixed effects
  int<lower=0> n_beta;
  matrix[n_trials, n_beta] X_beta;
  array[n_beta] int<lower=1, upper=n_free_params> beta_param;

  // MPT random effects
  int<lower=0> n_re;
  matrix[n_trials, n_re] Z_re;
  array[n_re] int<lower=1, upper=n_free_params> re_param;
  array[n_free_params] int<lower=0> n_re_per_param;
  array[n_free_params] int<lower=1> first_re_per_param;

  // Reference-grid predictions
  int<lower=1> n_reference;
  matrix[n_reference, n_beta] X_beta_reference;
  matrix[n_reference, n_re] Z_re_reference;

  // Trial -> grouping-unit mapping
  array[n_trials] int<lower=1, upper=n_groups> group;

  // Sparse category -> branch ranges
  array[n_cats] int<lower=1, upper=n_branches> first_branch_per_cat;
  array[n_cats] int<lower=1> n_branches_per_cat;

  // Tree -> category ranges (used for posterior prediction)
  array[n_trees] int<lower=1, upper=n_cats> first_cat_per_tree;
  array[n_trees] int<lower=1> n_cats_per_tree;

  // MPT equations
  matrix<lower=0>[n_branches, n_params] theta_to_branch_a;
  matrix<lower=0>[n_branches, n_params] theta_to_branch_b;

  // Fixed MPT parameters
  array[n_params] int<lower=0, upper=1> is_constant;
  array[n_params] real<lower=0, upper=1> constants;

  // Continuous outcome
  vector[n_trials] lm_y;
  real lm_y_m;
  real<lower=0> lm_y_sd;

  // Ordinary outcome fixed effects
  int<lower=0> n_lm_alpha;
  matrix[n_trials, n_lm_alpha] X_lm_alpha;
  vector[n_lm_alpha] lm_alpha_scale;

  // Outcome fixed effects involving theta()
  int<lower=0> n_lm_beta;
  matrix[n_trials, n_lm_beta] X_lm_beta;
  array[n_lm_beta, n_free_params] int<lower=0> theta_centered_lm;
  array[n_lm_beta, n_free_params] int<lower=0> theta_raw_lm;
  array[n_lm_beta, n_free_params] int<lower=0> delta_lm;
  array[n_lm_beta, n_free_params] int<lower=0> mu_lm;
  vector<lower=0>[n_lm_beta] lm_beta_prior_sd;

  // Outcome random effects
  int<lower=0> n_lm_re;
  matrix[n_trials, n_lm_re] Z_lm_re;
  int<lower=1> n_lm_groups;
  array[n_trials] int<lower=1, upper=n_lm_groups> lm_group;
  array[n_lm_re, n_free_params] int<lower=0> theta_centered_lm_re;
  array[n_lm_re, n_free_params] int<lower=0> theta_raw_lm_re;
  array[n_lm_re, n_free_params] int<lower=0> delta_lm_re;
  array[n_lm_re, n_free_params] int<lower=0> mu_lm_re;

  // Options
  int<lower=0, upper=1> do_lm;
  int<lower=0, upper=1> show_data;
  int<lower=0, upper=1> make_predictions;
  int<lower=0, upper=1> set_priors;
  int<lower=0, upper=1> joint_prior;
  int<lower=0, upper=1> mean_probability_parameterization;

  real<lower=0, upper=1> theta_clamp;
}


transformed data {
  real theta_low = theta_clamp;
  real theta_shrink = 1 - 2 * theta_clamp;

  vector[n_trials] lm_y_z = rep_vector(0.0, n_trials);

  if (do_lm) {
    lm_y_z = (lm_y - lm_y_m) / lm_y_sd;
  }

  // Map full MPT parameter indices to compact free-parameter indices,
  // and vice versa.
  array[n_params] int<lower=0, upper=n_free_params> param_to_free;
  array[n_free_params] int<lower=1, upper=n_params> free_to_param;

  {
    int q = 0;

    for (p in 1:n_params) {
      if (is_constant[p]) {
        param_to_free[p] = 0;
      } else {
        q += 1;
        param_to_free[p] = q;
        free_to_param[q] = p;
      }
    }
  }

  // Observed group-level category counts for posterior-predictive checks ----

  matrix[n_groups, n_cats] observed_counts =
    rep_matrix(0.0, n_groups, n_cats);

  row_vector[n_cats] mean_observed;

  matrix[n_groups, n_cats] centered_observed;

  matrix[n_cats, n_cats] covariance_observed;

  for (t in 1:n_trials) {
    observed_counts[group[t], y[t]] += 1;
  }

  mean_observed =
    rep_row_vector(1.0, n_groups)
    * observed_counts
    / n_groups;

  centered_observed =
    observed_counts
    - rep_matrix(mean_observed, n_groups);

  // Same divisor convention as the subject-level implementation.
  covariance_observed =
    crossprod(centered_observed)
    / n_groups;

}


parameters {
  // MPT fixed effects
  vector[n_beta] beta;

  // MPT random effects
  matrix[n_re, n_groups] re_raw;
  vector<lower=0>[n_re] re_sigma;
  cholesky_factor_corr[n_re] L_re;

  // Continuous-outcome fixed effects
  vector[n_lm_alpha] lm_alpha_tilde;
  vector[n_lm_beta] lm_beta;

  // Continuous-outcome random effects
  matrix[n_lm_re, n_lm_groups] lm_re_raw;
  vector<lower=0>[n_lm_re] lm_re_sigma;
  cholesky_factor_corr[n_lm_re] L_lm_re;

  // Continuous-outcome residual SD on standardized outcome scale
  vector<lower=0>[do_lm] lm_sigma;
}


transformed parameters {
  // Quantities required outside this block ----

  matrix[n_re, n_re] Sigma_re = rep_matrix(0.0, n_re, n_re);

  matrix<lower=0, upper=1>[n_trials, n_params] theta;
  matrix[n_trials, n_free_params] delta;
  matrix[n_trials, n_free_params] latent_location;

  vector[n_lm_alpha] lm_alpha = lm_alpha_tilde .* lm_alpha_scale;

  vector[do_lm * n_trials] lm_y_z_predicted = rep_vector(0.0, do_lm * n_trials);


  // Local trial-level calculations ----

  {
    matrix[n_trials, n_free_params] linear_predictor =
      rep_matrix(0.0, n_trials, n_free_params);

    matrix[n_trials, n_free_params] random_effect =
      rep_matrix(0.0, n_trials, n_free_params);


    // MPT fixed effects ----

    for (k in 1:n_beta) {
      int q = beta_param[k];

      linear_predictor[:, q] +=
        X_beta[:, k] * beta[k];
    }


    // MPT random effects ----

    if (n_re > 0) {
      matrix[n_re, n_re] L_Sigma =
        diag_pre_multiply(re_sigma, L_re);

      matrix[n_groups, n_re] re_effect =
        (L_Sigma * re_raw)';

      Sigma_re =
        multiply_lower_tri_self_transpose(L_Sigma);

      for (k in 1:n_re) {
        int q = re_param[k];

        for (t in 1:n_trials) {
          random_effect[t, q] +=
            Z_re[t, k]
            * re_effect[group[t], k];
        }
      }
    }


    // Mean-probability parameterization ----

    if (mean_probability_parameterization) {

      matrix[n_trials, n_free_params] random_variance =
        rep_matrix(0.0, n_trials, n_free_params);

      // Var(z'b) = z' Sigma z
      if (n_re > 0) {
        for (q in 1:n_free_params) {
          int n_q = n_re_per_param[q];

          if (n_q > 0) {
            int first = first_re_per_param[q];

            matrix[n_trials, n_q] Z_q =
              block(
                Z_re
                , 1, first
                , n_trials, n_q
              );

            matrix[n_q, n_q] Sigma_q =
              block(
                Sigma_re
                , first, first
                , n_q, n_q
              );

            random_variance[:, q] =
              rows_dot_product(
                Z_q * Sigma_q
                , Z_q
              );
          }
        }
      }


      // Optional joint-prior attenuation
      if (joint_prior) {
        matrix[n_trials, n_free_params] attenuation =
          Phi(linear_predictor);

        attenuation = sqrt(
          4
          * attenuation
          .* (1 - attenuation)
        );

        linear_predictor =
          linear_predictor
          .* sqrt(
            1
            + square(attenuation)
              .* random_variance
          );

        random_effect =
          attenuation .* random_effect;

      } else {

        linear_predictor =
          linear_predictor
          .* sqrt(
            1 + random_variance
          );
      }
    }


    // Save the effective latent deviations used by the MPT and outcome model.
    delta = random_effect;
    latent_location = linear_predictor;

    // Trial-specific MPT parameters ----

    for (p in 1:n_params) {

      if (is_constant[p]) {

        theta[:, p] =
          rep_vector(
            constants[p] * theta_shrink
              + theta_low
            , n_trials
          );

      } else {

        int q = param_to_free[p];

        theta[:, p] =
          Phi(
            latent_location[:, q]
            + delta[:, q]
          )
          * theta_shrink
          + theta_low;
      }
    }


    // Continuous-outcome model ----

    if (do_lm) {
      matrix[n_trials, n_free_params] theta_centered =
        rep_matrix(
          0.0
          , n_trials
          , n_free_params
        );

      vector[n_trials] lm_predictor =
        rep_vector(0.0, n_trials);

      vector[n_trials] lm_random_effect =
        rep_vector(0.0, n_trials);


      // Center theta() ----

      for (q in 1:n_free_params) {
        int p = free_to_param[q];

        vector[n_groups] group_sum =
          rep_vector(0.0, n_groups);

        array[n_groups] int group_n =
          rep_array(0, n_groups);

        real theta_mean = 0.0;

        for (t in 1:n_trials) {
          group_sum[group[t]] += theta[t, p];
          group_n[group[t]] += 1;
        }

        for (g in 1:n_groups) {
          theta_mean +=
            group_sum[g] / group_n[g];
        }

        theta_mean /= n_groups;

        theta_centered[:, q] =
          theta[:, p]
          - rep_vector(
              theta_mean
              , n_trials
            );
      }


      // Ordinary outcome fixed effects ----

      if (n_lm_alpha > 0) {
        lm_predictor +=
          X_lm_alpha * lm_alpha;
      }


      // Fixed theta() effects ----

      for (k in 1:n_lm_beta) {
        vector[n_trials] x_k =
          X_lm_beta[:, k];

        for (q in 1:n_free_params) {
          int p = free_to_param[q];

          if (theta_centered_lm[k, q] > 0) {
            for (j in 1:theta_centered_lm[k, q]) {
              x_k .*= theta_centered[:, q];
            }
          }

          if (theta_raw_lm[k, q] > 0) {
            for (j in 1:theta_raw_lm[k, q]) {
              x_k .*= theta[:, p];
            }
          }
          if (delta_lm[k, q] > 0) {
            for (j in 1:delta_lm[k, q]) {
              x_k .*= random_effect[:, q];
            }
          }
          if (mu_lm[k, q] > 0) {
            for (j in 1:mu_lm[k, q]) {
              x_k .*= latent_location[:, q];
            }
          }
        }

        lm_predictor +=
          x_k * lm_beta[k];
      }


      // Outcome random effects ----

      if (n_lm_re > 0) {
        matrix[n_lm_re, n_lm_re] L_lm_Sigma =
          diag_pre_multiply(
            lm_re_sigma
            , L_lm_re
          );

        matrix[n_lm_groups, n_lm_re] lm_re_effect =
          (L_lm_Sigma * lm_re_raw)';

        for (k in 1:n_lm_re) {
          vector[n_trials] z_k =
            Z_lm_re[:, k];

          for (q in 1:n_free_params) {
            int p = free_to_param[q];

            if (theta_centered_lm_re[k, q] > 0) {
              for (j in 1:theta_centered_lm_re[k, q]) {
                z_k .*= theta_centered[:, q];
              }
            }

            if (theta_raw_lm_re[k, q] > 0) {
              for (j in 1:theta_raw_lm_re[k, q]) {
                z_k .*= theta[:, p];
              }
            }
            if (delta_lm_re[k, q] > 0) {
              for (j in 1:delta_lm_re[k, q]) {
                z_k .*= random_effect[:, q];
              }
            }
            if (mu_lm_re[k, q] > 0) {
              for (j in 1:mu_lm_re[k, q]) {
                z_k .*= latent_location[:, q];
              }
            }
          }

          for (t in 1:n_trials) {
            lm_random_effect[t] +=
              z_k[t]
              * lm_re_effect[lm_group[t], k];
          }
        }
      }

      lm_y_z_predicted =
        lm_predictor + lm_random_effect;
    }
  }
}


model {
  // MPT priors ----

  if (set_priors) {
    if (n_beta > 0) {
      target += std_normal_lpdf(beta);
    }

    if (n_re > 0) {
      target += gamma_lpdf(re_sigma | 2, 3);
    }

    if (n_re > 1) {
      target += lkj_corr_cholesky_lpdf(L_re | 1);
    }
  }

  // Continuous-outcome priors ----
  if(do_lm && set_priors) {
    if (n_lm_alpha > 0) {
      target += std_normal_lpdf(lm_alpha_tilde);
    }

    if (n_lm_beta > 0) {
      target += normal_lpdf(lm_beta | 0, lm_beta_prior_sd);
    }

    if (n_lm_re > 0) {
      target += gamma_lpdf(lm_re_sigma | 2, 3);
    }

    if (n_lm_re > 1) {
      target += lkj_corr_cholesky_lpdf(L_lm_re | 1);
    }

    target += student_t_lpdf(lm_sigma[1] | 3, 0, 0.5);
  }

  // Non-centered random effects define their respective grouping-unit
  // distributions and therefore remain standard normal irrespective of
  // set_priors.
  if (n_re > 0) {
    target += std_normal_lpdf(to_vector(re_raw));
  }

  if (do_lm && n_lm_re > 0) {
    target += std_normal_lpdf(to_vector(lm_re_raw));
  }


  // Trial-wise MPT likelihood ----

  if (show_data) {
    for (t in 1:n_trials) {
      int c = y[t];
      int first = first_branch_per_cat[c];
      int n_branch = n_branches_per_cat[c];

      vector[n_branch] log_branch_probability =
        block(theta_to_branch_a, first, 1, n_branch, n_params)
          * log(theta[t]')
        + block(theta_to_branch_b, first, 1, n_branch, n_params)
          * log1m(theta[t]');

      target += log_sum_exp(log_branch_probability);
    }
  }


  // Continuous-outcome likelihood ----
  if(do_lm && show_data) {
    target += normal_lpdf(lm_y_z | lm_y_z_predicted, lm_sigma[1]);
  }
}


generated quantities {
  // Lower triangle of the MPT random-effect correlation matrix ----
  vector[n_re * (n_re - 1) / 2] rho_lower;

  if (n_re > 1) {
    matrix[n_re, n_re] Omega =
      multiply_lower_tri_self_transpose(L_re);
    int k = 1;

    for (j in 1:(n_re - 1)) {
      for (i in (j + 1):n_re) {
        rho_lower[k] = Omega[i, j];
        k += 1;
      }
    }
  }


  // Reference-grid MPT predictions ----

  matrix[n_reference, n_free_params] reference_predictor =
    rep_matrix(0.0, n_reference, n_free_params);

  matrix[n_reference, n_free_params] reference_random_variance =
    rep_matrix(0.0, n_reference, n_free_params);

  matrix[n_reference, n_free_params] reference_attenuation =
    rep_matrix(1.0, n_reference, n_free_params);

  matrix[n_reference, n_free_params] reference_effective_random_variance =
    rep_matrix(0.0, n_reference, n_free_params);

  matrix[n_reference, n_free_params] reference_latent_location =
    rep_matrix(0.0, n_reference, n_free_params);

  matrix[n_reference, n_free_params] reference_mean_probability =
    rep_matrix(0.0, n_reference, n_free_params);


  // Fixed effects ----

  for (k in 1:n_beta) {
    int q = beta_param[k];

    reference_predictor[:, q] +=
      X_beta_reference[:, k] * beta[k];
  }


  // Random-effect variance ----

  if (n_re > 0) {
    for (q in 1:n_free_params) {
      int n_q = n_re_per_param[q];

      if (n_q > 0) {
        int first = first_re_per_param[q];

        matrix[n_reference, n_q] Z_q =
          block(
            Z_re_reference
            , 1, first
            , n_reference, n_q
          );

        matrix[n_q, n_q] Sigma_q =
          block(
            Sigma_re
            , first, first
            , n_q, n_q
          );

        reference_random_variance[:, q] =
          rows_dot_product(
            Z_q * Sigma_q
            , Z_q
          );
      }
    }
  }


  // Mean-probability parameterization ----

  if (mean_probability_parameterization) {

    reference_mean_probability =
      Phi(reference_predictor);

    if (joint_prior) {
      reference_attenuation = sqrt(
        4
        * reference_mean_probability
        .* (1 - reference_mean_probability)
      );
    }

    reference_effective_random_variance =
      square(reference_attenuation)
      .* reference_random_variance;

    reference_latent_location =
      reference_predictor
      .* sqrt(
        1 + reference_effective_random_variance
      );

  } else {

    reference_latent_location =
      reference_predictor;

    reference_effective_random_variance =
      reference_random_variance;

    reference_mean_probability =
      Phi(
        reference_predictor
        ./ sqrt(
          1 + reference_random_variance
        )
      );
  }


  // Klauer's posterior-predictive model checks ----

  real<lower=0> t1_observed = 0;
  real<lower=0> t1_rep = 0;
  real<lower=0> t2_observed = 0;
  real<lower=0> t2_rep = 0;

  // Negative sentinels remain when predictions or a discrepancy are unavailable.
  real w_observed = -1;
  real w_rep = -1;
  real d_cov_observed = -1;
  real d_cov_rep = -1;
  real d_cov_diag_observed = -1;
  real d_cov_diag_rep = -1;
  real d_cov_offdiag_observed = -1;
  real d_cov_offdiag_rep = -1;

  vector<lower=0>[n_groups] t1_individual_observed = rep_vector(0.0, n_groups);

  vector<lower=0>[n_groups] t1_individual_rep = rep_vector(0.0, n_groups);


  // MPT posterior predictions ----

  array[n_trials] int y_rep = y;

  if (make_predictions) {

    matrix[n_groups, n_cats] expected_counts =
      rep_matrix(0.0, n_groups, n_cats);

    matrix[n_groups, n_cats] replicated_counts =
      rep_matrix(0.0, n_groups, n_cats);

    // Sum of trial-specific conditional category-count covariance matrices.
    matrix[n_cats, n_cats] within_covariance_sum =
      rep_matrix(0.0, n_cats, n_cats);


    // Generate responses and accumulate expected counts ----

    for (t in 1:n_trials) {
      int tree = trial_tree[t];
      int first_cat = first_cat_per_tree[tree];
      int n_cat = n_cats_per_tree[tree];
      int last_cat = first_cat + n_cat - 1;

      vector[n_cat] log_category_probability;

      for (j in 1:n_cat) {
        int c = first_cat + j - 1;
        int first_branch = first_branch_per_cat[c];
        int n_branch = n_branches_per_cat[c];

        vector[n_branch] log_branch_probability =
          block(
            theta_to_branch_a
            , first_branch, 1
            , n_branch, n_params
          ) * log(theta[t]')
          + block(
            theta_to_branch_b
            , first_branch, 1
            , n_branch, n_params
          ) * log1m(theta[t]');

        log_category_probability[j] =
          log_sum_exp(log_branch_probability);
      }

      {
        vector[n_cat] p =
          softmax(log_category_probability);

        // Expected counts for this grouping unit.
        expected_counts[
          group[t]
          , first_cat:last_cat
        ] += p';

        // Conditional covariance of a single categorical response:
        //
        //   diag(p_t) - p_t p_t'
        //
        // Cross-tree elements remain zero.
        within_covariance_sum[
          first_cat:last_cat
          , first_cat:last_cat
        ] += diag_matrix(p) - p * p';

        // Replicated response.
        y_rep[t] =
          first_cat - 1
          + categorical_rng(p);

        replicated_counts[
          group[t]
          , y_rep[t]
        ] += 1;
      }
    }


    // Individual T1 ----

    {
      matrix[n_groups, n_cats] inverse_expected_counts =
        elt_divide(
          rep_matrix(1.0, n_groups, n_cats)
          , expected_counts
            + rep_matrix(1e-12, n_groups, n_cats)
        );

      t1_individual_observed = (
        square(
          observed_counts - expected_counts
        )
        .* inverse_expected_counts
      ) * rep_vector(1.0, n_cats);

      t1_individual_rep = (
        square(
          replicated_counts - expected_counts
        )
        .* inverse_expected_counts
      ) * rep_vector(1.0, n_cats);
    }


    // T1 ----

    {
      row_vector[n_cats] mean_expected =
        rep_row_vector(1.0, n_groups)
        * expected_counts
        / n_groups;

      row_vector[n_cats] mean_rep =
        rep_row_vector(1.0, n_groups)
        * replicated_counts
        / n_groups;

      row_vector[n_cats] inverse_mean_expected;

      for (c in 1:n_cats) {
        inverse_mean_expected[c] =
          1.0 / fmax(
            mean_expected[c]
            , 1e-12
          );
      }

      t1_observed = sum(
        square(
          mean_observed - mean_expected
        )
        .* inverse_mean_expected
      );

      t1_rep = sum(
        square(
          mean_rep - mean_expected
        )
        .* inverse_mean_expected
      );


      // T2 ----

      w_observed = count_cohen_w(t1_observed, n_groups, sum(observed_counts));
      w_rep = count_cohen_w(t1_rep, n_groups, sum(observed_counts));

      if (n_groups > 1) {
        matrix[n_groups, n_cats] centered_expected =
          expected_counts
          - rep_matrix(
              mean_expected
              , n_groups
            );

        matrix[n_groups, n_cats] centered_rep =
          replicated_counts
          - rep_matrix(
              mean_rep
              , n_groups
            );

        matrix[n_cats, n_cats] covariance_expected =
          crossprod(centered_expected)
          / n_groups;

        matrix[n_cats, n_cats] covariance_rep =
          crossprod(centered_rep)
          / n_groups;

        vector[n_cats] inverse_sd_expected;

        matrix[n_cats, n_cats] covariance_weights;


        // Expected covariance of group-level category counts:
        //
        //   covariance of expected counts
        //   + expected within-group sampling covariance.
        covariance_expected +=
          (n_groups - 1.0)
          / square(n_groups)
          * within_covariance_sum;


        // Scale covariance discrepancies by expected SDs.
        for (c in 1:n_cats) {
          if (covariance_expected[c, c] > 0) {
            inverse_sd_expected[c] =
              1.0
              / sqrt(
                  covariance_expected[c, c]
                );
          } else {
            inverse_sd_expected[c] = 0;
          }
        }

        covariance_weights =
          inverse_sd_expected
          * inverse_sd_expected';


        t2_observed = sum(
          square(
            covariance_observed
            - covariance_expected
          )
          .* covariance_weights
        );

        t2_rep = sum(
          square(
            covariance_rep
            - covariance_expected
          )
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


  // Continuous-outcome posterior predictions ----

  vector[do_lm * n_trials] lm_y_predicted =
    rep_vector(0.0, do_lm * n_trials);

  vector[do_lm * n_trials] lm_y_rep =
    rep_vector(0.0, do_lm * n_trials);

  if (do_lm) {

    // Fitted values on the original outcome scale.
    lm_y_predicted =
      lm_y_z_predicted * lm_y_sd
      + rep_vector(
          lm_y_m
          , n_trials
        );

    if (make_predictions) {
      for (t in 1:n_trials) {
        lm_y_rep[t] =
          normal_rng(
            lm_y_predicted[t]
            , lm_sigma[1] * lm_y_sd
          );
      }
    }
  }
}
