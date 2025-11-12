// Errors-in-Variables Regression model-----------------------------------------

data {
  int<lower=1> n_subjs;   // subjects
  int<lower=1> n_preds;   // number of fixed effects (k)
  int<lower=1> n_params;  // MPT parameters
  int<lower=1> n_branches;// branches
  int<lower=1> n_cats;    // categories
  int<lower=1> n_trees;
  int<lower=0> y[n_subjs, n_cats];
  // int<lower=1> n_eta;
  int<lower=1> n_marginal;
  matrix[n_subjs, n_preds] X;
  matrix[n_marginal, n_preds] X_marginal;

  int n_cats_per_tree[n_trees];
  int first_cat_per_tree[n_trees];

  // real matrix_a[n_branches, n_cats, n_params];
  // real matrix_b[n_branches, n_cats, n_params];

  matrix[n_branches, n_params] theta_to_branch_a;
  matrix[n_branches, n_params] theta_to_branch_b;
  matrix[n_branches, n_cats] branches_to_cats;

  int<lower=0, upper=1> show_data;
  int<lower=0, upper=1> make_predictions;
  int<lower=0, upper=1> set_priors;
}


parameters {
  matrix[n_params, n_subjs] deltahat_tilde;
  cholesky_factor_corr[n_params] L_Omega;
  vector<lower=0>[n_params] sigma;
  matrix[n_preds, n_params] beta;

  vector[n_subjs] d_prime_conditioning;
  vector[n_subjs] criterion_conditioning;
  real lm_alpha;
  vector[1] lm_beta;
  real lm_sigma;
}

transformed parameters {
  # Fixed effects
  matrix[n_subjs, n_params] eta;


  // Random participant effects
  matrix[n_subjs, n_params] deltahat;
  matrix[n_subjs, n_params] z;
  matrix[n_subjs, 1] d_prime_vis;

  // Level 1 parameter estimates
  vector<lower = 0, upper = 1>[n_params] theta[n_subjs];

  // Probability of category
  vector<lower=0, upper=1>[n_cats] probabilities[n_subjs];


  // Rescale parameters ------------------------------------------------------
  // Fixed effects
  eta = X * beta;


  // Draw participant effects from multivariate normal
  deltahat = (diag_pre_multiply(sigma, L_Omega) * deltahat_tilde)';

  z = eta + deltahat;





  // Probitize Parameters
  for(s in 1:n_subjs) {
    // calculate probabilties from d_prime_conditioning and criterion_conditioning
    // theta[s, 3] = Phi(d_prime_conditioning[s] + criterion_conditioning[s]); //conditioning_hit
    // theta[s, 4] = Phi(d_prime_conditioning[s] - criterion_conditioning[s]); //conditioning_cr

    theta[s, 1] = Phi(  d_prime_vis[s, 1]);
    theta[s, 2] = Phi(- d_prime_vis[s, 1]);

    for(p in 1:n_params) {
      theta[s, p] = Phi(z[s, p]);
    }
    d_prime_vis[s, 1] = z[s, 1] - z[s, 2]; // inv_Phi(H) - inv_Phi(FA)
  }

  // Data generating model ---------------------------------------------------
  for(s in 1:n_subjs) {
    vector [n_branches] branch_probabilities;
    branch_probabilities = exp(theta_to_branch_a * log(theta[s])) .* exp(theta_to_branch_b * log1m(theta[s]));
    probabilities[s] = ((branch_probabilities)' * branches_to_cats)';
  }
}

model {
  // Level 2 prior -----------------------------------------------------------

    if(set_priors) {
      // Means of multivariate normal
      target += std_normal_lpdf(to_vector(beta));

      // Correlations of multivariate normal
      target += lkj_corr_cholesky_lpdf(L_Omega | 1); // L_Omega ~ lkj_corr_cholesky(1);

      // Standard deviation of multivariate normal
      target += gamma_lpdf(sigma | 2, 3); // sigma ~ gamma(2, 3);
      // target += std_normal_lpdf(sigma) - normal_lccdf(0 | 0, 1); // sigma ~ normal(0, 1) T[0,];
    }

  target += std_normal_lpdf(to_vector(deltahat_tilde)); // to_vector(deltahat_tilde) ~ normal(0, 1);

  target += normal_id_glm_lpdf(d_prime_conditioning | d_prime_vis, lm_alpha, lm_beta, lm_sigma);

  target += student_t_lpdf(lm_alpha | 3, 0, 1);
  target += student_t_lpdf(lm_beta  | 3, 0, 1);
  target += student_t_lpdf(lm_sigma | 3, 0, 1);

  target += student_t_lpdf(criterion_conditioning | 3, 0, 1);


  // Likelihood --------------------------------------------------------------
  if(show_data) {
    for(s in 1:n_subjs) {
      for (t in 1:n_trees) {
        target += multinomial_lpmf(segment(y[s], first_cat_per_tree[t], n_cats_per_tree[t]) | segment(probabilities[s], first_cat_per_tree[t], n_cats_per_tree[t]));
      }
    }
  }
}

generated quantities{
  matrix[n_marginal, n_params] mu = X_marginal * beta;
  matrix[n_marginal, n_params] means = Phi(mu);
  cov_matrix[n_params] Sigma = multiply_lower_tri_self_transpose(diag_pre_multiply(sigma, L_Omega));
  // corr_matrix[n_params] rho  = multiply_lower_tri_self_transpose(L_Omega);

  // Fit statistic
  // int<lower=0> y_expected[n_subjs, n_cats];
  // for (s in 1:n_subjs) {
  //   y_expected[s] = probabilities[s]
  // }
}



