// Errors-in-Variables Regression model-----------------------------------------
functions {
  real gamma_msd_lpdf(vector y, real m, real s) {
    return gamma_lpdf(y | square(m / s), m / square(s));  // shape, rate
  }

  real lognormal_msd_lpdf(vector y, real m, real s) {
    real mu_log = log(square(m) / sqrt(square(m) + square(s)));
    real sigma_log = sqrt(log1p(square(s) / square(m)));
    return lognormal_lpdf(y | mu_log, sigma_log);
  }

  real exponential_msd_lpdf(vector y, real m, real s) {
    return exponential_lpdf(y | 1 / m); // beta is inverse scale, s cannot be used!!!
  }
  real inv_gamma_msd_lpdf(vector y, real m, real s) {
    real alpha = 2 + ( square(m) + square(s) ) / square(s);
    return inv_gamma_lpdf(y | alpha, m*(alpha-1));
  }


  real switch_msd_lpdf(vector y, real m, real s, real code) {
    if(code == 1) return gamma_msd_lpdf(y | m, s);
    else if(code == 2) return lognormal_msd_lpdf(y | m, s);
    else if(code == 3) return exponential_msd_lpdf(y | m, s);
    else if(code == 4) return inv_gamma_msd_lpdf(y | m, s);
    else reject("switch_msd_lpdf: unsupported code=", code);
    return negative_infinity();
  }

  // switch function
}


data {
  int<lower=1> n_subjs;   // subjects
  int<lower=1> n_preds;   // number of fixed effects (k)
  int<lower=1> n_params;  // MPT parameters
  int<lower=1> n_branches;// branches
  int<lower=1> n_cats;    // categories
  int<lower=1> n_trees;
  int<lower=1> n_crit;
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
  int<lower=1, upper=4> code;

  int<lower=1> n_new;
  matrix[n_new, 1] new_x;
}


parameters {
  matrix[n_params, n_subjs] deltahat_tilde;
  matrix[n_crit  , n_subjs] deltahat_tilde_crit;
  cholesky_factor_corr[n_params] L_Omega;
  cholesky_factor_corr[n_crit]   L_crit;
  vector<lower=0>[n_params] sigma;
  vector<lower=0>[n_crit] sigma_crit;
  row_vector[n_crit] mu_crit;
  matrix[n_preds, n_params] beta;

  real lm_alpha;
  vector[1] lm_beta;
  real<lower=0> lm_sigma;


  matrix<lower = 0>[n_subjs, 1] d_prime_vis;
  real<lower=0> mu_d_prime_vis;
  real<lower=0> sigma_d_prime_vis;

  vector[n_subjs] d_prime_task;
  real mu_d_prime_task;
  real<lower=0> sigma_d_prime_task;

  vector[n_subjs] d_prime_con;

}

transformed parameters {
  # Fixed effects
  matrix[n_subjs, n_params] eta;


  // Random participant effects
  matrix[n_subjs, n_params] deltahat;
  matrix[n_subjs, n_crit] deltahat_crit;
  matrix[n_subjs, n_params] z;
  matrix[n_subjs, n_crit] crit;



  // Level 1 parameter estimates
  vector<lower = 0, upper = 1>[n_params] theta[n_subjs];

  // Probability of category
  vector<lower=0, upper=1>[n_cats] probabilities[n_subjs];


  // Rescale parameters ------------------------------------------------------
  // Fixed effects
  eta = X * beta;


  // Draw participant effects from multivariate normal
  deltahat = (diag_pre_multiply(sigma, L_Omega) * deltahat_tilde)';
  deltahat_crit = (diag_pre_multiply(sigma_crit, L_crit) * deltahat_tilde_crit)';

  z = eta + deltahat;
  crit = rep_matrix(mu_crit, n_subjs) + deltahat_crit;






  // Probitize Parameters
  for(s in 1:n_subjs) {
    // calculate probabilties from d_prime_conditioning and criterion_conditioning
    // theta[s, 3] = Phi(d_prime_conditioning[s] + criterion_conditioning[s]); //conditioning_hit
    // theta[s, 4] = Phi(d_prime_conditioning[s] - criterion_conditioning[s]); //conditioning_cr

    theta[s, 1] = Phi( -crit[s, 1] + d_prime_vis[s, 1] / 2 );
    theta[s, 2] = Phi( -crit[s, 1] - d_prime_vis[s, 1] / 2 );

    // p_r1c1s1[i] = Phi(- crit_y[i] + gamma_y[i]/2 + dprime_y[i]/2 );  # "cat1"|cat1, prime1
    // p_r1c1s2[i] = Phi(- crit_y[i] + gamma_y[i]/2 - dprime_y[i]/2 );  # "cat1"|cat1, prime2
    // p_r1c2s2[i] = Phi(- crit_y[i] - gamma_y[i]/2 + dprime_y[i]/2 );  # "cat1"|cat2, prime2
    // p_r1c2s1[i] = Phi(- crit_y[i] - gamma_y[i]/2 - dprime_y[i]/2 );  # "cat1"|cat2, prime1

    theta[s, 3] = Phi( -crit[s, 2] + d_prime_task[s] / 2 + d_prime_con[s] / 2 );
    theta[s, 4] = Phi( -crit[s, 2] + d_prime_task[s] / 2 - d_prime_con[s] / 2 );
    theta[s, 5] = Phi( -crit[s, 2] - d_prime_task[s] / 2 + d_prime_con[s] / 2 );
    theta[s, 6] = Phi( -crit[s, 2] - d_prime_task[s] / 2 - d_prime_con[s] / 2 );

    // for(p in 3:n_params) {
    //   theta[s, p] = Phi(z[s, p]);
    // }
    // d_prime_vis[s, 1] = z[s, 1] - z[s, 2]; // inv_Phi(H) - inv_Phi(FA)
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
      target += std_normal_lpdf(mu_crit);

      // Correlations of multivariate normal
      target += lkj_corr_cholesky_lpdf(L_Omega | 1); // L_Omega ~ lkj_corr_cholesky(1);
      target += lkj_corr_cholesky_lpdf(L_crit | 1);

      // Standard deviation of multivariate normal
      target += gamma_lpdf(sigma | 2, 3); // sigma ~ gamma(2, 3);
      target += gamma_lpdf(sigma_crit | 2, 3);
      // target += std_normal_lpdf(sigma) - normal_lccdf(0 | 0, 1); // sigma ~ normal(0, 1) T[0,];
    }

  target += switch_msd_lpdf(to_vector(d_prime_vis) | mu_d_prime_vis, sigma_d_prime_vis, code);
  target += gamma_lpdf(mu_d_prime_vis | 1.5, 2);
  target += gamma_lpdf(sigma_d_prime_vis | 0.5, 2);

  target += std_normal_lpdf(to_vector(deltahat_tilde)); // to_vector(deltahat_tilde) ~ normal(0, 1);
  target += std_normal_lpdf(to_vector(deltahat_tilde_crit));

  target += normal_id_glm_lpdf(d_prime_con | d_prime_vis, lm_alpha, lm_beta, lm_sigma);

  target += normal_lpdf(mu_d_prime_task | 0, 2);
  target += gamma_lpdf(sigma_d_prime_task | 2, 3);
  target += normal_lpdf(d_prime_task | mu_d_prime_task, sigma_d_prime_task);

  target += student_t_lpdf(lm_alpha | 3, 0, 1);
  target += student_t_lpdf(lm_beta  | 3, 0, 1);
  target += student_t_lpdf(lm_sigma | 3, 0, 1);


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
  vector[n_new] d_prime_con_hat = lm_alpha + new_x * lm_beta;
  // corr_matrix[n_params] rho  = multiply_lower_tri_self_transpose(L_Omega);

  // Fit statistic
  // int<lower=0> y_expected[n_subjs, n_cats];
  // for (s in 1:n_subjs) {
  //   y_expected[s] = probabilities[s]
  // }
}



