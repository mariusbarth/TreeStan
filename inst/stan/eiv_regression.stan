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

  real gamma_zi_lpdf(vector y, real m, real s, real phi) {
    int N = num_elements(y);
    real lp = 0;

    for (n in 1:N) {
      lp += log_mix(
        phi,
        normal_lpdf(y[n] | 0, 0.05),              // near-zero component
        gamma_lpdf(y[n] | square(m / s), m / square(s))  // gamma slab
      );
    }
    return lp;
  }

  real normal_zi_lpdf(vector y, real m, real s, real phi) {
    int N = num_elements(y);
    real lp = 0;

    for (n in 1:N) {
      real lp_spike = normal_lpdf(y[n] | 0, 0.05);

      real lp_slab = y[n] < 0
        ? negative_infinity()
        : normal_lpdf(y[n] | m, s) - normal_lccdf(0 | m, s);

      lp += log_mix(phi, lp_spike, lp_slab);
    }
    return lp;
  }



  real switch_msd_lpdf(vector y, real m, real s, real phi, real code) {
    if(code == 1) return gamma_msd_lpdf(y | m, s);
    else if(code == 2) return lognormal_msd_lpdf(y | m, s);
    else if(code == 3) return exponential_msd_lpdf(y | m, s);
    else if(code == 4) return inv_gamma_msd_lpdf(y | m, s);
    else if(code == 5) return gamma_zi_lpdf(y | m, s, phi);
    else if(code == 6) return normal_zi_lpdf(y | m, s, phi);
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
  array[n_subjs, n_cats] int<lower=0> y;
  int<lower=1> n_marginal;
  matrix[n_subjs, n_preds] X;
  matrix[n_marginal, n_preds] X_marginal;

  array[n_trees] int n_cats_per_tree;
  array[n_trees] int first_cat_per_tree;


  matrix[n_branches, n_params] theta_to_branch_a;
  matrix[n_branches, n_params] theta_to_branch_b;
  matrix[n_branches, n_cats] branches_to_cats;

  int<lower=0, upper=1> show_data;
  int<lower=0, upper=1> make_predictions;
  int<lower=0, upper=1> set_priors;
  int<lower=1, upper=6> code;

  int<lower=1> n_new;
  matrix[n_new, 1] new_x;
}


parameters {
  matrix[n_crit  , n_subjs] deltahat_tilde_crit;
  cholesky_factor_corr[n_crit]   L_crit;
  vector<lower=0>[n_crit] sigma_crit;
  row_vector[n_crit] mu_crit;

  real lm_alpha;
  vector[1] lm_beta;
  real<lower=0> lm_sigma;


  matrix[n_subjs, 1] d_prime_vis;
  real<lower=0> mu_d_prime_vis;
  real<lower=0, upper=1> c_d_prime_vis;

  vector[n_subjs] d_prime_task;
  real mu_d_prime_task;
  real<lower=0> sigma_d_prime_task;
  real<lower=0> sigma_tilde_d_prime_vis;

  vector[n_subjs] d_prime_con_s;
  real<lower = 0, upper = 1> phi;
}

transformed parameters {

  // Random participant effects
  matrix[n_subjs, n_crit] deltahat_crit;
  matrix[n_subjs, n_crit] crit;

  real<lower=0> sigma_d_prime_vis; // = c_d_prime_vis * mu_d_prime_vis;

  // Level 1 parameter estimates
  array[n_subjs] vector<lower = 0, upper = 1>[n_params] theta;

  // Probability of category
  array[n_subjs] vector<lower=0, upper=1>[n_cats] probabilities;

  vector[n_subjs] d_prime_con = d_prime_con_s * .1;

  if(code == 5) {
    sigma_d_prime_vis = c_d_prime_vis * mu_d_prime_vis;
  } else {
    sigma_d_prime_vis = sigma_tilde_d_prime_vis;
  }


  // Rescale parameters ------------------------------------------------------

  // Draw participant effects from multivariate normal
  deltahat_crit = (diag_pre_multiply(sigma_crit, L_crit) * deltahat_tilde_crit)';

  crit = rep_matrix(mu_crit, n_subjs) + deltahat_crit;

  // Probitize Parameters
  for(s in 1:n_subjs) {
    // calculate probabilties from d_prime and crit

    theta[s, 1] = Phi( -crit[s, 1] + d_prime_vis[s, 1] / 2 );
    theta[s, 2] = Phi( -crit[s, 1] - d_prime_vis[s, 1] / 2 );

    theta[s, 3] = Phi( -crit[s, 2] + d_prime_task[s] / 2 + d_prime_con[s] / 2 );
    theta[s, 4] = Phi( -crit[s, 2] + d_prime_task[s] / 2 - d_prime_con[s] / 2 );
    theta[s, 5] = Phi( -crit[s, 2] - d_prime_task[s] / 2 + d_prime_con[s] / 2 );
    theta[s, 6] = Phi( -crit[s, 2] - d_prime_task[s] / 2 - d_prime_con[s] / 2 );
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

  // Means of multivariate normal
  target += std_normal_lpdf(mu_crit);

  // Correlations of multivariate normal
  target += lkj_corr_cholesky_lpdf(L_crit | 2);

  // Standard deviation of multivariate normal
  target += gamma_lpdf(sigma_crit | 2, 4);

  target += switch_msd_lpdf(to_vector(d_prime_vis) | mu_d_prime_vis, sigma_d_prime_vis, phi, code);
  target += gamma_lpdf(mu_d_prime_vis | 3, 1.5);
  target += beta_lpdf(c_d_prime_vis | 2, 5); // coefficient of variation: c = sigma / mu
  target += gamma_lpdf(sigma_tilde_d_prime_vis | 2, 1.5);

  target += beta_lpdf(phi | 1, 1);


  // target += std_normal_lpdf(to_vector(deltahat_tilde)); // to_vector(deltahat_tilde) ~ normal(0, 1);
  target += std_normal_lpdf(to_vector(deltahat_tilde_crit));

  {
    // regression with intermediates
    matrix[n_subjs, 1] scaled_d_prime_vis = d_prime_vis / sigma_d_prime_vis;
    // target += normal_id_glm_lpdf(d_prime_con_s | scaled_d_prime_vis, lm_alpha, lm_beta, lm_sigma);

  }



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
  vector[n_new] d_prime_con_hat = (lm_alpha + (new_x / sigma_d_prime_vis) * lm_beta) * .1;


  vector[n_subjs] p_spike_subject;
  real mean_d_prime_vis = mean(to_vector(d_prime_vis));

  {
    real alpha = square(mu_d_prime_vis / sigma_d_prime_vis);
    real beta  = mu_d_prime_vis / square(sigma_d_prime_vis);

    for (s in 1:n_subjs) {
      real log_spike;
      real log_slab;

      log_spike = log(phi) + normal_lpdf(d_prime_vis[s, 1] | 0, 0.05);

      if(code==5){
        log_slab  = log1m(phi) + gamma_lpdf(d_prime_vis[s, 1] | alpha, beta);
      } else {
        log_slab  = log1m(phi) + normal_lpdf(d_prime_vis[s, 1] | mu_d_prime_vis, sigma_d_prime_vis);
      }

      p_spike_subject[s] = exp(log_spike - log_sum_exp(log_spike, log_slab));
    }
  }


}


