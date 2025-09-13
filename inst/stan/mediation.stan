// Latent-Trait MPT Model -----------------------------------------------------

data {
  int<lower=1> n_subjs;   // subjects
  int<lower=1> n_preds;   // number of fixed effects (k)
  int<lower=1> n_params;  // MPT parameters
  int<lower=1> n_branches;// branches
  int<lower=1> n_cats;    // categories
  int<lower=1> n_trees;
  int<lower=0> y[n_subjs, n_cats];

  int<lower=0, upper=1> is_constant[n_params];
  real<lower=0, upper=1> constants[n_params];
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

  vector[n_subjs] lm_y;

  real lm_y_m;
  real lm_y_sd;

  vector[n_preds] lm_alpha_scale;
}

transformed data {

  vector[n_subjs] lm_y_z;

  vector[n_params] R2D2_cons_D2 = rep_vector(1, n_params);

  if(lm_y_sd > 0) {
    lm_y_z = (lm_y - lm_y_m) / lm_y_sd;
  } else {
    lm_y_z = rep_vector(0, n_subjs);
  }
}

parameters {
  matrix[n_params, n_subjs] deltahat_tilde;
  cholesky_factor_corr[n_params] L_Omega;
  vector<lower=0>[n_params] sigma;
  matrix[n_preds, n_params] beta;

  vector[n_preds] lm_alpha_tilde;
  vector[n_params] lm_zbeta;
  real <lower=0> lm_sigma;

  // parameters of the R2D2 prior
  real<lower=0,upper=1> R2D2_R2;
  simplex[n_params] R2D2_phi;

}

transformed parameters {
  # Fixed effects
  matrix[n_subjs, n_params] eta;


  // Random participant effects
  matrix[n_subjs, n_params] deltahat;

  // matrix[n_subjs, n_params] eta_plus_delta;

  vector[n_subjs] lm_y_z_predicted;

  // Level 1 parameter estimates
  matrix<lower = 0, upper = 1>[n_subjs, n_params] theta;
  matrix[n_subjs, n_params] theta_c;

  vector<lower = 0, upper = 1>[n_branches] branch_probabilities;

  // Probability of category
  vector<lower = 0, upper = 1>[n_cats] probabilities[n_subjs];



  // Rescale parameters ------------------------------------------------------
  // Fixed effects (probit scale)
  eta = X * beta;

  // Participants' deviations from group means (probit scale)
  deltahat = (diag_pre_multiply(sigma, L_Omega) * deltahat_tilde)';


  // Probitize Parameters and replace w/ constant values
  vector[n_params] theta_sd;
  vector[n_params] theta_m;


  for(p in 1:n_params) {
    if(is_constant[p]) {
      for (s in 1:n_subjs) {
        theta[s, p] = constants[p];
      }
      theta_sd[p] = 1;
      theta_m[p]  = constants[p];
    } else {
      for (s in 1:n_subjs) {
        theta[s, p] = Phi(eta[s, p] + deltahat[s, p]);
      }
      theta_sd[p] = sd(  col(theta, p));
      theta_m[p]  = mean(col(theta, p));
    }
    for (s in 1:n_subjs) {
      theta_c[s, p] = (theta[s, p] - theta_m[p]); #  / theta_sd[p];
    }
  }

  real R2D2_tau2 = lm_sigma^2 * R2D2_R2 / (1 - R2D2_R2);
  vector[n_params] lm_beta = lm_zbeta .* sqrt(R2D2_phi * R2D2_tau2);


  vector[n_preds] lm_alpha = lm_alpha_tilde .* lm_alpha_scale;
  # we use z-standardized theta as linear predictors
  vector[n_subjs] v_alpha = X * lm_alpha;
  lm_y_z_predicted = theta_c * lm_beta + v_alpha;

  // Data generating model ---------------------------------------------------
  for(s in 1:n_subjs) {
    branch_probabilities = exp(theta_to_branch_a * log(theta[s]')) .* exp(theta_to_branch_b * log1m(theta[s]'));
    probabilities[s] = ((branch_probabilities)' * branches_to_cats)';
  }



}

model {
  // Level 2 prior -----------------------------------------------------------

  // Means of multivariate normal
  target += std_normal_lpdf(to_vector(beta));

  // Correlations of multivariate normal
  target += lkj_corr_cholesky_lpdf(L_Omega | 1); // L_Omega ~ lkj_corr_cholesky(1);

  // Standard deviations of multivariate normal
  target += gamma_lpdf(sigma | 2, 3); // sigma ~ gamma(2, 3);
  // target += std_normal_lpdf(sigma) - normal_lccdf(0 | 0, 1); // sigma ~ normal(0, 1) T[0,];


  target += std_normal_lpdf(to_vector(deltahat_tilde)); // to_vector(deltahat_tilde) ~ normal(0, 1);


  // Likelihood --------------------------------------------------------------
  if(show_data) {
    for(s in 1:n_subjs) {
      for (t in 1:n_trees) {
        target += multinomial_lpmf(
          segment(y[s], first_cat_per_tree[t], n_cats_per_tree[t]) | segment(probabilities[s], first_cat_per_tree[t], n_cats_per_tree[t])
        );
      }
    }
  }

  # target += normal_id_glm_lpdf(vector lm_y | matrix lm_x, real lm_alpha, vector lm_beta, real lm_sigma);
  # target += normal_id_glm_lpdf(lm_y | eta + deltahat, lm_alpha, lm_beta, lm_sigma);
  if(show_data) {
    target += normal_id_glm_lpdf(lm_y_z | theta_c, v_alpha, lm_beta, lm_sigma);
  }
  target += normal_lpdf(lm_alpha_tilde| 0, 1);
  // target += normal_lpdf(lm_beta | 0, 2);
  target += std_normal_lpdf(lm_zbeta);
  target += student_t_lpdf(lm_sigma | 3, 0, 1);
  target += student_t_lcdf(0        | 3, 0, 1);
  // target += gamma_lpdf(lm_sigma | 2, 3);

  target += dirichlet_lpdf(R2D2_phi | R2D2_cons_D2);
  target += beta_lpdf(R2D2_R2 | 1, 1);
}

generated quantities{
  // vector[n_params] sample_sd;
  matrix[n_marginal, n_params] mu = X_marginal * beta;
  matrix[n_marginal, n_params] means = Phi(mu);
  cov_matrix[n_params] Sigma = multiply_lower_tri_self_transpose(diag_pre_multiply(sigma, L_Omega));

  // vector[n_params] lm_beta_star = lm_beta .* sample_sd / sd(lm_y);
  vector[n_subjs] residuals = (lm_y_z - lm_y_z_predicted) * lm_y_sd; // original-scale residuals
  matrix[n_subjs, n_params] predictions = diag_post_multiply(theta_c, lm_beta) * lm_y_sd + lm_y_m;
  matrix[n_subjs, n_params] y_marginalized = predictions + rep_matrix(residuals, n_params);
  // corr_matrix[n_params] rho  = multiply_lower_tri_self_transpose(L_Omega);

  // vector[n_params] lm_beta_original = lm_beta * lm_y_sd / theta_sd;



  // Fit statistic
  // int<lower=0> y_expected[n_subjs, n_cats];
  // for (s in 1:n_subjs) {
  //   y_expected[s] = probabilities[s]
  // }
}



