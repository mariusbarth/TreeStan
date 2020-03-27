// Latent-Trait MPT Model -----------------------------------------------------

data {
  int<lower=1> n_subjs;   // subjects
  int<lower=1> n_conds;   // within-Ss conditions
  int<lower=1> n_params;  // MPT parameters
  int<lower=1> n_branches;// branches
  int<lower=1> n_cats;    // categories
  int<lower=1> n_trees;
  int<lower=0> y[n_subjs, n_cats];

  int n_cats1;
  int n_cats2;
  int n_cats3;
  int n_cats4;
  int n_cats5;
  int n_cats6;
  int n_cats7;
  int n_cats8;
  int n_cats9;
  int idx1[n_cats1];
  int idx2[n_cats2];
  int idx3[n_cats3];
  int idx4[n_cats4];
  int idx5[n_cats5];
  int idx6[n_cats6];
  int idx7[n_cats7];
  int idx8[n_cats8];
  int idx9[n_cats9];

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
  vector[n_params] mu;
}

transformed parameters {
  // Random participant effects
  matrix[n_subjs, n_params] deltahat;

  // Level 1 parameter estimates
  vector<lower = 0, upper = 1>[n_params] theta[n_subjs];

  // Probability of category
  vector<lower=0, upper=1>[n_cats] probabilities[n_subjs];


  // Rescale parameters ------------------------------------------------------

  // Draw participant effects from multivariate normal
  deltahat = (diag_pre_multiply(sigma, L_Omega) * deltahat_tilde)';

  // Probitize Parameters
  for(s in 1:n_subjs) {
    for(p in 1:n_params) {
      theta[s, p] = Phi(mu[p] + deltahat[s, p]);
    }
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
      target += std_normal_lpdf(mu);

      // Correlations of multivariate normal
      target += lkj_corr_cholesky_lpdf(L_Omega | 2); // L_Omega ~ lkj_corr_cholesky(2);

      // Standard deviation of multivariate normal
      // target += gamma_lpdf(sigma | 2, 3); // sigma_4vs8 ~ gamma(2, 3);
      target += std_normal_lpdf(sigma) - normal_lccdf(0 | 0, 1); // sigma ~ normal(0, 1) T[0,];
    }

  target += std_normal_lpdf(to_vector(deltahat_tilde)); // to_vector(deltahat_tilde) ~ normal(0, 1);


  // Likelihood --------------------------------------------------------------
  if(show_data) {
    for(s in 1:n_subjs) {
      target += multinomial_lpmf(y[s][idx1] | probabilities[s][idx1]);
      if(n_trees > 1) {
        target += multinomial_lpmf(y[s][idx2] | probabilities[s][idx2]);
        if(n_trees > 2) {
          target += multinomial_lpmf(y[s][idx3] | probabilities[s][idx3]);
          if(n_trees > 3) {
            target += multinomial_lpmf(y[s][idx4] | probabilities[s][idx4]);
            if(n_trees > 4) {
              target += multinomial_lpmf(y[s][idx5] | probabilities[s][idx5]);
              if(n_trees > 5) {
                target += multinomial_lpmf(y[s][idx6] | probabilities[s][idx6]);
                if(n_trees > 6) {
                  target += multinomial_lpmf(y[s][idx7] | probabilities[s][idx7]);
                  if(n_trees > 7) {
                    target += multinomial_lpmf(y[s][idx8] | probabilities[s][idx8]);
                    if(n_trees > 8) {
                      target += multinomial_lpmf(y[s][idx9] | probabilities[s][idx9]);
                    }
                  }
                }
              }
            }
          }
        }
      }
    }
  }
}

generated quantities{
  vector[n_params] means = Phi(mu);
  matrix[n_params, n_params] Sigma = multiply_lower_tri_self_transpose(diag_pre_multiply(sigma, L_Omega));
}



