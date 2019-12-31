// Latent-Trait MPT Model

data {
  int<lower=1> n_subjs;  // subjects
  int<lower=1> n_conds;  // within-Ss conditions
  int<lower=1> n_params; // MPT parameters
  int<lower=1> n_cats;   // categories
  int<lower=0> y[n_subjs, n_cats];

  int<lower=0, upper=1> show_data;
  int<lower=0, upper=1> make_predictions;
  int<lower=0, upper=1> set_priors;
}

parameters {
  matrix[n_params, n_subjs] deltahat_tilde;
  cholesky_factor_corr[n_params] L_Omega;
  vector<lower=0>[n_params] sigma;
  vector[n_params] muhat;
}

transformed parameters {
  // Random participant effects
  matrix[n_subjs, n_params] deltahat;

  // Level 1 parameter estimates
  vector<lower = 0, upper = 1>[n_subjs] thetahat[n_params];

  // Probability of category
  vector<lower=0, upper=1>[n_cats] theta[n_subjs];


  // Rescale parameters ------------------------------------------------------

  // Draw participant effects from multivariate normal
  deltahat = (diag_pre_multiply(sigma, L_Omega) * deltahat_tilde)';

  // Probitize Parameters
  for(s in 1:n_subjs) {
    for(p in 1:n_params) {
      thetahat[p, s] = Phi(muhat[p] + deltahat[s, p]);
    }
  }

  // Data generating model ---------------------------------------------------
  for(n in 1:n_subjs) {

  }
}

model {
  // Level 2 prior -----------------------------------------------------------

    if(set_priors) {
      // Means of multivariate normal
      target += std_normal_lpdf(muhat);

      // Correlations of multivariate normal
      target += lkj_corr_cholesky_lpdf(L_Omega | 2); // L_Omega ~ lkj_corr_cholesky(2);

      // Standard deviation of multivariate normal
      // Ja, ich bin dann später doch noch auf eine Gamma umgesattelt. Gucks dir mal an, wir können auch bei half-normal bleiben
      // target += gamma_lpdf(sigma | 2, 3); // sigma_4vs8 ~ gamma(2, 3);
      target += std_normal_lpdf(sigma) - normal_lccdf(0 | 0, 1); // sigma ~ normal(0, 1) T[0,];
    }

  target += std_normal_lpdf(to_vector(deltahat_tilde)); // to_vector(deltahat_tilde) ~ normal(0, 1);


  // Likelihood --------------------------------------------------------------
  if(show_data) {
    for(s in 1:n_subjs) {

    }
  }
}

generated quantities {
  // real muV[n_conds];
  // real muG[n_conds];
  // real mub;
  // corr_matrix[n_params] Omega;
  //
  // int y_pred[n_subjs, 9];
  //
  // // Post-Processing Means, Standard Deviations, Correlations
  // for(c in 1:n_conds) {
  //   muV[c] = Phi(muhatV[c]);
  //   muG[c] = Phi(muhatG[c]);
  // }
  // mub = Phi(muhatb);
  //
  // Omega = L_Omega * L_Omega';
  //
  // // Prior predictives
  // if(make_predictions) {
  //   for(i in 1:8) {
  //     for(s in 1:n_subjs) {
  //       y_pred[s, i] = binomial_rng(n_items[1], fmin(1, theta[s, i])); // Numerical instability due to wide sigma prior
  //     }
  //   }
  //   for(s in 1:n_subjs) {
  //     y_pred[s, 9] = binomial_rng(n_items[2], fmin(1, theta[s, 9])); // Numerical instability due to wide sigma prior
  //   }
  // }
}
