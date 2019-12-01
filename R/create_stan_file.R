

# create_stan_file <- function() {


  model_equations <- TreeBUGS::readEQN(system.file("MPTmodels/2htsm.eqn", package = "TreeBUGS"))

  merged_equations <- TreeBUGS:::mergeBranches(model_equations)
  theta_frame <- TreeBUGS:::thetaHandling(merged_equations, restrictions = list("D1 = D2 = D3", "d1 = d2", "a = g"))
  theta_frame$mergedTree$Probability <- paste0("probabilities[n][", seq_len(nrow(theta_frame$mergedTree)), "] = ")
  theta_frame$mergedTree$codeline <- paste0(theta_frame$mergedTree$Probability, theta_frame$mergedTree$Equation, ";")
  theta_frame$mergedTree$cat_nr <- seq_len(nrow(theta_frame$mergedTree))

  # this code relies on a correct ordering of categories, should be replaced (todo) ---
  cats_by_tree <- split(x = theta_frame$mergedTree$cat_nr, f = theta_frame$mergedTree$Tree)
  # cats_by_tree <- unlist(lapply(X = cats_by_tree, FUN = function(x){
  #   paste0(range(x), collapse = ":")
  # }))



cat(
"// Latent-Trait MPT Model -----------------------------------------------------

data {
  int<lower=1> n_subjs;  // subjects
  int<lower=1> n_conds;  // within-Ss conditions
  int<lower=1> n_params; // MPT parameters
  int<lower=1> n_cats;   // categories
  int<lower=0> y[n_subjs, n_cats];
"
, paste0("  int idx", seq_along(cats_by_tree), "[", unlist(lapply(cats_by_tree, length)), "];")
, sep = "\n"
, file = "test.stan"
)


cat("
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
  vector<lower = 0, upper = 1>[n_subjs] theta[n_params];

  // Probability of category
  vector<lower=0, upper=1>[n_cats] probabilities[n_subjs];


  // Rescale parameters ------------------------------------------------------

  // Draw participant effects from multivariate normal
  deltahat = (diag_pre_multiply(sigma, L_Omega) * deltahat_tilde)';

  // Probitize Parameters
  for(s in 1:n_subjs) {
    for(p in 1:n_params) {
      theta[p, s] = Phi(mu[p] + deltahat[s, p]);
    }
  }

  // Data generating model ---------------------------------------------------
  for(n in 1:n_subjs) {
"
  , file = "test.stan"
  , append = TRUE
)



# MPT model equations ----
cat(
  theta_frame$mergedTree$codeline
  , sep = "\n"
  , file = "test.stan"
  , append = TRUE
)



# Hyperpriors ------------------------------------------------------------------

cat("}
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
"
  , file = "test.stan"
  , append = TRUE
)
cat(
  paste0(
    "target += multinomial_lpmf(y[s][idx", seq_along(cats_by_tree),"] | probabilities[s][idx", seq_along(cats_by_tree),"]);"
  )
  , sep = "\n"
  , file = "test.stan"
  , append = TRUE
)

# closing curly braces ----
cat(
    "}
  }
}

generated quantities{
  vector[n_params] means = Phi(mu);
}
"
  , file = "test.stan"
  , append = TRUE
)





# }
