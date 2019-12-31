

#' @keywords internal

create_frame <- function(
  eqn_file
  , restrictions
) {
  model_equations <- readEQN(eqn_file)
  merged_equations <- mergeBranches(model_equations)
  model_frame <- thetaHandling(merged_equations, restrictions = restrictions)

  model_frame$mergedTree$Probability <- paste0( "probabilities[n][", seq_len(nrow(model_frame$mergedTree)), "] = ")
  model_frame$mergedTree$codeline <- paste0("    ", model_frame$mergedTree$Probability, model_frame$mergedTree$Equation, ";")
  model_frame$mergedTree$cat_nr <- seq_len(nrow(model_frame$mergedTree))
  model_frame$cats_by_tree <- split(x = model_frame$mergedTree$cat_nr, f = model_frame$mergedTree$Tree)

  model_frame
}



#' @keywords internal

create_stan_code <- function(
  model_frame
) {

  if(missing(model_frame) || is.null(model_frame)) stop("model_frame missing or null.")

  # this code relies on a correct ordering of categories, should be replaced (todo) ---
  cats_by_tree <- model_frame$cats_by_tree
  # cats_by_tree <- unlist(lapply(X = cats_by_tree, FUN = function(x){
  #   paste0(range(x), collapse = ":")
  # }))

  res <- character(length = 10L)


  res[1] <-
"// Latent-Trait MPT Model -----------------------------------------------------

data {
  int<lower=1> n_subjs;  // subjects
  int<lower=1> n_conds;  // within-Ss conditions
  int<lower=1> n_params; // MPT parameters
  int<lower=1> n_cats;   // categories
  int<lower=0> y[n_subjs, n_cats];
"

  res[2] <- paste(
    paste0("  int idx", seq_along(cats_by_tree), "[", unlist(lapply(cats_by_tree, length)), "];")
    , collapse = "\n"
  )



  res[3] <-
"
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
  for(n in 1:n_subjs) {"

  # MPT model equations ----
  res[4] <- paste(
    model_frame$mergedTree$codeline
    , collapse = "\n"
  )



# Hyperpriors ------------------------------------------------------------------

res[5] <-
"  }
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


  res[6] <- paste(
    paste0(
      "target += multinomial_lpmf(y[s][idx", seq_along(cats_by_tree),"] | probabilities[s][idx", seq_along(cats_by_tree),"]);"
    )
    , collapse = "\n"
  )

# closing curly braces ----
  res[7] <-
"    }
  }
}

generated quantities{
  vector[n_params] means = Phi(mu);
  corr_matrix[n_params] correlations = multiply_lower_tri_self_transpose(L_Omega);
}
"
  paste(res, collapse = "\n")
}
