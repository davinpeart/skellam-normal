data {
  // observations and fixed effects
    int<lower=1> N;  // number of observations
    array[N] real Y;  // response variable
    int<lower=1> K;  // number of fixed effects
    matrix[N, K] X;  // fixed effect design matrix
  
  // random effects
    int<lower=1> N_I;  // number of subjects
    array[N] int<lower=1,upper=N_I> I;  // subject identifier
}
parameters {
  // fixed effects
    vector[K] beta;  // non-standardized regression coefficients
    real<lower=0> sigma;  // normal sd
    
  // random effects
    vector [N_I] z_I;  // standardized subject intercepts
    real<lower=0> sigma_I;  // sd for subject intercepts
}
transformed parameters {
  // random effects
    vector[N_I] z; // non-centered subject intercepts
    z = sigma_I * z_I;
    
  // fixed effects
    vector[N] theta;  // mean
    for(n in 1:N) {
        theta[n] = X[n, 1] * (beta[1] + z[I[n]]) + X[n, 2:K] * beta[2:K];
      }
}
model {
  // priors
    //  fixed effects
      beta ~ normal(0, 3);  // weakly informative  prior for regression coefficients
      sigma ~ normal(0, 5);  // weakly informative prior for sd
    
    // random effects
      sigma_I ~ normal(0, 5);  // half-normal on subject sd
      z_I ~ std_normal();  // standard normal on standardized effects
  
  // likelihood
    for(n in 1:N) {
      target += normal_lpdf(Y[n] | theta[n], sigma);
    }
}
generated quantities {
  // replications for posterior predictive checks
    array[N] real y_rep;
    for(n in 1:N) {
      y_rep[n] = normal_rng(theta[n], sigma);
    }
}
