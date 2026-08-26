functions {
  // mean & variance parameterization of skellam lpmf
    real skellam_lpmf(int y, real mu, real phi) {
      return(- phi + ((log(phi + mu) - log(phi - mu)) * y / 2) +
      log_modified_bessel_first_kind(abs(y), sqrt((phi - mu) * (phi + mu))));
    }
  
  // skellam rng
    int skellam_rng(real mu, real phi) {
      return(poisson_rng((phi + mu) / 2) - poisson_rng((phi - mu) / 2));
    }
}
data {
  // observations and fixed effects
    int<lower=1> N;  // number of observations
    array[N] int Y;  // response variable
    int<lower=1> K;  // number of fixed effects
    matrix[N, K] X;  // fixed effect design matrix
  
  // random effects
    int<lower=1> N_I;  // number of subjects
    array[N] int<lower=1,upper=N_I> I;  // subject identifier
}
parameters {
  // fixed effects
    vector[K] beta;  // non-standardized regression coefficients
    real<lower=0> delta;  // difference between absolute mean and variance of skellam
    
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
      
  // residuals  
    array[N] real<lower=0> phi;  // variance
    for(n in 1:N) {
      phi[n] = sqrt(square(theta[n]) + square(delta));
    }  
}
model {
  // priors
    //  fixed effects
      beta ~ normal(0, 3);  // weakly informative  prior for regression coefficients
      delta ~ lognormal(-2, 1.5);  // weakly informative prior for skellam excess variance
    
    // random effects
      sigma_I ~ normal(0, 5);  // half-normal on subject sd
      z_I ~ std_normal();  // standard normal on standardized effects
  
  // likelihood
    for(n in 1:N) {
      target += skellam_lpmf(Y[n] | theta[n], phi[n]);
    }
}
generated quantities {
  // replications for posterior predictive checks
    array[N] int y_rep;
    for(n in 1:N) {
      y_rep[n] = skellam_rng(theta[n], phi[n]);
    }
}
