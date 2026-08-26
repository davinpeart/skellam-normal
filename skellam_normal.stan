functions {
  // mean & variance parameterization of skellam lpmf
    real skellam_lpmf(int y, real mu, real phi, real li) {
      return(- phi + ((log(phi + mu) - log(phi - mu)) * y / 2) + li);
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
transformed data {
  // absolute values of Y
    array[N] int abs_Y;
    for(n in 1:N) {
      abs_Y[n] = abs(Y[n]);
    }
    int max_Y = max(abs_Y);
}
parameters {
  // fixed effects
    vector[K] beta;  // non-standardized regression coefficients
    real<lower = 0> sigma;  // dispersion parameter = standard deviation of normal
    real<lower=0> delta;  // 2*geometric mean of poisson rates
    
  // random effects
    vector [N_I] z_I;  // standardized subject intercepts
    real<lower=0> sigma_I;  // sd for subject intercepts
    
  // latent mean
    vector[N] mu;  // mixture mean
}
transformed parameters {
  // residuals  
    array[N] real<lower=0> phi;  // skellam variance
    for(n in 1:N) {
      phi[n] = sqrt(square(mu[n]) + square(delta));
    }
  
  // random effects
    vector[N_I] z = sigma_I * z_I; // non-centered subject intercepts
    
  // fixed effects
    vector[N] theta;  // mean of normal mixture
    for(n in 1:N) {
        theta[n] = X[n, 1] * (beta[1] + z[I[n]]) + X[n, 2:K] * beta[2:K];
      }
}
model {
  // priors
    //  fixed effects
      beta ~ normal(0, 3);  // weakly informative  prior for regression coefficients
      sigma ~ normal(0, 3);  // weakly informative prior for overdispersion
      delta ~ lognormal(-2, 1.5);  // weakly informative prior for skellam excess variance
    
    // random effects
      sigma_I ~ normal(0, 5);  // half-normal on subject sd
      z_I ~ std_normal();  // standard normal on standardized effects
  
  // bessel function computation per gradient evaluation
    vector[max_Y + 1] log_I;
    for(i in 0:max_Y) {
      log_I[i + 1] = log_modified_bessel_first_kind(i, delta);
    }
  
  // mixture
    for(n in 1:N) {  // normal hyperprior on means
      target += normal_lpdf(mu[n] | theta[n], sigma);
    }
    for(n in 1:N) {  // skellam likelihood
      target += skellam_lpmf(Y[n] | mu[n], phi[n], log_I[abs_Y[n] + 1]);
    }
}
generated quantities {
  // replications for posterior predictive checks
    array[N] real mu_rep;
    for(n in 1:N) {
      mu_rep[n] = normal_rng(theta[n], sigma);
    }
    array[N] real phi_rep;
    array[N] int y_rep;
    for(n in 1:N) {
      phi_rep[n] = sqrt(square(mu_rep[n]) + square(delta));
      y_rep[n] = skellam_rng(mu_rep[n], phi_rep[n]);
    }
}
