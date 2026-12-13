// Temperature at the center of a homogeneous sphere (the tip of the probe), after its
// surface is suddenly held at Te.  The only "physics" parameter is
//
//   kappa = alpha / R^2   (1 / time)
//
// and the temperature is T(0, t) = Te - (Te - T0) * y(0, kappa * t), where y(0, tau) is the
// fraction of the initial temperature gap that remains at the center,
//
//   y(0, tau) = 2 * sum_{n >= 1} (-1)^(n + 1) exp(-n^2 pi^2 tau).
//
// Sixty terms are enough for any tau >= 1e-3 (the first neglected term is below 1e-15).  For
// smaller tau the center has not felt anything yet, since 1 - y(0, tau) is below exp(-250), so we
// clamp tau at 1e-3, which returns 1 to double precision and has a zero gradient there.
functions {
  // y(0, tau) for a whole vector of tau at once, as one matrix of exponentials
  vector core_fraction(vector tau) {
    int n_terms = 60;
    vector[n_terms] n2pi2 = square(linspaced_vector(n_terms, 1, n_terms)) * square(pi());
    vector[n_terms] sign;  // (-1)^(n + 1)
    for (n in 1:n_terms) {
      sign[n] = n % 2 == 1 ? 1 : -1;
    }
    return 2 * (exp(-fmax(tau, 1e-3) * n2pi2') * sign);
  }
}

data {
  int<lower=1> N;
  vector<lower=0>[N] time;      // time since the probe started recording
  vector[N] temp;               // probe temperature
  real T0_mean;                 // prior for the initial temperature of the ham
  real<lower=0> T0_sd;
  int<lower=0, upper=1> Te_known;  // 1: the surface is held at exactly Te_mean; 0: estimate it
  real Te_mean;                 // the surface temperature, or the center of its prior
  real<lower=0> Te_sd;          // the spread of its prior (unused when Te_known = 1)
  int<lower=0> N_grid;          // times at which to draw the fitted curve
  vector<lower=0>[N_grid] time_grid;
}

parameters {
  real<lower=-20, upper=0> log_kappa;  // log(alpha / R^2); bounded so exp() cannot overflow
  real T0;
  vector[Te_known ? 0 : 1] Te_free;    // nothing to sample when the surface temperature is known
  real<lower=0> sigma;
}

transformed parameters {
  real<lower=0> kappa = exp(log_kappa);
  real Te;
  if (Te_known) {
    Te = Te_mean;
  } else {
    Te = Te_free[1];
  }
}

model {
  log_kappa ~ normal(-8, 1.5);  // median 3e-4, a 95% interval of about 2e-5 to 7e-3 per time unit
  T0 ~ normal(T0_mean, T0_sd);
  Te_free ~ normal(Te_mean, Te_sd);
  sigma ~ normal(0, 3);

  temp ~ normal(Te - (Te - T0) * core_fraction(kappa * time), sigma);
}

generated quantities {
  vector[N_grid] mu_grid = Te - (Te - T0) * core_fraction(kappa * time_grid);  // the fitted curve
  vector[N_grid] y_grid_rep = to_vector(normal_rng(mu_grid, sigma));  // new readings (posterior predictive)
}
