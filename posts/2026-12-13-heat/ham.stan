// Temperature at the center of a homogeneous sphere (the tip of the probe), after its
// surface is suddenly held at Te.  The only "physics" parameter is
//
//   kappa = alpha / R^2   (1 / time)
//
// and the temperature is T(0, t) = Te - (Te - T0) * y(0, kappa * t), where y(0, tau) is the
// fraction of the initial temperature gap that remains at the center,
//
//   late times:   y(0, tau) = 2 * sum_{n >= 1} (-1)^(n + 1) exp(-n^2 pi^2 tau)
//   early times:  y(0, tau) = 1 - 2 / sqrt(pi tau) * sum_{m >= 0} exp(-(2m + 1)^2 / (4 tau))
//
// The two forms are the same function, but each converges quickly in its own regime, so we
// switch between them at tau = 3 / (4 pi).
functions {
  real core_fraction(real tau) {
    // The center has not felt anything yet: 1 - y(0, tau) is below exp(-250), far under double
    // precision.  Returning 1 also avoids evaluating 0 * infinity (a NaN gradient) as tau -> 0.
    if (tau < 1e-3) {
      return 1;
    }
    if (tau < 3.0 / (4 * pi())) {
      real early = 0;
      for (m in 0:10) {
        early += exp(-square(2 * m + 1) / (4 * tau));
      }
      return 1 - 2 / sqrt(pi() * tau) * early;
    }
    real late = 0;
    for (n in 1:60) {
      late += (n % 2 == 1 ? 1 : -1) * exp(-square(n) * square(pi()) * tau);
    }
    return 2 * late;
  }
}

data {
  int<lower=1> N;
  vector<lower=0>[N] time;      // time since the probe started recording
  vector[N] temp;               // probe temperature
  real T0_mean;                 // prior for the initial temperature of the ham
  real<lower=0> T0_sd;
  real Te_mean;                 // prior for the temperature the surface is held at
  real<lower=0> Te_sd;
  int<lower=0> N_grid;          // times at which to draw the fitted curve
  vector<lower=0>[N_grid] time_grid;
}

parameters {
  real<lower=-20, upper=0> log_kappa;  // log(alpha / R^2); bounded so exp() cannot overflow
  real T0;
  real Te;
  real<lower=0> sigma;
}

transformed parameters {
  real<lower=0> kappa = exp(log_kappa);
}

model {
  log_kappa ~ normal(-8, 1.5);  // median 3e-4, a 95% interval of about 2e-5 to 7e-3 per time unit
  T0 ~ normal(T0_mean, T0_sd);
  Te ~ normal(Te_mean, Te_sd);
  sigma ~ normal(0, 3);

  vector[N] mu;
  for (i in 1:N) {
    mu[i] = Te - (Te - T0) * core_fraction(kappa * time[i]);
  }
  temp ~ normal(mu, sigma);
}

generated quantities {
  vector[N_grid] mu_grid;       // the fitted temperature at the center of the ham
  vector[N_grid] y_grid_rep;    // a new probe reading at the same times (posterior predictive)
  for (i in 1:N_grid) {
    mu_grid[i] = Te - (Te - T0) * core_fraction(kappa * time_grid[i]);
    y_grid_rep[i] = normal_rng(mu_grid[i], sigma);
  }
}
