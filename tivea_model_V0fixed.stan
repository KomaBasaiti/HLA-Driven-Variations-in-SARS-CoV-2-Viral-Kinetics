// ============================================================
//  TIVEA Viral Dynamics Model — V0 Fixed at First Observation
//  Bayesian hierarchical model with growth-rate-derived ICs
//
//  ODE MODEL: T, E1, E2, I, V  (5 compartments)
//
//  ESTIMATED: beta, pi, delta_max, tau_imm  (hierarchical)
//
//  FIXED:
//    kE       = 1.884/day  (from diagnostics)
//    delta_I  = 1.0/day
//    c        = 10.0/day
//    k_hill   = 2.0
//    r_growth = 2.5/day
//    T0       = 4e7
//    V0[j]    = 10^first_obs_DV[j]  (always, no LOD substitution)
//
//  V0 RULE (simple):
//    V0[j] = 10^first_obs_DV[j] for every patient.
//    The first observed DV is used directly as V0 regardless
//    of whether it is above or below the limit of detection.
//    If DV = -0.65 (censored), then V0 = 10^(-0.65) = 0.224.
//    The ODE simply starts from whatever viral load was observed.
//
//  E1/E2/I derived from V0 using exponential growth assumption:
//    I(0)  = (r_growth + c)       * V0 / pi
//    E2(0) = (r_growth + delta_I) * I0 / kE
//    E1(0) = (r_growth + kE)      * E2 / kE
// ============================================================

functions {

  vector tivea_ode(real   t,
                   vector y,
                   real   beta,
                   real   pi_v,
                   real   kE,
                   real   delta_max,
                   real   tau_imm) {

    real T_cell = fmax(y[1], 0.0);
    real E1     = fmax(y[2], 0.0);
    real E2     = fmax(y[3], 0.0);
    real I_cell = fmax(y[4], 0.0);
    real V_vir  = fmax(y[5], 1e-10);

    real delta_I = 1.0;
    real c       = 10.0;
    real k_hill  = 2.0;

    real H_imm    = delta_max / (1.0 + exp(-k_hill * (t - tau_imm)));
    real infection = beta * T_cell * V_vir;

    vector[5] dydt;
    dydt[1] = -infection;
    dydt[2] =  infection  - kE * E1;
    dydt[3] =  kE * E1    - kE * E2;
    dydt[4] =  kE * E2    - delta_I * I_cell - H_imm * I_cell;
    dydt[5] =  pi_v * I_cell - c * V_vir;

    return dydt;
  }
}

// ============================================================
// DATA
// ============================================================
data {
  int<lower=1> N_total;
  int<lower=1> N_subj;

  array[N_total] int<lower=1>         subj_id;
  vector[N_total]                      time_obs;
  vector[N_total]                      DV;
  array[N_total] int<lower=0,upper=1>  is_censored;

  real log10_LOD;
  real t0;

  int<lower=1>                          N_times_max;
  array[N_subj, N_times_max] real       obs_times_subj;
  array[N_subj] int<lower=0>            n_obs_subj;

  // First observed log10 viral load per patient.
  // Used directly as V0 for every patient — no substitution.
  vector[N_subj] first_obs_DV;
}

// ============================================================
// TRANSFORMED DATA
// ============================================================
transformed data {

  real delta_I_fixed = 1.0;
  real c_fixed       = 10.0;
  real T0_fixed      = 4e7;
  real kE_fixed      = 1.884;   // 10^0.275 — update if your value differs
  real r_growth      = 2.5;

  // Pre-compute V0 per patient directly from first_obs_DV.
  // No floor, no LOD substitution — use the raw observed value.
  // fmax with 1e-10 only prevents exact zero which would break log().
  vector[N_subj] V0_fixed;
  for (j in 1:N_subj) {
    V0_fixed[j] = fmax(pow(10, first_obs_DV[j]), 1e-10);
  }
}

// ============================================================
// PARAMETERS
// ============================================================
parameters {
  real<lower=-12.0, upper=-3.0>  mu_log_beta;
  real<lower=0.5,   upper=4.0>   mu_log_pi;
  real<lower=-1.5,  upper=2.5>   mu_log_delta_max;
  real<lower=-0.5,  upper=1.8>   mu_log_tau_imm;

  real<lower=0.01, upper=1.5>  sd_log_beta;
  real<lower=0.01, upper=1.0>  sd_log_pi;
  real<lower=0.01, upper=1.0>  sd_log_delta_max;
  real<lower=0.01, upper=1.0>  sd_log_tau_imm;

  array[N_subj] real z_beta;
  array[N_subj] real z_pi;
  array[N_subj] real z_delta_max;
  array[N_subj] real z_tau_imm;

  real<lower=0.01, upper=2.0> sigma;
}

// ============================================================
// TRANSFORMED PARAMETERS
// ============================================================
transformed parameters {

  array[N_subj] real log_beta;
  array[N_subj] real log_pi;
  array[N_subj] real log_delta_max;
  array[N_subj] real log_tau_imm;

  for (j in 1:N_subj) {
    log_beta[j]      = mu_log_beta      + sd_log_beta      * z_beta[j];
    log_pi[j]        = mu_log_pi        + sd_log_pi        * z_pi[j];
    log_delta_max[j] = mu_log_delta_max + sd_log_delta_max * z_delta_max[j];
    log_tau_imm[j]   = mu_log_tau_imm   + sd_log_tau_imm   * z_tau_imm[j];
  }

  array[N_subj] vector[N_times_max] log10V_pred;

  for (j in 1:N_subj) {

    real beta_j      = pow(10, fmin(fmax(log_beta[j],      -12.0), -3.0));
    real pi_j        = pow(10, fmin(fmax(log_pi[j],          0.5),  4.0));
    real delta_max_j = pow(10, fmin(fmax(log_delta_max[j],  -1.5),  2.5));
    real tau_imm_j   = pow(10, fmin(fmax(log_tau_imm[j],   -0.5),   1.8));
    real kE_j        = kE_fixed;

    // ----------------------------------------------------------
    //  V0 = first observed DV, always, no substitution.
    //  E1/E2/I derived assuming exponential growth at r_growth.
    //
    //  For patients with DV(t=0) below LOD (e.g. -0.65):
    //    V0 = 10^(-0.65) = 0.224 virions
    //    I0 = (2.5+10) * 0.224 / pi  (very small)
    //    E2 = (2.5+1)  * I0  / kE    (very small)
    //    E1 = (2.5+kE) * E2  / kE    (very small)
    //  The ODE starts from a low-virus state and can rise or
    //  stay low depending on beta, pi, delta_max, tau_imm.
    //  This is biologically correct — a patient with a censored
    //  first observation may have had very low viral load at t=0.
    // ----------------------------------------------------------
    real V0_j  = V0_fixed[j];
    real I0_j  = fmax((r_growth + c_fixed)       * V0_j / pi_j, 0.0);
    real E2_j  = fmax((r_growth + delta_I_fixed)  * I0_j / kE_j, 0.0);
    real E1_j  = fmax((r_growth + kE_j)           * E2_j / kE_j, 0.0);

    vector[5] y0_j;
    y0_j[1] = T0_fixed;
    y0_j[2] = E1_j;
    y0_j[3] = E2_j;
    y0_j[4] = I0_j;
    y0_j[5] = V0_j;

    int n_t = n_obs_subj[j];
    array[n_t] real t_subj;
    for (tt in 1:n_t) t_subj[tt] = obs_times_subj[j, tt];

    array[n_t] vector[5] sol = ode_bdf_tol(
        tivea_ode,
        y0_j, t0, t_subj,
        1e-4, 1e-6, 50000,
        beta_j, pi_j, kE_j, delta_max_j, tau_imm_j
    );

    for (tt in 1:n_t) {
      real V_pred = fmax(sol[tt][5], 1e-10);
      log10V_pred[j][tt] = log10(V_pred);
    }
    for (tt in (n_t + 1):N_times_max) {
      log10V_pred[j][tt] = 0.0;
    }
  }
}

// ============================================================
// MODEL
// ============================================================
model {
  mu_log_beta      ~ normal(-6.5, 1.0);
  mu_log_pi        ~ normal(1.7,  0.5);
  mu_log_delta_max ~ normal(0.0,  0.3);
  mu_log_tau_imm   ~ normal(0.4,  0.3);

  sd_log_beta      ~ normal(0, 0.4);
  sd_log_pi        ~ normal(0, 0.3);
  sd_log_delta_max ~ normal(0, 0.2);
  sd_log_tau_imm   ~ normal(0, 0.25);

  z_beta      ~ std_normal();
  z_pi        ~ std_normal();
  z_delta_max ~ std_normal();
  z_tau_imm   ~ std_normal();

  sigma ~ normal(0.8, 0.2);

  {
    array[N_subj] int subj_pos;
    for (j in 1:N_subj) subj_pos[j] = 1;

    for (i in 1:N_total) {
      int  j  = subj_id[i];
      real mu = log10V_pred[j][subj_pos[j]];

      if (is_censored[i] == 0) {
        DV[i] ~ normal(mu, sigma);
      } else {
        target += normal_lcdf(log10_LOD | mu, sigma);
      }
      subj_pos[j] += 1;
    }
  }
}

// ============================================================
// GENERATED QUANTITIES
// ============================================================
generated quantities {

  vector[N_total] log_lik;
  vector[N_total] DV_rep;

  matrix[N_subj, 4] theta_ind;
  for (j in 1:N_subj) {
    theta_ind[j, 1] = pow(10, log_beta[j]);
    theta_ind[j, 2] = pow(10, log_pi[j]);
    theta_ind[j, 3] = pow(10, log_delta_max[j]);
    theta_ind[j, 4] = pow(10, log_tau_imm[j]);
  }

  real beta_pop_mean      = pow(10, mu_log_beta);
  real pi_pop_mean        = pow(10, mu_log_pi);
  real delta_max_pop_mean = pow(10, mu_log_delta_max);
  real tau_imm_pop_mean   = pow(10, mu_log_tau_imm);
  real kE_fixed_value     = kE_fixed;
  real r_growth_value     = r_growth;

  {
    array[N_subj] int subj_pos;
    for (j in 1:N_subj) subj_pos[j] = 1;

    for (i in 1:N_total) {
      int  j  = subj_id[i];
      real mu = log10V_pred[j][subj_pos[j]];

      if (is_censored[i] == 0) {
        log_lik[i] = normal_lpdf(DV[i] | mu, sigma);
      } else {
        log_lik[i] = normal_lcdf(log10_LOD | mu, sigma);
      }
      DV_rep[i] = fmax(normal_rng(mu, sigma), log10_LOD);
      subj_pos[j] += 1;
    }
  }
}
