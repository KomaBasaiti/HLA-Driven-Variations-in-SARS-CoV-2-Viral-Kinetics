# ============================================================
#  TIVEA Model — V0 Fixed at First Observation (Simple Rule)
#
#  V0 RULE:
#    V0[j] = 10^first_obs_DV[j]  for EVERY patient.
#    The first observed DV is used directly — no substitution,
#    no LOD floor, no special censoring handling.
#    If the first DV is -0.65 (below LOD), V0 = 10^(-0.65) = 0.224.
#    The ODE simply starts from that viral load.
#
#  E1/E2/I derived from V0 using exponential growth assumption:
#    I(0)  = (r_growth + c)       * V0 / pi
#    E2(0) = (r_growth + delta_I) * I0 / kE
#    E1(0) = (r_growth + kE)      * E2 / kE
# ============================================================


# ============================================================
#  0. LIBRARY SETUP
# ============================================================
personal_lib <- "C:/Users/Komal/OneDrive/Documents/R_packages"
if (!dir.exists(personal_lib)) dir.create(personal_lib, recursive = TRUE)
.libPaths(c(personal_lib, .libPaths()))
message("Library path: ", personal_lib)

suppressPackageStartupMessages({
  library(rlang)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(patchwork)
  library(loo)
  library(posterior)
  library(bayesplot)
  library(cmdstanr)
  library(gridExtra)
})
message("All libraries loaded.")
message("CmdStan path: ", cmdstan_path())


# ============================================================
#  1. DATA PREPARATION
# ============================================================
patient_ids <- c(
  "432870",   "469115 *", "450253 *", "459597 *", "435933",
  "432192",   "432662",   "432864",   "433227",   "435772",
  "435985",   "438577",   "441736",   "443108",   "444391",
  "444633",   "471467 *", "473107 *", "445535",   "435786",
  "461771 *"
)

raw_data <- read.csv("data.csv", stringsAsFactors = FALSE)

data_clean <- raw_data %>%
  filter(Ind %in% patient_ids) %>%
  select(Ind, Time, Viral_load_nasal) %>%
  filter(Viral_load_nasal != "#VALUE!") %>%
  mutate(Viral_load_nasal = as.numeric(Viral_load_nasal)) %>%
  filter(!is.na(Viral_load_nasal)) %>%
  rename(ID = Ind, DV = Viral_load_nasal) %>%
  group_by(ID) %>%
  mutate(TIME = Time - min(Time)) %>%
  ungroup() %>%
  arrange(ID, TIME) %>%
  select(ID, TIME, DV)

subj_levels <- unique(data_clean$ID)
N_subj      <- length(subj_levels)
data_clean  <- data_clean %>%
  mutate(subj_idx = as.integer(factor(ID, levels = subj_levels)))

cat("Data prepared:", nrow(data_clean), "observations from", N_subj, "patients\n")
print(table(data_clean$ID))


# ============================================================
#  2. LOD AND CENSORING
# ============================================================
log10_LOD   <- 1.0
is_censored <- as.integer(data_clean$DV <= log10_LOD)

cat(sprintf("\nLOD = 10^%.1f | Censored: %d / %d (%.1f%%)\n",
            log10_LOD, sum(is_censored), nrow(data_clean),
            100 * mean(is_censored)))


# ============================================================
#  3. PADDED TIME MATRIX
# ============================================================
N_times_max   <- max(table(data_clean$subj_idx))
obs_times_mat <- matrix(-1.0, nrow = N_subj, ncol = N_times_max)
n_obs_subj    <- integer(N_subj)

for (j in seq_len(N_subj)) {
  t_j           <- data_clean$TIME[data_clean$subj_idx == j]
  n_obs_subj[j] <- length(t_j)
  obs_times_mat[j, seq_along(t_j)] <- t_j
}
cat("\nN_times_max:", N_times_max,
    "| n_obs_subj:", paste(n_obs_subj, collapse = ", "), "\n")


# ============================================================
#  4. t0
# ============================================================
t0_val      <- -1e-6
first_times <- sapply(seq_len(N_subj), function(j)
  min(data_clean$TIME[data_clean$subj_idx == j]))

if (any(first_times <= t0_val)) stop("First obs time <= t0 for some subjects.")
cat("t0 =", t0_val, "| min first-obs time =", min(first_times), "\n")


# ============================================================
#  5. FIRST OBSERVED DV PER PATIENT — SIMPLE RULE
#
#  Take the DV at the earliest TIME point for each patient.
#  Use it directly as V0, regardless of censoring status.
#  No LOD substitution. No special handling.
#  If the first observation is below LOD (e.g. -0.65),
#  that value is passed to Stan and V0 = 10^(-0.65) = 0.224.
# ============================================================
first_obs_DV <- sapply(seq_len(N_subj), function(j) {
  rows_j <- which(data_clean$subj_idx == j)
  t_j    <- data_clean$TIME[rows_j]
  dv_j   <- data_clean$DV[rows_j]
  # Return DV at the earliest time point — always
  dv_j[which.min(t_j)]
})

# Summary table
v0_table <- data.frame(
  patient      = subj_levels,
  first_obs_DV = round(first_obs_DV, 3),
  V0_natural   = signif(10^first_obs_DV, 3),
  censored     = first_obs_DV <= log10_LOD
)

cat("\nV0 values per patient (first observed DV, always):\n")
print(v0_table)

cat(sprintf("\nPatients with censored first observation (V0 < LOD): %d\n",
            sum(v0_table$censored)))
if (any(v0_table$censored)) {
  cat("These patients will have very low V0 — ODE starts from near-zero virus.\n")
  print(v0_table[v0_table$censored, ])
}


# ============================================================
#  6. STAN DATA LIST
# ============================================================
stan_data <- list(
  N_total        = nrow(data_clean),
  N_subj         = N_subj,
  subj_id        = data_clean$subj_idx,
  time_obs       = data_clean$TIME,
  DV             = data_clean$DV,
  is_censored    = is_censored,
  log10_LOD      = log10_LOD,
  t0             = t0_val,
  N_times_max    = N_times_max,
  obs_times_subj = obs_times_mat,
  n_obs_subj     = n_obs_subj,
  first_obs_DV   = first_obs_DV   # always the raw first DV
)


# ============================================================
#  7. COMPILE STAN MODEL
# ============================================================
stan_model <- cmdstan_model(
  stan_file       = "tivea_model_V0fixed.stan",
  force_recompile = TRUE
)
message("Stan model compiled.")


# ============================================================
#  8. INITIAL VALUES
# ============================================================
make_init <- function(n_subj) {
  function() {
    list(
      mu_log_beta      = -5.85,
      mu_log_pi        =  1.33,
      mu_log_delta_max = -0.17,
      mu_log_tau_imm   =  0.20,

      sd_log_beta      = 0.46,
      sd_log_pi        = 0.39,
      sd_log_delta_max = 0.11,
      sd_log_tau_imm   = 0.20,

      z_beta      = rep(0, n_subj),
      z_pi        = rep(0, n_subj),
      z_delta_max = rep(0, n_subj),
      z_tau_imm   = rep(0, n_subj),

      sigma = 1.0
    )
  }
}


# ============================================================
#  9. SET STAGE
# ============================================================
run_stage <- 3   # <-- 0=smoke test, 2=short NUTS, 3=full NUTS


# ============================================================
#  STAGE 0: SMOKE TEST
# ============================================================
if (run_stage == 0) {

  cat("\n[STAGE 0] Smoke test: 1 chain x 30 iters, 3 patients\n\n")

  smoke_subj <- 1:3
  smoke_dc   <- data_clean %>%
    filter(subj_idx %in% smoke_subj) %>%
    mutate(subj_idx = as.integer(factor(subj_idx, levels = smoke_subj)))
  smoke_ntm  <- max(table(smoke_dc$subj_idx))
  smoke_otm  <- matrix(-1.0, 3, smoke_ntm)
  smoke_nos  <- integer(3)
  for (j in 1:3) {
    t_j <- smoke_dc$TIME[smoke_dc$subj_idx == j]
    smoke_nos[j] <- length(t_j)
    smoke_otm[j, seq_along(t_j)] <- t_j
  }

  smoke_data <- list(
    N_total        = nrow(smoke_dc),
    N_subj         = 3,
    subj_id        = smoke_dc$subj_idx,
    time_obs       = smoke_dc$TIME,
    DV             = smoke_dc$DV,
    is_censored    = as.integer(smoke_dc$DV <= log10_LOD),
    log10_LOD      = log10_LOD,
    t0             = t0_val,
    N_times_max    = smoke_ntm,
    obs_times_subj = smoke_otm,
    n_obs_subj     = smoke_nos,
    first_obs_DV   = first_obs_DV[smoke_subj]
  )

  t0s <- proc.time()
  sf  <- stan_model$sample(
    data          = smoke_data,
    init          = make_init(3),
    chains        = 1,
    iter_warmup   = 15,
    iter_sampling = 15,
    adapt_delta   = 0.90,
    max_treedepth = 10,
    seed          = 42,
    refresh       = 5
  )
  te <- (proc.time() - t0s)["elapsed"]

  cat(sprintf("\n[STAGE 0 DONE] %.0f sec | %.1f sec/iter\n", te, te / 30))
  cat(if (te / 30 < 60) "  PASS\n" else "  SLOW\n")
  print(sf$summary(c("mu_log_beta", "mu_log_pi", "sigma")))
}


# ============================================================
#  STAGE 2: SHORT NUTS
# ============================================================
if (run_stage == 2) {

  cat("\n[STAGE 2] Short NUTS: 1 chain x 400 iterations\n\n")

  t0s <- proc.time()
  fit <- stan_model$sample(
    data            = stan_data,
    init            = make_init(N_subj),
    chains          = 1,
    parallel_chains = 1,
    iter_warmup     = 200,
    iter_sampling   = 200,
    adapt_delta     = 0.95,
    max_treedepth   = 12,
    seed            = 42,
    refresh         = 10
  )
  te <- (proc.time() - t0s)["elapsed"]
  cat(sprintf("\nChain: %.0f sec | %.1f sec/iter\n", te, te / 400))

  fit$save_object("bayesian_tivea_V0fixed_stage2.rds")
  print(fit$summary(c(
    "mu_log_beta", "mu_log_pi", "mu_log_delta_max", "mu_log_tau_imm",
    "sd_log_beta", "sd_log_pi", "sd_log_delta_max", "sd_log_tau_imm",
    "sigma"
  )))
  fit$diagnostic_summary()
  cat("\n[STAGE 2 DONE] If OK --> set run_stage <- 3\n")
}


# ============================================================
#  STAGE 3: FULL NUTS
# ============================================================
if (run_stage == 3) {

  cat("\n[STAGE 3] Full NUTS: 4 chains x 2000 iterations\n")
  cat("IMPORTANT: disable laptop sleep before starting.\n\n")

  fit <- stan_model$sample(
    data            = stan_data,
    init            = make_init(N_subj),
    chains          = 4,
    parallel_chains = 4,
    iter_warmup     = 1000,
    iter_sampling   = 1000,
    adapt_delta     = 0.97,
    max_treedepth   = 14,
    seed            = 42,
    refresh         = 100
  )

  fit$save_object("bayesian_tivea_V0fixed_stage3.rds")
  cat("[STAGE 3 DONE] Saved bayesian_tivea_V0fixed_stage3.rds\n")
}
load("bayesian_tivea_V0fixed_stage3.rds")

# ============================================================
#  10. DIAGNOSTICS & OUTPUTS
# ============================================================
if (run_stage %in% c(2, 3)) {

  cat("\n===== CONVERGENCE DIAGNOSTICS =====\n")

  summary_tbl <- fit$summary(c(
    "mu_log_beta", "mu_log_pi", "mu_log_delta_max", "mu_log_tau_imm",
    "sd_log_beta", "sd_log_pi", "sd_log_delta_max", "sd_log_tau_imm",
    "sigma"
  ))
  print(summary_tbl, n = 20)

  cat("\n--- Parameters with Rhat > 1.01 ---\n")
  print(summary_tbl %>%
          filter(rhat > 1.01) %>%
          select(variable, rhat, ess_bulk, ess_tail))

  # ---- Population posteriors ----
  pop_vars <- c("beta_pop_mean", "pi_pop_mean",
                "delta_max_pop_mean", "tau_imm_pop_mean",
                "kE_fixed_value", "r_growth_value", "sigma")

  posterior_summary <- fit$summary(
    variables = pop_vars,
    mean, sd,
    ~quantile(.x, probs = c(0.025, 0.25, 0.5, 0.75, 0.975))
  )
  colnames(posterior_summary)[5:9] <- c("q2.5", "q25", "q50", "q75", "q97.5")
  cat("\n===== POPULATION POSTERIORS =====\n")
  print(posterior_summary, digits = 4)

  # ---- Individual posteriors ----
  param_names      <- c("beta", "pi", "delta_max", "tau_imm")
  ind_summary_list <- vector("list", N_subj)

  for (j in seq_len(N_subj)) {
    vars_j <- paste0("theta_ind[", j, ",", 1:4, "]")
    s <- fit$summary(vars_j, mean, sd,
                     ~quantile(.x, probs = c(0.025, 0.5, 0.975)))
    s$parameter <- param_names
    s$subject   <- subj_levels[j]
    ind_summary_list[[j]] <- s
  }

  ind_summary <- bind_rows(ind_summary_list) %>%
    rename(q2.5 = `2.5%`, q50 = `50%`, q97.5 = `97.5%`)

  cat("\n===== INDIVIDUAL POSTERIORS =====\n")
  print(ind_summary %>% select(subject, parameter, mean, sd, q2.5, q50, q97.5),
        n = N_subj * 4)

  # ---- LOO ----
  loo_result <- loo(fit$draws("log_lik", format = "array"))
  cat("\n===== LOO-CV =====\n")
  print(loo_result)

  # ---- Model comparison ----
  cat("\n===== MODEL COMPARISON =====\n")
  cat(sprintf("  Original (V=1000, kE fixed):       looic = 775.9  (SE 34.4)\n"))
  cat(sprintf("  V0 fixed at 1st obs (this model):  looic = %-6.1f (SE %.1f)\n",
              loo_result$estimates["looic", "Estimate"],
              loo_result$estimates["looic", "SE"]))
  delta <- 775.9 - loo_result$estimates["looic", "Estimate"]
  cat(sprintf("  Delta looic = %.1f (%s)\n",
              delta, if (delta > 0) "this model better" else "original better"))

  # ---- V0 summary ----
  cat("\n===== V0 INPUTS USED =====\n")
  print(v0_table)

  # ===========================================================
  # HELPER: ODE runner for smooth publication curves
  # MUST be defined BEFORE the loop that uses it
  # ===========================================================
  tivea_ode_r <- function(t, state, parms) {
    with(as.list(c(state, parms)), {
      H_imm <- delta_max_eff / (1 + exp(-k_hill * (t - tau_imm_eff)))
      dT  <- -beta * T * V
      dE1 <-  beta * T * V - kE * E1
      dE2 <-  kE * E1      - kE * E2
      dI  <-  kE * E2      - delta_I * I - H_imm * I
      dV  <-  pi_v * I     - c_v * V
      list(c(dT, dE1, dE2, dI, dV))
    })
  }

  run_single_ode_patient <- function(beta_j, pi_j, dm_j, ti_j, V0_j, times_grid) {
    kE_val    <- 1.884
    delta_I   <- 1.0
    c_v       <- 10.0
    k_hill    <- 2.0
    r_growth  <- 2.5

    I0   <- max((r_growth + c_v) * V0_j / pi_j, 0)
    E2_0 <- max((r_growth + delta_I) * I0 / kE_val, 0)
    E1_0 <- max((r_growth + kE_val) * E2_0 / kE_val, 0)

    y0 <- c(T = 4e7, E1 = E1_0, E2 = E2_0, I = I0, V = V0_j)

    parms <- list(
      beta = beta_j, kE = kE_val, delta_I = delta_I,
      pi_v = pi_j, c_v = c_v, k_hill = k_hill,
      delta_max_eff = dm_j, tau_imm_eff = ti_j
    )

    out <- deSolve::ode(y = y0, times = times_grid,
                        func = tivea_ode_r, parms = parms,
                        method = "lsoda")
    return(out)
  }

  # ===========================================================
  # PUBLICATION FIGURE 1: Fitted trajectories with 95% CrI
  # ===========================================================
  cat("\n===== GENERATING SMOOTH FITTED CURVES =====\n")
  library(deSolve)

  fine_times  <- seq(0, 30, by = 0.2)   # 0.2 day steps = smooth enough
  n_fine      <- length(fine_times)
  n_draws_use <- 200

  theta_draws <- fit$draws("theta_ind", format = "matrix")
  n_total_draws <- nrow(theta_draws)
  draw_indices  <- sample(n_total_draws, min(n_draws_use, n_total_draws))

  smooth_list <- vector("list", N_subj * n_fine)  # pre-allocate
  list_idx    <- 0L

  for (j in seq_len(N_subj)) {
    cat(sprintf("\r  Patient %d/%d  ", j, N_subj))

    V0_j <- 10^first_obs_DV[j]

    # Find max observed time for this patient (don't predict beyond data)
    obs_times_j <- data_clean$TIME[data_clean$subj_idx == j]
    t_max_j     <- max(obs_times_j) + 2  # extend 2 days past last obs
    fine_j      <- fine_times[fine_times <= t_max_j]
    n_fine_j    <- length(fine_j)

    curves_j <- matrix(NA_real_, nrow = length(draw_indices), ncol = n_fine_j)

    for (d in seq_along(draw_indices)) {
      idx <- draw_indices[d]

      beta_d <- theta_draws[idx, paste0("theta_ind[", j, ",1]")]
      pi_d   <- theta_draws[idx, paste0("theta_ind[", j, ",2]")]
      dm_d   <- theta_draws[idx, paste0("theta_ind[", j, ",3]")]
      ti_d   <- theta_draws[idx, paste0("theta_ind[", j, ",4]")]

      out <- tryCatch(
        run_single_ode_patient(beta_d, pi_d, dm_d, ti_d, V0_j, fine_j),
        error = function(e) NULL
      )

      if (!is.null(out) && is.matrix(out) && nrow(out) == n_fine_j) {
        V_vals <- pmax(as.numeric(out[, 6]), 1e-10)
        curves_j[d, ] <- log10(V_vals + 1)
      }
    }

    # Summarise across draws at each time point
    for (t_idx in seq_len(n_fine_j)) {
      vals <- curves_j[, t_idx]
      vals <- vals[!is.na(vals)]
      if (length(vals) >= 10) {
        list_idx <- list_idx + 1L
        smooth_list[[list_idx]] <- data.frame(
          subject   = subj_levels[j],
          time      = fine_j[t_idx],
          pred_med  = median(vals),
          pred_lo   = quantile(vals, 0.025, names = FALSE),
          pred_hi   = quantile(vals, 0.975, names = FALSE),
          pred_lo50 = quantile(vals, 0.25,  names = FALSE),
          pred_hi50 = quantile(vals, 0.75,  names = FALSE)
        )
      }
    }
  }
  cat("\n")

  # Remove unused pre-allocated slots
  smooth_list <- smooth_list[seq_len(list_idx)]
  smooth_df   <- bind_rows(smooth_list)

  cat(sprintf("Smooth predictions: %d rows for %d patients\n",
              nrow(smooth_df), length(unique(smooth_df$subject))))

  # ---- Sanity check ----
  if (nrow(smooth_df) == 0) {
    cat("ERROR: No smooth curves generated. Testing single ODE call...\n")
    test <- tryCatch(
      run_single_ode_patient(
        beta_j = ind_summary$q50[ind_summary$parameter == "beta"][1],
        pi_j   = ind_summary$q50[ind_summary$parameter == "pi"][1],
        dm_j   = ind_summary$q50[ind_summary$parameter == "delta_max"][1],
        ti_j   = ind_summary$q50[ind_summary$parameter == "tau_imm"][1],
        V0_j   = 10^first_obs_DV[1],
        times_grid = seq(0, 10, 0.5)
      ),
      error = function(e) { cat("  ODE error:", e$message, "\n"); NULL }
    )
    if (!is.null(test)) {
      cat("  ODE works! Columns:", ncol(test), "Rows:", nrow(test), "\n")
      cat("  Column names:", paste(colnames(test), collapse = ", "), "\n")
      cat("  V column (6) first values:", head(test[, 6]), "\n")
    }
    stop("Fix the ODE issue above before continuing.")
  }

  # ---- Prepare observed data for plotting ----
  obs_plot <- data_clean %>%
    mutate(
      subject  = factor(subj_levels[subj_idx], levels = subj_levels),
      censored = ifelse(is_censored[row_number()] == 1, "Below LOD", "Detected"),
      DV_plot  = DV
    )

  smooth_df$subject <- factor(smooth_df$subject, levels = subj_levels)

  n_col <- 7
  n_row <- 3

  # ---- The publication figure ----
  p_fitted <- ggplot() +
    geom_ribbon(
      data = smooth_df,
      aes(x = time, ymin = pred_lo, ymax = pred_hi),
      fill = "steelblue", alpha = 0.15
    ) +
    geom_ribbon(
      data = smooth_df,
      aes(x = time, ymin = pred_lo50, ymax = pred_hi50),
      fill = "steelblue", alpha = 0.30
    ) +
    geom_line(
      data = smooth_df,
      aes(x = time, y = pred_med),
      colour = "steelblue", linewidth = 0.8
    ) +
    geom_hline(
      yintercept = log10(10^(-0.65) + 1),
      linetype = "dashed", colour = "grey50", linewidth = 0.4
    ) +
    geom_point(
      data = obs_plot,
      aes(x = TIME, y = DV_plot, shape = censored),
      size = 2, colour = "black"
    ) +
    scale_shape_manual(
      values = c("Detected" = 16, "Below LOD" = 1),
      name = NULL
    ) +
    facet_wrap(~subject, ncol = 7, scales = "free_x") +
    labs(
      x = "Time (days post first detection)",
      y = expression(log[10]~"(Viral load)")
    ) +
    theme_minimal(base_size = 11) +
    theme(
      strip.text       = element_text(size = 9, face = "bold"),
      panel.grid.minor = element_blank(),
      legend.position  = "bottom",
      plot.margin      = margin(5, 10, 5, 5)
    )

  print(p_fitted)

  sfx <- if (run_stage == 3) "_V0fixed_stage3" else "_V0fixed_stage2"
  ggsave(paste0("fitted_trajectories_pub", sfx, ".pdf"), p_fitted,
         width = 18, height = 9, dpi = 300)
  ggsave(paste0("fitted_trajectories_pub", sfx, ".png"), p_fitted,
         width = 18, height =9, dpi = 300)
  ggsave(paste0("fitted_trajectories_pub", sfx, ".eps"), p_fitted,
         width = 18, height =9, dpi = 300)
  cat("Saved: fitted_trajectories_pub PDF + PNG\n")

  # ===========================================================
  # PUBLICATION FIGURE 2: Population posterior densities
  # ===========================================================
  p_posteriors <- bayesplot::mcmc_areas(
    fit$draws(
      c("beta_pop_mean", "pi_pop_mean",
        "delta_max_pop_mean", "tau_imm_pop_mean", "sigma"),
      format = "array"
    ),
    prob = 0.5, prob_outer = 0.95,
    point_est = "median"
  ) +
    labs(title = "Population posterior distributions") +
    theme_minimal(base_size = 12)

  ggsave(paste0("population_posteriors", sfx, ".pdf"), p_posteriors,
         width = 8, height = 6, dpi = 300)
  cat("Saved: population_posteriors PDF\n")

  # ===========================================================
  # PPC: density overlay + per-subject intervals (kept as before)
  # ===========================================================
  DV_rep_mat   <- fit$draws("DV_rep", format = "matrix")
  rep_idx      <- sample(nrow(DV_rep_mat), min(200, nrow(DV_rep_mat)))
  detected_idx <- which(is_censored == 0)

  ppc_plot <- ppc_dens_overlay(
    y    = data_clean$DV[detected_idx],
    yrep = DV_rep_mat[rep_idx, detected_idx]
  ) + labs(
    title    = "PPC — V0 Fixed at First Observation",
    subtitle = sprintf("sigma = %.3f", fit$summary("sigma")$mean),
    x = "log10(Viral Load)"
  )

  ppc_subj_plot <- ppc_intervals_grouped(
    y     = data_clean$DV,
    yrep  = DV_rep_mat[rep_idx, ],
    group = factor(data_clean$subj_idx, labels = subj_levels),
    x     = data_clean$TIME
  ) + labs(title = "Per-Patient PPC",
           x = "Time (days)", y = "log10(Viral Load)")

  # ---- Trace plots ----
  trace_plot <- mcmc_trace(
    fit$draws(c("mu_log_beta", "mu_log_pi",
                "mu_log_delta_max", "mu_log_tau_imm",
                "sd_log_beta", "sigma")),
    facet_args = list(ncol = 2)
  ) + labs(title = "MCMC Trace Plots")

  # ---- Pairs plot ----
  pair_plot <- tryCatch(
    mcmc_pairs(
      fit$draws(c("mu_log_beta", "mu_log_pi",
                  "mu_log_delta_max", "sigma"), format = "array"),
      off_diag_args = list(size = 0.3, alpha = 0.2)
    ),
    error = function(e) {
      cat("Pairs plot skipped:", e$message, "\n")
      ggplot() + labs(title = "Pairs plot unavailable")
    }
  )

  # ---- Shrinkage plots ----
  make_shrinkage <- function(param_name, pop_var, ylab, col = "steelblue") {
    dat <- ind_summary %>%
      filter(parameter == param_name) %>%
      mutate(subject = factor(subject, levels = subj_levels))
    pop_mean <- fit$summary(pop_var)$mean
    ggplot(dat, aes(x = subject, y = q50, ymin = q2.5, ymax = q97.5)) +
      geom_pointrange(size = 0.5, colour = col) +
      geom_hline(yintercept = pop_mean, linetype = "dashed",
                 colour = "firebrick", linewidth = 0.8) +
      labs(title    = paste("Individual", param_name, "\u2014 Shrinkage"),
           subtitle = "Median + 95% CrI | dashed = population mean",
           x = "Patient ID", y = ylab) +
      theme_bw() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1))
  }

  s_beta <- make_shrinkage("beta",      "beta_pop_mean",      "beta",                "steelblue")
  s_pi   <- make_shrinkage("pi",        "pi_pop_mean",        "pi (virions/cell/day)","purple")
  s_dmax <- make_shrinkage("delta_max", "delta_max_pop_mean", "delta_max (/day)",    "forestgreen")
  s_tau  <- make_shrinkage("tau_imm",   "tau_imm_pop_mean",   "tau_imm (days)",      "darkorange")

  # ---- Save all plots ----
  ggsave(paste0("ppc_density",         sfx, ".png"), ppc_plot,      width = 8,  height = 5,  dpi = 150)
  ggsave(paste0("ppc_subjects",        sfx, ".png"), ppc_subj_plot, width = 14, height = 10, dpi = 150)
  ggsave(paste0("trace_plots",         sfx, ".png"), trace_plot,    width = 10, height = 10, dpi = 150)
  ggsave(paste0("pair_plots",          sfx, ".png"), pair_plot,     width = 10, height = 10, dpi = 150)
  ggsave(paste0("shrinkage_beta",      sfx, ".png"), s_beta,        width = 10, height = 5,  dpi = 150)
  ggsave(paste0("shrinkage_pi",        sfx, ".png"), s_pi,          width = 10, height = 5,  dpi = 150)
  ggsave(paste0("shrinkage_delta_max", sfx, ".png"), s_dmax,        width = 10, height = 5,  dpi = 150)
  ggsave(paste0("shrinkage_tau_imm",   sfx, ".png"), s_tau,         width = 10, height = 5,  dpi = 150)

  write.csv(posterior_summary, paste0("population_posteriors", sfx, ".csv"), row.names = FALSE)
  write.csv(ind_summary,       paste0("individual_posteriors", sfx, ".csv"), row.names = FALSE)
  write.csv(v0_table,          paste0("V0_inputs",             sfx, ".csv"), row.names = FALSE)

  # ---- Post-run checks ----
  cat("\n===== POST-RUN CHECKS =====\n")
  sp <- fit$summary("sigma")
  cat(sprintf("sigma: mean=%.3f, 95%% CrI [%.3f, %.3f] %s\n",
              sp$mean, sp$q5, sp$q95,
              if (sp$mean < 1.0) "OK" else "NOTE: > 1.0"))

  rh <- fit$summary()$rhat
  rh <- rh[!is.na(rh)]
  cat(sprintf("Rhat: max=%.4f | >1.01: %d/%d | >1.05: %d/%d\n",
              max(rh), sum(rh > 1.01), length(rh),
              sum(rh > 1.05), length(rh)))

  dg     <- fit$diagnostic_summary()
  n_samp <- fit$metadata()$iter_sampling * fit$num_chains()
  cat(sprintf("Divergences: %d | Treedepth hits: %d/%d\n",
              sum(unlist(dg$num_divergent)),
              sum(unlist(dg$num_max_treedepth)), n_samp))

  k_vals <- loo_result$diagnostics$pareto_k
  cat(sprintf("Pareto k: good(<0.7): %d | bad(0.7-1.0): %d | very bad(>1.0): %d\n",
              sum(k_vals <= 0.7),
              sum(k_vals > 0.7 & k_vals <= 1.0),
              sum(k_vals > 1.0)))

  if (any(k_vals > 0.7)) {
    cat("\nHigh Pareto k observations:\n")
    obs_flagged <- data_clean %>%
      mutate(obs_idx  = row_number(),
             pareto_k = k_vals[obs_idx]) %>%
      filter(pareto_k > 0.7) %>%
      arrange(desc(pareto_k)) %>%
      select(ID, TIME, DV, pareto_k)
    print(obs_flagged)
  }

  cat("\n===== DONE =====\n")
}


