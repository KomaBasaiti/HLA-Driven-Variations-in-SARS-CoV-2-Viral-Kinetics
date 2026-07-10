# ==============================================================================
# CLEARANCE-FOCUSED ANALYSES (1–5)
# Assumes you already ran the main pipeline and you have:
#   eps_with_freq, virtual_eps, quantiles_union,
#   beta_draws, pi_draws, delta_max_draws, tau_imm_draws,
#   beta_med, pi_med, delta_max_med, tau_imm_med,
#   times, run_single_ode(), tivea_ode(), and constants (kE_fixed, etc.)
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(readr)
})

# ----------------------------
# 0) Guardrails
# ----------------------------
req <- c("eps_with_freq","virtual_eps","quantiles_union",
         "beta_draws","pi_draws","delta_max_draws","tau_imm_draws",
         "beta_med","pi_med","delta_max_med","tau_imm_med",
         "times","run_single_ode")
missing <- req[!vapply(req, exists, logical(1))]
if (length(missing) > 0) stop("Missing objects: ", paste(missing, collapse=", "))

LOD <- 100

# ----------------------------
# 1) Helpers: ODE -> metrics
# ----------------------------

auto_dt <- function(t) {
  if (length(t) < 2) return(NA_real_)
  median(diff(t))
}

ode_matrix_to_df <- function(out) {
  df <- as.data.frame(out)
  # Expect columns: time, T_cell, E1, E2, I_cell, V (or similar)
  # We only need time and V; assume V is last column.
  tibble(time = df[[1]], V = df[[ncol(df)]])
}

calc_decay_rate <- function(time, V, peak_idx, v_stop = 1000) {
  # slope of log10(V+1) vs time from peak until V < v_stop (or end)
  n <- length(V)
  if (is.na(peak_idx) || peak_idx >= n-2) return(NA_real_)
  post <- which(V[peak_idx:n] < v_stop)[1]
  end_idx <- if (!is.na(post)) peak_idx + post - 1 else n
  if ((end_idx - peak_idx) < 3) return(NA_real_)
  t_w <- time[peak_idx:end_idx]
  v_w <- log10(V[peak_idx:end_idx] + 1)
  coef(lm(v_w ~ t_w))[2]
}

metrics_from_timeseries <- function(df, LOD = 100) {
  time <- df$time
  V <- pmax(df$V, 0)
  n <- length(V)
  if (n < 5) return(tibble(
    peak_V = NA_real_, log10_peak_V = NA_real_, time_to_peak = NA_real_,
    clearance_time = NA_real_, duration_detectable = NA_real_,
    AUC_V = NA_real_, log10_AUC = NA_real_,
    tail_AUC_V = NA_real_, log10_tail_AUC = NA_real_,
    decay_rate = NA_real_
  ))

  dt <- auto_dt(time)
  peak_idx <- which.max(V)
  time_to_peak <- time[peak_idx]
  peak_V <- V[peak_idx]

  # clearance time: first time AFTER peak where V < LOD
  post_clear <- which(V[peak_idx:n] < LOD)[1]
  clearance_time <- if (!is.na(post_clear)) time[peak_idx + post_clear - 1] else NA_real_

  # duration detectable: total time V > LOD (approx dt * count)
  duration_detectable <- sum(V > LOD, na.rm = TRUE) * dt

  # AUC
  AUC_V <- sum(0.5 * (V[-n] + V[-1]) * diff(time))
  log10_AUC <- log10(AUC_V + 1)

  # tail AUC (post-peak)
  V_tail <- V[peak_idx:n]
  t_tail <- time[peak_idx:n]
  tail_AUC_V <- if (length(V_tail) > 2) sum(0.5 * (V_tail[-length(V_tail)] + V_tail[-1]) * diff(t_tail)) else NA_real_
  log10_tail_AUC <- log10(tail_AUC_V + 1)

  # decay slope
  decay_rate <- calc_decay_rate(time, V, peak_idx, v_stop = 1000)

  tibble(
    peak_V = peak_V,
    log10_peak_V = log10(peak_V + 1),
    time_to_peak = time_to_peak,
    clearance_time = clearance_time,
    duration_detectable = duration_detectable,
    AUC_V = AUC_V,
    log10_AUC = log10_AUC,
    tail_AUC_V = tail_AUC_V,
    log10_tail_AUC = log10_tail_AUC,
    decay_rate = decay_rate
  )
}
run_one <- function(eps_val, beta_val, pi_val, dm_val, ti_val, LOD = 100) {
  out <- tryCatch(
    run_single_ode(eps_val, beta_val, pi_val, dm_val, ti_val),
    error = function(e) {
      message("run_one ODE error: ", e$message)
      NULL
    }
  )
  if (is.null(out) || nrow(out) < 5) {
    empty_df <- data.frame(time = numeric(0), V = numeric(0))
    return(list(
      df      = empty_df,
      metrics = metrics_from_timeseries(empty_df, LOD = LOD)
    ))
  }
  df <- data.frame(time = out[, 1], V = pmax(out[, ncol(out)], 0))
  list(
    df      = df,        # <-- this was the missing line
    metrics = metrics_from_timeseries(df, LOD = LOD)
  )
}
# ============================================================
#  HELPER: sample_posterior_idx
#  Returns N random indices into the posterior draw vectors.
# ============================================================
sample_posterior_idx <- function(N = 200, seed = 1) {
  set.seed(seed)
  sample(length(beta_draws), N)
}
==============================================================================
# ANALYSIS 5: Scaling assumption sensitivity (clearance separation)
# ==============================================================================
analysis5_scaling_sensitivity_clearance <- function(LOD = 100, N_draws = 200, seed = 3) {
  cat("[A5] Scaling sensitivity...\n")

  # Define scaling functions g(eps) used for BOTH delta_max and tau_imm.
  # We implement: delta_max_eff = delta_max * g(eps)
  #              tau_imm_eff   = min(tau_imm / g(eps), 30)

  eps_min <- min(eps_with_freq$epsilon_a[eps_with_freq$epsilon_a > 0], na.rm=TRUE)
  eps_max <- max(eps_with_freq$epsilon_a, na.rm=TRUE)

  g_linear <- function(eps) eps
  g_sqrt   <- function(eps) sqrt(eps)
  g_pow03  <- function(eps) eps^0.3
  g_log    <- function(eps) {
    z <- (log(eps) - log(eps_min)) / (log(eps_max) - log(eps_min))
    pmax(z, 0.01)
  }
  g_hill <- function(eps, K=0.10, n=3) {
    h <- eps^n / (K^n + eps^n)
    pmax(h, 0.01)
  }

  scalings <- list(
    S1_linear = function(eps) g_linear(eps),
    S2_sqrt   = function(eps) g_sqrt(eps),
    S3_log    = function(eps) g_log(eps),
    S4_pow03  = function(eps) g_pow03(eps),
    S5_hill   = function(eps) g_hill(eps, K=0.10, n=3),
    # strength only: g affects delta_max, tau fixed
    S6_strength_only = function(eps) g_linear(eps),
    # timing only: g affects tau, strength fixed at median epsilon
    S7_timing_only = function(eps) g_linear(eps)
  )

  # We need a custom ODE runner that can set delta_max_eff and tau_imm_eff.
  # Use the already-defined tivea_ode and constants from your pipeline.
  if (!exists("tivea_ode")) stop("tivea_ode not found")
  if (!exists("kE_fixed")) stop("kE_fixed not found")
  if (!exists("delta_I")) stop("delta_I not found")
  if (!exists("c_v")) stop("c_v not found")
  if (!exists("k_hill")) stop("k_hill not found")
  if (!exists("r_growth")) stop("r_growth not found")
  if (!exists("T0")) stop("T0 not found")
  if (!exists("V0")) stop("V0 not found")

  run_custom <- function(eps, beta, pi, delta_max, tau_imm, g, mode = "both") {
    gg <- g(eps)

    dm_eff <- if (mode == "timing_only") delta_max * median(eps_with_freq$epsilon_a, na.rm=TRUE) else delta_max * gg
    ti_eff <- if (mode == "strength_only") tau_imm else min(tau_imm / gg, 30)

    I0   <- (r_growth + c_v) * V0 / pi
    E2_0 <- (r_growth + delta_I) * I0 / kE_fixed
    E1_0 <- (r_growth + kE_fixed) * E2_0 / kE_fixed

    init <- c(T0, E1_0, E2_0, I0, V0)

    parms <- list(
      beta = beta,
      kE = kE_fixed,
      delta_I = delta_I,
      pi_v = pi,
      c_v = c_v,
      k_hill = k_hill,
      delta_max_eff = dm_eff,
      tau_imm_eff = ti_eff
    )

    out <- deSolve::ode(y = init, times = times, func = tivea_ode, parms = parms, method = "lsoda")
    df <- ode_matrix_to_df(out)
    metrics_from_timeseries(df, LOD = LOD)
  }

  eps_B46 <- eps_with_freq$epsilon_a[eps_with_freq$allele_star == "HLA-B*46:01"][1]
  eps_B15 <- eps_with_freq$epsilon_a[eps_with_freq$allele_star == "HLA-B*15:03"][1]
  if (is.na(eps_B46) || is.na(eps_B15)) stop("Need epsilon_a for B*46:01 and B*15:03")

  # pop-median separation across scalings
  rows <- list()
  for (nm in names(scalings)) {
    mode <- "both"
    if (nm == "S6_strength_only") mode <- "strength_only"
    if (nm == "S7_timing_only") mode <- "timing_only"

    m46 <- run_custom(eps_B46, beta_med, pi_med, delta_max_med, tau_imm_med, scalings[[nm]], mode = mode)
    m15 <- run_custom(eps_B15, beta_med, pi_med, delta_max_med, tau_imm_med, scalings[[nm]], mode = mode)

    rows[[nm]] <- tibble(
      scaling = nm,
      clearance_B46 = m46$clearance_time,
      clearance_B15 = m15$clearance_time,
      delta_clearance = (m46$clearance_time - m15$clearance_time),
      ordering_ok = (m46$clearance_time > m15$clearance_time)
    )
  }

  tab <- bind_rows(rows) %>% arrange(desc(delta_clearance))
  write_csv(tab, "A5_scaling_clearance_separation.csv")

  cat("[A5] Ordering preserved across scalings?\n")
  print(tab %>% select(scaling, delta_clearance, ordering_ok))

  # posterior uncertainty: compare most vs least extreme delta_clearance
  top2 <- tab$scaling[c(1, nrow(tab))]
  idx <- sample_posterior_idx(N = N_draws, seed = seed)

  unc <- list()
  for (nm in top2) {
    mode <- "both"; if (nm == "S6_strength_only") mode <- "strength_only"; if (nm == "S7_timing_only") mode <- "timing_only"
    for (k in idx) {
      m46 <- tryCatch(run_custom(eps_B46, beta_draws[k], pi_draws[k], delta_max_draws[k], tau_imm_draws[k], scalings[[nm]], mode = mode),
                      error = function(e) NULL)
      m15 <- tryCatch(run_custom(eps_B15, beta_draws[k], pi_draws[k], delta_max_draws[k], tau_imm_draws[k], scalings[[nm]], mode = mode),
                      error = function(e) NULL)
      if (is.null(m46) || is.null(m15)) next
      unc[[length(unc)+1]] <- tibble(scaling = nm, draw = k, delta_clearance = m46$clearance_time - m15$clearance_time)
    }
  }

  unc_df <- bind_rows(unc)
  write_csv(unc_df, "A5_scaling_uncertainty_delta_clearance.csv")

  p <- ggplot(unc_df, aes(x = delta_clearance, fill = scaling)) +
    geom_histogram(aes(y = after_stat(density)), bins = 40, alpha = 0.6, position = "identity") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    theme_minimal(base_size = 12) +
    labs(title = "Posterior separation: clearance(B*46:01) - clearance(B*15:03)", x = "Delta clearance (days)", y = "Density")
  ggsave("A5_scaling_uncertainty_delta_clearance.pdf", p, width = 9, height = 6)

  cat("[A5] Done.\n")
  invisible(tab)
}
#
#
# I am using this one
analysis1_sobol_posterior_draws_direct <- function(N_sobol = 500, LOD = 100, seed = 1) {
  suppressPackageStartupMessages(library(sensitivity))
  suppressPackageStartupMessages(library(tidyverse))
  
  cat("[A1] Sobol GSA using DIRECT POSTERIOR SAMPLES...\n")
  cat(paste("  N_sobol =", N_sobol, "\n"))
  
  n_draws_total <- length(beta_draws)
  set.seed(seed)
  
  # Generate X1 and X2 matrices
  X1 <- cbind(
    beta      = beta_draws[sample(1:n_draws_total, N_sobol, replace = TRUE)],
    pi_v      = pi_draws[sample(1:n_draws_total, N_sobol, replace = TRUE)],
    delta_max = delta_max_draws[sample(1:n_draws_total, N_sobol, replace = TRUE)],
    tau_imm   = tau_imm_draws[sample(1:n_draws_total, N_sobol, replace = TRUE)],
    eps       = sample(virtual_eps$epsilon_HLA_union, N_sobol, replace = TRUE)
  )
  
  X2 <- cbind(
    beta      = beta_draws[sample(1:n_draws_total, N_sobol, replace = TRUE)],
    pi_v      = pi_draws[sample(1:n_draws_total, N_sobol, replace = TRUE)],
    delta_max = delta_max_draws[sample(1:n_draws_total, N_sobol, replace = TRUE)],
    tau_imm   = tau_imm_draws[sample(1:n_draws_total, N_sobol, replace = TRUE)],
    eps       = sample(virtual_eps$epsilon_HLA_union, N_sobol, replace = TRUE)
  )
  
  colnames(X1) <- colnames(X2) <- c("beta", "pi_v", "delta_max", "tau_imm", "eps")
  par_names <- colnames(X1)
  
  metrics_all <- c("clearance_time", "duration_detectable", "decay_rate", "log10_tail_AUC")
  col_idx <- setNames(seq_along(par_names), par_names)
  
  # Function to evaluate metrics with robust error handling
  evaluate_metric <- function(X, metric_name) {
    n   <- nrow(X)
    out <- numeric(n)
    fail_count <- 0
    fail_details <- list()
    
    for (i in seq_len(n)) {
      result <- tryCatch({
        # Run ODE
        res <- run_single_ode(
          X[i, col_idx["eps"]],
          X[i, col_idx["beta"]],
          X[i, col_idx["pi_v"]],
          X[i, col_idx["delta_max"]],
          X[i, col_idx["tau_imm"]]
        )
        
        # Check for NULL result
        if (is.null(res)) {
          stop("ODE solver returned NULL")
        }
        
        # Convert to dataframe and calculate metrics
        df <- ode_matrix_to_df(res)
        m <- metrics_from_timeseries(df, LOD = LOD)
        val <- as.numeric(m[[metric_name]][1])
        
        # Check for invalid values
        if (is.na(val) || is.nan(val) || is.infinite(val)) {
          stop(paste("Invalid metric value:", val))
        }
        
        val
        
      }, error = function(e) {
        fail_count <<- fail_count + 1
        
        # Store first 5 failures for debugging
        if (fail_count <= 5) {
          fail_details[[fail_count]] <<- list(
            index = i,
            error = e$message,
            beta = X[i, col_idx["beta"]],
            pi_v = X[i, col_idx["pi_v"]],
            delta_max = X[i, col_idx["delta_max"]],
            tau_imm = X[i, col_idx["tau_imm"]],
            eps = X[i, col_idx["eps"]]
          )
        }
        
        NA_real_
      })
      
      out[i] <- result
    }
    
    # Report failures
    if (fail_count > 0) {
      cat(sprintf("    WARNING: %d/%d runs failed for %s (%.1f%%)\n", 
                  fail_count, n, metric_name, 100*fail_count/n))
      
      if (fail_count <= 5) {
        cat("    First failure example:\n")
        ex <- fail_details[[1]]
        cat(sprintf("      Error: %s\n", ex$error))
        cat(sprintf("      Parameters: beta=%.2e, pi_v=%.3f, delta_max=%.2e, tau_imm=%.1f, eps=%.3f\n",
                    ex$beta, ex$pi_v, ex$delta_max, ex$tau_imm, ex$eps))
      }
    }
    
    return(out)
  }
  
  # Initialize Sobol design
  cat("\n  Initializing Sobol design...\n")
  s <- sobolSalt(model = NULL, X1 = X1, X2 = X2, nboot = 100)
  
  results <- list()
  
  # Analyze each metric
  for (metric in metrics_all) {
    cat(sprintf("\n  Analyzing: %s\n", metric))
    
    # Evaluate metric
    y <- evaluate_metric(s$X, metric)
    
    # Check if we have enough valid data
    valid_idx <- which(!is.na(y))
    n_valid <- length(valid_idx)
    
    if (n_valid == 0) {
      cat(sprintf("    ERROR: All runs failed for %s - skipping\n", metric))
      next
    }
    
    if (n_valid < length(y) * 0.8) {
      cat(sprintf("    WARNING: Only %d/%d valid runs (%.1f%%) - results may be unreliable\n",
                  n_valid, length(y), 100*n_valid/length(y)))
    }
    
    # Handle missing values by imputing with median of valid values
    if (n_valid < length(y)) {
      median_val <- median(y[valid_idx], na.rm = TRUE)
      y[is.na(y)] <- median_val
      cat(sprintf("    Imputed %d missing values with median = %.3f\n", 
                  length(y) - n_valid, median_val))
    }
    
    # Check variance
    sd_y <- sd(y)
    if (sd_y < 1e-6) {
      cat(sprintf("    WARNING: Near-zero variance (sd = %.2e) - skipping %s\n", sd_y, metric))
      next
    }
    
    # Tell Sobol about the results
    tell(s, y)
    
    # Extract indices
    S1 <- s$S[, 1]
    ST <- s$T[, 1]
    
    # Handle any negative values (numerical artifacts)
    S1 <- pmax(S1, 0)
    ST <- pmax(ST, 0)
    
    # Store results
    results[[metric]] <- tibble(
      metric    = metric,
      parameter = par_names,
      S1        = S1,
      ST        = ST
    )
    
    # Print summary
    cat(sprintf("    S1: %s\n", paste(round(S1, 3), collapse = ", ")))
    cat(sprintf("    ST: %s\n", paste(round(ST, 3), collapse = ", ")))
  }
  
  # Check if we have any results
  if (length(results) == 0) {
    cat("\n[A1] ERROR: No metrics produced valid Sobol indices.\n")
    cat("    This might be due to:\n")
    cat("    1. ODE solver failures for all parameter combinations\n")
    cat("    2. All metrics having zero variance\n")
    cat("    3. Missing required R packages\n")
    return(tibble(metric = character(), parameter = character(),
                  S1 = numeric(), ST = numeric()))
  }
  
  # Combine results
  si <- bind_rows(results)
  
  # Save CSV
  csv_file <- "A1_sobol_posterior_direct.csv"
  write_csv(si, csv_file)
  cat(sprintf("\n[A1] Results saved to %s\n", csv_file))
  
  # Create visualization
  si_long <- si %>%
    pivot_longer(cols = c(S1, ST), names_to = "index", values_to = "value")
  
  p <- ggplot(si_long, aes(x = parameter, y = value, fill = index)) +
    geom_col(position = position_dodge(width = 0.8)) +
    facet_wrap(~metric, scales = "free_y") +
    labs(title = "Sobol Sensitivity Indices (Direct Posterior Samples)",
         subtitle = sprintf("N_sobol = %d, LOD = %d", N_sobol, LOD),
         x = "Parameter", 
         y = "Sensitivity Index", 
         fill = "Index") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1),
          plot.subtitle = element_text(size = 10, color = "gray50"))
  
  # Save plot
  pdf_file <- "A1_sobol_posterior_direct.pdf"
  ggsave(pdf_file, p, width = 12, height = 8)
  cat(sprintf("[A1] Plot saved to %s\n", pdf_file))
  
  # Print the plot
  print(p)
  
  return(si)
}
######
##### to graph figure
library(tidyverse)

si <- read_csv("A1_sobol_posterior_direct.csv")
N_sobol <- 1000

param_labels <- c(
  "beta"      = expression(beta),
  "pi_v"      = expression(pi),
  "delta_max" = expression(delta[max]),
  "tau_imm"   = expression(tau[imm]),
  "eps"       = expression(epsilon[HLA])
)
#
# ---- Main figure: 3 clearance-phase metrics (1 x 3) ----
metric_labels_main <- c(
  "clearance_time"      = "Clearance Time",
  "duration_detectable" = "Detectable Duration",
  "decay_rate"          = "Decay Rate"
)

si_main <- si %>%
  filter(metric != "log10_tail_AUC") %>%
  mutate(
    parameter = factor(parameter,
                       levels = c("beta", "pi_v", "delta_max", "tau_imm", "eps")),
    metric = factor(metric,
                    levels = c("clearance_time", "duration_detectable", "decay_rate"))
  )

si_main_long <- si_main %>%
  pivot_longer(cols = c(S1, ST), names_to = "index", values_to = "value") %>%
  mutate(index = factor(index, levels = c("S1", "ST"),
                        labels = c("First-order", "Total-order")))

p_main <- ggplot(si_main_long, aes(x = parameter, y = value, fill = index)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6, alpha = 0.9) +
  facet_wrap(~metric, ncol = 3,
             labeller = labeller(metric = metric_labels_main)) +
  scale_x_discrete(labels = param_labels) +
  scale_fill_manual(
    values = c("First-order" = "#4292C6", "Total-order" = "#9ECAE1"),
    name = "Sobol Index"
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(
   # title = "Global sensitivity analysis of viral clearance metrics",
    #subtitle = bquote("Saltelli method," ~ italic(N) ~ "=" ~ .(N_sobol) ~
     #                 "(" * .(N_sobol * 7) ~ "model evaluations)"),
    x = NULL,
    y = "Sobol Index"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    strip.text = element_text(size = 12, face = "bold"),
    axis.text.x = element_text(size = 12),
    legend.position = "bottom",
    legend.title = element_text(size = 11),
    legend.text = element_text(size = 10),
    panel.grid.major.x = element_blank(),
    panel.spacing = unit(1.5, "lines"),
    plot.title = element_text(size = 14, face = "bold"),
    plot.subtitle = element_text(size = 11, color = "gray40")
  )

print(p_main)
# PDF — vector format, no dpi needed (infinitely scalable)
ggsave("A1_sobol_clearance_metrics.pdf", p_main, width = 13, height = 5)

# PNG — 600 dpi for publication
ggsave("A1_sobol_clearance_metrics.png", p_main, width = 13, height = 5, dpi = 600)

# TIFF — some journals prefer this (lossless, LZW compressed)
ggsave("A1_sobol_clearance_metrics.tiff", p_main, width = 13, height = 5, dpi = 600, compression = "lzw")

# EPS — needs cairo device for expressions/Greek symbols
ggsave("A1_sobol_clearance_metrics.eps", p_main, width = 13, height = 5, device = cairo_ps)

# ---- Supplementary figure: AUC only ----
metric_labels_supp <- c(
  "log10_tail_AUC" = expression(paste("Post-Peak AUC (", log[10], "V)"))
)

si_supp <- si %>%
  filter(metric == "log10_tail_AUC") %>%
  mutate(
    parameter = factor(parameter,
                       levels = c("beta", "pi_v", "delta_max", "tau_imm", "eps"))
  )

si_supp_long <- si_supp %>%
  pivot_longer(cols = c(S1, ST), names_to = "index", values_to = "value") %>%
  mutate(index = factor(index, levels = c("S1", "ST"),
                        labels = c("First-order", "Total-order")))

p_supp <- ggplot(si_supp_long, aes(x = parameter, y = value, fill = index)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.6, alpha = 0.9) +
  scale_x_discrete(labels = param_labels) +
  scale_fill_manual(
    values = c("First-order" = "#4292C6", "Total-order" = "#9ECAE1"),
    name = "Sobol Index"
  ) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.05))) +
  labs(
    title = expression(paste("Sobol sensitivity indices for post-peak AUC (", log[10], "V)")),
    subtitle = bquote("Saltelli method," ~ italic(N) ~ "=" ~ .(N_sobol)),
    x = NULL,
    y = "Sobol Index"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    axis.text.x = element_text(size = 12),
    legend.position = "bottom",
    panel.grid.major.x = element_blank(),
    plot.title = element_text(size = 14, face = "bold"),
    plot.subtitle = element_text(size = 11, color = "gray40")
  )

print(p_supp)
ggsave("A1_sobol_AUC_supplementary.pdf", p_supp, width = 6, height = 5)
#
#
#
# Optional: Diagnostic function to test parameter ranges
diagnose_ode_stability <- function(n_tests = 100) {
  cat("\n=== ODE STABILITY DIAGNOSTIC ===\n")
  cat("Testing", n_tests, "random parameter combinations...\n\n")
  
  # Get parameter summaries
  cat("Parameter posterior summaries:\n")
  cat(sprintf("  beta:      mean=%.2e, sd=%.2e, range=[%.2e, %.2e]\n", 
              mean(beta_draws), sd(beta_draws), min(beta_draws), max(beta_draws)))
  cat(sprintf("  pi_v:      mean=%.3f, sd=%.3f, range=[%.3f, %.3f]\n", 
              mean(pi_draws), sd(pi_draws), min(pi_draws), max(pi_draws)))
  cat(sprintf("  delta_max: mean=%.2e, sd=%.2e, range=[%.2e, %.2e]\n", 
              mean(delta_max_draws), sd(delta_max_draws), min(delta_max_draws), max(delta_max_draws)))
  cat(sprintf("  tau_imm:   mean=%.1f, sd=%.1f, range=[%.1f, %.1f]\n", 
              mean(tau_imm_draws), sd(tau_imm_draws), min(tau_imm_draws), max(tau_imm_draws)))
  cat(sprintf("  eps:       range=[%.3f, %.3f]\n", 
              min(virtual_eps$epsilon_HLA_union), max(virtual_eps$epsilon_HLA_union)))
  
  # Test random combinations
  failures <- 0
  failure_types <- list()
  
  for (i in 1:n_tests) {
    params <- list(
      beta = sample(beta_draws, 1),
      pi_v = sample(pi_draws, 1),
      delta_max = sample(delta_max_draws, 1),
      tau_imm = sample(tau_imm_draws, 1),
      eps = sample(virtual_eps$epsilon_HLA_union, 1)
    )
    
    result <- tryCatch({
      res <- run_single_ode(
        params$eps, params$beta, params$pi_v, 
        params$delta_max, params$tau_imm
      )
      
      if (is.null(res)) {
        failure_types[["NULL_return"]] <- failure_types[["NULL_return"]] + 1
        next
      }
      
      df <- ode_matrix_to_df(res)
      m <- metrics_from_timeseries(df, LOD = 100)
      
      if (any(sapply(m, function(x) is.na(x) | is.nan(x) | is.infinite(x)))) {
        failure_types[["invalid_metrics"]] <- failure_types[["invalid_metrics"]] + 1
      }
      
    }, error = function(e) {
      failure_types[[e$message]] <- failure_types[[e$message]] + 1
    })
  }
  
  total_failures <- sum(unlist(failure_types))
  cat("\nDiagnostic results:\n")
  cat(sprintf("  Success rate: %d/%d (%.1f%%)\n", 
              n_tests - total_failures, n_tests, 
              100 * (n_tests - total_failures) / n_tests))
  
  if (total_failures > 0) {
    cat("  Failure types:\n")
    for (type in names(failure_types)) {
      cat(sprintf("    %s: %d\n", type, failure_types[[type]]))
    }
  }
  
  return(invisible(failure_types))
}

# Run diagnostic first (optional)
cat("\nRunning diagnostic check...\n")
diagnose_ode_stability(100)

# Run the main analysis
cat("\n" + paste(rep("=", 60), collapse = "") + "\n")
results <- analysis1_sobol_posterior_draws_direct(N_sobol = 500, LOD = 100, seed = 1)

# If 500 works, try 1000
if (nrow(results) > 0) {
  cat("\n" + paste(rep("=", 60), collapse = "") + "\n")
  cat("Testing with N_sobol = 1000...\n")
  results_1000 <- analysis1_sobol_posterior_draws_direct(N_sobol = 1000, LOD = 100, seed = 2)
}
##
##S
analysis1_sobol_posterior_draws_direct <- function(N_sobol = 500, LOD = 100, seed = 1) {
  suppressPackageStartupMessages(library(sensitivity))
  cat("[A1] Sobol GSA using DIRECT POSTERIOR SAMPLES...\n")
  
  n_draws_total <- length(beta_draws)
  set.seed(seed)
  sample_idx1 <- sample(1:n_draws_total, size = N_sobol, replace = TRUE)
  sample_idx2 <- sample(1:n_draws_total, size = N_sobol, replace = TRUE)
  
  X1 <- cbind(
  beta      = beta_draws[sample(1:n_draws_total, N_sobol, replace = TRUE)],
  pi_v      = pi_draws[sample(1:n_draws_total, N_sobol, replace = TRUE)],
  delta_max = delta_max_draws[sample(1:n_draws_total, N_sobol, replace = TRUE)],
  tau_imm   = tau_imm_draws[sample(1:n_draws_total, N_sobol, replace = TRUE)],
  eps       = sample(virtual_eps$epsilon_HLA_union, N_sobol, replace = TRUE)
)

X2 <- cbind(
  beta      = beta_draws[sample(1:n_draws_total, N_sobol, replace = TRUE)],
  pi_v      = pi_draws[sample(1:n_draws_total, N_sobol, replace = TRUE)],
  delta_max = delta_max_draws[sample(1:n_draws_total, N_sobol, replace = TRUE)],
  tau_imm   = tau_imm_draws[sample(1:n_draws_total, N_sobol, replace = TRUE)],
  eps       = sample(virtual_eps$epsilon_HLA_union, N_sobol, replace = TRUE)
)
  
  colnames(X1) <- colnames(X2) <- c("beta", "pi_v", "delta_max", "tau_imm", "eps")
  par_names <- colnames(X1)
  
  metrics_all <- c("clearance_time", "duration_detectable", "decay_rate", "log10_tail_AUC")
  
  # Use positional indexing — safe because sobolSalt strips dimnames
  col_idx <- setNames(seq_along(par_names), par_names)
  
  evaluate_metric <- function(X, metric_name) {
    n   <- nrow(X)
    out <- numeric(n)
    for (i in seq_len(n)) {
      out[i] <- tryCatch({
        res <- run_single_ode(
          X[i, col_idx["eps"]],
          X[i, col_idx["beta"]],
          X[i, col_idx["pi_v"]],
          X[i, col_idx["delta_max"]],
          X[i, col_idx["tau_imm"]]
        )
        df <- ode_matrix_to_df(res)
        m  <- metrics_from_timeseries(df, LOD = LOD)
        as.numeric(m[[metric_name]][1])
      }, error = function(e) NA_real_)
    }
    out
  }
  
  results <- list()
  
  for (metric in metrics_all) {
    cat("\n[A1] Analyzing:", metric, "\n")
    
    s <- sobolSalt(model = NULL, X1 = X1, X2 = X2, nboot = 100)
    # NOTE: sobolSalt strips dimnames — use positional indexing in evaluate_metric
    
    y <- evaluate_metric(s$X, metric)
    
    n_na <- sum(is.na(y))
    if (n_na > 0) cat("  INFO:", n_na, "/", length(y), "runs returned NA\n")
    
    sd_y <- sd(y, na.rm = TRUE)
    
    if (is.na(sd_y)) {
      cat("  WARNING: All runs failed (100% NA) — skipping", metric, "\n")
      next
    }
    
    if (sd_y < 1e-6) {
      cat("  WARNING: Near-zero variance (sd =", sd_y, ") — skipping", metric, "\n")
      next
    }
    
    tell(s, y)
    
    results[[metric]] <- tibble(
      metric    = metric,
      parameter = par_names,
      S1        = s$S[, 1],
      ST        = s$T[, 1]
    )
    
    cat("  OK: S1 =", round(s$S[, 1], 3), "\n")
    cat("  OK: ST =", round(s$T[, 1], 3), "\n")
  }
  
  if (length(results) == 0) {
    cat("\n[A1] WARNING: No metrics produced valid Sobol indices. Returning empty tibble.\n")
    return(tibble(metric = character(), parameter = character(),
                  S1 = numeric(), ST = numeric()))
  }
  
  si <- bind_rows(results)
  write_csv(si, "A1_sobol_posterior_direct.csv")
  cat("\n[A1] Results saved to A1_sobol_posterior_direct.csv\n")
  
  si_long <- si %>%
    pivot_longer(cols = c(S1, ST), names_to = "index", values_to = "value")
  
  p <- ggplot(si_long, aes(x = parameter, y = value, fill = index)) +
    geom_col(position = position_dodge(width = 0.8)) +
    facet_wrap(~metric, scales = "free_y") +
    labs(title = "Sobol Sensitivity Indices (Direct Posterior Samples)",
         x = "Parameter", y = "Sensitivity Index", fill = "Index") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1))
  
  ggsave("A1_sobol_posterior_direct.pdf", p, width = 12, height = 8)
  print(p)
  
  return(si)
}
#
#########################################################################
#############################
############################################################
############################################################
#--- Analysis 3
analysis3_rank_all_alleles <- function(LOD = 100) {
  cat("[A3] Ranking all alleles...\n")

  alleles <- eps_with_freq %>%
    filter(!is.na(freq), freq > 0, !is.na(epsilon_a)) %>%
    distinct(allele_star, allele, epsilon_a, freq)

  cat("[A3] Alleles to process:", nrow(alleles), "\n")

  # Baseline clearance at median genotype epsilon
  eps0 <- as.numeric(quantile(virtual_eps$epsilon_HLA_union, 0.50, na.rm = TRUE))
  base_res <- run_one(eps0, beta_med, pi_med, delta_max_med, tau_imm_med, LOD = LOD)
  base_clear <- as.numeric(base_res$metrics$clearance_time[1])
  cat("[A3] Baseline clearance (median genotype):", base_clear, "days\n")

  rows <- vector("list", nrow(alleles))

  for (i in seq_len(nrow(alleles))) {
    if (i %% 20 == 0) cat("[A3] Processing allele", i, "/", nrow(alleles), "\n")

    eps_a <- alleles$epsilon_a[i]

    sim <- tryCatch({
      res <- run_one(eps_a, beta_med, pi_med, delta_max_med, tau_imm_med, LOD = LOD)
      res$metrics
    }, error = function(e) NULL)

    if (is.null(sim)) next

    rows[[i]] <- tibble(
      allele_star = alleles$allele_star[i],
      allele = alleles$allele[i],
      epsilon_a = eps_a,
      freq = alleles$freq[i],
      clearance_time = as.numeric(sim$clearance_time[1]),
      duration_detectable = as.numeric(sim$duration_detectable[1]),
      decay_rate = as.numeric(sim$decay_rate[1]),
      log10_peak_V = as.numeric(sim$log10_peak_V[1]),
      log10_tail_AUC = as.numeric(sim$log10_tail_AUC[1])
    )
  }

  df <- bind_rows(rows)
  cat("[A3] Successfully computed metrics for", nrow(df), "alleles\n")

  if (nrow(df) == 0) {
    cat("[A3] ERROR: No alleles produced valid metrics. Check run_one().\n")
    return(invisible(NULL))
  }

  df <- df %>%
    mutate(
      locus = sub("(HLA-[ABC]).*", "\\1", allele_star),
      clearance_excess = clearance_time - base_clear,
      impact_score = clearance_excess * freq
    ) %>%
    arrange(desc(impact_score))

  write_csv(df, "A3_all_alleles_ranked.csv")
  write_csv(df %>% head(20), "A3_top20_impact.csv")

  # Per-locus summary
  locus_summary <- df %>%
    group_by(locus) %>%
    summarise(
      n = n(),
      clearance_mean = mean(clearance_time, na.rm = TRUE),
      clearance_min = min(clearance_time, na.rm = TRUE),
      clearance_max = max(clearance_time, na.rm = TRUE),
      .groups = "drop"
    )
  write_csv(locus_summary, "A3_locus_summary.csv")
  print(locus_summary)

  # ================================================================
  # FIGURE 1: Lollipop — Top 30 most frequent alleles
  # ================================================================
  top30 <- df %>% arrange(desc(freq)) %>% head(30) %>% arrange(clearance_time)
  top30$allele_star <- factor(top30$allele_star, levels = top30$allele_star)

  # Locus-based shapes for additional encoding
  locus_shapes <- c("HLA-A" = 16, "HLA-B" = 17, "HLA-C" = 15)  # circle, triangle, square

  y_min <- min(top30$clearance_time) - 0.3

  p <- ggplot(top30, aes(x = allele_star, y = clearance_time)) +
    geom_segment(aes(xend = allele_star, y = y_min, yend = clearance_time),
                 color = "grey75", linewidth = 0.4) +
    geom_point(aes(size = freq, color = epsilon_a, shape = locus), alpha = 0.9) +
    coord_flip() +
    scale_color_viridis_c(
      name = expression(epsilon[a]),
      option = "plasma"
    ) +
    scale_size_continuous(
      name = "Allele frequency",
      range = c(2, 7),
      labels = scales::percent_format(accuracy = 0.1)
    ) +
    scale_shape_manual(
      name = "Locus",
      values = locus_shapes
    ) +
    scale_y_continuous(
      limits = c(y_min, max(top30$clearance_time) + 0.1)
    ) +
    labs(
      title = "Predicted clearance time for the 30 most frequent HLA class I alleles",
      x = NULL,
      y = "Clearance time (days)"
    ) +
    theme_minimal(base_size = 13) +
    theme(
      plot.title = element_text(size = 13, face = "bold"),
      axis.text.y = element_text(size = 9),
      legend.position = "right",
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank()
    )
  print(p)
  ggsave("A3_lollipop_top30freq.pdf", p, width = 10, height = 8)
  ggsave("A3_lollipop_top30freq.png", p, width = 10, height = 8, dpi = 600)

  # ================================================================
  # FIGURE 2: Boxplot by locus with jittered points
  # ================================================================
  locus_colors <- c("HLA-A" = "#4292C6", "HLA-B" = "#9ECAE1", "HLA-C" = "#DEEBF7")
  df <- df %>% mutate(locus = factor(locus, levels = c("HLA-A", "HLA-B", "HLA-C")))

  p2 <- ggplot(df, aes(x = locus, y = clearance_time, fill = locus)) +
    geom_boxplot(alpha = 0.7, outlier.shape = NA, width = 0.6) +
    geom_jitter(aes(color = epsilon_a), width = 0.15, alpha = 0.6, size = 2) +
    scale_fill_manual(values = locus_colors, guide = "none") +
    scale_color_viridis_c(
      name = expression(epsilon[a]),
      option = "plasma"
    ) +
    labs(
      title = "Predicted clearance time by HLA locus",
      x = NULL,
      y = "Clearance time (days)"
    ) +
    theme_minimal(base_size = 13) +
    theme(
      plot.title = element_text(size = 13, face = "bold"),
      panel.grid.major.x = element_blank(),
      legend.position = "right"
    )
  print(p2)
  ggsave("A3_locus_boxplot.pdf", p2, width = 7, height = 5)
  ggsave("A3_locus_boxplot.png", p2, width = 7, height = 5, dpi = 600)

  cat("[A3] Done.\n")
  invisible(df)
}

##########################################################
##########################################################
##########################################################
##########################################################
# ==============================================================================
# ANALYSIS 4: Validation (ordering & correlations) using clearance
# ==============================================================================
analysis4_validation_clearance <- function(N_draws = 500, seed = 2, LOD = 100) {
  cat("[A4] Validation...\n")

  val <- c("HLA-B*46:01", "HLA-B*15:03", "HLA-A*02:01")
  alleles <- eps_with_freq %>% filter(allele_star %in% val) %>% select(allele_star, epsilon_a)
  if (nrow(alleles) < 3) stop("Missing one of the validation alleles in eps_with_freq")

  idx <- sample_posterior_idx(N = N_draws, seed = seed)

  rows <- list()
  for (a in alleles$allele_star) {
    eps_a <- alleles$epsilon_a[alleles$allele_star == a][1]
    for (k in idx) {
      sim <- tryCatch(run_one(eps_a, beta_draws[k], pi_draws[k],
                              delta_max_draws[k], tau_imm_draws[k], LOD = LOD),
                      error = function(e) NULL)
      if (is.null(sim)) next
      rows[[length(rows) + 1]] <- sim$metrics %>%
        mutate(allele_star = a, draw = k, epsilon_a = eps_a)
    }
  }

  met <- bind_rows(rows)
  write_csv(met, "A4_validation_metrics_draws.csv")

  # ---- Ordering test ----
  wide <- met %>%
    select(allele_star, draw, clearance_time) %>%
    pivot_wider(names_from = allele_star, values_from = clearance_time)
  
  p_order <- mean(wide$`HLA-B*46:01` > wide$`HLA-B*15:03`, na.rm = TRUE)
  p_full  <- mean(wide$`HLA-B*46:01` > wide$`HLA-A*02:01` &
                  wide$`HLA-A*02:01` > wide$`HLA-B*15:03`, na.rm = TRUE)
  
  cat(sprintf("[A4] P(B*46:01 clears slower than B*15:03) = %.1f%%\n", 100 * p_order))
  cat(sprintf("[A4] P(full ordering B*46:01 > A*02:01 > B*15:03) = %.1f%%\n", 100 * p_full))

  # ---- Spearman correlation using A3 output (load CSV, don't rerun) ----
  if (file.exists("A3_all_alleles_ranked.csv")) {
    a3_df <- read_csv("A3_all_alleles_ranked.csv", show_col_types = FALSE)
    rho <- cor(a3_df$epsilon_a, a3_df$clearance_time,
               method = "spearman", use = "complete.obs")
    cat(sprintf("[A4] Spearman rho(epsilon_a, clearance_time) = %.3f\n", rho))
  } else {
    cat("[A4] WARNING: A3_all_alleles_ranked.csv not found. Run A3 first.\n")
    rho <- NA_real_
  }

  # ---- Validation figure ----
  # Order alleles by expected clearance (B*15:03 fastest -> B*46:01 slowest)
  met <- met %>%
    mutate(allele_star = factor(allele_star,
                                levels = c("HLA-B*15:03", "HLA-A*02:01", "HLA-B*46:01")))

  val_colors <- c("HLA-B*15:03" = "#2166AC",   # blue = good presenter
                  "HLA-A*02:01" = "#67A9CF",   # mid
                  "HLA-B*46:01" = "#D6604D")   # red = poor presenter

  p <- ggplot(met, aes(x = allele_star, y = clearance_time, fill = allele_star)) +
    geom_violin(alpha = 0.6, trim = TRUE, linewidth = 0.3) +
    geom_boxplot(width = 0.12, outlier.size = 0.4, fill = "white", alpha = 0.7) +
    scale_fill_manual(values = val_colors, guide = "none") +
    labs(
  #    title = "Validation: predicted clearance time for key HLA alleles",
  #    subtitle = bquote("P(B*46:01 > B*15:03) =" ~ .(sprintf("%.1f%%", 100 * p_order)) ~
   #                     ";  P(full ordering) =" ~ .(sprintf("%.1f%%", 100 * p_full))),
      x = NULL,
      y = "Clearance time (days)"
    ) +
    theme_minimal(base_size = 13) +
    theme(
      plot.title = element_text(size = 13, face = "bold"),
      plot.subtitle = element_text(size = 11, color = "gray40"),
      panel.grid.major.x = element_blank()
    )
  print(p)
  ggsave("A4_validation_clearance_violin.pdf", p, width = 7, height = 5)
  ggsave("A4_validation_clearance_violin.png", p, width = 7, height = 5, dpi = 600)

  # ---- Scorecard ----
  scorecard <- tibble(
    test = c("B*46:01 > B*15:03", "Full ordering", "Spearman rho"),
    value = c(sprintf("%.1f%%", 100 * p_order),
              sprintf("%.1f%%", 100 * p_full),
              sprintf("%.3f", rho)),
    pass = c(p_order > 0.9, p_full > 0.7, !is.na(rho) && rho < -0.8)
  )
  write_csv(scorecard, "A4_scorecard.csv")
  print(scorecard)

  cat("[A4] Done.\n")
  invisible(list(p_order = p_order, p_full = p_full, rho = rho))
}
###############################################################
###############################################################
###############################################################
###############################################################
# ==============================================================================
# ANALYSIS 5: Scaling assumption sensitivity (clearance separation)
# ==============================================================================
analysis5_scaling_sensitivity_clearance <- function(LOD = 100, N_draws = 200, seed = 3) {
  cat("[A5] Scaling sensitivity...\n")

  # Define scaling functions g(eps) used for BOTH delta_max and tau_imm.
  # We implement: delta_max_eff = delta_max * g(eps)
  #              tau_imm_eff   = min(tau_imm / g(eps), 30)

  eps_min <- min(eps_with_freq$epsilon_a[eps_with_freq$epsilon_a > 0], na.rm=TRUE)
  eps_max <- max(eps_with_freq$epsilon_a, na.rm=TRUE)

  g_linear <- function(eps) eps
  g_sqrt   <- function(eps) sqrt(eps)
  g_pow03  <- function(eps) eps^0.3
  g_log    <- function(eps) {
    z <- (log(eps) - log(eps_min)) / (log(eps_max) - log(eps_min))
    pmax(z, 0.01)
  }
  g_hill <- function(eps, K=0.10, n=3) {
    h <- eps^n / (K^n + eps^n)
    pmax(h, 0.01)
  }

  scalings <- list(
    S1_linear = function(eps) g_linear(eps),
    S2_sqrt   = function(eps) g_sqrt(eps),
    S3_log    = function(eps) g_log(eps),
    S4_pow03  = function(eps) g_pow03(eps),
    S5_hill   = function(eps) g_hill(eps, K=0.10, n=3),
    # strength only: g affects delta_max, tau fixed
    S6_strength_only = function(eps) g_linear(eps),
    # timing only: g affects tau, strength fixed at median epsilon
    S7_timing_only = function(eps) g_linear(eps)
  )

  # We need a custom ODE runner that can set delta_max_eff and tau_imm_eff.
  # Use the already-defined tivea_ode and constants from your pipeline.
  if (!exists("tivea_ode")) stop("tivea_ode not found")
  if (!exists("kE_fixed")) stop("kE_fixed not found")
  if (!exists("delta_I")) stop("delta_I not found")
  if (!exists("c_v")) stop("c_v not found")
  if (!exists("k_hill")) stop("k_hill not found")
  if (!exists("r_growth")) stop("r_growth not found")
  if (!exists("T0")) stop("T0 not found")
  if (!exists("V0")) stop("V0 not found")

  run_custom <- function(eps, beta, pi, delta_max, tau_imm, g, mode = "both") {
    gg <- g(eps)

    dm_eff <- if (mode == "timing_only") delta_max * median(eps_with_freq$epsilon_a, na.rm=TRUE) else delta_max * gg
    ti_eff <- if (mode == "strength_only") tau_imm else min(tau_imm / gg, 30)

    I0   <- (r_growth + c_v) * V0 / pi
    E2_0 <- (r_growth + delta_I) * I0 / kE_fixed
    E1_0 <- (r_growth + kE_fixed) * E2_0 / kE_fixed

    init <- c(T0, E1_0, E2_0, I0, V0)

    parms <- list(
      beta = beta,
      kE = kE_fixed,
      delta_I = delta_I,
      pi_v = pi,
      c_v = c_v,
      k_hill = k_hill,
      delta_max_eff = dm_eff,
      tau_imm_eff = ti_eff
    )

    out <- deSolve::ode(y = init, times = times, func = tivea_ode, parms = parms, method = "lsoda")
    df <- ode_matrix_to_df(out)
    metrics_from_timeseries(df, LOD = LOD)
  }

  eps_B46 <- eps_with_freq$epsilon_a[eps_with_freq$allele_star == "HLA-B*46:01"][1]
  eps_B15 <- eps_with_freq$epsilon_a[eps_with_freq$allele_star == "HLA-B*15:03"][1]
  if (is.na(eps_B46) || is.na(eps_B15)) stop("Need epsilon_a for B*46:01 and B*15:03")

  # pop-median separation across scalings
  rows <- list()
  for (nm in names(scalings)) {
    mode <- "both"
    if (nm == "S6_strength_only") mode <- "strength_only"
    if (nm == "S7_timing_only") mode <- "timing_only"

    m46 <- run_custom(eps_B46, beta_med, pi_med, delta_max_med, tau_imm_med, scalings[[nm]], mode = mode)
    m15 <- run_custom(eps_B15, beta_med, pi_med, delta_max_med, tau_imm_med, scalings[[nm]], mode = mode)

    rows[[nm]] <- tibble(
      scaling = nm,
      clearance_B46 = m46$clearance_time,
      clearance_B15 = m15$clearance_time,
      delta_clearance = (m46$clearance_time - m15$clearance_time),
      ordering_ok = (m46$clearance_time > m15$clearance_time)
    )
  }

  tab <- bind_rows(rows) %>% arrange(desc(delta_clearance))
  write_csv(tab, "A5_scaling_clearance_separation.csv")

  cat("[A5] Ordering preserved across scalings?\n")
  print(tab %>% select(scaling, delta_clearance, ordering_ok))

  # posterior uncertainty: compare most vs least extreme delta_clearance
  top2 <- tab$scaling[c(1, nrow(tab))]
  idx <- sample_posterior_idx(N = N_draws, seed = seed)

  unc <- list()
  for (nm in top2) {
    mode <- "both"; if (nm == "S6_strength_only") mode <- "strength_only"; if (nm == "S7_timing_only") mode <- "timing_only"
    for (k in idx) {
      m46 <- tryCatch(run_custom(eps_B46, beta_draws[k], pi_draws[k], delta_max_draws[k], tau_imm_draws[k], scalings[[nm]], mode = mode),
                      error = function(e) NULL)
      m15 <- tryCatch(run_custom(eps_B15, beta_draws[k], pi_draws[k], delta_max_draws[k], tau_imm_draws[k], scalings[[nm]], mode = mode),
                      error = function(e) NULL)
      if (is.null(m46) || is.null(m15)) next
      unc[[length(unc)+1]] <- tibble(scaling = nm, draw = k, delta_clearance = m46$clearance_time - m15$clearance_time)
    }
  }

  unc_df <- bind_rows(unc)
  write_csv(unc_df, "A5_scaling_uncertainty_delta_clearance.csv")

  p <- ggplot(unc_df, aes(x = delta_clearance, fill = scaling)) +
    geom_histogram(aes(y = after_stat(density)), bins = 40, alpha = 0.6, position = "identity") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    theme_minimal(base_size = 12) +
    labs(title = "Posterior separation: clearance(B*46:01) - clearance(B*15:03)", x = "Delta clearance (days)", y = "Density")
  ggsave("A5_scaling_uncertainty_delta_clearance.pdf", p, width = 9, height = 6)

  cat("[A5] Done.\n")
  invisible(tab)
}

# ==============================================================================
# Suggested run order
# ==============================================================================
# analysis5_scaling_sensitivity_clearance()
# analysis1_sobol_clearance(N_sobol = 300)   # increase to 1000 once stable
# analysis3_rank_all_alleles()
# analysis4_validation_clearance()
# analysis2_per_allele_clearance()
#####################################################################
#####################################################################
#####################################################################
analysis6_transmission <- function(N_virtual_sub = 1000, N_draws = 50, LOD = 100, seed = 42) {
  cat("[A6] Transmission implications (with posterior uncertainty)...\n")
  set.seed(seed)
  
  virt <- virtual_eps %>%
    sample_n(min(N_virtual_sub, nrow(virtual_eps)))
  
  idx <- sample_posterior_idx(N = N_draws, seed = seed + 1)
  
  cat(sprintf("[A6] %d individuals x %d draws = %d ODE runs\n",
              nrow(virt), length(idx), nrow(virt) * length(idx)))
  
  rows <- list()
  for (i in seq_len(nrow(virt))) {
    if (i %% 200 == 0) cat("  Processing", i, "/", nrow(virt), "\n")
    
    eps_val <- virt$epsilon_HLA_union[i]
    
    for (k in idx) {
      sim <- tryCatch(
        run_one(eps_val, beta_draws[k], pi_draws[k],
                delta_max_draws[k], tau_imm_draws[k], LOD = LOD),
        error = function(e) NULL
      )
      if (is.null(sim)) next
      
      V <- sim$df$V
      t <- sim$df$time
      dt <- median(diff(t))
      
      infectious_duration <- sum(V > 1e4) * dt
      
      idx_inf <- which(V > 1e4)
      if (length(idx_inf) > 1) {
        transmission_potential <- sum(log10(V[idx_inf] + 1)) * dt
      } else {
        transmission_potential <- 0
      }
      
      rows[[length(rows) + 1]] <- tibble(
        id = virt$id[i],
        epsilon_HLA = eps_val,
        draw = k,
        clearance_time = as.numeric(sim$metrics$clearance_time[1]),
        duration_detectable = as.numeric(sim$metrics$duration_detectable[1]),
        infectious_duration = infectious_duration,
        transmission_potential = transmission_potential
      )
    }
  }
  
  df <- bind_rows(rows)
  cat("[A6] Computed metrics for", nrow(df), "individual x draw combinations\n")
  
  # ---- Summarize per individual (median across draws) ----
  df_summary <- df %>%
    group_by(id, epsilon_HLA) %>%
    summarise(
      infectious_med = median(infectious_duration, na.rm = TRUE),
      infectious_lo  = quantile(infectious_duration, 0.025, na.rm = TRUE),
      infectious_hi  = quantile(infectious_duration, 0.975, na.rm = TRUE),
      tp_med = median(transmission_potential, na.rm = TRUE),
      tp_lo  = quantile(transmission_potential, 0.025, na.rm = TRUE),
      tp_hi  = quantile(transmission_potential, 0.975, na.rm = TRUE),
      clearance_med = median(clearance_time, na.rm = TRUE),
      .groups = "drop"
    )
  
  # ---- Key stats ----
  q_eps <- quantile(df_summary$epsilon_HLA, c(0.05, 0.50, 0.95))
  low_eps  <- df_summary %>% filter(epsilon_HLA <= q_eps[1])
  high_eps <- df_summary %>% filter(epsilon_HLA >= q_eps[3])
  
  delta_infectious <- median(low_eps$infectious_med) - median(high_eps$infectious_med)
  fold_diff <- median(low_eps$tp_med) / median(high_eps$tp_med)
  
  cat(sprintf("[A6] Infectious duration: low eps = %.1f d, high eps = %.1f d, delta = %.1f d\n",
              median(low_eps$infectious_med), median(high_eps$infectious_med), delta_infectious))
  cat(sprintf("[A6] Fold-difference in transmission potential: %.2fx\n", fold_diff))
  
  write_csv(df_summary, "A6_transmission_virtual_population.csv")
  write_csv(df, "A6_transmission_all_draws.csv")
  
  # ---- FIGURE ----
  df_summary <- df_summary %>%
    mutate(eps_group = cut(epsilon_HLA,
                           breaks = quantile(epsilon_HLA, c(0, 1/3, 2/3, 1)),
                           labels = c("Low", "Medium", "High"),
                           include.lowest = TRUE))
  
  group_colors <- c(
  "Low" = "#D6604D",
  "Medium" = "#ADD8E6",  # light blue
  "High" = "#2166AC")
  
  # Panel A: infectious duration density by tertile
  pA <- ggplot(df_summary, aes(x = infectious_med, fill = eps_group)) +
    geom_density(alpha = 0.5, linewidth = 0.3) +
    scale_fill_manual(
      values = group_colors,
      name = expression(epsilon[HLA] ~ "tertile")
    ) +
    labs(
      x = expression("Infectious duration (days," ~ V > 10^4 ~ "copies)"),
      y = "Density"
    ) +
    theme_minimal(base_size = 13) +
    theme(
      legend.position = c(0.8, 0.8),
      panel.grid.minor = element_blank()
    )
  
  # Panel B: transmission potential vs epsilon with CrI ribbon
  pB <- ggplot(df_summary, aes(x = epsilon_HLA, y = tp_med)) +
    geom_point(alpha = 0.1, size = 1, color = "grey40") +
    geom_smooth(method = "loess", color = "#2166AC", linewidth = 1,
                se = TRUE, fill = "#9ECAE1") +
    labs(
      x = expression(epsilon[HLA]),
      y = expression("Transmission potential (" * integral() * log[10] * V ~ dt * ")")
    ) +
    theme_minimal(base_size = 13) +
    theme(panel.grid.minor = element_blank())
  
  library(patchwork)
  p_combined <- pA + pB +
   plot_annotation(
    #  title = "HLA presentation breadth and predicted transmission heterogeneity",
    #  subtitle = sprintf("%d virtual genotypes x %d posterior draws; %.1f-fold difference (5th vs 95th pct)",
    #                     nrow(virt), length(idx), fold_diff),
    tag_levels = "A",
    #  theme = theme(
     #   plot.title = element_text(size = 14, face = "bold")
       # plot.subtitle = element_text(size = 11, color = "gray40")
    #  )
    )
  
  print(p_combined)
  ggsave("A6_transmission_heterogeneity.pdf", p_combined, width = 13, height = 5)
  ggsave("A6_transmission_heterogeneity.png", p_combined, width = 13, height = 5, dpi = 600)
  
  cat("[A6] Done.\n")
  invisible(df_summary)
}

# 5000 individuals x 50 draws = 250,000 ODE runs (~5-10 min)
analysis6_transmission(N_virtual_sub = 5000, N_draws = 50)
library(tidyverse)
library(patchwork)

df_summary <- read_csv("A6_transmission_virtual_population.csv")

df_summary <- df_summary %>%
  mutate(eps_group = cut(epsilon_HLA,
                         breaks = quantile(epsilon_HLA, c(0, 1/3, 2/3, 1)),
                         labels = c("Low", "Medium", "High"),
                         include.lowest = TRUE))

group_colors <- c(
  "Low"    = "#D6604D",
  "Medium" = "#ADD8E6",
  "High"   = "#2166AC"
)

pA <- ggplot(df_summary, aes(x = infectious_med, fill = eps_group)) +
  geom_density(alpha = 0.5, linewidth = 0.3) +
  scale_fill_manual(
    values = group_colors,
    name = expression(epsilon[HLA] ~ "tertile")
  ) +
  labs(
    x = expression("Infectious duration (days," ~ V > 10^4 ~ "copies)"),
    y = "Density"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    legend.position = c(0.8, 0.8),
    panel.grid.minor = element_blank()
  )

pB <- ggplot(df_summary, aes(x = epsilon_HLA, y = tp_med)) +
  geom_point(alpha = 0.1, size = 1, color = "grey40") +
  geom_smooth(method = "loess", color = "#2166AC", linewidth = 1,
              se = TRUE, fill = "#9ECAE1") +
  labs(
    x = expression(epsilon[HLA]),
    y = expression("Transmission potential (" * integral() * log[10] * V ~ dt * ")")
  ) +
  theme_minimal(base_size = 13) +
  theme(panel.grid.minor = element_blank())

p_combined <- pA + pB +
  plot_annotation(tag_levels = "A")

print(p_combined)
ggsave("A6_transmission_heterogeneity.pdf", p_combined, width = 13, height = 5, device = cairo_pdf)
ggsave("A6_transmission_heterogeneity.png", p_combined, width = 13, height = 5, dpi = 600)
##################################################################
##################################################################
##################################################################
##################################################################
##################################################################
##################################################################
# ==============================================================================
# ANALYSIS 7 v4 — Vaccine peptide optimization
#
# FIXES vs v3:
#   FIX (root cause of recurring cap artifact):
#     The saturation boost was applied per-ALLELE, then the union formula
#     multiplied six boosted alleles together. Even a small per-allele boost
#     (e.g. 0.10 → 0.20) produces union = 1 - 0.80^6 = 0.74, pushing the
#     vaccinated population median epsilon to ~1.0 regardless of alpha choice.
#
#     Solution: boost at GENOTYPE level directly.
#       eps_geno_vax = 1 - (1 - eps_geno_nat) * exp(-alpha * coverage_score)
#     where coverage_score = mean number of vaccine peptides binding each of the
#     person's 6 allele slots (range 0–K_peptides).
#     This keeps vaccinated epsilon within the range the clearance_fn was
#     calibrated on, makes the boost scientifically interpretable (coverage of
#     YOUR specific alleles), and avoids union-formula amplification.
#
#   ALSO CHANGED:
#     - Greedy scoring also operates at genotype level for consistency
#     - Clearance function now reports the natural population coverage fraction
#       as a check after every run
#     - alpha default lowered to 0.15 (each fully-covered person gets ~14%
#       reduction in (1-eps), not 26%) — easily tunable
# ==============================================================================

analysis7_vaccine_optimization_v4 <- function(
    K_peptides     = 15,
    alpha          = 0.15,    # genotype-level saturation rate
                              # eps_geno_vax = 1-(1-eps_geno)*exp(-alpha*coverage)
                              # coverage = mean peptides/allele-slot (0..K_peptides)
                              # alpha=0.15 fully covered -> ~14% reduction in (1-eps)
                              # alpha=0.50 fully covered -> ~39% reduction in (1-eps)
    N_virtual_sub  = 5000,
    N_post_draws   = 500,
    seed           = 42
) {
  cat("[A7v4] Vaccine peptide optimization — v4 (genotype-level boost)\n")
  set.seed(seed)

  # Genotype-level saturation boost
  # eps_geno: current genotype epsilon (scalar or vector)
  # alpha:    rate parameter
  # coverage: mean number of vaccine peptides per allele slot (0..K_peptides)
  boost_geno <- function(eps_geno, alpha_rate, coverage) {
    1 - (1 - eps_geno) * exp(-alpha_rate * coverage)
  }

  # ============================================================
  # STEP 1: Binding matrix
  # ============================================================
  binding_matrix <- dat %>%
    mutate(binds = binding_affinity <= 500) %>%
    select(peptide, allele, binds) %>%
    pivot_wider(names_from = allele, values_from = binds, values_fill = FALSE)

  peptide_names <- binding_matrix$peptide
  allele_names  <- colnames(binding_matrix)[-1]
  B             <- as.matrix(binding_matrix[, -1])
  rownames(B)   <- peptide_names
  cat(sprintf("[A7v4] Binding matrix: %d peptides x %d alleles\n", nrow(B), ncol(B)))

  # ============================================================
  # STEP 2: Per-allele profile
  # ============================================================
  allele_profile <- eps_with_freq %>%
    filter(!is.na(freq), freq > 0) %>%
    select(allele, allele_star, epsilon_a, freq)

  common_alleles <- intersect(allele_names, allele_profile$allele)
  cat(sprintf("[A7v4] %d alleles matched\n", length(common_alleles)))
  if (length(common_alleles) == 0) stop("No alleles matched.")

  B_sub    <- B[, common_alleles, drop = FALSE]
  freq_vec <- setNames(allele_profile$freq[match(common_alleles, allele_profile$allele)],
                       common_alleles)
  eps_vec  <- setNames(allele_profile$epsilon_a[match(common_alleles, allele_profile$allele)],
                       common_alleles)
  nguyen_to_star_map <- setNames(
    allele_profile$allele_star[match(common_alleles, allele_profile$allele)],
    common_alleles
  )

  # ============================================================
  # STEP 3: Clearance function — grid always covers 0.001–0.99
  # ============================================================
  eps_grid_fine <- seq(0.001, 0.99, by = 0.01)
  cap           <- 0.99

  cat(sprintf("[A7v4] Building clearance_fn from %d posterior draws...\n", N_post_draws))
  post_idx      <- sample(length(beta_draws), N_post_draws)
  clearance_mat <- matrix(NA_real_, nrow = N_post_draws, ncol = length(eps_grid_fine))

  for (d in seq_len(N_post_draws)) {
    idx <- post_idx[d]
    for (i in seq_along(eps_grid_fine)) {
      sim <- tryCatch(
        run_one(eps_grid_fine[i],
                beta_draws[idx], pi_draws[idx],
                delta_max_draws[idx], tau_imm_draws[idx]),
        error = function(e) NULL
      )
      clearance_mat[d, i] <- if (!is.null(sim)) sim$metrics$clearance_time[1] else NA_real_
    }
    if (d %% 10 == 0) cat(sprintf("  ... draw %d/%d\n", d, N_post_draws))
  }

  cl_med <- apply(clearance_mat, 2, median,   na.rm = TRUE)
  cl_lo  <- apply(clearance_mat, 2, quantile, 0.025, na.rm = TRUE)
  cl_hi  <- apply(clearance_mat, 2, quantile, 0.975, na.rm = TRUE)

  clearance_fn    <- splinefun(eps_grid_fine, cl_med, method = "monoH.FC")
  clearance_fn_lo <- splinefun(eps_grid_fine, cl_lo,  method = "monoH.FC")
  clearance_fn_hi <- splinefun(eps_grid_fine, cl_hi,  method = "monoH.FC")

  # Sanity check
  test_eps <- c(0.1, 0.3, 0.5, 0.7, 0.9)
  cat("\n[A7v4] Clearance sanity (should decrease):\n")
  cat(paste(sprintf("  eps=%.1f -> %.2f days", test_eps, clearance_fn(test_eps)),
            collapse = "\n"), "\n")

  # Where does the natural population sit? How much of the grid do we need?
  eps_nat_p50 <- median(virtual_eps$epsilon_HLA_union, na.rm = TRUE)
  eps_nat_p99 <- quantile(virtual_eps$epsilon_HLA_union, 0.99, na.rm = TRUE)

  # Project vaccinated population range using genotype-level boost
  # Worst case: fully covered person at p99 natural epsilon
  eps_vax_max_expected <- boost_geno(eps_nat_p99, alpha, K_peptides)
  cat(sprintf("\n[A7v4] Natural pop: median=%.3f, p99=%.3f\n", eps_nat_p50, eps_nat_p99))
  cat(sprintf("[A7v4] Projected max vaccinated epsilon: %.3f (cap=%.2f) -- should be << 0.99\n\n",
              eps_vax_max_expected, cap))

  if (eps_vax_max_expected > 0.90) {
    warning(sprintf(
      "Projected max vaccinated epsilon = %.3f > 0.90. Consider reducing alpha.\n",
      eps_vax_max_expected
    ))
  }

  # ============================================================
  # STEP 4: Virtual population with natural genotype epsilon
  # ============================================================
  # virtual_eps has columns: id, epsilon_HLA_union, epsilon_HLA_mean
  # virtual_long has columns: id, locus_copy, allele_star, epsilon_a

  # Build per-person allele-slot coverage table for the subsample
  vp_ids_sub <- sample(unique(virtual_eps$id), N_virtual_sub)

  # For each person in subsample: which allele_star slots do they carry?
  vp_allele_slots <- virtual_long %>%
    filter(id %in% vp_ids_sub) %>%
    select(id, allele_star) %>%
    # Map allele_star back to common_alleles (Nguyen) name for B_sub lookup
    left_join(
      allele_profile %>% select(allele_star, allele),
      by = "allele_star"
    ) %>%
    mutate(in_common = allele %in% common_alleles)

  # Natural genotype epsilon for subsample
  vp_natural_eps <- virtual_eps %>%
    filter(id %in% vp_ids_sub) %>%
    select(id, eps_geno_nat = epsilon_HLA_union)

  # ============================================================
  # STEP 5: Greedy peptide selection — genotype-level coverage score
  #
  # coverage_score(person, peptide_set) =
  #   mean number of peptides from set that bind any of person's 6 allele slots
  # ============================================================
  selected_peptides    <- character(0)
  selection_log        <- list()
  vax_count_per_allele <- setNames(rep(0L, length(common_alleles)), common_alleles)

  # Running coverage count per person per allele slot
  vp_slot_counts <- vp_allele_slots %>%
    filter(in_common) %>%
    mutate(n_vax = 0L)

  # Precompute: natural clearance for subsample
  cl_nat_sub <- vp_natural_eps %>%
    mutate(cl = clearance_fn(pmin(eps_geno_nat, cap))) %>%
    pull(cl)

  for (k in seq_len(K_peptides)) {
    cat(sprintf("  [greedy] Selecting peptide %d/%d...\n", k, K_peptides))

    # Current coverage score per person (mean peptides per allele slot)
    coverage_current <- vp_slot_counts %>%
      group_by(id) %>%
      summarise(coverage = mean(n_vax), .groups = "drop")

    eps_current <- vp_natural_eps %>%
      left_join(coverage_current, by = "id") %>%
      mutate(
        coverage = ifelse(is.na(coverage), 0, coverage),
        eps_geno = boost_geno(eps_geno_nat, alpha, coverage)
      )
    cl_current <- clearance_fn(pmin(eps_current$eps_geno, cap))

    candidates <- setdiff(peptide_names, selected_peptides)
    scores     <- numeric(length(candidates))

    for (j in seq_along(candidates)) {
      pep     <- candidates[j]
      binds_j <- B_sub[pep, ] == TRUE
      bound_nguyen <- common_alleles[binds_j]
      bound_star   <- nguyen_to_star_map[bound_nguyen]
      bound_star   <- bound_star[!is.na(bound_star)]
      if (length(bound_star) == 0L) { scores[j] <- 0; next }

      # For each person in subsample, does this peptide hit any of their slots?
      boosted_coverage <- vp_slot_counts %>%
        mutate(n_vax_trial = ifelse(allele_star %in% bound_star, n_vax + 1L, n_vax)) %>%
        group_by(id) %>%
        summarise(coverage = mean(n_vax_trial), .groups = "drop")

      eps_boosted <- vp_natural_eps %>%
        left_join(boosted_coverage, by = "id") %>%
        mutate(
          coverage = ifelse(is.na(coverage), 0, coverage),
          eps_geno = boost_geno(eps_geno_nat, alpha, coverage)
        )
      cl_boosted <- clearance_fn(pmin(eps_boosted$eps_geno, cap))

      scores[j] <- mean(cl_current - cl_boosted, na.rm = TRUE)
    }

    best_idx   <- which.max(scores)
    best_pep   <- candidates[best_idx]
    best_score <- scores[best_idx]

    # Update slot counts for chosen peptide
    binds_best     <- B_sub[best_pep, ] == TRUE
    bound_star_best <- nguyen_to_star_map[common_alleles[binds_best]]
    bound_star_best <- bound_star_best[!is.na(bound_star_best)]

    vp_slot_counts <- vp_slot_counts %>%
      mutate(n_vax = ifelse(allele_star %in% bound_star_best, n_vax + 1L, n_vax))
    vax_count_per_allele[common_alleles[binds_best]] <-
      vax_count_per_allele[common_alleles[binds_best]] + 1L

    selected_peptides <- c(selected_peptides, best_pep)
    selection_log[[k]] <- tibble(
      rank             = k,
      peptide          = best_pep,
      n_alleles_bound  = sum(binds_best),
      marginal_score   = best_score,
      cumulative_peptides = k
    )
    cat(sprintf("    %s (binds %d alleles, score=%.4f days)\n",
                best_pep, sum(binds_best), best_score))
  }
  selection_df <- bind_rows(selection_log)

  # ============================================================
  # STEP 6: Full virtual population evaluation at genotype level
  # ============================================================
  cat("[A7v4] Evaluating on full virtual population...\n")

  # Per-person allele slot coverage across ALL virtual individuals
  vp_full_slot_counts <- virtual_long %>%
    select(id, allele_star) %>%
    left_join(allele_profile %>% select(allele_star, allele), by = "allele_star") %>%
    mutate(
      in_common = allele %in% common_alleles,
      n_vax     = ifelse(in_common,
                         vax_count_per_allele[allele],
                         0L)
    )

  vp_full_coverage <- vp_full_slot_counts %>%
    group_by(id) %>%
    summarise(coverage_score = mean(n_vax), .groups = "drop")

  virtual_eps_comparison <- virtual_eps %>%
    select(id, eps_natural = epsilon_HLA_union) %>%
    left_join(vp_full_coverage, by = "id") %>%
    mutate(
      coverage_score = ifelse(is.na(coverage_score), 0, coverage_score),
      eps_vax        = boost_geno(eps_natural, alpha, coverage_score),
      clearance_natural = clearance_fn(pmin(eps_natural, cap)),
      clearance_vax     = clearance_fn(pmin(eps_vax,     cap)),
      clearance_nat_lo  = clearance_fn_lo(pmin(eps_natural, cap)),
      clearance_nat_hi  = clearance_fn_hi(pmin(eps_natural, cap)),
      clearance_vax_lo  = clearance_fn_lo(pmin(eps_vax,     cap)),
      clearance_vax_hi  = clearance_fn_hi(pmin(eps_vax,     cap)),
      clearance_reduction = clearance_natural - clearance_vax
    )

  # ============================================================
  # STEP 7: Summary statistics with cap audit
  # ============================================================
  pct_nat_at_cap <- mean(virtual_eps_comparison$eps_natural >= 0.95, na.rm = TRUE)
  pct_vax_at_cap <- mean(virtual_eps_comparison$eps_vax     >= 0.95, na.rm = TRUE)

  summary_stats <- virtual_eps_comparison %>%
    summarise(
      mean_eps_natural        = mean(eps_natural,         na.rm = TRUE),
      mean_eps_vax            = mean(eps_vax,             na.rm = TRUE),
      mean_clearance_natural  = mean(clearance_natural,   na.rm = TRUE),
      mean_clearance_vax      = mean(clearance_vax,       na.rm = TRUE),
      mean_reduction          = mean(clearance_reduction,  na.rm = TRUE),
      median_reduction        = median(clearance_reduction, na.rm = TRUE),
      sd_clearance_natural    = sd(clearance_natural,     na.rm = TRUE),
      sd_clearance_vax        = sd(clearance_vax,         na.rm = TRUE),
      variance_reduction_pct  = 100 * (1 - var(clearance_vax,      na.rm = TRUE) /
                                             var(clearance_natural,  na.rm = TRUE)),
      p95_clearance_natural   = quantile(clearance_natural, 0.95, na.rm = TRUE),
      p95_clearance_vax       = quantile(clearance_vax,     0.95, na.rm = TRUE),
      pct_benefiting          = 100 * mean(clearance_reduction > 0.01, na.rm = TRUE),
      pct_zero_benefit        = 100 * mean(clearance_reduction <= 0,   na.rm = TRUE)
    ) %>%
    mutate(
      pct_nat_at_cap = 100 * pct_nat_at_cap,
      pct_vax_at_cap = 100 * pct_vax_at_cap
    )

  cat("\n[A7v4] === RESULTS ===")
  cat(sprintf("\n  Mean eps (natural → vaccinated): %.3f → %.3f",
              summary_stats$mean_eps_natural, summary_stats$mean_eps_vax))
  cat(sprintf("\n  Mean clearance (natural):        %.3f days", summary_stats$mean_clearance_natural))
  cat(sprintf("\n  Mean clearance (vaccinated):     %.3f days", summary_stats$mean_clearance_vax))
  cat(sprintf("\n  Mean reduction:                  %.3f days (%.1f hours)",
              summary_stats$mean_reduction, summary_stats$mean_reduction * 24))
  cat(sprintf("\n  Median reduction:                %.3f days (%.1f hours)",
              summary_stats$median_reduction, summary_stats$median_reduction * 24))
  cat(sprintf("\n  sd_clearance_vax:                %.4f  [target: > 0.10]",
              summary_stats$sd_clearance_vax))
  cat(sprintf("\n  Variance reduction:              %.1f%%  [target: < 80%%]",
              summary_stats$variance_reduction_pct))
  cat(sprintf("\n  %% population benefiting:        %.1f%%",  summary_stats$pct_benefiting))
  cat(sprintf("\n  AUDIT nat at cap (eps>0.95):     %.1f%%  [should be ~0]",
              summary_stats$pct_nat_at_cap))
  cat(sprintf("\n  AUDIT vax at cap (eps>0.95):     %.1f%%  [should be <5%%]",
              summary_stats$pct_vax_at_cap))
  cat(sprintf("\n  95th pctl: %.2f → %.2f days\n",
              summary_stats$p95_clearance_natural, summary_stats$p95_clearance_vax))

  # ============================================================
  # STEP 8: Figures
  # ============================================================

  # --- Panel A: Clearance function ---
  eps_ribbon_df <- tibble(eps = eps_grid_fine, cl_med = cl_med,
                           cl_lo = cl_lo, cl_hi = cl_hi)
  eps_nat_med <- median(virtual_eps_comparison$eps_natural)
  eps_vax_med <- median(virtual_eps_comparison$eps_vax)

  pA <- ggplot(eps_ribbon_df, aes(x = eps)) +
    geom_ribbon(aes(ymin = cl_lo, ymax = cl_hi), fill = "steelblue", alpha = 0.25) +
    geom_line(aes(y = cl_med), color = "steelblue", linewidth = 1) +
    geom_vline(xintercept = eps_nat_med, linetype = "dashed",
               color = "#D6604D", linewidth = 0.8) +
    geom_vline(xintercept = eps_vax_med, linetype = "dashed",
               color = "#2166AC", linewidth = 0.8) +
    annotate("text", x = eps_nat_med + 0.01, y = Inf, vjust = 1.5, hjust = 0,
             size = 3, color = "#D6604D",
             label = sprintf("Natural\nmedian=%.2f", eps_nat_med)) +
    annotate("text", x = eps_vax_med + 0.01, y = Inf, vjust = 1.5, hjust = 0,
             size = 3, color = "#2166AC",
             label = sprintf("Vaccinated\nmedian=%.2f", eps_vax_med)) +
    # Rug: natural (red) and vaccinated (blue) separately
    geom_rug(data = virtual_eps_comparison %>%
               slice_sample(n = 500) %>%
               select(eps = eps_natural),
             aes(x = eps), sides = "b", alpha = 0.05, color = "#D6604D") +
    geom_rug(data = virtual_eps_comparison %>%
               slice_sample(n = 500) %>%
               select(eps = eps_vax),
             aes(x = eps), sides = "t", alpha = 0.05, color = "#2166AC") +
    labs(x = expression(epsilon[HLA]~"(genotype-level)"),
         y = "Clearance time (days)",
         title = "Clearance function with posterior uncertainty")+
       #  subtitle = sprintf(
        #   "Median + 95%% CrI | %d draws | red rug = natural, blue rug = vaccinated",
         #  N_post_draws)) +
    theme_minimal(base_size = 13)

  # --- Panel B: Diminishing returns (genotype-level) ---
  cat("[A7v4] Computing diminishing returns panel...\n")

  vp_running <- virtual_eps %>%
    select(id, eps_geno_nat = epsilon_HLA_union)

  cumulative_effect <- tibble(
    k           = 0,
    mean_cl_med = mean(clearance_fn(pmin(vp_running$eps_geno_nat, cap))),
    mean_cl_lo  = mean(clearance_fn_lo(pmin(vp_running$eps_geno_nat, cap))),
    mean_cl_hi  = mean(clearance_fn_hi(pmin(vp_running$eps_geno_nat, cap)))
  )

  vp_running_slots <- virtual_long %>%
    select(id, allele_star) %>%
    left_join(allele_profile %>% select(allele_star, allele), by = "allele_star") %>%
    mutate(in_common = allele %in% common_alleles, n_vax = 0L)

  for (kk in seq_len(K_peptides)) {
    pep_kk <- selected_peptides[kk]
    binds_kk <- B_sub[pep_kk, ] == TRUE
    bound_star_kk <- nguyen_to_star_map[common_alleles[binds_kk]]
    bound_star_kk <- bound_star_kk[!is.na(bound_star_kk)]

    vp_running_slots <- vp_running_slots %>%
      mutate(n_vax = ifelse(allele_star %in% bound_star_kk, n_vax + 1L, n_vax))

    coverage_kk <- vp_running_slots %>%
      group_by(id) %>%
      summarise(coverage = mean(n_vax), .groups = "drop")

    eps_kk <- vp_running %>%
      left_join(coverage_kk, by = "id") %>%
      mutate(
        coverage = ifelse(is.na(coverage), 0, coverage),
        eps_vax  = boost_geno(eps_geno_nat, alpha, coverage)
      )

    cumulative_effect <- bind_rows(
      cumulative_effect,
      tibble(
        k           = kk,
        mean_cl_med = mean(clearance_fn(pmin(eps_kk$eps_vax, cap))),
        mean_cl_lo  = mean(clearance_fn_lo(pmin(eps_kk$eps_vax, cap))),
        mean_cl_hi  = mean(clearance_fn_hi(pmin(eps_kk$eps_vax, cap)))
      )
    )
    cat(sprintf("  k=%d  mean clearance = %.3f days\n",
                kk, tail(cumulative_effect$mean_cl_med, 1)))
  }

  baseline_cl <- cumulative_effect$mean_cl_med[1]

  pB <- ggplot(cumulative_effect, aes(x = k)) +
    geom_ribbon(aes(ymin = mean_cl_lo, ymax = mean_cl_hi),
                fill = "steelblue", alpha = 0.2) +
    geom_line(aes(y = mean_cl_med), color = "steelblue", linewidth = 1) +
    geom_point(aes(y = mean_cl_med), color = "steelblue", size = 2.5) +
    geom_hline(yintercept = baseline_cl, linetype = "dashed", color = "grey50") +
    annotate("text", x = K_peptides * 0.65, y = baseline_cl + 0.03,
             label = "Natural (no vaccine)", size = 3.5, color = "grey50") +
    labs(x = "Number of vaccine peptides",
         y = "Population mean clearance time (days)",
        title = "Peptide additions vs. Clearance time")+
     #    subtitle = sprintf("Median + 95%% CrI | %d posterior draws", N_post_draws)) +
    scale_x_continuous(breaks = 0:K_peptides) +
    theme_minimal(base_size = 13)

  # --- Panel C: Before/after density ---
  plot_data <- virtual_eps_comparison %>%
    select(id, Natural = clearance_natural, Vaccinated = clearance_vax) %>%
    pivot_longer(-id, names_to = "Condition", values_to = "Clearance")

  pC <- ggplot(plot_data, aes(x = Clearance, fill = Condition)) +
    geom_density(alpha = 0.5, linewidth = 0.3) +
    scale_fill_manual(values = c("Natural" = "#D6604D", "Vaccinated" = "#2166AC")) +
    labs(x = "Predicted clearance time (days)", y = "Density",
         title = "Population clearance: natural vs vaccinated") +
    theme_minimal(base_size = 13) +
    theme(legend.position = c(0.8, 0.8))

  # --- Panel D: Individual benefit distribution ---
  pD <- ggplot(virtual_eps_comparison, aes(x = clearance_reduction)) +
    geom_histogram(aes(y = after_stat(density)), bins = 60,
                   fill = "steelblue", alpha = 0.7) +
    geom_density(color = "darkred", linewidth = 0.8) +
    geom_vline(xintercept = summary_stats$mean_reduction,
               linetype = "solid", color = "darkred", linewidth = 0.8) +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
    annotate("text", x = summary_stats$mean_reduction + 0.01, y = Inf,
             vjust = 1.5, hjust = 0, size = 3.5,
             label = sprintf("Mean = %.3f days", summary_stats$mean_reduction)) +
    labs(x = "Clearance reduction (days; positive = benefit)", y = "Density",
         title = "Vaccine effectiveness distribution at individual level")+
  #       subtitle = sprintf("%.1f%% of virtual population benefit (>0.01 days reduction)",
   #                         summary_stats$pct_benefiting)) +
    theme_minimal(base_size = 13)

  # --- Panel E: Allele benefit ---
  allele_benefit <- tibble(
    allele             = common_alleles,
    epsilon_natural    = eps_vec,
    freq               = freq_vec,
    vax_peptides_bound = vax_count_per_allele[common_alleles]
  ) %>%
    # Allele-level clearance reduction: treat each allele as a solo genotype
    mutate(
      clearance_natural   = clearance_fn(pmin(eps_vec, cap)),
      # For allele benefit: how much does covering this allele K times boost a solo genotype?
      eps_allele_vax      = boost_geno(eps_vec,
                                       alpha,
                                       vax_count_per_allele[common_alleles]),
      clearance_vax       = clearance_fn(pmin(eps_allele_vax, cap)),
      clearance_reduction = clearance_natural - clearance_vax,
      population_impact   = clearance_reduction * freq
    ) %>%
    arrange(desc(population_impact))

  top_benefit <- allele_benefit %>% filter(clearance_reduction > 0) %>% head(30)

  if (nrow(top_benefit) > 0) {
    pE <- ggplot(top_benefit,
                 aes(x = reorder(allele, population_impact),
                     y = clearance_reduction, fill = freq)) +
      geom_col() +
      coord_flip() +
      scale_fill_viridis_c(name = "Allele freq") +
      labs(x = "", y = "Clearance reduction (days)",
           title = "Alleles associated with greatest reduction in viral clearance") +
      theme_minimal(base_size = 11)
  } else {
    pE <- ggplot() +
      annotate("text", x = 0.5, y = 0.5,
               label = "No alleles showed benefit — alpha may be too small") +
      theme_void()
  }

  # ============================================================
  # STEP 9: Combined figure
  # ============================================================
  library(patchwork)
  p_combined <- (pA | pB) / (pC | pD) / pE +
    plot_annotation(
     # title    = "Vaccine peptide optimization for population clearance reduction",
     # subtitle = sprintf(
      #  paste0("%d peptides | alpha=%.2f (genotype saturation) | ",
       #        "eps: %.3f → %.3f | ",
        #       "mean reduction = %.3f days (%.1f hrs) | ",
         #      "median = %.3f days | %.1f%% benefit | ",
          #     "sd_vax = %.3f | var reduced %.0f%%"),
       # K_peptides, alpha,
        #summary_stats$mean_eps_natural, summary_stats$mean_eps_vax,
        #summary_stats$mean_reduction, summary_stats$mean_reduction * 24,
        #summary_stats$median_reduction, summary_stats$pct_benefiting,
        #summary_stats$sd_clearance_vax, summary_stats$variance_reduction_pct
      #),
      tag_levels = "A"
    )

  print(p_combined)
  ggsave("A7v4_vaccine_optimization.pdf", p_combined, width = 16, height = 18)
  ggsave("A7v4_vaccine_optimization.png", p_combined, width = 16, height = 18, dpi = 300)

  write_csv(selection_df,           "A7v4_selected_peptides.csv")
  write_csv(allele_benefit,         "A7v4_allele_benefit.csv")
  write_csv(summary_stats,          "A7v4_summary_stats.csv")
  write_csv(virtual_eps_comparison, "A7v4_population_comparison.csv")
  write_csv(eps_ribbon_df,          "A7v4_clearance_function.csv")

  cat("\n[A7v4] Done.\n")
  invisible(list(selected = selection_df, benefit = allele_benefit,
                 summary  = summary_stats, comparison = virtual_eps_comparison,
                 clearance_fn_data = eps_ribbon_df))
}

# ==============================================================================
# Run
# ==============================================================================
results_a7v4 <- analysis7_vaccine_optimization_v4(
  K_peptides    = 15,
  alpha         = 0.15,   # start here; increase to 0.30 if reduction is too small
  N_virtual_sub = 5000,
  N_post_draws  = 500,
  seed          = 42
)

# ==============================================================================
# Post-run validation
# ==============================================================================
cat("\n=== POST-RUN VALIDATION ===\n")
ss <- results_a7v4$summary

cat(sprintf("mean eps (nat → vax):  %.3f → %.3f  [vax should be < 0.70]\n",
            ss$mean_eps_natural, ss$mean_eps_vax))
cat(sprintf("sd_clearance_vax:      %.4f           [target: > 0.10]\n",
            ss$sd_clearance_vax))
cat(sprintf("variance reduction:    %.1f%%           [target: < 80%%]\n",
            ss$variance_reduction_pct))
cat(sprintf("%% vax at cap (>0.95): %.1f%%           [target: < 5%%]\n",
            ss$pct_vax_at_cap))

if (ss$pct_vax_at_cap > 5) {
  cat(sprintf(
    "\nWARNING: %.1f%% of vaccinated pop at cap — lower alpha (try %.2f)\n",
    ss$pct_vax_at_cap, alpha * 0.5
  ))
} else if (ss$mean_reduction < 0.05) {
  cat(sprintf(
    "\nNOTE: mean reduction only %.3f days — consider raising alpha (try %.2f)\n",
    ss$mean_reduction, alpha * 2
  ))
} else {
  cat("\nOK: results are valid. Cap artifact absent.\n")
}
# ============================================================
# FULL FIGURE GENERATION SCRIPT — A7v4
# Run this entire script to regenerate and save the figure
# ============================================================

library(tidyverse)
library(ggplot2)
library(patchwork)

# ============================================================
# BLOCK 1: Extract saved results
# ============================================================
virtual_eps_comparison <- results_a7v4$comparison
summary_stats          <- results_a7v4$summary
allele_benefit         <- results_a7v4$benefit
eps_ribbon_df          <- results_a7v4$clearance_fn_data

K_peptides <- 15
alpha      <- 0.15
cap        <- 0.99

# Rebuild splines from saved grid
eps_grid_fine <- eps_ribbon_df$eps
cl_med        <- eps_ribbon_df$cl_med
cl_lo         <- eps_ribbon_df$cl_lo
cl_hi         <- eps_ribbon_df$cl_hi

clearance_fn    <- splinefun(eps_grid_fine, cl_med, method = "monoH.FC")
clearance_fn_lo <- splinefun(eps_grid_fine, cl_lo,  method = "monoH.FC")
clearance_fn_hi <- splinefun(eps_grid_fine, cl_hi,  method = "monoH.FC")

boost_geno <- function(eps_geno, alpha_rate, coverage) {
  1 - (1 - eps_geno) * exp(-alpha_rate * coverage)
}

# ============================================================
# BLOCK 2: Reconstruct intermediate objects lost from function scope
# ============================================================
binding_matrix <- dat %>%
  mutate(binds = binding_affinity <= 500) %>%
  select(peptide, allele, binds) %>%
  pivot_wider(names_from = allele, values_from = binds, values_fill = FALSE)

peptide_names <- binding_matrix$peptide
allele_names  <- colnames(binding_matrix)[-1]
B             <- as.matrix(binding_matrix[, -1])
rownames(B)   <- peptide_names

allele_profile <- eps_with_freq %>%
  filter(!is.na(freq), freq > 0) %>%
  select(allele, allele_star, epsilon_a, freq)

common_alleles <- results_a7v4$benefit$allele

B_sub    <- B[, common_alleles, drop = FALSE]
freq_vec <- setNames(allele_profile$freq[match(common_alleles, allele_profile$allele)],
                     common_alleles)
eps_vec  <- setNames(allele_profile$epsilon_a[match(common_alleles, allele_profile$allele)],
                     common_alleles)
nguyen_to_star_map <- setNames(
  allele_profile$allele_star[match(common_alleles, allele_profile$allele)],
  common_alleles
)
vax_count_per_allele <- setNames(
  results_a7v4$benefit$vax_peptides_bound,
  results_a7v4$benefit$allele
)
selected_peptides <- results_a7v4$selected$peptide

cat("Reconstruction complete:\n")
cat(sprintf("  common_alleles: %d\n", length(common_alleles)))
cat(sprintf("  B_sub dims: %d x %d\n", nrow(B_sub), ncol(B_sub)))

# ============================================================
# BLOCK 3: Rebuild cumulative_effect for Panel B
# ============================================================
vp_running <- virtual_eps %>%
  select(id, eps_geno_nat = epsilon_HLA_union)

cumulative_effect <- tibble(
  k           = 0,
  mean_cl_med = mean(clearance_fn(pmin(vp_running$eps_geno_nat, cap))),
  mean_cl_lo  = mean(clearance_fn_lo(pmin(vp_running$eps_geno_nat, cap))),
  mean_cl_hi  = mean(clearance_fn_hi(pmin(vp_running$eps_geno_nat, cap)))
)

vp_running_slots <- virtual_long %>%
  select(id, allele_star) %>%
  left_join(allele_profile %>% select(allele_star, allele), by = "allele_star") %>%
  mutate(in_common = allele %in% common_alleles, n_vax = 0L)

for (kk in seq_len(K_peptides)) {
  pep_kk        <- selected_peptides[kk]
  binds_kk      <- B_sub[pep_kk, ] == TRUE
  bound_star_kk <- nguyen_to_star_map[common_alleles[binds_kk]]
  bound_star_kk <- bound_star_kk[!is.na(bound_star_kk)]

  vp_running_slots <- vp_running_slots %>%
    mutate(n_vax = ifelse(allele_star %in% bound_star_kk, n_vax + 1L, n_vax))

  coverage_kk <- vp_running_slots %>%
    group_by(id) %>%
    summarise(coverage = mean(n_vax), .groups = "drop")

  eps_kk <- vp_running %>%
    left_join(coverage_kk, by = "id") %>%
    mutate(
      coverage = ifelse(is.na(coverage), 0, coverage),
      eps_vax  = boost_geno(eps_geno_nat, alpha, coverage)
    )

  cumulative_effect <- bind_rows(
    cumulative_effect,
    tibble(
      k           = kk,
      mean_cl_med = mean(clearance_fn(pmin(eps_kk$eps_vax, cap))),
      mean_cl_lo  = mean(clearance_fn_lo(pmin(eps_kk$eps_vax, cap))),
      mean_cl_hi  = mean(clearance_fn_hi(pmin(eps_kk$eps_vax, cap)))
    )
  )
  cat(sprintf("  k=%d  mean clearance = %.3f days\n", kk, tail(cumulative_effect$mean_cl_med, 1)))
}

# ============================================================
# BLOCK 4: Panel A — Clearance function
# ============================================================
eps_nat_med <- median(virtual_eps_comparison$eps_natural)
eps_vax_med <- median(virtual_eps_comparison$eps_vax)

pA <- ggplot(eps_ribbon_df, aes(x = eps)) +
  geom_ribbon(aes(ymin = cl_lo, ymax = cl_hi), fill = "steelblue", alpha = 0.25) +
  geom_line(aes(y = cl_med), color = "steelblue", linewidth = 1) +
  geom_vline(xintercept = eps_nat_med, linetype = "dashed",
             color = "#D6604D", linewidth = 0.8) +
  geom_vline(xintercept = eps_vax_med, linetype = "dashed",
             color = "#2166AC", linewidth = 0.8) +
  annotate("text", x = eps_nat_med + 0.01, y = Inf, vjust = 1.5, hjust = 0,
           size = 3, color = "#D6604D",
           label = sprintf("Natural\nmedian=%.2f", eps_nat_med)) +
  annotate("text", x = eps_vax_med + 0.01, y = Inf, vjust = 1.5, hjust = 0,
           size = 3, color = "#2166AC",
           label = sprintf("Vaccinated\nmedian=%.2f", eps_vax_med)) +
  geom_rug(data = virtual_eps_comparison %>%
             slice_sample(n = 500) %>%
             select(eps = eps_natural),
           aes(x = eps), sides = "b", alpha = 0.05, color = "#D6604D") +
  geom_rug(data = virtual_eps_comparison %>%
             slice_sample(n = 500) %>%
             select(eps = eps_vax),
           aes(x = eps), sides = "t", alpha = 0.05, color = "#2166AC") +
  labs(x = expression(epsilon[HLA]~"(genotype-level)"),
       y = "Clearance time (days)",
       title = "Clearance function with posterior uncertainty") +
  theme_minimal(base_size = 13)

# ============================================================
# BLOCK 5: Panel B — Diminishing returns
# ============================================================
baseline_cl <- cumulative_effect$mean_cl_med[1]

pB <- ggplot(cumulative_effect, aes(x = k)) +
  geom_ribbon(aes(ymin = mean_cl_lo, ymax = mean_cl_hi),
              fill = "steelblue", alpha = 0.2) +
  geom_line(aes(y = mean_cl_med), color = "steelblue", linewidth = 1) +
  geom_point(aes(y = mean_cl_med), color = "steelblue", size = 2.5) +
  geom_hline(yintercept = baseline_cl, linetype = "dashed", color = "grey50") +
  annotate("text", x = K_peptides * 0.65, y = baseline_cl + 0.03,
           label = "Natural (no vaccine)", size = 3.5, color = "grey50") +
  labs(x = "Number of vaccine peptides",
       y = "Population mean clearance time (days)",
       title = "Peptide additions vs. Clearance time") +
  scale_x_continuous(breaks = 0:K_peptides) +
  theme_minimal(base_size = 13)

# ============================================================
# BLOCK 6: Panel C — Before/after density
# ============================================================
plot_data <- virtual_eps_comparison %>%
  select(id, Natural = clearance_natural, Vaccinated = clearance_vax) %>%
  pivot_longer(-id, names_to = "Condition", values_to = "Clearance")

pC <- ggplot(plot_data, aes(x = Clearance, fill = Condition)) +
  geom_density(alpha = 0.5, linewidth = 0.3) +
  scale_fill_manual(values = c("Natural" = "#D6604D", "Vaccinated" = "#2166AC")) +
  labs(x = "Predicted clearance time (days)", y = "Density",
       title = "Population clearance: natural vs. vaccinated") +
  theme_minimal(base_size = 13) +
  theme(legend.position = c(0.8, 0.8))

# ============================================================
# BLOCK 7: Panel D — Individual benefit distribution
# ============================================================
pD <- ggplot(virtual_eps_comparison, aes(x = clearance_reduction)) +
  geom_histogram(aes(y = after_stat(density)), bins = 60,
                 fill = "steelblue", alpha = 0.7) +
  geom_density(color = "darkred", linewidth = 0.8) +
  geom_vline(xintercept = summary_stats$mean_reduction,
             linetype = "solid", color = "darkred", linewidth = 0.8) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  annotate("text", x = summary_stats$mean_reduction + 0.01, y = Inf,
           vjust = 1.5, hjust = 0, size = 3.5,
           label = sprintf("Mean = %.3f days", summary_stats$mean_reduction)) +
  labs(x = "Clearance reduction (days; positive = benefit)", y = "Density",
       title = "Vaccine effectiveness distribution at individual level") +
  theme_minimal(base_size = 13)

# ============================================================
# BLOCK 8: Panel E — Allele benefit
# ============================================================
top_benefit <- allele_benefit %>% filter(clearance_reduction > 0) %>% head(30)

if (nrow(top_benefit) > 0) {
  pE <- ggplot(top_benefit,
               aes(x = reorder(allele, population_impact),
                   y = clearance_reduction, fill = freq)) +
    geom_col() +
    coord_flip() +
    scale_fill_viridis_c(name = "Allele freq") +
    labs(x = "", y = "Clearance reduction (days)",
         title = "Alleles associated with greatest reduction in viral clearance") +
    theme_minimal(base_size = 11)
} else {
  pE <- ggplot() +
    annotate("text", x = 0.5, y = 0.5,
             label = "No alleles showed benefit — alpha may be too small") +
    theme_void()
}

# ============================================================
# BLOCK 9: Combine and save
# ============================================================
p_combined <- (pA | pB) / (pC | pD) / pE +
  plot_annotation(tag_levels = "A")

print(p_combined)
ggsave("A7v4_vaccine_optimization.pdf", p_combined, width = 16, height = 18)
ggsave("A7v4_vaccine_optimization.png", p_combined, width = 16, height = 18, dpi = 300)

cat("\nDone. Files saved:\n")
cat("  A7v4_vaccine_optimization.pdf\n")
cat("  A7v4_vaccine_optimization.png\n")