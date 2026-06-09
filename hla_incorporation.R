# ==============================================================================
# COMPLETE PIPELINE: HLA Presentation Breadth -> Viral Kinetics
# Using Nguyen et al. binding data + Ke et al. fitted TIVEA parameters
# With full posterior uncertainty propagation
# ==============================================================================

# ==============================================================================
# STEP 1 — Load and validate Nguyen et al. binding data
# ==============================================================================

library(readxl)
library(dplyr)
library(stringr)
library(janitor)
library(purrr)
library(tidyr)

infile <- "jvi.00510-20-sd003.xls"

sheets <- readxl::excel_sheets(infile)
print(sheets)

raw <- readxl::read_excel(infile, sheet = 1, skip = 1)
raw <- janitor::clean_names(raw)
print(dplyr::glimpse(raw))

required <- c("peptide", "allele", "binding_affinity")
missing <- setdiff(required, names(raw))
if (length(missing) > 0) {
  stop("Missing required columns: ", paste(missing, collapse = ", "))
}

qc_missing <- raw |>
  summarise(
    n = n(),
    n_peptide_na = sum(is.na(peptide)),
    n_allele_na = sum(is.na(allele)),
    n_aff_na = sum(is.na(binding_affinity))
  )
print(qc_missing)

raw2 <- raw |>
  mutate(
    peptide = as.character(peptide),
    allele = as.character(allele),
    binding_affinity = as.numeric(binding_affinity)
  )

n_peptides <- raw2 |> distinct(peptide) |> nrow()
n_alleles  <- raw2 |> distinct(allele)  |> nrow()
cat("Unique peptides:", n_peptides, "\n")
cat("Unique alleles:", n_alleles, "\n")

aff_summary <- raw2 |>
  summarise(
    min_aff = min(binding_affinity, na.rm = TRUE),
    p01_aff = quantile(binding_affinity, 0.01, na.rm = TRUE),
    med_aff = median(binding_affinity, na.rm = TRUE),
    p99_aff = quantile(binding_affinity, 0.99, na.rm = TRUE),
    max_aff = max(binding_affinity, na.rm = TRUE)
  )
print(aff_summary)
cat("Peptides  8-12 mers:", nrow(raw2), "\n")

dat <- raw2 |> filter(!is.na(peptide), !is.na(allele), !is.na(binding_affinity))
dat <- dat %>%
  filter(nchar(peptide) >= 8, nchar(peptide) <= 11)

cat("Peptides after filtering to 8-11 mers:", nrow(dat), "\n")
# ==============================================================================
# STEP 2 — Compute epsilon_a per allele
# ==============================================================================

thr_binder <- 500
thr_strong <- 50

peptide_universe <- dat |> distinct(peptide)
N_peptides <- nrow(peptide_universe)

allele_eps <- dat |>
  mutate(
    is_binder = binding_affinity <= thr_binder,
    is_strong = binding_affinity <= thr_strong
  ) |>
  group_by(allele) |>
  summarise(
    n_pairs = n(),
    n_peptides_any = n_distinct(peptide),
    n_binder_peptides = n_distinct(peptide[is_binder]),
    n_strong_peptides  = n_distinct(peptide[is_strong]),
    epsilon_a = n_binder_peptides / N_peptides,
    epsilon_strong_a = n_strong_peptides / N_peptides,
    .groups = "drop"
  ) |>
  arrange(desc(epsilon_a), desc(epsilon_strong_a))

print(allele_eps, n = 20)
write.csv(allele_eps, "epsilon_per_allele.csv", row.names = FALSE)

# ==============================================================================
# STEP 3 — AFND frequencies weighted to Ke et al. cohort
# ==============================================================================

library(readr)

afnd_url <- "https://raw.githubusercontent.com/slowkow/allelefrequencies/master/afnd.tsv"
afnd <- readr::read_tsv(afnd_url, show_col_types = FALSE)

afnd_us <- afnd %>%
  filter(
    group == "hla",
    gene %in% c("A", "B", "C"),
    str_detect(population, regex("USA|United States", ignore_case = TRUE))
  ) %>%
  mutate(
    freq = as.numeric(alleles_over_2n),
    n = as.numeric(n)
  ) %>%
  filter(!is.na(freq), freq > 0)

afnd_us %>% count(population, sort = TRUE) %>% print(n = 20)

# Harmonize Nguyen allele names
nguyen_to_star <- function(x) {
  x <- as.character(x)
  x <- str_replace(x, "^(HLA-[A-Z]+)(\\d{2}:\\d{2})$", "\\1*\\2")
  x
}

allele_eps2 <- allele_eps |>
  mutate(allele_star = nguyen_to_star(allele))

# Ke et al. cohort demographics (n=60)
# White 46 (76.7%), Black 6 (10%), Asian 2 (3.3%), Other 6 (10%)
# Hispanic 10 (16.7%), Non-Hispanic 50 (83.3%)
# "Other" redistributed proportionally
us_pops <- tribble(
  ~population,                                      ~weight,
  "USA NMDP European Caucasian",                     0.67,
  "USA NMDP African American pop 2",                 0.11,
  "USA NMDP Hispanic South or Central American",     0.19,
  "USA Asian pop 2",                                 0.03
)

stopifnot(all(us_pops$population %in% unique(afnd_us$population)))

afnd_us_mixed <- afnd_us %>%
  inner_join(us_pops, by = "population") %>%
  mutate(freq = as.numeric(alleles_over_2n)) %>%
  filter(!is.na(freq)) %>%
  group_by(gene, allele) %>%
  summarise(
    freq = weighted.mean(freq, w = weight * n, na.rm = TRUE),
    .groups = "drop"
  )

afnd_us_mixed <- afnd_us_mixed %>%
  mutate(allele_star = paste0("HLA-", allele))

eps_with_freq <- allele_eps2 %>%
  left_join(
    afnd_us_mixed %>% select(allele_star, freq),
    by = "allele_star"
  )

coverage <- eps_with_freq %>%
  summarise(
    n_alleles_total = n(),
    n_with_freq = sum(!is.na(freq)),
    pct_covered = round(100 * n_with_freq / n_alleles_total, 1),
    sum_freq_covered = sum(freq, na.rm = TRUE)
  )
print(coverage)

readr::write_csv(eps_with_freq, "epsilon_per_allele_with_freq.csv")

# ==============================================================================
# STEP 4 — Genotype-level epsilon_HLA (example)
# ==============================================================================

allele_lookup <- allele_eps2 |>
  select(allele_star, epsilon_a) |>
  distinct()

example_genotypes <- tibble::tibble(
  id = c("p1", "p2"),
  A1 = c("HLA-A*02:01", "HLA-A*24:02"),
  A2 = c("HLA-A*11:01", "HLA-A*02:01"),
  B1 = c("HLA-B*07:02", "HLA-B*08:01"),
  B2 = c("HLA-B*15:01", "HLA-B*15:01"),
  C1 = c("HLA-C*07:02", "HLA-C*07:02"),
  C2 = c("HLA-C*04:01", "HLA-C*05:01")
)

long_gt <- example_genotypes |>
  tidyr::pivot_longer(cols = -id, names_to = "locus_copy", values_to = "allele_star") |>
  left_join(allele_lookup, by = "allele_star")

long_gt2 <- long_gt |>
  mutate(epsilon_a = ifelse(is.na(epsilon_a), 0, epsilon_a))

epsilon_genotype <- long_gt2 |>
  group_by(id) |>
  summarise(
    n_alleles = n(),
    epsilon_HLA_union = 1 - prod(1 - epsilon_a),
    epsilon_HLA_mean = mean(epsilon_a),
    .groups = "drop"
  )

print(epsilon_genotype)
write.csv(epsilon_genotype, "epsilon_per_genotype.csv", row.names = FALSE)

# ==============================================================================
# STEP 5 — Virtual population simulation (Ke et al. demographics)
# ==============================================================================

library(ggplot2)

freq_by_locus <- eps_with_freq %>%
  filter(!is.na(freq), freq > 0) %>%
  mutate(locus = str_extract(allele_star, "HLA-[ABC]")) %>%
  group_by(locus) %>%
  mutate(freq_norm = freq / sum(freq)) %>%
  ungroup()

freq_by_locus %>% group_by(locus) %>%
  summarise(n_alleles = n(), sum_freq = sum(freq_norm)) %>%
  print()

sample_locus_alleles <- function(locus_name, n_draws, freq_data) {
  sub <- freq_data %>% filter(locus == locus_name)
  sample(sub$allele_star, size = n_draws, replace = TRUE, prob = sub$freq_norm)
}

set.seed(42)
N_virtual <- 5000

virtual_gt <- tibble(
  id = sprintf("v%05d", 1:N_virtual),
  A1 = sample_locus_alleles("HLA-A", N_virtual, freq_by_locus),
  A2 = sample_locus_alleles("HLA-A", N_virtual, freq_by_locus),
  B1 = sample_locus_alleles("HLA-B", N_virtual, freq_by_locus),
  B2 = sample_locus_alleles("HLA-B", N_virtual, freq_by_locus),
  C1 = sample_locus_alleles("HLA-C", N_virtual, freq_by_locus),
  C2 = sample_locus_alleles("HLA-C", N_virtual, freq_by_locus)
)

allele_lookup <- freq_by_locus %>%
  select(allele_star, epsilon_a) %>%
  distinct()

virtual_long <- virtual_gt %>%
  pivot_longer(cols = -id, names_to = "locus_copy", values_to = "allele_star") %>%
  left_join(allele_lookup, by = "allele_star") %>%
  mutate(epsilon_a = ifelse(is.na(epsilon_a), 0, epsilon_a))

virtual_eps <- virtual_long %>%
  group_by(id) %>%
  summarise(
    epsilon_HLA_union = 1 - prod(1 - epsilon_a),
    epsilon_HLA_mean  = mean(epsilon_a),
    .groups = "drop"
  )

summary(virtual_eps$epsilon_HLA_union)

quantiles_union <- quantile(virtual_eps$epsilon_HLA_union,
                            probs = c(0.05, 0.25, 0.50, 0.75, 0.95))
cat("\nEpsilon_HLA (union) percentiles:\n")
print(round(quantiles_union, 4))

p1 <- ggplot(virtual_eps, aes(x = epsilon_HLA_union)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50,
                 fill = "steelblue", alpha = 0.7) +
  geom_density(color = "darkred", linewidth = 0.8) +
  geom_vline(xintercept = quantiles_union, linetype = "dashed", color = "gray40") +
  labs(x = expression(epsilon[HLA]~" (union formula)"),
       y = "Density"
#       title = "Distribution of HLA-dependent CTL presentation breadth"
)
print(p1)
ggsave("epsilon_HLA_distribution.pdf", p1, width = 7, height = 5)
ggsave("epsilon_HLA_distribution.png", p1, 
       width = 7, height = 5, 
       dpi = 300,        # 300 DPI for print quality (use 600 for publication)
       units = "in")     # inches (can also be "cm" or "mm")
ggsave("epsilon_HLA_distribution.eps", p1, 
       width = 7, height = 5, 
       device = cairo_ps,   # better font/vector handling than default
       units = "in")
write.csv(virtual_eps, "virtual_population_epsilon.csv", row.names = FALSE)

# ==============================================================================
# STEP 6 — ODE counterfactual simulations WITH POSTERIOR UNCERTAINTY
# Using fitted TIVEA parameters from Ke et al. Stan model
# ==============================================================================

library(deSolve)
library(posterior)

# ---- 6.1 Load fitted posteriors ----
fit <- readRDS("bayesian_tivea_V0fixed_stage3.rds")

# Extract full posterior draws (natural scale)
beta_draws      <- as.numeric(fit$draws("beta_pop_mean", format = "matrix"))
pi_draws        <- as.numeric(fit$draws("pi_pop_mean", format = "matrix"))
delta_max_draws <- as.numeric(fit$draws("delta_max_pop_mean", format = "matrix"))
tau_imm_draws   <- as.numeric(fit$draws("tau_imm_pop_mean", format = "matrix"))

# Population medians for point-estimate runs
beta_med      <- median(beta_draws)
pi_med        <- median(pi_draws)
delta_max_med <- median(delta_max_draws)
tau_imm_med   <- median(tau_imm_draws)

cat("\nFitted parameters (population posterior medians):\n")
cat(sprintf("  beta      = %.3e\n", beta_med))
cat(sprintf("  pi        = %.3f\n", pi_med))
cat(sprintf("  delta_max = %.3f\n", delta_max_med))
cat(sprintf("  tau_imm   = %.3f days\n", tau_imm_med))

# Also extract individual-level posteriors
ind_params <- data.frame(
  subject = integer(), parameter = character(), median = numeric(),
  q2.5 = numeric(), q97.5 = numeric(), stringsAsFactors = FALSE
)
N_subj <- 21
for (j in seq_len(N_subj)) {
  for (k in 1:4) {
    var_name <- paste0("theta_ind[", j, ",", k, "]")
    draws_jk <- as.numeric(fit$draws(var_name, format = "matrix"))
    ind_params <- rbind(ind_params, data.frame(
      subject   = j,
      parameter = c("beta", "pi", "delta_max", "tau_imm")[k],
      median    = median(draws_jk),
      q2.5      = quantile(draws_jk, 0.025),
      q97.5     = quantile(draws_jk, 0.975)
    ))
  }
}
cat("\nIndividual-level posteriors extracted for", N_subj, "patients\n")

# ---- 6.2 ODE function (matches Stan TIVEA model exactly) ----
tivea_ode <- function(t, state, parms) {
  with(as.list(c(state, parms)), {
    Tc <- max(state[1], 0)
    E1 <- max(state[2], 0)
    E2 <- max(state[3], 0)
    Ic <- max(state[4], 0)
    Vv <- max(state[5], 1e-10)
    
    H_imm     <- delta_max_eff / (1 + exp(-k_hill * (t - tau_imm_eff)))
    infection <- beta * Tc * Vv
    
    dT  <- -infection
    dE1 <-  infection - kE * E1
    dE2 <-  kE * E1   - kE * E2
    dI  <-  kE * E2   - delta_I * Ic - H_imm * Ic
    dV  <-  pi_v * Ic - c_v * Vv
    
    list(c(dT, dE1, dE2, dI, dV))
  })
}
# Fixed constants (matching Stan model)
kE_fixed <- 1.884
delta_I  <- 1.0
c_v      <- 10.0
k_hill   <- 2.0
r_growth <- 2.5
T0       <- 4e7
V0       <- 1.0
times    <- seq(0, 30, by = 0.1)

# ---- 6.3 Helper: run single ODE trajectory ----
run_single_ode <- function(eps_val, beta_val, pi_val, dm_val, ti_val) {
  delta_max_eff <- dm_val * eps_val
  tau_imm_eff   <- min(ti_val / eps_val, 30)
  
  I0   <- (r_growth + c_v) * V0 / pi_val
  E2_0 <- (r_growth + delta_I) * I0 / kE_fixed
  E1_0 <- (r_growth + kE_fixed) * E2_0 / kE_fixed
  
  init <- c(T0, E1_0, E2_0, I0, V0)
  
  parms <- list(
    beta          = beta_val,
    kE            = kE_fixed,
    delta_I       = delta_I,
    pi_v          = pi_val,
    c_v           = c_v,
    k_hill        = k_hill,
    delta_max_eff = delta_max_eff,
    tau_imm_eff   = tau_imm_eff
  )
  
  tryCatch(
    ode(y = init, times = times, func = tivea_ode, parms = parms, method = "lsoda"),
    error = function(e) {
      message("ODE error: ", e$message)
      NULL
    }
  )
}

# ---- 6.4 Posterior uncertainty sweep over epsilon_HLA grid ----
epsilon_grid <- quantiles_union  # 5th, 25th, 50th, 75th, 95th
N_posterior_draws <- 1000

set.seed(123)
draw_idx <- sample(length(beta_draws), N_posterior_draws)

cat(sprintf("\nRunning %d posterior draws x %d epsilon values = %d ODE solves...\n",
            N_posterior_draws, length(epsilon_grid),
            N_posterior_draws * length(epsilon_grid)))
t_start <- proc.time()

results_list <- list()
for (i in seq_along(epsilon_grid)) {
  eps_val <- epsilon_grid[i]
  for (d in seq_along(draw_idx)) {
    idx <- draw_idx[d]
    
    out <- run_single_ode(eps_val, beta_draws[idx], pi_draws[idx],
                          delta_max_draws[idx], tau_imm_draws[idx])
    
    if (!is.null(out) && nrow(out) > 10) {
      df <- as.data.frame(out)
      colnames(df) <- c("time", "T_cell", "E1", "E2", "I_cell", "V")
      df$epsilon_HLA <- eps_val
      df$percentile  <- names(epsilon_grid)[i]
      df$draw        <- d
      results_list[[length(results_list) + 1]] <- df
    }
  }
}

all_results_unc <- bind_rows(results_list)
t_elapsed <- (proc.time() - t_start)["elapsed"]
cat(sprintf("Done in %.1f seconds (%.3f sec/solve)\n",
            t_elapsed, t_elapsed / (N_posterior_draws * length(epsilon_grid))))

# ---- 6.5 Summarise: median + 95% CrI at each time x epsilon ----
ribbon_data <- all_results_unc %>%
  group_by(epsilon_HLA, percentile, time) %>%
  summarise(
    V_med  = median(V),
    V_lo   = quantile(V, 0.025),
    V_hi   = quantile(V, 0.975),
    .groups = "drop"
  ) %>%
  mutate(
    log10V_med = log10(V_med + 1),
    log10V_lo  = log10(V_lo + 1),
    log10V_hi  = log10(V_hi + 1)
  )

# ---- 6.6 REVISED: Extract metrics focused on decline phase ----
metrics_unc <- all_results_unc %>%
  group_by(epsilon_HLA, percentile, draw) %>%
  summarise(
    # Peak metrics (keep for reference, but expect small HLA effect)
    peak_V       = max(V, na.rm = TRUE),
    log10_peak_V = log10(max(V, na.rm = TRUE) + 1),
    time_to_peak = time[which.max(V)],
    
    # CLEARANCE: time V drops below LOD after peak
    clearance_time = {
      peak_idx  <- which.max(V)
      post_peak <- which(V[peak_idx:n()] < 100)[1]
      if (!is.na(post_peak)) time[peak_idx + post_peak - 1] else NA_real_
    },
    
    # DURATION OF SHEDDING: total days above LOD
    duration_detectable = sum(V > 100) * 0.1,
    
    # AUC: total viral exposure (trapezoid rule)
    AUC_V     = sum(0.5 * (V[-n()] + V[-1]) * diff(time)),
    log10_AUC = log10(AUC_V + 1),
    
    # POST-PEAK DECAY RATE: slope of log10(V) from peak to clearance
    decay_rate = {
      peak_idx <- which.max(V)
      # Use the window from peak to V < 1000 (or end)
      post <- which(V[peak_idx:n()] < 1000)[1]
      if (!is.na(post) && post > 2) {
        end_idx <- peak_idx + post - 1
        t_window <- time[peak_idx:end_idx]
        v_window <- log10(V[peak_idx:end_idx] + 1)
        if (length(t_window) > 2) {
          coef(lm(v_window ~ t_window))[2]  # slope (negative = clearing)
        } else NA_real_
      } else NA_real_
    },
    
    .groups = "drop"
  )

# ---- Summarise across posterior draws ----
metrics_summary <- metrics_unc %>%
  group_by(epsilon_HLA, percentile) %>%
  summarise(
    across(
      c(log10_peak_V, clearance_time, duration_detectable, log10_AUC, decay_rate),
      list(
        med = ~median(.x, na.rm = TRUE),
        lo  = ~quantile(.x, 0.025, na.rm = TRUE),
        hi  = ~quantile(.x, 0.975, na.rm = TRUE)
      ),
      .names = "{.col}_{.fn}"
    ),
    .groups = "drop"
  )

cat("\n===== REVISED METRICS (median [95% CrI]) =====\n")
print(metrics_summary %>%
        mutate(across(where(is.numeric), ~round(., 3))),
      n = 10)

# ---- Separation posteriors for ALL metrics ----
sep_all <- metrics_unc %>%
  select(percentile, draw, log10_peak_V, clearance_time,
         duration_detectable, log10_AUC, decay_rate) %>%
  pivot_longer(cols = c(log10_peak_V, clearance_time,
                        duration_detectable, log10_AUC, decay_rate),
               names_to = "metric", values_to = "value") %>%
  pivot_wider(names_from = percentile, values_from = value) %>%
  mutate(
    delta = `5%` - `95%`  # positive = worse outcome for low-epsilon genotype
  )

# Summary per metric
sep_summary <- sep_all %>%
  group_by(metric) %>%
  summarise(
    median_delta   = median(delta, na.rm = TRUE),
    lo_delta       = quantile(delta, 0.025, na.rm = TRUE),
    hi_delta       = quantile(delta, 0.975, na.rm = TRUE),
    prob_positive  = mean(delta > 0, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(desc(abs(median_delta)))

cat("\n===== HLA EFFECT SIZE BY METRIC =====\n")
cat("delta = 5th percentile - 95th percentile genotype\n")
cat("Positive = worse outcome for low-epsilon (vulnerable) genotype\n\n")
print(sep_summary %>% mutate(across(where(is.numeric), ~round(., 3))))

# ---- Publication figure: multi-metric separation ----
library(patchwork)

metric_labels <- c(
  "log10_peak_V"        = "Peak VL (log10)",
  "clearance_time"      = "Clearance time (days)",
  "duration_detectable" = "Detectable duration (days)",
  "log10_AUC"           = "AUC (log10)",
  "decay_rate"          = "Post-peak decay rate (log10/day)"
)

p_sep_multi <- ggplot(sep_all %>% mutate(metric_label = metric_labels[metric]),
                      aes(x = delta)) +
  geom_histogram(aes(y = after_stat(density)), bins = 40,
                 fill = "steelblue", alpha = 0.7) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  facet_wrap(~metric_label, scales = "free", ncol = 2) +
  labs(
    x = expression(Delta ~ "(5th %ile - 95th %ile genotype)"),
    y = "Posterior density",
    title = "HLA effect across multiple viral kinetic metrics",
    subtitle = "Positive delta = worse outcome for low-epsilon (vulnerable) genotype"
  ) +
  theme_minimal(base_size = 12)

print(p_sep_multi)
ggsave("HLA_effect_all_metrics.pdf", p_sep_multi, width = 10, height = 8, dpi = 300)

# ============================================================================== 
# STEP 6.7 — Publication figures (MULTI-METRIC)
# ============================================================================== 

library(dplyr)
library(tidyr)
library(ggplot2)
library(stringr)
library(readr)

LOD <- 100

# ------------------------------
# 6.7.0 Recompute metrics_unc with decline-phase metrics
# ------------------------------
# Assumes you already have: epsilon_grid (named vector: 5%,25%,50%,75%,95%), draw_idx,
# beta_draws, pi_draws, delta_max_draws, tau_imm_draws, run_single_ode()

metrics_unc_full <- list()

for (i in seq_along(epsilon_grid)) {
  eps_val <- as.numeric(epsilon_grid[i])
  pct_label <- names(epsilon_grid)[i]   # e.g. "5%"

  for (d in seq_along(draw_idx)) {
    idx <- draw_idx[d]                 # posterior draw index

    out <- tryCatch(
      run_single_ode(eps_val, beta_draws[idx], pi_draws[idx], delta_max_draws[idx], tau_imm_draws[idx]),
      error = function(e) NULL
    )
    if (is.null(out) || nrow(out) < 10) next

    t <- out[, 1]
    V <- pmax(out[, 6], 0)
    dt <- median(diff(t))

    peak_idx <- which.max(V)
    peak_V <- V[peak_idx]
    log10_peak_V <- log10(peak_V + 1)

    # clearance: first time AFTER peak where V < LOD
    post_clear <- which(V[peak_idx:length(V)] < LOD)[1]
    clearance_time <- if (!is.na(post_clear)) t[peak_idx + post_clear - 1] else NA_real_

    # duration detectable
    duration_detectable <- sum(V > LOD, na.rm = TRUE) * dt

    # AUC (trapezoidal)
    AUC_V <- sum(0.5 * (V[-length(V)] + V[-1]) * diff(t), na.rm = TRUE)
    log10_AUC <- log10(AUC_V + 1)

    # tail AUC (post-peak)
    V_tail <- V[peak_idx:length(V)]
    t_tail <- t[peak_idx:length(t)]
    tail_AUC <- if (length(V_tail) > 2) {
      sum(0.5 * (V_tail[-length(V_tail)] + V_tail[-1]) * diff(t_tail), na.rm = TRUE)
    } else NA_real_
    log10_tail_AUC <- log10(tail_AUC + 1)

    # decay rate: slope of log10(V+1) from peak until V < 1000 (or end)
    post_stop <- which(V[peak_idx:length(V)] < 1000)[1]
    end_idx <- if (!is.na(post_stop)) peak_idx + post_stop - 1 else length(V)
    decay_rate <- NA_real_
    if ((end_idx - peak_idx) >= 3) {
      tw <- t[peak_idx:end_idx]
      vw <- log10(V[peak_idx:end_idx] + 1)
      decay_rate <- coef(lm(vw ~ tw))[2]
    }

    metrics_unc_full[[length(metrics_unc_full) + 1]] <- tibble(
      epsilon_HLA = eps_val,
      percentile = pct_label,
      draw = idx,
      peak_V = peak_V,
      log10_peak_V = log10_peak_V,
      clearance_time = clearance_time,
      duration_detectable = duration_detectable,
      log10_AUC = log10_AUC,
      log10_tail_AUC = log10_tail_AUC,
      decay_rate = decay_rate
    )
  }
}

metrics_unc <- bind_rows(metrics_unc_full)
write_csv(metrics_unc, "counterfactual_metrics_unc_all_metrics.csv")

# ------------------------------
# 6.7.1 Summarize across posterior draws (per epsilon)
# ------------------------------
metrics_summary <- metrics_unc %>%
  group_by(epsilon_HLA, percentile) %>%
  summarise(
    log10_peak_med = median(log10_peak_V, na.rm = TRUE),
    log10_peak_lo  = quantile(log10_peak_V, 0.025, na.rm = TRUE),
    log10_peak_hi  = quantile(log10_peak_V, 0.975, na.rm = TRUE),

    clearance_med = median(clearance_time, na.rm = TRUE),
    clearance_lo  = quantile(clearance_time, 0.025, na.rm = TRUE),
    clearance_hi  = quantile(clearance_time, 0.975, na.rm = TRUE),

    duration_med = median(duration_detectable, na.rm = TRUE),
    duration_lo  = quantile(duration_detectable, 0.025, na.rm = TRUE),
    duration_hi  = quantile(duration_detectable, 0.975, na.rm = TRUE),

    decay_med = median(decay_rate, na.rm = TRUE),
    decay_lo  = quantile(decay_rate, 0.025, na.rm = TRUE),
    decay_hi  = quantile(decay_rate, 0.975, na.rm = TRUE),

    .groups = "drop"
  )

write_csv(metrics_summary, "counterfactual_metrics_summary_all_metrics.csv")

# ------------------------------
# 6.7.2 Figure A: trajectories (KEEP YOUR ORIGINAL p_main CODE)
# ------------------------------
# (leave your p_main block unchanged)

# ------------------------------
# 6.7.3 Figure B: multi-metric vs epsilon_HLA (REPLACES peak-only figure)
# ------------------------------
metrics_long <- metrics_summary %>%
  select(epsilon_HLA,
         log10_peak_med, log10_peak_lo, log10_peak_hi,
         clearance_med, clearance_lo, clearance_hi,
         duration_med, duration_lo, duration_hi,
         decay_med, decay_lo, decay_hi) %>%
  pivot_longer(
    cols = -epsilon_HLA,
    names_to = c("metric", "stat"),
    names_pattern = "(log10_peak|clearance|duration|decay)_(med|lo|hi)",
    values_to = "value"
  ) %>%
  pivot_wider(names_from = stat, values_from = value)

metric_labs <- c(
  log10_peak = "log10(Peak VL)",
  clearance  = "Clearance time (days)",
  duration   = "Duration detectable (days)",
  decay      = "Decay slope (log10/day)"
)

p_metrics_all <- ggplot(metrics_long, aes(x = epsilon_HLA, y = med)) +
  geom_pointrange(aes(ymin = lo, ymax = hi), color = "steelblue", linewidth = 0.8) +
  facet_wrap(~metric, scales = "free_y", ncol = 2,
             labeller = labeller(metric = metric_labs)) +
  theme_minimal(base_size = 13) +
  labs(
    x = expression(epsilon[HLA]~"(genotype-level)"),
    y = NULL,
    title = "Multi-metric effect of HLA presentation breadth",
    subtitle = "Median + 95% CrI across posterior draws (LOD=100)"
  )

print(p_metrics_all)
ggsave("HLA_effect_all_metrics.pdf", p_metrics_all, width = 11, height = 8)

# ------------------------------
# 6.7.4 Figure C: multi-metric separation posteriors (5% vs 95%)
# ------------------------------
# Build a wide table for 5% and 95% only
metrics_5_95 <- metrics_unc %>%
  filter(percentile %in% c("5%", "95%")) %>%
  mutate(pct_key = ifelse(percentile == "5%", "p5", "p95")) %>%
  select(draw, pct_key,
         log10_peak_V, clearance_time, duration_detectable, decay_rate, log10_tail_AUC) %>%
  pivot_wider(names_from = pct_key,
              values_from = c(log10_peak_V, clearance_time, duration_detectable, decay_rate, log10_tail_AUC),
              names_sep = "__")

sep_draws <- metrics_5_95 %>%
  transmute(
    draw,
    delta_log10_peak_V = log10_peak_V__p5 - log10_peak_V__p95,
    delta_clearance_time = clearance_time__p5 - clearance_time__p95,
    delta_duration_detectable = duration_detectable__p5 - duration_detectable__p95,
    # for decay slope (negative): better genotype should be MORE negative;
    # define delta as abs(p95) - abs(p5) so positive means p95 has faster decay magnitude
    delta_decay_mag = abs(decay_rate__p95) - abs(decay_rate__p5),
    delta_log10_tail_AUC = log10_tail_AUC__p5 - log10_tail_AUC__p95
  )

sep_long <- sep_draws %>%
  pivot_longer(-draw, names_to = "metric", values_to = "delta")

sep_summary <- sep_long %>%
  group_by(metric) %>%
  summarise(
    median_delta = median(delta, na.rm = TRUE),
    lo_95CrI = quantile(delta, 0.025, na.rm = TRUE),
    hi_95CrI = quantile(delta, 0.975, na.rm = TRUE),
    prob_positive = mean(delta > 0, na.rm = TRUE),
    .groups = "drop"
  )

print(sep_summary)
write_csv(sep_summary, "HLA_effect_posterior_separation_summary_all_metrics.csv")
write_csv(sep_draws, "HLA_effect_posterior_draws_all_metrics.csv")

metric_labs2 <- c(
  delta_log10_peak_V = "Δ log10(Peak VL) (p5 − p95)",
  delta_clearance_time = "Δ clearance (days) (p5 − p95)",
  delta_duration_detectable = "Δ duration (days) (p5 − p95)",
  delta_decay_mag = "Δ |decay| (p95 − p5)",
  delta_log10_tail_AUC = "Δ log10(Tail AUC) (p5 − p95)"
)

p_sep_all <- ggplot(sep_long, aes(x = delta)) +
  geom_histogram(aes(y = after_stat(density)), bins = 45, fill = "steelblue", alpha = 0.7) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey40") +
  facet_wrap(~metric, scales = "free", ncol = 2,
             labeller = labeller(metric = metric_labs2)) +
  theme_minimal(base_size = 13) +
  labs(
    x = "Delta",
    y = "Posterior density",
    title = "Posterior separation (all metrics)",
    subtitle = "Computed draw-wise from 5th vs 95th percentile epsilon genotypes"
  )

print(p_sep_all)
ggsave("HLA_effect_posterior_separation_all_metrics.pdf", p_sep_all, width = 11, height = 8)
cat("  validation_alleles_violin.pdf                    - Step 7\n")
# ============================================================================== 
# STEP 7 — Validate with known alleles (CLEARANCE PRIMARY)
# ============================================================================== 

library(dplyr)
library(tidyr)
library(ggplot2)
library(cowplot)

LOD <- 100

validation_alleles <- c("HLA-B*46:01", "HLA-B*15:03", "HLA-A*02:01")

validation_data <- eps_with_freq %>%
  filter(allele_star %in% validation_alleles) %>%
  select(allele, allele_star, epsilon_a, epsilon_strong_a, freq)

print(validation_data)

val_rows <- list()
for (a in seq_len(nrow(validation_data))) {
  eps_val <- validation_data$epsilon_a[a]
  allele_name <- validation_data$allele_star[a]

  for (d in seq_along(draw_idx)) {
    idx <- draw_idx[d]

    out <- tryCatch(
      run_single_ode(eps_val, beta_draws[idx], pi_draws[idx], delta_max_draws[idx], tau_imm_draws[idx]),
      error = function(e) NULL
    )
    if (is.null(out) || nrow(out) < 10) next

    t <- out[, 1]
    V <- pmax(out[, 6], 0)
    dt <- median(diff(t))

    peak_idx <- which.max(V)
    peak_V <- V[peak_idx]
    log10peak <- log10(peak_V + 1)

    post_clear <- which(V[peak_idx:length(V)] < LOD)[1]
    clearance_time <- if (!is.na(post_clear)) t[peak_idx + post_clear - 1] else NA_real_

    duration_detectable <- sum(V > LOD, na.rm = TRUE) * dt

    post_stop <- which(V[peak_idx:length(V)] < 1000)[1]
    end_idx <- if (!is.na(post_stop)) peak_idx + post_stop - 1 else length(V)
    decay_rate <- NA_real_
    if ((end_idx - peak_idx) >= 3) {
      tw <- t[peak_idx:end_idx]
      vw <- log10(V[peak_idx:end_idx] + 1)
      decay_rate <- coef(lm(vw ~ tw))[2]
    }

    val_rows[[length(val_rows) + 1]] <- tibble(
      allele = allele_name,
      draw = idx,
      log10peak = log10peak,
      clearance_time = clearance_time,
      duration_detectable = duration_detectable,
      decay_rate = decay_rate
    )
  }
}

val_results <- bind_rows(val_rows)
write_csv(val_results, "validation_alleles_draws_all_metrics.csv")

val_metrics <- val_results %>%
  group_by(allele) %>%
  summarise(
    epsilon_a = validation_data$epsilon_a[validation_data$allele_star == first(allele)],

    clearance_med = median(clearance_time, na.rm = TRUE),
    clearance_lo  = quantile(clearance_time, 0.025, na.rm = TRUE),
    clearance_hi  = quantile(clearance_time, 0.975, na.rm = TRUE),

    peak_med = median(log10peak, na.rm = TRUE),
    peak_lo  = quantile(log10peak, 0.025, na.rm = TRUE),
    peak_hi  = quantile(log10peak, 0.975, na.rm = TRUE),

    .groups = "drop"
  ) %>%
  arrange(clearance_med)

print(val_metrics)
write_csv(val_metrics, "validation_alleles_summary_all_metrics.csv")

# Ordering probabilities (clearance primary)
wide_clear <- val_results %>%
  select(draw, allele, clearance_time) %>%
  pivot_wider(names_from = allele, values_from = clearance_time)

p_pair <- mean(wide_clear$`HLA-B*46:01` > wide_clear$`HLA-B*15:03`, na.rm = TRUE)
p_full <- mean(
  wide_clear$`HLA-B*15:03` < wide_clear$`HLA-A*02:01` &
    wide_clear$`HLA-A*02:01` < wide_clear$`HLA-B*46:01`,
  na.rm = TRUE
)

cat(sprintf("P(clearance B*46:01 > B*15:03) = %.1f%%\n", 100*p_pair))
cat(sprintf("P(clearance B*15:03 < A*02:01 < B*46:01) = %.1f%%\n", 100*p_full))

# Plot: two panels (clearance + peak)
allele_order <- val_metrics$allele

p_clear <- ggplot(val_results, aes(x = factor(allele, levels = allele_order), y = clearance_time, fill = allele)) +
  geom_violin(alpha = 0.6, trim = TRUE) +
  geom_boxplot(width = 0.15, outlier.size = 0.4) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "none") +
  labs(x = NULL, y = "Clearance time (days)", title = "Validation (primary): clearance")

p_peak <- ggplot(val_results, aes(x = factor(allele, levels = allele_order), y = log10peak, fill = allele)) +
  geom_violin(alpha = 0.6, trim = TRUE) +
  geom_boxplot(width = 0.15, outlier.size = 0.4) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "none") +
  labs(x = NULL, y = expression(log[10]*"(Peak VL)"), title = "Validation (secondary): peak")

p_val <- cowplot::plot_grid(p_clear, p_peak, ncol = 2)
print(p_val)

ggsave("validation_alleles_violin.pdf", p_val, width = 12, height = 5)