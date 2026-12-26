# ==============================================================================
# 02_run_invariance.R
# Purpose: Fit Configural, Metric, and Scalar MGCFA models to all 1,800
#          simulated datasets and evaluate Chen (2007) cutoff error rates.
# Input:   data/simulated_datasets.rds
# Output:  results/replication_results.csv & results/summary_rates.csv
# ==============================================================================

suppressPackageStartupMessages({
  library(lavaan)
  library(tidyverse)
})

if (!dir.exists("results")) dir.create("results")

# 1. Read the .rds file generated in Step 01
sim_list <- readRDS("data/simulated_datasets.rds")
n_total_reps <- length(sim_list)
message(sprintf("Loaded %d simulated datasets.", n_total_reps))

# 2. Define analysis CFA model (same 2-factor structure, no fixed params)
cfa_model <- "
  F1 =~ x1 + x2 + x3 + x4
  F2 =~ x5 + x6 + x7 + x8
"

# 3. Safe fitting & metric extraction helpers (prevents crashes on bad reps)
fit_safe <- function(model, df, group_equal = NULL, estimator = "MLR") {
  tryCatch(
    suppressWarnings(
      cfa(
        model       = model,
        data        = df,
        group       = "group",
        group.equal = group_equal,
        estimator   = estimator,
        std.lv      = FALSE   # Marker items x1 and x5 are truly invariant
      )
    ),
    error = function(e) NULL
  )
}

is_converged <- function(fit) {
  !is.null(fit) && isTRUE(tryCatch(lavInspect(fit, "converged"), error = function(e) FALSE))
}

get_fm <- function(fit, index_name) {
  if (!is_converged(fit)) return(NA_real_)
  val <- tryCatch(unname(fitMeasures(fit, index_name)), error = function(e) NA_real_)
  if (length(val) == 0 || is.na(val)) NA_real_ else as.numeric(val)
}

# 4. Run Configural -> Metric -> Scalar MGCFA on every dataset
message("Starting MGCFA estimation (3 models x 1800 datasets = 5400 fits)...")
t_start <- Sys.time()

res_list <- vector("list", length = n_total_reps)

for (i in seq_len(n_total_reps)) {
  item <- sim_list[[i]]
  df   <- item$data
  df$group <- factor(df$group)
  
  fit_cfg <- fit_safe(cfa_model, df, group_equal = NULL)
  fit_met <- fit_safe(cfa_model, df, group_equal = "loadings")
  fit_sca <- fit_safe(cfa_model, df, group_equal = c("loadings", "intercepts"))
  
  ok_cfg <- is_converged(fit_cfg)
  ok_met <- is_converged(fit_met)
  ok_sca <- is_converged(fit_sca)
  
  res_list[[i]] <- tibble(
    condition_id   = item$condition_id,
    noninv_type    = item$noninv_type,
    noninv_mag     = item$noninv_mag,
    careless_prop  = item$careless_prop,
    rep            = item$rep,
    ok_all         = ok_cfg && ok_met && ok_sca,
    
    # Standard (ML-style) fit indices
    cfi_cfg        = get_fm(fit_cfg, "cfi"),
    cfi_met        = get_fm(fit_met, "cfi"),
    cfi_sca        = get_fm(fit_sca, "cfi"),
    rmsea_cfg      = get_fm(fit_cfg, "rmsea"),
    rmsea_met      = get_fm(fit_met, "rmsea"),
    rmsea_sca      = get_fm(fit_sca, "rmsea"),
    srmr_cfg       = get_fm(fit_cfg, "srmr"),
    srmr_met       = get_fm(fit_met, "srmr"),
    srmr_sca       = get_fm(fit_sca, "srmr"),
    
    # Robust (MLR) fit indices (for sensitivity comparison)
    cfi_rob_cfg    = get_fm(fit_cfg, "cfi.robust"),
    cfi_rob_met    = get_fm(fit_met, "cfi.robust"),
    cfi_rob_sca    = get_fm(fit_sca, "cfi.robust"),
    rmsea_rob_cfg  = get_fm(fit_cfg, "rmsea.robust"),
    rmsea_rob_met  = get_fm(fit_met, "rmsea.robust"),
    rmsea_rob_sca  = get_fm(fit_sca, "rmsea.robust")
  )
  
  if (i %% 200 == 0 || i == n_total_reps) {
    elapsed <- round(as.numeric(difftime(Sys.time(), t_start, units = "mins")), 2)
    message(sprintf("  Progress: %d / %d (%.2f min elapsed)", i, n_total_reps, elapsed))
  }
}

# 5. Compute change indices (delta) & Chen (2007) flags
# Remember: worsening fit means dCFI <= -0.010, dRMSEA >= 0.015
rep_df <- bind_rows(res_list) %>%
  mutate(
    # Metric vs. Configural
    dCFI_met       = cfi_met - cfi_cfg,
    dRMSEA_met     = rmsea_met - rmsea_cfg,
    dSRMR_met      = srmr_met - srmr_cfg,
    dCFI_rob_met   = cfi_rob_met - cfi_rob_cfg,
    dRMSEA_rob_met = rmsea_rob_met - rmsea_rob_cfg,
    
    # Scalar vs. Metric
    dCFI_sca       = cfi_sca - cfi_met,
    dRMSEA_sca     = rmsea_sca - rmsea_met,
    dSRMR_sca      = srmr_sca - srmr_met,
    dCFI_rob_sca   = cfi_rob_sca - cfi_rob_met,
    dRMSEA_rob_sca = rmsea_rob_sca - rmsea_rob_met,
    
    # Flag = TRUE means "criterion REJECTS invariance (calls non-invariant)"
    flag_met_cfi    = dCFI_met <= -0.010,
    flag_met_rmsea  = dRMSEA_met >= 0.015,
    flag_met_both   = flag_met_cfi & flag_met_rmsea,
    flag_met_either = flag_met_cfi | flag_met_rmsea,
    
    flag_sca_cfi    = dCFI_sca <= -0.010,
    flag_sca_rmsea  = dRMSEA_sca >= 0.015,
    flag_sca_both   = flag_sca_cfi & flag_sca_rmsea,
    flag_sca_either = flag_sca_cfi | flag_sca_rmsea,
    
    # Robust MLR versions
    flag_met_rcfi   = dCFI_rob_met <= -0.010,
    flag_met_rrmsea = dRMSEA_rob_met >= 0.015,
    flag_sca_rcfi   = dCFI_rob_sca <= -0.010,
    flag_sca_rrmsea = dRMSEA_rob_sca >= 0.015
  )

write_csv(rep_df, "results/replication_results.csv")

# 6. Summarize rejection rates by condition (converged reps only)
summary_df <- rep_df %>%
  group_by(condition_id, noninv_type, noninv_mag, careless_prop) %>%
  summarise(
    n_reps          = n(),
    conv_rate       = mean(ok_all),
    
    # Relevant target test: Metric for "loading", Scalar for "intercept"
    mean_dCFI_met   = mean(dCFI_met[ok_all], na.rm = TRUE),
    mean_dRMSEA_met = mean(dRMSEA_met[ok_all], na.rm = TRUE),
    rej_met_cfi     = mean(flag_met_cfi[ok_all], na.rm = TRUE),
    rej_met_rmsea   = mean(flag_met_rmsea[ok_all], na.rm = TRUE),
    rej_met_both    = mean(flag_met_both[ok_all], na.rm = TRUE),
    rej_met_either  = mean(flag_met_either[ok_all], na.rm = TRUE),
    
    mean_dCFI_sca   = mean(dCFI_sca[ok_all], na.rm = TRUE),
    mean_dRMSEA_sca = mean(dRMSEA_sca[ok_all], na.rm = TRUE),
    rej_sca_cfi     = mean(flag_sca_cfi[ok_all], na.rm = TRUE),
    rej_sca_rmsea   = mean(flag_sca_rmsea[ok_all], na.rm = TRUE),
    rej_sca_both    = mean(flag_sca_both[ok_all], na.rm = TRUE),
    rej_sca_either  = mean(flag_sca_either[ok_all], na.rm = TRUE),
    
    rej_met_rcfi    = mean(flag_met_rcfi[ok_all], na.rm = TRUE),
    rej_met_rrmsea  = mean(flag_met_rrmsea[ok_all], na.rm = TRUE),
    rej_sca_rcfi    = mean(flag_sca_rcfi[ok_all], na.rm = TRUE),
    rej_sca_rrmsea  = mean(flag_sca_rrmsea[ok_all], na.rm = TRUE),
    .groups = "drop"
  )

write_csv(summary_df, "results/summary_rates.csv")
message("Done! Saved results/replication_results.csv and results/summary_rates.csv.")
print(summary_df %>% select(condition_id:conv_rate, rej_met_cfi, rej_met_rmsea, rej_sca_cfi, rej_sca_rmsea))

# Optional full table inspection (uncomment when running interactively):
# read_csv("results/summary_rates.csv", show_col_types = FALSE) %>% print(n = 18, width = Inf)
