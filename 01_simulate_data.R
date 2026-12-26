# ==============================================================================
# 01_simulate_data.R (Clean Restart Version)
# Purpose: Generate 1,800 synthetic 1-5 Likert datasets (18 conditions x 100 reps)
#          for localized MGCFA non-invariance + duplicate/straightlining data.
# Design:  Total latent variance strictly fixed at 1.00 in both groups.
# Output:  data/simulation_design_grid.csv
#          data/simulated_datasets.rds
# ==============================================================================

if (!requireNamespace("lavaan", quietly = TRUE)) {
  stop("Package 'lavaan' is required. Install it with: install.packages('lavaan')")
}
if (!requireNamespace("tidyverse", quietly = TRUE)) {
  stop("Package 'tidyverse' is required. Install it with: install.packages('tidyverse')")
}

suppressPackageStartupMessages({
  library(lavaan)
  library(tidyverse)
})

dir.create("data", recursive = TRUE, showWarnings = FALSE)

# 1. Global settings
set.seed(20270104)
n_per_group <- 300L   # Total N = 600 (equal groups)
n_reps      <- 100L   # 100 reps for pipeline run; increase to 500 later if desired
item_cols   <- paste0("x", 1:8)

# 2. Experimental design grid (2 x 3 x 3 = 18 rows; C01-C03 & C10-C12 share baseline mag=0)
design_grid <- expand_grid(
  noninv_type   = c("loading", "intercept"),
  noninv_mag    = c(0.00, 0.20, 0.40),
  careless_prop = c(0.00, 0.05, 0.15)
) %>%
  mutate(condition_id = sprintf("C%02d", row_number())) %>%
  select(condition_id, everything())

csv_path <- "data/simulation_design_grid.csv"
rds_path <- "data/simulated_datasets.rds"
write_csv(design_grid, csv_path)
message(sprintf("Step 1/4: Saved design grid -> %s (%d rows)", csv_path, nrow(design_grid)))

# 3. Single-group population model builder (keeps Var(x4*) = 1.00 exactly)
build_group_model <- function(l4, nu4) {
  err4 <- round(1.00 - l4^2, 4)  # 0.70->0.51, 0.50->0.75, 0.30->0.91
  
  sprintf("
    F1 =~ 0.70*x1 + 0.70*x2 + 0.70*x3 + %.2f*x4
    F2 =~ 0.70*x5 + 0.70*x6 + 0.70*x7 + 0.70*x8

    F1 ~~ 1*F1
    F2 ~~ 1*F2
    F1 ~~ 0.40*F2

    F1 ~ 0*1
    F2 ~ 0*1

    x1 ~~ 0.51*x1
    x2 ~~ 0.51*x2
    x3 ~~ 0.51*x3
    x4 ~~ %.4f*x4
    x5 ~~ 0.51*x5
    x6 ~~ 0.51*x6
    x7 ~~ 0.51*x7
    x8 ~~ 0.51*x8

    x1 ~ 0*1
    x2 ~ 0*1
    x3 ~ 0*1
    x4 ~ %.2f*1
    x5 ~ 0*1
    x6 ~ 0*1
    x7 ~ 0*1
    x8 ~ 0*1
  ", l4, err4, nu4)
}

# 4. Discretize continuous latent scores to symmetric 1-5 Likert integers
discretize_likert <- function(df, cols = item_cols) {
  breaks <- c(-Inf, -1.5, -0.5, 0.5, 1.5, Inf)
  for (col in cols) {
    df[[col]] <- as.integer(cut(df[[col]], breaks = breaks, labels = 1:5, right = TRUE))
  }
  df
}

# 5. Overwrite rows with duplicate + straightlining responses (keeps N = 600 fixed)
inject_contamination <- function(df, prop, cols = item_cols) {
  if (prop <= 0) return(df)
  
  n_total  <- nrow(df)
  n_contam <- floor(n_total * prop)
  n_dup    <- floor(n_contam / 2)
  n_str    <- n_contam - n_dup
  
  target_idx <- sample.int(n_total, size = n_contam, replace = FALSE)
  dup_idx    <- if (n_dup > 0) target_idx[seq_len(n_dup)] else integer(0)
  str_idx    <- if (n_str > 0) target_idx[(n_dup + 1):n_contam] else integer(0)
  
  if (length(dup_idx) > 0) {
    clean_pool <- setdiff(seq_len(n_total), target_idx)
    for (idx in dup_idx) {
      g_pool <- clean_pool[df$group[clean_pool] == df$group[idx]]
      donor  <- g_pool[sample.int(length(g_pool), 1L)]
      df[idx, cols] <- df[donor, cols]
    }
  }
  
  if (length(str_idx) > 0) {
    vals <- sample(c(1L, 3L, 5L), size = length(str_idx), replace = TRUE)
    for (col in cols) {
      df[[col]][str_idx] <- vals
    }
  }
  
  df
}

# 6. Main simulation loop (Group 1 and Group 2 generated separately)
n_cond       <- nrow(design_grid)
n_total_reps <- n_cond * n_reps
sim_list     <- vector("list", length = n_total_reps)
counter      <- 1L

message(sprintf("Step 2/4: Generating %d datasets (%d conditions x %d reps)...",
                n_total_reps, n_cond, n_reps))
t_start <- Sys.time()

model_g1 <- build_group_model(l4 = 0.70, nu4 = 0.00)

for (c_idx in seq_len(n_cond)) {
  cond   <- design_grid[c_idx, ]
  l4_g2  <- if (cond$noninv_type == "loading") 0.70 - cond$noninv_mag else 0.70
  nu4_g2 <- if (cond$noninv_type == "intercept") cond$noninv_mag else 0.00
  model_g2 <- build_group_model(l4 = l4_g2, nu4 = nu4_g2)
  
  for (r in seq_len(n_reps)) {
    df_g1 <- simulateData(
      model         = model_g1,
      sample.nobs   = n_per_group,
      meanstructure = TRUE,
      return.type   = "data.frame"
    )
    df_g1$group <- 1L
    
    df_g2 <- simulateData(
      model         = model_g2,
      sample.nobs   = n_per_group,
      meanstructure = TRUE,
      return.type   = "data.frame"
    )
    df_g2$group <- 2L
    
    df_cont   <- as.data.frame(bind_rows(df_g1, df_g2))
    df_likert <- discretize_likert(df_cont, item_cols)
    df_final  <- inject_contamination(df_likert, cond$careless_prop, item_cols)
    
    sim_list[[counter]] <- list(
      condition_id  = cond$condition_id,
      noninv_type   = cond$noninv_type,
      noninv_mag    = cond$noninv_mag,
      careless_prop = cond$careless_prop,
      rep           = r,
      data          = df_final
    )
    counter <- counter + 1L
  }
  
  if (c_idx %% 3 == 0 || c_idx == n_cond) {
    elapsed <- round(as.numeric(difftime(Sys.time(), t_start, units = "secs")), 1)
    message(sprintf("  Progress: condition %d / %d (%s) - %.1f sec elapsed",
                    c_idx, n_cond, cond$condition_id, elapsed))
    
  }
}

# 7. Save .rds output and verify files exist
saveRDS(sim_list, rds_path)
message(sprintf("Step 3/4: Saved simulated datasets -> %s", rds_path))

message("\nStep 4/4: Verification")
message("Working directory: ", getwd())
data_files <- list.files("data", full.names = TRUE)
file_info  <- file.info(data_files)
print(data.frame(
  file    = basename(data_files),
  size_kb = round(file_info$size / 1024, 1)
))

# Sanity check C07 (loading 0.70 -> 0.30, 0% careless)
c07_idx <- which(vapply(sim_list, function(x) x$condition_id == "C07" && x$rep == 1L, logical(1)))[1]
message("\nSanity check C07 (loading drop 0.70 -> 0.30, 0% careless):")
print(
  sim_list[[c07_idx]]$data %>%
    group_by(group) %>%
    summarise(
      n        = n(),
      mean_x4  = round(mean(x4), 2),
      sd_x4    = round(sd(x4), 2),
      cor_x1x4 = round(cor(x1, x4), 2),
      .groups  = "drop"
    )
)

# Sanity check C18 (intercept +0.40, 15% careless)
c18_idx <- which(vapply(sim_list, function(x) x$condition_id == "C18" && x$rep == 1L, logical(1)))[1]
message("\nSanity check C18 (intercept +0.40, 15% careless):")
print(
  sim_list[[c18_idx]]$data %>%
    group_by(group) %>%
    summarise(
      n       = n(),
      mean_x1 = round(mean(x1), 2),
      mean_x4 = round(mean(x4), 2),
      .groups = "drop"
    )
)

message("\nSanity check C07 (pooled across 100 replications):")
c07_all <- bind_rows(lapply(sim_list[vapply(sim_list, function(x) x$condition_id == "C07", logical(1))], `[[`, "data"))
print(
  c07_all %>%
    group_by(group) %>%
    summarise(sd_x4 = round(sd(x4), 3), cor_x1x4 = round(cor(x1, x4), 3), .groups = "drop")
)
