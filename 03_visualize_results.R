# ==============================================================================
# 03_visualize_results.R (Polished Layout Version)
# Purpose: Create publication-ready ggplot2 figures (300 dpi) and a clean,
#          deduplicated APA summary table from results/summary_rates.csv.
# Output:  figures/fig1_power_masking.png
#          figures/fig2_mean_deltas.png
#          results/table_apa_summary.csv
# ==============================================================================

suppressPackageStartupMessages({
  library(tidyverse)
})

dir.create("figures", recursive = TRUE, showWarnings = FALSE)
summary_df <- read_csv("results/summary_rates.csv", show_col_types = FALSE)

# 1. Clean APA summary table (maps target test: Metric for loading, Scalar for intercept)
apa_table <- summary_df %>%
  mutate(
    is_baseline       = noninv_mag == 0,
    target_dCFI       = if_else(noninv_type == "loading", mean_dCFI_met, mean_dCFI_sca),
    target_dRMSEA     = if_else(noninv_type == "loading", mean_dRMSEA_met, mean_dRMSEA_sca),
    target_rej_cfi    = if_else(noninv_type == "loading", rej_met_cfi, rej_sca_cfi),
    target_rej_rmsea  = if_else(noninv_type == "loading", rej_met_rmsea, rej_sca_rmsea),
    target_rej_both   = if_else(noninv_type == "loading", rej_met_both, rej_sca_both),
    target_rej_either = if_else(noninv_type == "loading", rej_met_either, rej_sca_either),
    target_rej_rcfi   = if_else(noninv_type == "loading", rej_met_rcfi, rej_sca_rcfi),
    target_rej_rrmsea = if_else(noninv_type == "loading", rej_met_rrmsea, rej_sca_rrmsea),
    metric_role       = if_else(is_baseline, "FPR (Type I)", "Power (1 - Type II)"),
    fnr_cfi           = if_else(is_baseline, NA_real_, 1 - target_rej_cfi),
    fnr_rmsea         = if_else(is_baseline, NA_real_, 1 - target_rej_rmsea)
  ) %>%
  select(
    condition_id, noninv_type, noninv_mag, careless_prop, metric_role, conv_rate,
    target_dCFI, target_dRMSEA, target_rej_cfi, target_rej_rmsea,
    target_rej_both, target_rej_either, fnr_cfi, fnr_rmsea,
    target_rej_rcfi, target_rej_rrmsea
  )

write_csv(apa_table, "results/table_apa_summary.csv")
message("Saved results/table_apa_summary.csv")

# 2. Figure 1: Masking Effect on Detection Power (mag = 0.20 & 0.40)
panel_levels <- c(
  "Metric: Loading Δ = 0.20 (0.70 → 0.50)",
  "Metric: Loading Δ = 0.40 (0.70 → 0.30)",
  "Scalar: Intercept Δ = +0.20",
  "Scalar: Intercept Δ = +0.40"
)

fig1_df <- apa_table %>%
  filter(noninv_mag > 0) %>%
  pivot_longer(
    cols      = c(target_rej_cfi, target_rej_rmsea, target_rej_both),
    names_to  = "criterion",
    values_to = "power"
  ) %>%
  mutate(
    panel_label = case_when(
      noninv_type == "loading"   & noninv_mag == 0.2 ~ panel_levels[1],
      noninv_type == "loading"   & noninv_mag == 0.4 ~ panel_levels[2],
      noninv_type == "intercept" & noninv_mag == 0.2 ~ panel_levels[3],
      noninv_type == "intercept" & noninv_mag == 0.4 ~ panel_levels[4]
    ),
    panel_label = factor(panel_label, levels = panel_levels),
    criterion = recode(
      criterion,
      target_rej_cfi   = "ΔCFI ≤ −0.010",
      target_rej_rmsea = "ΔRMSEA ≥ 0.015",
      target_rej_both  = "Both (AND)"
    ),
    criterion  = factor(criterion, levels = c("ΔRMSEA ≥ 0.015", "ΔCFI ≤ −0.010", "Both (AND)")),
    contam_pct = careless_prop * 100,
    power_pct  = power * 100,
    lbl_text   = sprintf("%.0f%%", power_pct),
    
    # Explicit collision-free label positions (no external packages needed)
    label_x = case_when(
      criterion == "ΔCFI ≤ −0.010" & contam_pct == 0  ~ -0.65,
      criterion == "ΔCFI ≤ −0.010" & contam_pct == 15 ~ 15.65,
      criterion == "ΔCFI ≤ −0.010" & contam_pct == 5 &
        noninv_type == "loading"   & noninv_mag == 0.2 ~ 5.90,
      criterion == "ΔCFI ≤ −0.010" & contam_pct == 5  ~ 5.65,
      TRUE                                            ~ contam_pct
    ),
    label_y = case_when(
      criterion == "ΔRMSEA ≥ 0.015"                   ~ power_pct + 6.5,
      criterion == "Both (AND)"                       ~ power_pct - 6.8,
      criterion == "ΔCFI ≤ −0.010" & contam_pct == 5 &
        noninv_type == "loading"   & noninv_mag == 0.2 ~ 5.6,
      criterion == "ΔCFI ≤ −0.010" & contam_pct == 5 &
        noninv_type == "loading"   & noninv_mag == 0.4 ~ 40.5,
      criterion == "ΔCFI ≤ −0.010" & contam_pct == 5 &
        noninv_type == "intercept" & noninv_mag == 0.2 ~ 13.8,
      criterion == "ΔCFI ≤ −0.010" & contam_pct == 5 &
        noninv_type == "intercept" & noninv_mag == 0.4 ~ 74.5,
      TRUE                                            ~ power_pct
    ),
    hjust_val = case_when(
      criterion == "ΔCFI ≤ −0.010" & contam_pct == 0  ~ 1,
      criterion == "ΔCFI ≤ −0.010" & contam_pct > 0   ~ 0,
      TRUE                                            ~ 0.5
    ),
    vjust_val = 0.5
  )

p1 <- ggplot(fig1_df, aes(x = contam_pct, y = power_pct, color = criterion, shape = criterion)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.7) +
  geom_text(
    aes(x = label_x, y = label_y, label = lbl_text, hjust = hjust_val, vjust = vjust_val),
    size = 2.8, fontface = "bold", show.legend = FALSE
  ) +
  facet_wrap(~ panel_label, ncol = 2) +
  scale_x_continuous(
    breaks = c(0, 5, 15),
    labels = c("0%", "5%", "15%"),
    limits = c(-3.8, 19.2)
  ) +
  scale_y_continuous(breaks = seq(0, 100, 20), limits = c(-12, 108)) +
  scale_color_manual(values = c(
    "ΔRMSEA ≥ 0.015" = "#C0504D",
    "ΔCFI ≤ −0.010"  = "#1F4E79",
    "Both (AND)"     = "#3E7D32"
  )) +
  scale_shape_manual(values = c(15, 16, 17)) +
  labs(
    title    = "Detection Power Under Mixed Duplicate and Straightlining Contamination",
    subtitle = "n = 300 per group | 1 of 8 items noninvariant | 100 replications per condition | MLR estimation",
    x        = "Mixed Contamination Proportion (50/50 Duplicates and Straightlining)",
    y        = "Noninvariance Detection Rate (Power, %)",
    color    = "Chen (2007) Criterion",
    shape    = "Chen (2007) Criterion"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title         = element_text(face = "bold", size = 13),
    plot.subtitle      = element_text(color = "#444444", size = 9.5),
    strip.text         = element_text(face = "bold", size = 10),
    legend.position    = "bottom",
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank()
  )

ggsave("figures/fig1_power_masking.png", p1, width = 10.0, height = 7.2, dpi = 300, bg = "white")
message("Saved figures/fig1_power_masking.png")

# 3. Figure 2: Mean Delta Fit Indices vs. Chen (2007) Cutoffs (ordered legend)
cond_levels <- c(
  "Loading Δ = 0.00 (null)",
  "Loading Δ = 0.20",
  "Loading Δ = 0.40",
  "Intercept Δ = 0.00 (null)",
  "Intercept Δ = 0.20",
  "Intercept Δ = 0.40"
)

cutoff_df <- tibble(
  index_label = factor(c("Mean ΔCFI", "Mean ΔRMSEA"), levels = c("Mean ΔCFI", "Mean ΔRMSEA")),
  cutoff      = c(-0.010, 0.015)
)

fig2_df <- apa_table %>%
  mutate(
    cond_label = case_when(
      noninv_type == "loading"   & noninv_mag == 0.0 ~ cond_levels[1],
      noninv_type == "loading"   & noninv_mag == 0.2 ~ cond_levels[2],
      noninv_type == "loading"   & noninv_mag == 0.4 ~ cond_levels[3],
      noninv_type == "intercept" & noninv_mag == 0.0 ~ cond_levels[4],
      noninv_type == "intercept" & noninv_mag == 0.2 ~ cond_levels[5],
      noninv_type == "intercept" & noninv_mag == 0.4 ~ cond_levels[6]
    ),
    cond_label = factor(cond_label, levels = cond_levels),
    contam_pct = careless_prop * 100
  ) %>%
  pivot_longer(
    cols      = c(target_dCFI, target_dRMSEA),
    names_to  = "index",
    values_to = "mean_delta"
  ) %>%
  mutate(
    index_label = factor(
      if_else(index == "target_dCFI", "Mean ΔCFI", "Mean ΔRMSEA"),
      levels = c("Mean ΔCFI", "Mean ΔRMSEA")
    )
  )

p2 <- ggplot(fig2_df, aes(x = contam_pct, y = mean_delta, color = cond_label, linetype = cond_label)) +
  geom_hline(
    data = cutoff_df, aes(yintercept = cutoff),
    color = "black", linetype = "dotdash", linewidth = 0.7, inherit.aes = FALSE
  ) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2.4) +
  facet_wrap(~ index_label, scales = "free_y", ncol = 2) +
  scale_x_continuous(breaks = c(0, 5, 15), labels = c("0%", "5%", "15%")) +
  scale_color_manual(values = c(
    "Loading Δ = 0.00 (null)"   = "#777777",
    "Loading Δ = 0.20"          = "#5B9BD5",
    "Loading Δ = 0.40"          = "#1F4E79",
    "Intercept Δ = 0.00 (null)" = "#BBBBBB",
    "Intercept Δ = 0.20"        = "#E07B79",
    "Intercept Δ = 0.40"        = "#A61C1C"
  )) +
  scale_linetype_manual(values = c(
    "Loading Δ = 0.00 (null)"   = "dotted",
    "Loading Δ = 0.20"          = "dashed",
    "Loading Δ = 0.40"          = "solid",
    "Intercept Δ = 0.00 (null)" = "dotted",
    "Intercept Δ = 0.20"        = "dashed",
    "Intercept Δ = 0.40"        = "solid"
  )) +
  labs(
    title    = "Mean Fit-Index Changes Shift Toward Zero Under Mixed Contamination",
    subtitle = "Dash-dot lines denote Chen (2007) cutoffs (−0.010 for ΔCFI; +0.015 for ΔRMSEA)",
    x        = "Mixed Contamination Proportion (50/50 Duplicates and Straightlining)",
    y        = "Mean Change in Fit Index (Δ)",
    color    = "Condition",
    linetype = "Condition"
  ) +
  theme_minimal(base_size = 11) +
  theme(
    plot.title         = element_text(face = "bold", size = 13),
    plot.subtitle      = element_text(color = "#444444", size = 9.5),
    strip.text         = element_text(face = "bold", size = 10.5),
    legend.position    = "bottom",
    legend.box         = "horizontal",
    panel.grid.minor   = element_blank(),
    panel.grid.major.x = element_blank()
  ) +
  guides(
    color    = guide_legend(ncol = 3, byrow = TRUE),
    linetype = guide_legend(ncol = 3, byrow = TRUE)
  )

ggsave("figures/fig2_mean_deltas.png", p2, width = 9.6, height = 5.0, dpi = 300, bg = "white")
message("Saved figures/fig2_mean_deltas.png")
