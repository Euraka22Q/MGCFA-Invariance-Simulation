# MGCFA-Invariance-Simulation

Companion reproducibility repository for the synthetic-data methodological study:

> **Mixed Duplicate and Straightlining Contamination Masks Localized Measurement Noninvariance Under Fixed Fit-Index Cutoffs**

This repository contains all R simulation, estimation, and visualization scripts, archived synthetic data, replication-level outputs, summary tables, and publication figures needed to reproduce the manuscript's reported results. All code and data are self-contained and strictly synthetic.

---

## Overview

Applied multigroup confirmatory factor analysis (MGCFA) commonly evaluates measurement invariance using Chen's (2007) alternative fit-index cutoffs (ΔCFI ≤ −0.010; ΔRMSEA ≥ 0.015), which were calibrated under uncontaminated, continuous-normal conditions. This Monte Carlo simulation examines how pooled 50/50 mixed response contamination—within-group duplicate records and symmetric `{1, 3, 5}` straightlining responses—affects null-baseline false-positive rates (RQ1), target-step detection power and mean Δ fit indexes under localized single-item bias (RQ2), cross-layer leakage (RQ3a), and agreement between standard and sample-corrected robust MLR indexes (RQ3b).

**Core finding within the simulated scope:** Low null-baseline false-positive rates coexisted with substantial attenuation in sensitivity to true localized noninvariance. Switching from standard MLR indexes to sample-corrected robust MLR indexes (`cfi.robust`, `rmsea.robust`) reproduced the same masking pattern.

---

## Core Design Parameters

* **Sample & Structure:** Balanced two-group design (*n* = 300 per group; total *N* = 600); two-factor, eight-item CFA (`F1 -> x1–x4`, `F2 -> x5–x8`, inter-factor correlation *φ* = 0.40, latent factor means = 0.00 and variances = 1.00).
* **Baseline Item Parameters:** Non-target items (`x1–x3`, `x5–x8`) and Group 1 `x4` fixed at loading *λ* = 0.70, residual variance *θ* = 0.51, and intercept *ν* = 0.00.
* **Experimental Grid (2 × 3 × 3 = 18 rows; 15 unique parameter sets):**
  * **Noninvariance type (item `x4`, Group 2 only):** loading (`C01–C09`, evaluated at Metric − Configural) vs. intercept (`C10–C18`, evaluated at Scalar − Metric).
  * **Noninvariance magnitude:** `0.00` (null), `0.20` (moderate), or `0.40` (large). Under loading shifts, residual variance was rescaled via *θ*₄,G2 = 1.00 − *λ*₄,G2² (`0.51`, `0.75`, `0.91`) to hold latent total variance fixed at Var(*x*₄\*) = 1.00 (residuals remained unconstrained during estimation).
  * **Pooled mixed contamination:** `0%` (0 rows), `5%` (30 rows: 15 duplicates + 15 straightlining), or `15%` (90 rows: 45 duplicates + 45 straightlining), applied after discretization with total *N* = 600 fixed.
* **Discretization:** Continuous latent responses discretized into 5-point Likert items via symmetric thresholds `(−∞, −1.5, −0.5, 0.5, 1.5, +∞]` (`right = TRUE`).
* **Replications & Estimation:** *n*<sub>reps</sub> = 100 per row (paired null rows pooled to *n*<sub>reps</sub> = 200 per contamination level); marker-variable identification (`x1`, `x5`, `std.lv = FALSE`); MLR estimation in `lavaan` (5,400 total model fits = 18 × 100 × 3).
* **Cutoffs & Rules:** Chen (2007) ΔCFI ≤ −0.010 and ΔRMSEA ≥ 0.015 evaluated singly, conjunctively (AND / `Both`), and disjunctively (OR / `Either`). ΔSRMR is stored in `results/replication_results.csv` but not benchmarked in the primary manuscript.


---

## Key Findings Summary

* **Convergence:** All 5,400 model fits converged (`100%`). *Caveat:* Because `fit_safe()` wrapped `lavaan::cfa()` in `suppressWarnings()`, this count reflects `lavInspect(fit, "converged") == TRUE` without separately auditing warnings or inadmissible solutions (e.g., Heywood cases).
* **Pooled Null-Baseline FPR (RQ1, *n*<sub>reps</sub> = 200 per level):** `0.0%–0.5%` under the joint AND rule; `0.0%–3.5%` across single-index and OR rules (`0.0%–3.0%` for single-index robust MLR indexes).
* **Localized Masking Effects (RQ2, standard MLR, *n*<sub>reps</sub> = 100 per row):**

| Condition Contrast | Contam. | Mean ΔCFI | Mean ΔRMSEA | ΔCFI Power | ΔRMSEA Power | Both (AND) | Either (OR) |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| Loading Δ*λ*₄ = −0.20 (`C04–C06`) | 0% / 5% / 15% | −0.0033 / −0.0020 / −0.0012 | +0.0072 / +0.0045 / +0.0009 | 10.0% / 3.0% / 2.0% | 19.0% / 9.0% / 6.0% | 8.0% / 1.0% / 1.0% | 21.0% / 11.0% / 7.0% |
| Loading Δ*λ*₄ = −0.40 (`C07–C09`) | 0% / 5% / 15% | −0.0131 / −0.0086 / −0.0064 | +0.0228 / +0.0164 / +0.0122 | 62.0% / 36.0% / 21.0% | 67.0% / 52.0% / 34.0% | 54.0% / 32.0% / 18.0% | 75.0% / 56.0% / 37.0% |
| Intercept Δ*ν*₄ = +0.20 (`C13–C15`) | 0% / 5% / 15% | −0.0052 / −0.0044 / −0.0044 | +0.0100 / +0.0088 / +0.0077 | 19.0% / 10.0% / 11.0% | 29.0% / 19.0% / 24.0% | 15.0% / 6.0% / 9.0% | 33.0% / 23.0% / 26.0% |
| Intercept Δ*ν*₄ = +0.40 (`C16–C18`) | 0% / 5% / 15% | −0.0234 / −0.0167 / −0.0139 | +0.0324 / +0.0272 / +0.0244 | 85.0% / 80.0% / 68.0% | 93.0% / 82.0% / 78.0% | 83.0% / 70.0% / 65.0% | 95.0% / 92.0% / 81.0% |

  * Under Δ*λ*₄ = −0.40 (`C07 → C09`), mean ΔCFI shrank by 51.2% (crossing −0.010 between 0% and 5%) and mean ΔRMSEA shrank by 46.5% (crossing 0.015 between 5% and 15%), while joint AND power fell from 54.0% to 18.0% (FNR rising from 46.0% to 82.0%).
  * Under Δ*ν*₄ = +0.40 (`C16 → C18`), mean ΔCFI shrank by 40.6% and mean ΔRMSEA by 24.7%, with joint AND power falling from 83.0% to 65.0%.
  * At *n*<sub>reps</sub> = 100, binomial Monte Carlo SE reaches up to 5.0 pp (at 50% power). The small `C14 → C15` uptick (+1.0 pp on ΔCFI, unpaired *SE*<sub>diff</sub> = 4.3 pp; +5.0 pp on ΔRMSEA, *SE*<sub>diff</sub> = 5.8 pp) falls within sampling variability.
* **Cross-Layer Leakage (RQ3a):** Non-target rejection rates stayed within `0.0%–4.0%` across all conditions and rules (`0.0%–3.0%` for ΔCFI; `0.0%–4.0%` for ΔRMSEA; `0.0%–2.0%` for AND; `1.0%–4.0%` for OR).
* **Standard vs. Robust MLR (RQ3b):** Across all 72 row-by-stage-by-index checks, `cfi.robust` and `rmsea.robust` differed from standard MLR indexes by at most `6.0` percentage points (overall MAD = `0.68` pp) and reproduced the same masking trajectory.
* **Scope Note:** These results apply to balanced two-group designs (*N* = 600), compact 8-item two-factor scales without reverse-coded items, symmetric 5-category discretization, single-item bias on `x4`, pooled 50/50 contamination, and continuous MLR estimation.

![Masking Effect of Careless/Duplicate Responding on MGCFA Cutoff Power](figures/fig1_power_masking.png)

![Mean Fit Index Changes Shift Toward Zero Under Contamination](figures/fig2_mean_deltas.png)

---

## Repository Structure

```text
MGCFA-Invariance-Simulation/
├── 01_simulate_data.R              # Generates 1,800 synthetic Likert datasets & design grid
├── 02_run_invariance.R             # Fits 5,400 Configural/Metric/Scalar MLR models in lavaan
├── 03_visualize_results.R          # Produces Table CSV and 300 dpi ggplot2 figures
├── data/
│   ├── simulation_design_grid.csv  # 18-row experimental design matrix (C01–C18)
│   └── simulated_datasets.rds      # Archived list of 1,800 synthetic datasets (3.82 MB)
├── results/
│   ├── replication_results.csv     # Replication-level fit indexes, deltas, and cutoff flags (1,800 rows)
│   ├── summary_rates.csv           # Condition-level convergence, mean deltas, and rejection rates (18 rows)
│   └── table_apa_summary.csv       # Target-step APA summary table including FNR (18 rows)
├── figures/
│   ├── fig1_power_masking.png      # Detection power under mixed contamination (300 dpi)
│   └── fig2_mean_deltas.png        # Mean ΔCFI and ΔRMSEA vs. Chen (2007) cutoffs (300 dpi)
├── .gitignore
├── CITATION.cff
├── LICENSE
└── README.md
```

---

## Computational Environment & Metadata

Recorded run environment (matching Manuscript Appendix A):

* **R Version:** `4.6.2` (`2026-10-29 ucrt`), `x86_64-w64-mingw32/x64`
* **OS:** Windows 11 x64 (build 26300)
* **Locale / Time Zone:** `Chinese (Simplified)_China.utf8` (`LC_NUMERIC=C`) / `Asia/Singapore`
* **Attached Packages:**
  * `lavaan` `0.7-4`
  * `tidyverse` `2.0.0` (`ggplot2` `4.0.5`, `dplyr` `1.2.1`, `tidyr` `1.3.2`, `readr` `2.2.0`, `tibble` `3.3.1`, `purrr` `1.3.0`, `stringr` `1.6.0`, `forcats` `1.0.1`, `lubridate` `1.9.5`)
* **Namespace Package:** `parallel` `4.6.2`
* **Random Seed:** `set.seed(20270104)` (called once outside the simulation loop in `01_simulate_data.R`)
* **Recorded Runtimes:** `01_simulate_data.R` = `79.2 s`; `02_run_invariance.R` = `17.34 min` wall-clock (single-threaded MLR, 5,400 fits)

---

## How to Reproduce

All scripts use relative paths and **must be executed from the repository root directory**.

1. **Install required R packages** (if not already installed):
   ```r
   install.packages(c("lavaan", "tidyverse"))
   ```
2. **Run the pipeline in order from the repository root:**
   ```r
   # Step 1: Generate synthetic datasets (~79 s)
   source("01_simulate_data.R", encoding = "UTF-8")

   # Step 2: Run 5,400 MGCFA MLR fits (~17 min, single-threaded)
   source("02_run_invariance.R", encoding = "UTF-8")

   # Step 3: Build APA summary table and regenerate 300 dpi figures (~a few seconds)
   source("03_visualize_results.R", encoding = "UTF-8")
   ```
   *(Command-line alternative from a shell in the repository root: `Rscript 01_simulate_data.R`, then `Rscript 02_run_invariance.R`, then `Rscript 03_visualize_results.R`.)*

**Quick partial checks:**
* To skip data generation and verify only model estimation, start at Step 2 using the archived `data/simulated_datasets.rds`.
* To regenerate only the figures and APA summary table, run Step 3 using `results/summary_rates.csv`.
* Using `encoding = "UTF-8"` is recommended for `03_visualize_results.R` because plot labels contain Unicode symbols (`Δ`, `→`, `−`, `≤`, `≥`).

*Expected `C07` 100-replication fidelity check:* Group 1 `SD(x4) = 1.01`, `r(x1, x4) = 0.441` (theoretical `0.447`); Group 2 `SD(x4) = 1.02`, `r(x1, x4) = 0.194` (theoretical `0.191`).

---

## Data Statement

All data in this repository are **100% synthetic**, generated programmatically via `lavaan::simulateData()` with fixed random seed `20270104`. No human participants were recruited, no empirical survey responses are included, and institutional ethics approval was not required.

---

## Citation

GitHub reads `CITATION.cff` automatically for the **Cite this repository** button. You can also use the BibTeX entry below:

```bibtex
@software{que2026mgcfa,
  author  = {Que, Zihan},
  title   = {{MGCFA-Invariance-Simulation}: Mixed Duplicate and Straightlining Contamination Masks Localized Measurement Noninvariance Under Fixed Fit-Index Cutoffs},
  year    = {2026},
  version = {1.0.0},
  url     = {https://github.com/Euraka22Q/MGCFA-Invariance-Simulation},
  note    = {R simulation scripts, synthetic datasets, summary tables, and figures (seed = 20270104)}
}
```

---

## License

* **Code (`*.R`):** Released under the [MIT License](LICENSE).
* **Documentation, Figures, and Synthetic Outputs (`README.md`, `figures/*.png`, `data/*`, `results/*`):** Released under [Creative Commons Attribution 4.0 International (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/) unless otherwise noted.
