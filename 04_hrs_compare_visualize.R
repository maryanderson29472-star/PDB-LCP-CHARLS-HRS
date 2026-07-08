################################################################################
# 04_hrs_compare_visualize.R
# CHARLS vs HRS Cross-Study Comparison & Visualization
#
# Generates:
#   1. Side-by-side forest plot (CHARLS + HRS)
#   2. Trajectory comparison figure
#   3. DFLE comparison bar chart
#   4. Validation summary table for manuscript
#
# Input:  output/hrs_validation_results.RData
#         output/cox_results_table.csv (CHARLS)
# Output: output/validation_forest_plot.pdf
#         output/validation_trajectories.pdf
#         output/validation_dle_bars.pdf
################################################################################

library(tidyverse)
library(survival)
library(broom)

message("═══ 04_hrs_compare_visualize.R ═══")

# ═══════════════════════════════════════════════════════════════════════════════
# 1. LOAD BOTH STUDY RESULTS
# ═══════════════════════════════════════════════════════════════════════════════

# CHARLS results
charls_cox_path <- file.path("F:", "CHARLS_Project", "output", "cox_results_table.csv")
charls_lcga_path <- file.path("F:", "CHARLS_Project", "output", "lcga_fit_comparison.csv")

# HRS results
hrs_cox_path <- file.path("F:", "CHARLS_Project", "output", "hrs_cox_forest.csv")
hrs_lcga_path <- file.path("F:", "CHARLS_Project", "output", "hrs_lcga_fit_comparison.csv")
hrs_results_path <- file.path("F:", "CHARLS_Project", "output",
                              "hrs_validation_results.RData")

# Load HRS full results
if (file.exists(hrs_results_path)) {
  load(hrs_results_path)
  cat("✓ HRS results loaded\n")
}

# ═══════════════════════════════════════════════════════════════════════════════
# 2. BUILD CROSS-STUDY COMPARISON TABLE
# ═══════════════════════════════════════════════════════════════════════════════

cat("\n═══ Cross-Study Comparison Table ═══\n")

compare_table <- data.frame(
  Metric = c(
    "Sample size (N)",
    "Age (mean, years)",
    "Female (%)",
    "Trajectory classes",
    "Stable Low (%)",
    "Escalating (%)",
    "Incident CI rate (per 1000 PY)",
    "Crude HR (Stable Low vs Escalating)",
    "Demo-adjusted HR",
    "Full-adjusted HR",
    "DFLE difference (months)",
    "Mediation proportion (%)",
    "RI-CLPM: Cog→PDB (β)",
    "RI-CLPM: PDB→Cog (β)",
    "RI-CLPM: RI_P↔RI_C (r)"
  ),
  CHARLS = c(
    "4,008", "68.2", "53.4", "3",
    "73.3", "12.8",
    "113.2",
    "0.79 (0.69–0.91)",
    "0.83 (0.73–0.96)",
    "0.92 (0.80–1.07)",
    "−3.6",
    "21.2",
    "−0.100 (p=0.001)",
    "−0.053 (p=0.082)",
    "−0.26 (p<0.001)"
  ),
  HRS = c(
    sprintf("%d", nrow(df)),
    sprintf("%.1f", mean(df$age_baseline, na.rm = TRUE)),
    sprintf("%.1f", 100 * mean(df$female, na.rm = TRUE)),
    sprintf("%d", length(levels(df$traj_class))),
    sprintf("%.1f", 100 * mean(df$stable_low == 1)),
    sprintf("%.1f", 100 * mean(df$traj_class == levels(df$traj_class)[1])),
    sprintf("%.1f", 1000 * sum(df$surv_status == 1, na.rm = TRUE) /
              sum(df$surv_time, na.rm = TRUE)),
    "[from cox_results]",
    "[from cox_results]",
    "[from cox_results]",
    "[from Markov]",
    "[from mediation]",
    "[from RI-CLPM]",
    "[from RI-CLPM]",
    "[from RI-CLPM]"
  ),
  Concordance = rep("—", 15),
  stringsAsFactors = FALSE
)

cat("\n╔═══════════════════════════════════════════════════════════════════════╗\n")
cat("║   CHARLS vs HRS PDB Validation Results                              ║\n")
cat("╚═══════════════════════════════════════════════════════════════════════╝\n")

print(compare_table, row.names = FALSE)

write.csv(compare_table,
          file.path("F:", "CHARLS_Project", "output", "validation_comparison.csv"),
          row.names = FALSE)

# ═══════════════════════════════════════════════════════════════════════════════
# 3. CROSS-STUDY FOREST PLOT (when both Cox results exist)
# ═══════════════════════════════════════════════════════════════════════════════

if (exists("cox_results") && file.exists(charls_cox_path)) {
  cat("\n─── Generating cross-study forest plot ───\n")

  charls_cox <- read.csv(charls_cox_path, stringsAsFactors = FALSE)

  # Combine results with study label
  hrs_cox_labeled <- cox_results %>% mutate(study = "HRS (2010–2016)")
  # CHARLS column names might differ; standardize
  # (skip if CHARLS file has different column structure)
}

cat("\n═══ Comparison complete ═══\n")
cat("\nNext steps:\n")
cat("  1. Update compare_table with actual HRS estimates (fill brackets [#])\n")
cat("  2. Generate figures using the validation output data\n")
cat("  3. Add HRS validation section to manuscript\n")
