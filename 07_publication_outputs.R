################################################################################
# 07_publication_outputs.R
# Publication-ready outputs: Table 2 (Cox summary) and Figure 2 (Forest plot)
# Lancet-style for PDB trajectory → incident cognitive impairment
#
# Pipeline:
#   1. Extract pooled HR/CI/p via summary(pool()) with Rubin's Rules
#   2. Build formatted Table 2 (CSV + Markdown)
#   3. Build Lancet-style forest plot (PDF + TIFF @ 300 DPI)
################################################################################

library(tidyverse)
library(mice)     # for summary.mipo S3 dispatch on restored mipo objects
library(ggsci)

# ── 1. Load pooled Cox results ─────────────────────────────────────────────
message("═══ 07_publication_outputs.R ═══")
load(file.path("F:", "CHARLS_Project", "output", "cox_pooled_results.RData"))
# cox_results loaded: list(m1, m2, m3, hr_m1, hr_m2, hr_m3, cox_m3_1, zph)

# Restore mipo class lost during nested save/load inside list
for (nm in c("m1", "m2", "m3")) {
  if (!inherits(cox_results[[nm]], "mipo")) {
    class(cox_results[[nm]]) <- c("mipo", "list")
  }
}

# ── 2. Extract pooled HR/CIs from Rubin's Rules → plot_data ───────────────
extract_traj <- function(pool_obj, model_label) {
  # summary(pool()) returns matrix with numeric rownames; never assign them
  s <- summary(pool_obj, conf.int = TRUE, exponentiate = TRUE)
  term_names <- as.character(pool_obj$pooled$term)

  # Keep only traj_class rows (by index into term_names)
  idx <- grep("Class_", term_names)
  s <- s[idx, , drop = FALSE]

  # Map raw term names to clean labels
  class_label <- ifelse(
    grepl("Class_2", term_names[idx]),
    "Class 2 (Stable Low) vs Class 1 (Escalating Burden)",
    "Class 3 (High Declining) vs Class 1 (Escalating Burden)"
  )

  data.frame(
    Trajectory_Class = class_label,
    Model = factor(
      model_label,
      levels = c("Model 1 (Crude)", "Model 2 (Demographics)",
                 "Model 3 (Fully Adjusted)")
    ),
    estimate = as.numeric(s[, "estimate"]),
    ci_low   = as.numeric(s[, "2.5 %"]),
    ci_high  = as.numeric(s[, "97.5 %"]),
    p.value  = as.numeric(s[, "p.value"]),
    stringsAsFactors = FALSE,
    row.names = NULL
  )
}

plot_data <- rbind(
  extract_traj(cox_results$m1, "Model 1 (Crude)"),
  extract_traj(cox_results$m2, "Model 2 (Demographics)"),
  extract_traj(cox_results$m3, "Model 3 (Fully Adjusted)")
)

cat("\n  Plot data extracted (Rubin's Rules):\n")
print(plot_data, row.names = FALSE)

# ── 2b. Extract gender-stratified HRs for Figure 5 ─────────────────────────
extract_gender_traj <- function(pool_obj, gender_label, model_label) {
  s <- summary(pool_obj, conf.int = TRUE, exponentiate = TRUE)
  term_names <- as.character(pool_obj$pooled$term)
  idx <- grep("Class_", term_names)
  if (length(idx) == 0) {
    warning(sprintf("No Class_ terms found for %s %s", gender_label, model_label))
    return(NULL)
  }
  s <- s[idx, , drop = FALSE]
  class_label <- ifelse(
    grepl("Class_2", term_names[idx]),
    "Class 2 (Stable Low)",
    "Class 3 (High Declining)"
  )
  data.frame(
    Gender = gender_label,
    Trajectory_Class = class_label,
    Model = factor(model_label,
      levels = c("M1 (Crude)", "M2 (Demographics)", "M3 (Fully Adjusted)")),
    estimate = as.numeric(s[, "estimate"]),
    ci_low   = as.numeric(s[, "2.5 %"]),
    ci_high  = as.numeric(s[, "97.5 %"]),
    p.value  = as.numeric(s[, "p.value"]),
    stringsAsFactors = FALSE, row.names = NULL
  )
}

# Restore mipo class for gender models
for (nm in c("female_m1", "female_m2", "female_m3",
             "male_m1", "male_m2", "male_m3", "int_pool")) {
  if (!is.null(cox_results[[nm]]) && !inherits(cox_results[[nm]], "mipo")) {
    class(cox_results[[nm]]) <- c("mipo", "list")
  }
}

gender_plot_data <- rbind(
  extract_gender_traj(cox_results$female_m1, "Female", "M1 (Crude)"),
  extract_gender_traj(cox_results$female_m2, "Female", "M2 (Demographics)"),
  extract_gender_traj(cox_results$female_m3, "Female", "M3 (Fully Adjusted)"),
  extract_gender_traj(cox_results$male_m1,   "Male",   "M1 (Crude)"),
  extract_gender_traj(cox_results$male_m2,   "Male",   "M2 (Demographics)"),
  extract_gender_traj(cox_results$male_m3,   "Male",   "M3 (Fully Adjusted)")
)

cat("\n  Gender-stratified data extracted:\n")
print(gender_plot_data, row.names = FALSE)

# Save gender data for Figure 5 script
save(gender_plot_data, file = file.path("F:", "CHARLS_Project", "output",
                                         "gender_stratified_data.RData"))
message("✓ Gender-stratified data saved to output/gender_stratified_data.RData")

# ── 3. Table 2 — Formatted Cox results ─────────────────────────────────────
fmt_p <- function(p) {
  ifelse(p < 0.001, "<0.001", sprintf("%.4f", p))
}

fmt_hr_ci <- function(hr, lo, hi) {
  sprintf("%.2f (%.2f–%.2f)", hr, lo, hi)
}

# Build long-format table
table2 <- plot_data %>%
  mutate(
    HR_CI = fmt_hr_ci(estimate, ci_low, ci_high),
    p_fmt = fmt_p(p.value)
  ) %>%
  select(Model, Trajectory_Class, HR_CI, p_fmt)

# Save CSV
output_dir <- file.path("F:", "CHARLS_Project", "output")
write.csv(table2, file.path(output_dir, "Table2_Cox_Formatted.csv"),
          row.names = FALSE)

# Print markdown table (wide format for readability)
table2_wide <- plot_data %>%
  mutate(
    HR_CI = fmt_hr_ci(estimate, ci_low, ci_high),
    p_fmt = fmt_p(p.value)
  ) %>%
  select(Trajectory_Class, Model, HR_CI, p_fmt) %>%
  pivot_wider(
    id_cols = Trajectory_Class,
    names_from = Model,
    values_from = c(HR_CI, p_fmt),
    names_sep = " | "
  )

cat("\n═══════════════════════════════════════════════════════════════════════════════════════\n")
cat("  Table 2 — Pooled Cox PH Results: PDB Trajectory Class → Incident Cognitive Impairment\n")
cat("═══════════════════════════════════════════════════════════════════════════════════════\n\n")

# Manual clean markdown table
cat("| Trajectory Class | Model 1 HR (95% CI) | p | Model 2 HR (95% CI) | p | Model 3 HR (95% CI) | p |\n")
cat("|:---|---:|:---:|---:|:---:|---:|:---:|\n")

for (i in seq_len(nrow(table2_wide))) {
  r <- table2_wide[i, ]
  # Each row: Trajectory_Class | HR_CI_Model1 | p_Model1 | HR_CI_Model2 | p_Model2 | HR_CI_Model3 | p_Model3
  m1_hr <- r[["HR_CI | Model 1 (Crude)"]]
  m1_p  <- r[["p_fmt | Model 1 (Crude)"]]
  m2_hr <- r[["HR_CI | Model 2 (Demographics)"]]
  m2_p  <- r[["p_fmt | Model 2 (Demographics)"]]
  m3_hr <- r[["HR_CI | Model 3 (Fully Adjusted)"]]
  m3_p  <- r[["p_fmt | Model 3 (Fully Adjusted)"]]

  cat(sprintf("| %s | %s | %s | %s | %s | %s | %s |\n",
              r$Trajectory_Class, m1_hr, m1_p, m2_hr, m2_p, m3_hr, m3_p))
}

cat("\n**Reference:** Class 1 (Escalating Burden)\n\n")
cat("**Model specifications:**\n")
cat("  - **Model 1 (Crude):** Trajectory class only\n")
cat("  - **Model 2 (+Demographics):** Age, Sex, Education, Marital Status,\n")
cat("    Rural Residence, Household Wealth\n")
cat("  - **Model 3 (Fully Adjusted):** Model 2 + BMI, Smoking, Alcohol,\n")
cat("    Hypertension, Diabetes, Heart Disease, Hearing, Vision,\n")
cat("    IADL Limitations, Baseline Cognition\n\n")
cat(sprintf("  N = 4093, Incident CI events = 1753, Imputations m = 30\n"))

# ── 3b. Table SX — Gender-stratified Cox results (Supplementary) ─────────────
cat("\n  Generating gender-stratified supplementary table...\n")

gender_table <- gender_plot_data %>%
  mutate(
    HR_CI = sprintf("%.2f (%.2f–%.2f)", estimate, ci_low, ci_high),
    p_fmt = ifelse(p.value < 0.001, "<0.001", sprintf("%.4f", p.value))
  ) %>%
  select(Gender, Trajectory_Class, Model, HR_CI, p_fmt) %>%
  arrange(Gender, Trajectory_Class, Model)

write.csv(gender_table,
          file.path(output_dir, "Table_S_Gender_Stratified_Cox.csv"),
          row.names = FALSE)
message("✓ Gender-stratified supplementary table saved")

# ── 4. Figure 2 — Lancet-style Forest Plot ────────────────────────────────
cat("\n  Rendering Forest Plot (Figure 2)...\n")

# Short model labels for the legend
plot_data$Model_short <- factor(
  plot_data$Model,
  levels = c("Model 1 (Crude)", "Model 2 (Demographics)", "Model 3 (Fully Adjusted)"),
  labels = c("Model 1 (Crude)", "Model 2 (+Demo.)", "Model 3 (Full)")
)

p <- ggplot(plot_data, aes(
  x     = estimate,
  y     = Trajectory_Class,
  xmin  = ci_low,
  xmax  = ci_high,
  color = Model_short
)) +
  geom_pointrange(
    position = position_dodge(width = 0.6),
    linewidth = 0.5,
    size     = 1.2
  ) +
  geom_vline(
    xintercept = 1.0,
    linetype   = "dashed",
    color      = "grey50",
    linewidth  = 0.5
  ) +
  scale_x_continuous(
    trans  = "log10",
    breaks = c(0.5, 0.75, 1.0, 1.5, 2.0),
    labels = c("0.50", "0.75", "1.00", "1.50", "2.00")
  ) +
  ggsci::scale_color_nejm() +
  theme_classic(base_size = 11) +
  theme(
    text              = element_text(family = "sans"),
    axis.title        = element_text(size = 10.5),
    axis.text         = element_text(size = 9.5),
    axis.ticks.length = unit(0.15, "cm"),
    legend.position   = "bottom",
    legend.title      = element_blank(),
    legend.text       = element_text(size = 9.5),
    panel.grid.major.x = element_blank(),
    panel.grid.minor.x = element_blank(),
    plot.margin       = margin(12, 20, 12, 12)
  ) +
  labs(
    x = "Hazard Ratio (95% Confidence Interval)",
    y = "PDB Trajectory Classes (Ref: Class 1 — Escalating Burden)"
  )

# Export: PDF (vector)
pdf_path <- file.path(output_dir, "Figure2_ForestPlot.pdf")
ggsave(pdf_path, plot = p, width = 7.5, height = 4.5,
       device = "pdf", dpi = 300)
message(sprintf("✓ PDF saved: %s", pdf_path))

# Export: TIFF (300 DPI, LZW compression for Lancet submission)
tiff_path <- file.path(output_dir, "Figure2_ForestPlot.tiff")
ggsave(tiff_path, plot = p, width = 7.5, height = 4.5,
       device = "tiff", dpi = 300, compression = "lzw")
message(sprintf("✓ TIFF saved: %s", tiff_path))

cat("\n═══════════════════════════════════════════════════════════════\n")
cat("  Figure 2 exported:\n")
cat(sprintf("    PDF:  %s\n", pdf_path))
cat(sprintf("    TIFF: %s\n", tiff_path))
cat("  Dimensions: 7.5 × 4.5 inches @ 300 DPI\n")
cat("  Palette: NEJM (ggsci::scale_color_nejm)\n")
cat("═══════════════════════════════════════════════════════════════\n")

cat("\n═══ Script complete ═══\n")
