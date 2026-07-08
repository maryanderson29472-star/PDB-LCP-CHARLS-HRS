################################################################################
# phase1_hrs_robustness.R
# HRS robustness: unified direction, per-SD continuous, Fine-Gray, alt CI
# 将 HRS 结果统一为 High Burden vs Stable Low, HR > 1
################################################################################

library(tidyverse)
library(survival)
library(broom)

message("═══ Phase 1e: HRS Robustness ═══")

# ── Paths ────────────────────────────────────────────────────────────────────
HRS_RDATA <- file.path("F:", "CHARLS_Project", "output", "hrs_validation_results.RData")
OUT_DIR   <- file.path("F:", "CHARLS_Project", "output", "主论文", "v5_sensitivity")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ── Load HRS data ────────────────────────────────────────────────────────────
load(HRS_RDATA)

cat(sprintf("HRS data loaded: N=%d\n", nrow(df)))
cat(sprintf("Columns: %s\n", paste(names(df), collapse = ", ")))

# Determine which class is Stable Low (lower PDB at W2)
class_pdb <- df %>%
  group_by(traj_class) %>%
  summarise(
    n = n(),
    pdb_w2_mean = mean(pdb_index_w2, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  arrange(pdb_w2_mean)

cat("\nClass PDB means:\n")
print(class_pdb)

low_class <- as.character(class_pdb$traj_class[1])
hi_class  <- as.character(class_pdb$traj_class[2])

# Create unified direction: High Burden as exposed (HR > 1)
df <- df %>%
  mutate(
    traj_high = case_when(
      as.character(traj_class) == hi_class ~ 1L,
      as.character(traj_class) == low_class ~ 0L,
      TRUE ~ NA_integer_
    ),
    # Also keep the original direction for reference
    traj_low_vs_high = case_when(
      as.character(traj_class) == low_class ~ "Stable Low",
      as.character(traj_class) == hi_class ~ "High Burden",
      TRUE ~ NA_character_
    ),
    traj_low_vs_high = factor(traj_low_vs_high, levels = c("Stable Low", "High Burden"))
  )

cat(sprintf("\nHigh Burden n=%d (%.1f%%), Stable Low n=%d (%.1f%%)\n",
            sum(df$traj_high == 1, na.rm = TRUE),
            100 * mean(df$traj_high == 1, na.rm = TRUE),
            sum(df$traj_high == 0, na.rm = TRUE),
            100 * mean(df$traj_high == 0, na.rm = TRUE)))

# ── 1. Unified Cox: High Burden vs Stable Low (same direction as CHARLS) ─────
message("\n─── 1. Unified Cox: High vs Low (HR > 1) ───")

# Model 2 equivalent (demographic-adjusted)
cox_unified <- coxph(
  Surv(surv_time, surv_status == 1) ~ traj_high + age_z + female + edu_category,
  data = df
)
s_u <- summary(cox_unified)
cat(sprintf("  Unified HR = %.3f [%.3f, %.3f], p=%.4f\n",
            s_u$conf.int["traj_high", "exp(coef)"],
            s_u$conf.int["traj_high", "lower .95"],
            s_u$conf.int["traj_high", "upper .95"],
            s_u$coefficients["traj_high", "Pr(>|z|)"]))

# Full adjustment
cox_full <- coxph(
  Surv(surv_time, surv_status == 1) ~ traj_high + age_z + female + edu_category +
    smoke_ever + bmi_z + hypertension + diabetes + heart_disease,
  data = df
)
s_f <- summary(cox_full)

# ── Check what covariates are available ──
needed <- c("surv_time", "surv_status", "traj_high", "age_z", "female",
            "edu_category", "smoke_ever", "bmi_z", "hypertension", "diabetes",
            "heart_disease", "stroke_hist", "pdb_index_w2", "pdb_index_w1",
            "incident_ci")
for (n in needed) {
  cat(sprintf("  %s: %s\n", n, ifelse(n %in% names(df), "YES", "MISSING")))
}

# ── 2. Continuous PDB per-SD ─────────────────────────────────────────────────
message("\n─── 2. Continuous PDB per-SD ───")

# Baseline PDB (W2 = analytical baseline)
cox_pdb_cont <- coxph(
  Surv(surv_time, surv_status == 1) ~ pdb_index_w2 + age_z + female + edu_category +
    smoke_ever + bmi_z + hypertension + diabetes + heart_disease,
  data = df
)
s_pc <- summary(cox_pdb_cont)
cat(sprintf("  Per-SD PDB (baseline): HR = %.3f [%.3f, %.3f], p=%.4f\n",
            s_pc$conf.int[1, "exp(coef)"],
            s_pc$conf.int[1, "lower .95"],
            s_pc$conf.int[1, "upper .95"],
            s_pc$coefficients[1, "Pr(>|z|)"]))

# ── 3. Fine-Gray competing risk ──────────────────────────────────────────────
message("\n─── 3. Fine-Gray (death competing) ───")

library(cmprsk)
fg <- crr(
  ftime = df$surv_time,
  fstatus = df$surv_status,  # 1=CI, 2=death
  cov1 = model.matrix(~ traj_high + age_z + female + edu_category, data = df)[, -1],
  failcode = 1,
  cencode = 0
)
fg_hr <- exp(fg$coef[1])
fg_ci <- exp(fg$coef[1] + c(-1.96, 1.96) * sqrt(fg$var[1, 1]))
cat(sprintf("  Fine-Gray SHR = %.3f [%.3f, %.3f]\n", fg_hr, fg_ci[1], fg_ci[2]))

# ── 4. Alternative CI definition in HRS ─────────────────────────────────────
message("\n─── 4. HRS alternative CI ───")

# Check if baseline cognition is available
if ("cogtot_w2" %in% names(df)) {
  cox_cogadj <- coxph(
    Surv(surv_time, surv_status == 1) ~ traj_high + age_z + female + edu_category +
      cogtot_w2,
    data = df
  )
  s_ca <- summary(cox_cogadj)
  cat(sprintf("  +Baseline cognition: HR = %.3f [%.3f, %.3f], p=%.4f\n",
              s_ca$conf.int[1, "exp(coef)"],
              s_ca$conf.int[1, "lower .95"],
              s_ca$conf.int[1, "upper .95"],
              s_ca$coefficients[1, "Pr(>|z|)"]))
}

# ── 5. Continuous PDB per tertile ────────────────────────────────────────────
message("\n─── 5. PDB per tertile ───")

df <- df %>%
  mutate(
    pdb_tertile = factor(ntile(pdb_index_w2, 3), levels = 1:3,
                         labels = c("Low PDB", "Medium PDB", "High PDB")),
    pdb_tertile = relevel(pdb_tertile, ref = "Low PDB")
  )

cox_tert <- coxph(
  Surv(surv_time, surv_status == 1) ~ pdb_tertile + age_z + female + edu_category,
  data = df
)
s_tert <- summary(cox_tert)
cat("  PDB tertile HR:\n")
for (i in seq_len(nrow(s_tert$conf.int))) {
  cat(sprintf("    %s: HR=%.3f [%.3f, %.3f]\n",
              rownames(s_tert$conf.int)[i],
              s_tert$conf.int[i, "exp(coef)"],
              s_tert$conf.int[i, "lower .95"],
              s_tert$conf.int[i, "upper .95"]))
}

# ── 6. HRS Fine-Gray (full model) ───────────────────────────────────────────
message("\n─── 6. HRS Fine-Gray full ───")

# Complete cases for full FG
fg_vars <- c("surv_time", "surv_status", "traj_high", "age_z", "female",
             "edu_category", "smoke_ever", "bmi_z", "hypertension",
             "diabetes", "heart_disease")
fg_df <- df[complete.cases(df[, fg_vars]), ]
cat(sprintf("\n  FG full: complete cases = %d / %d\n", nrow(fg_df), nrow(df)))

fg_full <- crr(
  ftime = fg_df$surv_time,
  fstatus = fg_df$surv_status,
  cov1 = model.matrix(~ traj_high + age_z + female + edu_category +
                        smoke_ever + bmi_z + hypertension + diabetes +
                        heart_disease, data = fg_df)[, -1],
  failcode = 1,
  cencode = 0
)
fg_names <- names(fg_full$coef)
traj_idx <- grep("traj_high", fg_names)[1]
fg_full_hr <- exp(fg_full$coef[traj_idx])
fg_full_ci <- exp(fg_full$coef[traj_idx] + c(-1.96, 1.96) * sqrt(fg_full$var[traj_idx, traj_idx]))
cat(sprintf("  FG full: SHR=%.3f [%.3f, %.3f]\n", fg_full_hr, fg_full_ci[1], fg_full_ci[2]))

# ── 7. Save results ──────────────────────────────────────────────────────────
hrs_results <- list(
  cox_unified = s_u,
  cox_full = s_f,
  cox_pdb_cont = s_pc,
  cox_cogadj = if (exists("s_ca")) s_ca else NULL,
  cox_tert = s_tert,
  fg_crude = fg,
  fg_full = fg_full
)
save(hrs_results, file = file.path(OUT_DIR, "hrs_robustness_results.RData"))

# Create summary table
hrs_summary <- bind_rows(
  tibble(
    Analysis = "Trajectory: High vs Low (demographic)",
    HR = exp(s_u$coef["traj_high"]),
    Lower = s_u$conf.int["traj_high", "lower .95"],
    Upper = s_u$conf.int["traj_high", "upper .95"],
    P = s_u$coefficients["traj_high", "Pr(>|z|)"]
  ),
  tibble(
    Analysis = "Trajectory: High vs Low (full adj)",
    HR = exp(s_f$coef["traj_high"]),
    Lower = s_f$conf.int["traj_high", "lower .95"],
    Upper = s_f$conf.int["traj_high", "upper .95"],
    P = s_f$coefficients["traj_high", "Pr(>|z|)"]
  ),
  tibble(
    Analysis = "PDB per-SD (continuous)",
    HR = exp(s_pc$coef[1]),
    Lower = s_pc$conf.int[1, "lower .95"],
    Upper = s_pc$conf.int[1, "upper .95"],
    P = s_pc$coefficients[1, "Pr(>|z|)"]
  ),
  tibble(
    Analysis = "Fine-Gray (death competing)",
    HR = fg_hr,
    Lower = fg_ci[1],
    Upper = fg_ci[2],
    P = NA
  ),
  tibble(
    Analysis = "Fine-Gray full (death competing)",
    HR = fg_full_hr,
    Lower = fg_full_ci[1],
    Upper = fg_full_ci[2],
    P = NA
  )
)

if (exists("s_ca") && !is.null(s_ca)) {
  hrs_summary <- bind_rows(
    hrs_summary,
    tibble(
      Analysis = "Trajectory + baseline cognition",
      HR = exp(s_ca$coef[1]),
      Lower = s_ca$conf.int[1, "lower .95"],
      Upper = s_ca$conf.int[1, "upper .95"],
      P = s_ca$coefficients[1, "Pr(>|z|)"]
    )
  )
}

write.csv(hrs_summary, file.path(OUT_DIR, "hrs_robustness_summary.csv"), row.names = FALSE)
cat("\nHRS robustness summary:\n")
print(hrs_summary %>% mutate(across(where(is.numeric), ~ round(., 3))))

message("\n═══ HRS robustness complete! ═══")
