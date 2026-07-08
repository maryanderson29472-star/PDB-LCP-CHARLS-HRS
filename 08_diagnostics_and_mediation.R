################################################################################
# 08_diagnostics_and_mediation.R
# Investigates HR attenuation for traj_class from Model 2 to Model 3.
#
# Step 1 — Multicollinearity (VIF) on Model 3 Cox PH, first imputation
# Step 2 — Causal Mediation Analysis (Class 1 vs Class 2, mediator = IADL)
################################################################################

library(tidyverse)
library(survival)
library(mice)
library(car)

message("═══ 08_diagnostics_and_mediation.R ═══")

# ── 0. Load data ───────────────────────────────────────────────────────────
load(file.path("F:", "CHARLS_Project", "data", "mice_imputed_data.RData"))
# clean_df, impute_vars, mice_out loaded

# ── 1. Prepare first-imputation complete dataset ───────────────────────────
message("Preparing first-imputation dataset...")
df1 <- complete(mice_out, 1)

# Embed non-missing covariates (same as 06_pooled_cox_models.R)
df1$age_baseline <- clean_df$age_baseline
df1$female       <- ifelse(clean_df$gender == 2, 1L, 0L)
df1$edu_yrs      <- clean_df$edu_category

# surv_status was stored as factor — convert to numeric binary (0/1)
# No competing deaths in cohort, so safe to treat as binary
df1$surv_binary <- ifelse(as.character(df1$surv_status) == "1", 1L, 0L)

# Convert categorical imputed variables from factor to numeric where needed
# for the Cox model (survival package expects numeric for binary)
df1$r3smokev <- as.numeric(as.character(df1$r3smokev))
df1$r3drinkl <- as.numeric(as.character(df1$r3drinkl))
# Keep disease vars as numeric binary to match original coding
df1$r3hibpe  <- as.numeric(as.character(df1$r3hibpe))
df1$r3diabe  <- as.numeric(as.character(df1$r3diabe))
df1$r3hearte <- as.numeric(as.character(df1$r3hearte))
df1$r3mstat_married <- as.numeric(as.character(df1$r3mstat_married))
df1$r3rural2 <- as.numeric(as.character(df1$r3rural2))

# Hearing and vision are ordinal factors — keep as numeric for VIF simplicity
df1$hearing_poor <- as.numeric(as.character(df1$hearing_poor))
df1$vision_poor  <- as.numeric(as.character(df1$vision_poor))

# traj_class factor — ensure levels are clean
df1$traj_class <- factor(as.character(df1$traj_class))

cat(sprintf("\n  Dataset: N = %d, Events = %d (%.1f%%)\n",
            nrow(df1), sum(df1$surv_binary),
            100 * mean(df1$surv_binary)))

cat("  traj_class distribution:\n")
print(table(df1$traj_class))

# ═══════════════════════════════════════════════════════════════════════════
# STEP 1: Multicollinearity Diagnostics (VIF)
# ═══════════════════════════════════════════════════════════════════════════

cat("\n═══════════════════════════════════════════════════════════════\n")
cat("  STEP 1: Variance Inflation Factor (VIF) Diagnostics\n")
cat("  Model 3 Cox PH — First Imputed Dataset\n")
cat("═══════════════════════════════════════════════════════════════\n")

cox_m3 <- coxph(
  Surv(surv_time_months, surv_binary) ~
    relevel(traj_class, ref = "Class_1") +
    age_baseline + female + edu_yrs +
    r3mstat_married + r3rural2 + h3atotf +
    r3mbmi + r3smokev + r3drinkl +
    r3hibpe + r3diabe + r3hearte +
    hearing_poor + vision_poor + r3iadla + cog3,
  data = df1
)

# VIF — car::vif returns GVIF for multi-level terms
vif_out <- car::vif(cox_m3)

cat("\n  Variance Inflation Factors (Model 3):\n")
cat(sprintf("  %-30s %-10s %-10s %-15s\n",
            "Variable", "GVIF", "Df", "GVIF^(1/(2*Df))"))
cat("  " %>% paste0(rep("─", 70), collapse = "") %>% cat("\n"))

for (i in seq_len(nrow(vif_out))) {
  gvif <- vif_out[i, "GVIF"]
  df   <- vif_out[i, "Df"]
  adj  <- vif_out[i, "GVIF^(1/(2*Df))"]
  cat(sprintf("  %-30s %-10.3f %-10d %-15.3f\n",
              rownames(vif_out)[i], gvif, df, adj))
}

# Check for problematic VIF (> 3.0 using adjusted GVIF)
max_vif <- max(vif_out[, "GVIF^(1/(2*Df))"], na.rm = TRUE)
cat(sprintf("\n  Maximum GVIF^(1/(2*Df)): %.3f\n", max_vif))
if (max_vif < 3.0) {
  cat("  ✓ No multicollinearity concern (all VIF < 3.0)\n")
  cat("  → Attenuation is NOT a statistical artifact; proceed to mediation.\n")
} else {
  cat("  ⚠ Possible multicollinearity detected (VIF >= 3.0)\n")
}

# ═══════════════════════════════════════════════════════════════════════════
# STEP 2: Causal Mediation Analysis (Class 1 vs Class 2, mediator = r3iadla)
# ═══════════════════════════════════════════════════════════════════════════

cat("\n═══════════════════════════════════════════════════════════════\n")
cat("  STEP 2: Causal Mediation Analysis\n")
cat("  Exposure:  Class 1 (Escalating Burden) vs Class 2 (Stable Low)\n")
cat("  Mediator:  IADL Limitations (r3iadla)\n")
cat("  Outcome:   Incident Cognitive Impairment (binary)\n")
cat("═══════════════════════════════════════════════════════════════\n")

# Restrict to Class 1 & Class 2 only
df_subset <- df1[as.character(df1$traj_class) %in% c("Class_1", "Class_2"), ]
df_subset$exposure_bin <- ifelse(
  as.character(df_subset$traj_class) == "Class_1", 1L, 0L
)

cat(sprintf("\n  Mediation subset: N = %d (Class 1 = %d, Class 2 = %d)\n",
            nrow(df_subset),
            sum(df_subset$exposure_bin == 1),
            sum(df_subset$exposure_bin == 0)))

# --- Mediator model (linear: IADL ~ exposure + covariates) ---
med_fit <- lm(
  r3iadla ~ exposure_bin + age_baseline + female + edu_yrs +
    r3mstat_married + r3rural2 + h3atotf +
    r3mbmi + r3smokev + r3drinkl +
    r3hibpe + r3diabe + r3hearte +
    hearing_poor + vision_poor + cog3,
  data = df_subset
)

cat("\n  Mediator model (IADL ~ exposure + covariates):\n")
med_summary <- summary(med_fit)
cat(sprintf("  R-squared: %.4f\n", med_summary$r.squared))
cat(sprintf("  Exposure coefficient (a path): %.4f (SE = %.4f, p = %.4f)\n",
            coef(med_fit)["exposure_bin"],
            summary(med_fit)$coefficients["exposure_bin", "Std. Error"],
            summary(med_fit)$coefficients["exposure_bin", "Pr(>|t|)"]))

# --- Outcome model (logistic: CI ~ exposure + IADL + covariates) ---
out_fit <- glm(
  surv_binary ~ exposure_bin + r3iadla + age_baseline + female + edu_yrs +
    r3mstat_married + r3rural2 + h3atotf +
    r3mbmi + r3smokev + r3drinkl +
    r3hibpe + r3diabe + r3hearte +
    hearing_poor + vision_poor + cog3,
  family = binomial("logit"),
  data = df_subset
)

cat("\n  Outcome model (CI ~ exposure + IADL + covariates):\n")
out_summary <- summary(out_fit)
cat(sprintf("  IADL coefficient (b path): %.4f (SE = %.4f, p = %.4f)\n",
            coef(out_fit)["r3iadla"],
            out_summary$coefficients["r3iadla", "Std. Error"],
            out_summary$coefficients["r3iadla", "Pr(>|z|)"]))
cat(sprintf("  Exposure direct effect (c' path): %.4f (SE = %.4f, p = %.4f)\n",
            coef(out_fit)["exposure_bin"],
            out_summary$coefficients["exposure_bin", "Std. Error"],
            out_summary$coefficients["exposure_bin", "Pr(>|z|)"]))

# --- Mediation via mediation::mediate ---
library(mediation)

cat("\n  Running mediation analysis (sims = 1000, boot = TRUE)...\n")
cat("  This may take several minutes...\n")

mediation_start <- Sys.time()

med_out <- tryCatch(
  mediate(med_fit, out_fit,
          treat     = "exposure_bin",
          mediator  = "r3iadla",
          sims      = 1000,
          boot      = TRUE),
  error = function(e) {
    # Fall back to quasi-Bayesian if bootstrap fails
    message("  Bootstrap failed (", e$message, "). Retrying with quasi-Bayesian...")
    mediate(med_fit, out_fit,
            treat    = "exposure_bin",
            mediator = "r3iadla",
            sims     = 1000,
            boot     = FALSE)
  }
)

mediation_elapsed <- difftime(Sys.time(), mediation_start, units = "secs")
cat(sprintf("  Mediation completed in %.1f seconds\n", mediation_elapsed))

# --- Extract mediation results ---
med_sum <- summary(med_out)

cat("\n═══════════════════════════════════════════════════════════════\n")
cat("  CAUSAL MEDIATION RESULTS\n")
cat("  Mediator: IADL Limitations (r3iadla)\n")
cat("  Exposure: Class 1 (Escalating Burden) vs Class 2 (Stable Low)\n")
cat("═══════════════════════════════════════════════════════════════\n\n")

cat(sprintf("  %-40s %10s  %10s\n", "Effect", "Estimate", "p-value"))
cat(sprintf("  %s\n", strrep("─", 65)))

# ACME (Average Causal Mediation Effect)
acme <- med_out$d.avg
acme_p <- med_out$d.avg.p
cat(sprintf("  %-40s %10.5f  %10.4f\n", "ACME (Indirect via IADL)", acme, acme_p))

# ADE (Average Direct Effect)
ade <- med_out$z.avg
ade_p <- med_out$z.avg.p
cat(sprintf("  %-40s %10.5f  %10.4f\n", "ADE (Direct Effect)", ade, ade_p))

# Total Effect
total <- med_out$tau.avg
total_p <- med_out$tau.avg.p
cat(sprintf("  %-40s %10.5f  %10.4f\n", "Total Effect", total, total_p))

# Proportion Mediated
prop_med <- med_out$n.avg
prop_med_low <- med_out$n.avg.ci[1]
prop_med_high <- med_out$n.avg.ci[2]
cat(sprintf("  %-40s %10.1f%%\n", "Proportion Mediated", 100 * prop_med))
cat(sprintf("  %-40s   %.1f%% – %.1f%%\n", "95% CI for Proportion",
            100 * prop_med_low, 100 * prop_med_high))

cat("\n  Mediation interpretation:\n")
if (acme_p < 0.05 && ade_p < 0.05) {
  cat("  → Partial mediation: Both indirect and direct paths significant.\n")
} else if (acme_p < 0.05 && ade_p >= 0.05) {
  cat("  → Full (indirect-only) mediation: IADL fully explains the association.\n")
} else if (acme_p >= 0.05) {
  cat("  → No significant mediation effect through IADL.\n")
}

cat(sprintf("\n  ACME = Average Causal Mediation Effect (indirect)\n"))
cat(sprintf("  ADE  = Average Direct Effect\n"))
cat(sprintf("  Effects on probability scale (risk difference)\n\n"))

# ── 3. Save diagnostics ──────────────────────────────────────────────────
output_dir <- file.path("F:", "CHARLS_Project", "output")
save(vif_out, med_out, med_fit, out_fit,
     file = file.path(output_dir, "mediation_diagnostics.RData"))
message(sprintf("\n✓ Diagnostics saved to: %s",
                file.path(output_dir, "mediation_diagnostics.RData")))

cat("\n═══ Script complete ═══\n")
