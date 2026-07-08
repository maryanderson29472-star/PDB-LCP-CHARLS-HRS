################################################################################
# 06_pooled_cox_models.R
# Pooled Cox PH models across 30 MICE imputed datasets (Rubin's Rules).
# 3 hierarchical models examining PDB trajectory → incident CI.
################################################################################

library(tidyverse)
library(survival)
library(mice)
library(sandwich)
library(lmtest)

# ── 1. Load data ──────────────────────────────────────────────────────────────
message("═══ 06_pooled_cox_models.R ═══")
load(file.path("F:", "CHARLS_Project", "data", "mice_imputed_data.RData"))
# clean_df, impute_vars, mice_out loaded

# ── 2. Dynamically map Age / Sex / Education variables ────────────────────────
age_vars  <- grep("age|agey",  names(clean_df), value = TRUE, ignore.case = TRUE)
sex_vars  <- grep("sex|gender", names(clean_df), value = TRUE, ignore.case = TRUE)
edu_vars  <- grep("edu",       names(clean_df), value = TRUE, ignore.case = TRUE)

message("  Found age variables:  ", paste(age_vars, collapse = ", "))
message("  Found sex variables:  ", paste(sex_vars, collapse = ", "))
message("  Found edu variables:  ", paste(edu_vars, collapse = ", "))

# Use age_baseline, gender, edu_category (all complete — no missingness)
age_var    <- "age_baseline"
sex_var    <- "gender"
edu_var    <- "edu_category"

# Create female indicator and education (continuous)
clean_df <- clean_df %>%
  mutate(
    female   = ifelse(.data[[sex_var]] == 2, 1, 0),
    edu_yrs  = .data[[edu_var]],   # 1/2/3 ordinal
    # Mean PDB across W1-W3 (continuous exposure)
    pdb_mean = rowMeans(across(c(pdb_index_w1, pdb_index_w2, pdb_index_w3)), na.rm = TRUE)
  )

# Standardize pdb_mean and pdb_w3 for per-SD HRs
pdb_mean_sd <- sd(clean_df$pdb_mean, na.rm = TRUE)
pdb_w3_sd   <- sd(clean_df$pdb_index_w3, na.rm = TRUE)
clean_df <- clean_df %>%
  mutate(
    pdb_mean_z = pdb_mean / pdb_mean_sd,
    pdb_w3_z   = pdb_index_w3 / pdb_w3_sd
  )
message(sprintf("  pdb_mean SD = %.4f, pdb_w3 SD = %.4f", pdb_mean_sd, pdb_w3_sd))

# ── 3. Embed complete variables into MICE mids object ─────────────────────────
message("Embedding non-missing covariates into MICE object...")
long <- complete(mice_out, "long", include = TRUE)  # .imp, .id + all variables
n_rep <- max(long$.imp) + 1  # 30 imputations + 1 original

long$age_baseline  <- rep(clean_df$age_baseline, n_rep)
long$female        <- rep(clean_df$female, n_rep)
long$edu_yrs       <- rep(clean_df$edu_yrs, n_rep)
long$pdb_mean_z    <- rep(clean_df$pdb_mean_z, n_rep)
long$pdb_w3_z      <- rep(clean_df$pdb_w3_z, n_rep)
long$incident_ci   <- rep(clean_df$incident_ci, n_rep)

# CRITICAL: Convert surv_status from factor → numeric 0/1
# (factor with levels 0/1/2 triggers multi-state coxph requiring id=)
# Zero competing deaths in cohort, so safe to coerce to binary
long$surv_status <- as.numeric(as.character(long$surv_status))

mice_ext <- as.mids(long)

# ── 4. Fit 3 hierarchical Cox models ──────────────────────────────────────────
cat("\n═══════════════════════════════════════════════════════════════\n")
cat("  Fitting Pooled Cox PH Models (Rubin's Rules, m = 30)\n")
cat("═══════════════════════════════════════════════════════════════\n")

# Model 1 — Crude (trajectory class only)
cat("\n  Model 1 — Crude...\n")
m1 <- with(mice_ext,
  coxph(Surv(surv_time_months, surv_status) ~
          relevel(as.factor(traj_class), ref = "Class_1"))
)

# Model 2 — + Demographics
cat("  Model 2 — + Demographics...\n")
m2 <- with(mice_ext,
  coxph(Surv(surv_time_months, surv_status) ~
          relevel(as.factor(traj_class), ref = "Class_1") +
          age_baseline + female + edu_yrs +
          r3mstat_married + r3rural2 + h3atotf)
)

# Model 3 — Fully adjusted
cat("  Model 3 — Fully Adjusted...\n")
m3 <- with(mice_ext,
  coxph(Surv(surv_time_months, surv_status) ~
          relevel(as.factor(traj_class), ref = "Class_1") +
          age_baseline + female + edu_yrs +
          r3mstat_married + r3rural2 + h3atotf +
          r3mbmi + r3smokev + r3drinkl +
          r3hibpe + r3diabe + r3hearte +
          hearing_poor + vision_poor + r3iadla + cog3)
)

# ── 4b. Gender-stratified models ────────────────────────────────────────────
cat("\n═══════════════════════════════════════════════════════════════\n")
cat("  Gender-Stratified Cox PH Models (m = 30)\n")
cat("═══════════════════════════════════════════════════════════════\n")

# Female: Model 1 — Crude
cat("\n  Female Model 1 — Crude...\n")
female_m1 <- with(mice_ext,
  coxph(Surv(surv_time_months, surv_status) ~
          relevel(as.factor(traj_class), ref = "Class_1"),
        subset = female == 1)
)

# Female: Model 2 — + Demographics (no female covariate — already subset)
cat("  Female Model 2 — + Demographics...\n")
female_m2 <- with(mice_ext,
  coxph(Surv(surv_time_months, surv_status) ~
          relevel(as.factor(traj_class), ref = "Class_1") +
          age_baseline + edu_yrs + r3mstat_married + r3rural2 + h3atotf,
        subset = female == 1)
)

# Female: Model 3 — Fully adjusted
cat("  Female Model 3 — Fully Adjusted...\n")
female_m3 <- with(mice_ext,
  coxph(Surv(surv_time_months, surv_status) ~
          relevel(as.factor(traj_class), ref = "Class_1") +
          age_baseline + edu_yrs + r3mstat_married + r3rural2 + h3atotf +
          r3mbmi + r3smokev + r3drinkl +
          r3hibpe + r3diabe + r3hearte +
          hearing_poor + vision_poor + r3iadla + cog3,
        subset = female == 1)
)

# Male: Model 1 — Crude
cat("  Male Model 1 — Crude...\n")
male_m1 <- with(mice_ext,
  coxph(Surv(surv_time_months, surv_status) ~
          relevel(as.factor(traj_class), ref = "Class_1"),
        subset = female == 0)
)

# Male: Model 2 — + Demographics
cat("  Male Model 2 — + Demographics...\n")
male_m2 <- with(mice_ext,
  coxph(Surv(surv_time_months, surv_status) ~
          relevel(as.factor(traj_class), ref = "Class_1") +
          age_baseline + edu_yrs + r3mstat_married + r3rural2 + h3atotf,
        subset = female == 0)
)

# Male: Model 3 — Fully adjusted
cat("  Male Model 3 — Fully Adjusted...\n")
male_m3 <- with(mice_ext,
  coxph(Surv(surv_time_months, surv_status) ~
          relevel(as.factor(traj_class), ref = "Class_1") +
          age_baseline + edu_yrs + r3mstat_married + r3rural2 + h3atotf +
          r3mbmi + r3smokev + r3drinkl +
          r3hibpe + r3diabe + r3hearte +
          hearing_poor + vision_poor + r3iadla + cog3,
        subset = female == 0)
)

# ── 4c. Interaction test (traj_class × female) ──────────────────────────────
cat("\n  Testing traj_class × female interaction (fully adjusted)...\n")
m_int <- with(mice_ext,
  coxph(Surv(surv_time_months, surv_status) ~
          relevel(as.factor(traj_class), ref = "Class_1") * female +
          age_baseline + edu_yrs + r3mstat_married + r3rural2 + h3atotf +
          r3mbmi + r3smokev + r3drinkl +
          r3hibpe + r3diabe + r3hearte +
          hearing_poor + vision_poor + r3iadla + cog3)
)
pool_int <- pool(m_int)

# Print interaction term p-values — need to check term names first
cat("\n  ── Interaction term estimates (traj_class × female) ──\n")
cat("  Pooled term names:\n")
print(pool_int$pooled$term)
# Find interaction terms (contain ":" in their names)
int_idx <- grep(":", pool_int$pooled$term, fixed = TRUE)
cat(sprintf("  Found %d interaction terms\n", length(int_idx)))
if (length(int_idx) > 0) {
  s_int <- summary(pool_int, conf.int = TRUE, exponentiate = TRUE)
  for (i in int_idx) {
    cat(sprintf("    %-50s  HR = %.4f, p = %.4f\n",
                as.character(pool_int$pooled$term[i]),
                s_int[i, "estimate"],
                s_int[i, "p.value"]))
  }
} else {
  cat("  (No interaction terms detected — sex may not modify the association)\n")
  # Try alternative: grep for female in term names
  fem_idx <- grep("female", pool_int$pooled$term, ignore.case = TRUE)
  cat("  Terms containing 'female':\n")
  print(pool_int$pooled$term[fem_idx])
}

# ═══════════════════════════════════════════════════════════════════════════════
# PART 5: MODIFIED POISSON + CONTINUOUS PDB × SEX INTERACTIONS
# ═══════════════════════════════════════════════════════════════════════════════

cat("\n═══════════════════════════════════════════════════════════════\n")
cat("  Modified Poisson & Continuous PDB × Sex Interactions\n")
cat("═══════════════════════════════════════════════════════════════\n")

# ── Robust pooling function for modified Poisson ────────────────────────────
pool_robust <- function(models, vcov_type = "HC0") {
  m <- length(models$analyses)
  coef_list <- lapply(models$analyses, function(fit) {
    cfs <- coef(fit)
    names(cfs) <- names(coef(fit))
    cfs
  })
  vcov_list <- lapply(models$analyses, function(fit) {
    tryCatch(sandwich::vcovHC(fit, type = vcov_type),
             error = function(e) vcov(fit))
  })

  # Names from first model
  coef_names <- names(coef_list[[1]])

  # Build results matrix
  q_bar <- Reduce(`+`, coef_list) / m
  u_bar <- Reduce(`+`, lapply(vcov_list, function(v) diag(v))) / m

  # Between-imputation variance
  coef_mat <- do.call(rbind, coef_list)
  b <- var(coef_mat)

  # Total variance (Rubin's rules)
  total_var <- u_bar + (1 + 1/m) * diag(b)
  total_se <- sqrt(total_var)

  # Pooled p-values
  p_val <- 2 * pnorm(abs(q_bar / total_se), lower.tail = FALSE)

  data.frame(
    term = coef_names,
    estimate = q_bar,
    se = total_se,
    p.value = p_val,
    stringsAsFactors = FALSE
  )
}

# ── 5a. Modified Poisson: traj_class × female interaction ──────────────────
cat("\n  Modified Poisson (robust SE): traj_class × female...\n")
p_int_traj <- with(mice_ext,
  glm(incident_ci ~ relevel(as.factor(traj_class), ref = "Class_1") * female +
        age_baseline + edu_yrs + r3mstat_married + r3rural2 + h3atotf +
        r3mbmi + r3smokev + r3drinkl +
        r3hibpe + r3diabe + r3hearte +
        hearing_poor + vision_poor + r3iadla + cog3,
      family = poisson(link = "log"),
      offset = log(pmax(surv_time_months / 12, 0.1)))
)
p_int_traj_pool <- pool_robust(p_int_traj)
int_traj_rows <- grep(":", p_int_traj_pool$term, fixed = TRUE)
cat("  Interaction terms (Poisson robust):\n")
for (i in int_traj_rows) {
  cat(sprintf("    %-50s  RR = %.4f, p = %.4f\n",
              p_int_traj_pool$term[i],
              exp(p_int_traj_pool$estimate[i]),
              p_int_traj_pool$p.value[i]))
}

# ── 5b. Continuous PDB (mean W1-W3) × female interaction ───────────────────
cat("\n  Cox: pdb_mean_z × female interaction...\n")
m_int_pdb_mean <- with(mice_ext,
  coxph(Surv(surv_time_months, surv_status) ~
          pdb_mean_z * female +
          age_baseline + edu_yrs + r3mstat_married + r3rural2 + h3atotf +
          r3mbmi + r3smokev + r3drinkl +
          r3hibpe + r3diabe + r3hearte +
          hearing_poor + vision_poor + r3iadla + cog3)
)
pool_int_pdb_mean <- pool(m_int_pdb_mean)
int_pm_idx <- grep(":", pool_int_pdb_mean$pooled$term, fixed = TRUE)
if (length(int_pm_idx) > 0) {
  s_pm <- summary(pool_int_pdb_mean, conf.int = TRUE, exponentiate = TRUE)
  cat(sprintf("    %-50s  HR = %.4f, p = %.4f\n",
              as.character(pool_int_pdb_mean$pooled$term[int_pm_idx]),
              s_pm[int_pm_idx, "estimate"],
              s_pm[int_pm_idx, "p.value"]))
}

# Modified Poisson: pdb_mean_z × female
cat("  Modified Poisson (robust): pdb_mean_z × female...\n")
p_int_pdb_mean <- with(mice_ext,
  glm(incident_ci ~ pdb_mean_z * female +
        age_baseline + edu_yrs + r3mstat_married + r3rural2 + h3atotf +
        r3mbmi + r3smokev + r3drinkl +
        r3hibpe + r3diabe + r3hearte +
        hearing_poor + vision_poor + r3iadla + cog3,
      family = poisson(link = "log"),
      offset = log(pmax(surv_time_months / 12, 0.1)))
)
pp_int_pdb_mean_pool <- pool_robust(p_int_pdb_mean)
int_pp_idx <- grep(":", pp_int_pdb_mean_pool$term, fixed = TRUE)
for (i in int_pp_idx) {
  cat(sprintf("    %-50s  RR = %.4f, p = %.4f\n",
              pp_int_pdb_mean_pool$term[i],
              exp(pp_int_pdb_mean_pool$estimate[i]),
              pp_int_pdb_mean_pool$p.value[i]))
}

# ── 5c. Single-wave PDB (W3) × female interaction ──────────────────────────
cat("\n  Cox: pdb_w3_z × female interaction...\n")
m_int_pdb_w3 <- with(mice_ext,
  coxph(Surv(surv_time_months, surv_status) ~
          pdb_w3_z * female +
          age_baseline + edu_yrs + r3mstat_married + r3rural2 + h3atotf +
          r3mbmi + r3smokev + r3drinkl +
          r3hibpe + r3diabe + r3hearte +
          hearing_poor + vision_poor + r3iadla + cog3)
)
pool_int_pdb_w3 <- pool(m_int_pdb_w3)
int_w3_idx <- grep(":", pool_int_pdb_w3$pooled$term, fixed = TRUE)
if (length(int_w3_idx) > 0) {
  s_w3 <- summary(pool_int_pdb_w3, conf.int = TRUE, exponentiate = TRUE)
  cat(sprintf("    %-50s  HR = %.4f, p = %.4f\n",
              as.character(pool_int_pdb_w3$pooled$term[int_w3_idx]),
              s_w3[int_w3_idx, "estimate"],
              s_w3[int_w3_idx, "p.value"]))
}

# ── 5d. Event rates by sex and trajectory class ──────────────────────────────
cat("\n  Event rates by sex and trajectory:\n")
event_rates <- clean_df %>%
  group_by(traj_class, female) %>%
  summarise(
    N = n(),
    n_events = sum(incident_ci, na.rm = TRUE),
    rate = mean(incident_ci, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(sex = ifelse(female == 1, "Female", "Male"))
print(event_rates, n = Inf)

# ═══════════════════════════════════════════════════════════════════════════════
# PART 6: POOL RESULTS (Rubin's Rules)
# ═══════════════════════════════════════════════════════════════════════════════

pool_m1 <- pool(m1)
pool_m2 <- pool(m2)
pool_m3 <- pool(m3)

# Pool gender-stratified
pool_female_m1 <- pool(female_m1)
pool_female_m2 <- pool(female_m2)
pool_female_m3 <- pool(female_m3)
pool_male_m1   <- pool(male_m1)
pool_male_m2   <- pool(male_m2)
pool_male_m3   <- pool(male_m3)

# Extract traj_class rows with exponentiated HRs and 95% CIs
extract_hr <- function(pool_obj, model_label) {
  s <- summary(pool_obj, conf.int = TRUE, exponentiate = TRUE)
  # Fix: summary(pool()) returns numeric rownames; recover term names from pool_obj$pooled$term
  term_names <- pool_obj$pooled$term
  rownames(s) <- term_names
  cat(sprintf("\n  Debug %s — term names:\n", model_label))
  print(term_names)
  # Keep only traj_class rows
  idx <- grep("Class_", term_names, ignore.case = TRUE)
  s <- s[idx, , drop = FALSE]
  if (nrow(s) == 0) {
    # Fallback: just take all non-intercept terms if we can't find traj_class
    cat("  ⚠ No traj_class terms found in", model_label, "\n")
    return(data.frame(
      Class = "ERROR", HR = "NA", CI_low = "NA", CI_high = "NA",
      p = "NA", Display = "NA (–)", p_display = "NA",
      stringsAsFactors = FALSE
    ))
  }
  # Clean row names
  term <- rownames(s)
  # Extract class level — handles both "Class_2" and "as.factor(...)Class_2"
  class_label <- gsub(".*(Class_[0-9]+).*", "\\1", term)
  # Build HR (95% CI) string
  result <- data.frame(
    Class = class_label,
    HR       = sprintf("%.2f", s$estimate),
    CI_low   = sprintf("%.2f", s$`2.5 %`),
    CI_high  = sprintf("%.2f", s$`97.5 %`),
    p        = sprintf("%.4f", s$p.value),
    stringsAsFactors = FALSE
  )
  result$Display <- paste0(result$HR, " (", result$CI_low, "–", result$CI_high, ")")
  result$p_display <- result$p
  result
}

hr_m1 <- extract_hr(pool_m1, "M1")
hr_m2 <- extract_hr(pool_m2, "M2")
hr_m3 <- extract_hr(pool_m3, "M3")

# Gender-stratified
hr_female_m1 <- extract_hr(pool_female_m1, "Female M1")
hr_female_m2 <- extract_hr(pool_female_m2, "Female M2")
hr_female_m3 <- extract_hr(pool_female_m3, "Female M3")
hr_male_m1   <- extract_hr(pool_male_m1, "Male M1")
hr_male_m2   <- extract_hr(pool_male_m2, "Male M2")
hr_male_m3   <- extract_hr(pool_male_m3, "Male M3")

# ── 6. Proportional Hazards (Schoenfeld residuals) ────────────────────────────
cat("\n  Checking PH assumption (cox.zph on Model 3, first imputation)...\n")
d1 <- complete(mice_ext, 1)
cox_m3_1 <- coxph(Surv(surv_time_months, surv_status) ~
                    relevel(as.factor(traj_class), ref = "Class_1") +
                    age_baseline + female + edu_yrs +
                    r3mstat_married + r3rural2 + h3atotf +
                    r3mbmi + r3smokev + r3drinkl +
                    r3hibpe + r3diabe + r3hearte +
                    hearing_poor + vision_poor + r3iadla + cog3,
                  data = d1)
zph <- cox.zph(cox_m3_1)
zph_traj <- zph$table[grep("traj_class", rownames(zph$table)), , drop = FALSE]
zph_global <- zph$table["GLOBAL", , drop = FALSE]

cat("\n  Schoenfeld residual test for traj_class:\n")
print(zph_traj)
cat("\n  Global Schoenfeld test:\n")
print(zph_global)

# ── 7. Build output table ─────────────────────────────────────────────────────
# Combine across models
final_table <- data.frame(
  `Trajectory Class` = hr_m1$Class,
  `Model 1 HR (95% CI)` = paste0(hr_m1$Display, ", p = ", hr_m1$p_display),
  `Model 2 HR (95% CI)` = paste0(hr_m2$Display, ", p = ", hr_m2$p_display),
  `Model 3 HR (95% CI)` = paste0(hr_m3$Display, ", p = ", hr_m3$p_display),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

cat("\n═══════════════════════════════════════════════════════════════════════════════════════\n")
cat("  Pooled Cox PH Results — PDB Trajectory Class → Incident Cognitive Impairment\n")
cat("═══════════════════════════════════════════════════════════════════════════════════════\n")

# Print table
cat(sprintf("\n%-20s %-40s %-40s %-40s\n",
            "Class", "Model 1 (Crude)", "Model 2 (+Demographics)", "Model 3 (Fully Adjusted)"))
cat(sprintf("%-20s %-40s %-40s %-40s\n",
            rep("─", 20), rep("─", 40), rep("─", 40), rep("─", 40)))
for (i in seq_len(nrow(final_table))) {
  cat(sprintf("%-20s %-40s %-40s %-40s\n",
              final_table$`Trajectory Class`[i],
              final_table$`Model 1 HR (95% CI)`[i],
              final_table$`Model 2 HR (95% CI)`[i],
              final_table$`Model 3 HR (95% CI)`[i]))
}
cat("\n  Reference group: Class_1 (Escalating Burden)\n")

# ── 7b. Gender-stratified output ──────────────────────────────────────────────
cat("\n═══════════════════════════════════════════════════════════════════════════════════════\n")
cat("  Gender-Stratified Cox PH Results\n")
cat("═══════════════════════════════════════════════════════════════════════════════════════\n")

build_gender_table <- function(hr_f, hr_m, label) {
  data.frame(
    Class = hr_f$Class,
    Female = paste0(hr_f$Display, ", p = ", hr_f$p_display),
    Male   = paste0(hr_m$Display, ", p = ", hr_m$p_display),
    stringsAsFactors = FALSE
  )
}

cat("\n  Model 1 (Crude):\n")
gt1 <- build_gender_table(hr_female_m1, hr_male_m1)
cat(sprintf("  %-20s %-40s %-40s\n", "Class", "Female HR (95% CI)", "Male HR (95% CI)"))
for (i in seq_len(nrow(gt1)))
  cat(sprintf("  %-20s %-40s %-40s\n", gt1$Class[i], gt1$Female[i], gt1$Male[i]))

cat("\n  Model 3 (Fully Adjusted):\n")
gt3 <- build_gender_table(hr_female_m3, hr_male_m3)
cat(sprintf("  %-20s %-40s %-40s\n", "Class", "Female HR (95% CI)", "Male HR (95% CI)"))
for (i in seq_len(nrow(gt3)))
  cat(sprintf("  %-20s %-40s %-40s\n", gt3$Class[i], gt3$Female[i], gt3$Male[i]))

# ── 7c. Interaction summary ───────────────────────────────────────────────────
cat("\n  ── traj_class × female Interaction (Fully Adjusted) ──\n")
int_idx <- grep(":", pool_int$pooled$term, fixed = TRUE)
if (length(int_idx) > 0) {
  s_int <- summary(pool_int, conf.int = TRUE, exponentiate = TRUE)
  for (i in int_idx) {
    cat(sprintf("    %-50s  HR = %.4f, p = %.4f\n",
                as.character(pool_int$pooled$term[i]),
                s_int[i, "estimate"],
                s_int[i, "p.value"]))
  }
} else {
  cat("  (No interaction terms — pooling may have renamed them)\n")
  cat("  All term names in interaction model:\n")
  print(as.character(pool_int$pooled$term))
}
cat(sprintf("  Note: p < 0.05 indicates significant effect modification by sex.\n"))

# ── 8. PH assumption summary ──────────────────────────────────────────────────
cat(sprintf("\n  Proportional Hazards Assumption (Schoenfeld residuals):\n"))
if (nrow(zph_traj) > 0) {
  for (i in seq_len(nrow(zph_traj))) {
    cat(sprintf("    %-25s  χ² = %.3f, p = %.4f\n",
                rownames(zph_traj)[i],
                zph_traj[i, "chisq"],
                zph_traj[i, "p"]))
  }
}
cat(sprintf("    %-25s  χ² = %.3f, p = %.4f\n",
            "GLOBAL",
            zph_global[, "chisq"],
            zph_global[, "p"]))

ph_ok <- zph_global[, "p"] > 0.05
cat(sprintf("  → PH assumption %s (global p = %.4f)\n",
            ifelse(ph_ok, "✓ NOT violated", "⚠ VIOLATED"),
            zph_global[, "p"]))

# ── 9. Model detail summary ───────────────────────────────────────────────────
cat("\n  Model specification:\n")
cat("    Model 1: traj_class (crude)\n")
cat("    Model 2: + age, sex, education, marital, rural, wealth\n")
cat("    Model 3: + BMI, smoking, alcohol, hypertension, diabetes,\n")
cat("              heart disease, hearing, vision, IADL, cognition\n")
cat(sprintf("  Imputations: m = %d, maxit = %d\n", mice_out$m, 5))
cat(sprintf("  Events (incident CI): n = %d\n", sum(clean_df$incident_ci, na.rm = TRUE)))
cat(sprintf("  Total N: %d\n", nrow(clean_df)))

# ── 10. Save results ──────────────────────────────────────────────────────────
output_dir <- file.path("F:", "CHARLS_Project", "output")
cox_results <- list(
  # Main models
  m1 = pool_m1, m2 = pool_m2, m3 = pool_m3,
  hr_m1 = hr_m1, hr_m2 = hr_m2, hr_m3 = hr_m3,
  cox_m3_1 = cox_m3_1, zph = zph,
  # Female models
  female_m1 = pool_female_m1, female_m2 = pool_female_m2, female_m3 = pool_female_m3,
  hr_female_m1 = hr_female_m1, hr_female_m2 = hr_female_m2, hr_female_m3 = hr_female_m3,
  # Male models
  male_m1 = pool_male_m1, male_m2 = pool_male_m2, male_m3 = pool_male_m3,
  hr_male_m1 = hr_male_m1, hr_male_m2 = hr_male_m2, hr_male_m3 = hr_male_m3,
  # Interaction
  int_pool = pool_int,
  # Modified Poisson interactions
  p_int_traj_pool = p_int_traj_pool,
  pp_int_pdb_mean_pool = pp_int_pdb_mean_pool,
  # Continuous PDB interactions
  int_pdb_mean_pool = pool_int_pdb_mean,
  int_pdb_w3_pool = pool_int_pdb_w3
)
save(cox_results, file = file.path(output_dir, "cox_pooled_results.RData"))
write.csv(final_table, file.path(output_dir, "cox_results_table.csv"),
          row.names = FALSE)
message(sprintf("✓ Results saved to: %s", file.path(output_dir, "cox_pooled_results.RData")))

# Save gender-stratified tables
write.csv(gt1, file.path(output_dir, "gender_stratified_crude.csv"), row.names = FALSE)
write.csv(gt3, file.path(output_dir, "gender_stratified_fully_adjusted.csv"), row.names = FALSE)
message("✓ Gender-stratified results saved to output/")

cat("\n═══ Script complete ═══\n")
