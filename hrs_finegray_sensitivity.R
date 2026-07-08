################################################################################
# hrs_finegray_sensitivity.R
# Fine-Gray competing risk model for HRS (death as competing event)
# Reviewer request: quantify competing risk bias in HRS
################################################################################

library(tidyverse)
library(survival)
library(broom)
library(cmprsk)

message("═══ HRS Fine-Gray Sensitivity Analysis ═══")

load(file.path("F:", "CHARLS_Project", "output", "hrs_validation_results.RData"))

# Check what columns exist
cat("\nAvailable columns in df:\n")
cols_needed <- c("traj_class", "female", "age_z", "bmi_z", "surv_time",
                 "died", "surv_status", "edu_category", "smoke_ever",
                 "hypertension", "diabetes", "heart_disease", "stroke_hist",
                 "pdb_index_w2")
present <- cols_needed %in% names(df)
for (i in seq_along(cols_needed)) {
  cat(sprintf("  %s: %s\n", cols_needed[i], ifelse(present[i], "YES", "MISSING")))
}

# Build analysis dataset
# Find which class is Stable Low (lower W2 PDB)
cw2 <- df %>%
  group_by(traj_class) %>%
  summarise(m = mean(pdb_index_w2, na.rm = TRUE), .groups = "drop") %>%
  arrange(m)
sl_class <- as.character(cw2$traj_class[1])
hi_class <- as.character(cw2$traj_class[2])
cat(sprintf("\nStable Low: Class %s | High Burden: Class %s\n", sl_class, hi_class))

df_fg <- df %>%
  mutate(
    traj_label = ifelse(as.character(traj_class) == sl_class, "Stable Low", "High Burden"),
    traj_label = factor(traj_label, levels = c("Stable Low", "High Burden")),
    traj_label = relevel(traj_label, ref = "High Burden")
  )

# ═══════════════════════════════════════════════════════════════════════════════
# Descriptive
# ═══════════════════════════════════════════════════════════════════════════════
message("\n─── Event Summary by Class ───")
tbl <- df_fg %>%
  group_by(traj_label) %>%
  summarise(
    n = n(),
    CI = sum(surv_status == 1, na.rm = TRUE),
    CI_pct = round(100 * mean(surv_status == 1, na.rm = TRUE), 1),
    Death = sum(surv_status == 2, na.rm = TRUE),
    Death_pct = round(100 * mean(surv_status == 2, na.rm = TRUE), 1),
    Censored = sum(surv_status == 0, na.rm = TRUE),
    .groups = "drop"
  )
print(tbl)

# ═══════════════════════════════════════════════════════════════════════════════
# Standard Cox (death = censoring)
# ═══════════════════════════════════════════════════════════════════════════════
message("\n─── Standard Cox (death = censoring) ───")
c_crude <- coxph(Surv(surv_time, surv_status == 1) ~ traj_label, data = df_fg)
c_full  <- coxph(Surv(surv_time, surv_status == 1) ~ traj_label + age_z + female +
                   edu_category + smoke_ever + bmi_z + hypertension + diabetes +
                   heart_disease + stroke_hist, data = df_fg)

extract_cox <- function(m, nm) {
  s <- summary(m)
  hr <- s$conf.int["traj_labelStable Low", "exp(coef)"]
  lo <- s$conf.int["traj_labelStable Low", "lower .95"]
  hi <- s$conf.int["traj_labelStable Low", "upper .95"]
  p  <- s$coefficients["traj_labelStable Low", "Pr(>|z|)"]
  tibble(model = nm, HR = hr, HR_lower = lo, HR_upper = hi, p_value = p)
}

cox_res <- bind_rows(
  extract_cox(c_crude, "Cox Crude"),
  extract_cox(c_full,  "Cox Full")
)
cat("\nCox Results:\n")
print(cox_res)

# ═══════════════════════════════════════════════════════════════════════════════
# Fine-Gray (death = competing event)
# ═══════════════════════════════════════════════════════════════════════════════
message("\n─── Fine-Gray Competing Risk ───")

fg_complete <- df_fg %>%
  filter(complete.cases(traj_label, age_z, female, edu_category, smoke_ever,
                         bmi_z, hypertension, diabetes, heart_disease, stroke_hist,
                         surv_time, surv_status))
cat(sprintf("Complete cases: %d / %d\n", nrow(fg_complete), nrow(df_fg)))

# Crude FG
cov1_crude <- model.matrix(~ traj_label, data = fg_complete)[, -1, drop = FALSE]
fg_crude <- crr(fg_complete$surv_time, fg_complete$surv_status,
                cov1 = cov1_crude, failcode = 1, cencode = 0)

# Full FG
cov1_full <- model.matrix(~ traj_label + age_z + female + edu_category +
                            smoke_ever + bmi_z + hypertension + diabetes +
                            heart_disease + stroke_hist,
                          data = fg_complete)[, -1, drop = FALSE]
fg_full <- crr(fg_complete$surv_time, fg_complete$surv_status,
               cov1 = cov1_full, failcode = 1, cencode = 0)

extract_fg <- function(fg, nm) {
  idx <- grep("traj_label", names(fg$coef))
  beta <- fg$coef[idx]
  se   <- sqrt(fg$var[idx, idx])
  shr  <- exp(beta)
  lo   <- exp(beta - 1.96 * se)
  hi   <- exp(beta + 1.96 * se)
  p    <- 2 * (1 - pnorm(abs(beta / se)))
  tibble(model = nm, SHR = shr, SHR_lower = lo, SHR_upper = hi, p_value = p)
}

fg_res <- bind_rows(
  extract_fg(fg_crude, "FG Crude"),
  extract_fg(fg_full,  "FG Full")
)
cat("\nFine-Gray Results:\n")
print(fg_res)

# ═══════════════════════════════════════════════════════════════════════════════
# Comparison
# ═══════════════════════════════════════════════════════════════════════════════
message("\n─── Cox vs Fine-Gray Comparison ───")
compare <- bind_rows(
  cox_res %>% rename(Estimate = HR, Lower = HR_lower, Upper = HR_upper),
  fg_res  %>% rename(Estimate = SHR, Lower = SHR_lower, Upper = SHR_upper)
)
print(compare, width = 100)

cat("\n─── Interpretation ───\n")
cat("Stable Low vs High Burden (reference): HR/SHR < 1 = lower CI risk in Stable Low.\n")
cat("If SHR ≈ HR → death-related censoring does NOT materially bias the association.\n")
if (abs(fg_res$SHR[2] - cox_res$HR[2]) < 0.05) {
  cat("CONCLUSION: FG SHR closely matches Cox HR. Death censoring bias is negligible.\n")
} else {
  cat("CONCLUSION: FG SHR deviates from Cox HR. Report both estimates.\n")
}

message("\n═══ Fine-Gray Sensitivity Complete ═══")
