################################################################################
# 04_check_covariates.R
# Extract Wave 3 (2015) baseline covariates for Cox model,
# handle CHARLS hidden NAs, and report missingness.
################################################################################

# ── 0. Libraries ──────────────────────────────────────────────────────────────
library(haven)
library(tidyverse)

# ── 1. Load final cohort ──────────────────────────────────────────────────────
message("═══ 04_check_covariates.R ═══")
load(file.path("F:", "CHARLS_Project", "data", "final_analysis_ready.RData"))
n_cohort <- nrow(clean_df)
message(sprintf("Final analytical cohort: N = %d", n_cohort))

# ── 2. Define Wave 3 variables to extract from Harmonized D ───────────────────
harm_vars_w3 <- c(
  # Lifestyles & BMI
  "r3mbmi",          # Body Mass Index (continuous)
  "r3smokev",        # Ever smoked (0=No, 1=Yes)
  "r3drinkl",        # Drank alcohol last year (0=None, 1=Yes)
  # Chronic diseases (0=No, 1=Yes)
  "r3hibpe",         # High blood pressure
  "r3diabe",         # Diabetes
  "r3hearte",        # Heart problems
  # Functional status
  "r3adla_c",        # ADL scale (continuous)
  "r3iadla",         # IADL summary 0-3 (continuous)
  # Social & demographics
  "r3mstat",         # Marital status (categorical)
  "r3rural2",        # Rural hukou (0=Urban, 1=Rural)
  # SES
  "h3atotf"          # Household net financial wealth (continuous)
)

message("Reading Harmonized D Wave 3 variables...")
harm_raw <- read_dta(
  file.path("F:", "CHARLS_Project", "data", "Harmonized_CHARLS_D",
            "H_CHARLS_D_Data.dta"),
  col_select = all_of(c("ID", harm_vars_w3))
)

# ── 3. Load hearing & vision from raw 2015 Health Status ──────────────────────
message("Reading raw 2015 Health Status for hearing/vision...")
raw2015 <- read_dta(
  file.path("F:", "CHARLS_Project", "data", "2015", "extracted",
            "Health_Status_and_Functioning.dta"),
  col_select = c("ID", "da033", "da034", "da039")
)

# da033: Eyesight for seeing things at distance
# da034: Eyesight for seeing things up close
# da039: Hearing (self-rated)
# All are typically 1=Excellent … 5=Poor (ordinal)

# ── 4. Merge into cohort ──────────────────────────────────────────────────────
clean_df <- clean_df %>%
  left_join(harm_raw, by = "ID") %>%
  left_join(raw2015, by = "ID")

message(sprintf("After merge: N = %d", nrow(clean_df)))

# ── 5. Handle hidden NAs (CHARLS-specific) ────────────────────────────────────
# 5a. Convert haven_labelled to plain numeric for categorical variables
categorical_vars <- c("r3smokev", "r3drinkl",
                      "r3hibpe", "r3diabe", "r3hearte",
                      "r3mstat", "r3rural2")

for (v in categorical_vars) {
  clean_df[[v]] <- zap_labels(clean_df[[v]])   # drop label attributes
  # Check for any values >= 97 (refused/DK/missing codes)
  idx_dirty <- which(!is.na(clean_df[[v]]) & clean_df[[v]] >= 97)
  if (length(idx_dirty) > 0) {
    message(sprintf("  %s: %d hidden NAs (codes >= 97) converted", v, length(idx_dirty)))
    clean_df[[v]][idx_dirty] <- NA
  }
  # Check for negative values
  idx_neg <- which(!is.na(clean_df[[v]]) & clean_df[[v]] < 0)
  if (length(idx_neg) > 0) {
    message(sprintf("  %s: %d negative values converted to NA", v, length(idx_neg)))
    clean_df[[v]][idx_neg] <- NA
  }
}

# 5b. Continuous variables — flag extreme outliers as missing
# r3mbmi: biologically implausible range < 10 or > 60
bmi_bad <- which(!is.na(clean_df$r3mbmi) &
                   (clean_df$r3mbmi < 10 | clean_df$r3mbmi > 60))
if (length(bmi_bad) > 0) {
  message(sprintf("  r3mbmi: %d implausible values converted to NA", length(bmi_bad)))
  clean_df$r3mbmi[bmi_bad] <- NA
}

# h3atotf: extreme wealth values (bottom/top 0.1% flagged as unreliable)
# Check for any values beyond reasonable range
wealth_p99 <- quantile(clean_df$h3atotf, 0.99, na.rm = TRUE)
wealth_p1  <- quantile(clean_df$h3atotf, 0.01, na.rm = TRUE)
wealth_bad <- which(!is.na(clean_df$h3atotf) &
                      (clean_df$h3atotf < wealth_p1 - 5 * IQR(clean_df$h3atotf, na.rm = TRUE) |
                       clean_df$h3atotf > wealth_p99 + 5 * IQR(clean_df$h3atotf, na.rm = TRUE)))
if (length(wealth_bad) > 0) {
  message(sprintf("  h3atotf: %d extreme wealth values flagged", length(wealth_bad)))
}

# 5c. Hearing & vision from raw 2015 — check for survey missing codes
sensory_vars <- c("da033", "da034", "da039")
for (v in sensory_vars) {
  clean_df[[v]] <- zap_labels(clean_df[[v]])
  # raw CHARLS uses 97/98/99 for missing
  idx_dirty <- which(!is.na(clean_df[[v]]) & clean_df[[v]] >= 97)
  if (length(idx_dirty) > 0) {
    message(sprintf("  %s: %d hidden NAs (codes >= 97) converted", v, length(idx_dirty)))
    clean_df[[v]][idx_dirty] <- NA
  }
}

# 5d. r3adla_c & r3iadla: already numeric, check for any invalid codes
for (v in c("r3adla_c", "r3iadla")) {
  idx_neg <- which(!is.na(clean_df[[v]]) & clean_df[[v]] < 0)
  if (length(idx_neg) > 0) {
    message(sprintf("  %s: %d negative values converted to NA", v, length(idx_neg)))
    clean_df[[v]][idx_neg] <- NA
  }
}

# ── 6. Recode variables for analysis ──────────────────────────────────────────
# Smoking: keep binary (0/1)
# Drinking: keep binary (0/1)
# Marital status: create married/partnered vs other binary
clean_df <- clean_df %>%
  mutate(
    r3mstat_married = case_when(
      r3mstat %in% c(1, 3) ~ 1L,    # married or partnered
      is.na(r3mstat) ~ NA_integer_,
      TRUE ~ 0L                       # separated/divorced/widowed/never married
    ),
    # Hearing: 1-5 scale (1=Excellent, 5=Poor) — keep as ordinal numeric
    hearing_poor = as.numeric(da039),
    # Vision: use distance eyesight as primary, 1-5 scale
    vision_poor = as.numeric(da033)
  )

# ── 7. Compute missingness report ─────────────────────────────────────────────
# Define the 13 covariates for reporting
covariate_info <- tibble(
  var_name = c(
    "cog3",           # Baseline cognition (already in clean_df)
    "r3mbmi",         # BMI
    "r3smokev",       # Ever smoked
    "r3drinkl",       # Alcohol last year
    "r3hibpe",        # Hypertension
    "r3diabe",        # Diabetes
    "r3hearte",       # Heart disease
    "hearing_poor",   # Hearing (self-rated)
    "vision_poor",    # Vision (self-rated, distance)
    "r3adla_c",       # ADL limitations
    "r3iadla",        # IADL limitations
    "r3mstat_married",# Marital status (married/partnered)
    "r3rural2",       # Rural residence
    "h3atotf"         # Household wealth
  ),
  label = c(
    "Baseline Cognition (W3)",
    "Body Mass Index",
    "Ever Smoked",
    "Alcohol Use (past year)",
    "Hypertension",
    "Diabetes",
    "Heart Disease",
    "Hearing Impairment (self-rated)",
    "Vision Impairment (self-rated, distance)",
    "ADL Limitations",
    "IADL Limitations",
    "Married / Partnered",
    "Rural Residence",
    "Household Net Financial Wealth"
  ),
  type = c(
    "Continuous",
    "Continuous",
    "Categorical (Binary)",
    "Categorical (Binary)",
    "Categorical (Binary)",
    "Categorical (Binary)",
    "Categorical (Binary)",
    "Categorical (Ordinal 1-5)",
    "Categorical (Ordinal 1-5)",
    "Continuous",
    "Continuous (0-3)",
    "Categorical (Binary)",
    "Categorical (Binary)",
    "Continuous"
  )
)

# Compute missing count and rate
missing_report <- covariate_info %>%
  mutate(
    n_missing = sapply(var_name, function(v) {
      if (v %in% names(clean_df)) sum(is.na(clean_df[[v]])) else n_cohort
    }),
    total_n = n_cohort,
    pct_missing = round(100 * n_missing / total_n, 2)
  )

# Flag variables not found
missing_report <- missing_report %>%
  mutate(
    n_missing = ifelse(!var_name %in% names(clean_df), total_n, n_missing),
    pct_missing = ifelse(!var_name %in% names(clean_df), 100.00, pct_missing),
    label = ifelse(!var_name %in% names(clean_df),
                   paste0(label, " [NOT FOUND]"), label)
  )

# ── 8. Save intermediate dataset ──────────────────────────────────────────────
save_path <- file.path("F:", "CHARLS_Project", "data",
                       "final_cohort_with_covariates_temp.RData")
save(clean_df, missing_report, file = save_path)
message(sprintf("✓ Dataset with covariates saved to: %s", save_path))

# ── 9. Print missingness table ────────────────────────────────────────────────
cat("\n═══════════════════════════════════════════════════════════════════════════════\n")
cat("  Wave 3 (2015) Covariate Missingness Report\n")
cat("  Cohort N =", n_cohort, "\n")
cat("═══════════════════════════════════════════════════════════════════════════════\n")
cat(sprintf("%-45s %-20s %-15s %-8s\n",
            "Variable", "Type", "Missing N", "Missing %"))
cat("───────────────────────────────────────────────────────────────────────────────\n")
for (i in seq_len(nrow(missing_report))) {
  r <- missing_report[i, ]
  cat(sprintf("%-45s %-20s %-15s %8.2f%%\n",
              r$label, r$type, r$n_missing, r$pct_missing))
}
cat("═══════════════════════════════════════════════════════════════════════════════\n")

# ── 10. Quick summary ─────────────────────────────────────────────────────────
cat("\n  Notes:\n")
cat("  • All Stata tagged missing (.d, .r, .m etc.) auto-converted by haven\n")
cat("  • Categorical variables scanned for codes >= 97 (refused/DK/Missing)\n")
cat("  • Hearing (da039) and Vision (da033) sourced from raw 2015 Health_Status_and_Functioning.dta\n")
cat("  • The Harmonized CHARLS D dataset does NOT include harmonised hearing/vision variables\n")

cat("\n═══ Script complete ═══\n")
