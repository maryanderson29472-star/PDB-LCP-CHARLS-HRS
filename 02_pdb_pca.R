################################################################################
# 02_pdb_pca.R
# Pain-Depression Burden (PDB) Index via PCA
#
# Extracts pain variables from raw Health Status modules (W2–W3),
# imputes W1 pain from arthritis/comorbidities via logistic regression,
# then computes a wave-specific PDB Index (PC1 of pain + CESD-10).
################################################################################

# ── 0. Libraries ──────────────────────────────────────────────────────────────
library(haven)
library(tidyverse)
library(psych)

# ── 1. Load cleaned cohort ────────────────────────────────────────────────────
message("═══ 02_pdb_pca.R ═══")
load(file.path("F:", "CHARLS_Project", "data", "cleaned_cohort.RData"))
ids <- clean_df$ID
n_cohort <- length(ids)
message(sprintf("Cleaned cohort: N = %d", n_cohort))

# ── 2. Load predictors from Harmonized D ──────────────────────────────────────
# Need arthritis, self-rated health, comorbidities for pain imputation
harmonized_file <- file.path("F:", "CHARLS_Project", "data",
                             "Harmonized_CHARLS_D", "H_CHARLS_D_Data.dta")

harm_vars <- c("ID",
               "r1arthre", "r2arthre", "r3arthre",
               "r1shlt",   "r2shlt",
               "r1hibpe",  "r2hibpe",
               "r1diabe",  "r2diabe",
               "r1hearte", "r2hearte",
               "r1lunge",  "r2lunge",
               "r1agey",   "r2agey",
               "ragender",
               "r1cesd10", "r2cesd10", "r3cesd10")

message("Reading harmonised variables for imputation...")
harm <- read_dta(harmonized_file, col_select = all_of(harm_vars))
harm <- harm %>% filter(ID %in% ids)
message(sprintf("Harmonized data matched: %d IDs", nrow(harm)))

# ── 3. Load raw pain variables ────────────────────────────────────────────────
# 3a. Wave 2 (2013) — wb16 "Did You Feel Any Pain?" (1=None … 5=A Lot)
message("Reading 2013 raw Health Status for wb16...")
raw2013 <- read_dta(
  file.path("F:", "CHARLS_Project", "data", "2013", "extracted",
            "Health_Status_and_Functioning.dta"),
  col_select = c("ID", "wb16")
) %>% filter(ID %in% ids)

# 3b. Wave 3 (2015) — da041 "Are You Often Troubled with Any Body Pains?" (1=Yes, 2=No)
message("Reading 2015 raw Health Status for da041...")
raw2015 <- read_dta(
  file.path("F:", "CHARLS_Project", "data", "2015", "extracted",
            "Health_Status_and_Functioning.dta"),
  col_select = c("ID", "da041")
) %>% filter(ID %in% ids)

# 3c. Wave 4 (2018) — da041_w4 (not needed for PDB index, but for completeness)
message("Reading 2018 raw Health Status for da041_w4...")
raw2018 <- read_dta(
  file.path("F:", "CHARLS_Project", "data", "2018", "CHARLS2018r",
            "Health_Status_and_Functioning.dta"),
  col_select = c("ID", "da041_w4")
) %>% filter(ID %in% ids)

# ── 4. Harmonize pain to binary (0 = no pain, 1 = any pain) ───────────────────
# wb16:  1=None→0, 2-5→1
# da041: 1=Yes→1, 2=No→0
# da041_w4: 1=None→0, 2-5→1

harm <- harm %>%
  left_join(raw2013 %>% select(ID, wb16), by = "ID") %>%
  left_join(raw2015 %>% select(ID, da041), by = "ID") %>%
  left_join(raw2018 %>% select(ID, da041_w4), by = "ID") %>%
  mutate(
    pain_w2 = case_when(
      is.na(wb16) ~ NA_real_,
      wb16 == 1   ~ 0,
      wb16 >= 2   ~ 1,
      TRUE ~ NA_real_
    ),
    pain_w3 = case_when(
      is.na(da041)  ~ NA_real_,
      da041 == 1    ~ 1,
      da041 == 2    ~ 0,
      TRUE ~ NA_real_
    ),
    pain_w4 = case_when(
      is.na(da041_w4)  ~ NA_real_,
      da041_w4 == 1    ~ 0,
      da041_w4 >= 2    ~ 1,
      TRUE ~ NA_real_
    )
  )

# Convert haven_labelled predictors to numeric
for (v in c("r1arthre","r2arthre","r3arthre",
            "r1shlt","r2shlt",
            "r1hibpe","r2hibpe","r1diabe","r2diabe",
            "r1hearte","r2hearte","r1lunge","r2lunge",
            "r1cesd10","r2cesd10","r3cesd10")) {
  harm[[v]] <- as.numeric(harm[[v]])
}

# ── 5. Impute Wave 1 pain via logistic regression ─────────────────────────────
# Train on W2 data: predictors available in both W1 and W2
train_data <- harm %>%
  filter(!is.na(pain_w2)) %>%
  mutate(
    arthritis = as.numeric(r2arthre) %in% c(1),
    shlt_fairpoor = as.numeric(r2shlt) >= 3,
    age = as.numeric(r2agey),
    female = as.numeric(ragender) == 2,
    cesd = as.numeric(r2cesd10),
    hibp = as.numeric(r2hibpe) %in% c(1),
    diabete = as.numeric(r2diabe) %in% c(1),
    heart = as.numeric(r2hearte) %in% c(1)
  )

message(sprintf("Training data for W1 imputation: N = %d", nrow(train_data)))

fit <- glm(pain_w2 ~ arthritis + shlt_fairpoor + age + female + cesd +
             hibp + diabete + heart,
           data = train_data, family = binomial)

message("Logistic regression for W1 pain imputation:")
print(summary(fit))

# Apply to W1
pred_data <- harm %>%
  mutate(
    arthritis = as.numeric(r1arthre) %in% c(1),
    shlt_fairpoor = as.numeric(r1shlt) >= 3,
    age = as.numeric(r1agey),
    female = as.numeric(ragender) == 2,
    cesd = as.numeric(r1cesd10),
    hibp = as.numeric(r1hibpe) %in% c(1),
    diabete = as.numeric(r1diabe) %in% c(1),
    heart = as.numeric(r1hearte) %in% c(1)
  )

harm$pain_w1_prob <- predict(fit, newdata = pred_data, type = "response")
harm$pain_w1 <- ifelse(harm$pain_w1_prob > 0.5, 1, 0)

message(sprintf("W1 pain prevalence (imputed): %.1f%%",
                100 * mean(harm$pain_w1, na.rm = TRUE)))
message(sprintf("W2 pain prevalence (observed): %.1f%%",
                100 * mean(harm$pain_w2, na.rm = TRUE)))
message(sprintf("W3 pain prevalence (observed): %.1f%%",
                100 * mean(harm$pain_w3, na.rm = TRUE)))

# ── 6. Merge pain into clean_df ───────────────────────────────────────────────
clean_df <- clean_df %>%
  left_join(harm %>% select(ID, pain_w1, pain_w2, pain_w3,
                            pain_w1_prob, pain_w4),
            by = "ID")

# ── 7. PCA per wave: depression + pain → PDB_Index ────────────────────────────
# Z-score standardize then PCA
pdb_list <- list()

for (w in 1:3) {
  pain_var <- paste0("pain_w", w)
  cesd_var <- paste0("cesd_w", w)

  # Temporary df with complete cases for this wave
  pca_df <- clean_df %>%
    select(all_of(c(pain_var, cesd_var))) %>%
    rename(pain = all_of(pain_var),
           cesd = all_of(cesd_var)) %>%
    # Z-score
    mutate(
      pain_z = (pain - mean(pain, na.rm = TRUE)) / sd(pain, na.rm = TRUE),
      cesd_z = (cesd - mean(cesd, na.rm = TRUE)) / sd(cesd, na.rm = TRUE)
    )

  # PCA needs complete cases
  pca_complete <- pca_df %>% filter(!is.na(pain_z) & !is.na(cesd_z))

  # Run PCA
  pca_res <- prcomp(pca_complete[, c("pain_z", "cesd_z")],
                    center = FALSE, scale. = FALSE)

  # Ensure PC1 sign consistency: higher = more burden (positive loadings)
  pc1_loadings <- pca_res$rotation[, "PC1"]
  if (sum(pc1_loadings) < 0) {
    pca_res$x[, "PC1"] <- -pca_res$x[, "PC1"]
    pca_res$rotation[, "PC1"] <- -pca_res$rotation[, "PC1"]
  }

  # Store PDB index (PC1)
  pdb_index <- rep(NA, nrow(clean_df))
  complete_idx <- which(!is.na(clean_df[[pain_var]]) &
                          !is.na(clean_df[[cesd_var]]))
  pdb_index[complete_idx] <- pca_res$x[, "PC1"]

  clean_df[[paste0("pdb_index_w", w)]] <- pdb_index

  # Store rotation and variance for reporting
  pdb_list[[w]] <- list(
    rotation = pca_res$rotation,
    variance = summary(pca_res)$importance[2, 1],  # Prop of variance for PC1
    n = nrow(pca_complete)
  )

  message(sprintf("Wave %d PCA: PC1 explains %.1f%% of variance (n = %d)",
                  w, 100 * pdb_list[[w]]$variance, pdb_list[[w]]$n))
  cat("  Rotations:\n")
  print(round(pdb_list[[w]]$rotation, 4))
}

# ── 8. KMO and Bartlett's test ────────────────────────────────────────────────
# Since PCA with only 2 variables is degenerate for KMO, we pool all 6 indicators
# across waves to check sampling adequacy
all_vars_pca <- clean_df %>%
  select(pain_w1, cesd_w1, pain_w2, cesd_w2, pain_w3, cesd_w3) %>%
  mutate(across(everything(), ~ as.numeric(.)))

complete_cases <- all_vars_pca %>% drop_na()

if (nrow(complete_cases) >= 10) {
  cat("\n═══════════════════════════════════════════════════════════════\n")
  cat("  PCA Validity Tests\n")
  cat("═══════════════════════════════════════════════════════════════\n")

  # KMO — using psych package
  kmo_result <- KMO(complete_cases)
  cat(sprintf("  KMO (Overall):       %.3f\n", kmo_result$MSA))
  cat("  KMO (per variable):\n")
  print(round(kmo_result$MSAi, 3))

  # Bartlett's test of sphericity
  bart <- cortest.bartlett(cor(complete_cases), n = nrow(complete_cases))
  cat(sprintf("  Bartlett's χ²:       %.1f\n", bart$chisq))
  cat(sprintf("  Bartlett's df:       %d\n", bart$df))
  cat(sprintf("  Bartlett's p-value:  %e\n", bart$p.value))
  cat("═══════════════════════════════════════════════════════════════\n\n")
} else {
  message("⚠ Insufficient complete cases for KMO/Bartlett tests")
}

# ── 9. Save ───────────────────────────────────────────────────────────────────
save_path <- file.path("F:", "CHARLS_Project", "data",
                       "cleaned_cohort_with_pca.RData")
save(clean_df, pdb_list, file = save_path)
message(sprintf("✓ PCA dataset saved to: %s", save_path))

# ── 10. Summary ───────────────────────────────────────────────────────────────
cat("\n═══ PDB Index Summary ═══\n")
for (w in 1:3) {
  idx <- paste0("pdb_index_w", w)
  cat(sprintf("  Wave %d: mean = %.3f, sd = %.3f, range [%.3f, %.3f]\n",
              w,
              mean(clean_df[[idx]], na.rm = TRUE),
              sd(clean_df[[idx]], na.rm = TRUE),
              min(clean_df[[idx]], na.rm = TRUE),
              max(clean_df[[idx]], na.rm = TRUE)))
}

cat("\n═══ Script complete ═══\n")
