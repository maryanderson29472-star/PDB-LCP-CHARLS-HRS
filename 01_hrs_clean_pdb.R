################################################################################
# 01_hrs_clean_pdb.R
# HRS RAND Longitudinal File → Pain-Depression Burden (PDB) Index + Analysis Dataset
#
# This script replicates the CHARLS PDB pipeline for HRS:
#   01_data_cleaning.R + 02_pdb_pca.R → single integrated script
#
# HRS WAVES USED (matching CHARLS 2011-2018):
#   W1 analog: HRS Wave 10 (2010) — r10* variables
#   W2 analog: HRS Wave 11 (2012) — r11* variables
#   W3 analog: HRS Wave 12 (2014) — r12* variables  ← analytical baseline
#   W4 analog: HRS Wave 13 (2016) — r13* variables  ← outcome
#
# VARIABLE MAPPING (CHARLS → RAND HRS):
# ┌──────────────────────────┬─────────────────────┬──────────────────────────┐
# │ CHARLS Harmonized D      │ RAND HRS v2          │ Description              │
# ├──────────────────────────┼─────────────────────┼──────────────────────────┤
# │ ID                       │ hhidpn              │ Person identifier        │
# │ ragender                 │ ragender            │ Gender (1=M, 2=F)        │
# │ raeduc_c                 │ raedyrs             │ Education (years)        │
# │ r[1-4]agey               │ r[10-13]agey        │ Age at interview         │
# │ r[1-4]cesd10             │ r[10-13]cesd        │ CES-D score (0-8)        │
# │ r[1-4]imrc               │ r[10-13]imrc        │ Immediate word recall    │
# │ r[1-4]dlrc               │ r[10-13]dlrc        │ Delayed word recall      │
# │ r[1-4]ser7               │ r[10-13]ser7        │ Serial 7 subtraction     │
# │ r[1-4]orient             │ N/A (HRS uses bwc20)│ Orientation (DIFFERS!)   │
# │ N/A                      │ r[10-13]bwc20       │ Backward count 20→0      │
# │ r[1-4]shlt               │ r[10-13]shlt        │ Self-rated health        │
# │ r[1-4]hibpe              │ r[10-13]hibpe       │ Hypertension             │
# │ r[1-4]diabe              │ r[10-13]diabe       │ Diabetes                 │
# │ r[1-4]hearte             │ r[10-13]hearte       │ Heart disease            │
# │ r[1-4]stroke             │ r[10-13]stroke       │ Stroke                   │
# │ r[1-4]lunge              │ r[10-13]lunge        │ Lung disease             │
# │ r[1-4]arthre             │ r[10-13]arthre       │ Arthritis                │
# │ r[1-4]smokev             │ r[10-13]smokev       │ Ever smoked              │
# │ r[1-4]bmi                │ r[10-13]bmi          │ Body mass index          │
# │ r[1-4]mstat              │ r[10-13]mstat        │ Marital status           │
# │ pain_w[1-4] (from raw)   │ r[10-13]pain         │ Often troubled by pain   │
# │ radyear / radmonth       │ radyear / radmonth   │ Death date               │
# │ r[3-4]iwstat             │ r[12,13]iwstat       │ Interview status         │
# │ r[3-4]iwy / r[3-4]iwm    │ r[12,13]iwy          │ Interview year/month     │
# └──────────────────────────┴─────────────────────┴──────────────────────────┘
#
# IMPORTANT NOTES:
# 1. Pain variable may need adjustment — check variable_list.csv output from
#    script 00. If rXpain is absent, pain is imputed from arthritis + self-rated
#    health (same approach as CHARLS W1 imputation in 02_pdb_pca.R).
# 2. HRS cognitive score = imrc + dlrc + ser7 + bwc20 (range 0-27),
#    CHARLS cognitive score = imrc + dlrc + ser7 + orient (range 0-29).
#    For comparability, we ALSO compute the common subset:
#      cog_common = imrc + dlrc + ser7 (range 0-25 for both)
# 3. Education cutoffs for CI in HRS are derived from HRS normative data,
#    NOT the CHARLS cutoffs. We use: <12 years = low, 12 years = medium,
#    >12 years = high education, with corresponding cognitive thresholds.
################################################################################

library(haven)
library(tidyverse)
library(psych)

message("═══ 01_hrs_clean_pdb.R ═══")

# ═══════════════════════════════════════════════════════════════════════════════
# CONFIGURATION — Adjust these values
# ═══════════════════════════════════════════════════════════════════════════════

RAND_HRS_FILE <- file.path("F:", "CHARLS_Project", "data", "HRS_RAND",
                           "randhrs1992_2020v2.dta")

# HRS wave numbers mapping to CHARLS waves
WAVE_W1_HRS <- 10L   # 2010 ≈ CHARLS 2011
WAVE_W2_HRS <- 11L   # 2012 ≈ CHARLS 2013
WAVE_W3_HRS <- 12L   # 2014 ≈ CHARLS 2015 (baseline)
WAVE_W4_HRS <- 13L   # 2016 ≈ CHARLS 2018 (outcome)

# ═══════════════════════════════════════════════════════════════════════════════
# 1. LOAD DATA
# ═══════════════════════════════════════════════════════════════════════════════

if (!file.exists(RAND_HRS_FILE)) {
  stop("RAND HRS file not found. Run 00_download_hrs_data.R for download instructions.")
}

message("Loading: ", basename(RAND_HRS_FILE))

# Read all variables we need in one shot
W <- list(w1 = WAVE_W1_HRS, w2 = WAVE_W2_HRS, w3 = WAVE_W3_HRS, w4 = WAVE_W4_HRS)

vars_to_select <- c(
  "hhidpn", "ragender", "raedyrs", "rabyear",
  # Age per wave
  paste0("r", W$w1, "agey_b"), paste0("r", W$w2, "agey_b"),
  paste0("r", W$w3, "agey_b"), paste0("r", W$w4, "agey_b"),
  # CES-D per wave
  paste0("r", W$w1, "cesd"), paste0("r", W$w2, "cesd"),
  paste0("r", W$w3, "cesd"), paste0("r", W$w4, "cesd"),
  # Cognitive per wave
  paste0("r", W$w1, "imrc"), paste0("r", W$w2, "imrc"),
  paste0("r", W$w3, "imrc"), paste0("r", W$w4, "imrc"),
  paste0("r", W$w1, "dlrc"), paste0("r", W$w2, "dlrc"),
  paste0("r", W$w3, "dlrc"), paste0("r", W$w4, "dlrc"),
  paste0("r", W$w1, "ser7"), paste0("r", W$w2, "ser7"),
  paste0("r", W$w3, "ser7"), paste0("r", W$w4, "ser7"),
  paste0("r", W$w1, "bwc20"), paste0("r", W$w2, "bwc20"),
  paste0("r", W$w3, "bwc20"), paste0("r", W$w4, "bwc20"),
  # Self-rated health
  paste0("r", W$w1, "shlt"), paste0("r", W$w2, "shlt"),
  paste0("r", W$w3, "shlt"),
  # Chronic conditions (baseline = W3, + W1-2 for pain imputation)
  paste0("r", W$w1, "hibpe"), paste0("r", W$w2, "hibpe"), paste0("r", W$w3, "hibpe"),
  paste0("r", W$w1, "diabe"), paste0("r", W$w2, "diabe"), paste0("r", W$w3, "diabe"),
  paste0("r", W$w1, "hearte"), paste0("r", W$w2, "hearte"), paste0("r", W$w3, "hearte"),
  paste0("r", W$w1, "stroke"), paste0("r", W$w2, "stroke"), paste0("r", W$w3, "stroke"),
  paste0("r", W$w1, "lunge"), paste0("r", W$w2, "lunge"), paste0("r", W$w3, "lunge"),
  paste0("r", W$w1, "arthre"), paste0("r", W$w2, "arthre"), paste0("r", W$w3, "arthre"),
  # BMI
  paste0("r", W$w1, "bmi"), paste0("r", W$w2, "bmi"), paste0("r", W$w3, "bmi"),
  # Smoking / Marital
  paste0("r", W$w1, "smokev"), paste0("r", W$w1, "mstat"),
  paste0("r", W$w3, "mstat"),
  # Death & interview status
  "radyear", "radmonth",
  paste0("r", W$w3, "iwstat"), paste0("r", W$w4, "iwstat"),
  paste0("r", W$w3, "iwmid"), paste0("r", W$w4, "iwmid")
)

# Also check for pain variables
pain_vars_hrs <- paste0("r", c(W$w1, W$w2, W$w3, W$w4), "pain")
pain_exists <- FALSE  # will check after load

# Read data
hrs_raw <- read_dta(RAND_HRS_FILE)

# Check which requested vars exist
found_vars <- intersect(vars_to_select, names(hrs_raw))
missing_vars <- setdiff(vars_to_select, names(hrs_raw))

message(sprintf("Requested variables: %d, Found: %d, Missing: %d",
                length(vars_to_select), length(found_vars), length(missing_vars)))

if (length(missing_vars) > 0) {
  cat("Missing variables:\n")
  print(missing_vars)
}

# Check pain variable availability
for (pv in pain_vars_hrs) {
  if (pv %in% names(hrs_raw)) {
    cat(sprintf("  Pain variable FOUND: %s\n", pv))
    pain_exists <- TRUE
  }
}

# Subset to available variables (flexible — handles version differences)
hrs <- hrs_raw[, intersect(c(vars_to_select, pain_vars_hrs), names(hrs_raw)),
               drop = FALSE]
message(sprintf("Final columns retained: %d", ncol(hrs)))

# ═══════════════════════════════════════════════════════════════════════════════
# 2. CONSTRUCT RENAMED DATASET WITH CONSISTENT NAMES
# ═══════════════════════════════════════════════════════════════════════════════

# Helper: get a variable by HRS wave number, return NULL if missing
get_hrs <- function(base_name, wave_num) {
  vname <- paste0("r", wave_num, base_name)
  if (vname %in% names(hrs)) {
    x <- hrs[[vname]]
    # Strip haven labels
    if (inherits(x, "haven_labelled")) x <- unclass(x)
    attr(x, "label") <- NULL
    return(as.numeric(x))
  } else {
    return(rep(NA_real_, nrow(hrs)))
  }
}

# Rename to CHARLS-compatible naming
df <- tibble(
  ID = as.numeric(unclass(hrs$hhidpn)),

  # Demographics
  gender     = as.numeric(unclass(hrs$ragender)),   # 1=M, 2=F
  educ_years = as.numeric(unclass(hrs$raedyrs)),
  byear      = as.numeric(unclass(hrs$rabyear)),

  # Age
  age_w1 = get_hrs("agey_b", W$w1),
  age_w2 = get_hrs("agey_b", W$w2),
  age_w3 = get_hrs("agey_b", W$w3),
  age_w4 = get_hrs("agey_b", W$w4),

  # CES-D (in RAND HRS, range 0-8 for 8-item CES-D, but varies by version)
  cesd_w1 = get_hrs("cesd", W$w1),
  cesd_w2 = get_hrs("cesd", W$w2),
  cesd_w3 = get_hrs("cesd", W$w3),
  cesd_w4 = get_hrs("cesd", W$w4),

  # Cognitive components
  imrc_w1 = get_hrs("imrc", W$w1),
  imrc_w2 = get_hrs("imrc", W$w2),
  imrc_w3 = get_hrs("imrc", W$w3),
  imrc_w4 = get_hrs("imrc", W$w4),

  dlrc_w1 = get_hrs("dlrc", W$w1),
  dlrc_w2 = get_hrs("dlrc", W$w2),
  dlrc_w3 = get_hrs("dlrc", W$w3),
  dlrc_w4 = get_hrs("dlrc", W$w4),

  ser7_w1 = get_hrs("ser7", W$w1),
  ser7_w2 = get_hrs("ser7", W$w2),
  ser7_w3 = get_hrs("ser7", W$w3),
  ser7_w4 = get_hrs("ser7", W$w4),

  bwc20_w1 = get_hrs("bwc20", W$w1),
  bwc20_w2 = get_hrs("bwc20", W$w2),
  bwc20_w3 = get_hrs("bwc20", W$w3),
  bwc20_w4 = get_hrs("bwc20", W$w4),

  # Self-rated health (1=excellent → 5=poor)
  shlt_w1 = get_hrs("shlt", W$w1),
  shlt_w2 = get_hrs("shlt", W$w2),
  shlt_w3 = get_hrs("shlt", W$w3),

  # Chronic conditions
  hibpe_w1  = get_hrs("hibpe", W$w1),
  hibpe_w2  = get_hrs("hibpe", W$w2),
  hibpe_w3  = get_hrs("hibpe", W$w3),
  diabe_w1  = get_hrs("diabe", W$w1),
  diabe_w2  = get_hrs("diabe", W$w2),
  diabe_w3  = get_hrs("diabe", W$w3),
  hearte_w1 = get_hrs("hearte", W$w1),
  hearte_w2 = get_hrs("hearte", W$w2),
  hearte_w3 = get_hrs("hearte", W$w3),
  stroke_w1 = get_hrs("stroke", W$w1),
  stroke_w2 = get_hrs("stroke", W$w2),
  stroke_w3 = get_hrs("stroke", W$w3),
  lunge_w1  = get_hrs("lunge", W$w1),
  lunge_w2  = get_hrs("lunge", W$w2),
  lunge_w3  = get_hrs("lunge", W$w3),
  arthre_w1 = get_hrs("arthre", W$w1),
  arthre_w2 = get_hrs("arthre", W$w2),
  arthre_w3 = get_hrs("arthre", W$w3),

  # BMI
  bmi_w1 = get_hrs("bmi", W$w1),
  bmi_w2 = get_hrs("bmi", W$w2),
  bmi_w3 = get_hrs("bmi", W$w3),

  # Smoking / Marital
  smokev_w1 = get_hrs("smokev", W$w1),
  mstat_w1  = get_hrs("mstat", W$w1),
  mstat_w3  = get_hrs("mstat", W$w3),

  # Death & interview
  radyear  = as.numeric(unclass(hrs$radyear)),
  radmonth = as.numeric(unclass(hrs$radmonth)),
  iwstat_w3 = get_hrs("iwstat", W$w3),
  iwstat_w4 = get_hrs("iwstat", W$w4),
  iwmid_w3 = get_hrs("iwmid", W$w3),
  iwmid_w4 = get_hrs("iwmid", W$w4)
)

# Pain variables (if available)
for (i in seq_along(W)) {
  pv <- paste0("r", W[[i]], "pain")
  pain_col <- paste0("pain_w", i)
  if (pv %in% names(hrs)) {
    df[[pain_col]] <- get_hrs("pain", W[[i]])
  } else {
    df[[pain_col]] <- NA_real_
  }
}

message(sprintf("Renamed dataset: N = %d, K = %d", nrow(df), ncol(df)))

# ═══════════════════════════════════════════════════════════════════════════════
# 3. CONSTRUCT PAIN VARIABLES (if direct pain vars are missing)
# ═══════════════════════════════════════════════════════════════════════════════

pain_available <- all(c("pain_w1", "pain_w2", "pain_w3") %in% names(df)) &&
  sum(!is.na(df$pain_w2)) > 100 && sum(!is.na(df$pain_w3)) > 100

if (!pain_available) {
  message("\n─── No direct pain variable found. Deriving from SHLT + ARTHRE ───")

  # Derive pain proxy: fair/poor self-rated health + arthritis diagnosis
  # This is a conservative approach; HRS also has pain items in leave-behind
  for (w_hrs in c("w1", "w2", "w3")) {
    shlt_col <- paste0("shlt_", w_hrs)
    arth_col <- paste0("arthre_", w_hrs)
    pain_col <- paste0("pain_", w_hrs)

    df[[pain_col]] <- ifelse(
      (df[[shlt_col]] >= 4) | (df[[arth_col]] == 1), 1, 0
    )
    df[[pain_col]][is.na(df[[shlt_col]]) & is.na(df[[arth_col]])] <- NA

    cat(sprintf("  %s pain (derived): %.1f%%\n", w_hrs,
                100 * mean(df[[pain_col]], na.rm = TRUE)))
  }
} else {
  message("Using direct RAND HRS pain variables (rXpain)")
  # Ensure binary coding
  for (w_hrs in c("w1", "w2", "w3")) {
    pain_col <- paste0("pain_", w_hrs)
    df[[pain_col]] <- ifelse(df[[pain_col]] >= 1, 1, 0)
    cat(sprintf("  %s pain observed: %.1f%%\n", w_hrs,
                100 * mean(df[[pain_col]], na.rm = TRUE)))
  }
}

# ═══════════════════════════════════════════════════════════════════════════════
# 4. COMPUTE COGNITIVE SCORES
# ═══════════════════════════════════════════════════════════════════════════════

# Full HRS cognitive score (range 0-27): imrc + dlrc + ser7 + bwc20
# Common subset (range 0-25): imrc + dlrc + ser7 (comparable to CHARLS)

for (w in 1:4) {
  ws <- paste0("w", w)
  df[[paste0("cog_full_", ws)]] <- df[[paste0("imrc_", ws)]] +
    df[[paste0("dlrc_", ws)]] +
    df[[paste0("ser7_", ws)]] +
    df[[paste0("bwc20_", ws)]]

  df[[paste0("cog_common_", ws)]] <- df[[paste0("imrc_", ws)]] +
    df[[paste0("dlrc_", ws)]] +
    df[[paste0("ser7_", ws)]]
}

# Use common cognitive score as primary (comparable to CHARLS cog = imrc+dlrc+ser7)
df <- df %>%
  mutate(
    cog_w1 = cog_common_w1,
    cog_w2 = cog_common_w2,
    cog_w3 = cog_common_w3,
    cog_w4 = cog_common_w4
  )

# ═══════════════════════════════════════════════════════════════════════════════
# 5. EDUCATION CATEGORIES
# ═══════════════════════════════════════════════════════════════════════════════

df <- df %>%
  mutate(
    edu_category = case_when(
      educ_years < 12                    ~ 1L,  # Less than high school
      educ_years == 12                   ~ 2L,  # High school graduate
      educ_years > 12                    ~ 3L,  # Some college+
      TRUE                              ~ NA_integer_
    ),
    edu_label = factor(edu_category,
                       levels = 1:3,
                       labels = c("< High School", "High School", "College+"))
  )

cat("\n─── Education distribution ───\n")
print(table(df$edu_label))

# ═══════════════════════════════════════════════════════════════════════════════
# 6. INCIDENT COGNITIVE IMPAIRMENT AT W4
# ═══════════════════════════════════════════════════════════════════════════════

# HRS education-specific CI cutoffs for common cognitive score (0-25)
# Based on HRS normative data (Langa-Weir classification adapted for HRS)
# These are APPROXIMATE and should be validated against published HRS norms.
# Reference: Crimmins et al. (2011) J Gerontol B; Langa et al. (2017) JAMA Intern Med

# Common cognitive score (imrc + dlrc + ser7, range 0-25)
# <High School: ≤ 8 → roughly 1 SD below mean
# High School: ≤ 10
# College+: ≤ 12

ci_cutoffs_common <- c(
  "1" = 8,   # < High School
  "2" = 10,  # High School
  "3" = 12   # College+
)

df <- df %>%
  mutate(
    ci_threshold = ci_cutoffs_common[as.character(edu_category)],
    cog_impair_w3 = cog_w3 <= ci_threshold,
    cog_impair_w4 = cog_w4 <= ci_threshold,
    # Incident CI: cognitively intact at W3 (baseline), impaired at W4
    incident_ci = ifelse(!cog_impair_w3 & cog_impair_w4, 1L,
                         ifelse(!cog_impair_w3 & !cog_impair_w4, 0L, NA_integer_))
  )

cat(sprintf("\n─── CI cutoffs: <HS=%d, HS=%d, College+=%d ───\n",
            ci_cutoffs_common["1"], ci_cutoffs_common["2"], ci_cutoffs_common["3"]))

# ═══════════════════════════════════════════════════════════════════════════════
# 7. SEQUENTIAL EXCLUSION (matching CHARLS pipeline)
# ═══════════════════════════════════════════════════════════════════════════════

n0 <- nrow(df)
cat(sprintf("\nStep 0 — Raw HRS sample: N = %d\n", n0))

# Step 1: Eligible age (≥45 at W3 baseline)
df <- df %>% filter(!is.na(age_w3), age_w3 >= 45, age_w3 <= 110)
cat(sprintf("Step 1 — Age 45+ at baseline: N = %d (excluded %d)\n",
            nrow(df), n0 - nrow(df)))

# Step 2: Complete demographics
n_prev <- nrow(df)
df <- df %>% filter(!is.na(gender), !is.na(educ_years))
cat(sprintf("Step 2 — Complete demographics: N = %d (excluded %d)\n",
            nrow(df), n_prev - nrow(df)))

# Step 3: At least one PDB index (pain + CESD per wave)
n_prev <- nrow(df)
df <- df %>%
  filter(
    (!is.na(cesd_w1) & !is.na(pain_w1)) |
    (!is.na(cesd_w2) & !is.na(pain_w2)) |
    (!is.na(cesd_w3) & !is.na(pain_w3))
  )
cat(sprintf("Step 3 — ≥1 complete PDB wave: N = %d (excluded %d)\n",
            nrow(df), n_prev - nrow(df)))

# Step 4: Complete cognitive at W3 (baseline)
n_prev <- nrow(df)
df <- df %>% filter(!is.na(cog_w3))
cat(sprintf("Step 4 — Complete cognition at W3: N = %d (excluded %d)\n",
            nrow(df), n_prev - nrow(df)))

# Step 5: Exclude prevalent CI at W3
n_prev <- nrow(df)
df <- df %>% filter(!cog_impair_w3)
cat(sprintf("Step 5 — Cognitively intact at W3: N = %d (excluded %d)\n",
            nrow(df), n_prev - nrow(df)))

# Step 6: Valid follow-up at W4
n_prev <- nrow(df)
df <- df %>% filter(!is.na(cog_w4))
cat(sprintf("Step 6 — Complete cognition at W4: N = %d (excluded %d)\n",
            nrow(df), n_prev - nrow(df)))

message(sprintf("\nFinal analytical sample: N = %d (%.1f%% of raw)", nrow(df),
                100 * nrow(df) / n0))

# ═══════════════════════════════════════════════════════════════════════════════
# 8. PCA: CONSTRUCT PDB INDEX PER WAVE
# ═══════════════════════════════════════════════════════════════════════════════

cat("\n═══ PDB Index (PCA: Pain + CES-D) ═══\n")

pdb_list <- list()

for (w in 1:3) {
  ws <- paste0("w", w)
  pain_var <- paste0("pain_", ws)
  cesd_var <- paste0("cesd_", ws)

  pca_df <- df %>%
    select(all_of(c(pain_var, cesd_var))) %>%
    rename(pain = 1, cesd = 2) %>%
    mutate(
      pain_z = (pain - mean(pain, na.rm = TRUE)) / sd(pain, na.rm = TRUE),
      cesd_z = (cesd - mean(cesd, na.rm = TRUE)) / sd(cesd, na.rm = TRUE)
    )

  pca_complete <- pca_df %>% filter(!is.na(pain_z) & !is.na(cesd_z))

  pca_res <- prcomp(pca_complete[, c("pain_z", "cesd_z")],
                    center = FALSE, scale. = FALSE)

  # Ensure PC1 sign: higher = more burden
  if (sum(pca_res$rotation[, "PC1"]) < 0) {
    pca_res$x[, "PC1"] <- -pca_res$x[, "PC1"]
    pca_res$rotation[, "PC1"] <- -pca_res$rotation[, "PC1"]
  }

  pdb_index <- rep(NA_real_, nrow(df))
  complete_idx <- which(!is.na(df[[pain_var]]) & !is.na(df[[cesd_var]]))
  pdb_index[complete_idx] <- pca_res$x[, "PC1"]

  df[[paste0("pdb_index_", ws)]] <- pdb_index

  pdb_list[[w]] <- list(
    rotation = pca_res$rotation,
    variance = summary(pca_res)$importance[2, 1],
    n = nrow(pca_complete)
  )

  cat(sprintf("  Wave %d (HRS W%d, %d): PC1 = %.1f%% variance (n=%d)\n",
              w, W[[w]], 2010 + 2*(W[[w]]-10),
              100 * pdb_list[[w]]$variance, pdb_list[[w]]$n))
  cat(sprintf("    Pain loading: %+.3f  CES-D loading: %+.3f\n",
              pdb_list[[w]]$rotation[1, 1], pdb_list[[w]]$rotation[2, 1]))
}

# ═══════════════════════════════════════════════════════════════════════════════
# 9. RECODE COVARIATES
# ═══════════════════════════════════════════════════════════════════════════════

df <- df %>%
  mutate(
    female = ifelse(gender == 2, 1L, 0L),
    age_baseline = age_w3,
    age_z = as.numeric(scale(age_w3)),

    # Education (same coding as CHARLS)
    edu_illiterate = ifelse(edu_category == 1, 1L, 0L),
    edu_primary    = ifelse(edu_category == 2, 1L, 0L),

    # Marital status
    married = ifelse(mstat_w3 == 1, 1L, 0L),

    # Binary covariates
    smoke_ever   = ifelse(smokev_w1 == 1, 1L, 0L),
    hypertension = ifelse(hibpe_w3 == 1, 1L, 0L),
    diabetes     = ifelse(diabe_w3 == 1, 1L, 0L),
    heart_disease = ifelse(hearte_w3 == 1, 1L, 0L),
    stroke_hist   = ifelse(stroke_w3 == 1, 1L, 0L),
    lung_disease  = ifelse(lunge_w3 == 1, 1L, 0L),
    arthritis     = ifelse(arthre_w3 == 1, 1L, 0L),

    # BMI
    bmi_z = as.numeric(scale(bmi_w3)),

    # CES-D baseline (for sensitivity)
    cesd_baseline = cesd_w3,
    cesd_z = as.numeric(scale(cesd_w3))
  )

# ═══════════════════════════════════════════════════════════════════════════════
# 10. SAVE CLEANED DATASET
# ═══════════════════════════════════════════════════════════════════════════════

save_path <- file.path("F:", "CHARLS_Project", "data", "HRS_RAND",
                       "hrs_cleaned_with_pdb.RData")
save(df, pdb_list, W, ci_cutoffs_common, file = save_path)
message(sprintf("\n✓ Cleaned HRS dataset saved: %s", save_path))

# Quick summary
cat("\n═══ HRS PDB Index Summary ═══\n")
for (w in 1:3) {
  idx <- paste0("pdb_index_w", w)
  cat(sprintf("  Wave %d: mean=%.3f, sd=%.3f, range=[%.3f, %.3f]\n",
              w,
              mean(df[[idx]], na.rm = TRUE),
              sd(df[[idx]], na.rm = TRUE),
              min(df[[idx]], na.rm = TRUE),
              max(df[[idx]], na.rm = TRUE)))
}

cat(sprintf("\nIncident CI: %d / %d (%.1f%%)\n",
            sum(df$incident_ci, na.rm = TRUE), nrow(df),
            100 * mean(df$incident_ci, na.rm = TRUE)))

cat("\n═══ Script complete ═══\n")
cat("Next: Run 02_hrs_lcga.R\n")
