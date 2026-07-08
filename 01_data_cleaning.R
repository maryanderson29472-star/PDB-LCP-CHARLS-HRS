################################################################################
# 01_data_cleaning.R
# CHARLS Harmonized Dataset D — Pain-Depression Burden → Incident Cognitive Impairment
#
# Data source: H_CHARLS_D_Data.dta (Waves 1–4, 2011–2018)
# Exposure: CESD-10 depressive symptoms (Waves 1–3)
# Outcome: Education-specific cognitive impairment (Wave 4, computed from
#          immediate recall + delayed recall + serial 7s + orientation)
################################################################################

# ── 0. Load libraries ────────────────────────────────────────────────────────
library(haven)
library(tidyverse)

# ── 1. Locate and read Harmonized CHARLS data ────────────────────────────────
message("═══ 01_data_cleaning.R ═══")
data_dir <- file.path("F:", "CHARLS_Project", "data")
harmonized_file <- file.path(data_dir, "Harmonized_CHARLS_D", "H_CHARLS_D_Data.dta")

if (!file.exists(harmonized_file)) {
  stop("Harmonized CHARLS D file not found at: ", harmonized_file)
}

message("Reading: ", harmonized_file)
df_raw <- read_dta(harmonized_file)
message("Original sample size: ", nrow(df_raw))
total_n <- nrow(df_raw)

# ── 2. Identify core variables ───────────────────────────────────────────────
# The H_CHARLS_D uses the following naming convention:
#   r1 = Wave 1 (2011), r2 = Wave 2 (2013),
#   r3 = Wave 3 (2015), r4 = Wave 4 (2018)

# ID and demographics
id_var      <- "ID"
age_var     <- "r1agey"
gender_var  <- "ragender"
educ_var    <- "raeduc_c"

# Exposure: CESD-10 depressive symptoms (Waves 1–3)
cesd_vars   <- c("r1cesd10", "r2cesd10", "r3cesd10")

# Pre-existing stroke (Waves 2–3; r1stroke not available in D version)
stroke_vars <- c("r2stroke", "r3stroke")

# Cognitive sub-components for computing total score (Waves 1–4)
# Standard CHARLS cognitive composite = imrc + dlrc + ser7 + orient
cog_components <- c(
  w1 = "r1imrc",  w2 = "r2imrc",  w3 = "r3imrc",  w4 = "r4imrc",
  dl1 = "r1dlrc", dl2 = "r2dlrc", dl3 = "r3dlrc", dl4 = "r4dlrc",
  s1 = "r1ser7",  s2 = "r2ser7",  s3 = "r3ser7",  s4 = "r4ser7",
  o1 = "r1orient", o2 = "r2orient", o3 = "r3orient", o4 = "r4orient"
)

# Check all required variables exist
all_vars <- c(id_var, age_var, gender_var, educ_var,
              cesd_vars, stroke_vars, cog_components)

missing_vars <- all_vars[!all_vars %in% names(df_raw)]
if (length(missing_vars) > 0) {
  stop("Missing variables in dataset: ", paste(missing_vars, collapse = ", "))
}
message("✓ All core variables located")

# ── 3. Compute cognitive total scores ────────────────────────────────────────
# Standard CHARLS cognitive composite (range 0–40):
#   immediate word recall (0–20) + delayed recall (0–10) +
#   serial 7 subtraction (0–5) + orientation to date (0–5)

df <- df_raw %>%
  mutate(
    # Wave 1 cognitive total
    cog1 = as.numeric(r1imrc) + as.numeric(r1dlrc) + as.numeric(r1ser7) + as.numeric(r1orient),
    # Wave 2
    cog2 = as.numeric(r2imrc) + as.numeric(r2dlrc) + as.numeric(r2ser7) + as.numeric(r2orient),
    # Wave 3 (baseline for cognitive exclusion)
    cog3 = as.numeric(r3imrc) + as.numeric(r3dlrc) + as.numeric(r3ser7) + as.numeric(r3orient),
    # Wave 4 (outcome assessment)
    cog4 = as.numeric(r4imrc) + as.numeric(r4dlrc) + as.numeric(r4ser7) + as.numeric(r4orient),
    .keep = "unused"
  )

# Handle NAs in cognitive scores: if any component is NA, the sum becomes NA
# (haven::read_dta preserves tagged NAs from Stata)

# ── 4. Sequential exclusion ──────────────────────────────────────────────────
n0 <- nrow(df)
message(sprintf("Step 0 — Original N: %d", n0))

# ── Step 1: Missing demographics ─────────────────────────────────────────────
# Exclude participants with missing ID, baseline age, gender, or education
# Also restrict age to CHARLS-eligible range (45+) to remove erroneous entries
df <- df %>%
  filter(
    !is.na(.data[[id_var]]),
    !is.na(.data[[age_var]]),
    .data[[age_var]] >= 45,
    .data[[age_var]] <= 110,
    !is.na(.data[[gender_var]]),
    !is.na(.data[[educ_var]])
  )
n1 <- n0 - nrow(df)
message(sprintf("Step 1 — Excluded missing demographics: %d (remaining: %d)",
                n1, nrow(df)))

# ── Step 2: Pre-existing stroke ──────────────────────────────────────────────
# Exclude participants who had a stroke at/before Wave 3 (2015)
# Using r2stroke and r3stroke (r1 not available in D version)
df <- df %>%
  filter(
    is.na(r2stroke) | r2stroke != 1,
    is.na(r3stroke) | r3stroke != 1
  )
n2 <- n0 - n1 - nrow(df)
message(sprintf("Step 2 — Excluded pre-existing stroke: %d (remaining: %d)",
                n2, nrow(df)))

# ── Step 3: Baseline (Wave 3) cognitive impairment exclusion ─────────────────
# Compute education-specific cutoffs for current df
# raeduc_c coding: 1=No formal edu, 2=Literate(Sishu), 3=Primary, 4=Middle,
#                  5=High, 6=Vocational, 7=College/Associate, 8=Bachelor+,
#                  9=Master, 10=Doctoral
# Map to 3 categories: Illiterate (1), Primary (2-3), Middle+ (4+)

edu_cutoff <- case_when(
  df[[educ_var]] == 1               ~ 10,  # Illiterate
  df[[educ_var]] %in% c(2, 3)       ~ 13,  # Primary or literate-no-diploma
  df[[educ_var]] >= 4               ~ 16,  # Middle school+
  TRUE ~ NA_real_
)

# Mark prevalent cognitive impairment at baseline
df$prevalent_ci_w3 <- ifelse(
  is.na(df$cog3) | is.na(edu_cutoff), NA,
  df$cog3 <= edu_cutoff
)

# Exclude those with prevalent impairment (true) or missing cog3
df <- df %>%
  filter(is.na(prevalent_ci_w3) | prevalent_ci_w3 == FALSE)

n3 <- n0 - n1 - n2 - nrow(df)
message(sprintf("Step 3 — Excluded baseline cognitive impairment: %d (remaining: %d)",
                n3, nrow(df)))

# ── Step 4: Missing outcome data ─────────────────────────────────────────────
# Exclude participants with missing cog4 (Wave 4, 2018) since outcome
# cannot be observed. (Harmonized D does not include Wave 5 / r5)
df <- df %>%
  filter(!is.na(cog4))

n4 <- n0 - n1 - n2 - n3 - nrow(df)
message(sprintf("Step 4 — Excluded missing Wave 4 outcome: %d (remaining: %d)",
                n4, nrow(df)))

final_n <- nrow(df)
message(sprintf("═══ Final analytical sample: N = %d ═══", final_n))

# ── 5. Define primary outcome: incident cognitive impairment (Wave 4) ────────
# Recompute education-specific cutoff for the filtered sample
edu_cut <- case_when(
  df[[educ_var]] == 1               ~ 10,
  df[[educ_var]] %in% c(2, 3)       ~ 13,
  df[[educ_var]] >= 4               ~ 16,
  TRUE ~ NA_real_
)

df$incident_ci <- ifelse(
  is.na(df$cog4) | is.na(edu_cut), NA,
  df$cog4 <= edu_cut
)

# ── 6. Create exposure variables ─────────────────────────────────────────────
# Depression burden: CESD-10 scores at Waves 1–3
# PDB (Pain-Depression Burden): since pain is not available in the Harmonized D
# dataset, we use CESD-10 as the primary exposure. Pain variables can be merged
# from raw 2018/2020 Health_Status_and_Functioning modules in a future step.
# For now, the depression dimension serves as the exposure of interest.

df <- df %>%
  rename(
    cesd_w1 = r1cesd10,
    cesd_w2 = r2cesd10,
    cesd_w3 = r3cesd10
  )

# ── 7. Select and save clean dataset ─────────────────────────────────────────
clean_df <- df %>%
  select(
    ID          = all_of(id_var),
    age_baseline = all_of(age_var),
    gender      = all_of(gender_var),
    education_raw = all_of(educ_var),
    cesd_w1, cesd_w2, cesd_w3,
    cog1, cog2, cog3, cog4,
    prevalent_ci_w3,
    incident_ci
  ) %>%
  # Convert haven_labelled to plain numeric where needed
  mutate(across(where(is.labelled), ~ as.numeric(.))) %>%
  # Create 3-category education variable
  mutate(edu_category = case_when(
    education_raw == 1               ~ 1L,
    education_raw %in% c(2, 3)       ~ 2L,
    education_raw >= 4                ~ 3L,
    TRUE ~ NA_integer_
  ))

# Save
output_dir <- file.path("F:", "CHARLS_Project", "output")
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

save_path <- file.path("F:", "CHARLS_Project", "data", "cleaned_cohort.RData")
save(clean_df, file = save_path)
message("✓ Cleaned dataset saved to: ", save_path)

# ── 8. Generate flowchart summary ────────────────────────────────────────────
flowchart <- data.frame(
  Step = c(
    "Step 0: Original sample",
    "Step 1: Missing demographics",
    "Step 2: Pre-existing stroke",
    "Step 3: Baseline cognitive impairment",
    "Step 4: Missing Wave 4 outcome",
    "Final analytical sample"
  ),
  N = c(
    n0,
    n1,
    n2,
    n3,
    n4,
    final_n
  ),
  stringsAsFactors = FALSE
)

cat("\n")
cat("═══════════════════════════════════════════════════════════════\n")
cat("       SAMPLE SIZE FLOWCHART\n")
cat("═══════════════════════════════════════════════════════════════\n")
for (i in seq_len(nrow(flowchart))) {
  if (i %in% c(1, nrow(flowchart))) {
    cat(sprintf("  %-40s   %8d\n", flowchart$Step[i], flowchart$N[i]))
    if (i == 1) cat("  ─────────────────────────────────────────────\n")
  } else {
    cat(sprintf("  %-40s   %8d\n", flowchart$Step[i], flowchart$N[i]))
  }
}
cat("═══════════════════════════════════════════════════════════════\n")

# Save flowchart to output
write.csv(flowchart, file.path(output_dir, "flowchart_sample.csv"), row.names = FALSE)

# ── 9. Data summary ──────────────────────────────────────────────────────────
cat("\n")
cat("═══ Cleaned Data Summary ═══\n")
cat(sprintf("  Age (baseline): mean = %.1f, sd = %.1f, range = %d–%d\n",
            mean(clean_df$age_baseline, na.rm = TRUE),
            sd(clean_df$age_baseline, na.rm = TRUE),
            min(clean_df$age_baseline, na.rm = TRUE),
            max(clean_df$age_baseline, na.rm = TRUE)))
cat(sprintf("  Female: n = %d (%.1f%%)\n",
            sum(clean_df$gender == 2, na.rm = TRUE),
            100 * mean(clean_df$gender == 2, na.rm = TRUE)))
cat(sprintf("  Incident CI (Wave 4): n = %d (%.1f%%)\n",
            sum(clean_df$incident_ci, na.rm = TRUE),
            100 * mean(clean_df$incident_ci, na.rm = TRUE)))
cat(sprintf("  Mean CESD-10 (Wave 1): %.2f (SD = %.2f)\n",
            mean(clean_df$cesd_w1, na.rm = TRUE),
            sd(clean_df$cesd_w1, na.rm = TRUE)))
cat(sprintf("  Education: Illit=%d, Primary=%d, Middle+=%d\n",
            sum(clean_df$edu_category == 1, na.rm = TRUE),
            sum(clean_df$edu_category == 2, na.rm = TRUE),
            sum(clean_df$edu_category == 3, na.rm = TRUE)))

cat("\n═══ Script complete ═══\n")
