################################################################################
# 00_download_hrs_data.R
# HRS RAND Longitudinal File — Download & Variable Exploration
#
# The RAND HRS Longitudinal File is a cleaned, harmonized version of HRS
# produced by RAND Corporation. It is freely available but requires
# registration at the HRS data portal.
#
# DOWNLOAD INSTRUCTIONS:
# 1. Go to: https://hrsdata.isr.umich.edu/data-products/rand
# 2. Register or log in (free, no institutional requirement)
# 3. Download "RAND HRS Longitudinal File" (latest version, Stata .dta format)
#    Current version: randhrs1992_2022v1.dta (through HRS 2022 wave)
# 4. Place the .dta file in: F:/CHARLS_Project/data/HRS_RAND/
#
# IF YOU ALREADY HAVE THE FILE:
#   Set the path below and run to explore variables.
################################################################################

# ── 0. Configuration ──────────────────────────────────────────────────────────
# Change this to match your downloaded file name
RAND_HRS_FILE <- file.path("F:", "CHARLS_Project", "data", "HRS_RAND",
                           "randhrs1992_2020v2.dta")

# ── 1. Check if file exists ──────────────────────────────────────────────────
library(haven)
library(tidyverse)

if (!file.exists(RAND_HRS_FILE)) {
  stop(
    "RAND HRS file not found at: ", RAND_HRS_FILE, "\n\n",
    "Please download from: https://hrsdata.isr.umich.edu/data-products/rand\n",
    "1. Register/log in\n",
    "2. Download 'RAND HRS Longitudinal File' (Stata .dta)\n",
    "3. Place in: ", dirname(RAND_HRS_FILE), "\n",
    "4. Re-run this script"
  )
}

message("═══ HRS Data Exploration ═══")
message("Loading: ", basename(RAND_HRS_FILE))

# ── 2. Load data (read only to check structure first) ────────────────────────
hrs <- read_dta(RAND_HRS_FILE)
message(sprintf("Loaded: N = %d rows, %d columns", nrow(hrs), ncol(hrs)))

# ── 3. Search for key variables ──────────────────────────────────────────────
# Build mapping table: search for PAIN, CESD, COGNITIVE, DEMOGRAPHICS variables

cat("\n─── Demographic Variables ───\n")
demo_patterns <- c("hhidpn", "ragender", "raedyrs", "rabyear", "raracem", "rahispan")
for (p in demo_patterns) {
  matches <- grep(p, names(hrs), value = TRUE, ignore.case = TRUE)
  if (length(matches) > 0) cat(sprintf("  %-20s → %s\n", p, paste(matches, collapse = ", ")))
}

cat("\n─── Pain Variables ───\n")
pain_patterns <- c("pain", "rp")
for (p in pain_patterns) {
  matches <- grep(p, names(hrs), value = TRUE, ignore.case = TRUE)
  if (length(matches) > 0) cat(sprintf("  %-20s → %s\n", p, paste(matches[1:min(20, length(matches))], collapse = ", ")))
}

cat("\n─── CES-D (Depression) Variables ───\n")
cesd_patterns <- c("cesd", "depres")
for (p in cesd_patterns) {
  matches <- grep(p, names(hrs), value = TRUE, ignore.case = TRUE)
  if (length(matches) > 0) cat(sprintf("  %-20s → %s\n", p, paste(matches[1:min(20, length(matches))], collapse = ", ")))
}

cat("\n─── Cognitive Variables ───\n")
cog_patterns <- c("imrc", "dlrc", "ser7", "bwc20", "cogtot", "orient")
for (p in cog_patterns) {
  matches <- grep(p, names(hrs), value = TRUE, ignore.case = TRUE)
  if (length(matches) > 0) cat(sprintf("  %-20s → %s\n", p, paste(matches, collapse = ", ")))
}

cat("\n─── Chronic Condition Variables ───\n")
cond_patterns <- c("hibpe", "diabe", "hearte", "stroke", "lunge", "arthre", "cancre")
for (p in cond_patterns) {
  matches <- grep(p, names(hrs), value = TRUE, ignore.case = TRUE)
  if (length(matches) > 0) cat(sprintf("  %-20s → %s\n", p, paste(matches[1:min(15, length(matches))], collapse = ", ")))
}

cat("\n─── Other Key Variables ───\n")
other_patterns <- c("shlt", "mstat", "smokev", "smoken", "drink", "bmi",
                     "adl", "iadl", "iwstat", "radyear", "radmonth",
                     "rural", "agey")
for (p in other_patterns) {
  matches <- grep(p, names(hrs), value = TRUE, ignore.case = TRUE)
  if (length(matches) > 0) cat(sprintf("  %-20s → %s\n", p, paste(matches[1:min(10, length(matches))], collapse = ", ")))
}

# ── 4. Check wave coverage ───────────────────────────────────────────────────
# RAND HRS uses r1-r15 for waves 1-15 (1992-2020)
# For CHARLS validation, we want waves 10-13 (2010-2016)
cat("\n─── Wave Coverage ───\n")
target_waves <- 10:13
for (w in target_waves) {
  prefix <- paste0("^r", w)
  wave_vars <- grep(prefix, names(hrs), value = TRUE)
  cat(sprintf("  Wave %d (prefix r%d): %d variables found\n", w, w, length(wave_vars)))
}

# ── 5. Save variable list ────────────────────────────────────────────────────
var_list <- data.frame(
  variable = names(hrs),
  label = sapply(hrs, function(x) {
    lab <- attr(x, "label")
    if (is.null(lab)) NA_character_ else as.character(lab)
  }),
  stringsAsFactors = FALSE
)

write.csv(var_list,
          file.path("F:", "CHARLS_Project", "data", "HRS_RAND", "variable_list.csv"),
          row.names = FALSE)

cat(sprintf("\n✓ Variable list saved to data/HRS_RAND/variable_list.csv (%d variables)\n",
            nrow(var_list)))
cat("\n═══ Exploration complete ═══\n")
cat("Next: Review variable_list.csv to verify mapping, then run 01_hrs_clean_pdb.R\n")
