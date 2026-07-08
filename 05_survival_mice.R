################################################################################
# 05_survival_mice.R
# Construct 3-year competing-risk survival data (2015–2018) and
# run Multiple Imputation (m = 30) for the Cox PH model.
#
# Status: 0 = Censored, 1 = Incident CI, 2 = Competing death
################################################################################

library(haven)
library(tidyverse)
library(mice)

# ── 1. Load cohort with covariates ────────────────────────────────────────────
message("═══ 05_survival_mice.R ═══")
load(file.path("F:", "CHARLS_Project", "data", "final_cohort_with_covariates_temp.RData"))
n <- nrow(clean_df)
message(sprintf("Cohort loaded: N = %d", n))

# ── 2. Read death + interview dates from Harmonized D ─────────────────────────
message("Reading death/interview variables from H_CHARLS_D...")
death_vars <- c("ID", "radyear", "radmonth",
                "r3iwy", "r3iwm", "r4iwy", "r4iwm", "r4iwstat")

harm_death <- read_dta(
  file.path("F:", "CHARLS_Project", "data", "Harmonized_CHARLS_D",
            "H_CHARLS_D_Data.dta"),
  col_select = all_of(death_vars)
)

# Merge
clean_df <- clean_df %>% left_join(harm_death, by = "ID")
stopifnot(nrow(clean_df) == n)

# ── 3. Construct survival status and time ─────────────────────────────────────
message("Constructing survival variables...")

# Convert haven-labelled to plain numeric
clean_df <- clean_df %>%
  mutate(
    r3iwy     = as.numeric(zap_labels(r3iwy)),
    r3iwm     = as.numeric(zap_labels(r3iwm)),
    r4iwy     = as.numeric(zap_labels(r4iwy)),
    r4iwm     = as.numeric(zap_labels(r4iwm)),
    radyear   = as.numeric(radyear),
    radmonth  = as.numeric(radmonth),
    r4iwstat_n = as.numeric(zap_labels(r4iwstat))
  )

# Determine death flag
clean_df <- clean_df %>%
  mutate(
    died = case_when(
      # radyear populated and <= 2018 (died within study window)
      !is.na(radyear) & radyear <= 2018 ~ TRUE,
      # r4iwstat indicates death
      r4iwstat_n %in% c(5, 6) ~ TRUE,
      # Otherwise alive through Wave 4
      TRUE ~ FALSE
    )
  )

# Construct survival time in months
clean_df <- clean_df %>%
  mutate(
    # Baseline date from Wave 3 interview
    base_year  = r3iwy,
    base_month = r3iwm,
    # Event/end date
    end_year  = case_when(
      died & !is.na(radyear) ~ radyear,
      !died ~ r4iwy,
      TRUE ~ NA_real_
    ),
    end_month = case_when(
      died & !is.na(radmonth) ~ radmonth,
      died & is.na(radmonth)  ~ 7,       # mid-year imputation
      !died ~ r4iwm,
      TRUE ~ NA_real_
    ),
    # Time in months
    surv_time_months = (end_year - base_year) * 12 + (end_month - base_month),
    # Floor at 0.5 months to prevent zero/negative times
    surv_time_months = ifelse(surv_time_months <= 0, 0.5, surv_time_months)
  )

# Construct competing-risk status
clean_df <- clean_df %>%
  mutate(
    surv_status = case_when(
      died                      ~ 2L,   # Competing event: death
      incident_ci == 1          ~ 1L,   # Event: incident CI
      TRUE                      ~ 0L    # Censored
    )
  )

# ── 4. Distribution check ─────────────────────────────────────────────────────
cat("\n═══════════════════════════════════════════════════════════════\n")
cat("  Survival Status Distribution\n")
cat("═══════════════════════════════════════════════════════════════\n")
status_tab <- clean_df %>%
  count(surv_status) %>%
  mutate(
    label = recode(surv_status,
                   `0` = "0 = Censored",
                   `1` = "1 = Incident CI",
                   `2` = "2 = Competing Death"),
    pct = round(100 * n / sum(n), 1)
  )
print(status_tab %>% select(label, n, pct), row.names = FALSE)

cat(sprintf("\n  Median survival time (months):\n"))
clean_df %>%
  group_by(surv_status) %>%
  summarise(
    n       = n(),
    median  = median(surv_time_months, na.rm = TRUE),
    q1      = quantile(surv_time_months, 0.25, na.rm = TRUE),
    q3      = quantile(surv_time_months, 0.75, na.rm = TRUE),
    min_t   = min(surv_time_months, na.rm = TRUE),
    max_t   = max(surv_time_months, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(status = recode(surv_status,
                         `0` = "Censored",
                         `1` = "Incident CI",
                         `2` = "Death")) %>%
  select(status, n, median, q1, q3, min_t, max_t) %>%
  print(row.names = FALSE)

# ── 5. Prepare MICE imputation matrix ─────────────────────────────────────────
message("\nPreparing MICE imputation matrix...")

# Create female indicator (for MICE predictor + downstream gender stratification)
clean_df <- clean_df %>%
  mutate(female = ifelse(as.numeric(zap_labels(gender)) == 2, 1L, 0L))
message(sprintf("  Sex distribution: %d (%.0f%%) male, %d (%.0f%%) female",
                sum(clean_df$female == 0), 100 * mean(clean_df$female == 0),
                sum(clean_df$female == 1), 100 * mean(clean_df$female == 1)))

impute_vars <- clean_df %>%
  select(
    # Outcome
    surv_status,
    surv_time_months,
    # Trajectory class (exposure)
    traj_class,
    # Baseline cognition
    cog3,
    # Lifestyle & BMI
    r3mbmi, r3smokev, r3drinkl,
    # Chronic conditions
    r3hibpe, r3diabe, r3hearte,
    # Sensory
    hearing_poor, vision_poor,
    # Function
    r3adla_c, r3iadla,
    # Demographics & SES
    r3mstat_married, r3rural2, h3atotf,
    # Sex (for predictor matrix and downstream stratification)
    female
  ) %>%
  mutate(
    # Convert categorical to factors
    surv_status    = as.factor(surv_status),
    traj_class     = factor(traj_class),
    r3smokev       = as.factor(as.numeric(zap_labels(r3smokev))),
    r3drinkl       = as.factor(as.numeric(zap_labels(r3drinkl))),
    r3hibpe        = as.factor(as.numeric(zap_labels(r3hibpe))),
    r3diabe        = as.factor(as.numeric(zap_labels(r3diabe))),
    r3hearte       = as.factor(as.numeric(zap_labels(r3hearte))),
    r3mstat_married = as.factor(r3mstat_married),
    r3rural2       = as.factor(as.numeric(zap_labels(r3rural2))),
    # Ordinal as ordered factors
    hearing_poor   = as.factor(as.numeric(hearing_poor)),
    vision_poor    = as.factor(as.numeric(vision_poor)),
    # Continuous — ensure numeric
    cog3           = as.numeric(cog3),
    r3mbmi         = as.numeric(r3mbmi),
    r3adla_c       = as.numeric(r3adla_c),
    r3iadla        = as.numeric(r3iadla),
    h3atotf        = as.numeric(h3atotf),
    surv_time_months = as.numeric(surv_time_months),
    # Sex (0 missing — included as predictor only)
    female         = as.factor(female)
  )

# Define MICE methods
method_vec <- c(
  surv_status     = "polyreg",
  surv_time_months = "pmm",
  traj_class      = "polyreg",
  cog3            = "pmm",
  r3mbmi          = "pmm",
  r3smokev        = "logreg",
  r3drinkl        = "logreg",
  r3hibpe         = "logreg",
  r3diabe         = "logreg",
  r3hearte        = "logreg",
  hearing_poor    = "polyreg",
  vision_poor     = "polyreg",
  r3adla_c        = "pmm",
  r3iadla         = "pmm",
  r3mstat_married = "logreg",
  r3rural2        = "logreg",
  h3atotf         = "pmm",
  female          = "logreg"
)

# Check missingness pattern before MICE
miss_count <- sapply(impute_vars, function(x) sum(is.na(x)))
cat("\n  Missingness before imputation:\n")
miss_df <- data.frame(
  Variable = names(miss_count),
  N_Missing = miss_count,
  Pct = round(100 * miss_count / n, 1)
) %>% filter(N_Missing > 0)
print(miss_df, row.names = FALSE)

# ── 6. Run MICE (m = 30, maxit = 5) ───────────────────────────────────────────
cat("\n  Running MICE imputation (m = 30, maxit = 5)...\n")
cat("  This may take several minutes...\n")

mice_start <- Sys.time()
mice_out <- mice(impute_vars,
                 m = 30, maxit = 5,
                 method = method_vec,
                 seed = 42024,
                 print = TRUE)
mice_elapsed <- difftime(Sys.time(), mice_start, units = "mins")
cat(sprintf("  MICE completed in %.1f minutes\n", mice_elapsed))

# ── 7. Save ───────────────────────────────────────────────────────────────────
mice_path <- file.path("F:", "CHARLS_Project", "data", "mice_imputed_data.RData")
save(clean_df, impute_vars, mice_out, file = mice_path)
message(sprintf("✓ MICE object saved to: %s", mice_path))

# Also save a copy of the full cohort with survival variables
cohort_path <- file.path("F:", "CHARLS_Project", "data",
                         "final_cohort_with_survival.RData")
save(clean_df, file = cohort_path)
message(sprintf("✓ Cohort with survival data saved to: %s", cohort_path))

# ── 8. Quick MICE diagnostics ─────────────────────────────────────────────────
cat("\n═══════════════════════════════════════════════════════════════\n")
cat("  MICE Convergence & Imputation Diagnostics\n")
cat("═══════════════════════════════════════════════════════════════\n")

# Check convergence (mean and variance of imputed values across iterations)
logged_events <- mice_out$loggedEvents
if (!is.null(logged_events) && nrow(logged_events) > 0) {
  cat("  ⚠ Collinearity / convergence issues detected:\n")
  print(head(logged_events, 10))
} else {
  cat("  ✓ No logged events (no collinearity issues)\n")
}

cat(sprintf("  Number of imputed datasets: %d\n", mice_out$m))
cat(sprintf("  Iterations per chain: %d\n", mice_out$maxit))
cat(sprintf("  Variables with missingness imputed: %d\n",
            sum(sapply(impute_vars, anyNA))))

cat("\n═══ Script complete ═══\n")
