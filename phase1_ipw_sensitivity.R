################################################################################
# phase1_ipw_sensitivity.R
# IPW for inclusion bias: model probability of being in analytical sample
# Uses Harmonized CHARLS D (full data) → logistic → IPW → weighted Cox
################################################################################

library(tidyverse)
library(haven)
library(survival)

message("═══ IPW Sensitivity: Inclusion Probability Weighting ═══")

OUT_DIR <- file.path("F:", "CHARLS_Project", "output", "主论文", "v5_sensitivity")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ── 1. Load full Harmonized CHARLS D ───────────────────────────────────────
harm_path <- file.path("F:", "CHARLS_Project", "data",
                        "Harmonized_CHARLS_D", "H_CHARLS_D_Data.dta")
df_full <- read_dta(harm_path)
message(sprintf("Full Harmonized CHARLS D: N = %d", nrow(df_full)))

# ── 2. Load analytical sample IDs ──────────────────────────────────────────
inc_sample <- read_csv(file.path("F:", "CHARLS_Project", "output", "主论文",
                                  "原始数据", "inc_sample.csv"),
                        show_col_types = FALSE)
analytical_ids <- unique(inc_sample$ID)

# Mark inclusion
df_full <- df_full %>%
  mutate(
    ID_char = as.character(ID),
    in_analytical = ifelse(ID_char %in% analytical_ids, 1L, 0L)
  )

cat(sprintf("In analytical sample: %d (%.1f%%)\n",
            sum(df_full$in_analytical),
            100 * mean(df_full$in_analytical)))

# ── 3. Prepare W1 predictors for inclusion model ──────────────────────────
# Use W1 demographics, health, and functioning as predictors of inclusion
ipw_vars <- df_full %>%
  mutate(
    age_w1 = as.numeric(r1agey),
    female = ifelse(as.numeric(ragender) == 2, 1L, 0L),
    # Education category (Harmonized: 1=no degree, 2=some primary, 3=primary, 4=upper)
    edu_primary = ifelse(as.numeric(raeduc_c) <= 2, 1L, 0L),
    edu_secondary = ifelse(as.numeric(raeduc_c) >= 4, 1L, 0L),
    # Marital status
    married = ifelse(as.numeric(r1mstat) == 1, 1L, 0L),
    # Self-reported health (1=excellent, 5=poor)
    health_poor = ifelse(as.numeric(r1shlt) >= 4, 1L, 0L),
    # IADL at W1: sum of available individual items (0=no difficulty)
    iadl_w1 = as.numeric(r1moneya) + as.numeric(r1medsa) +
              as.numeric(r1shopa) + as.numeric(r1mealsa) +
              as.numeric(r1housewka),
    # CES-D at W1
    cesd_w1 = as.numeric(r1cesd10),
    # Urban/rural (1=urban using r1rural2)
    urban = ifelse(as.numeric(r1rural2) == 1, 1L, 0L),
    # Current smoker
    smoke = ifelse(as.numeric(r1smokev) == 1, 1L, 0L),
    # Hypertension
    hypertension = ifelse(as.numeric(r1hibpe) == 1, 1L, 0L),
    # Diabetes
    diabetes = ifelse(as.numeric(r1diabe) == 1, 1L, 0L)
  ) %>%
  select(ID_char, in_analytical, age_w1, female, edu_primary, edu_secondary,
         married, health_poor, iadl_w1, cesd_w1, urban, smoke,
         hypertension, diabetes)

# ── 4. Logistic regression for inclusion probability ──────────────────────
ipw_model <- glm(
  in_analytical ~ age_w1 + female + edu_primary + edu_secondary +
    married + health_poor + iadl_w1 + cesd_w1 + urban + smoke +
    hypertension + diabetes,
  data = ipw_vars,
  family = binomial()
)

ipw_summary <- summary(ipw_model)
cat("\nInclusion model (logistic):\n")
print(ipw_summary$coefficients[, c("Estimate", "Pr(>|z|)")])

# Predict probabilities for all rows (will be NA where predictors are missing)
ipw_vars$pred_prob <- predict(ipw_model, newdata = ipw_vars, type = "response")

# Stabilized IPW weights (only where predicted prob is available)
ipw_vars$ipw <- 1 / ipw_vars$pred_prob
ipw_vars$ipw_stabilized <- mean(ipw_vars$in_analytical, na.rm = TRUE) / ipw_vars$pred_prob

# Trim at 99th percentile
p99 <- quantile(ipw_vars$ipw_stabilized, 0.99, na.rm = TRUE)
ipw_vars$ipw_stabilized <- ifelse(!is.na(ipw_vars$ipw_stabilized),
                                   pmin(ipw_vars$ipw_stabilized, p99),
                                   NA_real_)

cat(sprintf("\nIPW weights: mean=%.2f, SD=%.2f, min=%.2f, max=%.2f\n",
            mean(ipw_vars$ipw_stabilized, na.rm = TRUE),
            sd(ipw_vars$ipw_stabilized, na.rm = TRUE),
            min(ipw_vars$ipw_stabilized, na.rm = TRUE),
            max(ipw_vars$ipw_stabilized, na.rm = TRUE)))

# ── 5. Merge IPW to analytical sample and run weighted Cox ────────────────
# Use RDS (CSV has column parsing issues)
cox_data <- readRDS(file.path("F:", "CHARLS_Project", "output", "主论文",
                               "原始数据", "cox_data.rds"))

# Create survival variables
cox_data <- cox_data %>%
  mutate(
    ci_status = as.integer(ci_w4),
    surv_time = 3,
    class_label = case_when(
      class == 3 ~ "Stable Low",
      class == 1 ~ "High Declining",
      class == 2 ~ "Escalating"
    ),
    class_label = factor(class_label, levels = c("Stable Low", "High Declining", "Escalating"))
  )

# Merge weights
cox_data <- cox_data %>%
  left_join(ipw_vars %>% select(ID_char, ipw_stabilized), by = c("ID" = "ID_char"))

# Check coverage and events
cat(sprintf("\nAnalytical sample with IPW: %d / %d (%.1f%%)\n",
            sum(!is.na(cox_data$ipw_stabilized)), nrow(cox_data),
            100 * mean(!is.na(cox_data$ipw_stabilized))))
cat(sprintf("CI events: %d / %d (%.1f%%)\n",
            sum(cox_data$ci_status, na.rm = TRUE),
            nrow(cox_data), 100 * mean(cox_data$ci_status, na.rm = TRUE)))

# ── 6. Restrict to complete cases and run weighted Cox ─────────────────────
cox_ipw <- cox_data %>%
  filter(!is.na(ipw_stabilized), !is.na(ci_status), !is.na(class_label),
         !is.na(age_bl), !is.na(sex), !is.na(educ_cat)) %>%
  droplevels()

cat(sprintf("\nComplete cases for IPW Cox: %d / %d\n", nrow(cox_ipw), nrow(cox_data)))
cat(sprintf("Class distribution: "))
print(table(cox_ipw$class_label))
cat(sprintf("CI events in IPW subset: %d / %d (%.1f%%)\n",
            sum(cox_ipw$ci_status), nrow(cox_ipw), 100 * mean(cox_ipw$ci_status)))

cox_m2_ipw <- NULL
if (n_distinct(cox_ipw$class_label) >= 2 && sum(cox_ipw$ci_status) >= 10) {
  cox_m2_ipw <- coxph(
    Surv(surv_time, ci_status) ~ class_label + age_bl + sex + factor(educ_cat),
    data = cox_ipw, weights = ipw_stabilized
  )
  cat("\nIPW-weighted Cox model:\n")
  print(summary(cox_m2_ipw))
} else {
  message("Insufficient data for IPW Cox: need >=2 class levels and >=10 events")
}

# ── 7. Extract and save results ────────────────────────────────────────────
extract_hr <- function(cox_obj, class_var = "class_label") {
  if (is.null(cox_obj)) return(NULL)
  s <- summary(cox_obj)
  rows <- grep(class_var, rownames(s$conf.int))
  tibble(
    term = rownames(s$conf.int)[rows],
    HR = s$conf.int[rows, "exp(coef)"],
    HR_lower = s$conf.int[rows, "lower .95"],
    HR_upper = s$conf.int[rows, "upper .95"],
    p = s$coefficients[rows, "Pr(>|z|)"]
  )
}

if (!is.null(cox_m2_ipw)) {
  results <- extract_hr(cox_m2_ipw) %>% mutate(model = "M2 (demographic) + IPW")
} else {
  results <- NULL
}

cat("\nIPW-weighted Cox results:\n")
print(results, n = 10)

write.csv(results, file.path(OUT_DIR, "ipw_sensitivity_results.csv"), row.names = FALSE)

# ── 8. Compare with primary results ────────────────────────────────────────
cat("\n─── Comparison with primary (unweighted) results ───\n")

# Primary M2 values from the manuscript
primary_m2 <- tibble(
  term = c("classHigh Declining", "classEscalating"),
  HR = c(1.26, 1.20),
  HR_lower = c(1.09, 1.05),
  HR_upper = c(1.44, 1.38)
)

if (!is.null(results)) {
  comparison <- bind_rows(
    primary_m2 %>% mutate(source = "Primary (unweighted)"),
    results %>% filter(model == "M2 (demographic) + IPW") %>%
      select(term, HR, HR_lower, HR_upper) %>% mutate(source = "IPW-weighted")
  )
  cat("\nComparison of primary vs IPW-weighted results:\n")
  print(comparison, n = 10)
}

message("\n═══ IPW sensitivity complete! ═══")
