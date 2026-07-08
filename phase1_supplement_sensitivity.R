################################################################################
# phase1_supplement_sensitivity.R
# Supplemental sensitivity analyses for Figure 3 revision
# Generates: expanded PDB construction, continuous cognition, IPW comparison,
#            fixed posterior probability, PP-restricted Cox
################################################################################
library(tidyverse)
library(survival)

OUT_DIR <- file.path("F:", "CHARLS_Project", "output", "主论文", "v5_sensitivity")
INC_CSV <- file.path("F:", "CHARLS_Project", "output", "主论文", "原始数据", "inc_sample.csv")
COX_RDS <- file.path("F:", "CHARLS_Project", "output", "主论文", "原始数据", "cox_data.rds")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

message("═══ Supplemental sensitivity data generation ═══")

# ── 1. Load data ──────────────────────────────────────────────────────────
raw <- read_csv(INC_CSV, show_col_types = FALSE)
cox <- readRDS(COX_RDS)

# Build PDB index (same as figure1 script)
build_pdb <- function(df) {
  for (w in 1:3) {
    pain_col <- paste0("pain_w", w)
    cesd_col <- paste0("cesd9_w", w)
    pdb_col  <- paste0("pdb_w", w)
    sub <- df %>% select(all_of(c(pain_col, cesd_col))) %>% drop_na()
    if (nrow(sub) < 10) next
    pca_res <- psych::principal(sub, nfactors = 1, scores = TRUE)
    scores_full <- rep(NA, nrow(df))
    scores_full[!is.na(df[[pain_col]]) & !is.na(df[[cesd_col]])] <- as.numeric(pca_res$scores)
    df[[pdb_col]] <- scores_full
  }
  return(df)
}
raw <- build_pdb(raw)

# Class labels
class_pdb_means <- raw %>%
  group_by(class) %>%
  summarise(w1 = mean(pdb_w1, na.rm = TRUE), w2 = mean(pdb_w2, na.rm = TRUE),
            w3 = mean(pdb_w3, na.rm = TRUE), n = n(), .groups = "drop") %>%
  arrange(w1)

class_pdb_means <- class_pdb_means %>%
  mutate(label = case_when(row_number() == 1 ~ "Stable Low",
                            w1 > mean(w1) & w3 < w1 ~ "High Declining",
                            TRUE ~ "Escalating"))
label_map <- setNames(class_pdb_means$label, class_pdb_means$class)
raw <- raw %>%
  mutate(
    class_label = factor(recode(as.character(class), !!!label_map),
                         levels = c("Stable Low", "High Declining", "Escalating")),
    surv_time = ifelse(ci_w4 == 1, 1.5, 3.0)
  )

# ── 2. Continuous cognition sensitivity (for Fig 3A) ──────────────────────
message("\n─── Continuous cognition sensitivity ───")

# Reversed cognitive z-score (higher = worse cognition)
cog_sens <- raw %>%
  mutate(
    cog_w4_revz = -as.numeric(scale(cog_w4))
  )

lm_cog <- lm(cog_w4_revz ~ class_label + age_bl + sex + factor(educ_cat) + rural_w3,
             data = cog_sens)
lm_cog_tidy <- broom::tidy(lm_cog) %>% filter(grepl("class_label", term))
lm_cog_ci <- confint(lm_cog) %>% as.data.frame() %>% tibble::rownames_to_column("term") %>%
  filter(grepl("class_label", term))

cog_continuous <- tibble(
  term = c("High Declining", "Escalating"),
  beta = lm_cog_tidy$estimate,
  se = lm_cog_tidy$std.error,
  lower = lm_cog_ci$`2.5 %`,
  upper = lm_cog_ci$`97.5 %`,
  p = lm_cog_tidy$p.value
)
write.csv(cog_continuous, file.path(OUT_DIR, "continuous_cognition_sensitivity.csv"), row.names = FALSE)
cat(sprintf("Continuous cognition: High Declining β=%.3f [%.3f, %.3f] p=%.4f\n",
            cog_continuous$beta[1], cog_continuous$lower[1], cog_continuous$upper[1], cog_continuous$p[1]))
cat(sprintf("  Escalating β=%.3f [%.3f, %.3f] p=%.4f\n",
            cog_continuous$beta[2], cog_continuous$lower[2], cog_continuous$upper[2], cog_continuous$p[2]))

# ── 3. Expanded PDB construction sensitivity (for Fig 3B) ─────────────────
message("\n─── Expanded PDB construction sensitivity ───")

# Compute alternative PDB indices
raw <- raw %>%
  mutate(
    pdb_zmean_w3 = (as.numeric(scale(cesd9_w3)) + as.numeric(scale(pain_w3))) / 2,
    cesd_z_w3 = as.numeric(scale(cesd9_w3)),
    pain_z_w3 = as.numeric(scale(pain_w3))
  )

# Helper: run Cox and extract HR
run_cox_pdb <- function(data, var_name, label) {
  f <- as.formula(paste0("Surv(surv_time, ci_w4) ~ ", var_name,
                         " + age_bl + sex + factor(educ_cat) + rural_w3"))
  m <- coxph(f, data = data)
  s <- summary(m)
  tibble(
    definition = label,
    variable = var_name,
    HR = s$conf.int[1, "exp(coef)"],
    HR_lower = s$conf.int[1, "lower .95"],
    HR_upper = s$conf.int[1, "upper .95"],
    p = s$coefficients[1, "Pr(>|z|)"]
  )
}

pdb_expanded <- bind_rows(
  # Z-score mean PDB (simple average)
  run_cox_pdb(raw, "pdb_zmean_w3", "Z-mean PDB (per-SD)"),
  # CES-D only
  run_cox_pdb(raw, "cesd_z_w3", "CES-D only (per-SD)"),
  # Pain only
  run_cox_pdb(raw, "pain_z_w3", "Pain only (per-SD)"),
  # Separate model: class_label + pain_z + cesd_z (to show PDB adds beyond components)
  {
    m <- coxph(Surv(surv_time, ci_w4) ~ class_label + pain_z_w3 + cesd_z_w3 +
                 age_bl + sex + factor(educ_cat) + rural_w3, data = raw)
    s <- summary(m)
    # Extract class_label coefficients
    coefs <- s$conf.int
    coef_names <- names(coefs[,1])
    cls_rows <- grep("class_label", coef_names)
    bind_rows(
      tibble(definition = "Separate model (class + pain_z + cesd_z)",
             variable = "class_labelHigh Declining",
             HR = coefs[cls_rows[1], "exp(coef)"],
             HR_lower = coefs[cls_rows[1], "lower .95"],
             HR_upper = coefs[cls_rows[1], "upper .95"],
             p = s$coefficients[cls_rows[1], "Pr(>|z|)"]),
      tibble(definition = "Separate model (class + pain_z + cesd_z)",
             variable = "class_labelEscalating",
             HR = coefs[cls_rows[2], "exp(coef)"],
             HR_lower = coefs[cls_rows[2], "lower .95"],
             HR_upper = coefs[cls_rows[2], "upper .95"],
             p = s$coefficients[cls_rows[2], "Pr(>|z|)"])
    )
  }
)

write.csv(pdb_expanded, file.path(OUT_DIR, "pdb_construction_expanded.csv"), row.names = FALSE)
cat("\nExpanded PDB sensitivity:\n")
print(pdb_expanded %>% select(definition, variable, HR, HR_lower, HR_upper, p), n = 10)

# ── 4. IPW comparison data (from saved IPW results) ────────────────────
message("\n─── IPW comparison data ───")

# Load IPW results and create comparison with primary unweighted values
ipw_results <- read_csv(file.path(OUT_DIR, "ipw_sensitivity_results.csv"), show_col_types = FALSE)

ipw_comparison <- bind_rows(
  # Primary unweighted M2 (from Figure 1B hardcoded values)
  tibble(term = "High Declining", HR = 1.26, HR_lower = 1.09, HR_upper = 1.44, model = "Unweighted (primary)"),
  tibble(term = "Escalating", HR = 1.20, HR_lower = 1.05, HR_upper = 1.38, model = "Unweighted (primary)"),
  # IPW-weighted (from IPW script)
  ipw_results %>% filter(model == "M2 (demographic) + IPW") %>%
    mutate(term = gsub("class_label", "", term),
           model = "IPW-weighted") %>%
    select(term, HR, HR_lower, HR_upper, model)
)

write.csv(ipw_comparison, file.path(OUT_DIR, "ipw_comparison.csv"), row.names = FALSE)
cat("\nIPW comparison:\n")
print(ipw_comparison, n = 10)

# ── 5. Posterior probability (limited to class1_prob) ────────────────────
message("\n─── Posterior probability (limited data) ───")

# cox_data.rds has only class1_prob (PP for LCGA class 1 = High Declining)
# No class2_prob or class3_prob available. Use what's available.

if ("class1_prob" %in% names(cox)) {

  # Mean class1_prob per assigned class (for diagnostic)
  cox <- cox %>%
    mutate(class_label = recode(as.character(class), !!!label_map))

  pp_diag <- cox %>%
    group_by(class_label) %>%
    summarise(
      n = n(),
      mean_class1_prob = mean(class1_prob, na.rm = TRUE),
      min_class1_prob = min(class1_prob, na.rm = TRUE),
      .groups = "drop"
    )

  write.csv(pp_diag, file.path(OUT_DIR, "class_specific_pp_fixed.csv"), row.names = FALSE)
  cat("\nClass-specific class1_prob (diagnostic):\n")
  cat("  (class1_prob = probability of belonging to numeric class 1 = High Declining)\n")
  print(pp_diag)

  # PP-restricted: only High Declining (class 1) can be filtered
  # For High Declining, require ≥0.70 PP for their own class
  cox_clean <- cox %>%
    filter(!(class == 1) | (class == 1 & class1_prob >= 0.70)) %>%
    mutate(class_label_clean = factor(class_label, levels = c("Stable Low", "High Declining", "Escalating")))

  cat(sprintf("\nClass 1 (High Declining) PP≥0.70 restricted: %d / %d High Declining retained\n",
              sum(cox_clean$class == 1), sum(cox$class == 1)))

  if (n_distinct(cox_clean$class_label_clean) >= 2 && sum(cox_clean$ci_w4, na.rm = TRUE) >= 10) {
    cox_clean$surv_time <- ifelse(cox_clean$ci_w4 == 1, 1.5, 3.0)
    m_pp <- coxph(Surv(surv_time, ci_w4) ~ class_label_clean + age_bl + sex + factor(educ_cat) + rural_w3,
                  data = cox_clean)
    s_pp <- summary(m_pp)

    pp_restricted <- tibble(
      term = gsub("class_label_clean", "", rownames(s_pp$conf.int)),
      HR = s_pp$conf.int[, "exp(coef)"],
      HR_lower = s_pp$conf.int[, "lower .95"],
      HR_upper = s_pp$conf.int[, "upper .95"],
      model = "PP ≥ 0.70 restricted (class 1)"
    )

    write.csv(pp_restricted, file.path(OUT_DIR, "pp_restricted_cox.csv"), row.names = FALSE)
    cat("\nPP-restricted Cox:\n")
    print(pp_restricted)
  } else {
    message("Insufficient data for PP-restricted Cox")
  }
}

message("\n═══ Supplemental data generation complete! ═══")
