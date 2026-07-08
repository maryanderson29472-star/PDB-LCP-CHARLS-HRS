################################################################################
# phase1_charls_sensitivity.R
# PDB跨队列稿件 — CHARLS 敏感性分析主脚本
# 包含：PDB index构建 → 2-class LCGA → CI定义敏感性 → PDB构建敏感性
#        → 分类稳健性 → Figure 1/2/3 数据输出
################################################################################

library(tidyverse)
library(psych)
library(lcmm)
library(survival)
library(broom)
library(haven)
library(forestplot)

message("═══ Phase 1: CHARLS Sensitivity Analyses ═══")

# ── 0. 数据路径 ──────────────────────────────────────────────────────────────
INC_CSV  <- file.path("F:", "CHARLS_Project", "output", "主论文", "原始数据", "inc_sample.csv")
COX_CSV  <- file.path("F:", "CHARLS_Project", "output", "主论文", "原始数据", "cox_data.csv")
OUT_DIR  <- file.path("F:", "CHARLS_Project", "output", "主论文", "v5_sensitivity")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ── 1. 加载数据 ──────────────────────────────────────────────────────────────
message("\n─── 1. Loading data ───")
raw <- read_csv(INC_CSV, show_col_types = FALSE)
cox_raw <- read_csv(COX_CSV, show_col_types = FALSE)
message(sprintf("inc_sample: N=%d, cox_data: N=%d", nrow(raw), nrow(cox_raw)))

# ── 2. 构建 PDB index ────────────────────────────────────────────────────────
message("\n─── 2. Building PDB index ───")

build_pdb <- function(df) {
  for (w in 1:3) {
    pain_col <- paste0("pain_w", w)
    cesd_col <- paste0("cesd9_w", w)
    pdb_col  <- paste0("pdb_w", w)

    sub <- df %>%
      select(all_of(c(pain_col, cesd_col))) %>%
      drop_na()
    if (nrow(sub) < 10) next

    pca_res <- principal(sub, nfactors = 1, scores = TRUE)
    scores_full <- rep(NA, nrow(df))
    scores_full[!is.na(df[[pain_col]]) & !is.na(df[[cesd_col]])] <-
      as.numeric(pca_res$scores)

    df[[pdb_col]] <- scores_full
    cat(sprintf("  %s: pain=%.2f, cesd=%.2f, var=%.1f%% (n=%d)\n",
                pdb_col,
                pca_res$loadings[1,1], pca_res$loadings[2,1],
                pca_res$Vaccounted["Proportion Var", 1] * 100,
                sum(!is.na(scores_full))))
  }
  return(df)
}

raw <- build_pdb(raw)
cox_raw <- cox_raw %>% left_join(raw %>% select(ID, pdb_w1, pdb_w2, pdb_w3), by = "ID")

# ── 3. 2-class LCGA on W1-W2 only ────────────────────────────────────────────
message("\n─── 3. 2-class LCGA (W1-W2 only) ───")

# Prepare long data for LCGA
long_2class <- raw %>%
  select(ID, pdb_w1, pdb_w2, pdb_w3) %>%
  pivot_longer(
    cols      = c(pdb_w1, pdb_w2, pdb_w3),
    names_to  = "wave",
    values_to = "pdb"
  ) %>%
  mutate(
    time = case_when(
      wave == "pdb_w1" ~ 0,
      wave == "pdb_w2" ~ 2,
      wave == "pdb_w3" ~ 4
    ),
    id_num = as.numeric(factor(ID))
  ) %>%
  filter(!is.na(pdb), time <= 2)  # W1-W2 only

message(sprintf("  2-class LCGA data: %d obs, %d subjects",
                nrow(long_2class), n_distinct(long_2class$id_num)))

# 1-class
m1_2 <- hlme(pdb ~ time, subject = "id_num", data = long_2class, ng = 1, verbose = FALSE)
# 2-class
m2_2 <- tryCatch(
  hlme(pdb ~ time, subject = "id_num", data = long_2class, ng = 2,
       mixture = ~ time, B = m1_2, verbose = FALSE),
  error = function(e) NULL
)

if (!is.null(m2_2)) {
  # Extract class membership from lcmm
  pp2 <- as_tibble(m2_2$pprob)
  prob_cols <- grep("^prob", names(pp2), value = TRUE)

  id_map <- long_2class %>% select(ID, id_num) %>% distinct()

  class2 <- pp2 %>%
    rename(id_num = 1, class_2class = 2) %>%
    mutate(
      pp_max_2class = do.call(pmax, c(select(., all_of(prob_cols)), na.rm = TRUE))
    ) %>%
    left_join(id_map, by = "id_num") %>%
    select(ID, class_2class, pp_max_2class, all_of(prob_cols))

  # Determine which class is "High" (higher mean PDB)
  class_means <- class2 %>%
    left_join(raw %>% select(ID, pdb_w1, pdb_w2), by = "ID") %>%
    group_by(class_2class) %>%
    summarise(m1 = mean(pdb_w1, na.rm = TRUE), m2 = mean(pdb_w2, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(m1))

  high_class <- class_means$class_2class[1]
  low_class  <- class_means$class_2class[2]

  class2 <- class2 %>%
    mutate(
      class2_label = case_when(
        class_2class == high_class ~ "High Burden",
        class_2class == low_class  ~ "Stable Low",
        TRUE ~ NA_character_
      ),
      class2_label = factor(class2_label, levels = c("Stable Low", "High Burden"))
    )

  cat(sprintf("\n  Class proportions:\n"))
  print(table(class2$class2_label))

  # Write to file
  write.csv(class2, file.path(OUT_DIR, "charls_2class_membership.csv"), row.names = FALSE)

  # Merge back to raw
  raw <- raw %>% left_join(class2 %>% select(ID, class2_label, pp_max_2class, all_of(prob_cols)), by = "ID")

} else {
  message("  2-class LCGA failed!")
  raw$class2_label <- NA
}

# ── 4. 3-class (primary) posterior probabilities ────────────────────────────
message("\n─── 4. Extracting 3-class posterior probabilities ───")

# The primary 3-class was fit previously. We need posterior probs.
# Load from existing LCGA output or refit.
# inc_sample already has 'class' column (1, 2, 3).
# Let's check which class number maps to which label based on PDB levels.

class_pdb_means <- raw %>%
  group_by(class) %>%
  summarise(
    w1 = mean(pdb_w1, na.rm = TRUE),
    w2 = mean(pdb_w2, na.rm = TRUE),
    w3 = mean(pdb_w3, na.rm = TRUE),
    n = n()
  ) %>%
  arrange(w1)

cat("\n  Class PDB means (3-class):\n")
print(class_pdb_means)

# Assign labels based on PDB pattern
# Usually: Stable Low (lowest), High Declining (high W1, declining), Escalating (rising)
class_pdb_means <- class_pdb_means %>%
  mutate(
    label = case_when(
      row_number() == 1 ~ "Stable Low",
      w1 > mean(w1, na.rm = TRUE) & w3 < w1 ~ "High Declining",
      TRUE ~ "Escalating"
    )
  )

label_map <- setNames(class_pdb_means$label, class_pdb_means$class)
raw$class_label <- recode(as.character(raw$class), !!!label_map)
cat("\n  Class label mapping:\n")
print(table(raw$class_label))

# ── 5. CI定义敏感性 ─────────────────────────────────────────────────────────
# Ensure factor levels: Stable Low as reference for all Cox models
raw <- raw %>%
  mutate(
    class_label = factor(class_label, levels = c("Stable Low", "High Declining", "Escalating"))
  )

# Sync class_label to cox_raw
cox_raw <- cox_raw %>% left_join(raw %>% select(ID, class_label, class2_label), by = "ID")

message("\n─── 5. CI definition sensitivity ───")

# Prepare analysis data for Cox models
# cox_data has the survival structure; merge class info
sens <- cox_raw %>%
  select(ID, time, ci_w4, cog_w3, cog_w4, class, class_label, class2_label,
         age_bl, sex, raeduc_c, educ_cat, rural_w3) %>%
  distinct()

# Compute alternative CI definitions
sens <- sens %>%
  mutate(
    # Primary CI (as defined originally)
    ci_primary = ci_w4,

    # Alt A: -1.5 SD decline from W3→W4
    cog_w3_z = as.numeric(base::scale(cog_w3)),
    cog_w4_z = as.numeric(base::scale(cog_w4)),
    ci_1.5sd = ifelse(!is.na(cog_w3_z) & !is.na(cog_w4_z),
                      (cog_w4_z - cog_w3_z) < -1.5, NA),
    ci_1.5sd = ifelse(is.na(ci_1.5sd), FALSE, ci_1.5sd),

    # Alt B: Tightened cutoffs
    ci_tight = case_when(
      educ_cat == 0 & cog_w4 <= 8 ~ 1L,   # illiterate ≤8
      educ_cat == 1 & cog_w4 <= 11 ~ 1L,   # primary ≤11
      educ_cat >= 2 & cog_w4 <= 14 ~ 1L,   # middle+ ≤14
      is.na(cog_w4) ~ NA_integer_,
      TRUE ~ 0L
    ),

    # Alt C: Exclude bottom 10% at baseline
    cog_w3_pctile = ntile(cog_w3, 100),

    # Alt D: Continuous cognitive z-score (reversed: higher = worse)
    cog_w4_revz = -cog_w4_z
  )

# Survival time: use interval midpoint (same as primary analysis)
sens$surv_time <- ifelse(sens$ci_primary == 1, 1.5, 3.0)

# Run Cox models for each definition
run_cox_alt <- function(data, ci_var, label) {
  formula_adj <- as.formula(
    paste0("Surv(surv_time, ", ci_var,
           ") ~ class_label + age_bl + sex + factor(educ_cat) + rural_w3")
  )

  m <- coxph(formula_adj, data = data)
  s <- summary(m)

  # Get coefficients for High Declining and Escalating
  coefs <- s$conf.int
  result <- tibble(
    definition = label,
    class = c("High Declining", "Escalating")
  )

  for (i in seq_len(nrow(coefs))) {
    cl <- names(coefs[,1])[i]
    if (grepl("High Declining", cl)) {
      result$HR[1] <- coefs[i, "exp(coef)"]
      result$HR_lower[1] <- coefs[i, "lower .95"]
      result$HR_upper[1] <- coefs[i, "upper .95"]
      result$p[1] <- s$coefficients[i, "Pr(>|z|)"]
    } else if (grepl("Escalating", cl)) {
      result$HR[2] <- coefs[i, "exp(coef)"]
      result$HR_lower[2] <- coefs[i, "lower .95"]
      result$HR_upper[2] <- coefs[i, "upper .95"]
      result$p[2] <- s$coefficients[i, "Pr(>|z|)"]
    }
  }

  return(result)
}

ci_definitions <- list(
  list(var = "ci_primary", label = "Primary CI (original)"),
  list(var = "ci_1.5sd", label = "-1.5 SD decline"),
  list(var = "ci_tight", label = "Tightened cutoffs")
)

ci_sens_results <- bind_rows(
  lapply(ci_definitions, function(d) run_cox_alt(sens, d$var, d$label))
)

# Also run 2-class Cox
run_cox_2class <- function(data, ci_var, label) {
  formula_adj <- as.formula(
    paste0("Surv(surv_time, ", ci_var,
           ") ~ class2_label + age_bl + sex + factor(educ_cat) + rural_w3")
  )

  m <- tryCatch(coxph(formula_adj, data = data), error = function(e) NULL)
  if (is.null(m)) return(NULL)

  s <- summary(m)
  hr <- s$conf.int[1, "exp(coef)"]
  lo <- s$conf.int[1, "lower .95"]
  hi <- s$conf.int[1, "upper .95"]
  pv <- s$coefficients[1, "Pr(>|z|)"]

  tibble(
    definition = label, class = "High Burden (2-class)",
    HR = hr, HR_lower = lo, HR_upper = hi, p = pv
  )
}

ci_2class <- bind_rows(
  lapply(ci_definitions, function(d) run_cox_2class(sens, d$var, paste0(d$label, " (2-class)")))
)

ci_sens_all <- bind_rows(ci_sens_results, ci_2class)
write.csv(ci_sens_all, file.path(OUT_DIR, "ci_sensitivity.csv"), row.names = FALSE)

# Continuous cognition linear model
lm_sens <- lm(cog_w4_revz ~ class_label + age_bl + sex + factor(educ_cat) + rural_w3,
              data = sens)
lm_summary <- tidy(lm_sens) %>% filter(grepl("class_label", term))
write.csv(lm_summary, file.path(OUT_DIR, "ci_continuous_lm.csv"), row.names = FALSE)

cat("\n  CI sensitivity — HR ranges:\n")
print(ci_sens_all %>% select(definition, class, HR, HR_lower, HR_upper) %>%
        mutate(across(where(is.numeric), ~ round(., 3))))

# ── 6. PDB构建敏感性 ─────────────────────────────────────────────────────────
message("\n─── 6. PDB construction sensitivity ───")

# 6a. Z-score mean alternative PDB
raw <- raw %>%
  mutate(
    pdb_zmean_w1 = (as.numeric(base::scale(cesd9_w1)) + as.numeric(base::scale(pain_w1))) / 2,
    pdb_zmean_w2 = (as.numeric(base::scale(cesd9_w2)) + as.numeric(base::scale(pain_w2))) / 2,
    pdb_zmean_w3 = (as.numeric(base::scale(cesd9_w3)) + as.numeric(base::scale(pain_w3))) / 2
  )

# 6b. Pain-only and CESD-only z-scored
raw <- raw %>%
  mutate(
    pain_z_w1 = as.numeric(base::scale(pain_w1)),
    pain_z_w2 = as.numeric(base::scale(pain_w2)),
    pain_z_w3 = as.numeric(base::scale(pain_w3)),
    cesd_z_w1 = as.numeric(base::scale(cesd9_w1)),
    cesd_z_w2 = as.numeric(base::scale(cesd9_w2)),
    cesd_z_w3 = as.numeric(base::scale(cesd9_w3))
  )

# Cox: alternative PDB definitions → CI (using Model 2 adjustment)
run_pdb_alt_cox <- function(data, traj_var, label) {
  data <- data %>% filter(!is.na(!!sym(traj_var)))

  formula_adj <- as.formula(
    paste0("Surv(surv_time, ci_w4) ~ ", traj_var,
           " + age_bl + sex + factor(educ_cat) + rural_w3")
  )

  m <- tryCatch(coxph(formula_adj, data = data), error = function(e) NULL)
  if (is.null(m)) return(NULL)

  s <- summary(m)

  # For 3-class: get coefficients by class
  coef_names <- names(s$conf.int[,1])
  result <- tibble(definition = character(), class = character(),
                   HR = numeric(), HR_lower = numeric(), HR_upper = numeric(), p = numeric())

  for (i in seq_along(coef_names)) {
    cn <- coef_names[i]
    if (cn == traj_var) next  # continuous variable

    cls <- gsub(paste0("^", traj_var), "", cn)
    cls <- gsub("^class_label", "", cls)

    result <- bind_rows(result, tibble(
      definition = label,
      class = cls,
      HR = s$conf.int[i, "exp(coef)"],
      HR_lower = s$conf.int[i, "lower .95"],
      HR_upper = s$conf.int[i, "upper .95"],
      p = s$coefficients[i, "Pr(>|z|)"]
    ))
  }

  return(result)
}

# Map surv_time back
raw$surv_time <- ifelse(raw$ci_w4 == 1, 1.5, 3.0)

pdb_sens <- bind_rows(
  run_pdb_alt_cox(raw, "class_label", "PDB PCA (primary)"),
  # 2-class
  run_pdb_alt_cox(raw %>% filter(!is.na(class2_label)), "class2_label", "PDB PCA 2-class"),
  # Baseline continuous PDB
  {
    m <- coxph(Surv(surv_time, ci_w4) ~ pdb_w3 + age_bl + sex + factor(educ_cat) + rural_w3, data = raw)
    s <- summary(m)
    tibble(definition = "PDB baseline continuous (per-SD)", class = "per-SD W3 PDB",
           HR = s$conf.int[1, "exp(coef)"], HR_lower = s$conf.int[1, "lower .95"],
           HR_upper = s$conf.int[1, "upper .95"], p = s$coefficients[1, "Pr(>|z|)"])
  }
)

# Verify by running 2-class with Cox using surv_time
sens_2c <- raw %>% filter(!is.na(class2_label))
m_2c <- coxph(Surv(surv_time, ci_w4) ~ class2_label + age_bl + sex + factor(educ_cat) + rural_w3, data = sens_2c)
s_2c <- summary(m_2c)
cat("\n  2-class Cox result:\n")
cat(sprintf("  HR=%.3f [%.3f-%.3f], p=%.4f\n",
            s_2c$conf.int[1, "exp(coef)"], s_2c$conf.int[1, "lower .95"],
            s_2c$conf.int[1, "upper .95"], s_2c$coefficients[1, "Pr(>|z|)"]))

write.csv(pdb_sens, file.path(OUT_DIR, "pdb_construction_sensitivity.csv"), row.names = FALSE)

# ── 7. 分类稳健性 ────────────────────────────────────────────────────────────
message("\n─── 7. Classification robustness ───")

# 7a. Class-specific mean posterior probability
# The cox_data has class1_prob - check if we have all class probs
if ("class1_prob" %in% names(cox_raw)) {
  # Calculate class-specific PP from the data
  # We need to map class1_prob consistently
  cat("\n  Class 1 PP available. Class-specific mean PP:\n")
  pp_summary <- cox_raw %>%
    mutate(class_label = recode(as.character(class), !!!label_map)) %>%
    group_by(class_label) %>%
    summarise(
      n = n(),
      mean_PP = mean(class1_prob, na.rm = TRUE),
      min_PP = min(class1_prob, na.rm = TRUE),
      .groups = "drop"
    )
  print(pp_summary)
  write.csv(pp_summary, file.path(OUT_DIR, "class_specific_pp.csv"), row.names = FALSE)
}

# 7b. Exclude ambiguous classifications (max PP < 0.70)
if ("class1_prob" %in% names(cox_raw)) {
  cox_clean <- cox_raw %>%
    filter(class1_prob >= 0.70) %>%
    mutate(class_label_clean = droplevels(class_label))

  if (n_distinct(cox_clean$class_label_clean) >= 2) {
    m_clean <- coxph(Surv(time, ci_w4) ~ class_label_clean + age_bl + sex + factor(educ_cat) + rural_w3,
                     data = cox_clean)
    s_clean <- summary(m_clean)

    cat("\n  Excluding PP<0.70:\n")
    cat(sprintf("  N=%d (removed %d), HRs: ", nrow(cox_clean), nrow(cox_raw) - nrow(cox_clean)))
    for (i in seq_len(nrow(s_clean$conf.int))) {
      cat(sprintf(" %.3f [%.3f-%.3f]", s_clean$conf.int[i, "exp(coef)"],
                  s_clean$conf.int[i, "lower .95"], s_clean$conf.int[i, "upper .95"]))
    }
    cat("\n")
  } else {
    cat("\n  Excluding PP<0.70: insufficient classes remaining\n")
  }
}

# 7c. Class proportion stability by different seeds / bootstrap
# For now, just report the primary 3-class vs 2-class HR comparison table
class_compare <- bind_rows(
  # 3-class Model 2
  {
    m3 <- coxph(Surv(surv_time, ci_w4) ~ class_label + age_bl + sex + factor(educ_cat) + rural_w3,
                data = raw %>% filter(!is.na(class_label)))
    s3 <- summary(m3)
    tibble(
      classification = "3-class LCGA",
      class = c("High Declining", "Escalating"),
      HR = s3$conf.int[1:2, "exp(coef)"],
      HR_lower = s3$conf.int[1:2, "lower .95"],
      HR_upper = s3$conf.int[1:2, "upper .95"]
    )
  },
  # 2-class Model 2
  {
    m2 <- coxph(Surv(surv_time, ci_w4) ~ class2_label + age_bl + sex + factor(educ_cat) + rural_w3,
                data = raw %>% filter(!is.na(class2_label)))
    s2 <- summary(m2)
    tibble(
      classification = "2-class LCGA",
      class = "High Burden vs Stable Low",
      HR = s2$conf.int[1, "exp(coef)"],
      HR_lower = s2$conf.int[1, "lower .95"],
      HR_upper = s2$conf.int[1, "upper .95"]
    )
  }
)

write.csv(class_compare, file.path(OUT_DIR, "class_compare_2v3.csv"), row.names = FALSE)

# ── 8. 保存处理后的数据 ──────────────────────────────────────────────────────
message("\n─── 8. Saving results ───")
save(raw, cox_raw, sens, ci_sens_all, pdb_sens, class_compare,
     file = file.path(OUT_DIR, "charls_sensitivity_results.RData"))

message("\n═══ Phase 1 complete! ═══")
cat("Output files saved to:", OUT_DIR, "\n")
