# Build all 3 main text tables (CSV format, ready for kable)
library(tidyverse); library(msm)
id <- "F:/CHARLS_Project/NEW idea"
load(file.path(id, "data", "analysis_data.RData"))
load(file.path(id, "results", "msm_primary_results.RData"))
load(file.path(id, "results", "adjusted_models.RData"))
load(file.path(id, "results", "sensitivity_results.RData"))
load(file.path(id, "results", "sensitivity_extra_results.RData"))
load(file.path(id, "results", "life_expectancy_results.RData"))
load(file.path(id, "results", "sensitivity_p2_results.RData"))
load(file.path(id, "results", "intervention_age_results.RData"))

# ─── TABLE 1: Baseline Characteristics (condensed) ────────────────────────
df <- df_wide_full %>% mutate(
  egdr_tertile = factor(ntile(eGDR, 3), 1:3, c("T1 (Low eGDR)", "T2 (Intermediate)", "T3 (High eGDR)")),
  female = ifelse(gender == "Female", 1L, 0L),
  rural_bin = ifelse(rural == "Rural", 1L, 0L),
  married_bin = ifelse(marital == "Married", 1L, 0L),
  smoke_ever = ifelse(smoke == "Ever", 1L, 0L),
  drink_ever = ifelse(drink == "Ever", 1L, 0L),
  dm = ifelse(cum_dm_w1 == 1, 1L, 0L),
  heart = ifelse(cum_heart_w1 == 1, 1L, 0L),
  stroke = ifelse(cum_stroke_w1 == 1, 1L, 0L),
  htn = ifelse(htn_w1 == 1, 1L, 0L)
)

fmt_m <- function(x, d = 1) sprintf("%.1f (%.1f)", mean(x, na.rm = TRUE), sd(x, na.rm = TRUE))
fmt_med <- function(x, d = 1) sprintf("%.1f (%.1f, %.1f)", median(x, na.rm = TRUE), quantile(x, 0.25, na.rm = TRUE), quantile(x, 0.75, na.rm = TRUE))
fmt_n <- function(x, lvl) sprintf("%d (%.1f%%)", sum(x == lvl, na.rm = TRUE), 100 * mean(x == lvl, na.rm = TRUE))

make_t1 <- function(var, label, type = "continuous", nonnormal = FALSE, lvl = NULL) {
  overall <- if (type == "cat") fmt_n(df[[var]], lvl) else if (nonnormal) fmt_med(df[[var]]) else fmt_m(df[[var]])
  by_t <- sapply(levels(df$egdr_tertile), function(t) {
    sub <- df %>% filter(egdr_tertile == t)
    if (type == "cat") fmt_n(sub[[var]], lvl) else if (nonnormal) fmt_med(sub[[var]]) else fmt_m(sub[[var]])
  })
  p <- if (type == "cat") {
    suppressWarnings(chisq.test(table(df$egdr_tertile, df[[var]]))$p.value)
  } else if (nonnormal) {
    kruskal.test(df[[var]] ~ df$egdr_tertile)$p.value
  } else {
    summary(aov(df[[var]] ~ df$egdr_tertile))[[1]][1, "Pr(>F)"]
  }
  c(label, overall, by_t, ifelse(p < 0.001, "<0.001", sprintf("%.3f", p)))
}

t1_rows <- list()
add <- function(x) { t1_rows[[length(t1_rows) + 1]] <<- x }
sec <- function(s) add(c(s, "", "", "", "", ""))

sec("Demographics")
add(make_t1("age_w1", "Age, years"))
add(make_t1("female", "Female, n (%)", "cat", lvl = 1))
add(make_t1("married_bin", "Married, n (%)", "cat", lvl = 1))
add(make_t1("rural_bin", "Rural residence, n (%)", "cat", lvl = 1))
sec("Clinical measurements")
add(make_t1("bmi_w1", "BMI, kg/m2"))
add(make_t1("wc_w1", "Waist circumference, cm"))
add(make_t1("sbp_w1", "Systolic BP, mmHg"))
add(make_t1("dbp_w1", "Diastolic BP, mmHg"))
add(make_t1("htn", "Hypertension, n (%)", "cat", lvl = 1))
sec("Baseline CMD status")
add(make_t1("state_w1", "CMD-free, n (%)", "cat", lvl = 0))
add(make_t1("dm", "Diabetes, n (%)", "cat", lvl = 1))
add(make_t1("heart", "Heart disease, n (%)", "cat", lvl = 1))
add(make_t1("stroke", "Stroke, n (%)", "cat", lvl = 1))
sec("Blood biomarkers")
add(make_t1("glu", "Fasting glucose, mg/dL"))
add(make_t1("hba1c", "HbA1c, %"))
add(make_t1("tc", "Total cholesterol, mg/dL"))
add(make_t1("hdl", "HDL cholesterol, mg/dL"))
add(make_t1("ldl", "LDL cholesterol, mg/dL"))
add(make_t1("tg", "Triglycerides, mg/dL", nonnormal = TRUE))
add(make_t1("crp", "C-reactive protein, mg/L", nonnormal = TRUE))
sec("IR index")
add(make_t1("eGDR", "eGDR"))

t1_mat <- do.call(rbind, t1_rows)
colnames(t1_mat) <- c("Characteristic", "Overall (N = 6,175)", "T1 (N = 2,059)", "T2 (N = 2,058)", "T3 (N = 2,058)", "P value")
write.csv(t1_mat, file.path(id, "results", "table1_main.csv"), row.names = FALSE)
cat("Table 1 saved\n")

# ─── TABLE 2: Transition-Specific HRs + E-values ──────────────────────────
tn <- c("CMD-free -> 1CMD", "CMD-free -> CMM", "CMD-free -> Death",
        "1CMD -> CMM", "1CMD -> Death", "CMM -> Death")

hr_ci <- function(o, i) sprintf("%.2f (%.2f-%.2f)", o[i,"HR"], o[i,"L"], o[i,"U"])

t2 <- data.frame(
  Transition = tn,
  `M1: Unadjusted` = sapply(1:6, function(i) hr_ci(hr_mat, i)),
  `M3: Fully adjusted` = sapply(1:6, function(i) hr_ci(hr_m3, i)),
  `S3: Harmonized DM` = sapply(1:6, function(i) hr_ci(hr_s3, i)),
  check.names = FALSE
)

# Add E-values from evalue_table
ev <- read.csv(file.path(id, "results", "evalue_table.csv"))
t2$`E-value` <- sprintf("%.2f", ev$E_value)
t2$`E-value CI` <- sprintf("%.2f", ev$E_value_CI)

write.csv(t2, file.path(id, "results", "table2_main.csv"), row.names = FALSE)
cat("Table 2 saved\n")

# ─── TABLE 3: CMM-Free Life Expectancy ───────────────────────────────────
le20 <- le_results %>% filter(horizon == 20) %>% arrange(start_state, eGDR_level) %>% mutate(
  eGDR = rep(c("+2 SD (Best IR)", "+1 SD", "Mean eGDR", "-1 SD", "-2 SD (Worst IR)"), 2),
  Start = ifelse(start_state == 1, "CMD-free", "1CMD"),
  Total_LE = sprintf("%.1f", total_alive),
  `CMD-free` = sprintf("%.1f", CMD_free_LE),
  `1CMD` = sprintf("%.1f", years_1CMD),
  CMM = sprintf("%.1f", years_CMM),
  `CMM-free` = sprintf("%.1f", CMM_free_LE),
  `% CMM-free` = sprintf("%.0f", pct_CMM_free))

le40 <- le_results %>% filter(horizon == 40) %>% arrange(start_state, eGDR_level) %>% mutate(
  eGDR = rep(c("+2 SD (Best IR)", "+1 SD", "Mean eGDR", "-1 SD", "-2 SD (Worst IR)"), 2),
  Start = ifelse(start_state == 1, "CMD-free", "1CMD"),
  Total_LE = sprintf("%.1f", total_alive),
  `CMD-free` = sprintf("%.1f", CMD_free_LE),
  `1CMD` = sprintf("%.1f", years_1CMD),
  CMM = sprintf("%.1f", years_CMM),
  `CMM-free` = sprintf("%.1f", CMM_free_LE),
  `% CMM-free` = sprintf("%.0f", pct_CMM_free))

# Panel A: CMD-free, 20yr; Panel B: 1CMD, 20yr; Panel C: 40yr overview
t3a <- le20 %>% filter(Start == "CMD-free") %>% select(eGDR, Total_LE, `CMD-free`, `1CMD`, CMM, `CMM-free`, `% CMM-free`)
t3b <- le20 %>% filter(Start == "1CMD") %>% select(eGDR, Total_LE, `CMD-free`, `1CMD`, CMM, `CMM-free`, `% CMM-free`)
t3c <- le40 %>% filter(Start == "CMD-free") %>% select(eGDR, Total_LE, `CMD-free`, `1CMD`, CMM, `CMM-free`, `% CMM-free`)

write.csv(t3a, file.path(id, "results", "table3a_cmdfree_20yr.csv"), row.names = FALSE)
write.csv(t3b, file.path(id, "results", "table3b_1cmd_20yr.csv"), row.names = FALSE)
write.csv(t3c, file.path(id, "results", "table3c_cmdfree_40yr.csv"), row.names = FALSE)
cat("Table 3 saved (3 panels)\n")

cat("===== ALL TABLES COMPLETE =====\n")
