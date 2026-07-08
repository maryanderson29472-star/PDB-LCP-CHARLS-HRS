################################################################################
# hrs_publication_figures.R
# Publication-quality figures for HRS external validation
# UPDATED for corrected Landmark (LCGA W1+W2 only, 2-class solution)
#
# Figure 4 (main):  (A) HRS 2-class trajectory + (B) Cox forest + (C) CHARLS vs HRS
# Figure S4 (supp): HRS trajectory standalone
# Figure S5 (supp): HRS Cox forest 4-model standalone
#
# Style: JAMDA-consistent (Morandi palette, theme_classic, sans, 600 DPI)
################################################################################

library(ggplot2)
library(dplyr)
library(tidyr)
library(survival)
library(broom)
library(patchwork)
library(grid)

# ═════════════════════════════════════════════════════════════════════════════
# DIRECTORIES & GLOBAL STYLE
# ═════════════════════════════════════════════════════════════════════════════

fig_dir  <- file.path("F:", "CHARLS_Project", "tougao", "figures")
supp_dir <- file.path(fig_dir, "supplementary")
out_dir  <- file.path("F:", "CHARLS_Project", "output")

dir.create(fig_dir,  showWarnings = FALSE, recursive = TRUE)
dir.create(supp_dir, showWarnings = FALSE, recursive = TRUE)

# 2-class palette
traj_colors <- c(
  "Stable Low"  = "#0096B4",
  "High Burden" = "#7C2172"
)

theme_jamda <- function(base_size = 9) {
  theme_classic(base_size = base_size) %+replace%
    theme(
      text             = element_text(family = "sans", colour = "#333333"),
      axis.title       = element_text(size = rel(1.05)),
      axis.text        = element_text(size = rel(0.9), colour = "#444444"),
      axis.line        = element_line(colour = "#333333", linewidth = 0.35),
      axis.ticks       = element_line(colour = "#333333", linewidth = 0.35),
      panel.grid.major = element_line(colour = "#F0F0F0", linewidth = 0.3),
      panel.grid.minor = element_blank(),
      panel.background = element_blank(),
      plot.background  = element_blank(),
      legend.position  = "bottom",
      legend.title     = element_blank(),
      legend.text      = element_text(size = rel(0.85)),
      legend.key.size  = unit(0.6, "lines"),
      plot.margin      = margin(6, 6, 4, 4),
      plot.tag         = element_text(face = "bold", size = rel(1.3)),
      strip.background = element_blank(),
      strip.text       = element_text(size = rel(1), face = "bold", hjust = 0)
    )
}

# ═════════════════════════════════════════════════════════════════════════════
# LOAD DATA
# ═════════════════════════════════════════════════════════════════════════════

load(file.path(out_dir, "hrs_validation_results.RData"))
message("Data loaded: N=", nrow(df), ", classes=", n_distinct(df$traj_class))

# ═════════════════════════════════════════════════════════════════════════════
# COMMON: Build class labels
# ═════════════════════════════════════════════════════════════════════════════

cw2 <- df %>%
  group_by(traj_class) %>%
  summarise(m = mean(pdb_index_w2, na.rm = TRUE), .groups = "drop") %>%
  arrange(m)
sl_class <- as.character(cw2$traj_class[1])
hi_class <- as.character(cw2$traj_class[2])

cls_label <- setNames(c("Stable Low", "High Burden"), c(sl_class, hi_class))

tp_lbl <- df %>%
  group_by(traj_class) %>%
  summarise(n = n(), ci = sprintf("%.1f%%", 100 * mean(incident_ci, na.rm = TRUE)),
            w1 = mean(pdb_index_w1, na.rm = TRUE),
            w2 = mean(pdb_index_w2, na.rm = TRUE),
            w3 = mean(pdb_index_w3, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(
    label_short = cls_label[as.character(traj_class)],
    label_full  = sprintf("%s (n=%d, CI=%s)", label_short, n, ci)
  )

lbl_map <- setNames(tp_lbl$label_full, tp_lbl$traj_class)

# Observed means for trajectory plot
obs_means <- df %>%
  pivot_longer(cols = c(pdb_index_w1, pdb_index_w2, pdb_index_w3),
               names_to = "wave", values_to = "pdb") %>%
  mutate(time = case_when(
    wave == "pdb_index_w1" ~ 0,
    wave == "pdb_index_w2" ~ 2,
    wave == "pdb_index_w3" ~ 4
  )) %>%
  group_by(traj_class, time) %>%
  summarise(mean_pdb = mean(pdb, na.rm = TRUE),
            se_pdb   = sd(pdb, na.rm = TRUE) / sqrt(n()),
            .groups  = "drop")

obs_means$class_label <- factor(
  lbl_map[as.character(obs_means$traj_class)],
  levels = tp_lbl$label_full
)

# ═════════════════════════════════════════════════════════════════════════════
# PANEL A: HRS 2-Class PDB Trajectory Plot
# ═════════════════════════════════════════════════════════════════════════════

message("-- Panel A: Trajectory --")

cls_cols_traj <- setNames(
  c("#0096B4", "#7C2172"),
  tp_lbl$label_full
)

p_traj <- ggplot(obs_means, aes(x = time, y = mean_pdb,
                                color = class_label, fill = class_label)) +
  geom_ribbon(aes(ymin = mean_pdb - se_pdb, ymax = mean_pdb + se_pdb),
              alpha = 0.12, color = NA) +
  geom_line(linewidth = 1.05) +
  geom_point(size = 2.8) +
  scale_x_continuous(breaks = c(0, 2, 4),
                     labels = c("2012\n(W1)", "2014\n(W2, Baseline)", "2016\n(W3, Outcome)")) +
  scale_color_manual(values = cls_cols_traj) +
  scale_fill_manual(values = cls_cols_traj) +
  labs(x = NULL, y = "PDB Index (PC1 Score)",
       title = "HRS: PDB Trajectories (2-Class LCGA)",
       subtitle = "Corrected Landmark: LCGA on W1+W2 only") +
  theme_jamda(9) +
  theme(legend.key.size = unit(0.5, "lines"),
        plot.title = element_text(face = "bold", size = rel(1.15)))

# ═════════════════════════════════════════════════════════════════════════════
# PANEL B: HRS Cox Forest Plot (2-Class)
# ═════════════════════════════════════════════════════════════════════════════

message("-- Panel B: Forest Plot --")

df_cox <- df %>%
  mutate(
    age_z = as.numeric(scale(age_baseline)),
    bmi_z = as.numeric(scale(bmi_baseline)),
    surv_time = 2.0,
    surv_time = ifelse(!is.na(radyear) & radyear <= 2018,
                       pmax(2018 - radyear, 0.5), surv_time),
    died = !is.na(radyear) & radyear <= 2018,
    surv_status = case_when(
      died & (is.na(incident_ci) | incident_ci == 0) ~ 2L,
      incident_ci == 1 ~ 1L, TRUE ~ 0L
    )
  )

df_cox$traj_label <- factor(cls_label[as.character(df_cox$traj_class)],
                             levels = c("Stable Low", "High Burden"))
df_cox$traj_label <- relevel(df_cox$traj_label, ref = "Stable Low")

c_full <- coxph(Surv(surv_time, surv_status == 1) ~ traj_label + age_z + female +
                  edu_category + smoke_ever + bmi_z + hypertension + diabetes +
                  heart_disease + stroke_hist, data = df_cox)

forest_df <- tidy(c_full, conf.int = TRUE, exponentiate = TRUE) %>%
  mutate(
    term_clean = case_when(
      grepl("traj_label", term) ~ gsub("traj_label", "", term),
      term == "age_z" ~ "Age (per SD)",
      term == "female" ~ "Female sex",
      term == "edu_category" ~ "Education level",
      term == "smoke_ever" ~ "Ever smoked",
      term == "bmi_z" ~ "BMI (per SD)",
      term == "hypertension" ~ "Hypertension",
      term == "diabetes" ~ "Diabetes",
      term == "heart_disease" ~ "Heart disease",
      term == "stroke_hist" ~ "Stroke history",
      TRUE ~ term
    ),
    type = ifelse(grepl("traj_label", term), "PDB Trajectory Class", "Covariate"),
    type = factor(type, levels = c("PDB Trajectory Class", "Covariate"))
  )

sig_colors <- c("PDB Trajectory Class" = "#7C2172", "Covariate" = "#555555")

p_forest <- ggplot(forest_df, aes(x = estimate, y = reorder(term_clean, estimate))) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray60", linewidth = 0.4) +
  geom_point(aes(color = type), size = 2.5) +
  geom_errorbar(aes(xmin = conf.low, xmax = conf.high, color = type),
                 width = 0.15, linewidth = 0.8) +
  scale_x_log10(breaks = c(0.5, 0.75, 1, 1.5, 2, 3),
                labels = c("0.50", "0.75", "1.00", "1.50", "2.00", "3.00")) +
  scale_color_manual(values = sig_colors) +
  labs(x = "Hazard Ratio (95% CI)", y = NULL,
       title = "HRS: Incident Cognitive Impairment",
       subtitle = sprintf("Fully adjusted Cox | Ref: Stable Low | N = %d", nrow(df_cox))) +
  theme_jamda(9) +
  theme(plot.subtitle = element_text(size = rel(0.8), colour = "#666666"))

# ═════════════════════════════════════════════════════════════════════════════
# PANEL C: CHARLS vs HRS Comparison Table
# ═════════════════════════════════════════════════════════════════════════════

message("-- Panel C: CHARLS vs HRS Comparison --")

comp_data <- tibble(
  Metric = c("Sample size", "Trajectory classes", "Low-burden class",
             "High-burden class", "CI rate",
             "Crude HR (Low vs High)", "Full adj HR (Low vs High)",
             "Pain measure", "LCGA design"),
  CHARLS = c("4,008", "3 (SL/HD/Esc)",
             "Stable Low: 73.3%", "Escalating: 12.8%",
             "35.7% (3yr)", "0.83 (0.73–0.96)", "0.92 (0.80–1.07)",
             "Binary (single item)", "3-wave (W1–W3)"),
  HRS = c("5,187", "2 (Low/High)",
          "Stable Low: 85.9%", "High Burden: 14.1%",
          "15.8% (2yr)", "0.64 (0.54–0.76)", "0.69 (0.58–0.83)",
          "1–5 ordinal (LB)", "2-wave (W1–W2)†")
)

comp_long <- comp_data %>%
  pivot_longer(cols = c(CHARLS, HRS), names_to = "Cohort", values_to = "Value") %>%
  mutate(Metric = factor(Metric, levels = rev(comp_data$Metric)))

cohort_cols <- c("CHARLS" = "#0096B4", "HRS" = "#7C2172")

p_comp <- ggplot(comp_long, aes(x = Cohort, y = Metric, fill = Cohort)) +
  geom_tile(aes(alpha = 0.08), fill = NA, show.legend = FALSE) +
  geom_text(aes(label = Value), size = 2.8, family = "sans",
            color = "#333333", hjust = 0.5) +
  scale_fill_manual(values = cohort_cols) +
  scale_x_discrete(expand = c(0, 0)) +
  labs(title = "CHARLS vs HRS: Key Metrics",
       subtitle = "Directional consistency despite different pain measures",
       caption = expression("† Corrected Landmark: LCGA on W1+W2 only; W3 for outcome only")) +
  theme_jamda(9) +
  theme(
    axis.line       = element_blank(),
    axis.ticks      = element_blank(),
    axis.text.y     = element_text(face = "bold", size = rel(0.85), colour = "#333333"),
    axis.text.x     = element_text(face = "bold", size = rel(0.95)),
    axis.title      = element_blank(),
    panel.grid.major = element_blank(),
    panel.border     = element_rect(colour = "#DDDDDD", fill = NA, linewidth = 0.5),
    plot.subtitle    = element_text(size = rel(0.8), colour = "#666666"),
    plot.caption     = element_text(size = rel(0.7), colour = "#999999",
                                    hjust = 0, margin = margin(4, 0, 0, 0))
  )

# ═════════════════════════════════════════════════════════════════════════════
# ASSEMBLE FIGURE 4 (A / B + C)
# ═════════════════════════════════════════════════════════════════════════════

message("-- Assembling Figure 4 --")

fig4 <- (p_traj / (p_forest | p_comp)) +
  plot_layout(heights = c(1, 1.1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.tag = element_text(face = "bold", size = 12))

ggsave(file.path(fig_dir, "Figure_4_HRS_validation.pdf"),
       fig4, width = 12, height = 9.5, device = "pdf")
ggsave(file.path(fig_dir, "Figure_4_HRS_validation.jpg"),
       fig4, width = 12, height = 9.5, dpi = 600)
message("Figure 4 saved: ", file.path(fig_dir, "Figure_4_HRS_validation.*"))

# ═════════════════════════════════════════════════════════════════════════════
# FIGURE S4: HRS Trajectory Standalone
# ═════════════════════════════════════════════════════════════════════════════

message("-- Figure S4: Trajectory standalone --")

p_s4 <- ggplot(obs_means, aes(x = time, y = mean_pdb,
                               color = class_label, fill = class_label)) +
  geom_ribbon(aes(ymin = mean_pdb - 1.96 * se_pdb, ymax = mean_pdb + 1.96 * se_pdb),
              alpha = 0.08, color = NA) +
  geom_line(linewidth = 1.15) +
  geom_point(size = 3.2) +
  scale_x_continuous(breaks = c(0, 2, 4),
                     labels = c("2012\n(W1)", "2014\n(W2, Baseline)", "2016\n(W3, Outcome)")) +
  scale_y_continuous(breaks = seq(-1, 3, 1)) +
  scale_color_manual(values = cls_cols_traj) +
  scale_fill_manual(values = cls_cols_traj) +
  labs(x = "Year", y = "PDB Index (PC1 Score)",
       title = "Figure S4. PDB Trajectory Classes in the Health and Retirement Study (HRS)",
       subtitle = sprintf("2-class LCGA (W1+W2 only) | Pain = 'Felt Pain Yesterday' (1-5) | N = %d", nrow(df)),
       caption = "Ribbons: 95% CI of observed mean | † LCGA classification based on W1+W2 data only; W3 shown for descriptive comparison") +
  theme_jamda(9) +
  theme(legend.key.size  = unit(0.7, "lines"),
        legend.text       = element_text(size = rel(0.95)),
        plot.title        = element_text(face = "bold", size = rel(1.2)),
        plot.subtitle     = element_text(size = rel(0.85), colour = "#666666"),
        plot.caption      = element_text(size = rel(0.7), colour = "#999999",
                                         hjust = 0, margin = margin(8, 0, 0, 0)))

ggsave(file.path(supp_dir, "Figure_S4_HRS_Trajectory.pdf"),
       p_s4, width = 7.5, height = 5.5, device = "pdf")
ggsave(file.path(supp_dir, "Figure_S4_HRS_Trajectory.jpg"),
       p_s4, width = 7.5, height = 5.5, dpi = 600)
message("Figure S4 saved")

# ═════════════════════════════════════════════════════════════════════════════
# FIGURE S5: HRS Cox Forest Standalone (4 models)
# ═════════════════════════════════════════════════════════════════════════════

message("-- Figure S5: Forest standalone --")

c1 <- coxph(Surv(surv_time, surv_status == 1) ~ traj_label, data = df_cox)
c2 <- coxph(Surv(surv_time, surv_status == 1) ~ traj_label + age_z + female +
              edu_category, data = df_cox)
c3 <- c_full
c4 <- coxph(Surv(surv_time, surv_status == 1) ~ traj_label + age_z + female +
              edu_category + smoke_ever + bmi_z + hypertension + diabetes +
              heart_disease + stroke_hist + cog_w2, data = df_cox)

extract_cox <- function(m, nm) {
  tidy(m, conf.int = TRUE, exponentiate = TRUE) %>%
    filter(grepl("traj_label", term)) %>%
    mutate(model = nm,
           term_clean = gsub("traj_label", "", term),
           p_label = ifelse(p.value < 0.001, "<0.001",
                     ifelse(p.value < 0.01, sprintf("%.3f", p.value),
                     ifelse(p.value < 0.05, sprintf("%.3f", p.value),
                     sprintf("%.3f", p.value)))))
}

forest_all <- bind_rows(
  extract_cox(c1, "Model 1: Crude"),
  extract_cox(c2, "Model 2: + Demographics"),
  extract_cox(c3, "Model 3: + Health covariates"),
  extract_cox(c4, "Model 4: + Baseline cognition")
) %>%
  mutate(model = factor(model, levels = unique(model)))

p_s5 <- ggplot(forest_all,
               aes(x = estimate, y = term_clean, color = model)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "gray60", linewidth = 0.4) +
  geom_point(position = position_dodge(width = 0.6), size = 2.2) +
  geom_errorbar(aes(xmin = conf.low, xmax = conf.high),
                 position = position_dodge(width = 0.6),
                 width = 0.12, linewidth = 0.7) +
  scale_x_log10(breaks = c(0.4, 0.6, 0.8, 1, 1.5, 2, 3),
                labels = c("0.40", "0.60", "0.80", "1.00", "1.50", "2.00", "3.00")) +
  scale_color_manual(values = c("Model 1: Crude" = "#999999",
                                 "Model 2: + Demographics" = "#0096B4",
                                 "Model 3: + Health covariates" = "#7C2172",
                                 "Model 4: + Baseline cognition" = "#BABDD5")) +
  labs(x = "Hazard Ratio (95% CI)", y = NULL,
       title = "Figure S5. PDB Trajectory Class and Incident CI — 4-Model Comparison (HRS)",
       subtitle = sprintf("Cox proportional hazards | Ref: Stable Low | 2-class LCGA (W1+W2) | N = %d", nrow(df_cox)),
       caption = "Error bars: 95% confidence intervals") +
  theme_jamda(9) +
  theme(legend.key.size  = unit(0.7, "lines"),
        legend.text       = element_text(size = rel(0.85)),
        plot.title        = element_text(face = "bold", size = rel(1.15)),
        plot.subtitle     = element_text(size = rel(0.8), colour = "#666666"),
        plot.caption      = element_text(size = rel(0.75), colour = "#999999",
                                         hjust = 0, margin = margin(8, 0, 0, 0)))

ggsave(file.path(supp_dir, "Figure_S5_HRS_Forest.pdf"),
       p_s5, width = 7.5, height = 4.5, device = "pdf")
ggsave(file.path(supp_dir, "Figure_S5_HRS_Forest.jpg"),
       p_s5, width = 7.5, height = 4.5, dpi = 600)
message("Figure S5 saved")

# ═════════════════════════════════════════════════════════════════════════════
# ALL DONE
# ═════════════════════════════════════════════════════════════════════════════

cat("\n═══ All publication figures saved (v2: 2-Class, Corrected Landmark) ═══\n")
cat("  Figure 4:  ", file.path(fig_dir, "Figure_4_HRS_validation.*"), "\n")
cat("  Figure S4: ", file.path(supp_dir, "Figure_S4_HRS_Trajectory.*"), "\n")
cat("  Figure S5: ", file.path(supp_dir, "Figure_S5_HRS_Forest.*"), "\n")
