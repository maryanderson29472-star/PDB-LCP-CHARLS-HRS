################################################################################
# figure4_cross_cohort_validation.R
# Figure 4: Cross-Cohort Conceptual Validation
#   A) HRS 2-class trajectory (W1-W2 only) — red/orange for High Burden
#   B) Unified forest: streamlined to key estimates
#   C) Cohort comparison infobox
################################################################################

library(tidyverse)
library(ggplot2)
library(patchwork)
library(grid)
library(gridExtra)

OUT_DIR <- file.path("F:", "CHARLS_Project", "output", "主论文", "v5_figures")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

RISK_RED    <- "#D73027"
RISK_ORANGE <- "#FC8D59"
STABLE_BLUE <- "#4575B4"
STABLE_GREY <- "#9E9E9E"

# ── Figure 4A: HRS 2-class trajectory plot ─────────────────────────────────
load(file.path("F:", "CHARLS_Project", "output", "hrs_validation_results.RData"))

traj_data <- df %>%
  group_by(traj_class) %>%
  summarise(
    n = n(),
    w1 = mean(pdb_index_w1, na.rm = TRUE),
    w2 = mean(pdb_index_w2, na.rm = TRUE),
    w3 = mean(pdb_index_w3, na.rm = TRUE),
    se_w1 = sd(pdb_index_w1, na.rm = TRUE) / sqrt(sum(!is.na(pdb_index_w1))),
    se_w2 = sd(pdb_index_w2, na.rm = TRUE) / sqrt(sum(!is.na(pdb_index_w2))),
    se_w3 = sd(pdb_index_w3, na.rm = TRUE) / sqrt(sum(!is.na(pdb_index_w3))),
    .groups = "drop"
  )

traj_data <- traj_data %>%
  arrange(w2) %>%
  mutate(
    label = ifelse(row_number() == 1, "Stable Low (n = 4,461)", "High Burden (n = 726)"),
    label = factor(label, levels = c("Stable Low (n = 4,461)", "High Burden (n = 726)"))
  )

traj_long <- traj_data %>%
  select(label, w1, w2, w3, se_w1, se_w2, se_w3) %>%
  pivot_longer(cols = c(w1, w2, w3), names_to = "wave", values_to = "pdb") %>%
  mutate(
    time = case_when(wave == "w1" ~ 0, wave == "w2" ~ 2, wave == "w3" ~ 4),
    se = case_when(wave == "w1" ~ se_w1, wave == "w2" ~ se_w2, wave == "w3" ~ se_w3),
    used_in_lcga = time <= 2
  )

p4a <- ggplot(traj_long, aes(x = time, y = pdb, color = label, shape = used_in_lcga)) +
  geom_linerange(aes(ymin = pdb - se, ymax = pdb + se), alpha = 0.5, show.legend = FALSE) +
  geom_point(size = 3.5, stroke = 1.2, fill = "white") +
  geom_line(aes(linetype = used_in_lcga), size = 1) +
  geom_text(
    data = traj_long %>% filter(time == 2),
    aes(x = time + 0.15, label = gsub(" \\(n.*", "", label)),
    hjust = 0, size = 3.0, fontface = "bold", show.legend = FALSE
  ) +
  scale_color_manual(values = c("Stable Low (n = 4,461)" = STABLE_BLUE,
                                 "High Burden (n = 726)" = RISK_RED)) +
  scale_x_continuous(breaks = c(0, 2, 4),
                     labels = c("2012\n(Wave 11)", "2014\n(Wave 12)", "2016\n(Wave 13)")) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                     labels = c("TRUE" = "Used in LCGA", "FALSE" = "Outcome only\n(not in LCGA)")) +
  scale_linetype_manual(values = c("TRUE" = "solid", "FALSE" = "dashed")) +
  labs(
    title = "A  HRS PDB Trajectories (2-Wave LCGA)",
    x = NULL, y = "PDB Index (PCA-derived)",
    color = NULL, shape = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 11, hjust = 0),
    legend.position = "none",
    axis.title.y = element_text(size = 10),
    axis.text.x = element_text(size = 8),
    plot.margin = margin(10, 10, 5, 10)
  ) +
  guides(
    color = guide_legend(order = 1),
    shape = guide_legend(title = NULL, order = 2,
      override.aes = list(linetype = c("solid", "dashed"))),
    linetype = "none"
  ) +
  annotate("text", x = 3.8, y = max(traj_long$pdb) + 0.1,
           label = "Descriptive only", size = 3, color = "grey50", fontface = "italic") +
  coord_cartesian(ylim = c(min(traj_long$pdb) - 0.3, max(traj_long$pdb) + 0.5),
                  xlim = c(0, 4.25), clip = "off")

ggsave(file.path(OUT_DIR, "Figure_4A_HRS_trajectory.pdf"), p4a, width = 4.2, height = 3.2, device = "pdf")
ggsave(file.path(OUT_DIR, "Figure_4A_HRS_trajectory.png"), p4a, width = 4.2, height = 3.2, dpi = 300)

# ── Figure 4B: Streamlined Cross-Cohort Forest ────────────────────────────
forest_data <- tibble(
  cohort = c("CHARLS", "CHARLS", "CHARLS", "HRS"),
  label = c("High Declining", "Escalating", "PDB per-SD", "High Burden"),
  hr = c(1.26, 1.20, 1.15, 1.56),
  lower = c(1.09, 1.05, 1.08, 1.31),
  upper = c(1.44, 1.38, 1.23, 1.86),
  color = c(RISK_RED, RISK_ORANGE, "#5B5B5B", RISK_RED),
  shape = c("diamond", "diamond", "square", "diamond"),
  cohort_group = c("CHARLS", "CHARLS", "CHARLS", "HRS")
) %>%
  mutate(
    row_num = row_number(),
    ci_text = sprintf("%.2f [%.2f, %.2f]", hr, lower, upper),
    cohort_group = factor(cohort_group, levels = c("CHARLS", "HRS"))
  )

# HRS per-SD (add if desired)
hrs_persd_row <- tibble(
  cohort = "HRS", label = "PDB per-SD", hr = 1.22, lower = 1.12, upper = 1.32,
  color = "#5B5B5B", shape = "square", cohort_group = "HRS",
  row_num = 5, ci_text = "1.22 [1.12, 1.32]"
)
forest_data <- bind_rows(forest_data, hrs_persd_row)

p4b <- ggplot(forest_data, aes(x = hr, y = reorder(row_num, desc(row_num)))) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = lower, xmax = upper, color = color),
                 height = 0.2, linewidth = 1.2, show.legend = FALSE) +
  geom_point(aes(color = color, shape = shape),
             size = 4, stroke = 1.2, fill = "white", show.legend = FALSE) +
  scale_color_identity() +
  scale_shape_manual(values = c("diamond" = 18, "square" = 23)) +
  scale_x_log10(breaks = c(0.8, 1.0, 1.25, 1.5, 2.0, 2.5),
                labels = c("0.80", "1.00", "1.25", "1.50", "2.00", "2.50")) +
  coord_cartesian(xlim = c(0.72, 2.85), clip = "off") +
  labs(
    title = "B  PDB Burden → Incident CI Risk: Cross-Cohort Comparison",
    x = "Hazard Ratio (95% CI)", y = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 11, hjust = 0),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    plot.margin = margin(10, 28, 5, 10)
  )

# Annotations
y_vals <- rev(seq_len(nrow(forest_data)))
for (i in seq_along(y_vals)) {
  d <- forest_data[i, ]
  # Left label
  p4b <- p4b + annotate("text", x = 0.74, y = y_vals[i],
                        label = d$label, hjust = 0, size = 3.3)
  # Right CI text
  x_right <- 2.72
  p4b <- p4b + annotate("text", x = x_right, y = y_vals[i],
                        label = d$ci_text, hjust = 1, size = 3,
                        color = d$color, fontface = "bold")
}

# Cohort headers
p4b <- p4b +
  annotate("text", x = 0.74, y = max(y_vals) + 0.5,
           label = "CHARLS (primary)", hjust = 0, size = 3.8,
           fontface = "bold", color = RISK_RED) +
  annotate("text", x = 0.74, y = min(y_vals) + 1.5,
           label = "HRS (validation)", hjust = 0, size = 3.8,
           fontface = "bold", color = STABLE_BLUE)

ggsave(file.path(OUT_DIR, "Figure_4B_cross_cohort_forest.pdf"), p4b,
       width = 8.8, height = 3.5, device = "pdf")
ggsave(file.path(OUT_DIR, "Figure_4B_cross_cohort_forest.png"), p4b,
       width = 8.8, height = 3.5, dpi = 300)

# ── Figure 4C: Conceptual validation matrix ───────────────────────────────
validation_matrix <- tribble(
  ~Domain, ~CHARLS, ~HRS, ~Interpretation,
  "Pain measure",
  "Binary chronic pain\npresence",
  "1-5 ordinal pain\nyesterday",
  "Different measurement\nsame risk direction",
  "Trajectory structure",
  "3 classes\nW1-W3",
  "2 classes\nW1-W2",
  "Conceptual, not direct\ntrajectory replication",
  "High-burden risk",
  "HR 1.20-1.26\nclass estimates",
  "HR 1.56\nHigh vs Low",
  "Elevated PDB marks\nhigher CI risk",
  "Continuous PDB",
  "HR 1.15\nper SD",
  "HR 1.22\nper SD",
  "Consistent dose-response\ngradient"
) %>%
  mutate(row = rev(row_number()))

matrix_long <- validation_matrix %>%
  select(row, Domain, CHARLS, HRS, Interpretation) %>%
  pivot_longer(cols = c(Domain, CHARLS, HRS, Interpretation),
               names_to = "column", values_to = "label") %>%
  mutate(
    column = factor(column, levels = c("Domain", "CHARLS", "HRS", "Interpretation")),
    x = as.numeric(column),
    fill_group = case_when(
      column == "Domain" ~ "Domain",
      column == "CHARLS" ~ "CHARLS",
      column == "HRS" ~ "HRS",
      TRUE ~ "Interpretation"
    )
  )

header_data <- tibble(
  column = factor(c("Domain", "CHARLS", "HRS", "Interpretation"),
                  levels = c("Domain", "CHARLS", "HRS", "Interpretation")),
  x = 1:4,
  label = c("Validation domain", "CHARLS primary", "HRS validation", "What it means")
)

p4c <- ggplot(matrix_long, aes(x = x, y = row)) +
  geom_tile(aes(fill = fill_group), width = 0.98, height = 0.90,
            colour = "white", linewidth = 0.6) +
  geom_text(aes(label = label, fontface = ifelse(column == "Domain", "bold", "plain")),
            size = 3.0, lineheight = 0.92, colour = "#222222") +
  geom_text(data = header_data, aes(x = x, y = 4.85, label = label),
            inherit.aes = FALSE, size = 3.2, fontface = "bold",
            colour = "#222222") +
  scale_fill_manual(values = c(
    "Domain" = "#F2F2F2",
    "CHARLS" = "#FDE0DD",
    "HRS" = "#E6F0FA",
    "Interpretation" = "#F5F5F5"
  )) +
  coord_cartesian(xlim = c(0.5, 4.5), ylim = c(0.45, 5.15), clip = "off") +
  labs(title = "C  Conceptual Validation Matrix") +
  theme_void(base_size = 11) +
  theme(
    legend.position = "none",
    plot.title = element_text(face = "bold", size = 11, hjust = 0,
                              margin = margin(b = 8)),
    plot.margin = margin(8, 8, 8, 8)
  )

ggsave(file.path(OUT_DIR, "Figure_4C_conceptual_validation.pdf"), p4c,
       width = 8.8, height = 3.6, device = "pdf")
ggsave(file.path(OUT_DIR, "Figure_4C_conceptual_validation.png"), p4c,
       width = 8.8, height = 3.6, dpi = 300)

old_c_pdf <- file.path(OUT_DIR, "Figure_4C_cohort_comparison.pdf")
old_c_png <- file.path(OUT_DIR, "Figure_4C_cohort_comparison.png")
if (file.exists(old_c_pdf)) file.remove(old_c_pdf)
if (file.exists(old_c_png)) file.remove(old_c_png)

# ── Combined Figure 4 ─────────────────────────────────────────────────────
layout <- "
AABBBB
CCCCCC
"
p4_combined <- wrap_plots(
  A = p4a, B = p4b, C = p4c,
  design = layout,
  heights = c(1.0, 1.05)
) + plot_annotation(tag_levels = NULL)

ggsave(file.path(OUT_DIR, "Figure_4_combined.pdf"), p4_combined,
       width = 12.5, height = 7.2, device = "pdf")
ggsave(file.path(OUT_DIR, "Figure_4_combined.png"), p4_combined,
       width = 12.5, height = 7.2, dpi = 300)

message("═══ Figure 4 complete! ═══")
