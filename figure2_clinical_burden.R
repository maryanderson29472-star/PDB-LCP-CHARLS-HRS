################################################################################
# figure2_clinical_burden.R
# Figure 2: Clinical Burden — CHARLS
#   A) DFLE bar chart (horizontal stacked)
#   B) Mediation comparison: primary vs time-lagged side-by-side
################################################################################

library(tidyverse)
library(ggplot2)
library(patchwork)

OUT_DIR <- file.path("F:", "CHARLS_Project", "output", "主论文", "v5_figures")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

RISK_RED <- "#D73027"

# ── Figure 2A: DFLE Stacked Bar Chart ─────────────────────────────────────
# Data from Markov healthspan model (prior analysis)
healthspan_data <- data.frame(
  group = factor(c("Stable Low", "Stable Low",
                   "High Declining", "High Declining",
                   "Escalating", "Escalating"),
                 levels = c("Stable Low", "High Declining", "Escalating")),
  state = factor(c("DFLE", "CI", "DFLE", "CI", "DFLE", "CI"),
                 levels = c("CI", "DFLE")),
  years = c(7.48, 2.52, 7.39, 2.61, 7.18, 2.82),
  lower = c(7.35, NA, 7.15, NA, 6.98, NA),
  upper = c(7.61, NA, 7.63, NA, 7.38, NA),
  stringsAsFactors = FALSE
)

# Per-segment text colour
healthspan_data$text_colour <- ifelse(healthspan_data$state == "DFLE",
                                       "white", "grey25")

# Error bar helper
dfle_error <- data.frame(
  group = factor(c("Stable Low", "High Declining", "Escalating"),
                 levels = c("Stable Low", "High Declining", "Escalating")),
  x_pos   = c(7.48, 7.39, 7.18),
  x_lower = c(7.35, 7.15, 6.98),
  x_upper = c(7.61, 7.63, 7.38),
  stringsAsFactors = FALSE
)

state_palette <- c("DFLE" = "#7E7AB3", "CI" = "#E6EAF0")

p2a <- ggplot() +
  geom_vline(xintercept = 0, linewidth = 0.4, colour = "grey65") +
  geom_bar(data = healthspan_data,
           aes(y = group, x = years, fill = state),
           stat = "identity", position = "stack",
           width = 0.65, colour = "white", linewidth = 0.3) +
  geom_errorbarh(data = dfle_error,
                 aes(y = group, xmin = x_lower, xmax = x_upper),
                 width = 0.15, linewidth = 0.8, colour = "grey20") +
  geom_text(data = healthspan_data,
            aes(y = group, x = years, label = sprintf("%.2f y", years),
                group = state, colour = text_colour),
            position = position_stack(vjust = 0.5),
            fontface = "bold", size = 3.6, show.legend = FALSE) +
  scale_colour_identity() +
  # Significance bracket: Stable Low vs Escalating DFLE gap
  annotate("segment", x = 10.3, xend = 10.3, y = 1, yend = 3,
           colour = "grey40", linewidth = 0.5) +
  annotate("segment", x = 10.1, xend = 10.3, y = 1, yend = 1,
           colour = "grey40", linewidth = 0.5) +
  annotate("segment", x = 10.1, xend = 10.3, y = 3, yend = 3,
           colour = "grey40", linewidth = 0.5) +
  annotate("text", x = 10.3, y = 3.25,
           label = "0.30 y, p = 0.024",
           colour = "grey40", size = 3.3, fontface = "italic", hjust = 0.5) +
  scale_fill_manual(values = state_palette,
                    labels = c("CI" = "Cognitive Impairment",
                               "DFLE" = "CI-Free Cognitive Healthspan")) +
  scale_x_continuous(breaks = seq(0, 10, by = 2),
                     limits = c(0, 11.2),
                     expand = expansion(mult = c(0.01, 0.02))) +
  scale_y_discrete(expand = expansion(mult = c(0.15, 0.15))) +
  labs(
    title = "A  Projected 10-Year Cognitive Healthspan by PDB Trajectory",
    x = "Life Expectancy (Years)", y = NULL, fill = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 11, hjust = 0),
    axis.title.x = element_text(size = 10),
    axis.text.y = element_text(size = 10),
    legend.position = "bottom",
    legend.text = element_text(size = 9),
    plot.margin = margin(10, 10, 5, 10)
  ) +
  guides(fill = guide_legend(nrow = 1))

ggsave(file.path(OUT_DIR, "Figure_2A_DFLE.pdf"), p2a, width = 7, height = 3.5, device = "pdf")
ggsave(file.path(OUT_DIR, "Figure_2A_DFLE.png"), p2a, width = 7, height = 3.5, dpi = 300)

# ── Figure 2B: Mediation Comparison ───────────────────────────────────────
# Primary: W1-W3 PDB → W3 IADL → W4 CI  (PM = 21.2%)
# Time-lagged: W1-W2 PDB → W3 IADL → W4 CI (PM = 18.7%)
med_data <- tibble(
  analysis = c("Primary\n(W1–W3 PDB)", "Time-lagged\n(W1–W2 PDB)"),
  acme = c(0.0144, 0.0128),
  acme_lower = c(0.0081, 0.0068),
  acme_upper = c(0.0208, 0.0197),
  pm = c(21.2, 18.7),
  pm_lower = c(15.4, 14.1),
  pm_upper = c(28.1, 24.3),
  p = c("< 0.001", "< 0.001")
)

med_data <- med_data %>%
  mutate(analysis = factor(analysis, levels = analysis))

# Build as a combined panel: left = forest for ACME, right = bars for PM
# Using a single integrated design: two-panel layout within 2B

# Panel 2B-left: ACME comparison
p_acme <- ggplot(med_data, aes(x = analysis, y = acme, color = analysis)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "grey50", linewidth = 0.4) +
  geom_point(size = 3.5) +
  geom_errorbar(aes(ymin = acme_lower, ymax = acme_upper), width = 0.15, linewidth = 0.9) +
  scale_color_manual(values = c("Primary\n(W1–W3 PDB)" = "#4DBBD5",
                                 "Time-lagged\n(W1–W2 PDB)" = "#3B9CD6")) +
  labs(x = NULL, y = "ACME (Indirect Effect)") +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(size = 9, face = "bold"),
    legend.position = "none",
    axis.text.x = element_text(size = 8),
    axis.title.y = element_text(size = 9),
    plot.margin = margin(5, 5, 5, 5)
  )

# Panel 2B-right: Proportion Mediated with CI
p_pm <- ggplot(med_data, aes(x = analysis, y = pm, fill = analysis)) +
  geom_col(width = 0.5, alpha = 0.85) +
  geom_errorbar(aes(ymin = pm_lower, ymax = pm_upper), width = 0.1, linewidth = 0.8, colour = "#444444") +
  geom_text(aes(y = pm_upper + 2.5,
                label = sprintf("%.1f%%\n[%.1f–%.1f%%]", pm, pm_lower, pm_upper)),
            size = 2.8, colour = "#333333", lineheight = 0.9) +
  scale_fill_manual(values = c("Primary\n(W1–W3 PDB)" = "#4DBBD5",
                                "Time-lagged\n(W1–W2 PDB)" = "#3B9CD6")) +
  scale_y_continuous(limits = c(0, 35), expand = expansion(mult = c(0, 0.05))) +
  labs(x = NULL, y = "Proportion Mediated (%)") +
  theme_classic(base_size = 11) +
  theme(
    legend.position = "none",
    axis.text.x = element_text(size = 8),
    axis.title.y = element_text(size = 9),
    plot.margin = margin(5, 5, 5, 5)
  )

# Panel 2C: Path Diagram (full-width conceptual diagram for clinical readers)
p_path <- ggplot() +
  coord_cartesian(xlim = c(0, 12), ylim = c(0, 6.2), clip = "off") +
  # PDB box
  annotate("rect", xmin = 0.9, xmax = 3.1, ymin = 2.4, ymax = 3.9,
           fill = "#FDE0DD", colour = RISK_RED, linewidth = 0.6) +
  annotate("text", x = 2, y = 3.0, label = "PDB (X)", fontface = "bold", size = 3.5) +
  # IADL box
  annotate("rect", xmin = 4.9, xmax = 7.1, ymin = 4.35, ymax = 5.85,
           fill = "#E6F0FA", colour = "#3B9CD6", linewidth = 0.6) +
  annotate("text", x = 6, y = 5.0, label = "IADL (M)", fontface = "bold", size = 3.5) +
  # CI box
  annotate("rect", xmin = 8.9, xmax = 11.1, ymin = 2.4, ymax = 3.9,
           fill = "#FDE0DD", colour = RISK_RED, linewidth = 0.6) +
  annotate("text", x = 10, y = 3.0, label = "CI (Y)", fontface = "bold", size = 3.5) +
  # Arrows
  geom_segment(aes(x = 3.1, y = 3.0, xend = 4.9, yend = 5.0),
               arrow = arrow(length = unit(0.15, "cm")), linewidth = 0.5) +
  geom_segment(aes(x = 7.1, y = 5.0, xend = 8.9, yend = 3.0),
               arrow = arrow(length = unit(0.15, "cm")), linewidth = 0.5) +
  geom_segment(aes(x = 3.1, y = 3.0, xend = 8.9, yend = 3.0),
               arrow = arrow(length = unit(0.15, "cm")), linewidth = 0.5, linetype = "dashed") +
  # Labels on paths
  annotate("text", x = 4.0, y = 4.35, label = "a-path", size = 2.8, colour = "#3B9CD6", fontface = "italic") +
  annotate("text", x = 8.0, y = 4.35, label = "b-path", size = 2.8, colour = "#3B9CD6", fontface = "italic") +
  annotate("text", x = 6, y = 2.55, label = "c' (direct)", size = 2.8, colour = RISK_RED, fontface = "italic") +
  # Result
  annotate("text", x = 6, y = 1.45, label = "Indirect (a×b) = 0.0144*", size = 3,
           colour = "#3B9CD6", fontface = "bold") +
  annotate("text", x = 6, y = 0.85, label = "Proportion mediated = 21.2% [15.4%, 28.1%]", size = 2.7,
           colour = "grey30", fontface = "italic") +
  annotate("text", x = 6, y = 0.3, label = "Total effect = 0.0681*", size = 2.7,
           colour = "grey30", fontface = "italic") +
  theme_void() +
  labs(title = "Mediation Pathway") +
  theme(plot.title = element_text(size = 9, face = "bold", hjust = 0.5),
        plot.margin = margin(5, 10, 10, 10))

# Combine 2B panels: ACME + PM + Path Diagram
p2b_design <- "
AABB
CCCC
"

p2b <- wrap_plots(
  A = p_acme, B = p_pm, C = p_path,
  design = p2b_design,
  heights = c(1, 1.05)
) + plot_annotation(
  title = "B  IADL Mediation: Primary and Time-Lagged Sensitivity",
  theme = theme(plot.title = element_text(face = "bold", size = 11, hjust = 0))
)

ggsave(file.path(OUT_DIR, "Figure_2B_mediation.pdf"), p2b, width = 8.2, height = 5.1, device = "pdf")
ggsave(file.path(OUT_DIR, "Figure_2B_mediation.png"), p2b, width = 8.2, height = 5.1, dpi = 300)

# ── Combined Figure 2 ─────────────────────────────────────────────────────
p2_combined <- wrap_plots(
  A = p2a, B = p2b,
  ncol = 1,
  heights = c(0.85, 1.25)
) + plot_annotation(tag_levels = NULL)

ggsave(file.path(OUT_DIR, "Figure_2_combined.pdf"), p2_combined, width = 8.2, height = 9.0, device = "pdf")
ggsave(file.path(OUT_DIR, "Figure_2_combined.png"), p2_combined, width = 8.2, height = 9.0, dpi = 300)

message("═══ Figure 2 complete! ═══")
