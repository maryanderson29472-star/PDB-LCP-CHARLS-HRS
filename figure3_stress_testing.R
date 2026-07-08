################################################################################
# figure3_stress_testing.R
# Figure 3: Stress-Testing Dashboard — CHARLS
#   A) CI definition sensitivity + continuous cognition + expanded robustness
#   B) PDB decomposition: CES-D, pain, and PDB independence
#   C) IPW-weighted robustness
#   D) Classification uncertainty: PP diagnostics + PP-weighted + restriction
################################################################################

library(tidyverse)
library(ggplot2)
library(patchwork)

OUT_DIR <- file.path("F:", "CHARLS_Project", "output", "主论文", "v5_figures")
SENS_DIR <- file.path("F:", "CHARLS_Project", "output", "主论文", "v5_sensitivity")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

RISK_RED    <- "#D73027"
RISK_ORANGE <- "#FC8D59"
STABLE_BLUE <- "#4575B4"
GREY_MED    <- "#5B5B5B"
GREY_LIGHT  <- "#9E9E9E"
DECOMP_BLUE <- "#3B9CD6"

# ══════════════════════════════════════════════════════════════════════════
# Panel A: CI Definition Sensitivity — Expanded
# ══════════════════════════════════════════════════════════════════════════
ci_exp_old <- read_csv(file.path(SENS_DIR, "ci_sensitivity.csv"), show_col_types = FALSE)
ci_exp_new <- read_csv(file.path(SENS_DIR, "ci_sensitivity_expanded.csv"), show_col_types = FALSE)
# Combine: old file has Primary, Tightened, -1.5SD; new file has Education, bottom-10%, +cognition
ci_exp <- bind_rows(
  ci_exp_old %>% filter(!grepl("2-class", definition)),  # keep only 3-class rows
  ci_exp_new
)
cog_sens <- read_csv(file.path(SENS_DIR, "continuous_cognition_sensitivity.csv"),
                     show_col_types = FALSE)
cog_caption <- sprintf(
  "Continuous cognition: High Declining β = %.2f [%.2f, %.2f]\nEscalating β = %.2f [%.2f, %.2f] (both p < 0.001)",
  cog_sens$beta[1], cog_sens$lower[1], cog_sens$upper[1],
  cog_sens$beta[2], cog_sens$lower[2], cog_sens$upper[2]
)

ci_plot <- ci_exp %>%
  mutate(
    def_clean = case_when(
      grepl("Primary CI", definition) & !grepl("cognition", definition) ~ "1_Primary CI",
      grepl("Tightened", definition) ~ "2_Tightened cutoffs",
      grepl("Education", definition) ~ "3_Education-specific cutoffs",
      grepl("bottom 10", definition) ~ "4_Exclude bottom 10% baseline cognition",
      grepl("cognition adjustment", definition) ~ "5_+Baseline cognition adjustment",
      grepl("1.5 SD", definition) ~ "6_-1.5 SD decline",
      TRUE ~ definition
    ),
    def_label = case_when(
      grepl("Primary CI", definition) & !grepl("cognition", definition) ~ "Primary CI",
      grepl("Tightened", definition) ~ "Tightened cutoffs",
      grepl("Education", definition) ~ "Education-specific cutoffs",
      grepl("bottom 10", definition) ~ "Exclude bottom 10% baseline cognition",
      grepl("cognition adjustment", definition) ~ "+Baseline cognition adjustment",
      grepl("1.5 SD", definition) ~ "-1.5 SD decline",
      TRUE ~ definition
    ),
    def_label = factor(def_label, levels = rev(c("Primary CI", "Tightened cutoffs",
                                                  "Education-specific cutoffs",
                                                  "Exclude bottom 10% baseline cognition",
                                                  "+Baseline cognition adjustment",
                                                  "-1.5 SD decline"))),
    class = factor(class, levels = c("Escalating", "High Declining"))
  )

p3a <- ggplot(ci_plot, aes(x = HR, y = def_label, color = class)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = HR_lower, xmax = HR_upper),
                 height = 0.15, linewidth = 0.9,
                 position = position_dodge(width = 0.5)) +
  geom_point(aes(shape = class), size = 3,
             position = position_dodge(width = 0.5)) +
  scale_color_manual(values = c("High Declining" = RISK_RED, "Escalating" = RISK_ORANGE)) +
  scale_shape_manual(values = c("High Declining" = 16, "Escalating" = 17)) +
  scale_x_log10(breaks = c(0.6, 0.8, 1.0, 1.2, 1.5, 2.0),
                labels = c("0.60", "0.80", "1.00", "1.20", "1.50", "2.00")) +
  coord_cartesian(xlim = c(0.55, 2.2), clip = "off") +
  labs(
    title = "A  CI Definition and Outcome Sensitivity",
    x = "Hazard Ratio (95% CI)", y = NULL,
    color = NULL, shape = NULL,
    caption = cog_caption
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 10, hjust = 0),
    axis.text.y = element_text(size = 8),
    axis.text.x = element_text(size = 7),
    axis.title.x = element_text(size = 8),
    legend.position = "bottom",
    legend.text = element_text(size = 7),
    plot.caption = element_text(hjust = 0, size = 7,
                                colour = "grey40", face = "italic",
                                lineheight = 0.95,
                                margin = margin(t = 6)),
    plot.margin = margin(8, 8, 8, 8)
  )

# ══════════════════════════════════════════════════════════════════════════
# Panel B: PDB Decomposition — CES-D, Pain, and PDB Independence
# ══════════════════════════════════════════════════════════════════════════
decomp <- read_csv(file.path(SENS_DIR, "decomposition_cox.csv"), show_col_types = FALSE)
cesd_cox <- read_csv(file.path(SENS_DIR, "cesd_traj_cox.csv"), show_col_types = FALSE)
pain_cox <- read_csv(file.path(SENS_DIR, "pain_traj_cox.csv"), show_col_types = FALSE)

# Build unified decomposition plot data
decomp_plot <- bind_rows(
  # PDB primary (reference)
  decomp %>% filter(model == "C4: PDB primary (ref)") %>%
    mutate(display = paste0("PDB ", term),
           color = ifelse(term == "High Declining", RISK_RED, RISK_ORANGE)),
  # PDB + CES-D + pain (persistence)
  decomp %>% filter(model == "C2: PDB class + CES-D + pain") %>%
    mutate(display = paste0("PDB + CES-D + pain: ", term),
           color = ifelse(term == "High Declining", RISK_RED, RISK_ORANGE)),
  # CES-D trajectory: non-reference classes
  cesd_cox %>%
    filter(!grepl("Stable Low", term)) %>%
    mutate(display = paste0("CES-D trajectory: ", term),
           color = DECOMP_BLUE),
  # Pain trajectory: non-reference class
  pain_cox %>%
    filter(!grepl("Stable Low", term)) %>%
    mutate(display = paste0("Pain trajectory: ", term),
           color = "#4DBBD5"),
  # CES-D + pain continuous (both)
  decomp %>% filter(model == "C1: CES-D + pain (continuous)") %>%
    mutate(display = paste0("CES-D + pain (continuous): ", term),
           color = GREY_MED)
) %>%
  mutate(
    display = factor(display, levels = c(
      "CES-D + pain (continuous): pain_w3_z",
      "CES-D + pain (continuous): cesd9_w3_z",
      "Pain trajectory: Pain Escalating",
      "CES-D trajectory: CES-D Declining",
      "CES-D trajectory: CES-D Class 1",
      "CES-D trajectory: CES-D Class 2",
      "PDB + CES-D + pain: Escalating",
      "PDB + CES-D + pain: High Declining",
      "PDB Escalating",
      "PDB High Declining"
    ))
  ) %>%
  filter(!is.na(display))

p3b <- ggplot(decomp_plot, aes(x = HR, y = display)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50", linewidth = 0.4) +
  geom_vline(xintercept = 1.5, linetype = "dotted", color = "grey70", linewidth = 0.25) +
  geom_errorbarh(aes(xmin = HR_lower, xmax = HR_upper, color = color),
                 height = 0.15, linewidth = 0.9, show.legend = FALSE) +
  geom_point(aes(color = color), size = 3, show.legend = FALSE) +
  scale_color_identity() +
  scale_x_log10(breaks = c(0.8, 1.0, 1.2, 1.5, 2.0, 2.5),
                labels = c("0.80", "1.00", "1.20", "1.50", "2.00", "2.50")) +
  coord_cartesian(xlim = c(0.7, 2.7)) +
  labs(
    title = "B  PDB Decomposition: CES-D and Pain",
    x = "Hazard Ratio (95% CI)", y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 10, hjust = 0),
    axis.text.y = element_text(size = 7),
    axis.text.x = element_text(size = 7),
    axis.title.x = element_text(size = 8),
    plot.margin = margin(8, 8, 4, 8)
  )

# ══════════════════════════════════════════════════════════════════════════
# Panel C: IPW-Weighted Robustness (unchanged)
# ══════════════════════════════════════════════════════════════════════════
ipw_comp <- read_csv(file.path(SENS_DIR, "ipw_comparison.csv"),
                     show_col_types = FALSE)

ipw_plot <- ipw_comp %>%
  mutate(
    class = factor(term, levels = c("Escalating", "High Declining")),
    model_type = factor(model, levels = c("Unweighted (primary)", "IPW-weighted")),
    color = case_when(
      grepl("High Declining", term) ~ RISK_RED,
      grepl("Escalating", term) ~ RISK_ORANGE,
      TRUE ~ GREY_MED
    ),
    alpha = ifelse(model_type == "Unweighted (primary)", 0.4, 1)
  )

p3c <- ggplot(ipw_plot, aes(x = HR, y = class, color = color, alpha = alpha)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50", linewidth = 0.4) +
  geom_errorbarh(aes(xmin = HR_lower, xmax = HR_upper, linetype = model_type),
                 height = 0.15, linewidth = 1.0, show.legend = TRUE,
                 position = position_dodge(width = 0.6)) +
  geom_point(aes(shape = model_type), size = 3.5,
             position = position_dodge(width = 0.6), show.legend = TRUE) +
  scale_color_identity() +
  scale_alpha_identity() +
  scale_linetype_manual(values = c("Unweighted (primary)" = "dotted",
                                    "IPW-weighted" = "solid"),
                         labels = c("Unweighted (primary)" = "Unweighted (n = 1,863)",
                                     "IPW-weighted" = "IPW-weighted (n = 1,863)")) +
  scale_shape_manual(values = c("Unweighted (primary)" = 1,
                                 "IPW-weighted" = 18),
                      labels = c("Unweighted (primary)" = "Unweighted (n = 1,863)",
                                  "IPW-weighted" = "IPW-weighted (n = 1,863)")) +
  scale_x_log10(breaks = c(0.8, 1.0, 1.25, 1.5, 2.0, 2.5),
                labels = c("0.80", "1.00", "1.25", "1.50", "2.00", "2.50")) +
  coord_cartesian(xlim = c(0.75, 2.7)) +
  labs(
    title = "C  Selection Bias: IPW-Weighted Robustness",
    x = "Hazard Ratio (95% CI)", y = NULL,
    linetype = NULL, shape = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 10, hjust = 0),
    axis.text.y = element_text(size = 9),
    axis.text.x = element_text(size = 7),
    axis.title.x = element_text(size = 8),
    legend.position = "bottom",
    legend.text = element_text(size = 7),
    plot.margin = margin(8, 8, 4, 8)
  )

# ══════════════════════════════════════════════════════════════════════════
# Panel D: Classification Uncertainty — PP Diagnostics + Robustness
# ══════════════════════════════════════════════════════════════════════════
class_compare <- read_csv(file.path(SENS_DIR, "class_compare_2v3.csv"),
                          show_col_types = FALSE)
pp_cox <- read_csv(file.path(SENS_DIR, "pp_restricted_cox.csv"),
                   show_col_types = FALSE)
pp_weighted <- read_csv(file.path(SENS_DIR, "pp_weighted_cox.csv"),
                        show_col_types = FALSE)
pp_diag <- read_csv(file.path(SENS_DIR, "pdb_pp_fixed.csv"),
                    show_col_types = FALSE)

# Build forest data
class_plot <- bind_rows(
  # 3-class primary
  class_compare %>%
    filter(classification == "3-class LCGA") %>%
    mutate(
      display = paste0("3-class: ", class),
      color = ifelse(class == "High Declining", RISK_RED, RISK_ORANGE)
    ),
  # PP-weighted
  pp_weighted %>%
    mutate(
      display = paste0("PP-weighted: ", term),
      color = ifelse(term == "High Declining", RISK_RED, RISK_ORANGE)
    ),
  # PP-restricted
  pp_cox %>%
    filter(term %in% c("High Declining", "Escalating")) %>%
    mutate(
      display = paste0("PP≥0.7: ", term),
      color = ifelse(term == "High Declining", RISK_RED, RISK_ORANGE)
    ),
  # 2-class
  class_compare %>%
    filter(classification == "2-class LCGA") %>%
    mutate(
      display = "2-class: High Burden",
      color = STABLE_BLUE
    )
) %>%
  mutate(
    display = factor(display, levels = c(
      "2-class: High Burden",
      "PP≥0.7: Escalating",
      "PP≥0.7: High Declining",
      "PP-weighted: Escalating",
      "PP-weighted: High Declining",
      "3-class: Escalating",
      "3-class: High Declining"
    ))
  )

p3d <- ggplot(class_plot, aes(x = HR, y = display)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50", linewidth = 0.4) +
  geom_vline(xintercept = 1.5, linetype = "dotted", color = "grey70", linewidth = 0.3) +
  geom_errorbarh(aes(xmin = HR_lower, xmax = HR_upper, color = color),
                 height = 0.15, linewidth = 1.0, show.legend = FALSE) +
  geom_point(aes(color = color), size = 3.5, show.legend = FALSE) +
  scale_color_identity() +
  scale_x_log10(breaks = c(0.8, 1.0, 1.2, 1.5, 2.0),
                labels = c("0.80", "1.00", "1.20", "1.50", "2.00")) +
  coord_cartesian(xlim = c(0.75, 2.2), ylim = c(0.2, 7.35), clip = "off") +
  labs(
    title = "D  Classification Uncertainty: PP Diagnostics",
    x = "Hazard Ratio (95% CI)", y = NULL
  ) +
  theme_classic(base_size = 11) +
  theme(
    plot.title = element_text(face = "bold", size = 10, hjust = 0),
    axis.text.y = element_text(size = 8),
    axis.text.x = element_text(size = 7),
    axis.title.x = element_text(size = 8),
    plot.margin = margin(8, 8, 14, 8)
  )

# Add entropy + PP annotation
# Per-class PP text
pp_text <- sprintf("Mean PP: Low %.3f | Declining %.3f | Escalating %.3f",
                   pp_diag$mean_assigned_PP[pp_diag$label == "Stable Low"],
                   pp_diag$mean_assigned_PP[pp_diag$label == "High Declining"],
                   pp_diag$mean_assigned_PP[pp_diag$label == "Escalating"])
entropy_text <- sprintf("Entropy = %.3f (3-class)", pp_diag$entropy[1])

p3d <- p3d +
  annotate("text", x = 0.76, y = 0.48, label = pp_text,
           hjust = 0, size = 2.25, color = "grey40", fontface = "italic") +
  annotate("text", x = 0.76, y = 0.25, label = entropy_text,
           hjust = 0, size = 2.25, color = "grey40", fontface = "italic")

# ══════════════════════════════════════════════════════════════════════════
# Combined Figure 3
# ══════════════════════════════════════════════════════════════════════════
design <- "
AABB
CCDD
"

p3_combined <- wrap_plots(
  A = p3a, B = p3b, C = p3c, D = p3d,
  design = design
) + plot_annotation(tag_levels = NULL)

ggsave(file.path(OUT_DIR, "Figure_3_combined.pdf"), p3_combined,
       width = 12.2, height = 8.6, device = "pdf")
ggsave(file.path(OUT_DIR, "Figure_3_combined.png"), p3_combined,
       width = 12.2, height = 8.6, dpi = 300)

# Save individual panels
ggsave(file.path(OUT_DIR, "Figure_3A_CI_sensitivity.pdf"), p3a, width = 6.5, height = 3.9, device = "pdf")
ggsave(file.path(OUT_DIR, "Figure_3A_CI_sensitivity.png"), p3a, width = 6.5, height = 3.9, dpi = 300)
ggsave(file.path(OUT_DIR, "Figure_3B_PDB_decomposition.pdf"), p3b, width = 6.5, height = 3.8, device = "pdf")
ggsave(file.path(OUT_DIR, "Figure_3B_PDB_decomposition.png"), p3b, width = 6.5, height = 3.8, dpi = 300)
ggsave(file.path(OUT_DIR, "Figure_3C_IPW.pdf"), p3c, width = 5, height = 3, device = "pdf")
ggsave(file.path(OUT_DIR, "Figure_3C_IPW.png"), p3c, width = 5, height = 3, dpi = 300)
ggsave(file.path(OUT_DIR, "Figure_3D_classification.pdf"), p3d, width = 6.5, height = 3.9, device = "pdf")
ggsave(file.path(OUT_DIR, "Figure_3D_classification.png"), p3d, width = 6.5, height = 3.9, dpi = 300)

# Clean up old Panel B file if it exists
old_b <- file.path(OUT_DIR, "Figure_3B_PDB_construction.pdf")
if (file.exists(old_b)) file.remove(old_b)
old_b_png <- file.path(OUT_DIR, "Figure_3B_PDB_construction.png")
if (file.exists(old_b_png)) file.remove(old_b_png)

message("═══ Figure 3 complete! ═══")
