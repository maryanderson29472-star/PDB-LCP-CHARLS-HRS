################################################################################
# figure1_discovery_risk.R
# Figure 1: Discovery + Clinical Risk — CHARLS
#   A) 3-class PDB trajectories (W1-W3 solid, W4 grey dashed)
#   B) Forest plot: High Declining + Escalating HR (Model 1-3)
################################################################################

library(tidyverse)
library(ggplot2)
library(patchwork)
library(grid)
library(gridExtra)

OUT_DIR <- file.path("F:", "CHARLS_Project", "output", "主论文", "v5_figures")
dir.create(OUT_DIR, showWarnings = FALSE, recursive = TRUE)

# ── Load data ────────────────────────────────────────────────────────────────
raw <- read_csv(file.path("F:", "CHARLS_Project", "output", "主论文", "原始数据", "inc_sample.csv"),
                show_col_types = FALSE)

# Build PDB index (same as phase1 script)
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

    # Also get W4 PDB for display
    if (w == 3) {
      pain_w4 <- "pain_w4"
      cesd_w4 <- "cesd9_w4"
      pdb_w4 <- "pdb_w4"
      sub4 <- df %>% select(all_of(c(pain_w4, cesd_w4))) %>% drop_na()
      if (nrow(sub4) >= 10) {
        pca4 <- psych::principal(sub4, nfactors = 1, scores = TRUE)
        scores_4 <- rep(NA, nrow(df))
        scores_4[!is.na(df[[pain_w4]]) & !is.na(df[[cesd_w4]])] <- as.numeric(pca4$scores)
        df[[pdb_w4]] <- scores_4
      }
    }
  }
  return(df)
}
raw <- build_pdb(raw)

# Compute class means
class_pdb_means <- raw %>%
  group_by(class) %>%
  summarise(
    n = n(),
    w1 = mean(pdb_w1, na.rm = TRUE),
    w2 = mean(pdb_w2, na.rm = TRUE),
    w3 = mean(pdb_w3, na.rm = TRUE),
    w4 = mean(pdb_w4, na.rm = TRUE),
    se_w1 = sd(pdb_w1, na.rm = TRUE) / sqrt(sum(!is.na(pdb_w1))),
    se_w2 = sd(pdb_w2, na.rm = TRUE) / sqrt(sum(!is.na(pdb_w2))),
    se_w3 = sd(pdb_w3, na.rm = TRUE) / sqrt(sum(!is.na(pdb_w3))),
    se_w4 = sd(pdb_w4, na.rm = TRUE) / sqrt(sum(!is.na(pdb_w4))),
    .groups = "drop"
  ) %>%
  arrange(w1)

# Assign labels based on pattern
class_pdb_means <- class_pdb_means %>%
  mutate(
    label = case_when(
      row_number() == 1 ~ "Stable Low",
      w1 > mean(w1) & w3 < w1 ~ "High Declining",
      TRUE ~ "Escalating"
    ),
    label = factor(label, levels = c("Stable Low", "High Declining", "Escalating")),
    color = case_when(
      label == "Stable Low" ~ "#3B9CD6",
      label == "High Declining" ~ "#E64B35",
      label == "Escalating" ~ "#4DBBD5"
    )
  )

# ── Figure 1A: Trajectories ─────────────────────────────────────────────────
traj_long <- class_pdb_means %>%
  select(label, color, n, w1, w2, w3, w4, se_w1, se_w2, se_w3, se_w4) %>%
  pivot_longer(
    cols = c(w1, w2, w3, w4),
    names_to = "wave",
    values_to = "pdb"
  ) %>%
  mutate(
    time = case_when(wave == "w1" ~ 0, wave == "w2" ~ 2, wave == "w3" ~ 4, wave == "w4" ~ 7),
    se = case_when(
      wave == "w1" ~ se_w1, wave == "w2" ~ se_w2,
      wave == "w3" ~ se_w3, wave == "w4" ~ se_w4
    ),
    in_lcga = wave %in% c("w1", "w2", "w3")
  )

# Create labels with N and proportion
class_labels <- class_pdb_means %>%
  mutate(
    display = sprintf("%s\n(n = %d, %.1f%%)", label, n, 100 * n / sum(n))
  )

p1a <- ggplot(traj_long, aes(x = time, y = pdb, color = label)) +
  geom_ribbon(aes(ymin = pdb - se, ymax = pdb + se, fill = label), alpha = 0.1, color = NA) +
  geom_line(aes(linetype = in_lcga), linewidth = 1.2) +
  geom_point(aes(shape = in_lcga), size = 3.5, stroke = 1.2, fill = "white") +
  scale_color_manual(values = c("Stable Low" = "#3B9CD6", "High Declining" = "#E64B35",
                                 "Escalating" = "#4DBBD5")) +
  scale_fill_manual(values = c("Stable Low" = "#3B9CD6", "High Declining" = "#E64B35",
                                "Escalating" = "#4DBBD5"), guide = "none") +
  scale_linetype_manual(values = c("TRUE" = "solid", "FALSE" = "dashed"),
                        labels = c("TRUE" = "Used in LCGA", "FALSE" = "Outcome window\n(not in LCGA)")) +
  scale_shape_manual(values = c("TRUE" = 16, "FALSE" = 1),
                     labels = c("TRUE" = "Used in LCGA", "FALSE" = "Outcome window\n(not in LCGA)")) +
  scale_x_continuous(breaks = c(0, 2, 4, 7),
                     labels = c("2011\n(Wave 1)", "2013\n(Wave 2)", "2015\n(Wave 3)", "2018\n(Wave 4)")) +
  labs(
    title = "A  PDB Trajectory Phenotypes — CHARLS",
    x = NULL, y = "PDB Index (PCA-derived)", color = NULL, linetype = NULL, shape = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 11, hjust = 0),
    legend.position = "bottom",
    legend.box = "vertical",
    legend.text = element_text(size = 9),
    axis.title.y = element_text(size = 10),
    axis.text.x = element_text(size = 8),
    plot.margin = margin(10, 10, 5, 10)
  ) +
  guides(
    color = guide_legend(order = 1, nrow = 1),
    shape = guide_legend(title = NULL, order = 2, override.aes = list(linetype = c("solid", "dashed"))),
    linetype = "none"
  ) +
  annotate("text", x = 6, y = max(traj_long$pdb[traj_long$in_lcga]) + 0.3,
           label = "Classification window", size = 3.2, color = "grey40", fontface = "italic") +
  annotate("text", x = 7.3, y = max(traj_long$pdb[!traj_long$in_lcga]) + 0.3,
           label = "Outcome", size = 3.2, color = "grey40", fontface = "italic")

ggsave(file.path(OUT_DIR, "Figure_1A_trajectories.pdf"), p1a, width = 6, height = 4, device = "pdf")
ggsave(file.path(OUT_DIR, "Figure_1A_trajectories.png"), p1a, width = 6, height = 4, dpi = 300)

# ── Figure 1B: Forest plot ──────────────────────────────────────────────────
# Use manuscript Model 2 values (from full MICE pipeline)
forest_1b <- tibble(
  label = c("High Declining\n(Model 2: Demographic)", "Escalating\n(Model 2: Demographic)",
            "High Declining\n(Model 3: +IADL, pathway)", "Escalating\n(Model 3: +IADL, pathway)"),
  model = c("Model 2", "Model 2", "Model 3", "Model 3"),
  hr = c(1.26, 1.20, 1.22, 1.08),
  lower = c(1.09, 1.05, 1.05, 0.94),
  upper = c(1.44, 1.38, 1.41, 1.25),
  color = c("#E64B35", "#4DBBD5", "#E64B35", "#4DBBD5"),
  alpha = c(1, 1, 0.5, 0.5),
  shape = c("Primary", "Primary", "Attenuation", "Attenuation")
)

# Determine y positions
forest_1b <- forest_1b %>%
  mutate(row_num = 1:n())

p1b <- ggplot(forest_1b, aes(x = hr, y = row_num)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey50", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = lower, xmax = upper, color = color, alpha = I(alpha*0.6 + 0.4)),
                 height = 0.2, linewidth = 1.2, show.legend = FALSE) +
  geom_point(aes(color = color, shape = shape, alpha = I(alpha*0.6 + 0.4)),
             size = 4, stroke = 1.2, show.legend = TRUE) +
  scale_color_identity() +
  scale_shape_manual(values = c("Primary" = 18, "Attenuation" = 1),
                     labels = c("Primary" = "Model 2 (primary)", "Attenuation" = "Model 3 (+IADL, pathway)")) +
  scale_x_log10(breaks = c(0.8, 1.0, 1.2, 1.4, 1.6),
                labels = c("0.80", "1.00", "1.20", "1.40", "1.60")) +
  scale_y_continuous(breaks = forest_1b$row_num, labels = NULL) +
  coord_cartesian(xlim = c(0.7, 1.85)) +
  labs(
    title = "B  PDB Trajectory and Incident CI Risk (CHARLS)",
    x = "Hazard Ratio (95% CI)", y = NULL,
    shape = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 11, hjust = 0),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.line.y = element_blank(),
    legend.position = "bottom",
    legend.text = element_text(size = 8),
    plot.margin = margin(10, 40, 5, 10)
  )

# Add text annotations
for (i in 1:nrow(forest_1b)) {
  d <- forest_1b[i, ]
  p1b <- p1b + annotate("text", x = 0.73, y = i,
                        label = gsub("\\n.*", "", d$label), hjust = 0, size = 3.2,
                        color = d$color, fontface = "bold")
  p1b <- p1b + annotate("text", x = 0.73, y = i - 0.25,
                        label = gsub(".*\\n", "", d$label), hjust = 0, size = 2.8,
                        color = "grey40")
  p1b <- p1b + annotate("text", x = 1.78, y = i,
                        label = sprintf("%.2f [%.2f-%.2f]", d$hr, d$lower, d$upper),
                        hjust = 1, size = 3, color = d$color)
}

ggsave(file.path(OUT_DIR, "Figure_1B_forest.pdf"), p1b, width = 6, height = 3.5, device = "pdf")
ggsave(file.path(OUT_DIR, "Figure_1B_forest.png"), p1b, width = 6, height = 3.5, dpi = 300)

# ── Combined Figure 1 ───────────────────────────────────────────────────────
p1_combined <- wrap_plots(
  A = p1a, B = p1b,
  ncol = 2,
  widths = c(1, 1)
) + plot_annotation(tag_levels = NULL)

ggsave(file.path(OUT_DIR, "Figure_1_combined.pdf"), p1_combined, width = 11, height = 4.5, device = "pdf")
ggsave(file.path(OUT_DIR, "Figure_1_combined.png"), p1_combined, width = 11, height = 4.5, dpi = 300)

message("═══ Figure 1 complete! ═══")
