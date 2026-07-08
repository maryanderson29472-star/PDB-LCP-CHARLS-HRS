################################################################################
# 02_hrs_lcga.R
# HRS Latent Class Growth Analysis (LCGA) of PDB trajectories
#
# Replicates CHARLS 03_lcga_trajectory.R for HRS validation.
# Input:  data/HRS_RAND/hrs_cleaned_with_pdb.RData
# Output: data/HRS_RAND/hrs_lcga_results.RData
################################################################################

library(tidyverse)
library(lcmm)

message("═══ 02_hrs_lcga.R ═══")

# ── 1. Load cleaned HRS data ──────────────────────────────────────────────────
load(file.path("F:", "CHARLS_Project", "data", "HRS_RAND", "hrs_cleaned_with_pdb.RData"))

cat(sprintf("Loaded: N = %d\n", nrow(df)))

n_with_data <- df %>%
  summarise(across(starts_with("pdb_index_"), ~ sum(!is.na(.)))) %>%
  unlist()
cat("Participants with PDB index per wave:\n")
print(n_with_data)

# ── 2. Reshape to long format ─────────────────────────────────────────────────
long_df <- df %>%
  select(ID, pdb_index_w1, pdb_index_w2, pdb_index_w3,
         age_baseline, gender, edu_category, incident_ci) %>%
  pivot_longer(
    cols      = c(pdb_index_w1, pdb_index_w2, pdb_index_w3),
    names_to  = "wave",
    values_to = "pdb_index"
  ) %>%
  mutate(
    time = case_when(
      wave == "pdb_index_w1" ~ 0,   # 2010
      wave == "pdb_index_w2" ~ 2,   # 2012
      wave == "pdb_index_w3" ~ 4    # 2014
    )
  ) %>%
  filter(!is.na(pdb_index)) %>%
  mutate(id_num = as.numeric(factor(ID)))

message(sprintf("Long-format: %d observations from %d participants",
                nrow(long_df), n_distinct(long_df$ID)))

# ── 3. Fit LCGA models (1-4 classes) ─────────────────────────────────────────

cat("\n═══════════════════════════════════════════════════════════════════\n")
cat("  Fitting HRS LCGA Models\n")
cat("═══════════════════════════════════════════════════════════════════\n")

# 1-class
cat("\n  → 1-class model...\n")
m1 <- hlme(pdb_index ~ time, subject = "id_num", data = long_df, ng = 1,
           verbose = FALSE)

# 2-class
cat("  → 2-class model...\n")
m2 <- tryCatch(
  hlme(pdb_index ~ time, subject = "id_num", data = long_df, ng = 2,
       mixture = ~ time, B = m1, verbose = FALSE),
  error = function(e) { message("  Failed: ", e$message); return(NULL) }
)

# 3-class
cat("  → 3-class model...\n")
m3 <- tryCatch(
  hlme(pdb_index ~ time, subject = "id_num", data = long_df, ng = 3,
       mixture = ~ time, B = m1, verbose = FALSE),
  error = function(e) { message("  Failed: ", e$message); return(NULL) }
)

# 4-class
cat("  → 4-class model...\n")
m4 <- tryCatch(
  hlme(pdb_index ~ time, subject = "id_num", data = long_df, ng = 4,
       mixture = ~ time, B = m1, verbose = FALSE),
  error = function(e) { message("  Failed: ", e$message); return(NULL) }
)

# ── 4. Extract fit indices ────────────────────────────────────────────────────

extract_fit <- function(model, k) {
  if (is.null(model)) return(NULL)
  npar <- length(model$best)
  loglik <- model$loglik
  bic <- model$BIC

  pprob <- model$pprob
  prob_cols <- grep("^prob", names(pprob), value = TRUE)
  pprob$assigned_prob <- sapply(seq_len(nrow(pprob)), function(i) {
    pprob[[prob_cols[pprob$class[i]]]][i]
  })
  mean_pp <- mean(pprob$assigned_prob)

  post <- model$pprob %>% select(starts_with("prob")) %>% as.matrix()
  post_entropy <- pmax(post, 1e-10)
  entropy <- 1 - sum(-post_entropy * log(post_entropy)) / (nrow(post) * log(k))

  class_prop <- model$pprob %>% count(class) %>% mutate(pct = 100 * n / sum(n))

  list(classes = k, npar = npar, logLik = loglik, BIC = bic,
       entropy = entropy, mean_posterior_prob = mean_pp, class_prop = class_prop)
}

models <- list(extract_fit(m1, 1), extract_fit(m2, 2),
               extract_fit(m3, 3), extract_fit(m4, 4))

fit_table <- bind_rows(lapply(models, function(x) {
  if (is.null(x)) return(tibble(Classes = NA, N_Params = NA, LogLik = NA,
                                 BIC = NA, Entropy = NA, Mean_Posterior_Prob = NA))
  tibble(Classes = x$classes, N_Params = x$npar, LogLik = round(x$logLik, 2),
         BIC = round(x$BIC, 2), Entropy = round(x$entropy, 3),
         Mean_Posterior_Prob = round(x$mean_posterior_prob, 3))
})) %>% filter(!is.na(Classes))

cat("\n─── HRS LCGA Model Fit Comparison ───\n")
print(fit_table, row.names = FALSE)

# ── 5. Select optimal model ───────────────────────────────────────────────────
valid <- fit_table %>% filter(!is.na(BIC)) %>% arrange(BIC)

if (nrow(valid) == 0) stop("No LCGA models converged.")

winner_k <- valid$Classes[1]
winner_entropy <- valid$Entropy[1]

if (winner_entropy < 0.7) {
  valid_high <- valid %>% filter(Entropy >= 0.7)
  if (nrow(valid_high) > 0) {
    winner_k <- valid_high$Classes[1]
    message(sprintf("Low-BIC model has entropy < 0.7. Using K=%d instead.", winner_k))
  } else {
    message("No model with entropy > 0.7. Proceeding with lowest BIC.")
  }
}

cat(sprintf("\n═══ WINNER: %d-Class Solution ═══\n", winner_k))
cat(sprintf("  BIC = %.2f, Entropy = %.3f\n",
            valid$BIC[valid$Classes == winner_k],
            valid$Entropy[valid$Classes == winner_k]))

# ── 6. Assign classes ─────────────────────────────────────────────────────────
id_map <- long_df %>% select(ID, id_num) %>% distinct()

class_assign <- switch(
  as.character(winner_k),
  "1" = { m1$pprob %>% select(id_num = 1, class) },
  "2" = { m2$pprob %>% select(id_num = 1, class) },
  "3" = { m3$pprob %>% select(id_num = 1, class) },
  "4" = { m4$pprob %>% select(id_num = 1, class) }
) %>% left_join(id_map, by = "id_num") %>% select(ID, class)

df <- df %>%
  left_join(class_assign %>% rename(traj_class = class), by = "ID") %>%
  mutate(traj_class = factor(traj_class,
                             levels = sort(unique(traj_class)),
                             labels = paste0("Class_", sort(unique(traj_class)))))

# ── 7. Trajectory profiles ────────────────────────────────────────────────────
traj_profile <- df %>%
  group_by(traj_class) %>%
  summarise(
    n = n(),
    w1_mean = mean(pdb_index_w1, na.rm = TRUE),
    w2_mean = mean(pdb_index_w2, na.rm = TRUE),
    w3_mean = mean(pdb_index_w3, na.rm = TRUE),
    ci_pct  = 100 * mean(incident_ci, na.rm = TRUE),
    age_mean = mean(age_baseline, na.rm = TRUE),
    female_pct = 100 * mean(female, na.rm = TRUE),
    .groups = "drop"
  )

cat("\n─── HRS Trajectory Class Profiles ───\n")
print(traj_profile, row.names = FALSE)

# ── 8. Save ───────────────────────────────────────────────────────────────────
save(df, fit_table, traj_profile, winner_k, models, long_df,
     file = file.path("F:", "CHARLS_Project", "data", "HRS_RAND",
                      "hrs_lcga_results.RData"))

write.csv(fit_table,
          file.path("F:", "CHARLS_Project", "output", "hrs_lcga_fit_comparison.csv"),
          row.names = FALSE)

cat("\n═══ LCGA complete ═══\n")
cat("Next: Run 03_hrs_cox_markov_riclpm.R\n")
