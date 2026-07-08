################################################################################
# 03_lcga_trajectory.R
# Latent Class Growth Analysis (LCGA) of PDB Index trajectories
#
# Uses lcmm::hlme to identify latent trajectory groups of the
# Pain-Depression Burden (PDB) Index across Waves 1–3 (2011–2015).
# Outcome: incident cognitive impairment at Wave 4 (2018).
################################################################################

# ── 0. Libraries ──────────────────────────────────────────────────────────────
library(tidyverse)
library(lcmm)

# ── 1. Load PCA data ──────────────────────────────────────────────────────────
message("═══ 03_lcga_trajectory.R ═══")
load(file.path("F:", "CHARLS_Project", "data", "cleaned_cohort_with_pca.RData"))

# How many have at least one PDB index?
n_with_data <- clean_df %>%
  summarise(across(starts_with("pdb_index_"), ~ sum(!is.na(.)))) %>%
  unlist()
message("Participants with PDB index per wave:")
print(n_with_data)

# ── 2. Reshape to long format ─────────────────────────────────────────────────
long_df <- clean_df %>%
  select(ID, pdb_index_w1, pdb_index_w2, pdb_index_w3,
         age_baseline, gender, edu_category, incident_ci) %>%
  pivot_longer(
    cols      = c(pdb_index_w1, pdb_index_w2, pdb_index_w3),
    names_to  = "wave",
    values_to = "pdb_index"
  ) %>%
  mutate(
    time = case_when(
      wave == "pdb_index_w1" ~ 0,   # 2011
      wave == "pdb_index_w2" ~ 2,   # 2013
      wave == "pdb_index_w3" ~ 4    # 2015
    )
  ) %>%
  # Remove rows with missing PDB index (needed for hlme)
  filter(!is.na(pdb_index)) %>%
  # hlme requires numeric subject ID
  mutate(id_num = as.numeric(factor(ID)))

message(sprintf("Long-format data: %d observations from %d participants",
                nrow(long_df), n_distinct(long_df$ID)))

# ── 3. Fit LCGA models (1–4 classes) ─────────────────────────────────────────
# Fit 1-class model first (no mixture needed)
cat("\n═══════════════════════════════════════════════════════════════\n")
cat("  Fitting LCGA Models (hlme)\n")
cat("═══════════════════════════════════════════════════════════════\n")

# 1-class model
cat("\n  → 1-class model...\n")
m1 <- hlme(pdb_index ~ time, subject = "id_num", data = long_df, ng = 1,
           verbose = FALSE)

# 2-class model (use m1 as starting values for intercept, time effect)
cat("  → 2-class model...\n")
m2 <- tryCatch(
  hlme(pdb_index ~ time, subject = "id_num", data = long_df, ng = 2,
       mixture = ~ time, B = m1, verbose = FALSE),
  error = function(e) {
    message("  2-class model failed: ", e$message)
    return(NULL)
  }
)

# 3-class model
cat("  → 3-class model...\n")
m3 <- tryCatch(
  hlme(pdb_index ~ time, subject = "id_num", data = long_df, ng = 3,
       mixture = ~ time, B = m1, verbose = FALSE),
  error = function(e) {
    message("  3-class model failed: ", e$message)
    return(NULL)
  }
)

# 4-class model
cat("  → 4-class model...\n")
m4 <- tryCatch(
  hlme(pdb_index ~ time, subject = "id_num", data = long_df, ng = 4,
       mixture = ~ time, B = m1, verbose = FALSE),
  error = function(e) {
    message("  4-class model failed: ", e$message)
    return(NULL)
  }
)

# ── 4. Extract fit indices ────────────────────────────────────────────────────
extract_fit <- function(model, k) {
  if (is.null(model)) return(NULL)
  # hlme objects store BIC in models$BIC
  # logLik, number of parameters
  npar <- length(model$best)  # number of estimated parameters
  loglik <- model$loglik
  bic <- model$BIC

  # Posterior probabilities: model$pprob has id, class, prob*
  # Mean posterior prob for assigned class
  pprob <- model$pprob
  prob_cols <- grep("^prob", names(pprob), value = TRUE)
  pprob$assigned_prob <- sapply(seq_len(nrow(pprob)), function(i) {
    pprob[[prob_cols[pprob$class[i]]]][i]
  })
  mean_pp <- mean(pprob$assigned_prob)

  # Entropy: 1 - sum(-p*log(p)) / (N * log(K))
  # Using posterior probabilities
  post <- model$pprob %>%
    select(starts_with("prob")) %>%
    as.matrix()
  # Avoid log(0)
  post_entropy <- pmax(post, 1e-10)
  entropy <- 1 - sum(-post_entropy * log(post_entropy)) /
    (nrow(post) * log(k))

  # Class proportions
  class_prop <- model$pprob %>%
    count(class) %>%
    mutate(pct = 100 * n / sum(n))

  list(
    classes = k,
    npar = npar,
    logLik = loglik,
    BIC = bic,
    entropy = entropy,
    mean_posterior_prob = mean_pp,
    class_prop = class_prop
  )
}

models <- list(
  extract_fit(m1, 1),
  extract_fit(m2, 2),
  extract_fit(m3, 3),
  extract_fit(m4, 4)
)

# ── 5. Build comparison table ─────────────────────────────────────────────────
fit_table <- bind_rows(lapply(models, function(x) {
  if (is.null(x)) return(tibble(Classes = NA, N_Params = NA, LogLik = NA,
                                 BIC = NA, Entropy = NA,
                                 Mean_Posterior_Prob = NA))
  tibble(
    Classes = x$classes,
    N_Params = x$npar,
    LogLik = round(x$logLik, 2),
    BIC = round(x$BIC, 2),
    Entropy = round(x$entropy, 3),
    Mean_Posterior_Prob = round(x$mean_posterior_prob, 3)
  )
})) %>% filter(!is.na(Classes))

cat("\n───────────────────────────────────────────────────────────────\n")
cat("  LCGA Model Fit Comparison\n")
cat("───────────────────────────────────────────────────────────────\n")
print(fit_table, row.names = FALSE)

# Print class proportions for converged models
for (i in seq_len(nrow(fit_table))) {
  k <- fit_table$Classes[i]
  mod <- models[[k]]
  if (!is.null(mod) && nrow(mod$class_prop) > 0) {
    cat(sprintf("\n  Class proportions (K=%d):\n", k))
    print(mod$class_prop, row.names = FALSE)
  }
}

# ── 6. Select optimal model ───────────────────────────────────────────────────
# Winner: lowest BIC (primary) with acceptable entropy > 0.7
valid <- fit_table %>% filter(!is.na(BIC)) %>% arrange(BIC)

if (nrow(valid) == 0) {
  stop("No LCGA models converged successfully.")
}

winner_k <- valid$Classes[1]

# Check entropy
winner_entropy <- valid$Entropy[1]
if (winner_entropy < 0.7) {
  # Try to find a model with better entropy
  valid_high <- valid %>% filter(Entropy >= 0.7)
  if (nrow(valid_high) > 0) {
    winner_k <- valid_high$Classes[1]
    message(sprintf("   Entropy < 0.7 for lowest-BIC model. Using K=%d (next best entropy)", winner_k))
  } else {
    message("   ⚠ No models have entropy > 0.7. Proceeding with lowest BIC model.")
  }
}

winner_model <- models[[winner_k]]$class_prop %>%
  mutate(Class = as.integer(class))

cat(sprintf("\n═══════════════════════════════════════════════════════════════\n"))
cat(sprintf("  WINNER: %d-Class Solution\n", winner_k))
cat(sprintf("  BIC = %.2f, Entropy = %.3f\n",
            valid$BIC[valid$Classes == winner_k],
            valid$Entropy[valid$Classes == winner_k]))
cat(sprintf("  Mean Posterior Prob = %.3f\n",
            valid$Mean_Posterior_Prob[valid$Classes == winner_k]))
cat("═══════════════════════════════════════════════════════════════\n")

# ── 7. Assign classes to wide dataset ────────────────────────────────────────
# Create ID mapping from long_df
id_map <- long_df %>% select(ID, id_num) %>% distinct()

class_assign <- switch(
  as.character(winner_k),
  "1" = { m1$pprob %>% select(id_num = 1, class) },
  "2" = { m2$pprob %>% select(id_num = 1, class) },
  "3" = { m3$pprob %>% select(id_num = 1, class) },
  "4" = { m4$pprob %>% select(id_num = 1, class) }
) %>%
  left_join(id_map, by = "id_num") %>%
  select(ID, class)

# Merge into clean_df
clean_df <- clean_df %>%
  left_join(class_assign %>% rename(traj_class = class), by = "ID") %>%
  mutate(traj_class = factor(traj_class,
                             levels = sort(unique(traj_class)),
                             labels = paste0("Class_", sort(unique(traj_class)))))

# Label classes by trajectory pattern (compute mean PDB per class per wave)
traj_profile <- clean_df %>%
  group_by(traj_class) %>%
  summarise(
    n     = n(),
    w1    = mean(pdb_index_w1, na.rm = TRUE),
    w2    = mean(pdb_index_w2, na.rm = TRUE),
    w3    = mean(pdb_index_w3, na.rm = TRUE),
    ci_pct = 100 * mean(incident_ci, na.rm = TRUE),
    .groups = "drop"
  )

cat("\n  Trajectory Class Profiles:\n")
print(traj_profile, row.names = FALSE)

# ── 8. Save final dataset ─────────────────────────────────────────────────────
final_path <- file.path("F:", "CHARLS_Project", "data", "final_analysis_ready.RData")
save(clean_df, fit_table, traj_profile, winner_k, winner_model,
     file = final_path)
message(sprintf("✓ Final analysis dataset saved to: %s", final_path))

# ── 9. Export fit table as CSV ────────────────────────────────────────────────
output_dir <- file.path("F:", "CHARLS_Project", "output")
write.csv(fit_table, file.path(output_dir, "lcga_fit_comparison.csv"),
          row.names = FALSE)

cat("\n═══ Script complete ═══\n")
