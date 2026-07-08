################################################################################
# hrs_full_pipeline.R
# HRS VALIDATION — Full PDB → CI Pipeline (single-file version)
#
# Data source: Working_data/hrs.dta (long-format panel, waves 5-15)
# Real pain:   Leave-Behind "FELT PAIN YESTERDAY" (1-5 scale)
#
# HRS WAVE MAPPING (3-wave, 2010 dropped — no LB pain):
#   Wave 11 (2012) → W1  (baseline)
#   Wave 12 (2014) → W2
#   Wave 13 (2016) → W3  (outcome)
#
# PAIN: NLB050(2012), OLB043(2014), PLB043(2016) — "FELT PAIN YESTERDAY" 1-5
################################################################################

library(haven)
library(tidyverse)
library(psych)
library(lcmm)
library(survival)
library(broom)

message("═══════════════════════════════════════════════════════════════════════")
message("  HRS PDB Validation Pipeline — REAL PAIN from Leave-Behind")
message("═══════════════════════════════════════════════════════════════════════")

# ═══════════════════════════════════════════════════════════════════════════════
# SECTION 1: LOAD & FILTER
# ═══════════════════════════════════════════════════════════════════════════════

message("\n─── 1. Loading data ───")
hrs_raw <- read_dta("E:/BaiduNetdiskDownload/3. HRS  美国/HRS_美国/Working_data/hrs.dta")

for (col in names(hrs_raw)) {
  if (inherits(hrs_raw[[col]], "haven_labelled")) {
    hrs_raw[[col]] <- as.numeric(hrs_raw[[col]])
  }
}

cat(sprintf("Raw: %d rows, %d cols\n", nrow(hrs_raw), ncol(hrs_raw)))

# ── 1a. Load LB pain data ──
message("\n─── 1a. Loading LB pain ───")
raw_dir <- "E:/BaiduNetdiskDownload/3. HRS  美国/HRS_美国/Raw_data"

lb_map <- list(
  "11" = list(path = "2012 HRS", file = "H12LB_R.dta", var = "NLB050"),
  "12" = list(path = "2014 HRS", file = "H14LB_R.dta", var = "OLB043"),
  "13" = list(path = "2016 HRS", file = "H16LB_R.dta", var = "PLB043")
)

lb_pain_list <- list()
for (wn in names(lb_map)) {
  lb_info <- lb_map[[wn]]
  lb_path <- file.path(raw_dir, lb_info$path, lb_info$file)
  lb <- read_dta(lb_path)
  pain_var <- lb_info$var

  # Construct hhidpn from HHID + PN (same format as working_data)
  lb_pain <- data.frame(
    hhidpn = as.numeric(paste0(as.character(lb$HHID), as.character(lb$PN))),
    pain_lb = as.numeric(unclass(lb[[pain_var]])),
    stringsAsFactors = FALSE
  )
  lb_pain$wave <- as.numeric(wn)
  lb_pain_list[[wn]] <- lb_pain

  cat(sprintf("  Wave %s (%s): pain N=%d non-NA, scale=%s\n",
              wn, lb_info$file,
              sum(!is.na(lb_pain$pain_lb)),
              paste(range(lb_pain$pain_lb, na.rm = TRUE), collapse = "-")))
}

lb_all <- bind_rows(lb_pain_list)

# ── 1b. Filter core data ──
TARGET_WAVES <- c(11, 12, 13)
hrs <- hrs_raw %>%
  filter(wave %in% TARGET_WAVES) %>%
  select(
    hhidpn, wave,
    cesd, cogtot, shlt,
    ragender, raeducl, ragey_b,
    hibpe, diabe, hearte, stroke, lunge,
    smokev, bmi, mstath,
    radyear
  )

cat(sprintf("Filtered: %d rows\n", nrow(hrs)))

# Merge LB pain
hrs <- hrs %>% left_join(lb_all, by = c("hhidpn", "wave"))
cat(sprintf("After LB merge: %d rows, pain non-NA: %d\n",
            nrow(hrs), sum(!is.na(hrs$pain_lb))))

# Extract time-invariant variables from wave 11 (baseline)
hrs_static <- hrs %>%
  filter(wave == 11) %>%
  select(hhidpn, ragender_11 = ragender, raeducl_11 = raeducl)

# radyear from any wave (time-invariant)
hrs_death <- hrs %>%
  select(hhidpn, radyear) %>%
  group_by(hhidpn) %>%
  summarise(radyear = first(na.omit(radyear)), .groups = "drop")
hrs_death$radyear[is.na(hrs_death$radyear) | is.nan(hrs_death$radyear)] <- NA_real_

# ═══════════════════════════════════════════════════════════════════════════════
# SECTION 2: RESHAPE LONG → WIDE
# ═══════════════════════════════════════════════════════════════════════════════

message("\n─── 2. Reshaping to wide ───")

hrs_wide <- hrs %>%
  pivot_wider(
    id_cols = hhidpn,
    names_from = wave,
    values_from = c(pain_lb, cesd, cogtot, shlt,
                    hibpe, diabe, hearte, stroke, lunge,
                    smokev, bmi, mstath, ragey_b),
    names_sep = "_"
  ) %>%
  left_join(hrs_static, by = "hhidpn") %>%
  left_join(hrs_death, by = "hhidpn")

cat(sprintf("Wide: N = %d persons\n", nrow(hrs_wide)))

# ═══════════════════════════════════════════════════════════════════════════════
# SECTION 3: CONSTRUCT ANALYSIS VARIABLES
# ═══════════════════════════════════════════════════════════════════════════════

message("\n─── 3. Variable construction ───")

hrs_wide <- hrs_wide %>%
  mutate(
    ID = hhidpn,

    # Real pain from LB (1-5 scale, higher = more pain)
    pain_w1 = pain_lb_11,
    pain_w2 = pain_lb_12,
    pain_w3 = pain_lb_13,

    # CES-D
    cesd_w1 = cesd_11,
    cesd_w2 = cesd_12,
    cesd_w3 = cesd_13,

    # Cognitive (cogtot)
    cog_w1 = cogtot_11,
    cog_w2 = cogtot_12,
    cog_w3 = cogtot_13,

    # Demographics
    gender     = ragender_11,
    educ_code  = raeducl_11,
    age_w1     = ragey_b_11,
    age_w2     = ragey_b_12,
    age_w3     = ragey_b_13,
    age_baseline = age_w1,

    # Covariates at baseline (W1 = wave 11)
    hypertension = hibpe_11,
    diabetes     = diabe_11,
    heart_disease = hearte_11,
    stroke_hist   = stroke_11,
    lung_disease  = lunge_11,
    bmi_baseline  = bmi_11,
    smoke_ever    = smokev_11,
    married       = ifelse(!is.na(mstath_11), mstath_11 == 1, NA),

    # Death info
    radyear = radyear
  )

cat("\nPain (LB 1-5 scale):\n")
cat(sprintf("  W1: mean=%.2f, non-NA=%d\n",
            mean(hrs_wide$pain_w1, na.rm=TRUE), sum(!is.na(hrs_wide$pain_w1))))
cat(sprintf("  W2: mean=%.2f, non-NA=%d\n",
            mean(hrs_wide$pain_w2, na.rm=TRUE), sum(!is.na(hrs_wide$pain_w2))))
cat(sprintf("  W3: mean=%.2f, non-NA=%d\n",
            mean(hrs_wide$pain_w3, na.rm=TRUE), sum(!is.na(hrs_wide$pain_w3))))

# ═══════════════════════════════════════════════════════════════════════════════
# SECTION 4: EDUCATION + CI DEFINITION
# ═══════════════════════════════════════════════════════════════════════════════

message("\n─── 4. Education + CI cutoffs ───")

hrs_wide <- hrs_wide %>%
  mutate(
    edu_category = case_when(
      educ_code <= 1 ~ 1L,
      educ_code <= 3 ~ 2L,
      educ_code >= 4 ~ 3L,
      TRUE ~ NA_integer_
    ),
    ci_threshold = case_when(
      edu_category == 1 ~ 15,
      edu_category == 2 ~ 19,
      edu_category == 3 ~ 22,
      TRUE ~ NA_integer_
    ),
    cog_impair_w2 = cog_w2 <= ci_threshold,
    cog_impair_w3 = cog_w3 <= ci_threshold,
    incident_ci = ifelse(!cog_impair_w2 & cog_impair_w3, 1L,
                         ifelse(!cog_impair_w2 & !cog_impair_w3, 0L,
                                NA_integer_))
  )

cat("Education distribution:\n")
print(table(hrs_wide$edu_category, useNA = "ifany"))

# ═══════════════════════════════════════════════════════════════════════════════
# SECTION 5: EXCLUSION CASCADE
# ═══════════════════════════════════════════════════════════════════════════════

message("\n─── 5. Exclusion cascade ───")

n0 <- nrow(hrs_wide)
cat(sprintf("  Start: N = %d\n", n0))

df <- hrs_wide %>% filter(!is.na(age_baseline), age_baseline >= 45, age_baseline <= 110)
n1 <- nrow(df); cat(sprintf("  Age 45+: N = %d (-%d)\n", n1, n0 - n1))

df <- df %>% filter(!is.na(gender), !is.na(edu_category))
n2 <- nrow(df); cat(sprintf("  Complete demo: N = %d (-%d)\n", n2, n1 - n2))

has_pdb <- rowSums(!is.na(df[, c("pain_w1","pain_w2","pain_w3")])) >= 1 &
           rowSums(!is.na(df[, c("cesd_w1","cesd_w2","cesd_w3")])) >= 1
df <- df[has_pdb, ]
n3 <- nrow(df); cat(sprintf("  >=1 PDB wave: N = %d (-%d)\n", n3, n2 - n3))

df <- df %>% filter(!is.na(cog_w2))
n4 <- nrow(df); cat(sprintf("  Complete cog W2: N = %d (-%d)\n", n4, n3 - n4))

df <- df %>% filter(!cog_impair_w2 | is.na(cog_impair_w2))
n5 <- nrow(df); cat(sprintf("  Cog intact W2: N = %d (-%d)\n", n5, n4 - n5))

df <- df %>% filter(!is.na(cog_w3))
n6 <- nrow(df); cat(sprintf("  Complete cog W3: N = %d (-%d)\n", n6, n5 - n6))

cat(sprintf("  FINAL: N = %d (%.1f%% of start)\n", n6, 100*n6/n0))

# ═══════════════════════════════════════════════════════════════════════════════
# SECTION 6: PDB PCA
# ═══════════════════════════════════════════════════════════════════════════════

message("\n─── 6. PDB PCA ───")

for (w in 1:3) {
  ws <- paste0("w", w)
  pv <- paste0("pain_", ws)
  cv <- paste0("cesd_", ws)

  pca_df <- df %>%
    select(all_of(c(pv, cv))) %>%
    setNames(c("pain", "cesd")) %>%
    mutate(
      pain_z = (pain - mean(pain, na.rm = TRUE)) / sd(pain, na.rm = TRUE),
      cesd_z = (cesd - mean(cesd, na.rm = TRUE)) / sd(cesd, na.rm = TRUE)
    )

  pca_cc <- pca_df %>% filter(!is.na(pain_z), !is.na(cesd_z))
  pca_res <- prcomp(pca_cc[, c("pain_z", "cesd_z")], center = FALSE, scale. = FALSE)

  cesd_loading <- pca_res$rotation["cesd_z", "PC1"]
  if (cesd_loading < 0) {
    pca_res$x[, "PC1"] <- -pca_res$x[, "PC1"]
    pca_res$rotation[, "PC1"] <- -pca_res$rotation[, "PC1"]
  }

  idx <- which(!is.na(df[[pv]]) & !is.na(df[[cv]]))
  pdb_vec <- rep(NA_real_, nrow(df))
  pdb_vec[idx] <- pca_res$x[, "PC1"]
  df[[paste0("pdb_index_", ws)]] <- pdb_vec

  cat(sprintf("  W%d: PC1=%.1f%%, pain=%.3f, cesd=%.3f (n=%d)\n",
              w, 100*summary(pca_res)$importance[2, 1],
              pca_res$rotation[1, 1], pca_res$rotation[2, 1],
              nrow(pca_cc)))
}

# ═══════════════════════════════════════════════════════════════════════════════
# SECTION 7: LCGA
# ═══════════════════════════════════════════════════════════════════════════════

message("\n─── 7. LCGA ───")

long_df <- df %>%
  select(ID, pdb_index_w1, pdb_index_w2, incident_ci) %>%
  pivot_longer(cols = c(pdb_index_w1, pdb_index_w2),
               names_to = "wave", values_to = "pdb_index") %>%
  mutate(time = ifelse(wave == "pdb_index_w1", 0, 2)) %>%
  filter(!is.na(pdb_index)) %>%
  mutate(id_num = as.numeric(factor(ID)))

cat(sprintf("Long: %d obs, %d persons (W1+W2 ONLY — corrected Landmark)\n",
            nrow(long_df), n_distinct(long_df$ID)))

m1 <- hlme(pdb_index ~ time, subject = "id_num", data = long_df, ng = 1, verbose = FALSE)
m2 <- tryCatch(hlme(pdb_index ~ time, subject = "id_num", data = long_df, ng = 2,
                     mixture = ~ time, B = m1, verbose = FALSE),
               error = function(e) { cat("2-cls failed\n"); NULL })
m3 <- tryCatch(hlme(pdb_index ~ time, subject = "id_num", data = long_df, ng = 3,
                     mixture = ~ time, B = m1, verbose = FALSE),
               error = function(e) { cat("3-cls failed\n"); NULL })
m4 <- tryCatch(hlme(pdb_index ~ time, subject = "id_num", data = long_df, ng = 4,
                     mixture = ~ time, B = m1, verbose = FALSE),
               error = function(e) { cat("4-cls failed\n"); NULL })

extract_fit <- function(mod, k) {
  if (is.null(mod)) return(NULL)
  post <- mod$pprob %>% select(starts_with("prob")) %>% as.matrix()
  post_e <- pmax(post, 1e-10)
  ent <- 1 - sum(-post_e * log(post_e)) / (nrow(post) * log(k))
  pp <- mod$pprob
  pc <- grep("^prob", names(pp), value = TRUE)
  mpp <- mean(sapply(seq_len(nrow(pp)), function(i) pp[[pc[pp$class[i]]]][i]))
  list(k = k, BIC = mod$BIC, entropy = ent, mean_pp = mpp,
       n_class = pp %>% count(class))
}

fits <- bind_rows(lapply(list(
  extract_fit(m1,1), extract_fit(m2,2),
  extract_fit(m3,3), extract_fit(m4,4)
), function(x) {
  if (is.null(x)) return(NULL)
  tibble(Classes = x$k, BIC = round(x$BIC,2), Entropy = round(x$entropy,3),
         MeanPP = round(x$mean_pp,3))
}))

cat("\nLCGA Fit:\n"); print(fits)

winner_k <- fits %>% filter(!is.na(BIC)) %>% arrange(BIC) %>% pull(Classes) %>% .[1]
cat(sprintf("\nWinner: %d-class\n", winner_k))

id_map <- long_df %>% select(ID, id_num) %>% distinct()
ca <- switch(as.character(winner_k),
  "1" = m1$pprob %>% select(id_num = 1, class),
  "2" = m2$pprob %>% select(id_num = 1, class),
  "3" = m3$pprob %>% select(id_num = 1, class),
  "4" = m4$pprob %>% select(id_num = 1, class)
)
ca <- ca %>% left_join(id_map, by = "id_num") %>% select(ID, class)

df <- df %>%
  left_join(ca %>% rename(traj_class = class), by = "ID") %>%
  filter(!is.na(traj_class)) %>%
  mutate(traj_class = factor(traj_class,
         levels = sort(unique(traj_class)),
         labels = paste0("Class_", sort(unique(traj_class)))))

tp <- df %>%
  group_by(traj_class) %>%
  summarise(
    n = n(), w1 = mean(pdb_index_w1, na.rm=TRUE),
    w2 = mean(pdb_index_w2, na.rm=TRUE), w3 = mean(pdb_index_w3, na.rm=TRUE),
    ci_pct = 100*mean(incident_ci, na.rm=TRUE),
    age = mean(age_baseline, na.rm=TRUE),
    female = 100*mean(gender, na.rm=TRUE), .groups="drop")
cat("\nTrajectory profiles:\n"); print(tp)

# ═══════════════════════════════════════════════════════════════════════════════
# SECTION 8: COX MODELS
# ═══════════════════════════════════════════════════════════════════════════════

message("\n─── 8. Cox models ───")

cw2 <- df %>%
  filter(!is.na(traj_class)) %>%
  group_by(traj_class) %>%
  summarise(m = mean(pdb_index_w2, na.rm=TRUE), .groups="drop") %>%
  arrange(desc(m))
esc_class <- as.character(cw2$traj_class[1])
sl_class  <- as.character(cw2$traj_class[nrow(cw2)])
cat(sprintf("Ref (Highest W2 PDB): %s, Stable Low (Lowest W2 PDB): %s\n",
            esc_class, sl_class))

df <- df %>%
  mutate(
    traj_class = relevel(factor(traj_class), ref = esc_class),
    stable_low = ifelse(traj_class == sl_class, 1, 0),
    female = gender,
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

cat(sprintf("CI=%d (%.1f%%), Death=%d (%.1f%%)\n",
            sum(df$surv_status==1, na.rm=TRUE),
            100*mean(df$surv_status==1, na.rm=TRUE),
            sum(df$surv_status==2, na.rm=TRUE),
            100*mean(df$surv_status==2, na.rm=TRUE)))

c1 <- coxph(Surv(surv_time, surv_status == 1) ~ traj_class, data = df)
c2 <- coxph(Surv(surv_time, surv_status == 1) ~ traj_class + age_z + female + edu_category, data = df)
c3 <- coxph(Surv(surv_time, surv_status == 1) ~ traj_class + age_z + female +
              edu_category + smoke_ever + bmi_z + hypertension + diabetes +
              heart_disease + stroke_hist, data = df)
c4 <- coxph(Surv(surv_time, surv_status == 1) ~ traj_class + age_z + female +
              edu_category + smoke_ever + bmi_z + hypertension + diabetes +
              heart_disease + stroke_hist + cog_w2, data = df)

extract <- function(m, nm) {
  tidy(m, conf.int = TRUE, exponentiate = TRUE) %>%
    filter(grepl("traj_class", term)) %>% mutate(model = nm)
}
cox_res <- bind_rows(
  extract(c1, "1_Crude"), extract(c2, "2_Demo"),
  extract(c3, "3_Full"),  extract(c4, "4_Full+Cog")
)
cat("\nCox Results:\n")
print(cox_res %>% select(model, term, estimate, conf.low, conf.high, p.value), n=Inf)

# ═══════════════════════════════════════════════════════════════════════════════
# SECTION 9: SAVE
# ═══════════════════════════════════════════════════════════════════════════════

out_dir <- file.path("F:", "CHARLS_Project", "output")
save(df, long_df, fits, tp, winner_k, cox_res,
     file = file.path(out_dir, "hrs_validation_results.RData"))
write.csv(fits, file.path(out_dir, "hrs_lcga_fit.csv"), row.names = FALSE)
write.csv(cox_res, file.path(out_dir, "hrs_cox_results.csv"), row.names = FALSE)
write.csv(tp, file.path(out_dir, "hrs_traj_profile.csv"), row.names = FALSE)

# ═══════════════════════════════════════════════════════════════════════════════
# SECTION 10: SUMMARY
# ═══════════════════════════════════════════════════════════════════════════════

cat("\n╔═══════════════════════════════════════════════════════════════════╗\n")
cat("║   HRS VALIDATION COMPLETE — REAL PAIN                           ║\n")
cat("╠═══════════════════════════════════════════════════════════════════╣\n")
cat(sprintf("║   Sample:     N = %-5d                                        ║\n", nrow(df)))
cat(sprintf("║   Design:     LCGA on W1+W2 (2012-2014), Cox: W2→W3 CI            ║\n"))
cat(sprintf("║   Trajectory: %d classes                                       ║\n", winner_k))
cat(sprintf("║   CI rate:    %.1f%%                                           ║\n",
            100*mean(df$incident_ci, na.rm=TRUE)))
cat(sprintf("║   Pain:       LB 'FELT PAIN YESTERDAY' (scale 1-5)             ║\n"))
cat("╚═══════════════════════════════════════════════════════════════════╝\n")
