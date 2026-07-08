################################################################################
# export_figure_data.R
# Export raw data for Figures 1-5 to submission_package/source_data/
################################################################################
library(tidyverse); library(haven); library(survival); library(broom)

load('F:/CHARLS_Project/data/mice_imputed_data.RData')
for(n in names(clean_df)) if(inherits(clean_df[[n]],'labelled')) clean_df[[n]] <- as.numeric(zap_labels(clean_df[[n]]))
clean_df$female <- ifelse(clean_df$gender==2,1L,0L)
df <- clean_df %>% filter(!is.na(traj_class),!is.na(incident_ci))

out <- 'F:/CHARLS_Project/tougao/Journal of Affective Disorders/submission_package/source_data'

# ═══════════════════════════════════════════════════════════════════════════════
# Figure 1A: PDB trajectory means by wave
# ═══════════════════════════════════════════════════════════════════════════════
f1a <- df %>% group_by(traj_class) %>%
  summarise(
    W1_Mean=mean(pdb_index_w1,na.rm=T), W1_SD=sd(pdb_index_w1,na.rm=T), W1_N=sum(!is.na(pdb_index_w1)),
    W2_Mean=mean(pdb_index_w2,na.rm=T), W2_SD=sd(pdb_index_w2,na.rm=T), W2_N=sum(!is.na(pdb_index_w2)),
    W3_Mean=mean(pdb_index_w3,na.rm=T), W3_SD=sd(pdb_index_w3,na.rm=T), W3_N=sum(!is.na(pdb_index_w3)),
    n=n(), .groups='drop')
write.csv(f1a, file.path(out,'Figure_1A_trajectory_means.csv'), row.names=F)

# Figure 1B: Cox HRs (overall)
f1b <- read.csv('F:/CHARLS_Project/output/cox_results_table.csv', stringsAsFactors=F)
write.csv(f1b, file.path(out,'Figure_1B_overall_HR.csv'), row.names=F)

# ═══════════════════════════════════════════════════════════════════════════════
# Figure 2: Construct validity profile
# ═══════════════════════════════════════════════════════════════════════════════
f2 <- df %>% group_by(traj_class) %>%
  summarise(
    n=n(),
    PDB_W3=mean(pdb_index_w3,na.rm=T), PDB_W3_SD=sd(pdb_index_w3,na.rm=T),
    CESD_W3=mean(cesd_w3,na.rm=T), CESD_W3_SD=sd(cesd_w3,na.rm=T),
    Pain_W3=mean(pain_w3,na.rm=T), Pain_W3_SD=sd(pain_w3,na.rm=T),
    IADL=mean(r3iadla,na.rm=T), IADL_SD=sd(r3iadla,na.rm=T),
    ADL=mean(r3adla_c,na.rm=T), ADL_SD=sd(r3adla_c,na.rm=T),
    Cog_W3=mean(cog3,na.rm=T), Cog_W3_SD=sd(cog3,na.rm=T),
    CI_Rate=mean(incident_ci,na.rm=T),
    .groups='drop')
write.csv(f2, file.path(out,'Figure_2_construct_validity.csv'), row.names=F)

# ═══════════════════════════════════════════════════════════════════════════════
# Figure 3A: Predicted probabilities
# ═══════════════════════════════════════════════════════════════════════════════
fit <- coxph(Surv(surv_time_months,incident_ci)~traj_class*female+age_baseline+edu_category+
  r3mstat_married+r3rural2+h3atotf+r3mbmi+r3smokev+r3drinkl+r3hibpe+r3diabe+r3hearte+
  hearing_poor+vision_poor+r3iadla+cog3, data=df)

mean_cov <- df %>% summarise(age_baseline=mean(age_baseline,na.rm=T), edu_category=mean(edu_category,na.rm=T),
  r3mstat_married=1, r3rural2=mean(r3rural2,na.rm=T), h3atotf=mean(h3atotf,na.rm=T),
  r3mbmi=mean(r3mbmi,na.rm=T), r3smokev=1, r3drinkl=1, r3hibpe=mean(r3hibpe,na.rm=T),
  r3diabe=mean(r3diabe,na.rm=T), r3hearte=mean(r3hearte,na.rm=T), hearing_poor=3, vision_poor=3,
  r3iadla=mean(r3iadla,na.rm=T), cog3=mean(cog3,na.rm=T))
nd <- expand.grid(traj_class=c('Class_1','Class_2','Class_3'), female=c(0,1))
for(v in names(mean_cov)) nd[[v]] <- mean_cov[[v]]

sf <- survfit(fit, newdata=nd, se.fit=T)
s <- summary(sf, times=36)
f3a <- data.frame(
  Trajectory=rep(c('Escalating','Stable Low','High Declining'),2),
  Sex=rep(c('Male','Female'),each=3),
  CI_Probability=round(1-as.numeric(s$surv[1,]),4),
  CI_Lower=round(1-as.numeric(s$upper[1,]),4),
  CI_Upper=round(1-as.numeric(s$lower[1,]),4))
write.csv(f3a, file.path(out,'Figure_3A_predicted_prob.csv'), row.names=F)

# Figure 3B: Sex-stratified forest
f_fit <- coxph(Surv(surv_time_months,incident_ci)~traj_class+age_baseline+edu_category+
  r3mstat_married+r3rural2+h3atotf+r3mbmi+r3smokev+r3drinkl+r3hibpe+r3diabe+r3hearte+
  hearing_poor+vision_poor+r3iadla+cog3, data=df, subset=female==1)
m_fit <- coxph(Surv(surv_time_months,incident_ci)~traj_class+age_baseline+edu_category+
  r3mstat_married+r3rural2+h3atotf+r3mbmi+r3smokev+r3drinkl+r3hibpe+r3diabe+r3hearte+
  hearing_poor+vision_poor+r3iadla+cog3, data=df, subset=female==0)
ft <- tidy(f_fit, conf.int=T, exponentiate=T) %>% filter(grepl('traj_class',term))
mt <- tidy(m_fit, conf.int=T, exponentiate=T) %>% filter(grepl('traj_class',term))

f3b <- rbind(
  data.frame(Sex='Female', Trajectory='Stable Low', HR=ft$estimate[2], CI_Lower=ft$conf.low[2], CI_Upper=ft$conf.high[2], P=round(ft$p.value[2],4)),
  data.frame(Sex='Female', Trajectory='High Declining', HR=ft$estimate[1], CI_Lower=ft$conf.low[1], CI_Upper=ft$conf.high[1], P=round(ft$p.value[1],4)),
  data.frame(Sex='Male', Trajectory='Stable Low', HR=mt$estimate[2], CI_Lower=mt$conf.low[2], CI_Upper=mt$conf.high[2], P=round(mt$p.value[2],4)),
  data.frame(Sex='Male', Trajectory='High Declining', HR=mt$estimate[1], CI_Lower=mt$conf.low[1], CI_Upper=mt$conf.high[1], P=round(mt$p.value[1],4)))
write.csv(f3b, file.path(out,'Figure_3B_sex_HR.csv'), row.names=F)

# Figure 3C: Interaction contrast
int <- tidy(fit) %>% filter(grepl(':',term))
f3c <- data.frame(
  Trajectory=c('Stable Low','High Declining'),
  LogHR_Difference=c(round(log(ft$estimate[2])-log(mt$estimate[2]),4), round(log(ft$estimate[1])-log(mt$estimate[1]),4)),
  SE=c(round(sqrt(ft$std.error[2]^2+mt$std.error[2]^2),4), round(sqrt(ft$std.error[1]^2+mt$std.error[1]^2),4)),
  P_Interaction=c(round(int$p.value[1],4), round(int$p.value[2],4)))
write.csv(f3c, file.path(out,'Figure_3C_interaction_contrast.csv'), row.names=F)

# ═══════════════════════════════════════════════════════════════════════════════
# Figure 4: IADL + mediation data
# ═══════════════════════════════════════════════════════════════════════════════
f4_iadl <- df %>% group_by(traj_class) %>%
  summarise(n=n(), IADL_Any=mean(r3iadla>0,na.rm=T)*100, .groups='drop')
write.csv(f4_iadl, file.path(out,'Figure_4A_IADL_prevalence.csv'), row.names=F)

# Mediation data (if available)
med_path <- 'F:/CHARLS_Project/output/主论文/结果数据/mediation_results.csv'
if(file.exists(med_path)) {
  med <- read.csv(med_path, stringsAsFactors=F)
  write.csv(med, file.path(out,'Figure_4B_mediation.csv'), row.names=F)
}
# Also save IADL prevalence by sex+trajectory for Figure 4
f4b <- df %>% group_by(traj_class, female) %>%
  summarise(n=n(), IADL_Any=mean(r3iadla>0,na.rm=T)*100, .groups='drop') %>%
  mutate(Sex=ifelse(female==1,'Female','Male'))
write.csv(f4b, file.path(out,'Figure_4_IADL_by_sex.csv'), row.names=F)

# ═══════════════════════════════════════════════════════════════════════════════
# Figure 5: HRS data
# ═══════════════════════════════════════════════════════════════════════════════
hrs_cox <- read.csv('F:/CHARLS_Project/output/hrs_cox_forest.csv', stringsAsFactors=F)
if(nrow(hrs_cox)>0) write.csv(hrs_cox, file.path(out,'Figure_5_HRS_Cox.csv'), row.names=F)

cat('All figure data exported to:', out, '\n')
cat('Files:\n')
for(f in list.files(out, pattern='*.csv')) cat('  ', f, '\n')
