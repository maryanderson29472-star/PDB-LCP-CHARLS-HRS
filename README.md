# Code for "Pain-Depression Burden Trajectories and Low Cognitive Performance in Community-Dwelling Adults: A Sex-Stratified Analysis of the CHARLS Cohort with HRS Comparison"

## Repository Structure

```
code/
├── CHARLS_analysis/       # CHARLS primary analysis (R scripts, ordered)
├── HRS_analysis/          # HRS cross-cohort comparison (R scripts)
├── figures_tables/        # Figure and table generation scripts
└── README.md
```

## Data Access

All datasets are publicly available (registration required):
- CHARLS: https://charls.charlsdata.com/
- HRS: https://hrs.isr.umich.edu/

Derived aggregate data for all figures and tables: `../source_data/`

## CHARLS Primary Analysis (CHARLS_analysis/)

Run in order:
1. `01_data_cleaning.R` - Data cleaning and sample definition
2. `02_pdb_pca.R` - PCA-based PDB construct construction by wave
3. `03_lcga_trajectory.R` - LCGA trajectory classification (2-5 class enumeration)
4. `04_check_covariates.R` - Covariate distribution checks
5. `05_survival_mice.R` - Primary models with multiple imputation (m=30)
6. `06_pooled_cox_models.R` - Pooled Cox and modified Poisson models
7. `07_publication_outputs.R` - Model outputs for manuscript tables
8. `08_diagnostics_and_mediation.R` - IADL decomposition/mediation

## HRS Cross-Cohort Comparison (HRS_analysis/)

9. `00_download_hrs_data.R` - Download HRS data
10. `01_hrs_clean_pdb.R` - PDB construction in HRS
11. `02_hrs_lcga.R` - HRS LCGA trajectories
12. `03_hrs_cox_markov_riclpm.R` - HRS Cox and sensitivity models
13. `04_hrs_compare_visualize.R` - Cross-cohort comparison
14. `hrs_finegray_sensitivity.R` - Competing mortality (Fine-Gray)
15. `hrs_full_pipeline.R` - Complete HRS pipeline wrapper
16. `hrs_publication_figures.R` - HRS figure generation

## Figures and Tables (figures_tables/)

17. `figure1_discovery_risk.R` - Figure 1 (trajectories + forest)
18. `figure2_clinical_burden.R` - Figure 2 (sex gradient)
19. `figure3_stress_testing.R` - Sensitivity figures
20. `figure4_cross_cohort.R` - Figure 4 cross-cohort (now Fig 3)
21. `build_all_tables.R` - All manuscript tables
22. `phase1_charls_sensitivity.R` - Sensitivity analyses
23. `phase1_hrs_robustness.R` - HRS robustness checks
24. `phase1_ipw_sensitivity.R` - IPW selection bias
25. `phase1_supplement_sensitivity.R` - Supplementary sensitivity

## Software

- R version 4.x with packages: tidyverse, lcmm, survival, mice, psych, cmprsk, mediation, survey, mgcv, ggpubr, patchwork
- Stata/SPSS not required (all analysis in R)

## Contact

Corresponding author (details in manuscript).
