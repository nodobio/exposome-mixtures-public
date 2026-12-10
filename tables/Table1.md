# Table 1. Survey-Weighted Demographic, Clinical, and Cohort-Attrition Characteristics Across Primary NHANES 2015-2018 and Ancillary Cohorts (EXP-1, v0.2.0)

*Sources: results/exp1_discovery_2015_2016_frozen.json, exp1_validation_2017_2018_oneshot.json, and exp1_pooled_and_ancillary.json (v0.2.0, SEED=20261208). Footnote: HOMA-IR means are restricted strictly to dom_fast (8-24 h fasting with WTSAF2YR > 0: [I] n=698, [J] n=704, Pooled n=1,402) with PHAFSTHR coalesced using FASTQX precedence (0.0% missing in [I] and [J]).*

| section | characteristic | discovery_2015_2016_I | validation_2017_2018_J | pooled_2015_2018_1A | notes |
| --- | --- | --- | --- | --- | --- |
| Attrition | Total NHANES DEMO rows | 9971 | 9254 | NOT_AVAILABLE | Unweighted N |
| Attrition | Subsample B 5-panel overlap, age >=12 y (WTSB2YR > 0) | 2143 | 2099 | NOT_AVAILABLE | Unweighted N |
| Attrition | Age >=18 y in 5-panel Subsample B | 1811 | 1836 | NOT_AVAILABLE | Unweighted N |
| Attrition | Adults age >=20 y in 5-panel Subsample B | 1733 | 1742 | 3475 | Unweighted N |
| Attrition | Excluded: pregnant adults | 19 | 15 | NOT_AVAILABLE | Unweighted N |
| Attrition | Non-pregnant adults age >=20 y | 1714 | 1727 | NOT_AVAILABLE | Unweighted N |
| Attrition | Non-pregnant adults with urinary creatinine | 1694 | 1700 | NOT_AVAILABLE | Unweighted N |
| Attrition | Complete 27-analyte core panel (primary domain) | 1536 | 1509 | 3045 | Unweighted N |
| Attrition | Fasting 8-24 h subcohort (dom_fast: WTSAF2YR > 0, HOMA-IR) | 703 | 706 | 1409 | Unweighted N |
| Data_Audit | Missing fasting hours (PHAFSTHR, FASTQX precedence) | 0/1536 (0.0%) | 0/1509 (0.0%) | 0/3045 (0.0%) | FASTQX coalesced over INS_I (non-null [I]: 3135 -> 8911) |
| Population | Weighted U.S. adult population represented | 210,163,791 | 209,506,299 | 209,835,045 | WTSB2YR (pooled: WTSB4YR = WTSB2YR/2) |
| Weighted_Mean_SE | Age (years) | 48.20 +/- 0.94 (n=1536) | 47.65 +/- 0.75 (n=1509) | 47.93 +/- 0.61 (n=3045) | Taylor-linearized survey mean +/- SE (WTSB2YR/4YR) |
| Weighted_Mean_SE | Female proportion | 0.5115 +/- 0.0125 (n=1536) | 0.5101 +/- 0.0273 (n=1509) | 0.5108 +/- 0.0150 (n=3045) | Taylor-linearized survey mean +/- SE (WTSB2YR/4YR) |
| Weighted_Mean_SE | Family income-to-poverty ratio (PIR) | 3.07 +/- 0.10 (n=1381) | 3.09 +/- 0.07 (n=1308) | 3.08 +/- 0.06 (n=2689) | Taylor-linearized survey mean +/- SE (WTSB2YR/4YR) |
| Weighted_Mean_SE | Body mass index (kg/m^2) | 29.42 +/- 0.35 (n=1528) | 29.42 +/- 0.33 (n=1496) | 29.42 +/- 0.24 (n=3024) | Taylor-linearized survey mean +/- SE (WTSB2YR/4YR) |
| Weighted_Mean_SE | eGFR (CKD-EPI, mL/min/1.73 m^2) | 94.95 +/- 0.90 (n=1533) | 96.24 +/- 1.07 (n=1503) | 95.59 +/- 0.70 (n=3036) | Taylor-linearized survey mean +/- SE (WTSB2YR/4YR) |
| Weighted_Mean_SE | Urinary creatinine (mg/dL) | 123.23 +/- 3.20 (n=1536) | 123.24 +/- 4.24 (n=1509) | 123.24 +/- 2.66 (n=3045) | Taylor-linearized survey mean +/- SE (WTSB2YR/4YR) |
| Weighted_Mean_SE | Standing height (cm, negative control) | 168.34 +/- 0.46 (n=1528) | 168.10 +/- 0.48 (n=1498) | 168.22 +/- 0.33 (n=3026) | Taylor-linearized survey mean +/- SE (WTSB2YR/4YR) |
| Weighted_Mean_SE | hs-CRP (mg/L, Deming-bridged) | 3.42 +/- 0.25 (n=1533) | 4.05 +/- 0.34 (n=1506) | 3.73 +/- 0.21 (n=3039) | Taylor-linearized survey mean +/- SE (WTSB2YR/4YR) |
| Weighted_Mean_SE | HOMA-IR (dom_fast: 8-24 h fasting, WTSB weight) | 4.348 +/- 0.332 (n=698) | 3.642 +/- 0.296 (n=704) | 3.995 +/- 0.220 (n=1402) | Strictly restricted to dom_fast (8-24 h fasting & WTSAF2YR>0; unfiltered all-available n excluded: [I]=740, [J]=731, Pool=1471) |
| Weighted_Mean_SE | HOMA-IR (dom_fast: 8-24 h fasting, WTSAF weight) | 4.342 +/- 0.373 (n=698) | 3.619 +/- 0.282 (n=704) | 3.974 +/- 0.229 (n=1402) | Sensitivity weighting using fasting-subsample weight WTSAF2YR (pooled WTSAF4YR = WTSAF2YR/2) |
| Weighted_Mean_SE | log(ALT, U/L, Deming-bridged) | 2.9688 +/- 0.0178 (n=1534) | 2.9757 +/- 0.0252 (n=1503) | 2.9723 +/- 0.0154 (n=3037) | Taylor-linearized survey mean +/- SE (WTSB2YR/4YR) |
| Weighted_Mean_SE | log(GGT, U/L, Deming-bridged) | 3.1029 +/- 0.0217 (n=1534) | 3.1084 +/- 0.0240 (n=1503) | 3.1057 +/- 0.0162 (n=3037) | Taylor-linearized survey mean +/- SE (WTSB2YR/4YR) |
| Weighted_Mean_SE | Non-HDL cholesterol (mg/dL) | 137.80 +/- 2.46 (n=1535) | 136.32 +/- 2.09 (n=1507) | 137.06 +/- 1.63 (n=3042) | Taylor-linearized survey mean +/- SE (WTSB2YR/4YR) |
| Race_Ethnicity_Prop | Mexican American | 0.0882 | 0.0964 | 0.0923 | Survey-weighted proportion (RIDRETH3) |
| Race_Ethnicity_Prop | Other Hispanic | 0.0661 | 0.0704 | 0.0682 | Survey-weighted proportion (RIDRETH3) |
| Race_Ethnicity_Prop | Non-Hispanic White | 0.6367 | 0.6207 | 0.6287 | Survey-weighted proportion (RIDRETH3) |
| Race_Ethnicity_Prop | Non-Hispanic Black | 0.1102 | 0.1097 | 0.1100 | Survey-weighted proportion (RIDRETH3) |
| Race_Ethnicity_Prop | Non-Hispanic Asian | 0.0568 | 0.0585 | 0.0577 | Survey-weighted proportion (RIDRETH3) |
| Race_Ethnicity_Prop | Other / Multi-racial | 0.0421 | 0.0443 | 0.0432 | Survey-weighted proportion (RIDRETH3) |
| Extension_1A_ext | Glyphosate extension (+SSGLYP, WTSSGL2Y > 0) complete adults | 1320 | 1308 | 2628 | Glyphosate >=60% LOD added (28 analytes); legacy +SSNEON (WTSSBI2Y>0) overlap [I] n=1319 |
| Ancillary_1B | Cohort 1B (2013-2018 H+I+J EDCs, no pesticides/hs-CRP) | 1582 | 1526 | 4667 | Includes 2013-2014 [H] n=1559; 21 analytes; WTSB6YR |
| Ancillary_1C | Cohort 1C (2011-2012 [G] thyroid, Subsample A) | NOT_AVAILABLE | NOT_AVAILABLE | 1511 | Pre-excl >=20y n=1750; 20 analytes; 5 thyroid endpoints; WTSA2YR |
| Ancillary_1D | Cohort 1D (2021-2023 [L] contemporary PFAS) | NOT_AVAILABLE | NOT_AVAILABLE | 2179 | 12+ wt>0 n=2551; fasting n=1097; 4 PFAS; PAQ_L var=8.0378 (82.0% nonzero); WTSPF2YR |
