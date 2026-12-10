# Table S6. 15-Parameter Global Sensitivity Analysis (log10-uniform Sobol N=2,048 & LHS-PRCC N=2,000), Multi-Axis Bliss E_IA Verification, Validation [J] Clinical Comparison (with m=30 BH-FDR q-values), and Cryptographic SHA-256 / UTC Provenance (30-File Lock)

*Sources: results/exp3_pbpk_ber_ablations.json, preregistration_protocol_v1.json, and data/curated/manifest_*_sha256.json (v0.2.0).*

| section | target_or_step | parameter_or_path | stat_a | stat_b | stat_c | stat_d | utc_or_note |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Global_Sensitivity_Note | scale={'ac50_mult': 'log10_uniform', 'armitage_f_free_mult': 'log10_uniform', 'ce_24h_g_day': 'uniform', 'clint_bp3': 'log10_uniform', 'clint_bpa': 'log10_uniform', 'endo_ratio': 'uniform', 'f_up_bpa': 'log10_uniform', 'f_up_pfhxs': 'log10_uniform', 'f_up_pfoa': 'log10_uniform', 'fue_bp3_sys': 'log10_uniform', 'fue_bpa': 'uniform', 'fue_dehp': 'uniform', 't_half_pfhxs_yr': 'uniform', 't_half_pfoa_yr': 'uniform', 'vd_pfoa_mL_kg': 'uniform'} | k_params=15 | N_sobol=2048 | total_evals=34816 | N_lhs=2000 | NOT_AVAILABLE | Aligned 1:1 with cohort TK: CL_mehp = GFR * f_up_mehp (Human.Clint = 0.0; no additive offset). / In the well-stirred oral httk 3compartmentss model with R_bp = 1.0, f_up cancels algebraically out of unbound steady-state concentration Css_free = (Dose/24) / (CL_int + GFR). Consequently, f_up_bpa has theoretical Sobol S1 = ST = 0 for log10_HI_internal_CA, whereas directly biomonitored serum PFAS (f_up_pfoa, f_up_pfhxs) enter linearly via C_free = f_up * C_serum. |
| Global_Sensitivity | log10_HI_internal_CA | ac50_mult | S1=0.5643 | S1_ci=0.0395 | ST=0.5699 | ST_ci=0.0311 | LHS_PRCC=-0.9644 (p=0.0000); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | armitage_f_free_mult | S1=0.1921 | S1_ci=0.0260 | ST=0.1920 | ST_ci=0.0116 | LHS_PRCC=-0.8938 (p=0.0000); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | fue_bp3_sys | S1=0.1291 | S1_ci=0.0206 | ST=0.1402 | ST_ci=0.0099 | LHS_PRCC=-0.8495 (p=0.0000); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | ce_24h_g_day | S1=0.0490 | S1_ci=0.0121 | ST=0.0494 | ST_ci=0.0032 | LHS_PRCC=0.7054 (p=6.575e-299); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | clint_bp3 | S1=0.0393 | S1_ci=0.0128 | ST=0.0493 | ST_ci=0.0044 | LHS_PRCC=-0.6699 (p=6.465e-259); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | fue_dehp | S1=0.0119 | S1_ci=0.0066 | ST=0.0133 | ST_ci=0.0011 | LHS_PRCC=-0.4392 (p=1.902e-94); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | clint_bpa | S1=0.0013 | S1_ci=0.0023 | ST=0.0018 | ST_ci=0.0001 | LHS_PRCC=-0.1796 (p=7.492e-16); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | fue_bpa | S1=2.507e-05 | S1_ci=0.0005 | ST=5.264e-05 | ST_ci=5.404e-06 | LHS_PRCC=-0.0250 (p=0.2653); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | f_up_bpa | S1=1.059e-06 | S1_ci=1.421e-05 | ST=5.987e-08 | ST_ci=6.089e-09 | LHS_PRCC=-0.0037 (p=0.8708); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | f_up_pfoa | S1=9.996e-08 | S1_ci=2.898e-07 | ST=2.604e-11 | ST_ci=2.583e-12 | LHS_PRCC=-0.0100 (p=0.6566); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | f_up_pfhxs | S1=-9.101e-09 | S1_ci=4.170e-08 | ST=4.537e-13 | ST_ci=5.142e-14 | LHS_PRCC=0.0156 (p=0.4879); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | endo_ratio | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=-0.0007 (p=0.9752); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | t_half_pfhxs_yr | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=0.0189 (p=0.4006); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | t_half_pfoa_yr | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=-0.0091 (p=0.6868); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | vd_pfoa_mL_kg | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=0.0042 (p=0.8511); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | t_half_pfhxs_yr | S1=0.8971 | S1_ci=0.0588 | ST=0.9003 | ST_ci=0.0463 | LHS_PRCC=-0.9901 (p=0.0000); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | ce_24h_g_day | S1=0.0874 | S1_ci=0.0213 | ST=0.0897 | ST_ci=0.0055 | LHS_PRCC=0.9118 (p=0.0000); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | fue_bpa | S1=0.0119 | S1_ci=0.0061 | ST=0.0120 | ST_ci=0.0008 | LHS_PRCC=-0.6242 (p=5.534e-215); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | t_half_pfoa_yr | S1=0.0008 | S1_ci=0.0018 | ST=0.0009 | ST_ci=6.944e-05 | LHS_PRCC=-0.2025 (p=7.969e-20); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | vd_pfoa_mL_kg | S1=0.0005 | S1_ci=0.0015 | ST=0.0006 | ST_ci=4.564e-05 | LHS_PRCC=0.1719 (p=1.230e-14); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | fue_bp3_sys | S1=9.954e-07 | S1_ci=8.463e-06 | ST=1.353e-08 | ST_ci=1.097e-09 | LHS_PRCC=-0.0461 (p=0.0398); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | fue_dehp | S1=1.608e-06 | S1_ci=3.534e-06 | ST=3.646e-09 | ST_ci=2.516e-10 | LHS_PRCC=0.0101 (p=0.6542); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | ac50_mult | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=0.0017 (p=0.9401); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | armitage_f_free_mult | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=0.0049 (p=0.8272); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | clint_bp3 | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=0.0292 (p=0.1933); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | clint_bpa | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=-0.0228 (p=0.3103); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | endo_ratio | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=-0.0116 (p=0.6069); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | f_up_bpa | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=0.0003 (p=0.9899); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | f_up_pfhxs | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=0.0029 (p=0.8973); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | f_up_pfoa | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=-0.0035 (p=0.8766); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | ac50_mult | S1=0.5204 | S1_ci=0.0370 | ST=0.5256 | ST_ci=0.0282 | LHS_PRCC=-0.9584 (p=0.0000); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | armitage_f_free_mult | S1=0.1771 | S1_ci=0.0249 | ST=0.1771 | ST_ci=0.0109 | LHS_PRCC=-0.8803 (p=0.0000); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | fue_bp3_sys | S1=0.1193 | S1_ci=0.0194 | ST=0.1293 | ST_ci=0.0093 | LHS_PRCC=-0.8337 (p=0.0000); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | endo_ratio | S1=0.0778 | S1_ci=0.0164 | ST=0.0778 | ST_ci=0.0049 | LHS_PRCC=-0.7700 (p=0.0000); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | ce_24h_g_day | S1=0.0452 | S1_ci=0.0114 | ST=0.0456 | ST_ci=0.0029 | LHS_PRCC=0.6800 (p=1.152e-269); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | clint_bp3 | S1=0.0363 | S1_ci=0.0128 | ST=0.0454 | ST_ci=0.0041 | LHS_PRCC=-0.6424 (p=1.586e-231); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | fue_dehp | S1=0.0113 | S1_ci=0.0066 | ST=0.0123 | ST_ci=0.0010 | LHS_PRCC=-0.4023 (p=3.683e-78); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | clint_bpa | S1=0.0010 | S1_ci=0.0023 | ST=0.0016 | ST_ci=0.0001 | LHS_PRCC=-0.1551 (p=3.655e-12); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | fue_bpa | S1=1.040e-05 | S1_ci=0.0004 | ST=4.856e-05 | ST_ci=4.997e-06 | LHS_PRCC=-0.0127 (p=0.5723); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | f_up_bpa | S1=6.280e-07 | S1_ci=1.400e-05 | ST=5.523e-08 | ST_ci=5.555e-09 | LHS_PRCC=-0.0038 (p=0.8669); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | f_up_pfoa | S1=9.436e-08 | S1_ci=2.802e-07 | ST=2.402e-11 | ST_ci=2.366e-12 | LHS_PRCC=-0.0126 (p=0.5758); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | f_up_pfhxs | S1=-7.507e-09 | S1_ci=3.862e-08 | ST=4.186e-13 | ST_ci=4.813e-14 | LHS_PRCC=0.0081 (p=0.7195); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | t_half_pfhxs_yr | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=0.0433 (p=0.0536); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | t_half_pfoa_yr | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=-0.0087 (p=0.6969); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | vd_pfoa_mL_kg | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=0.0221 (p=0.3248); N_sobol=2048, N_lhs=2000 |
| MultiAxis_Bliss_E_IA | primary_systemic | g_e_ia_bliss_all_axes | p05=0.0001 | p50=0.0005 | p95=0.0045 | max_diff_vs_CA=0.0270 | differs_from_ca_hill=true; n=3394 |
| MultiAxis_Bliss_E_IA | complete20_n3095 | g_e_ia_bliss_all_axes | p05=0.0001 | p50=0.0005 | p95=0.0045 | max_diff_vs_CA=0.0270 | differs_from_ca_hill=true; n=3095 |
| MultiAxis_Bliss_E_IA | bp3_fue_001 | g_e_ia_bliss_all_axes | p05=0.0002 | p50=0.0011 | p95=0.0345 | max_diff_vs_CA=0.1074 | differs_from_ca_hill=true; n=3394 |
| MultiAxis_Bliss_E_IA | leave_bp3_out | g_e_ia_bliss_all_axes | p05=0.0001 | p50=0.0003 | p95=0.0013 | max_diff_vs_CA=0.0270 | differs_from_ca_hill=true; n=3394 |
| MultiAxis_Bliss_E_IA | armitage_96well | g_e_ia_bliss_all_axes | p05=0.0007 | p50=0.0022 | p95=0.0165 | max_diff_vs_CA=0.0772 | differs_from_ca_hill=true; n=3394 |
| MultiAxis_Bliss_E_IA | ionized_tox21_1536well | g_e_ia_bliss_all_axes | p05=0.0006 | p50=0.0017 | p95=0.0173 | max_diff_vs_CA=0.0466 | differs_from_ca_hill=true; n=3394 |
| MultiAxis_Bliss_E_IA | phenols_fgut_002 | g_e_ia_bliss_all_axes | p05=8.432e-05 | p50=0.0003 | p95=0.0037 | max_diff_vs_CA=0.0264 | differs_from_ca_hill=true; n=3394 |
| Clinical_Continuous_BH_Summary | Validation_J | all_continuous_regressions | m_total=30 | n_fdr_lt_005=0 | NOT_AVAILABLE | NOT_AVAILABLE | BH-FDR across all 5 clinical outcomes x 6 exposure scores in Validation [J] |
| Clinical_Binary_AUC_J | homair_ge_2_5 | e_ia_global | AUC=0.5312 | n=748 | cases=375 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Binary_AUC_J | homair_ge_2_5 | log10_hi_int_armitage | AUC=0.5356 | n=748 | cases=375 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Binary_AUC_J | homair_ge_2_5 | log10_hi_int_ca | AUC=0.5406 | n=748 | cases=375 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Binary_AUC_J | homair_ge_2_5 | log10_hi_int_raw_burst | AUC=0.5420 | n=748 | cases=375 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Binary_AUC_J | homair_ge_2_5 | log10_hi_reg_cur | AUC=0.4517 | n=709 | cases=355 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Binary_AUC_J | homair_ge_2_5 | log10_hi_reg_leg | AUC=0.4628 | n=709 | cases=355 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Binary_AUC_J | hscrp_gt_3_mg_L | e_ia_global | AUC=0.5077 | n=1592 | cases=579 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Binary_AUC_J | hscrp_gt_3_mg_L | log10_hi_int_armitage | AUC=0.5129 | n=1592 | cases=579 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Binary_AUC_J | hscrp_gt_3_mg_L | log10_hi_int_ca | AUC=0.5081 | n=1592 | cases=579 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Binary_AUC_J | hscrp_gt_3_mg_L | log10_hi_int_raw_burst | AUC=0.5082 | n=1592 | cases=579 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Binary_AUC_J | hscrp_gt_3_mg_L | log10_hi_reg_cur | AUC=0.4345 | n=1520 | cases=549 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Binary_AUC_J | hscrp_gt_3_mg_L | log10_hi_reg_leg | AUC=0.4725 | n=1520 | cases=549 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Continuous_J | log_alt | e_ia_global | beta=-0.3035 | se=4.5352 | p=0.9475 | q_bh_all30=0.9802 | dR2=7.931e-06; dAIC=1.98; n=1594 |
| Clinical_Continuous_J | log_alt | log10_hi_int_armitage | beta=0.0002 | se=0.0405 | p=0.9963 | q_bh_all30=0.9963 | dR2=2.548e-08; dAIC=2.00; n=1594 |
| Clinical_Continuous_J | log_alt | log10_hi_int_ca | beta=0.0099 | se=0.0375 | p=0.7946 | q_bh_all30=0.9802 | dR2=8.549e-05; dAIC=1.83; n=1594 |
| Clinical_Continuous_J | log_alt | log10_hi_int_raw_burst | beta=0.0087 | se=0.0389 | p=0.8266 | q_bh_all30=0.9802 | dR2=6.225e-05; dAIC=1.88; n=1594 |
| Clinical_Continuous_J | log_alt | log10_hi_reg_cur | beta=0.1162 | se=0.0573 | p=0.0607 | q_bh_all30=0.8113 | dR2=0.0035; dAIC=-4.68; n=1517 |
| Clinical_Continuous_J | log_alt | log10_hi_reg_leg | beta=0.0197 | se=0.0405 | p=0.6347 | q_bh_all30=0.9802 | dR2=0.0003; dAIC=1.48; n=1517 |
| Clinical_Continuous_J | log_ggt | e_ia_global | beta=-0.7756 | se=4.5694 | p=0.8675 | q_bh_all30=0.9802 | dR2=3.399e-05; dAIC=1.93; n=1594 |
| Clinical_Continuous_J | log_ggt | log10_hi_int_armitage | beta=0.0236 | se=0.0505 | p=0.6477 | q_bh_all30=0.9802 | dR2=0.0003; dAIC=1.51; n=1594 |
| Clinical_Continuous_J | log_ggt | log10_hi_int_ca | beta=0.0272 | se=0.0536 | p=0.6189 | q_bh_all30=0.9802 | dR2=0.0004; dAIC=1.18; n=1594 |
| Clinical_Continuous_J | log_ggt | log10_hi_int_raw_burst | beta=0.0276 | se=0.0556 | p=0.6270 | q_bh_all30=0.9802 | dR2=0.0004; dAIC=1.19; n=1594 |
| Clinical_Continuous_J | log_ggt | log10_hi_reg_cur | beta=0.1080 | se=0.0965 | p=0.2809 | q_bh_all30=0.9802 | dR2=0.0020; dAIC=-1.66; n=1517 |
| Clinical_Continuous_J | log_ggt | log10_hi_reg_leg | beta=0.0340 | se=0.0672 | p=0.6207 | q_bh_all30=0.9802 | dR2=0.0005; dAIC=1.01; n=1517 |
| Clinical_Continuous_J | log_homair | e_ia_global | beta=-20.4969 | se=8.4216 | p=0.0279 | q_bh_all30=0.8113 | dR2=0.0047; dAIC=-3.89; n=748 |
| Clinical_Continuous_J | log_homair | log10_hi_int_armitage | beta=-0.0385 | se=0.0654 | p=0.5645 | q_bh_all30=0.9802 | dR2=0.0004; dAIC=1.50; n=748 |
| Clinical_Continuous_J | log_homair | log10_hi_int_ca | beta=-0.0465 | se=0.0505 | p=0.3715 | q_bh_all30=0.9802 | dR2=0.0007; dAIC=1.09; n=748 |
| Clinical_Continuous_J | log_homair | log10_hi_int_raw_burst | beta=-0.0483 | se=0.0534 | p=0.3799 | q_bh_all30=0.9802 | dR2=0.0007; dAIC=1.07; n=748 |
| Clinical_Continuous_J | log_homair | log10_hi_reg_cur | beta=-0.1808 | se=0.1806 | p=0.3326 | q_bh_all30=0.9802 | dR2=0.0036; dAIC=-2.34; n=709 |
| Clinical_Continuous_J | log_homair | log10_hi_reg_leg | beta=-0.1620 | se=0.1268 | p=0.2209 | q_bh_all30=0.9802 | dR2=0.0058; dAIC=-5.04; n=709 |
| Clinical_Continuous_J | log_hscrp | e_ia_global | beta=-2.9344 | se=8.3950 | p=0.7315 | q_bh_all30=0.9802 | dR2=0.0002; dAIC=1.61; n=1592 |
| Clinical_Continuous_J | log_hscrp | log10_hi_int_armitage | beta=-0.0068 | se=0.0700 | p=0.9241 | q_bh_all30=0.9802 | dR2=7.349e-06; dAIC=1.98; n=1592 |
| Clinical_Continuous_J | log_hscrp | log10_hi_int_ca | beta=-0.0271 | se=0.0781 | p=0.7330 | q_bh_all30=0.9802 | dR2=0.0001; dAIC=1.66; n=1592 |
| Clinical_Continuous_J | log_hscrp | log10_hi_int_raw_burst | beta=-0.0289 | se=0.0804 | p=0.7240 | q_bh_all30=0.9802 | dR2=0.0002; dAIC=1.64; n=1592 |
| Clinical_Continuous_J | log_hscrp | log10_hi_reg_cur | beta=-0.2338 | se=0.1250 | p=0.0811 | q_bh_all30=0.8113 | dR2=0.0033; dAIC=-5.13; n=1520 |
| Clinical_Continuous_J | log_hscrp | log10_hi_reg_leg | beta=-0.0855 | se=0.0816 | p=0.3114 | q_bh_all30=0.9802 | dR2=0.0012; dAIC=-0.61; n=1520 |
| Clinical_Continuous_J | non_hdl | e_ia_global | beta=-44.6493 | se=355.6526 | p=0.9018 | q_bh_all30=0.9802 | dR2=2.743e-05; dAIC=1.95; n=1605 |
| Clinical_Continuous_J | non_hdl | log10_hi_int_armitage | beta=-0.4039 | se=2.7109 | p=0.8835 | q_bh_all30=0.9802 | dR2=1.792e-05; dAIC=1.97; n=1605 |
| Clinical_Continuous_J | non_hdl | log10_hi_int_ca | beta=-2.9556 | se=3.7159 | p=0.4388 | q_bh_all30=0.9802 | dR2=0.0012; dAIC=-0.20; n=1605 |
| Clinical_Continuous_J | non_hdl | log10_hi_int_raw_burst | beta=-2.9734 | se=3.8267 | p=0.4492 | q_bh_all30=0.9802 | dR2=0.0012; dAIC=-0.13; n=1605 |
| Clinical_Continuous_J | non_hdl | log10_hi_reg_cur | beta=10.7573 | se=6.6309 | p=0.1256 | q_bh_all30=0.9417 | dR2=0.0049; dAIC=-6.49; n=1521 |
| Clinical_Continuous_J | non_hdl | log10_hi_reg_leg | beta=4.8972 | se=4.1756 | p=0.2592 | q_bh_all30=0.9802 | dR2=0.0028; dAIC=-2.82; n=1521 |
| Preregistration_Metadata | v0.2.0_post_audit_reproducible_rebuild | preregistration/PREREGISTRATION_LOCK.sha256 | locked_files=30 (29_inputs+protocol) | external_registry=false | val_dir_entries=0 | lock_verified_J=true | lock_sha256=e32c2e86fd1dbd74a62ebe75c67f1da06ddbeafaa81ef1bcf96391745fb87c74; audit_trail=preregistration/CHANGELOG_AUDIT_TRAIL_v0.2.0.md |
| UTC_Causal_Chain | 1_exp2_completed | results/exp2_toxcast_ctd_convergence.json | bytes=244931 | sha256=c73ad352c2f49f62c7dbbb4d0b16fc53128c0e6cb86d60006844599fc74fd9fc | NOT_AVAILABLE | NOT_AVAILABLE | 2026-12-10T01:47:12.271343Z |
| UTC_Causal_Chain | 2_discovery_frozen | results/exp1_discovery_2015_2016_frozen.json | bytes=336141 | sha256=47d081cb9f80ce9cb83ae360511d1fa1422482bd06e3379cfd31867f165d92da | NOT_AVAILABLE | NOT_AVAILABLE | 2026-12-10T01:56:53.039194Z |
| UTC_Causal_Chain | 3_preregistration_locked | preregistration/preregistration_protocol_v1.json | bytes=9851 | sha256=cb7f2a22bc6205a9c5f26bd8241031eb0c37334c7166151f6c38c07d00692a7c | NOT_AVAILABLE | NOT_AVAILABLE | 2026-12-10T01:57:04.321682Z |
| UTC_Causal_Chain | 3b_lockfile_30files | preregistration/PREREGISTRATION_LOCK.sha256 | bytes=3216 | sha256=e32c2e86fd1dbd74a62ebe75c67f1da06ddbeafaa81ef1bcf96391745fb87c74 | NOT_AVAILABLE | NOT_AVAILABLE | 2026-12-10T01:57:04.321682Z |
| UTC_Causal_Chain | 4_validation_ingest_start | scripts/01c_ingest_and_eval_validation_2017_2018.py | bytes=57698 | sha256=46e8e1b8ed9fb6dc77d1b0e2040a85d8c48f6309329df164a53edc4d2b2ea317 | NOT_AVAILABLE | NOT_AVAILABLE | 2026-12-10T01:57:20.519897Z |
| UTC_Causal_Chain | 5_validation_raw_manifest | data/curated/manifest_nhanes_validation_sha256.json | bytes=12074 | sha256=a54e8e550c35ccf8d0d0782630a34bc48a09d604190ad9e5c65e9fa891ba776c | NOT_AVAILABLE | NOT_AVAILABLE | 2026-12-10T01:57:24.099820Z |
| UTC_Causal_Chain | 6_validation_oneshot_eval | results/exp1_validation_2017_2018_oneshot.json | bytes=284905 | sha256=7b2ca5d30bc76d1da997b2b17de157984846030f0e9c08fbc6db62a087b6f68e | NOT_AVAILABLE | NOT_AVAILABLE | 2026-12-10T02:11:32.133895Z |
| UTC_Causal_Chain | 7_exp3_eval | results/exp3_pbpk_ber_ablations.json | bytes=1359012 | sha256=457370a1ab6865e0a39830b465e3cdc4385585d3346bc359daa545afff2918fb | NOT_AVAILABLE | NOT_AVAILABLE | 2026-12-10T02:11:50.309259Z |
| Raw_Data_Manifest | manifest_raw_exp2 | data/curated/manifest_raw_exp2_sha256.json | files=19 | raw_bytes=331454922 | merkle=d51c9a8d654c44a55e6438e6317fe5df9bc4e1b3770e84ce62c0a168f9e60557 | file_sha256=c4146487b0b30b6258fef7214bafa9d99765f0acfea8fb62171b669fa357404d | 2026-12-08T21:37:48.733341Z |
| Raw_Data_Manifest | manifest_raw_exp3 | data/curated/manifest_raw_exp3_sha256.json | files=1 | raw_bytes=4264792 | merkle=664bb2232e13a84cf35d2e19dae6b9a43d5a97434446dbab801b76110ac4a32a | file_sha256=168c818e665a99430c675289331ca9514a3e2a06b2d3fe2badd8b7816758aac3 | 2026-12-08T21:28:08.591379Z |
| Raw_Data_Manifest | manifest_nhanes_discovery | data/curated/manifest_nhanes_discovery_sha256.json | files=27 | raw_bytes=58409520 | merkle=81062fcdc97965d1a45770478402f7becef949e55881730b7f087c833b419a61 | file_sha256=2087e936da5535a9934a2d5f4794b3b2030655a319da932e40999bb6c7b2de47 | 2026-12-10T01:45:59.192359Z |
| Raw_Data_Manifest | manifest_nhanes_ancillary | data/curated/manifest_nhanes_ancillary_sha256.json | files=63 | raw_bytes=130106480 | merkle=1911efd0a34bdb7df2b01bfb949d5141581051cef6c6f77c34417e9b9920b280 | file_sha256=2e23ff1f5f4e64cecbc4add2dfac32040a4895ee08ba5b86a2727820b0a2ab9b | 2026-12-10T01:45:59.416577Z |
| Raw_Data_Manifest | manifest_nhanes_validation | data/curated/manifest_nhanes_validation_sha256.json | files=27 | raw_bytes=47922320 | merkle=0421145c87952e44bf4daf238b89aaf414c4d19defa221d76e4eda0ef4a185df | file_sha256=a54e8e550c35ccf8d0d0782630a34bc48a09d604190ad9e5c65e9fa891ba776c | 2026-12-10T01:57:24.099820Z |
