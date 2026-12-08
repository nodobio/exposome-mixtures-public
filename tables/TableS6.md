# Table S6. Global Sensitivity Analysis (Sobol N=2,048 & LHS-PRCC N=2,000), Validation [J] Clinical Explanatory Comparison, and Cryptographic SHA-256 / UTC Provenance

*Sources: results/exp3_pbpk_ber_ablations.json, preregistration_protocol_v1.json, and data/curated/manifest_*_sha256.json.*

| section | target_or_step | parameter_or_path | stat_a | stat_b | stat_c | stat_d | utc_or_note |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Global_Sensitivity | log10_HI_internal_CA | ac50_mult | S1=0.6154 | S1_ci=0.0509 | ST=0.6158 | ST_ci=0.0372 | LHS_PRCC=-0.9408 (p=0.0000); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | armitage_f_free_mult | S1=0.2587 | S1_ci=0.0337 | ST=0.2589 | ST_ci=0.0170 | LHS_PRCC=-0.8839 (p=0.0000); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | ce_24h_g_day | S1=0.0750 | S1_ci=0.0190 | ST=0.0750 | ST_ci=0.0048 | LHS_PRCC=0.7170 (p=0.0000); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | fue_dehp | S1=0.0295 | S1_ci=0.0107 | ST=0.0304 | ST_ci=0.0023 | LHS_PRCC=-0.5516 (p=8.065e-159); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | clint_bpa | S1=0.0177 | S1_ci=0.0083 | ST=0.0190 | ST_ci=0.0015 | LHS_PRCC=-0.4138 (p=3.701e-83); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | fue_bpa | S1=0.0003 | S1_ci=0.0012 | ST=0.0005 | ST_ci=4.135e-05 | LHS_PRCC=-0.0617 (p=0.0059); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | f_up_bpa | S1=-5.026e-06 | S1_ci=5.208e-05 | ST=6.063e-07 | ST_ci=4.865e-08 | LHS_PRCC=-0.0131 (p=0.5579); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | f_up_pfoa | S1=6.718e-08 | S1_ci=1.352e-06 | ST=5.211e-10 | ST_ci=3.883e-11 | LHS_PRCC=-0.0315 (p=0.1605); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | endo_ratio | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=-0.0022 (p=0.9232); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | t_half_pfoa_yr | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=0.0123 (p=0.5830); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_internal_CA | vd_pfoa_mL_kg | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=-0.0302 (p=0.1780); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | ce_24h_g_day | S1=0.8705 | S1_ci=0.0516 | ST=0.8716 | ST_ci=0.0406 | LHS_PRCC=0.9938 (p=0.0000); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | fue_bpa | S1=0.1084 | S1_ci=0.0196 | ST=0.1086 | ST_ci=0.0065 | LHS_PRCC=-0.9486 (p=0.0000); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | t_half_pfoa_yr | S1=0.0086 | S1_ci=0.0061 | ST=0.0093 | ST_ci=0.0008 | LHS_PRCC=-0.6315 (p=6.661e-222); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | vd_pfoa_mL_kg | S1=0.0059 | S1_ci=0.0051 | ST=0.0063 | ST_ci=0.0004 | LHS_PRCC=0.5349 (p=1.007e-147); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | fue_dehp | S1=-6.627e-08 | S1_ci=1.078e-05 | ST=3.372e-08 | ST_ci=2.324e-09 | LHS_PRCC=-0.0171 (p=0.4451); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | ac50_mult | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=-0.0149 (p=0.5069); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | armitage_f_free_mult | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=0.0233 (p=0.2990); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | clint_bpa | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=-0.0072 (p=0.7473); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | endo_ratio | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=0.0112 (p=0.6167); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | f_up_bpa | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=-0.0031 (p=0.8894); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_HI_reg | f_up_pfoa | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=0.0341 (p=0.1283); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | ac50_mult | S1=0.5452 | S1_ci=0.0485 | ST=0.5455 | ST_ci=0.0347 | LHS_PRCC=-0.9319 (p=0.0000); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | armitage_f_free_mult | S1=0.2291 | S1_ci=0.0335 | ST=0.2294 | ST_ci=0.0156 | LHS_PRCC=-0.8638 (p=0.0000); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | endo_ratio | S1=0.1139 | S1_ci=0.0184 | ST=0.1141 | ST_ci=0.0079 | LHS_PRCC=-0.7750 (p=0.0000); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | ce_24h_g_day | S1=0.0665 | S1_ci=0.0169 | ST=0.0664 | ST_ci=0.0045 | LHS_PRCC=0.6927 (p=1.794e-284); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | fue_dehp | S1=0.0261 | S1_ci=0.0097 | ST=0.0269 | ST_ci=0.0021 | LHS_PRCC=-0.5256 (p=8.939e-142); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | clint_bpa | S1=0.0156 | S1_ci=0.0082 | ST=0.0168 | ST_ci=0.0013 | LHS_PRCC=-0.3775 (p=1.987e-68); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | fue_bpa | S1=0.0003 | S1_ci=0.0012 | ST=0.0004 | ST_ci=3.707e-05 | LHS_PRCC=-0.0564 (p=0.0118); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | f_up_bpa | S1=-4.515e-06 | S1_ci=4.849e-05 | ST=5.371e-07 | ST_ci=4.281e-08 | LHS_PRCC=-0.0031 (p=0.8912); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | f_up_pfoa | S1=3.200e-08 | S1_ci=1.239e-06 | ST=4.616e-10 | ST_ci=3.453e-11 | LHS_PRCC=-0.0285 (p=0.2034); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | t_half_pfoa_yr | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=0.0249 (p=0.2674); N_sobol=2048, N_lhs=2000 |
| Global_Sensitivity | log10_theta_occ | vd_pfoa_mL_kg | S1=0.0000 | S1_ci=0.0000 | ST=0.0000 | ST_ci=0.0000 | LHS_PRCC=-0.0443 (p=0.0483); N_sobol=2048, N_lhs=2000 |
| Clinical_Binary_AUC_J | homair_ge_2_5 | e_ia_global | AUC=0.5128 | n=748 | cases=375 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Binary_AUC_J | homair_ge_2_5 | log10_hi_int_armitage | AUC=0.5165 | n=748 | cases=375 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Binary_AUC_J | homair_ge_2_5 | log10_hi_int_ca | AUC=0.5128 | n=748 | cases=375 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Binary_AUC_J | homair_ge_2_5 | log10_hi_int_raw_burst | AUC=0.5122 | n=748 | cases=375 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Binary_AUC_J | homair_ge_2_5 | log10_hi_reg_cur | AUC=0.4517 | n=709 | cases=355 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Binary_AUC_J | homair_ge_2_5 | log10_hi_reg_leg | AUC=0.4610 | n=709 | cases=355 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Binary_AUC_J | hscrp_gt_3_mg_L | e_ia_global | AUC=0.5058 | n=1592 | cases=579 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Binary_AUC_J | hscrp_gt_3_mg_L | log10_hi_int_armitage | AUC=0.5078 | n=1592 | cases=579 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Binary_AUC_J | hscrp_gt_3_mg_L | log10_hi_int_ca | AUC=0.5058 | n=1592 | cases=579 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Binary_AUC_J | hscrp_gt_3_mg_L | log10_hi_int_raw_burst | AUC=0.5057 | n=1592 | cases=579 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Binary_AUC_J | hscrp_gt_3_mg_L | log10_hi_reg_cur | AUC=0.4345 | n=1520 | cases=549 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Binary_AUC_J | hscrp_gt_3_mg_L | log10_hi_reg_leg | AUC=0.4704 | n=1520 | cases=549 | NOT_AVAILABLE | Survey-weighted unadjusted ROC-AUC in Validation [J] |
| Clinical_Continuous_J | log_alt | e_ia_global | beta=-0.2945 | se=0.8650 | p=0.7382 | dR2=0.0002 | dAIC=1.52; n=1594 |
| Clinical_Continuous_J | log_alt | log10_hi_int_armitage | beta=0.0128 | se=0.0334 | p=0.7079 | dR2=0.0002 | dAIC=1.66; n=1594 |
| Clinical_Continuous_J | log_alt | log10_hi_int_ca | beta=0.0175 | se=0.0306 | p=0.5759 | dR2=0.0004 | dAIC=1.14; n=1594 |
| Clinical_Continuous_J | log_alt | log10_hi_int_raw_burst | beta=0.0171 | se=0.0314 | p=0.5946 | dR2=0.0004 | dAIC=1.20; n=1594 |
| Clinical_Continuous_J | log_alt | log10_hi_reg_cur | beta=0.1162 | se=0.0573 | p=0.0607 | dR2=0.0035 | dAIC=-4.68; n=1517 |
| Clinical_Continuous_J | log_alt | log10_hi_reg_leg | beta=0.0206 | se=0.0406 | p=0.6187 | dR2=0.0003 | dAIC=1.43; n=1517 |
| Clinical_Continuous_J | log_ggt | e_ia_global | beta=-0.4908 | se=0.7349 | p=0.5144 | dR2=0.0004 | dAIC=1.14; n=1594 |
| Clinical_Continuous_J | log_ggt | log10_hi_int_armitage | beta=0.0300 | se=0.0448 | p=0.5131 | dR2=0.0006 | dAIC=0.78; n=1594 |
| Clinical_Continuous_J | log_ggt | log10_hi_int_ca | beta=0.0289 | se=0.0430 | p=0.5114 | dR2=0.0008 | dAIC=0.51; n=1594 |
| Clinical_Continuous_J | log_ggt | log10_hi_int_raw_burst | beta=0.0293 | se=0.0439 | p=0.5153 | dR2=0.0008 | dAIC=0.50; n=1594 |
| Clinical_Continuous_J | log_ggt | log10_hi_reg_cur | beta=0.1080 | se=0.0965 | p=0.2809 | dR2=0.0020 | dAIC=-1.66; n=1517 |
| Clinical_Continuous_J | log_ggt | log10_hi_reg_leg | beta=0.0334 | se=0.0676 | p=0.6289 | dR2=0.0005 | dAIC=1.06; n=1517 |
| Clinical_Continuous_J | log_homair | e_ia_global | beta=-4.9516 | se=1.8600 | p=0.0178 | dR2=0.0081 | dAIC=-8.33; n=748 |
| Clinical_Continuous_J | log_homair | log10_hi_int_armitage | beta=-0.0754 | se=0.0641 | p=0.2579 | dR2=0.0021 | dAIC=-0.70; n=748 |
| Clinical_Continuous_J | log_homair | log10_hi_int_ca | beta=-0.0640 | se=0.0556 | p=0.2672 | dR2=0.0021 | dAIC=-0.67; n=748 |
| Clinical_Continuous_J | log_homair | log10_hi_int_raw_burst | beta=-0.0662 | se=0.0571 | p=0.2648 | dR2=0.0022 | dAIC=-0.76; n=748 |
| Clinical_Continuous_J | log_homair | log10_hi_reg_cur | beta=-0.1808 | se=0.1806 | p=0.3326 | dR2=0.0036 | dAIC=-2.34; n=709 |
| Clinical_Continuous_J | log_homair | log10_hi_reg_leg | beta=-0.1691 | se=0.1283 | p=0.2073 | dR2=0.0062 | dAIC=-5.51; n=709 |
| Clinical_Continuous_J | log_hscrp | e_ia_global | beta=-0.6069 | se=1.4639 | p=0.6843 | dR2=0.0002 | dAIC=1.46; n=1592 |
| Clinical_Continuous_J | log_hscrp | log10_hi_int_armitage | beta=-0.0289 | se=0.0633 | p=0.6551 | dR2=0.0002 | dAIC=1.54; n=1592 |
| Clinical_Continuous_J | log_hscrp | log10_hi_int_ca | beta=-0.0287 | se=0.0606 | p=0.6426 | dR2=0.0003 | dAIC=1.40; n=1592 |
| Clinical_Continuous_J | log_hscrp | log10_hi_int_raw_burst | beta=-0.0295 | se=0.0616 | p=0.6389 | dR2=0.0003 | dAIC=1.38; n=1592 |
| Clinical_Continuous_J | log_hscrp | log10_hi_reg_cur | beta=-0.2338 | se=0.1250 | p=0.0811 | dR2=0.0033 | dAIC=-5.13; n=1520 |
| Clinical_Continuous_J | log_hscrp | log10_hi_reg_leg | beta=-0.0871 | se=0.0833 | p=0.3123 | dR2=0.0012 | dAIC=-0.66; n=1520 |
| Clinical_Continuous_J | non_hdl | e_ia_global | beta=19.8536 | se=73.3060 | p=0.7902 | dR2=0.0002 | dAIC=1.68; n=1605 |
| Clinical_Continuous_J | non_hdl | log10_hi_int_armitage | beta=0.7598 | se=3.0090 | p=0.8041 | dR2=9.747e-05 | dAIC=1.82; n=1605 |
| Clinical_Continuous_J | non_hdl | log10_hi_int_ca | beta=-0.5769 | se=3.1822 | p=0.8586 | dR2=7.438e-05 | dAIC=1.86; n=1605 |
| Clinical_Continuous_J | non_hdl | log10_hi_int_raw_burst | beta=-0.6074 | se=3.2439 | p=0.8540 | dR2=8.053e-05 | dAIC=1.85; n=1605 |
| Clinical_Continuous_J | non_hdl | log10_hi_reg_cur | beta=10.7572 | se=6.6309 | p=0.1256 | dR2=0.0049 | dAIC=-6.49; n=1521 |
| Clinical_Continuous_J | non_hdl | log10_hi_reg_leg | beta=5.1250 | se=4.2399 | p=0.2455 | dR2=0.0030 | dAIC=-3.18; n=1521 |
| UTC_Causal_Chain | 1_exp2_completed | results/exp2_toxcast_ctd_convergence.json | bytes=193294 | sha256=4fa7603bfa84aa9ece63794ab1c5e65698caa559420efc697feb1c19745ef869 | NOT_AVAILABLE | NOT_AVAILABLE | 2026-12-08T21:38:24.489775Z |
| UTC_Causal_Chain | 2_discovery_frozen | results/exp1_discovery_2015_2016_frozen.json | bytes=259436 | sha256=be65daecafd11a415c0a8646314f01608741c1c0b6eb753a73f075eb306ed28b | NOT_AVAILABLE | NOT_AVAILABLE | 2026-12-08T21:42:33.071648Z |
| UTC_Causal_Chain | 3_preregistration_locked | preregistration/preregistration_protocol_v1.json | bytes=6779 | sha256=3bfcfb20893e6e39a1bb881316dd914070c73586a8c060488d9dd886a96ab655 | NOT_AVAILABLE | NOT_AVAILABLE | 2026-12-08T21:44:12.221836Z |
| UTC_Causal_Chain | 3b_lockfile | preregistration/PREREGISTRATION_LOCK.sha256 | bytes=1430 | sha256=db7286020e36afda5e3b5eeaa71a0de203d7267576bd0bcecebda5364a1c2587 | NOT_AVAILABLE | NOT_AVAILABLE | 2026-12-08T21:44:12.221836Z |
| UTC_Causal_Chain | 4_validation_ingest_start | scripts/01c_ingest_and_eval_validation_2017_2018.py | bytes=44038 | sha256=faa5fe29f87bddc459f65f270c16bcac0283fd23832ab450db03d6ee3dd22af0 | NOT_AVAILABLE | NOT_AVAILABLE | 2026-12-08T21:44:29.933931Z |
| UTC_Causal_Chain | 5_validation_raw_manifest | data/curated/manifest_nhanes_validation_sha256.json | bytes=11069 | sha256=5d880c0d95bfa84361cf2a76bc98a22df14f8b009c972380c7643b278dd57dbb | NOT_AVAILABLE | NOT_AVAILABLE | 2026-12-08T21:44:32.888303Z |
| UTC_Causal_Chain | 6_validation_oneshot_eval | results/exp1_validation_2017_2018_oneshot.json | bytes=208663 | sha256=905df47011839799fdf6c61f8508c5e12202996c4903f2cb370f76309d1a99e5 | NOT_AVAILABLE | NOT_AVAILABLE | 2026-12-08T21:47:47.727228Z |
| UTC_Causal_Chain | 7_exp3_eval | results/exp3_pbpk_ber_ablations.json | bytes=635004 | sha256=77788cad21c862011412b26347073a80f6814dff5484bdad903f1eaa69016efc | NOT_AVAILABLE | NOT_AVAILABLE | 2026-12-08T21:47:53.608278Z |
| Raw_Data_Manifest | manifest_raw_exp2 | data/curated/manifest_raw_exp2_sha256.json | files=19 | raw_bytes=331454922 | merkle=d51c9a8d654c44a55e6438e6317fe5df9bc4e1b3770e84ce62c0a168f9e60557 | file_sha256=c4146487b0b30b6258fef7214bafa9d99765f0acfea8fb62171b669fa357404d | 2026-12-08T21:37:48.733341Z |
| Raw_Data_Manifest | manifest_raw_exp3 | data/curated/manifest_raw_exp3_sha256.json | files=1 | raw_bytes=4264792 | merkle=664bb2232e13a84cf35d2e19dae6b9a43d5a97434446dbab801b76110ac4a32a | file_sha256=168c818e665a99430c675289331ca9514a3e2a06b2d3fe2badd8b7816758aac3 | 2026-12-08T21:28:08.591379Z |
| Raw_Data_Manifest | manifest_nhanes_discovery | data/curated/manifest_nhanes_discovery_sha256.json | files=23 | raw_bytes=37168720 | merkle=3546038da2d7e72ecee1a719c869a3e07b01a96e7586944190ed4b5fce7606d0 | file_sha256=95d549560ad05d3a1430ac0f2fa6f15769bac14ca258ff8f8534ff0283372cb8 | 2026-12-08T21:22:09.420364Z |
| Raw_Data_Manifest | manifest_nhanes_ancillary | data/curated/manifest_nhanes_ancillary_sha256.json | files=51 | raw_bytes=88352560 | merkle=139c83fbaf50db648d80abbf5bd3761aa0d335fb4bd505b53230a3f485d00e39 | file_sha256=bcb8cb80ca8b6c9adedf05d7ffd0847eba45c3e9ebf94532acfbb9025b6ea2ad | 2026-12-08T21:22:13.767631Z |
| Raw_Data_Manifest | manifest_nhanes_validation | data/curated/manifest_nhanes_validation_sha256.json | files=23 | raw_bytes=28477440 | merkle=aab2a43eb151d65df558a3033de58e1686f5d9750a196593fe22b91885a1a05c | file_sha256=5d880c0d95bfa84361cf2a76bc98a22df14f8b009c972380c7643b278dd57dbb | 2026-12-08T21:44:32.888303Z |
