# Table S4. CTD Human (TaxID:9606) Curveball MCMC Diagnostics (ESS = 3,660.2), HIF1A Depletion, BPF MeSH Merge Note, Naive vs. 10,000 Curveball Permutations, GSE144775 Design & Contrasts, and Empirical H3K18la [P] Epistemic Boundary

*Source: results/exp2_toxcast_ctd_convergence.json (v0.2.0; CTD single-chemical TaxID:9606, 10,908 x 28,389 bipartite graph, 732,981 edges, 308,725 co-treatments excluded; Curveball ESS=3660.2, accepted burn-in trades=324,362).*

| section | family_or_chem | gene_or_tier | pathway_module | k_observed_or_day | n_pool_or_conc_uM | null_mean_or_log2fc | null_sd_or_rho | perm_z | p_naive_or_welch | q_bh_naive_or_welch | p_perm_or_spearman | q_bh_perm_or_spearman | sig_status_note |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| CTD_Curveball_Diagnostics | MCMC_TRACE | 16_panel_genes | bipartite_null | n_perm=10000 | burn=400,thin=2 | 152.358 | 7.089 | ESS=3660.2 | lag1=0.2908 | lag10=0.0461 | lag100=0.0176 | drift=0/0 | accepted_burn_in_trades=324362; sampling_trades=1513617; hub_pool=405; Strona et al. 2014 |
| CTD_Curveball_Diagnostics | ALL_34 | HIF1A_depletion | nuclear_hypoxia | 6/34 | NOT_AVAILABLE | 13.3670 | 1.9271 | -3.8228 | NOT_AVAILABLE | NOT_AVAILABLE | 9.999e-05 | 1.0000 | HIF1A shows marked under-representation (depletion) relative to the degree-preserving null expectation, reflecting fewer recorded links among panel chemicals than expected from its high global CTD degree. |
| CTD_Curveball_Diagnostics | BPF | MeSH_synonym_merge | annotation_audit | 2_MeSH_merged | 2207 | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | Asymmetric MeSH synonym merging: among the 34 panel chemicals, only BPF (DTXSID9022445; C000611646 (bisphenol F), C008745 (4,4'-bisphenol F); 2207 unique human genes combined) merged two synonymous CTD MeSH identifiers (C000611646 + C008745) into a single panel node, while the other 33 panel chemicals mapped 1:1 to a single MeSH ID and the 10,874 non-panel background chemicals remained indexed by unmerged raw MESH:<id> keys. |
| CTD_AllPanel_16Genes | ALL_34 | AHR | nuclear_hypoxia | 17/34 | 523 | 14.5683 | 1.9364 | 1.2558 | 3.170e-14 | 8.453e-14 | 0.1585 | 0.3622 | naive=True; perm=False; 4/5 fam |
| CTD_AllPanel_16Genes | ALL_34 | ARNT | nuclear_hypoxia | 2/34 | 101 | 5.0670 | 1.6413 | -1.8687 | 0.0393 | 0.0393 | 0.9920 | 1.0000 | naive=True; perm=False; 2/5 fam |
| CTD_AllPanel_16Genes | ALL_34 | HIF1A | nuclear_hypoxia | 6/34 | 438 | 13.3670 | 1.9271 | -3.8228 | 0.0021 | 0.0030 | 1.0000 | 1.0000 | naive=True; perm=False; 4/5 fam; p_dep=9.999e-05 |
| CTD_AllPanel_16Genes | ALL_34 | ESR1 | nuclear_hypoxia | 26/34 | 846 | 17.9460 | 2.0254 | 3.9765 | 9.375e-23 | 7.500e-22 | 9.999e-05 | 0.0008 | naive=True; perm=True; 5/5 fam |
| CTD_AllPanel_16Genes | ALL_34 | ESR2 | nuclear_hypoxia | 21/34 | 446 | 13.5080 | 1.8963 | 3.9508 | 2.496e-21 | 9.983e-21 | 0.0003 | 0.0016 | naive=True; perm=True; 5/5 fam |
| CTD_AllPanel_16Genes | ALL_34 | AR | nuclear_hypoxia | 24/34 | 706 | 16.6734 | 1.9900 | 3.6817 | 1.422e-21 | 7.586e-21 | 0.0004 | 0.0016 | naive=True; perm=True; 5/5 fam |
| CTD_AllPanel_16Genes | ALL_34 | PPARG | nuclear_hypoxia | 27/34 | 607 | 15.5742 | 1.9626 | 5.8217 | 2.860e-28 | 4.577e-27 | 9.999e-05 | 0.0008 | naive=True; perm=True; 5/5 fam |
| CTD_AllPanel_16Genes | ALL_34 | THRA | nuclear_hypoxia | 12/34 | 148 | 6.8654 | 1.7366 | 2.9567 | 1.053e-14 | 3.368e-14 | 0.0031 | 0.0099 | naive=True; perm=True; 5/5 fam |
| CTD_AllPanel_16Genes | ALL_34 | THRB | nuclear_hypoxia | 11/34 | 182 | 7.9963 | 1.7869 | 1.6810 | 4.224e-12 | 9.656e-12 | 0.0773 | 0.2061 | naive=True; perm=False; 5/5 fam |
| CTD_AllPanel_16Genes | ALL_34 | PFKFB3 | glycolysis_lactate | 2/34 | 88 | 4.4717 | 1.5526 | -1.5920 | 0.0305 | 0.0349 | 0.9819 | 1.0000 | naive=True; perm=False; 2/5 fam |
| CTD_AllPanel_16Genes | ALL_34 | HK2 | glycolysis_lactate | 5/34 | 168 | 7.5721 | 1.7686 | -1.4543 | 0.0002 | 0.0003 | 0.9626 | 1.0000 | naive=True; perm=False; 2/5 fam |
| CTD_AllPanel_16Genes | ALL_34 | LDHA | glycolysis_lactate | 8/34 | 213 | 8.8996 | 1.8166 | -0.4952 | 2.175e-07 | 4.349e-07 | 0.7891 | 1.0000 | naive=True; perm=False; 3/5 fam |
| CTD_AllPanel_16Genes | ALL_34 | SLC16A1 | glycolysis_lactate | 3/34 | 96 | 4.8839 | 1.6398 | -1.1488 | 0.0032 | 0.0043 | 0.9352 | 1.0000 | naive=True; perm=False; 2/5 fam |
| CTD_AllPanel_16Genes | ALL_34 | EP300 | histone_acylation | 3/34 | 136 | 6.4866 | 1.7333 | -2.0115 | 0.0086 | 0.0105 | 0.9917 | 1.0000 | naive=True; perm=False; 3/5 fam; p_dep=3.800e-02 |
| CTD_AllPanel_16Genes | ALL_34 | HDAC1 | histone_acylation | 2/34 | 101 | 5.0732 | 1.6119 | -1.9066 | 0.0393 | 0.0393 | 0.9916 | 1.0000 | naive=True; perm=False; 2/5 fam |
| CTD_AllPanel_16Genes | ALL_34 | HDAC3 | histone_acylation | 4/34 | 64 | 3.4056 | 1.4338 | 0.4146 | 4.379e-05 | 7.785e-05 | 0.4545 | 0.9089 | naive=True; perm=False; 4/5 fam |
| CTD_Family_x_Gene_80 | PFAS | AHR | nuclear_hypoxia | 1/6 | 523 | 3.7268 | 0.9035 | -3.0179 | 0.2554 | 0.3715 | 0.9997 | 1.0000 | naive=False; perm=False; chems=PFOS |
| CTD_Family_x_Gene_80 | PFAS | ARNT | nuclear_hypoxia | 0/6 | 101 | 1.3024 | 0.8799 | -1.4802 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | naive=False; perm=False; chems= |
| CTD_Family_x_Gene_80 | PFAS | HIF1A | nuclear_hypoxia | 2/6 | 438 | 3.4459 | 0.9102 | -1.5885 | 0.0217 | 0.0510 | 0.9851 | 1.0000 | naive=False; perm=False; chems=PFNA,PFOS |
| CTD_Family_x_Gene_80 | PFAS | ESR1 | nuclear_hypoxia | 6/6 | 846 | 4.3526 | 0.8617 | 1.9119 | 2.141e-07 | 2.141e-06 | 0.0785 | 0.5544 | naive=True; perm=False; chems=PFDA,PFHxS,PFNA,PFOA,PFOS,PFUnDA |
| CTD_Family_x_Gene_80 | PFAS | ESR2 | nuclear_hypoxia | 2/6 | 446 | 3.4871 | 0.9323 | -1.5950 | 0.0224 | 0.0513 | 0.9857 | 1.0000 | naive=False; perm=False; chems=PFOA,PFOS |
| CTD_Family_x_Gene_80 | PFAS | AR | nuclear_hypoxia | 1/6 | 706 | 4.1354 | 0.8732 | -3.5907 | 0.3307 | 0.4639 | 0.9999 | 1.0000 | naive=False; perm=False; chems=PFOA |
| CTD_Family_x_Gene_80 | PFAS | PPARG | nuclear_hypoxia | 6/6 | 607 | 3.9330 | 0.8944 | 2.3111 | 2.901e-08 | 3.315e-07 | 0.0299 | 0.2990 | naive=True; perm=False; chems=PFDA,PFHxS,PFNA,PFOA,PFOS,PFUnDA |
| CTD_Family_x_Gene_80 | PFAS | THRA | nuclear_hypoxia | 5/6 | 148 | 1.8008 | 0.9287 | 3.4447 | 2.551e-09 | 6.803e-08 | 0.0008 | 0.0107 | naive=True; perm=True; chems=PFDA,PFNA,PFOA,PFOS,PFUnDA |
| CTD_Family_x_Gene_80 | PFAS | THRB | nuclear_hypoxia | 1/6 | 182 | 2.1122 | 0.9502 | -1.1705 | 0.0960 | 0.1537 | 0.9617 | 1.0000 | naive=False; perm=False; chems=PFOS |
| CTD_Family_x_Gene_80 | PFAS | PFKFB3 | glycolysis_lactate | 0/6 | 88 | 1.1220 | 0.8513 | -1.3180 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | naive=False; perm=False; chems= |
| CTD_Family_x_Gene_80 | PFAS | HK2 | glycolysis_lactate | 0/6 | 168 | 2.0089 | 0.9367 | -2.1446 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | naive=False; perm=False; chems= |
| CTD_Family_x_Gene_80 | PFAS | LDHA | glycolysis_lactate | 3/6 | 213 | 2.3517 | 0.9430 | 0.6875 | 0.0001 | 0.0005 | 0.4420 | 1.0000 | naive=True; perm=False; chems=PFNA,PFOA,PFOS |
| CTD_Family_x_Gene_80 | PFAS | SLC16A1 | glycolysis_lactate | 1/6 | 96 | 1.2545 | 0.8825 | -0.2884 | 0.0517 | 0.1008 | 0.7965 | 1.0000 | naive=False; perm=False; chems=PFNA |
| CTD_Family_x_Gene_80 | PFAS | EP300 | histone_acylation | 0/6 | 136 | 1.7010 | 0.9196 | -1.8498 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | naive=False; perm=False; chems= |
| CTD_Family_x_Gene_80 | PFAS | HDAC1 | histone_acylation | 0/6 | 101 | 1.3053 | 0.8779 | -1.4869 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | naive=False; perm=False; chems= |
| CTD_Family_x_Gene_80 | PFAS | HDAC3 | histone_acylation | 1/6 | 64 | 0.8289 | 0.7785 | 0.2198 | 0.0347 | 0.0712 | 0.6215 | 1.0000 | naive=False; perm=False; chems=PFOA |
| CTD_Family_x_Gene_80 | parabens | AHR | nuclear_hypoxia | 0/2 | 523 | 0.9915 | 0.6134 | -1.6165 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | naive=False; perm=False; chems= |
| CTD_Family_x_Gene_80 | parabens | ARNT | nuclear_hypoxia | 0/2 | 101 | 0.1826 | 0.3955 | -0.4616 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | naive=False; perm=False; chems= |
| CTD_Family_x_Gene_80 | parabens | HIF1A | nuclear_hypoxia | 0/2 | 438 | 0.8878 | 0.6163 | -1.4406 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | naive=False; perm=False; chems= |
| CTD_Family_x_Gene_80 | parabens | ESR1 | nuclear_hypoxia | 2/2 | 846 | 1.3236 | 0.5920 | 1.1425 | 0.0060 | 0.0166 | 0.3895 | 1.0000 | naive=True; perm=False; chems=MePB,PrPB |
| CTD_Family_x_Gene_80 | parabens | ESR2 | nuclear_hypoxia | 2/2 | 446 | 0.9155 | 0.6089 | 1.7811 | 0.0017 | 0.0053 | 0.1468 | 0.7829 | naive=True; perm=False; chems=MePB,PrPB |
| CTD_Family_x_Gene_80 | parabens | AR | nuclear_hypoxia | 2/2 | 706 | 1.2060 | 0.6101 | 1.3015 | 0.0042 | 0.0120 | 0.3104 | 1.0000 | naive=True; perm=False; chems=MePB,PrPB |
| CTD_Family_x_Gene_80 | parabens | PPARG | nuclear_hypoxia | 2/2 | 607 | 1.0944 | 0.6054 | 1.4959 | 0.0031 | 0.0092 | 0.2350 | 1.0000 | naive=True; perm=False; chems=MePB,PrPB |
| CTD_Family_x_Gene_80 | parabens | THRA | nuclear_hypoxia | 1/2 | 148 | 0.3044 | 0.4847 | 1.4351 | 0.0270 | 0.0599 | 0.2929 | 1.0000 | naive=False; perm=False; chems=PrPB |
| CTD_Family_x_Gene_80 | parabens | THRB | nuclear_hypoxia | 1/2 | 182 | 0.3855 | 0.5239 | 1.1729 | 0.0331 | 0.0712 | 0.3668 | 1.0000 | naive=False; perm=False; chems=PrPB |
| CTD_Family_x_Gene_80 | parabens | PFKFB3 | glycolysis_lactate | 0/2 | 88 | 0.1491 | 0.3604 | -0.4137 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | naive=False; perm=False; chems= |
| CTD_Family_x_Gene_80 | parabens | HK2 | glycolysis_lactate | 0/2 | 168 | 0.3464 | 0.5056 | -0.6852 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | naive=False; perm=False; chems= |
| CTD_Family_x_Gene_80 | parabens | LDHA | glycolysis_lactate | 0/2 | 213 | 0.4552 | 0.5459 | -0.8339 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | naive=False; perm=False; chems= |
| CTD_Family_x_Gene_80 | parabens | SLC16A1 | glycolysis_lactate | 0/2 | 96 | 0.1718 | 0.3866 | -0.4443 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | naive=False; perm=False; chems= |
| CTD_Family_x_Gene_80 | parabens | EP300 | histone_acylation | 0/2 | 136 | 0.2763 | 0.4656 | -0.5935 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | naive=False; perm=False; chems= |
| CTD_Family_x_Gene_80 | parabens | HDAC1 | histone_acylation | 0/2 | 101 | 0.1739 | 0.3869 | -0.4495 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | naive=False; perm=False; chems= |
| CTD_Family_x_Gene_80 | parabens | HDAC3 | histone_acylation | 0/2 | 64 | 0.0926 | 0.2926 | -0.3165 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | naive=False; perm=False; chems= |
| CTD_Family_x_Gene_80 | pesticides | AHR | nuclear_hypoxia | 5/10 | 523 | 3.0456 | 1.0751 | 1.8178 | 5.125e-05 | 0.0002 | 0.0846 | 0.5544 | naive=True; perm=False; chems=ACE,ATZ,CPF,GLY,IMI |
| CTD_Family_x_Gene_80 | pesticides | ARNT | nuclear_hypoxia | 1/10 | 101 | 0.7323 | 0.7087 | 0.3777 | 0.0889 | 0.1451 | 0.5929 | 1.0000 | naive=False; perm=False; chems=ATZ |
| CTD_Family_x_Gene_80 | pesticides | HIF1A | nuclear_hypoxia | 1/10 | 438 | 2.6881 | 1.0482 | -1.6104 | 0.3363 | 0.4639 | 0.9910 | 1.0000 | naive=False; perm=False; chems=CPF |
| CTD_Family_x_Gene_80 | pesticides | ESR1 | nuclear_hypoxia | 6/10 | 846 | 4.0734 | 1.1091 | 1.7370 | 3.423e-05 | 0.0002 | 0.0901 | 0.5544 | naive=True; perm=False; chems=3-PBA,ATZ,CPF,GLY,IMI,PERM |
| CTD_Family_x_Gene_80 | pesticides | ESR2 | nuclear_hypoxia | 5/10 | 446 | 2.7345 | 1.0388 | 2.1810 | 2.375e-05 | 0.0001 | 0.0429 | 0.3813 | naive=True; perm=False; chems=ATZ,CPF,GLY,IMI,PERM |
| CTD_Family_x_Gene_80 | pesticides | AR | nuclear_hypoxia | 8/10 | 706 | 3.6700 | 1.1085 | 3.9063 | 1.187e-08 | 1.900e-07 | 0.0005 | 0.0100 | naive=True; perm=True; chems=2,4-D,3-PBA,CPF,DELT,GLY,IMI,PERM,TCPy |
| CTD_Family_x_Gene_80 | pesticides | PPARG | nuclear_hypoxia | 4/10 | 607 | 3.3535 | 1.0829 | 0.5970 | 0.0015 | 0.0051 | 0.4385 | 1.0000 | naive=True; perm=False; chems=ACE,CPF,DELT,PERM |
| CTD_Family_x_Gene_80 | pesticides | THRA | nuclear_hypoxia | 1/10 | 148 | 1.0781 | 0.7933 | -0.0984 | 0.1277 | 0.1892 | 0.7701 | 1.0000 | naive=False; perm=False; chems=ATZ |
| CTD_Family_x_Gene_80 | pesticides | THRB | nuclear_hypoxia | 3/10 | 182 | 1.3243 | 0.8513 | 1.9684 | 0.0005 | 0.0018 | 0.0797 | 0.5544 | naive=True; perm=False; chems=2,4-D,IMI,PERM |
| CTD_Family_x_Gene_80 | pesticides | PFKFB3 | glycolysis_lactate | 1/10 | 88 | 0.6237 | 0.6634 | 0.5672 | 0.0778 | 0.1354 | 0.5275 | 1.0000 | naive=False; perm=False; chems=GLY |
| CTD_Family_x_Gene_80 | pesticides | HK2 | glycolysis_lactate | 0/10 | 168 | 1.2013 | 0.8197 | -1.4655 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | naive=False; perm=False; chems= |
| CTD_Family_x_Gene_80 | pesticides | LDHA | glycolysis_lactate | 0/10 | 213 | 1.5172 | 0.8741 | -1.7357 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | naive=False; perm=False; chems= |
| CTD_Family_x_Gene_80 | pesticides | SLC16A1 | glycolysis_lactate | 0/10 | 96 | 0.6907 | 0.6967 | -0.9913 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | naive=False; perm=False; chems= |
| CTD_Family_x_Gene_80 | pesticides | EP300 | histone_acylation | 1/10 | 136 | 0.9879 | 0.7639 | 0.0158 | 0.1180 | 0.1815 | 0.7344 | 1.0000 | naive=False; perm=False; chems=GLY |
| CTD_Family_x_Gene_80 | pesticides | HDAC1 | histone_acylation | 1/10 | 101 | 0.7288 | 0.6998 | 0.3876 | 0.0889 | 0.1451 | 0.5947 | 1.0000 | naive=False; perm=False; chems=GLY |
| CTD_Family_x_Gene_80 | pesticides | HDAC3 | histone_acylation | 1/10 | 64 | 0.4533 | 0.5860 | 0.9329 | 0.0572 | 0.1039 | 0.4073 | 1.0000 | naive=False; perm=False; chems=GLY |
| CTD_Family_x_Gene_80 | phenols_uv | AHR | nuclear_hypoxia | 3/6 | 523 | 3.9764 | 0.6367 | -1.5334 | 0.0020 | 0.0060 | 0.9855 | 1.0000 | naive=True; perm=False; chems=BPA,BPF,TCS |
| CTD_Family_x_Gene_80 | phenols_uv | ARNT | nuclear_hypoxia | 0/6 | 101 | 2.1945 | 0.9089 | -2.4145 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | naive=False; perm=False; chems= |
| CTD_Family_x_Gene_80 | phenols_uv | HIF1A | nuclear_hypoxia | 2/6 | 438 | 3.8555 | 0.6593 | -2.8145 | 0.0217 | 0.0510 | 0.9991 | 1.0000 | naive=False; perm=False; chems=BP-3,BPA |
| CTD_Family_x_Gene_80 | phenols_uv | ESR1 | nuclear_hypoxia | 5/6 | 846 | 4.2854 | 0.5964 | 1.1981 | 1.558e-05 | 8.311e-05 | 0.3516 | 1.0000 | naive=True; perm=False; chems=BP-3,BPA,BPF,BPS,TCS |
| CTD_Family_x_Gene_80 | phenols_uv | ESR2 | nuclear_hypoxia | 5/6 | 446 | 3.8455 | 0.6453 | 1.7891 | 6.484e-07 | 5.187e-06 | 0.1160 | 0.6628 | naive=True; perm=False; chems=BP-3,BPA,BPF,BPS,TCS |
| CTD_Family_x_Gene_80 | phenols_uv | AR | nuclear_hypoxia | 5/6 | 706 | 4.1683 | 0.5986 | 1.3893 | 6.365e-06 | 3.637e-05 | 0.2695 | 1.0000 | naive=True; perm=False; chems=BP-3,BPA,BPF,BPS,TCS |
| CTD_Family_x_Gene_80 | phenols_uv | PPARG | nuclear_hypoxia | 5/6 | 607 | 4.0611 | 0.6096 | 1.5403 | 3.007e-06 | 1.850e-05 | 0.2062 | 0.9703 | naive=True; perm=False; chems=BP-3,BPA,BPF,BPS,TCS |
| CTD_Family_x_Gene_80 | phenols_uv | THRA | nuclear_hypoxia | 4/6 | 148 | 2.6922 | 0.8902 | 1.4691 | 4.780e-07 | 4.249e-06 | 0.1867 | 0.9334 | naive=True; perm=False; chems=BPA,BPF,BPS,TCS |
| CTD_Family_x_Gene_80 | phenols_uv | THRB | nuclear_hypoxia | 4/6 | 182 | 2.9665 | 0.8649 | 1.1950 | 1.096e-06 | 7.971e-06 | 0.2810 | 1.0000 | naive=True; perm=False; chems=BPA,BPF,BPS,TCS |
| CTD_Family_x_Gene_80 | phenols_uv | PFKFB3 | glycolysis_lactate | 1/6 | 88 | 2.0182 | 0.9109 | -1.1178 | 0.0474 | 0.0949 | 0.9661 | 1.0000 | naive=False; perm=False; chems=BPA |
| CTD_Family_x_Gene_80 | phenols_uv | HK2 | glycolysis_lactate | 3/6 | 168 | 2.8791 | 0.8751 | 0.1381 | 6.937e-05 | 0.0003 | 0.6811 | 1.0000 | naive=True; perm=False; chems=BPA,BPF,BPS |
| CTD_Family_x_Gene_80 | phenols_uv | LDHA | glycolysis_lactate | 3/6 | 213 | 3.1469 | 0.8231 | -0.1785 | 0.0001 | 0.0005 | 0.7967 | 1.0000 | naive=True; perm=False; chems=BPA,BPF,BPS |
| CTD_Family_x_Gene_80 | phenols_uv | SLC16A1 | glycolysis_lactate | 2/6 | 96 | 2.1305 | 0.9101 | -0.1434 | 0.0011 | 0.0039 | 0.7591 | 1.0000 | naive=True; perm=False; chems=BPA,BPS |
| CTD_Family_x_Gene_80 | phenols_uv | EP300 | histone_acylation | 1/6 | 136 | 2.5954 | 0.8971 | -1.7785 | 0.0725 | 0.1289 | 0.9941 | 1.0000 | naive=False; perm=False; chems=BPA |
| CTD_Family_x_Gene_80 | phenols_uv | HDAC1 | histone_acylation | 1/6 | 101 | 2.1921 | 0.9052 | -1.3169 | 0.0543 | 0.1034 | 0.9791 | 1.0000 | naive=False; perm=False; chems=BPA |
| CTD_Family_x_Gene_80 | phenols_uv | HDAC3 | histone_acylation | 1/6 | 64 | 1.6235 | 0.8813 | -0.7075 | 0.0347 | 0.0712 | 0.9143 | 1.0000 | naive=False; perm=False; chems=BPA |
| CTD_Family_x_Gene_80 | phthalates | AHR | nuclear_hypoxia | 8/10 | 523 | 2.8280 | 1.0472 | 4.9389 | 1.096e-09 | 4.383e-08 | 9.999e-05 | 0.0040 | naive=True; perm=True; chems=BBzP,DBP,DEHP,DEP,MBP,MBzP,MEHP,MiBP |
| CTD_Family_x_Gene_80 | phthalates | ARNT | nuclear_hypoxia | 1/10 | 101 | 0.6552 | 0.6900 | 0.4997 | 0.0889 | 0.1451 | 0.5379 | 1.0000 | naive=False; perm=False; chems=BBzP |
| CTD_Family_x_Gene_80 | phthalates | HIF1A | nuclear_hypoxia | 1/10 | 438 | 2.4897 | 1.0027 | -1.4856 | 0.3363 | 0.4639 | 0.9882 | 1.0000 | naive=False; perm=False; chems=MEHP |
| CTD_Family_x_Gene_80 | phthalates | ESR1 | nuclear_hypoxia | 7/10 | 846 | 3.9110 | 1.1983 | 2.5779 | 1.606e-06 | 1.071e-05 | 0.0189 | 0.2160 | naive=True; perm=False; chems=BBzP,DBP,DEHP,DEP,DiBP,MBzP,MEHP |
| CTD_Family_x_Gene_80 | phthalates | ESR2 | nuclear_hypoxia | 7/10 | 446 | 2.5254 | 1.0250 | 4.3656 | 1.967e-08 | 2.623e-07 | 0.0002 | 0.0053 | naive=True; perm=True; chems=BBzP,DBP,DEHP,DEP,DiBP,MBzP,MEHP |
| CTD_Family_x_Gene_80 | phthalates | AR | nuclear_hypoxia | 8/10 | 706 | 3.4937 | 1.1668 | 3.8622 | 1.187e-08 | 1.900e-07 | 0.0007 | 0.0107 | naive=True; perm=True; chems=BBzP,DBP,DEHP,DEP,DiBP,MBP,MBzP,MEHP |
| CTD_Family_x_Gene_80 | phthalates | PPARG | nuclear_hypoxia | 10/10 | 607 | 3.1322 | 1.1106 | 6.1841 | 2.654e-13 | 2.123e-11 | 9.999e-05 | 0.0040 | naive=True; perm=True; chems=BBzP,DBP,DEHP,DEP,DiBP,MBP,MBzP,MEHP,MEP,MiBP |
| CTD_Family_x_Gene_80 | phthalates | THRA | nuclear_hypoxia | 1/10 | 148 | 0.9899 | 0.7770 | 0.0130 | 0.1277 | 0.1892 | 0.7217 | 1.0000 | naive=False; perm=False; chems=DEHP |
| CTD_Family_x_Gene_80 | phthalates | THRB | nuclear_hypoxia | 2/10 | 182 | 1.2078 | 0.8249 | 0.9604 | 0.0114 | 0.0294 | 0.3423 | 1.0000 | naive=True; perm=False; chems=DEHP,DiBP |
| CTD_Family_x_Gene_80 | phthalates | PFKFB3 | glycolysis_lactate | 0/10 | 88 | 0.5587 | 0.6502 | -0.8593 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | naive=False; perm=False; chems= |
| CTD_Family_x_Gene_80 | phthalates | HK2 | glycolysis_lactate | 2/10 | 168 | 1.1364 | 0.8183 | 1.0554 | 0.0098 | 0.0261 | 0.3065 | 1.0000 | naive=True; perm=False; chems=DBP,DEHP |
| CTD_Family_x_Gene_80 | phthalates | LDHA | glycolysis_lactate | 2/10 | 213 | 1.4286 | 0.8549 | 0.6684 | 0.0154 | 0.0385 | 0.4534 | 1.0000 | naive=True; perm=False; chems=DEHP,MEHP |
| CTD_Family_x_Gene_80 | phthalates | SLC16A1 | glycolysis_lactate | 0/10 | 96 | 0.6364 | 0.6847 | -0.9295 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | naive=False; perm=False; chems= |
| CTD_Family_x_Gene_80 | phthalates | EP300 | histone_acylation | 1/10 | 136 | 0.9260 | 0.7805 | 0.0948 | 0.1180 | 0.1815 | 0.6835 | 1.0000 | naive=False; perm=False; chems=MEHP |
| CTD_Family_x_Gene_80 | phthalates | HDAC1 | histone_acylation | 0/10 | 101 | 0.6731 | 0.6918 | -0.9729 | 1.0000 | 1.0000 | 1.0000 | 1.0000 | naive=False; perm=False; chems= |
| CTD_Family_x_Gene_80 | phthalates | HDAC3 | histone_acylation | 1/10 | 64 | 0.4073 | 0.5771 | 1.0271 | 0.0572 | 0.1039 | 0.3629 | 1.0000 | naive=False; perm=False; chems=MEHP |
| GEO_GSE144775_Design | PFOA_PFOS | 10_genes_x_8_conds | TempO-Seq_3D_liver | D1,D4,D10,D14 | PFOA:100/100/50/20; PFOS:20 uM | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | 8.504e-11 | 6.803e-09 | NOT_AVAILABLE | 0.1337-0.7846 | n_samples=607 (treated=3-4 vs pooled_DMSO=31-33); welch_sig=9/80; spearman_sig=2/80; overlap=0/9; plate_batch_in_SOFT=False |
| GEO_GSE144775_Sig | PFOA | ESR2 | nuclear_hypoxia | D1 | 100.00 | -0.3927 | 0.0781 | NOT_AVAILABLE | 0.0040 | 0.0459 | 0.5394 | 0.7846 | welch_sig=True; spearman_sig=False; n=3v32 |
| GEO_GSE144775_Sig | PFOA | HIF1A | nuclear_hypoxia | D4 | 100.00 | 0.7928 | 0.1068 | NOT_AVAILABLE | 0.0003 | 0.0108 | 0.4047 | 0.7066 | welch_sig=True; spearman_sig=False; n=3v32 |
| GEO_GSE144775_Sig | PFOS | ARNT | nuclear_hypoxia | D4 | 20.00 | 0.3825 | 0.4472 | NOT_AVAILABLE | 0.0530 | 0.1747 | 0.0004 | 0.0173 | welch_sig=False; spearman_sig=True; n=4v32 |
| GEO_GSE144775_Sig | PFOS | LDHA | glycolysis_lactate | D4 | 20.00 | -0.2811 | -0.4628 | NOT_AVAILABLE | 0.0475 | 0.1651 | 0.0003 | 0.0173 | welch_sig=False; spearman_sig=True; n=4v32 |
| GEO_GSE144775_Sig | PFOS | PPARG | nuclear_hypoxia | D4 | 20.00 | 0.2889 | 0.2181 | NOT_AVAILABLE | 0.0055 | 0.0486 | 0.1000 | 0.3479 | welch_sig=True; spearman_sig=False; n=4v32 |
| GEO_GSE144775_Sig | PFOA | EP300 | histone_acylation | D10 | 50.00 | 0.4289 | 0.1107 | NOT_AVAILABLE | 0.0008 | 0.0132 | 0.3876 | 0.7066 | welch_sig=True; spearman_sig=False; n=4v33 |
| GEO_GSE144775_Sig | PFOA | LDHA | glycolysis_lactate | D10 | 50.00 | -0.7081 | -0.2253 | NOT_AVAILABLE | 0.0047 | 0.0469 | 0.0759 | 0.2924 | welch_sig=True; spearman_sig=False; n=4v33 |
| GEO_GSE144775_Sig | PFOA | PPARG | nuclear_hypoxia | D10 | 50.00 | 0.7357 | 0.2319 | NOT_AVAILABLE | 0.0005 | 0.0108 | 0.0674 | 0.2858 | welch_sig=True; spearman_sig=False; n=4v33 |
| GEO_GSE144775_Sig | PFOA | THRB | nuclear_hypoxia | D10 | 50.00 | 0.8680 | 0.2363 | NOT_AVAILABLE | 8.504e-11 | 6.803e-09 | 0.0623 | 0.2858 | welch_sig=True; spearman_sig=False; n=4v33 |
| GEO_GSE144775_Sig | PFOS | ESR2 | nuclear_hypoxia | D14 | 20.00 | -0.8169 | -0.1578 | NOT_AVAILABLE | 0.0004 | 0.0108 | 0.2545 | 0.5657 | welch_sig=True; spearman_sig=False; n=4v31 |
| GEO_GSE144775_Sig | PFOS | PPARG | nuclear_hypoxia | D14 | 20.00 | 0.8890 | 0.3407 | NOT_AVAILABLE | 0.0013 | 0.0167 | 0.0117 | 0.1337 | welch_sig=True; spearman_sig=False; n=4v31 |
| Epistemic_Boundary | H3K18la_contract | [C] Canonical / Established | glycolytic_epigenetic | measured_nhanes=False | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | Selective nuclear/stress receptor bioactivity of PFAS, phenols, phthalates, and pesticides in ToxCast/Tox21 (Z >= 3); transcriptional induction of PFKFB3/LDHA by hypoxia or inflammatory signaling; general lactate/p300-dependent histone H3K18 lactylation mechanism (Zhang et al. 2019). |
| Epistemic_Boundary | H3K18la_contract | [R] Reasonable / Convergent Computational | glycolytic_epigenetic | measured_nhanes=False | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | No degree-controlled toxicogenomic support for the 7 glycolytic/epigenetic genes (PFKFB3, HK2, LDHA, SLC16A1, EP300, HDAC1, HDAC3): 0/7 survive CTD TaxID:9606 Curveball permutation (10,000 perms, ESS=3660.2, BH-FDR q<0.05; PFKFB3 z=-1.59, q=1.0000); 5/7 (PFKFB3, HK2, SLC16A1, HDAC1, HDAC3) are unprobed in GSE144775 and 0/9 top-dose Welch FDR<0.05 hits show a monotonic Spearman dose trend (q range 0.1337-0.7846); GSE284321 and GSE274318 are metadata/coverage-only audits (no DE re-analysis). Degree-controlled CTD convergence is confined to 5/16 nuclear receptors (ESR1, ESR2, AR, PPARG, THRA). |
| Epistemic_Boundary | H3K18la_contract | [P] Falsifiable Proposal / Hypothesis Only | glycolytic_epigenetic | measured_nhanes=False | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | NOT_AVAILABLE | Hypothesis that chronic co-exposure to environmental chemical mixtures promotes pro-inflammatory metabolic-epigenetic memory mediated by H3K18la deposition. |
