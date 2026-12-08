# Table S3. US EPA ToxCast/Tox21 invitrodb v4.3 Bioactivity, Cytotoxicity-Burst Filtering (Z >= 3.0), Per-Axis and Per-Chemical Summaries, and NTP ICE v4.2 Concordance

*Source: results/exp2_toxcast_ctd_convergence.json (invitrodb v4.3, Judson et al. 2016 Z-score filter).*

| section | id_or_axis | name_or_label | family_or_genes | casrn_or_assays | n_tested | n_active_raw_hitc90 | n_selective_z3 | n_burst_removed | pct_burst_removed | min_selective_ac50_um | cytotox_lb_or_median_ac50_um | converging_details |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Global_Summary | ALL_AXES | ToxCast invitrodb v4.3 receptor panel | 9_axes_31_tested_of_34 | 150_aeids (global_MAD=0.1752) | 2342 | 532 | 301 | 231 | 43.42 | NOT_AVAILABLE | NOT_AVAILABLE | canonical: 212->120 (92 burst); hitc>=0.50: 603 |
| ICE_v42_Concordance | CROSS_VERSION | NTP/NICEATM ICE invitroDB v4.2 overlap | 34_panel_chemicals | records=133680 | 1748 | 468 | 449 | NOT_AVAILABLE | agree=98.91% | kappa=0.9719 | rho=0.9782 | r=0.9816; MAD=0.0000; n_AC50=449; TP=449,FP=19,FN=0,TN=1280 |
| By_Receptor_Axis | ESR1 | Estrogen receptor alpha (ER-alpha) | ESR1 | 39 (5 canonical) | 662 | 186 | 120 | 66 | 35.48 | 0.1600 | 12.8170 | 5/5 families (PFAS,parabens,pesticides,phenols_uv,phthalates); 18 chems |
| By_Receptor_Axis | ESR2 | Estrogen receptor beta (ER-beta) | ESR2 | 12 (1 canonical) | 234 | 57 | 37 | 20 | 35.09 | 0.2673 | 17.2016 | 5/5 families (PFAS,parabens,pesticides,phenols_uv,phthalates); 11 chems |
| By_Receptor_Axis | AR | Androgen receptor (AR) | AR | 33 (5 canonical) | 620 | 69 | 28 | 41 | 59.42 | 0.4393 | 25.7520 | 5/5 families (PFAS,parabens,pesticides,phenols_uv,phthalates); 13 chems |
| By_Receptor_Axis | PPARG | Peroxisome proliferator-activated receptor gamma (PPAR-gamma) | PPARG | 21 (3 canonical) | 269 | 88 | 46 | 42 | 47.73 | 2.9446 | 36.6723 | 5/5 families (PFAS,parabens,pesticides,phenols_uv,phthalates); 13 chems |
| By_Receptor_Axis | PPARA | Peroxisome proliferator-activated receptor alpha (PPAR-alpha) | PPARA | 7 (2 canonical) | 82 | 26 | 13 | 13 | 50.00 | 0.1048 | 38.8023 | 4/5 families (PFAS,parabens,pesticides,phenols_uv); 9 chems |
| By_Receptor_Axis | PXR_CAR | Pregnane X and constitutive androstane receptors (PXR/CAR) | NR1I2,NR1I3 | 14 (6 canonical) | 276 | 90 | 53 | 37 | 41.11 | 0.1664 | 26.6879 | 5/5 families (PFAS,parabens,pesticides,phenols_uv,phthalates); 20 chems |
| By_Receptor_Axis | NFE2L2 | NRF2 / antioxidant response element (ARE) | NFE2L2 | 3 (2 canonical) | 85 | 29 | 14 | 15 | 51.72 | 5.9708 | 48.9785 | 5/5 families (PFAS,parabens,pesticides,phenols_uv,phthalates); 11 chems |
| By_Receptor_Axis | AHR | Aryl hydrocarbon receptor (AhR) | AHR | 2 (2 canonical) | 61 | 9 | 6 | 3 | 33.33 | 2.3500 | 13.2323 | 3/5 families (parabens,pesticides,phenols_uv); 5 chems |
| By_Receptor_Axis | THR | Thyroid hormone receptors alpha/beta (TR-alpha/TR-beta) | THRA,THRB | 12 (3 canonical) | 182 | 19 | 7 | 12 | 63.16 | 0.1108 | 7.0553 | 4/5 families (parabens,pesticides,phenols_uv,phthalates); 4 chems |
| By_Chemical | PFOA | Perfluorooctanoic acid | PFAS | 335-67-1 / DTXSID8031865 | 98 | 23 | 23 | 0 | 0.00 | 11.3856 | 1000.0000 | 6 axes: ESR1,ESR2,NFE2L2,PPARA,PPARG,PXR_CAR |
| By_Chemical | PFOS | Perfluorooctanesulfonic acid | PFAS | 1763-23-1 / DTXSID3031864 | 108 | 32 | 1 | 31 | 96.88 | 5.8122 | 10.3635 | 1 axes: AR |
| By_Chemical | PFNA | Perfluorononanoic acid | PFAS | 375-95-1 / DTXSID8031863 | 69 | 18 | 1 | 17 | 94.44 | 7.8834 | 14.7506 | 1 axes: AR |
| By_Chemical | PFHxS | Perfluorohexanesulfonic acid | PFAS | 355-46-4 / DTXSID7040150 | 14 | 7 | 7 | 0 | 0.00 | 41.6471 | 1000.0000 | 5 axes: ESR1,NFE2L2,PPARA,PPARG,PXR_CAR |
| By_Chemical | PFDA | Perfluorodecanoic acid | PFAS | 335-76-2 / DTXSID3031860 | 70 | 13 | 3 | 10 | 76.92 | 8.2058 | 13.5666 | 3 axes: AR,ESR1,PPARG |
| By_Chemical | PFUnDA | Perfluoroundecanoic acid | PFAS | 2058-94-8 / DTXSID8047553 | 64 | 9 | 2 | 7 | 77.78 | 1.6062 | 6.4160 | 2 axes: ESR1,PPARG |
| By_Chemical | BPA | Bisphenol A | phenols_uv | 80-05-7 / DTXSID7020182 | 108 | 60 | 39 | 21 | 35.00 | 0.1048 | 12.3503 | 5 axes: AR,ESR1,ESR2,PPARA,PXR_CAR |
| By_Chemical | BPS | Bisphenol S | phenols_uv | 80-09-1 / DTXSID3022409 | 81 | 34 | 34 | 0 | 0.00 | 1.0570 | 1000.0000 | 5 axes: AR,ESR1,ESR2,PPARG,PXR_CAR |
| By_Chemical | BPF | Bisphenol F | phenols_uv | 620-92-8 / DTXSID9022445 | 37 | 16 | 16 | 0 | 0.00 | 0.7744 | 1000.0000 | 7 axes: AR,ESR1,ESR2,NFE2L2,PPARA,PPARG,PXR_CAR |
| By_Chemical | BP-3 | Benzophenone-3 | phenols_uv | 131-57-7 / DTXSID3022405 | 79 | 32 | 32 | 0 | 0.00 | 5.6936 | 1000.0000 | 8 axes: AHR,AR,ESR1,ESR2,NFE2L2,PPARA,PPARG,PXR_CAR |
| By_Chemical | TCS | Triclosan | phenols_uv | 3380-34-5 / DTXSID5032498 | 107 | 45 | 23 | 22 | 48.89 | 2.9841 | 11.6511 | 8 axes: AHR,AR,ESR1,NFE2L2,PPARA,PPARG,PXR_CAR,THR |
| By_Chemical | 2,5-DCP | 2,5-Dichlorophenol | phenols_uv | 583-78-8 / DTXSID7025003 | 63 | 1 | 1 | 0 | 0.00 | 27.6380 | 1000.0000 | 1 axes: PXR_CAR |
| By_Chemical | MePB | Methylparaben | parabens | 99-76-3 / DTXSID4022529 | 65 | 8 | 8 | 0 | 0.00 | 22.6823 | 1000.0000 | 5 axes: AHR,AR,ESR1,ESR2,NFE2L2 |
| By_Chemical | PrPB | Propylparaben | parabens | 94-13-3 / DTXSID4022527 | 85 | 34 | 34 | 0 | 0.00 | 2.6958 | 1000.0000 | 8 axes: AR,ESR1,ESR2,NFE2L2,PPARA,PPARG,PXR_CAR,THR |
| By_Chemical | DEHP | Di(2-ethylhexyl) phthalate | phthalates | 117-81-7 / DTXSID5020607 | 107 | 17 | 2 | 15 | 88.24 | 0.2198 | 3.3156 | 1 axes: PXR_CAR |
| By_Chemical | MEHP | Mono(2-ethylhexyl) phthalate | phthalates | 4376-20-9 / DTXSID2025680 | 104 | 25 | 25 | 0 | 0.00 | 3.8102 | 1000.0000 | 6 axes: AR,ESR1,ESR2,NFE2L2,PPARG,PXR_CAR |
| By_Chemical | DBP | Dibutyl phthalate | phthalates | 84-74-2 / DTXSID2021781 | 109 | 33 | 2 | 31 | 93.94 | 0.1108 | 6.8135 | 2 axes: AR,THR |
| By_Chemical | MBP | Monobutyl phthalate | phthalates | 131-70-4 / DTXSID4040002 | 70 | 1 | 1 | 0 | 0.00 | 46.5568 | 1000.0000 | 1 axes: ESR1 |
| By_Chemical | BBzP | Benzyl butyl phthalate | phthalates | 85-68-7 / DTXSID3020205 | 107 | 32 | 1 | 31 | 96.88 | 3.8113 | 5.0601 | 1 axes: PXR_CAR |
| By_Chemical | MBzP | Monobenzyl phthalate | phthalates | 2528-16-7 / DTXSID9043938 | 64 | 1 | 1 | 0 | 0.00 | 45.6706 | 1000.0000 | 1 axes: PXR_CAR |
| By_Chemical | DEP | Diethyl phthalate | phthalates | 84-66-2 / DTXSID7021780 | 67 | 3 | 3 | 0 | 0.00 | 9.9213 | 1000.0000 | 2 axes: ESR1,ESR2 |
| By_Chemical | MEP | Monoethyl phthalate | phthalates | 2306-33-4 / DTXSID3052696 | 0 | 0 | 0 | 0 | 0.00 | NOT_AVAILABLE | 1000.0000 | 0 axes: none |
| By_Chemical | DiBP | Diisobutyl phthalate | phthalates | 84-69-5 / DTXSID9022522 | 68 | 14 | 3 | 11 | 78.57 | 13.0011 | 18.8455 | 2 axes: ESR1,ESR2 |
| By_Chemical | MiBP | Monoisobutyl phthalate | phthalates | 30833-53-5 / DTXSID5052701 | 0 | 0 | 0 | 0 | 0.00 | NOT_AVAILABLE | NOT_AVAILABLE | 0 axes: none |
| By_Chemical | CPF | Chlorpyrifos | pesticides | 2921-88-2 / DTXSID4020458 | 67 | 22 | 4 | 18 | 81.82 | 2.3500 | 14.6841 | 2 axes: AHR,PXR_CAR |
| By_Chemical | TCPy | 3,5,6-Trichloro-2-pyridinol | pesticides | 6515-38-4 / DTXSID7038317 | 36 | 10 | 10 | 0 | 0.00 | 13.7916 | 1000.0000 | 7 axes: AHR,ESR1,NFE2L2,PPARA,PPARG,PXR_CAR,THR |
| By_Chemical | 2,4-D | 2,4-Dichlorophenoxyacetic acid | pesticides | 94-75-7 / DTXSID0020442 | 68 | 0 | 0 | 0 | 0.00 | NOT_AVAILABLE | 1000.0000 | 0 axes: none |
| By_Chemical | PERM | Permethrin | pesticides | 52645-53-1 / DTXSID8022292 | 104 | 21 | 7 | 14 | 66.67 | 1.7293 | 9.1770 | 3 axes: ESR1,NFE2L2,PXR_CAR |
| By_Chemical | DELT | Deltamethrin | pesticides | 52918-63-5 / DTXSID8020381 | 57 | 8 | 5 | 3 | 37.50 | 0.1664 | 12.6333 | 2 axes: PPARG,PXR_CAR |
| By_Chemical | 3-PBA | 3-Phenoxybenzoic acid | pesticides | 3739-38-6 / DTXSID1038321 | 64 | 2 | 2 | 0 | 0.00 | 48.3189 | 1000.0000 | 2 axes: PPARA,PPARG |
| By_Chemical | GLY | Glyphosate | pesticides | 1071-83-6 / DTXSID1024122 | 0 | 0 | 0 | 0 | 0.00 | NOT_AVAILABLE | 1000.0000 | 0 axes: none |
| By_Chemical | IMI | Imidacloprid | pesticides | 138261-41-3 / DTXSID5032442 | 68 | 3 | 3 | 0 | 0.00 | 18.8908 | 1000.0000 | 2 axes: NFE2L2,PXR_CAR |
| By_Chemical | ACE | Acetamiprid | pesticides | 135410-20-7 / DTXSID0034300 | 60 | 1 | 1 | 0 | 0.00 | 64.8611 | 1000.0000 | 1 axes: PXR_CAR |
| By_Chemical | ATZ | Atrazine | pesticides | 1912-24-9 / DTXSID9020112 | 74 | 7 | 7 | 0 | 0.00 | 1.3496 | 1000.0000 | 4 axes: AR,ESR1,ESR2,PXR_CAR |
