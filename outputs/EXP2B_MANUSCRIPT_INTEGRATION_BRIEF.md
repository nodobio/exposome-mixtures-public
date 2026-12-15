# EXP-2B manuscript integration brief (`v0.3.0`)

> **Status:** post-hoc *exploratory* structural extension (`EXP-2B`); not preregistered; not covered by `PREREGISTRATION_LOCK.sha256`. `v0.2.0` (EXP-1, EXP-2, EXP-3, lock, manifest) is unmodified (re-hashed at run time).
>
> **Licences:** code **MIT**; every number, table and figure below is derived from AlphaFold Kinome (EMBL-EBI / Google DeepMind) and is **CC BY-NC 4.0, non-commercial research use only** (<https://alphafold.ebi.ac.uk/terms>). UniProt CC BY 4.0; GTEx open-access summaries.
>
> **Scope:** AlphaFold Kinome covers the **372 human Ser/Thr kinases only; tyrosine kinases and pTyr are not covered and no tyrosine signalling is inferred.** `Site trust = Very Low` sites are counted in the audit but abstained from every kinase map.

Seed `20261208` · AFK retrieved `2026-12-15T18:11:10.525844Z` · GTEx `gtex_v10` · ETD@10 tier cut-offs from the data: `{"high": 2.25, "low": 1.25, "medium": 1.75, "very high": 2.75}`.

## 1. Exact numbers

### 1.1 Panel and catalogue

* UniProtKB/Swiss-Prot (human, reviewed) accessions verified: **16/16**; Group A = CTD survivors confirmed from the frozen EXP-2 JSON: **True**.
* AFK-catalogued Ser/Thr sites on the 16 proteins: **258** (A **48**, B **59**, C **151**; range 1-67 per gene). All site residues re-verified as Ser/Thr against the UniProt sequence (**258/258**).

| Gene | Grp | UniProt | Length | Sites | Very Low | Low+Med | High | Very High | Very Low frac | High/VH frac | High/VH per 100 aa |
|---|---|---|---|---|---|---|---|---|---|---|---|
| PPARG | A | P37231 | 505 | 7 | 0 | 5 | 2 | 0 | 0.000 | 0.286 | 0.396 |
| ESR1 | A | P03372 | 595 | 13 | 0 | 6 | 5 | 2 | 0.000 | 0.538 | 1.176 |
| ESR2 | A | Q92731 | 530 | 1 | 0 | 1 | 0 | 0 | 0.000 | 0.000 | 0.000 |
| AR | A | P10275 | 920 | 23 | 4 | 15 | 2 | 2 | 0.174 | 0.174 | 0.435 |
| THRA | A | P10827 | 490 | 4 | 0 | 4 | 0 | 0 | 0.000 | 0.000 | 0.000 |
| THRB | B | P10828 | 461 | 1 | 1 | 0 | 0 | 0 | 1.000 | 0.000 | 0.000 |
| AHR | B | P35869 | 848 | 20 | 3 | 12 | 3 | 2 | 0.150 | 0.250 | 0.590 |
| ARNT | B | P27540 | 789 | 16 | 5 | 6 | 5 | 0 | 0.312 | 0.312 | 0.634 |
| HIF1A | B | Q16665 | 826 | 22 | 6 | 11 | 5 | 0 | 0.273 | 0.227 | 0.605 |
| PFKFB3 | C | Q16875 | 520 | 15 | 5 | 7 | 2 | 1 | 0.333 | 0.200 | 0.577 |
| HK2 | C | P52789 | 917 | 14 | 3 | 5 | 4 | 2 | 0.214 | 0.429 | 0.654 |
| LDHA | C | P00338 | 332 | 24 | 7 | 12 | 1 | 4 | 0.292 | 0.208 | 1.506 |
| SLC16A1 | C | P53985 | 500 | 9 | 0 | 4 | 3 | 2 | 0.000 | 0.556 | 1.000 |
| EP300 | C | Q09472 | 2414 | 67 | 10 | 46 | 9 | 2 | 0.149 | 0.164 | 0.456 |
| HDAC1 | C | Q13547 | 482 | 17 | 4 | 7 | 2 | 4 | 0.235 | 0.353 | 1.245 |
| HDAC3 | C | O15379 | 428 | 5 | 1 | 1 | 1 | 2 | 0.200 | 0.600 | 0.701 |

| Group | Genes | Sites | Very Low (abstention) | Low+Medium | High+Very High | Pooled Very Low | Pooled High/VH | Median High/VH per 100 aa |
|---|---|---|---|---|---|---|---|---|
| A | 5 | 48 | 4 | 31 | 13 | 8.3% | 27.1% | 0.396 |
| B | 4 | 59 | 15 | 29 | 15 | 25.4% | 25.4% | 0.597 |
| C | 7 | 151 | 30 | 82 | 39 | 19.9% | 25.8% | 0.701 |
| B+C | 11 | 210 | 45 | 111 | 54 | 21.4% | 25.7% | 0.634 |
| ALL | 16 | 258 | 49 | 142 | 67 | 19.0% | 26.0% | 0.597 |

Genes with **zero** High/Very High sites: ESR2, THRA, THRB.

### 1.2 Phosphoproteomic-artefact audit, Group A vs Groups B+C

Abstention audit: **49** Very Low sites (19.0% of 258; A 4, B 15, C 30); candidate kinases stored for them: **0**; Very Low sites present in any kinase edge: **0**.

| Test (primary BH family, m = 5) | Metric | p | BH q |
|---|---|---|---|
| MWU_hvh_density_per_100aa | High/Very High sites per 100 aa (gene-level) | 0.088 | 0.147 |
| MWU_frac_high_very_high | fraction of catalogued sites High/Very High (gene-level) | 0.306 | 0.383 |
| MWU_frac_very_low | fraction of catalogued sites Very Low = abstention rate (gene-level) | 0.011 | 0.057 |
| Fisher_pooled_high_very_high | site-level pooled High/Very High vs rest | 0.856 | 0.856 |
| Fisher_pooled_very_low | site-level pooled Very Low (abstention) vs rest | 0.041 | 0.102 |

Exact label/gene-permutation sensitivity family (m = 5; 4,368 relabelings each; accounts for site clustering within genes):

| Test | p | BH q |
|---|---|---|
| ExactGenePerm_pooled_frac_high_very_high | 0.973 | 0.973 |
| ExactGenePerm_pooled_frac_very_low | 0.017 | 0.043 |
| ExactLabelPerm_MWU_hvh_density_per_100aa | 0.089 | 0.148 |
| ExactLabelPerm_MWU_frac_high_very_high | 0.318 | 0.397 |
| ExactLabelPerm_MWU_frac_very_low | 0.008 | 0.040 |

Very Low rate: A **4/48** (8.3%) vs B+C **45/210** (21.4%); Haldane OR 0.37 (95% CI 0.13-1.02).

### 1.3 Convergence map (Site trust ≥ High; kinase rank ≤ 5 per site; Very Low excluded by construction)

| Graph | Edges | Distinct kinases | Kinases on ≥2 A genes | on ≥3 A genes | on all 5 | Tested (degree ≥2) | Naive q<0.05 | Curveball q<0.05 | Omnibus p |
|---|---|---|---|---|---|---|---|---|---|
| All trusted edges | 335 | 98 | 11 | 1 | 0 | 57 | 0 | 0 | 0.511 |
| + tissue co-expression | 296 | 86 | 11 | 1 | 0 | 50 | 0 | 0 | 0.556 |

Group A genes without any trusted edge: **ESR2, THRA**. Mean gene degree (kinase neighbours) A vs B+C: **9.4 vs 17.3** (all edges), **9.0 vs 15.0** (tissue-filtered). Curveball: 10,000 degree-preserving permutations, burn-in 1000 sweeps, ESS(omnibus) 10000.0, degree drift 0.

Top convergent kinases (tissue-filtered graph):

| Kinase | A genes | B genes | C genes | Naive q | Curveball q | Curveball z |
|---|---|---|---|---|---|---|
| MAPK8 | 3 (PPARG, ESR1, AR) | 2 | 2 | 1.000 | 0.991 | 1.85 |
| AKT1 | 2 (ESR1, AR) | 1 | 2 | 1.000 | 0.991 | 1.19 |
| AKT2 | 2 (ESR1, AR) | 1 | 2 | 1.000 | 0.991 | 1.18 |
| IKBKB | 2 (PPARG, ESR1) | 2 | 1 | 1.000 | 0.991 | 1.19 |
| MAPK3 | 2 (PPARG, ESR1) | 0 | 2 | 1.000 | 0.991 | 1.58 |
| MAPK13 | 2 (ESR1, AR) | 0 | 2 | 1.000 | 0.991 | 1.57 |
| AKT3 | 2 (ESR1, AR) | 1 | 1 | 1.000 | 0.991 | 1.62 |
| MAPK1 | 2 (PPARG, ESR1) | 0 | 2 | 1.000 | 0.991 | 1.56 |
| MAPK14 | 2 (PPARG, AR) | 1 | 1 | 1.000 | 0.991 | 1.60 |
| MAPK9 | 2 (ESR1, AR) | 0 | 1 | 1.000 | 0.991 | 2.10 |

Named hub kinases from the task (all-edge graph): 

| Kinase | In trusted map | A genes contacted | Degree (genes) | Naive q | Curveball q |
|---|---|---|---|---|---|
| MAPK1 | yes | 2 (PPARG, ESR1) | 4 | 1.000 | 0.991 |
| PRKAA1 | yes | 0 (-) | 3 | 1.000 | 1.000 |
| GSK3B | yes | 1 (ESR1) | 2 | 1.000 | 0.991 |
| AKT1 | yes | 2 (ESR1, AR) | 5 | 1.000 | 0.991 |
| CDK2 | yes | 1 (AR) | 2 | 1.000 | 0.991 |
| CDK5 | yes | 1 (AR) | 2 | 1.000 | 0.991 |
| CSNK2A1 | yes | 0 (-) | 8 | 1.000 | 1.000 |

Sensitivity variants (tissue-filtered graph, 10,000 permutations each):

| Variant | Edges after filter | Kinases on ≥2 A | ≥3 A | Tested | Naive q<0.05 | Curveball q<0.05 |
|---|---|---|---|---|---|---|
| top3_kinases_per_site | 173 | 6 | 0 | 33 | 0 | 0 |
| min_prob_0.20 | 287 | 11 | 1 | 49 | 0 | 0 |
| site_trust_ge_medium | 590 | 21 | 6 | 75 | 0 | 0 |
| tissue_tpm_0.5 | 300 | 11 | 1 | 51 | 0 | 0 |
| tissue_tpm_5 | 232 | 2 | 0 | 41 | 0 | 0 |

### 1.4 Canonical regulatory sites named in the task (UniProt canonical numbering)

| Gene | Task site (literature numbering) | Residue at that UniProt position | In AFK catalogue | Site trust | ETD@10 | Top-3 kinases (P) | Note |
|---|---|---|---|---|---|---|---|
| ESR1 | S118 | S | yes | high | 2.3 | MAPK8 0.32, MAPK10 0.27, MAPK1 0.27 |  |
| ESR1 | S167 | S | yes | very high | 3.53 | AKT2 0.45, AKT1 0.45, RPS6KA5 0.44 |  |
| PPARG | S112 | S | yes | high | 2.38 | MAPK3 0.34, MAPK1 0.32, MAPK14 0.30 |  |
| PPARG | S273 | S | yes | medium | 2.02 | CDK5 0.30, PAK7 0.28, PAK4 0.27 | below High: excluded from the trusted map |
| AR | S81 | E | no | - | - | - | context `QQQQQETSPRQ`; nearest AFK-catalogued Ser/Thr: S83 (+2, medium) (UniProt P10275 (920 aa) annotates Ser-83, not Ser-81, as phosphoserine 'by CDK9' (PubMed 20980437): +2 offset vs literature numbering) |
| AR | S213 | E | no | - | - | - | context `SGRAREASGAP`; nearest AFK-catalogued Ser/Thr: S215 (+2, high) (possible numbering offset [P]; verify against UniProt/literature before any claim) |

### 1.5 Tissue plausibility (GTEx median TPM, liver / adipose / thyroid)

Rule: kinase and substrate both ≥ 1 TPM in ≥ 1 target tissue. Edges kept **296/335** (dropped 39); GTEx-unresolved symbols treated as not plausible: ADRBK1, ADRBK2, PAK7. Substrates below 1 TPM in all four GTEx tissue columns: ESR2.

## 2. Draft text for the manuscript (Drive)

### 2.1 Materials and methods (new subsection: *Post-hoc structural kinase-substrate stress test, EXP-2B*)

After the preregistered analyses were sealed (`v0.2.0`), we added a post-hoc, exploratory structural extension (EXP-2B; release `v0.3.0`). For the 16 EXP-2 panel genes (Group A, five CTD survivors; Group B, four non-survivor or depleted nuclear/stress receptors; Group C, seven glycolytic/chromatin candidates) we verified the canonical UniProtKB/Swiss-Prot accession (16/16) and retrieved every Ser/Thr phosphosite catalogued in AlphaFold Kinome (AFK; human panel of 372 Ser/Thr kinases) together with its site-trust tier (`ETD@10` tiers as published by the resource: High ≥ 2.25, Very High ≥ 2.75), `ETD@10` and the top-10 kinase probabilities P(k, s). Sites with Very Low trust were abstained from: they were counted as possible mass-spectrometry localisation artefacts but never used in kinase maps. Group A was compared with Groups B+C on High/Very High site density per 100 residues and on the High/Very High and Very Low fractions using two-sided Mann-Whitney U tests (gene level) and Fisher exact tests (pooled sites), Benjamini-Hochberg-adjusted across the five-test family; exact gene-label permutation (4,368 relabelings) served as a clustering-aware sensitivity analysis. A kinase-substrate edge was defined as a kinase ranked ≤ 5 on a High/Very High site (an operational, not resource-defined, cut-off), optionally restricted to pairs co-expressed (GTEx v10 median TPM ≥ 1) in liver, adipose tissue or thyroid. To avoid the hub bias audited in CTD, per-kinase enrichment on Group A (naive one-sided hypergeometric) was contrasted with 10,000 degree-preserving Curveball permutations that fix every kinase and every gene degree, with BH-FDR over kinases contacting ≥ 2 genes. All steps are deterministic (seed 20261208).

### 2.2 Results (new subsection)

AFK catalogued 258 Ser/Thr sites on the 16 proteins (Group A 48, B 59, C 151); 49 (19.0%) were Very Low and 67 (26.0%) High or Very High. The High/Very High fraction was similar in Group A (27.1%) and Groups B+C (25.7%; Fisher q = 0.856), as was gene-level High/Very High density (median 0.40 vs 0.63 per 100 residues; MWU q = 0.147). The abstention rate was lower in Group A (8.3%) than in Groups B+C (21.4%); this difference was not significant in the primary family (MWU q = 0.057; Fisher q = 0.102) but reached q < 0.05 in the exact permutation sensitivity family (gene-label permutation, pooled very low q = 0.043, exact MWU, frac very low q = 0.040), so we regard it as suggestive and non-robust. Group A genes ESR2, THRA carry no High/Very High site and cannot contribute trusted edges.

The trusted map contained 335 kinase-substrate edges over 98 Ser/Thr kinases (296 edges and 86 kinases after the tissue co-expression filter, which removed 39 edges). 11 kinases contacted ≥ 2 Group A genes and 1 contacted 3 (MAPK8: PPARG, ESR1, AR); none contacted all five, which is impossible here because ESR2, THRA lack trusted sites. Naive enrichment identified 0 kinases at BH q < 0.05 and degree-preserving permutation 0 (tissue-filtered: 0 and 0; omnibus p = 0.56). The strongest nominal signal after degree control (MAPK10, 2 Group A genes, degree 2) had BH q = 0.99. Group A genes had fewer kinase neighbours than Groups B+C (9.0 vs 15.0), so degree bias would make the naive test conservative rather than inflated (the opposite of the CTD situation). 0 of the 5 sensitivity variants produced a kinase at controlled q < 0.05 (Table S7, Fig. 6).

Canonical regulatory sites: ESR1 S118 was high (top kinases MAPK8, MAPK10, MAPK1); ESR1 S167 was very high (top kinases AKT2, AKT1, RPS6KA5); PPARG S112 was high (top kinases MAPK3, MAPK1, MAPK14); PPARG S273 was medium (top kinases CDK5, PAK7, PAK4); AR literature position 81 is E (not Ser/Thr) in UniProt canonical numbering and is not an AFK-catalogued site; nearest catalogued Ser/Thr: S83 (+2, medium) [UniProt P10275 (920 aa) annotates Ser-83, not Ser-81, as phosphoserine 'by CDK9' (PubMed 20980437): +2 offset vs literature numbering]; AR literature position 213 is E (not Ser/Thr) in UniProt canonical numbering and is not an AFK-catalogued site; nearest catalogued Ser/Thr: S215 (+2, high) [numbering offset to be verified against UniProt/literature].

### 2.3 Discussion (new paragraph)

[P] This structural layer does not provide independent support for a special kinase-substrate convergence of the CTD survivors: after controlling kinase and gene degree, no Ser/Thr kinase was enriched on Group A, and the proportion of High/Very High sites did not differ from the remaining panel genes. This is compatible with the manuscript's main caution that CTD enrichment can reflect curation and hub structure rather than convergent biology, but, given the very small AFK catalogue for these receptors, it cannot refute convergence either. The predicted kinase families for the canonical sites are listed in 1.4 for comparison with the literature; whether chemical mixtures alter these phosphorylation events remains untested. The lower abstention rate of Group A sites should be read as a study-intensity effect (well-characterised receptors have better-localised catalogued sites), not as evidence for biological relevance.

### 2.4 Limitations (new paragraph)

(i) AFK covers only Ser/Thr kinases and pSer/pThr sites; tyrosine kinase signalling, a major axis of several of these receptors, is not assessed. (ii) The AFK catalogue is small for these proteins (258 sites in total; ESR2 and THRB have one site each), so the 5 vs 11 gene comparison is under-powered and non-significance is not equivalence. (iii) AFK scores unprimed, monomeric-kinase models without cyclin/scaffold cofactors, priming hierarchies or cell-type context, and probabilities are given to two decimals by the public API. (iv) Rank ≤ 5, TPM ≥ 1 and degree ≥ 2 are our operational choices, not resource-defined cut-offs; sensitivity variants are reported. (v) GTEx bulk RNA co-expression is necessary but not sufficient for co-localisation. (vi) Very Low sites (possible localisation artefacts) were abstained from, so convergence on those sites cannot be excluded. (vii) EXP-2B is post-hoc, uses no NHANES data and makes no exposure or causal claim.

### 2.5 Data and AI availability (new paragraph)

Code (MIT), the frozen input snapshot, Table S7, Fig. 6, the summary JSON and a chained SHA-256 manifest (`MANIFIESTO_SHA256_v0.3.0.json`, linked to the `v0.2.0` manifest Merkle root `545745a6c07fbb95...`) are provided in the public repository. Files that embed AlphaFold Kinome predictions are derivatives of data released by EMBL-EBI / Google DeepMind under CC BY-NC 4.0 and may be used for non-commercial research only; UniProt data are CC BY 4.0 and GTEx summaries are open access. AlphaFold Kinome is itself an AI-based prediction resource, and the analysis was executed with its Science Skill CLI driven by an AI coding assistant; every quantitative output is deterministic (seed 20261208) and was regenerated and checked by an automated test-suite, but all biological interpretation remains the responsibility of the authors.

## 3. Items the authors must verify before submission

* Literature numbering of canonical sites (in particular AR) versus UniProt canonical numbering (see 1.4); no citations for kinase-site assignments are supplied here.
* The citation for the Very Low / mass-spectrometry-localisation link is the one quoted by the AlphaFold Kinome skill (Ochoa et al., 2020); check the reference before use.
* AFK exposes no explicit database release string via the public API; the retrieval timestamp and per-protein raw SHA-256 pin the version.
* `README.md`, `DATA_AVAILABILITY.md`, `CITATION.cff` and `.zenodo.json` of `v0.2.0` were left untouched (they are sealed by the `v0.2.0` manifest); update them in a deliberate `v0.3.0` release step if desired.

