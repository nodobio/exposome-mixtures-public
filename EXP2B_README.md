# EXP-2B (`v0.3.0`): AlphaFold Kinome post-hoc structural extension

**Status:** post-hoc **exploratory** extension of the sealed `v0.2.0` release. It is **not preregistered** and is **not covered** by `preregistration/PREREGISTRATION_LOCK.sha256`. Epistemic labels: `[R]` deterministic computation on public data; `[P]` every biological interpretation.

EXP-2B asks one narrow question about the 16-gene EXP-2 panel: *do the Ser/Thr phosphosites of the five CTD survivors (Group A) look structurally more "trustworthy" or kinase-convergent than those of the other eleven genes (Groups B+C), once hub-kinase degree bias is controlled?* It reuses the same audit logic the paper applies to CTD (degree-preserving Curveball nulls, BH-FDR).

**Scope restriction (anti-data-fishing).** `EXP-2B` is deliberately limited to the *same preregistered 16-gene `EXP-2` panel* (5 CTD Curveball survivors vs. 11 non-survivors/depleted/glycolytic genes `[P]`), so that it stays directly comparable with `EXP-2`; no gene, kinase or site was added, dropped or re-selected after seeing results. `EXP-2B` relies on the AlphaFold Kinome resource of Basu et al. (2026), a *bioRxiv* preprint (`2026.12.10.772706`, <https://doi.org/10.64898/2026.12.10.772706>) that is **not yet certified by peer review**, and it does not modify any sealed `EXP-1`/`EXP-2`/`EXP-3` result. Primary tissue-filtered graph: `50` kinases tested (`0/50` significant after Curveball, omnibus `p = 0.556`); `57` without the tissue filter; `33` in the `top3_kinases_per_site` sensitivity.

## Licence separation (read before reuse)

| Component | Licence |
|---|---|
| Code in this repository (including `src/exp2b_alphafold_kinome.py`, `tests/test_exp2b_kinome.py`) | **MIT** |
| Files that embed or derive from **AlphaFold Kinome** predictions (`data/curated/exp2b_afk_snapshot_v0.3.0.json`, `tables/Table_S7_EXP2B_Kinome_Audit.csv`, `figures/Fig6_EXP2B_Kinome_StressTest.{png,pdf}`, `outputs/exp2b_kinome_summary.json`, `outputs/EXP2B_MANUSCRIPT_INTEGRATION_BRIEF.md`) | **CC BY-NC 4.0**: non-commercial research use only. Source: EMBL-EBI AlphaFold Database / Google DeepMind, terms at <https://alphafold.ebi.ac.uk/terms>; phosphosite catalogue EPSD <https://epsd.biocuckoo.cn/> |
| UniProt sequences/metadata inside the snapshot | CC BY 4.0 (<https://www.uniprot.org/help/license>) |
| GTEx v10 median TPM inside the snapshot | GTEx Portal open-access summaries (<https://gtexportal.org/home/license>) |

The MIT licence **does not relicense** the AlphaFold Kinome derivatives above.

## Hard scope limits

* AlphaFold Kinome covers **only the 372 human Ser/Thr kinases**; **tyrosine kinases are not covered** and **no tyrosine (pTyr) signalling is inferred anywhere**.
* `Site trust = Very Low` sites are **counted in the audit** (possible mass-spectrometry localisation artefacts) and **excluded from every kinase map**: their candidate kinases are never stored, listed or counted.
* AFK scores an *unprimed, monomeric-kinase, full-length substrate* model; cyclin/scaffold cofactors, hierarchical priming and cell-type context are not modelled.
* The AFK human catalogue per protein is small (the 16 genes carry 1 to 67 catalogued sites each), so every group comparison is under-powered. Non-significance is not evidence of equivalence.
* Operational parameters that are **not** AFK-defined cut-offs and are therefore exploratory `[P]` choices: kinase rank `<= 5` per site, GTEx median TPM `>= 1`, kinase degree `>= 2` for null testing. Sensitivity variants are reported.

## Reproduce

```bash
# 1) live acquisition through the Antigravity science skills (network; rebuilds the curated snapshot)
python src/exp2b_alphafold_kinome.py --fetch
# 2) fully offline, deterministic (SEED = 20261208)
python src/exp2b_alphafold_kinome.py --run
# 3) chained manifest
python src/exp2b_alphafold_kinome.py --manifest
pytest -q            # 32 sealed v0.2.0 tests + EXP-2B tests
```

`--run` needs only `data/curated/exp2b_afk_snapshot_v0.3.0.json` (UniProt sequences, AlphaFold Kinome sites/probabilities, GTEx medians, retrieval UTC, per-protein raw SHA-256). Raw skill outputs stay in the git-ignored `data/raw_exp2b_afk/` (hashes in `data/curated/manifest_raw_exp2b_sha256.json`).

## Files introduced by `v0.3.0` (all additive)

| File | Role |
|---|---|
| `src/exp2b_alphafold_kinome.py` | acquisition + analysis + figure + brief + manifest |
| `data/curated/exp2b_afk_snapshot_v0.3.0.json` | frozen inputs (CC BY-NC 4.0 derivative) |
| `data/curated/manifest_raw_exp2b_sha256.json` | SHA-256 of raw skill outputs |
| `outputs/exp2b_kinome_summary.json` | all counts, p, BH q, hubs, nulls |
| `tables/Table_S7_EXP2B_Kinome_Audit.csv` | gene summary + High/Very High site rows (Online Resource 2) |
| `figures/Fig6_EXP2B_Kinome_StressTest.{png,pdf}` | Fig. 6, panels A-C, 600 DPI |
| `outputs/EXP2B_MANUSCRIPT_INTEGRATION_BRIEF.md` | exact numbers and draft paragraphs |
| `tests/test_exp2b_kinome.py` | EXP-2B gates |
| `MANIFIESTO_SHA256_v0.3.0.json` | chained manifest (links to the `v0.2.0` manifest Merkle root) |
| `EXP2B_README.md`, `DATA_AVAILABILITY_EXP2B_v0.3.0.md` | this file and the Data/AI availability draft |

## Immutability of `v0.2.0`

The existing `README.md`, `DATA_AVAILABILITY.md`, `CITATION.cff`, `.zenodo.json` and `pyproject.toml` were listed in the sealed `v0.2.0` `MANIFIESTO_SHA256.json` and were **not** edited by `v0.3.0`. In `v0.3.1` they received a **metadata-only** amendment (five-author canonical alignment with verified ORCIDs, release/licence notices; see `CHANGELOG_v0.3.1.md`). The `v0.2.0` manifest file itself is **never rewritten**: each amended file is recorded in the `v020_metadata_amendments` ledger of `MANIFIESTO_SHA256_v0.3.1.json` (old `v0.2.0` SHA-256 → new SHA-256), the ledger is restricted to a hard-coded allow-list of non-empirical files, and `EXP-1`, `EXP-2`, `EXP-3`, the preregistration lock (`30/30`) and every other `v0.2.0` artefact are still re-hashed against the original `v0.2.0` manifest at every run and by the test-suite.

## Data sources and tools

UniProtKB/Swiss-Prot (reviewed, human) accessions verified 16/16; AlphaFold Kinome via the AlphaFold Database REST API and the *AlphaFold Kinome Science Skill* CLI; GTEx v10 median expression (liver, subcutaneous and visceral adipose, thyroid) via the GTEx Portal API v2 skill. Acquisition timestamps and response hashes are stored in the snapshot.
