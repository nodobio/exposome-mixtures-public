# Preregistration & Reproducible Audit Trail (`v0.1.0` -> `v0.2.0`)

## Nature of the Lock (Transparency Disclosure)

The cryptographic lock `preregistration/PREREGISTRATION_LOCK.sha256` is a **local,
self-verifying SHA-256 rebuild and blinding-order guard** enforcing that NHANES
2017–2018 (`[J]`) raw files are absent while discovery (`[I]`) is frozen, and that
every analytical module, YAML configuration, curated input CSV/manifest, frozen
upstream JSON, and evaluation script remains byte-for-byte identical during
downstream execution (`01c_ingest_and_eval_validation_2017_2018.py` and
`03_run_exp3_pbpk_ber_and_ablations.py`).

**Important disclosure:** In release `v0.2.0` (`release_mode =
"v0.2.0_post_audit_reproducible_rebuild"`, `external_prospective_registry = false`),
this SHA-256 chain does **not** constitute an external, independently timestamped
prospective pre-registration (e.g., OSF or Zenodo deposit created prior to viewing
NHANES 2017–2018). Because 2017–2018 outcomes were first evaluated in `v0.1.0`,
`v0.2.0` is documented transparently as a post-audit reproducible rebuild preserving
the exact `v0.1.0` digest below.

---

## Version History

### `v0.1.0` — Initial Blinded Temporal Split (2026-12-08)
- `preregistration_locked_utc`: `2026-12-08T21:44:12.221836Z`
- `PREREGISTRATION_LOCK.sha256` SHA-256 digest:
  `db7286020e36afda5e3b5eeaa71a0de203d7267576bd0bcecebda5364a1c2587`
- Locked 13 entries (`config/nhanes_cycles.yaml`, discovery/EXP-2 frozen JSONs,
  curated CSVs/manifests, `01c`, `03`, and `preregistration_protocol_v1.json`).
- Evaluated NHANES 2017–2018 (`[J]`) one-shot with 27 core analytes (`>= 60%`
  detection in `[I]`) across 5 primary cardiometabolic/inflammatory/hepatic outcomes.

### `v0.1.1` — Benchmark Erratum (2026-12-09)
- `2026-12-09T22:08:58Z`: Corrected `PFHxS` legacy ATSDR 2021 oral MRL entry in
  `data/curated/regulatory_benchmarks_2026.csv` from `2.0e-6` to `2.0e-5 mg/kg/day`
  (transcription factor-of-10 error; temporary post-lock erratum exemption was
  introduced in `verify_preregistration_lock()` and has now been **removed** in
  `v0.2.0`).

### `v0.2.0` — Post-Audit Reproducible Rebuild (2026-12-09)
Following an internal adversarial methodology audit covering `EXP-1`, `EXP-2`, and
`EXP-3`, the following **strictly bug-fixing, provenance, and pre-specified
sensitivity updates** were applied (without re-selecting primary outcomes, altering
the 27-analyte discovery panel, or tuning mixture weights on 2017–2018 `[J]`):

1. **Strict Lock Parity & Expanded Scope (`01b`, `ingest.py`, `03`):**
   - Removed the `POST_LOCK_DOCUMENTED_ERRATA` bypass so `verify_preregistration_lock()`
     and `shasum -a 256 -c preregistration/PREREGISTRATION_LOCK.sha256` require 100%
     exact SHA-256 matches on every locked file.
   - Expanded lock coverage to include all `config/*.yaml`, curated analytical
     inputs and raw-data SHA-256 manifests, frozen `EXP-1` discovery and `EXP-2`
     JSONs, `scripts/{01a,01c,02,03}_*.py`, and all analytical Python library modules
     (`src/exposome_mixtures/io_provenance.py`, `bioassays/*.py`, `nhanes/*.py`,
     `pbpk/*.py`).
   - Enforced `verify_preregistration_lock()` at entry of
     `scripts/03_run_exp3_pbpk_ber_and_ablations.py` as well as `01c`.
   - Explicitly excluded downstream presentation/bibliography files
     (`src/exposome_mixtures/plotting/`, `src/exposome_mixtures/__init__.py`,
     `data/curated/references_verified.bib`, `data/curated/references_audit.json`)
     because no analytical script reads them.
2. **`EXP-1` Data Hygiene, Medications & Sensitivities (`ingest.py`, `mixtures.py`, `01a`, `01c`):**
   - Added CDC NHANES medication and questionnaire files (`DIQ_*`, `BPQ_*`, `MCQ_*`,
     `RXQ_RX_*`) across all five cycles (`G`, `H`, `I`, `J`, `L`), with multi-row
     word-boundary aggregation for `RXQ_RX_{G,H,I,J}` (excluding `PARATHYROID` and
     non-systemic steroid formulations) and transparent handling of the redesigned
     3-column person-level `RXQ_RX_L` (`2021–2023`, no generic drug names).
   - Gave `FASTQX_*` strict precedence for `PHAFSTHR` / `PHAFSTMN` via
     `combine_first` with an exported merge audit (`phafsthr_merge_audit`).
   - Added `PAQ_L` (`PAD790Q/U/PAD800`, `PAD810Q/U/PAD820`) MET-min/week derivation
     for NHANES `2021–2023 [L]` and harmonized 3-level `alcohol_cat_3`.
   - Switched quartile digitization in `digitize_quantiles()` and
     `run_censored_mi_qgcomp()` from `side="right"` to `side="left"` (right-closed
     intervals matching R `cut(..., right=TRUE)`) so lower-tail `<LOD` ties remain in
     `Q0`.
   - Restricted Table 1 `HOMA-IR` descriptive means to the `8–24 h` fasting subcohort
     (`WTSAF2YR > 0`).
   - Refit the O'Brien (2016) creatinine model without `BMI` inside the `no_bmi`
     sensitivity analysis; auto-dropped zero-variance covariates inside subgroup
     domains; added `parsimonious` (9-covariate) and `categorical` covariate
     sensitivities, `excl_tcs_26_analytes` in `[J]`, medication-excluded and
     medication-adjusted models across all primary and ancillary cohorts, binary
     `30–60%` detection-tier analyte models, `t(df)` bootstrap CIs alongside
     empirical percentile CIs, `ARD GP-KMR` `n_restarts_optimizer=5` with
     `noise_level_bounds=(0.15, 5.0)`, and corrected the `WQS` inline SE comment to
     `HC0`.
   - Expanded `1A-ext` discovery overlap (`Glyphosate`) to `WTSSGL2Y > 0` without
     unnecessarily intersecting `WTSSBI2Y > 0`.
   - Expanded Cohort `1C` (`2011–2012 [G]` thyroid) to all 5 endpoints (`log_tsh`,
     `ft4`, `ft3`, `ft3_ft4_ratio`, `tt4`) with thyroid-medication sensitivities;
     added `TC`, `HDL`, lipid/diabetes medication sensitivities, and fasting-weight
     `HOMA-IR` sensitivity in Cohort `1D` (`2021–2023 [L]`); added global BH-FDR
     multiplicity tracking (`m = 17`, with `m = 18` and `m = 20` companions).
3. **`EXP-3` Regulatory Benchmarks, TK/IVIVE & Ablation Fixes (`regulatory_benchmarks_2026.csv`, `models.py`, `03`):**
   - Verified and annotated `regulatory_benchmarks_2026.csv` with `benchmark_tier`
     (`authoritative_hbgv` vs. `screening_or_proxy`), `jurisdiction`,
     `fue_systemic_mean`, and `hbgv_systemic_alt_mg_kg_d` (updating `2,4-D` to EPA
     OPP 2017/2020 EOGRTS `0.21 mg/kg/d`, `Permethrin` citation to FAO/WHO JMPR 1999,
     `PPB` removing the withdrawn JECFA ADI, `TCS` to US EPA OPP 2008 RED, `MPB` to
     EFSA AFC 2004, `PFHxS` to `EPA/635/R-25/012Fa`, `BP3` systemic `F_ue = 0.10` /
     SCCS `0.679 mg/kg/d`, and `Chlorpyrifos` 10× FQPA cPAD comparator).
   - Updated primary `httk_3compartmentss_css()` calls with DuBois BSA de-indexing of
     `eGFR` and the `httk` positive `f_up` floor (`1e-4`), plus parallel sensitivities
     for unfloored `f_up`, `BP3` conservative `F_ue = 0.01`, leave-`BP3`-out, phenol
     gut first-pass `F_gut = 0.02`, neutral 96-well Armitage, and ionization-aware
     Tox21 1,536-well (`5 uL`, `2% FBS`, `logD_7.4`) free-medium adjustment.
   - Replaced mixed `p25`/`min` ToxCast potency aggregation with strictly monotone
     `min(AC50_uM)` to eliminate cytotoxicity-burst (`A3`) potency and BER inversions
     (asserted programmatically with 0 inversions).
   - Fixed global multi-axis Independent Action (`g_e_ia`) to compute true Bliss
     independence across active receptor axes (`1 - prod_a (1 - E_IA,a)`).
   - Enforced complete-case masking across all four phthalates (`DEHP`, `DBP`, `BBzP`,
     `DiNP`) for the EFSA 2019 group TDI calculation.
   - Added tiered regulatory HI decomposition (`mHI` including `metabolic` excluding
     chlorpyrifos AChE, `tier0_authoritative_only` 16 chemicals, systemic-calibrated
     vs. conservative 20-chemical sums, single-factor legacy counterfactuals, and
     US-only / EU-only jurisdiction panels), `ToxCast` subset sensitivities (`human`,
     `analytical_qc`, `median_hitc >= 0.90`, `gain`, `loss`), BH-FDR across all 30
     continuous clinical-fit models in `[J]`, and GSA alignment (removing the `+ 5.0
     L/h` `MEHP` offset, adding `PFHxS` and `BP3`, and sampling multiplicative
     factors on `log10`-uniform bounds).
