# exposome-mixtures-public (`v0.3.1`; empirical core sealed at `v0.2.0`)

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![EXP-2B data: CC BY-NC 4.0](https://img.shields.io/badge/EXP--2B%20data-CC%20BY--NC%204.0-lightgrey.svg)](EXP2B_README.md)
[![Python 3.12](https://img.shields.io/badge/Python-3.12-3776AB.svg)](pyproject.toml)
[![Version 0.3.1](https://img.shields.io/badge/version-0.3.1-0072B2.svg)](pyproject.toml)

> **Release status (`v0.3.1`, `2026-12-15`).** `EXP-1`, `EXP-2`, `EXP-3`, `PREREGISTRATION_LOCK.sha256` (`30/30`, `e32c2e86fd1dbd74...`), all `results/`, `tables/Table*`, and `figures/Fig1–5` are **byte-identical to `v0.2.0`**. `v0.3.0` added **`EXP-2B`**, a post-hoc, exploratory AlphaFold Kinome Ser/Thr structural stress test restricted to the same preregistered 16-gene `EXP-2` panel (see [`EXP2B_README.md`](EXP2B_README.md)); it is not preregistered and changes no sealed result. `v0.3.1` amends publication metadata only (five-author canonical alignment with verified ORCIDs across `README.md`, `DATA_AVAILABILITY.md`, `CITATION.cff`, `.zenodo.json`, `pyproject.toml`, the workbook index sheet) and is documented in [`CHANGELOG_v0.3.1.md`](CHANGELOG_v0.3.1.md) and chained in `MANIFIESTO_SHA256_v0.3.1.json`.
>
> **Dual licence:** code = **MIT** ([`LICENSE`](LICENSE)). Files derived from AlphaFold Kinome (EMBL-EBI / Google DeepMind) — `data/curated/exp2b_afk_snapshot_v0.3.0.json`, `tables/Table_S7_EXP2B_Kinome_Audit.csv`, `figures/Fig6_EXP2B_Kinome_StressTest.{png,pdf}`, `outputs/exp2b_kinome_summary.json`, `outputs/EXP2B_MANUSCRIPT_INTEGRATION_BRIEF.md` — are **CC BY-NC 4.0, non-commercial academic research use only** (<https://alphafold.ebi.ac.uk/terms>). The MIT licence does not relicense them.
>
> **Preprint caveat:** `EXP-2B` relies on the AlphaFold Kinome resource described in Basu et al. (2026), a *bioRxiv* preprint (`2026.12.10.772706`) that has **not been certified by peer review**.

**In Vitro Bioassay Filtering, High-Throughput Toxicokinetics, and Cross-Cycle NHANES Evaluation of 27-Chemical Mixtures in Human Adults**

Clean-room, strictly deterministic (`SEED = 20261208`) Python 3.12 reproducible workflow evaluating real-world human co-exposure to multi-class chemical mixtures, high-throughput mechanistic bioactivity convergence, and reverse-toxicokinetic / HT-TK cumulative risk assessment across three linked computational modules:

1. **EXP-1 (CDC/NCHS NHANES Population Biomonitoring):** Multi-cycle survey-weighted mixture modeling (`qgcomp` with Rao–Wu PSU bootstrap `B = 500` and `t(df)` intervals, repeated-holdout `gWQS`, empirical-Bayes `ARD GP-KMR` [`n_restarts_optimizer = 5`, noise LB `0.15`], weighted `ElasticNetCV`, joint 32-analyte models with 5 binary `30–60%` analytes, and single-chemical `svyglm`) using exact same-subsample `SEQN` intersections (zero disjoint merges), `FASTQX`-precedence fasting-hour coalescing (`0.0%` missing `PHAFSTHR` in `[I]` and `[J]`), O'Brien (2016) covariate-adjusted urinary creatinine standardization (plus refitted BMI-free sensitivity), CDC Deming cross-analyzer bridging (`DxC 660i → Cobas 6000`), medication/condition adjustments and exclusions (`DIQ`, `BPQ`, `MCQ`, `RXQ_RX`), and a **locally audit-trailed, `SHA-256`-locked cross-cycle evaluation** (`release_mode = v0.2.0_post_audit_reproducible_rebuild`, `external_prospective_registry = false`) separating Discovery (`2015–2016 [I]`) from post-lock one-shot Validation (`2017–2018 [J]`), plus Pooled `1A` (`2015–2018`), `1A-ext` (`+Glyphosate`, `WTSSGL2Y > 0`), and Ancillary Cohorts `1B` (`2013–2018` EDCs), `1C` (`2011–2012` thyroid, `5` endpoints), and `1D` (`2021–2023` contemporary PFAS, `7` endpoints, mapped `PAQ_L`).
2. **EXP-2 (Mechanistic Bioactivity & Toxicogenomic Convergence):** `34` panel `DTXSID`s audited across US EPA ToxCast/Tox21 `invitrodb` v4.3 (`150` receptor/stress `aeid`s across `9` axes) with Judson et al. (2016) cytotoxicity-burst filtering (`Z >= 3.0` and `AC50 < cytotox_lower_bound`), full selectivity quality audit (default `1,000 µM` `tcplCytoPt` placeholder, species, Tox21 analytical QC, multi-sample `spid` concordance, ICE v4.2 quality flags, and signal direction), cross-version concordance against NTP/NICEATM ICE `invitroDB` v4.2, Comparative Toxicogenomics Database (`CTD`, *Homo sapiens* `TaxID:9606`) publication-bias correction via `10,000` doubly-stochastic Curveball degree-preserving bipartite permutations (`ESS = 3,660.2`, `324,362` accepted burn-in trades, `0` degree drift), and NCBI GEO human transcriptomics (`GSE284321`, `GSE274318`, `GSE144775`).
3. **EXP-3 (HT-TK, 6-Compartment Radau ODE & Cumulative Risk Tiering):** Open CRAN `httk` v3.0.0 steady-state parameters coupled with published sex-specific PFAS renal/enterohepatic reabsorption clearance, DuBois BSA de-indexed `eGFR`, and a 6-compartment stiff `Radau` ODE verification (`8` chemical archetypes, relative mass-balance error `1.82e-15` to `1.41e-13`). Separates **Tier-2 target-organ `mHI`** (`immune`, `endocrine_thyroid`, `metabolic`, `metabolic_excl_chlorpyrifos_ache`, `hepatic`, `neurological`) and **Tier-0** `HI_reg` (`authoritative-16`, `full-20 systemic-calibrated`, `full-20 conservative screening`), single-factor legacy counterfactuals, jurisdiction-stratified (`US-only` vs. `EU-only`) `HI_reg`, chlorpyrifos FQPA `cPAD` (`3e-5` mg/kg/d, females 20–49 y), systemic internal `BER` (`BP3 F_ue_sys = 0.10`, strictly monotone `min(AC50)`, Armitage 96-well & ionized Tox21 1536-well media partitioning, phenols `F_gut = 0.02`, ToxCast subset sensitivities), Concentration Addition (`CA`) vs. true multi-axis Bliss Independent Action (`E_IA`), `4` structural ablations (`A1`, `A2` floored, `A2b` unfloored, `A3`, `A4`), validation `[J]` clinical comparison (`0/30` BH-FDR `q < 0.05`), and 15-parameter `log10`-uniform `SALib` Sobol (`N = 2,048` base) + LHS-PRCC (`N = 2,000`).

> **Epistemic Boundary (`H3K18la`):** Exploratory histone lactylation (`PFKFB3`–lactate–`H3K18la`) is tagged strictly as **`[P]` (falsifiable proposal / hypothesis only)**. NHANES does not measure `H3K18la`, intracellular lactate, or chromatin marks; `0/7` glycolytic/epigenetic genes survive CTD Curveball permutation, `5/7` are unprobed in `GSE144775`, `0/9` top-dose Welch `FDR < 0.05` contrasts overlap a monotonic Spearman dose trend, and `GSE284321`/`GSE274318` are metadata coverage audits only.

---

## Key Verified Quantitative Findings (`v0.2.0`, `2026-12-10`, `SEED = 20261208`)

### Strictly Monotonic UTC Audit-Trail Chain (`30`-File Lock)
In the `v0.2.0` post-audit reproducible rebuild (`external_prospective_registry = false`; see [`preregistration/CHANGELOG_AUDIT_TRAIL_v0.2.0.md`](preregistration/CHANGELOG_AUDIT_TRAIL_v0.2.0.md) for the full `v0.1.0 → v0.1.1 → v0.2.0` audit trail preserving original `v0.1.0` digest `db7286020e36afda...`), `30` immutable files (`29` source/config/script/discovery inputs + `preregistration_protocol_v1.json`) were sealed in `preregistration/PREREGISTRATION_LOCK.sha256` (`e32c2e86fd1dbd74...`) while `data/raw_nhanes_validation/` was verified empty (`0` entries):

`exp2_completed (2026-12-10T01:47:12Z)` < `discovery_frozen (01:56:53Z)` < `preregistration_locked (01:57:04Z; 30 files)` < `validation_ingest_start (01:57:20Z)` <= `validation_raw_manifest (01:57:24Z; 27 XPTs)` < `validation_oneshot_eval (02:11:32Z)` < `exp3_eval (02:11:50Z)`.

### Headline Empirical Results (1:1 with `results/*.json` and `tables/`)

| Module | Endpoint / Metric | Verified `v0.2.0` Result |
|---|---|---|
| **EXP-1 `[I]` Discovery** (`n = 1,536`, `703` fasting [`HOMA-IR n = 698`]) | 27-analyte omnibus `qgcomp` (`5` primary, `k/df = 46/15`) | Null omnibus (`q_BH = 0.5498–0.9528`) with opposite-signed class cancellation; `0.0%` missing `PHAFSTHR`; neg. control `height_cm` `p = 0.8482` |
| **EXP-1 `[J]` Validation** (`n = 1,503–1,507`, `704` fasting `HOMA-IR`) | Post-lock refit & frozen indices (`TCS` det. `43.86%`) | **`0/5` primary `q_BH < 0.05`** (`4/5` same sign as `[I]`); `log_homair` `ψ = -0.1562` (`p = 0.0174`, `q = 0.0872`; frozen index `β = +0.4991`, `p = 4.28e-4`, `q = 0.0021`, `ΔR² = 0.0174`; excl. DM Rx: `-0.2146`, `p = 4.8e-4`); `log_hscrp` `ψ = -0.2195` (`p = 0.0502`, `q = 0.1256`; frozen `β = +0.1405`, `p = 0.1858`); `non_hdl` `-0.6069` (`p = 0.8474`; excl. statins: `+4.3347`, `p = 0.109`); neg. control `height_cm` `p = 0.8039` |
| **EXP-1 Pooled `1A`** (`2015–2018`, `n = 3,045`, `1,402` fasting, `df = 30`) | By-class `qgcomp` decomposition | Positive hepatobiliary: **PFAS** → `log_alt` `+0.0343` (`p = 0.0137`); **Phenols** → `log_alt` `+0.0639` (`p = 0.0171`), `log_ggt` `+0.1013` (`p = 0.0169`). Inverse: **PFAS** → `log_homair` `-0.0801` (`p = 0.0332`); **Phenols** → `non_hdl` `-3.8633` (`p = 0.0183`); **Pesticides** → `log_hscrp` `-0.1074` (`p = 0.0122`), `log_homair` `-0.1142` (`p = 0.0051`), `non_hdl` `-5.5845` (`p = 0.0032`). Neg. control `height_cm` `-0.5434` (`p = 0.2713`) |
| **EXP-1 Ancillary `1C` Thyroid** (`2011–2012 [G]`, `n = 1,511`) | 20-analyte `qgcomp` (`5` endpoints, `WTSA2YR`) | `ft4` **`+0.0386 ng/dL` (`p = 0.00184`, `q5 = 0.00727`; excl. thyroid Rx: `+0.0343`, `p = 0.00461`)**; `ft3_ft4_ratio` **`-0.2182 (pg/mL)/(ng/dL)` (`p = 0.00291`, `q5 = 0.00727`; excl.: `-0.1984`, `p = 0.00217`)**; `ft3`, `log_tsh`, `tt4` null (`p >= 0.35`) |
| **EXP-1 Ancillary `1D` PFAS** (`2021–2023 [L]`, `n = 2,179`, `PAQ_L` var `8.0378`) | 4-PFAS `qgcomp` (`7` endpoints, `WTSPF2YR`) | `non_hdl` **`+7.0943 mg/dL` (`p = 2.47e-6`, `q5 = 1.23e-5`; excl. statins: `+7.1868`, `p = 1.92e-5`)**; `tc` **`+7.8789` (`p = 5.43e-6`)**; `hdl` `+0.7846` (`p = 0.0462`); `log_alt` `+0.0296` (`p = 0.0322`, `q5 = 0.0804`). Global BH-FDR: **`3/17`** (`m=17`), **`3/18`** (`m=18`), **`4/20`** (`m=20`, `+tc`) |
| **EXP-2 ToxCast `v4.3` & ICE `v4.2`** (`31/34` tested, `150` `aeid`s) | Burst filter, quality audit & concordance | `532` raw (`hitc >= 0.90`) → **`301` selective (`Z >= 3.0`)** (`231` [**`43.42%`**] burst removed); ICE `v4.2` (`N = 1,748`): **`98.91%` agree**, `κ = 0.9719`, Spearman `ρ = 0.9782`. Of `301` selective: `292` (`97.01%`) human, `208` (`69.10%`) at default `1,000 µM` cytotox LB (`109` `nhit < 3` + `99` `nhit ∈ {3,4}` `<5%`), `93` (`30.90%`) empirical LB, `264` (`87.71%`) analytical QC `pass` (`30` PFAS `caution` + `7` `PFHxS` `not_assessed`), `43` (`14.29%`) discordant `spid` (`273/301` median `hitc >= 0.90`); direction `193` gain / `62` bidir / `46` loss |
| **EXP-2 CTD Human (`TaxID:9606`)** (`34/34` chemicals) | Naive vs. `10,000` Curveball perms (`ESS = 3,660.2`) | Panel `16` genes: naive `16/16` → perm **`5/16`** (`PPARG z=5.82`, `ESR1 3.98`, `ESR2 3.95`, `AR 3.68`, `THRA 2.96`); `80` family × gene: `32/80` → **`6/80`**. `HIF1A` depleted (`z = -3.8228`, `p_dep = 9.999e-5`); `PFKFB3` null (`z = -1.5920`, `q = 1.0000`); `0/7` glycolytic/epigenetic survive |
| **EXP-2 GEO `GSE144775`** (`607` samples, 3D liver spheroids) | `80` PFOA/PFOS contrasts (`D1–D14`) | `9` Welch top-conc. `FDR < 0.05` (`min p = 8.504e-11`, `min q = 6.803e-9`) + `2` Spearman dose trends (`0/9` overlap; `q` range `0.1337–0.7846`). Top doses: PFOA `100/100/50/20 µM`, PFOS `20 µM` (`3–4` treated vs. `31–33` pooled DMSO) |
| **EXP-3 Regulatory `HI_reg` & Organ `mHI`** (Pooled `N = 3,095–3,394`) | Tier-0 `HI >= 1` & Tier-2 legacy `mHI >= 1` | Current `2023–25`: **`100.00%`** (`auth-16 p50 = 329.7`, `full-20 cons. 333.4`, `US-only 217.6`, `EU-only 72.8`). Legacy: `full-20 cons.` **`63.66%`** (`33.92%` hidden, `p50 = 1.221`), `auth-16 (ATSDR 2021)` **`29.11%`** (`22.74%` hidden, `p50 = 0.754`), `full-20 sys.-calib.` **`23.48%`** (`16.47%` hidden, `p50 = 0.695`), `auth-16 (EPA 2016)` **`4.50%`** (`2.67%` hidden, `p50 = 0.380`). Legacy organ `mHI`: `endocrine_thyroid 27.07%`, `metabolic 18.44%` → `metabolic_excl_chlorpyrifos_ache` **`7.24%`** (`2.66%` hidden), `immune 7.46%`. EFSA `2020 Σ4 PFAS`: `77.47%`; EFSA `2019 4-phthalate` (`DEHP+DBP+BBzP+DiNP`, `n = 3,357`): `0.12%` (`p50 = 0.051`) |
| **EXP-3 Internal `BER` & Ablations `A1–A3`** | Primary systemic `BER` (`BP3 F_ue = 0.10`, `min AC50`) | Primary **`p50 = 6,652.3`** (`1.44% < 100`, `10.60% < 1,000`); `leave-BP3-out 8,422.1`; `BP3 F_ue=0.01 2,621.7`; `Armitage 96w 912.7`; `Ionized Tox21 1536w 882.6`; `empirical_cytotox_only 1,565.4` (parent `DEHP` re-enters when `MEHP` drops out). **A1 (`ARNT`):** `med Δ = -2.40e-6` (null). **A2 (`no f_up` floored):** **`148.9`** (`44.7×` drop). **A2b (unfloored, `BBzP`):** **`41.2`** (`161.5×` drop). **A3 (raw burst):** **`6,652.3`** (`0` potency / `0` BER inversions). Clinical `[J]`: **`0/30` BH-FDR `q < 0.05`**. Top GSA `ST`: `t_half_pfhxs_yr = 0.900` (`HI_reg`), `ac50_mult = 0.570` (`HI_int,CA`) |
| **Bibliography Audit** (`references_verified.bib`) | Live PubMed + OpenAlex check (`2026-12-10`) | **`87` entries** (`81` articles + `6` technical reports): **`81/81` DOIs & `76/76` PMIDs verified**, `0` broken, `0` retracted |

---

## Version Changelog (`v0.1.0 → v0.1.1 → v0.2.0`)

- **`v0.1.0` (`2026-12-08`):** Initial end-to-end deterministic build (`13`-file lock `db7286020e36afda...`, `117` raw files, `78` BibTeX entries, `8` figures, `9` dual CSV/MD tables).
- **`v0.1.1` (`2026-12-09`):** Single-cell post-lock erratum correcting `PFHxS` legacy ATSDR 2021 oral MRL in `data/curated/regulatory_benchmarks_2026.csv` from `2.0e-06` to `2.0e-05` mg/kg/day (`eedfcb5d7ad566d8...`), widening `FigS2` Panel A `xlim`, and updating corresponding email to `nodobioo@gmail.com`.
- **`v0.2.0` (`2026-12-10`, post-audit reproducible rebuild):** Comprehensive methodological remediation resolving all code, statistical, toxicokinetic, bioassay-audit, bibliography, and packaging findings from the internal hostile audit (full details in [`preregistration/CHANGELOG_AUDIT_TRAIL_v0.2.0.md`](preregistration/CHANGELOG_AUDIT_TRAIL_v0.2.0.md)):
  - **EXP-1:** Added `20` NHANES medication/questionnaire XPTs (`DIQ`, `BPQ`, `MCQ`, `RXQ_RX` across cycles `G–L`), fixed `FASTQX` precedence (`0.0%` missing `PHAFSTHR`), fixed `PAQ_L` variable mapping (`PAD790–PAD820`, var `8.0378`), fixed `<LOD` quantile cuts (`side="left"`), restricted `Table 1` `HOMA-IR` strictly to `dom_fast` (`8–24 h` fasting), expanded `1C` thyroid to `5` endpoints & `1D` PFAS to `7` endpoints (`+tc, +hdl`), fixed `1A-ext` glyphosate overlap (`WTSSGL2Y > 0`, `[I] n = 1,320`), added `excl_tcs_26_analytes`, refitted BMI-free O'Brien `no_bmi`, `parsimonious`/`categorical` covariates, `hscrp <= 10`, joint 32-analyte binary `30–60%` models, global BH-FDR (`m = 17/18/20`), `t(df)` bootstrap CIs, and `k/df` diagnostics.
  - **EXP-2:** Exported `is_human`, `is_empirical_cytotox`, `signal_direction`, and full `selectivity_quality_audit` (`109`/`208`/`93` cytotox breakdown, species, analytical QC, `spid` replicate concordance, ICE v4.2 flags); upgraded CTD Curveball MCMC (`burn_in_sweeps = 400`, `thin_sweeps = 2`, `324,362` accepted burn-in trades, `ESS = 3,660.2`), adding `HIF1A` depletion summary and `BPF` MeSH merge note; added `GSE144775` top-dose/design metadata, overlap count (`0/9`), and plate-batch transparency note.
  - **EXP-3:** Updated `regulatory_benchmarks_2026.csv` (`D24 = 0.21`, `BP3 F_ue_sys = 0.10 / SCCS 0.679`, `PFHxS EPA/635/R-25/012Fa`, `benchmark_tier`/`jurisdiction`); elevated Tier-2 organ `mHI` alongside Tier-0 `authoritative-16`, `full-20 systemic-calibrated`, `full-20 conservative screening`, single-factor counterfactuals, `US-only`/`EU-only` strata, and CPF FQPA `cPAD` (females 20–49 y); enforced strictly monotone `min(AC50)` aggregation (`0` potency / `0` BER inversions in `A3`); fixed true multi-axis Bliss `g_e_ia`; fixed EFSA 2019 4-phthalate label (`DEHP+DBP+BBzP+DiNP`) and strict complete-case filter (`n = 3,357`); added `complete20`, `A2b` unfloored (`BBzP`), `bp3_fue001`, `leave_bp3_out`, `ionized_tox21_1536well`, `phenols_fgut_002`, ToxCast subset sensitivities, `m = 30` clinical BH-FDR `q`-values, and 15-parameter `log10`-uniform GSA.
  - **Governance, Bibliography & Deliverables:** Upgraded to a strict `30`-file `PREREGISTRATION_LOCK.sha256` (removing any post-lock errata bypass), expanded live-verified bibliography to `87` entries (`81` DOIs, `76` PMIDs), added consolidated Excel workbook **`tables/Supplementary_Tables_S1-S6.xlsx`** (Online Resource 2, `7` tabs, `1,066` supplementary rows), and added pure-Matplotlib **`figures/Graphical_Abstract.{png,pdf}`** (`174.0 × 61.5 mm` / `4110 × 1452 px` @ `600 DPI`, zero AI imagery).

---

## Repository Structure

```text
exposome-mixtures-public/
├── config/                     # chemicals_panel.yaml, pathways_targets.yaml, nhanes_cycles.yaml
├── data/
│   ├── curated/                # Curated CSVs, references_verified.bib (87), references_audit.json, manifest_*_sha256.json
│   └── raw_*/                  # Gitignored raw downloaded files (*.xpt, *.xlsx, *.zip, *.gz, *.tar.gz)
├── preregistration/            # preregistration_protocol_v1.json, PREREGISTRATION_LOCK.sha256 (30 files), CHANGELOG_AUDIT_TRAIL_v0.2.0.md
├── results/                    # Strictly finite (allow_nan=False) JSON outputs for EXP-1, EXP-2, and EXP-3
├── tables/                     # Table1–Table3 & TableS1–TableS6 (18 .csv/.md files, 1,399 rows) + Supplementary_Tables_S1-S6.xlsx (7 sheets)
├── figures/                    # Fig1–Fig5, FigS1–FigS3 & Graphical_Abstract (600 DPI .png + vectorial .pdf; 18 files)
├── scripts/                    # 01a, 01b, 01c, 02, 03, 04 sequential pipeline scripts
├── src/exposome_mixtures/      # bioassays/, nhanes/, pbpk/, plotting/, io_provenance.py
├── tests/                      # Automated hygiene, OOXML .xlsx, EXP-1/2/3, and UTC chain tests
├── DATA_AVAILABILITY.md        # Complete raw manifest catalog (137 files), URLs, licenses, and attributions
├── CITATION.cff / .zenodo.json # Archival citation metadata (incl. ORCID)
├── MANIFIESTO_SHA256.json      # v0.2.0 Merkle root (sealed core; unmodified)
├── MANIFIESTO_SHA256_v0.3.0.json  # EXP-2B additive manifest (chained to v0.2.0)
├── MANIFIESTO_SHA256_v0.3.1.json  # v0.3.1 release manifest (chained; ledger of metadata-only amendments)
└── CHANGELOG_v0.3.1.md         # metadata-only changes in v0.3.1
```

---

## Reproduction Instructions

> **Note:** Do **not** overwrite the `30` locked files listed in `preregistration/PREREGISTRATION_LOCK.sha256` if reproducing only downstream verification, tables, and figures.

```bash
# 1. Create Python 3.12 virtual environment and install pinned packages
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python -r requirements_frozen.txt
uv pip install --python .venv/bin/python --no-deps -e .

# 2. Verify all 30 preregistration lock checksums (must print 30/30 OK)
shasum -a 256 -c preregistration/PREREGISTRATION_LOCK.sha256

# 3. Rebuild all 9 dual tables (.csv + .md), Supplementary_Tables_S1-S6.xlsx, and 9 figures (600 DPI .png + .pdf)
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -B scripts/04_build_tables_and_figures.py

# 4. Run linting and automated test suite (no cache artifacts)
.venv/bin/ruff check --no-cache src scripts tests
PYTHONDONTWRITEBYTECODE=1 .venv/bin/pytest -v -p no:cacheprovider
```

To re-run raw-data ingestion and estimation from scratch in a separate working directory, execute scripts `02` → `01a` → `01b` → `01c` → `03` → `04` sequentially (TLS certificates are verified via `certifi`; no API keys are required).

---

## Outputs Summary

- **Tables (`tables/`, `.csv` + `.md`, `1,399` data rows total):** `Table1` (`34` rows; attrition, `PHAFSTHR` audit & weighted demographics incl. fasting-only `HOMA-IR`), `Table2` (`125` rows; master `EXP-1` associations across `[I]`, `[J]`, pooled, by-class, `1B–1D` incl. `5` thyroid & `7` PFAS endpoints), `Table3` (`174` rows; Tier-2 organ `mHI`, Tier-0 `authoritative-16` / `systemic-calibrated` / `conservative-screening` `HI_reg`, counterfactuals, systemic `BER`, ablations `A1–A4` & ToxCast subset sensitivities), `TableS1` (`35` rows; detection screening, `GROUP_DAP_*` / parent-reference identifiers & `Q0` counts), `TableS2` (`661` rows; global BH-FDR `m=17/18/20`, bootstrap `t(df)` & `k/df`, `1A/1C/1D` covariate & medication sensitivities, `WQS`/`ARD GP-KMR`/`ElasticNet`, binary `30–60%` analytes, `1A-ext`, `PHAFSTHR`/`TCS`/`PAQ_L` audits & `svyglm`), `TableS3` (`56` rows; ToxCast `v4.3`, full selectivity quality audit & ICE `v4.2`), `TableS4` (`114` rows; CTD Curveball diagnostics `ESS = 3,660.2`, `HIF1A` depletion, `BPF` MeSH note, `16` + `80` permutation tests, `GSE144775` & empirical `H3K18la` `[P]` boundary), `TableS5` (`90` rows; Tier-2 `mHI`, Tier-0/counterfactuals, per-chemical reverse TK, 9-axis `BER` across 3 media modes, ToxCast subsets & `Radau` ODE check), `TableS6` (`110` rows; 15-parameter GSA, multi-axis Bliss `E_IA`, validation `[J]` clinical check with `m = 30` BH-FDR, 30-file lock & SHA-256/UTC provenance).
- **Consolidated Supplementary Workbook (Online Resource 2):** [`tables/Supplementary_Tables_S1-S6.xlsx`](tables/Supplementary_Tables_S1-S6.xlsx) (`7` worksheets: `README_Index` with *Archives of Toxicology* ESM metadata + `Table_S1`–`Table_S6` identical to the CSVs; `1,066` supplementary data rows; zero `NaN`/`Inf`, formula, or Excel error tokens; deterministic OOXML metadata & ZIP timestamps).
- **Figures (`figures/`, `600 DPI` `.png` + vectorial `.pdf`, `18` files):** `Fig1` (v0.2.0 architecture, 30-file monotonic ISO-8601 UTC chain & attrition), `Fig2` (`EXP-1` forest `4/5` same sign, by-class & `1C` 5-endpoint / `1D`), `Fig3` (ToxCast `v4.3` burst filter + quality audit, potency heatmap & ICE `v4.2` scatter), `Fig4` (CTD dumbbell `ESS = 3,660.2` + `HIF1A` depletion, 80-test heatmap & `GSE144775` with top doses), `Fig5` (Tier-0 `HI_reg` & Tier-2 organ `mHI`, chemical drivers, `A1–A3` / `A2` vs. `A2b` `BER` & 3-mode per-axis `BER`), `FigS1` (`27×27` Spearman matrix & beta concordance), `FigS2` (12-spec sensitivities incl. `no_bmi`, `excl_tcs`, Rx exclusion & `pos_psi`/`neg_psi` cancellation), `FigS3` (15-param Sobol, LHS-PRCC, ODE mass balance & clinical ROC-AUC), and **`Graphical_Abstract`** (`174.0 × 61.5 mm` / `4110 × 1452 px` @ `600 DPI`, pure Matplotlib, zero AI imagery).

---

## Citation, Authors & License

- **Authors:** Jorge Luis Estrada-Cendón¹\*, Aldo Cruz-Vázquez², Hiram Torres-Alva², Noelia Monserrat Méndez-García², Scarlett Castañeda-López²
- **Affiliations:** ¹ Academia de Histología, Faculty of Medicine, Benemérita Universidad Autónoma de Puebla (BUAP), Puebla, Mexico; ² Faculty of Medicine, Benemérita Universidad Autónoma de Puebla (BUAP), Puebla, Mexico
- **ORCIDs:** Jorge Luis Estrada-Cendón ([`0009-0005-2096-7475`](https://orcid.org/0009-0005-2096-7475)); Aldo Cruz-Vázquez ([`0009-0000-0058-4518`](https://orcid.org/0009-0000-0058-4518)); Hiram Torres-Alva ([`0009-0003-2481-1801`](https://orcid.org/0009-0003-2481-1801)); Noelia Monserrat Méndez-García ([`0009-0004-1200-3492`](https://orcid.org/0009-0004-1200-3492)); Scarlett Castañeda-López ([`0009-0004-0398-6941`](https://orcid.org/0009-0004-0398-6941))
- **Corresponding Author:** Jorge Luis Estrada-Cendón (`nodobioo@gmail.com`)
- **Author Contributions (CRediT):** **Jorge Luis Estrada-Cendón (JLEC):** Conceptualization, Methodology, Software, Validation, Formal analysis, Investigation, Data curation, Visualization, Project administration, Writing – original draft, Writing – review and editing. **Aldo Cruz-Vázquez (ACV), Hiram Torres-Alva (HTA), Noelia Monserrat Méndez-García (NMMG), and Scarlett Castañeda-López (SCL):** Validation, Writing – review and editing. All authors read and approved the final manuscript.
- **Target Journal:** *Archives of Toxicology* (Springer Nature)
- **Code License:** MIT License (`LICENSE`). `EXP-2B` AlphaFold Kinome derivatives: CC BY-NC 4.0 (non-commercial research use only; see above and [`DATA_AVAILABILITY_EXP2B_v0.3.0.md`](DATA_AVAILABILITY_EXP2B_v0.3.0.md)). Public source datasets retain their respective open licenses and disclaimers (see [`DATA_AVAILABILITY.md`](DATA_AVAILABILITY.md)).
- **Funding:** This research received no specific grant from any funding agency in the public, commercial, or not-for-profit sectors.
