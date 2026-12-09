# exposome-mixtures-public

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Python 3.12](https://img.shields.io/badge/Python-3.12-3776AB.svg)](pyproject.toml)

Clean-room, strictly deterministic (`SEED = 20261208`) Python 3.12 reproducible workflow evaluating real-world human co-exposure to multi-class chemical mixtures, high-throughput mechanistic bioactivity convergence, and unmitigated reverse-toxicokinetic / PBPK cumulative risk assessment across three linked computational modules:

1. **EXP-1 (CDC/NCHS NHANES Population Biomonitoring):** Multi-cycle survey-weighted mixture modeling (`qgcomp` with Rao–Wu PSU bootstrap `B = 500`, repeated-holdout `gWQS`, empirical-Bayes `ARD GP-KMR`, weighted `ElasticNetCV`, and single-chemical `svyglm`) using exact same-subsample `SEQN` intersections (zero disjoint merges), O'Brien (2016) covariate-adjusted urinary creatinine standardization, CDC Deming cross-analyzer bridging (`DxC 660i → Cobas 6000`), and a **cryptographically locked (`SHA-256`) temporal validation design** separating Discovery (`2015–2016 [I]`) from blind one-shot Validation (`2017–2018 [J]`), plus Pooled `1A` (`2015–2018`), `1A-ext` (`+Glyphosate`), and Ancillary Cohorts `1B` (`2013–2018` EDCs), `1C` (`2011–2012` thyroid), and `1D` (`2021–2023` contemporary PFAS).
2. **EXP-2 (Mechanistic Bioactivity & Toxicogenomic Convergence):** `34` panel `DTXSID`s audited across US EPA ToxCast/Tox21 `invitrodb` v4.3 (`150` receptor/stress `aeid`s across `9` axes) with Judson et al. (2016) cytotoxicity-burst filtering (`Z >= 3.0` and `AC50 < cytotox_lower_bound`), cross-version concordance against NTP/NICEATM ICE `invitroDB` v4.2, Comparative Toxicogenomics Database (`CTD`, *Homo sapiens* `TaxID:9606`) publication-bias correction via `10,000` doubly-stochastic Curveball degree-preserving bipartite permutations, and NCBI GEO human transcriptomics (`GSE284321`, `GSE274318`, `GSE144775`).
3. **EXP-3 (Reverse Toxicokinetics, PBPK & Regulatory Gap Quantification):** Open CRAN `httk` v3.0.0 steady-state parameters coupled with published sex-specific PFAS renal/enterohepatic reabsorption clearance and a 6-compartment stiff `Radau` ODE verification (`8` chemical archetypes, relative mass-balance error `1.82e-15` to `1.41e-13`). Computes `EDI`, `HQ`, `HI_reg`, hidden mixture exceedance (`max HQ < 1` & `HI_reg >= 1`), `MCR`, unbound internal `BER` (+ Armitage free-media sensitivity), Concentration Addition (`CA`) vs. Independent Action (`IA`), `4` structural ablations (`A1–A4`), `SALib` Sobol (`N = 2,048` base), and LHS-PRCC (`N = 2,000`).

> **Epistemic Boundary (`H3K18la`):** Exploratory histone lactylation (`PFKFB3`–lactate–`H3K18la`) is tagged strictly as **`[P]` (falsifiable proposal / hypothesis only)**. NHANES does not measure `H3K18la`, intracellular lactate, or chromatin marks; no causal attribution is made from NHANES.

---

## Key Verified Quantitative Findings (`2026-12-08`, `SEED = 20261208`)

### Strictly Monotonic UTC Preregistration Chain
Before any `2017–2018 [J]` validation file was downloaded (`data/raw_nhanes_validation/` verified at `0` entries), `13` files were sealed in `preregistration/PREREGISTRATION_LOCK.sha256` (`db7286020e36afda...`):

`exp2_completed (21:38:24Z)` < `discovery_frozen (21:42:33Z)` < `preregistration_locked (21:44:12Z)` < `validation_ingest_start (21:44:29Z)` <= `validation_raw_manifest (21:44:32Z)` < `validation_oneshot_eval (21:47:47Z)` < `exp3_eval_v0.1.0 (2026-12-08T21:47:53Z)` < `exp3_eval_v0.1.1 (2026-12-09T22:08:58Z)`.

> **v0.1.1 Post-Lock Erratum (`2026-12-09`):** The original preregistration seal `preregistration/PREREGISTRATION_LOCK.sha256` (`2026-12-08T21:44:12.221836Z`, `db7286020e36afda...`) and `preregistration_protocol_v1.json` are preserved unmodified. All `EXP-1` outputs (`[I]` discovery, blind one-shot `[J]` validation, pooled/ancillary) and `EXP-2` outputs are 100% byte-identical (`12/13` locked files match their original `v0.1.0` SHA-256 digests verbatim). Only a single-cell `10×` typographical error in the legacy regulatory comparator `hbgv_legacy_mg_kg_d` for `PFHxS` in `data/curated/regulatory_benchmarks_2026.csv` (`2.0e-06` corrected to `2.0e-05` mg/kg/day = official ATSDR 2021 intermediate oral MRL of `0.02 µg/kg/day`; SHA-256 `fefa77f2001f1200...` → `eedfcb5d7ad566d8...`) was fixed prior to re-running `EXP-3` exclusively (`Table3`, `TableS5`, `TableS6`, `Fig5`). In addition, `FigS2` Panel A `xlim` was widened from `(-0.78, 0.78)` to `(-0.85, 0.85)` so the `Female only` `[J]` lower CI (`-0.7879`) is unclipped, and the corresponding author email was updated to `nodobioo@gmail.com`.

### Headline Empirical Results (1:1 with `results/*.json` and `tables/`)

| Module | Endpoint / Metric | Verified Result |
|---|---|---|
| **EXP-1 `[I]` Discovery** (`n = 1,536`, `703` fasting) | 27-analyte omnibus `qgcomp` (5 primary) | Null omnibus (`q_BH = 0.6531`) due to opposite-signed class cancellation; neg. control `height_cm` `p = 0.7354` |
| **EXP-1 `[J]` One-Shot Validation** (`n = 1,503–1,507`, `704` fasting) | Direction concordance & frozen indices | **5/5 same sign** as `[I]`; `log_homair` `ψ = -0.1698` (`p = 0.0117`, `q = 0.0584`; frozen index `β = +0.5226`, `p = 0.00105`, `q = 0.0052`, `ΔR² = 0.0214`); `log_hscrp` `ψ = -0.2441` (`p = 0.0356`, `q = 0.0891`; frozen `β = +0.2402`, `p = 0.0439`); neg. control `p = 0.6973` |
| **EXP-1 Pooled `1A`** (`2015–2018`, `n = 3,045`, `df = 30`) | By-class `qgcomp` decomposition | Positive hepatobiliary: **PFAS** → `log_alt` `+0.0357` (`p = 0.0124`); **Phenols** → `log_alt` `+0.0646` (`p = 0.0171`), `log_ggt` `+0.1017` (`p = 0.0167`). Inverse: **Pesticides** → `log_homair` `-0.1142` (`p = 0.0051`), `log_hscrp` `-0.1064` (`p = 0.0108`), `non_hdl` `-5.2371` (`p = 0.0050`; residual dietary confounding) |
| **EXP-1 Ancillary `1C` Thyroid** (`2011–2012 [G]`, `n = 1,511`) | 20-analyte `qgcomp` (`WTSA2YR`) | `ft3_ft4_ratio` **`ψ = -0.2167` (`p = 0.00370`, `q = 0.00555`)**; `ft4` **`ψ = +0.0381` (`p = 0.00245`, `q = 0.00555`)** |
| **EXP-1 Ancillary `1D` PFAS** (`2021–2023 [L]`, `n = 2,179`) | 4-PFAS `qgcomp` (`WTSPF2YR`) | `non_hdl` **`ψ = +6.8203 mg/dL` (`p = 4.79e-6`, `q = 2.40e-5`)**; `log_alt` `+0.0324` (`p = 0.0334`); `log_ggt` `+0.0485` (`p = 0.0222`) |
| **EXP-2 ToxCast `v4.3` & ICE `v4.2`** (`31/34` tested) | Cytotoxicity burst & concordance | `532` raw (`hitc >= 0.90`) → **`301` selective (`Z >= 3.0`)** (`231` [**`43.42%`**] burst artifacts removed); `6/9` axes show `5/5`-family convergence; ICE `v4.2` overlap (`N = 1,748`): **`98.91%` agreement**, `κ = 0.9719`, `log10(AC50)` Spearman `ρ = 0.9782` |
| **EXP-2 CTD Human (`TaxID:9606`)** (`34/34` chemicals) | Naive vs. `10,000` Curveball perms | Panel 16 genes: naive **`16/16`** → perm **`5/16`** (`PPARG`, `ESR1`, `ESR2`, `AR`, `THRA`); `80` family × gene tests: **`32/80`** → **`6/80`**. `PFKFB3` (`z = -1.56`, `q = 0.9999`) & epigenetic genes do not survive degree control |
| **EXP-2 GEO `GSE144775`** (3D liver spheroids) | `80` PFOA/PFOS contrasts (`D1–D14`) | `9` Welch top-conc. `FDR < 0.05` (`PPARG`/`THRB`/`HIF1A`/`EP300` up; `ESR2`/`LDHA` down) + `2` Spearman dose trends (`ARNT` `+0.447`, `LDHA` `-0.463`) |
| **EXP-3 Ablations `A1–A4`** (`2015–2018`, `n = 3,095–3,394`, `v0.1.1`) | Structural PBPK / BER / HBGV shifts | **A1 (`ARNT`):** `med Δ(HIF-1α:ARNT) = -6.56e-6`, `P95 |Δ| = 0.025%` (falsifies basal depletion). **A2 (`f_up`):** `min BER` collapses **`155.7×`** (`4,561.5 → 29.3`; `<100`: `4.44% → 86.99%`; Armitage `838.3`, `10.63%`). **A3 (burst):** `121 → 72` cohort pairs (`40.5%` removed). **A4 (HBGV):** Current `2023–25` `100.00% HI >= 1` (`med 333.44`, `MCR 1.48`; `PFHxS 60.9%`, `BPA 30.0%`) vs. Legacy `63.60%` (**`33.86%` hidden exceedance**, `med 1.22`, `MCR 2.11`; `PFHxS` ATSDR 2021 MRL `2.0e-05` mg/kg/d) |
| **Bibliography Audit** (`references_verified.bib`) | Live PubMed + OpenAlex check | `78` entries (`73` articles + `5` regulatory reports): **`73/73` DOIs & `71/71` PMIDs verified**, `0` broken, `0` retracted |

---

## Repository Structure

```text
exposome-mixtures-public/
├── config/                     # chemicals_panel.yaml, pathways_targets.yaml, nhanes_cycles.yaml
├── data/
│   ├── curated/                # Curated CSVs, references_verified.bib, references_audit.json, manifest_*_sha256.json
│   └── raw_*/                  # Gitignored raw downloaded files (*.xpt, *.xlsx, *.zip, *.gz, *.tar.gz)
├── preregistration/            # preregistration_protocol_v1.json & PREREGISTRATION_LOCK.sha256 (13 immutable files)
├── results/                    # Strictly finite (allow_nan=False) JSON outputs for EXP-1, EXP-2, and EXP-3
├── tables/                     # Table1–Table3 & TableS1–TableS6 (dual .csv + .md format; 18 files, 898 rows)
├── figures/                    # Fig1–Fig5 & FigS1–FigS3 (600 DPI .png + vectorial .pdf; 16 files)
├── scripts/
│   ├── 01a_fit_discovery_2015_2016.py
│   ├── 01b_lock_preregistration.py
│   ├── 01c_ingest_and_eval_validation_2017_2018.py
│   ├── 02_run_exp2_bioassays_ctd.py
│   ├── 03_run_exp3_pbpk_ber_and_ablations.py
│   └── 04_build_tables_and_figures.py
├── src/exposome_mixtures/      # bioassays/, nhanes/, pbpk/, plotting/, io_provenance.py
├── tests/                      # Automated hygiene, EXP-1/2/3, and UTC chain tests
├── DATA_AVAILABILITY.md        # Complete raw manifest catalog, URLs, licenses, and attributions
├── CITATION.cff / .zenodo.json # Archival citation metadata
└── MANIFIESTO_SHA256.json      # Deterministic Merkle root over all versioned files
```

---

## Reproduction Instructions

> **Warning:** Do **not** overwrite the `13` immutable files listed in `preregistration/PREREGISTRATION_LOCK.sha256` if reproducing only downstream verification, tables, and figures.

```bash
# 1. Create Python 3.12 virtual environment and install pinned packages
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python -r requirements_frozen.txt
uv pip install --python .venv/bin/python --no-deps -e .

# 2. Verify preregistration lock checksums (12/13 match v0.1.0 verbatim; only regulatory_benchmarks_2026.csv reflects the documented v0.1.1 PFHxS erratum eedfcb5d7ad566d8..., enforced strictly in verify_preregistration_lock())
shasum -a 256 -c preregistration/PREREGISTRATION_LOCK.sha256 || true

# 3. Rebuild all 9 dual tables (.csv + .md) and 8 figures (600 DPI .png + .pdf) from frozen JSONs
PYTHONDONTWRITEBYTECODE=1 .venv/bin/python -B scripts/04_build_tables_and_figures.py

# 4. Run linting and automated test suite (no cache artifacts)
.venv/bin/ruff check --no-cache src scripts tests
PYTHONDONTWRITEBYTECODE=1 .venv/bin/pytest -v -p no:cacheprovider
```

To re-run the entire raw-data ingestion and estimation pipeline from scratch in a separate working directory, execute scripts `02` → `01a` → `01b` → `01c` → `03` → `04` sequentially (TLS certificates are verified via `certifi`; no API keys are required).

---

## Outputs Summary

- **Tables (`tables/`, `.csv` + `.md`):** `Table1` (attrition & weighted demographics), `Table2` (master `EXP-1` associations across `[I]`, `[J]`, pooled, by-class, `1B–1D`), `Table3` (master `EXP-3` regulatory `HI_reg`, `BER`, ablations `A1–A4`), `TableS1` (detection & O'Brien distributions), `TableS2` (`EXP-1` sensitivities incl. MI `m=20` & single-chemical `svyglm`), `TableS3` (ToxCast `v4.3` & ICE `v4.2`), `TableS4` (CTD Curveball permutations, `GSE144775` & `H3K18la` `[P]`), `TableS5` (per-chemical reverse TK, 9-axis `BER`, organ `mHI`, `Radau` ODE check), `TableS6` (Sobol/LHS-PRCC, clinical AUC in `[J]`, SHA-256/UTC chain).
- **Figures (`figures/`, `600 DPI` `.png` + vectorial `.pdf`):** `Fig1` (architecture, UTC chain & attrition), `Fig2` (`EXP-1` forest, by-class & `1C/1D`), `Fig3` (ToxCast `v4.3` burst filter, potency heatmap & ICE `v4.2` scatter), `Fig4` (CTD publication-bias dumbbell, 80-test heatmap & `GSE144775`), `Fig5` (`HI_reg` hidden exceedance, drivers, `A1–A3` `BER` collapse & per-axis `BER`), `FigS1` (`27×27` Spearman matrix & beta concordance), `FigS2` (sensitivities & `pos_psi`/`neg_psi` cancellation), `FigS3` (Sobol, LHS-PRCC, ODE mass balance & clinical ROC-AUC).

---

## Citation, Author & License

- **Author:** Jorge Luis Estrada Cendón, MD — Benemérita Universidad Autónoma de Puebla (BUAP), Puebla, Mexico (`nodobioo@gmail.com`).
- **Code License:** MIT License (`LICENSE`). Public source datasets retain their respective open licenses and disclaimers (see [`DATA_AVAILABILITY.md`](DATA_AVAILABILITY.md)).
- **Funding:** This research received no specific grant from any funding agency in the public, commercial, or not-for-profit sectors.
