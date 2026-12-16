# Data Availability, Raw Manifests, and Attributions (`v0.3.1`; empirical core sealed at `v0.2.0`)

> **Release note (`v0.3.1`, `2026-12-15`):** the sealed `v0.2.0` empirical core (`EXP-1`, `EXP-2`, `EXP-3`, `PREREGISTRATION_LOCK.sha256`, all results, tables and figures) is byte-identical. `v0.3.0` added the post-hoc exploratory `EXP-2B` AlphaFold Kinome extension; `v0.3.1` only amends publication metadata (five-author canonical alignment with verified ORCIDs, release notices). See `CHANGELOG_v0.3.1.md` and `MANIFIESTO_SHA256_v0.3.1.json`.
>
> **Dual licence:** code is **MIT**. Every `EXP-2B` file that embeds or derives from AlphaFold Kinome predictions (`data/curated/exp2b_afk_snapshot_v0.3.0.json`, `tables/Table_S7_EXP2B_Kinome_Audit.csv`, `figures/Fig6_EXP2B_Kinome_StressTest.{png,pdf}`, `outputs/exp2b_kinome_summary.json`, `outputs/EXP2B_MANUSCRIPT_INTEGRATION_BRIEF.md`) is **CC BY-NC 4.0 (non-commercial research use only)**; see `DATA_AVAILABILITY_EXP2B_v0.3.0.md` and `EXP2B_README.md`.

All primary datasets analyzed in `exposome-mixtures-public` (empirical core `v0.2.0`, `2026-12-10`; `EXP-2B` addendum `v0.3.0`, `2026-12-15`) are publicly accessible, de-identified open scientific resources requiring no special API credentials or restricted access.

To keep the Git repository lightweight and strictly compliant with upstream distribution terms, **no raw downloaded archive or binary file (`*.xpt`, `*.zip`, `*.gz`, `*.tar.gz`, or raw upstream `*.xlsx`) is committed to Git**. Instead, raw inputs reside locally under gitignored `data/raw_*/` directories, and **every file's exact source URL, UTC download timestamp, byte length, and `SHA-256` digest** is permanently recorded in the five version-controlled manifests below.

---

## 1. Raw-Data Cryptographic Manifests (`data/curated/`)

Total raw inputs audited across the five manifests in `v0.2.0`: **`137` files (`572,158,034` bytes / `545.7` MiB)** — an addition of **`20` CDC/NCHS NHANES medication and medical-condition questionnaire `.XPT` files** relative to `v0.1.0`/`v0.1.1` (`117` files, `489,718,434` bytes): `BPQ_*`, `DIQ_*`, `MCQ_*`, and `RXQ_RX_*` across cycles `2011–2012 [G]`, `2013–2014 [H]`, `2015–2016 [I]`, `2017–2018 [J]`, and `2021–2023 [L]`.

| Manifest File (versioned) | Scope / Cycle | Files | Total Raw Bytes | Generated / Sealed UTC | Catalog Merkle `SHA-256` |
|---|---|---:|---:|---|---|
| `data/curated/manifest_raw_exp2_sha256.json` | ToxCast `invitrodb` v4.3, ICE v4.2, CTD (`9606`), GEO (`GSE284321`/`GSE274318`/`GSE144775`) — untouched since `v0.1.0` | `19` | `331,454,922` | `2026-12-08T21:37:48.733341Z` | `d51c9a8d654c44a55e6438e6317fe5df9bc4e1b3770e84ce62c0a168f9e60557` |
| `data/curated/manifest_raw_exp3_sha256.json` | CRAN `httk_3.0.0.tar.gz` (`Tables.RData`) — untouched since `v0.1.0` | `1` | `4,264,792` | `2026-12-08T21:28:08.591379Z` | `664bb2232e13a84cf35d2e19dae6b9a43d5a97434446dbab801b76110ac4a32a` |
| `data/curated/manifest_nhanes_discovery_sha256.json` | CDC NHANES `2015–2016 [I]` (pre-lock discovery, `27` `.xpt`; `+BPQ_I, DIQ_I, MCQ_I, RXQ_RX_I`) | `27` | `58,409,520` | `2026-12-10T01:45:59.192359Z` | `81062fcdc97965d1a45770478402f7becef949e55881730b7f087c833b419a61` |
| `data/curated/manifest_nhanes_ancillary_sha256.json` | CDC NHANES ancillary `[G]` `2011–12`, `[H]` `2013–14`, `[L]` `2021–23` (`63` `.xpt`; `+BPQ/DIQ/MCQ/RXQ_RX` for `G, H, L`) | `63` | `130,106,480` | `2026-12-10T01:45:59.416577Z` | `1911efd0a34bdb7df2b01bfb949d5141581051cef6c6f77c34417e9b9920b280` |
| `data/curated/manifest_nhanes_validation_sha256.json` | CDC NHANES `2017–2018 [J]` (**post-lock validation**, `27` `.xpt`; `+BPQ_J, DIQ_J, MCQ_J, RXQ_RX_J`) | `27` | `47,922,320` | `2026-12-10T01:57:24.099820Z` | `0421145c87952e44bf4daf238b89aaf414c4d19defa221d76e4eda0ef4a185df` |

*Notes:*
1. `manifest_nhanes_validation_sha256.json` was generated strictly **after** `v0.2.0` `preregistration_locked_utc` (`2026-12-10T01:57:04.321682Z`, `30` locked files, `e32c2e86fd1dbd74a62ebe75c67f1da06ddbeafaa81ef1bcf96391745fb87c74`), when `data/raw_nhanes_validation/` contained `0` entries. This rebuild is transparently labeled `release_mode = "v0.2.0_post_audit_reproducible_rebuild"` (`external_prospective_registry = false`); historical `v0.1.0` digest `db7286020e36afda...` and `v0.1.1` erratum details are archived in `preregistration/CHANGELOG_AUDIT_TRAIL_v0.2.0.md`.
2. In NHANES `2021–2023 [L]`, `RXQ_RX_L.xpt` is a redesigned 3-column person-level file (`SEQN`, `RXQ033`, `RXQ050`) lacking generic drug names (`RXDDRUG`); consequently, lipid-lowering status in Cohort `1D` uses `BPQ101D`, diabetes medication uses `DIQ050`/`DIQ070`, and systemic corticosteroid status is explicitly reported as unavailable.

---

## 2. Derived Curated Datasets and Publication Packages Included in This Repository

| File | Description |
|---|---|
| `data/curated/toxcast_v43_selective_ac50.csv` | `2,471` rows × `48` columns (`2,342` unique `(dtxsid, aeid)` pairs) mapped to `9` receptor/stress axes with raw active (`hitc >= 0.90`), Judson (2016) selective (`Z >= 3.0` & `AC50 < cytotox_lower_bound`), NTP ICE `invitroDB` v4.2 overlap/flag metrics, plus `v0.2.0` quality-audit columns `is_human`, `signal_direction`, and `is_empirical_cytotox` (and `cytotox_ntested`). |
| `data/curated/ctd_human_target_interactions.csv` | Filtered single-chemical *Homo sapiens* (`TaxID:9606`) CTD interactions for the `34` panel chemicals across `16` target genes (`173` nonzero chemical–gene pairs; `308,725` ambiguous multi-chemical co-treatment rows excluded). Byte-identical to `v0.1.1`. |
| `data/curated/httk_v3_parameters.csv` | Human `Funbound.plasma`, `Clint`, molecular weight, `logP`, `pKa`, and sex-specific PFAS clearance extracted directly from CRAN `httk` v3.0.0 (`38/39` compounds matched). |
| `data/curated/regulatory_benchmarks_2026.csv` | Updated `v0.2.0` current (`2023–2025`) and legacy regulatory health-based guidance values (US EPA 2024 PFOA/PFOS, IRIS 2024–2025 PFDA/PFHxS `EPA/635/R-25/012Fa`, ATSDR 2021 PFAS incl. PFHxS `2.0e-05` mg/kg/d, EFSA 2020 Σ4 PFAS TWI, EFSA 2023 BPA TDI, EFSA 2019 4-phthalate group TDI [`DEHP+DBP+BBzP+DiNP`], `2,4-D = 0.21` mg/kg/d, `BP-3` systemic `F_ue = 0.10` / `SCCS/1625/20 = 0.679` mg/kg/d, and OPP/EFSA/JMPR/JECFA benchmarks) tagged with `benchmark_tier` and `jurisdiction`. |
| `data/curated/literature_anchors_40.csv` | `40` curated primary literature anchor studies (`in_40_anchor_catalog = true`, including `10` micro-/nanoplastics background anchors `XE31–XE40` not quantified in NHANES). |
| `data/curated/references_verified.bib` | `87` live-verified BibTeX entries (`81` peer-reviewed articles + `6` EPA/ATSDR/CDC technical reports). |
| `data/curated/references_audit.json` | Complete live verification audit (`81/81` DOIs, `76/76` PMIDs, `0` broken, `0` retracted; audited `2026-12-10T01:41:07Z` via official PubMed and OpenAlex CLI wrappers). |
| `tables/Table1–3.{csv,md}` & `tables/TableS1–S6.{csv,md}` | `18` deterministic dual-format publication tables (`1,399` data rows total: `333` main + `1,066` supplementary), enforcing zero `NaN`/`Inf` tokens. |
| `tables/Supplementary_Tables_S1-S6.xlsx` | **Online Resource 2** consolidated supplementary workbook (`7` tabs: `README_Index` with *Archives of Toxicology* ESM metadata + `Table_S1`–`Table_S6` strictly 1:1 with the CSVs; `1,066` data rows; `103,682` bytes; sole `.xlsx` permitted in the repository; verified zero `NaN`/`Inf`, formula, Excel error, or sensitive metadata tokens). |
| `figures/Fig1–5.{png,pdf}`, `FigS1–S3.{png,pdf}`, `Graphical_Abstract.{png,pdf}` | `9` publication figures (`18` files) rendered deterministically in pure Matplotlib (`600 DPI` PNG with verified `pHYs` chunk + vectorial PDF; `Graphical_Abstract` sized `174.0 × 61.5 mm` = `4110 × 1452 px` at `600 DPI`; zero AI-generated imagery; minimal sanitized metadata). |

---

## 3. Primary Sources, Licenses, and Mandatory Attributions

- **CDC / NCHS National Health and Nutrition Examination Survey (NHANES):** Public-use `.XPT` files (`2011–2012 [G]`, `2013–2014 [H]`, `2015–2016 [I]`, `2017–2018 [J]`, `2021–2023 [L]`, including `DIQ`, `BPQ`, `MCQ`, and `RXQ_RX` questionnaire/medication modules). U.S. government public domain; ethics review conducted by the NCHS Ethics Review Board (all participants provided written informed consent). Data portal: <https://wwwn.cdc.gov/nchs/nhanes/>. Terms: <https://www.cdc.gov/nchs/data_access/restrictions.htm>.
- **US EPA ToxCast / Tox21 (`invitrodb` v4.3, August 2025 release; PubChem summary export `19 Aug 2026`):** Public Clowder exports (`cytotox`, `assay_annotations`, `assay_target_mappings`, `analytical_qc`, and streamed `pubchem_invitrodb_v4_3_19AUG2026.zip`). U.S. EPA open data (`CC0` / U.S. federal work). Portal: <https://www.epa.gov/comptox-tools/exploring-toxcast-data>.
- **NIEHS / NTP / NICEATM Integrated Chemical Environment (ICE, `invitroDB` v4.2):** Public REST query endpoint (`POST https://ice.ntp.niehs.nih.gov/api/v1/search`). U.S. federal open resource. Portal: <https://ice.ntp.niehs.nih.gov/>.
- **Comparative Toxicogenomics Database (CTD):** `CTD_chem_gene_ixns.tsv.gz` (`Homo sapiens`, `TaxID:9606`). MDI Biological Laboratory & North Carolina State University. Please cite Davis et al. (*Nucleic Acids Research*) and respect CTD terms of use: <https://ctdbase.org/about/legal.jsp>.
- **NCBI Gene Expression Omnibus (GEO):** Public human transcriptomic series `GSE284321` (HepaRG, PMID `40366647`), `GSE274318` (U-2 OS, PMID `39159848`), and `GSE144775` (primary human 3D liver spheroids, PMID `33772556`). Portal: <https://www.ncbi.nlm.nih.gov/geo/>; policies: <https://www.ncbi.nlm.nih.gov/home/about/policies/>.
- **CRAN `httk` v3.0.0 (`High-Throughput Toxicokinetics`):** U.S. EPA open-source R package (`GPL-3`), `https://cran.r-project.org/src/contrib/httk_3.0.0.tar.gz` (Pearce et al. 2017, *J. Stat. Softw.*, doi: `10.18637/jss.v079.i04`).
- **NCBI PubMed E-utilities & OpenAlex:** Used strictly for live bibliographic verification (`references_audit.json`). Disclaimers and terms: <https://pubmed.ncbi.nlm.nih.gov/disclaimer/>, <https://www.ncbi.nlm.nih.gov/home/about/policies/>, and <https://help.openalex.org/>. OpenAlex metadata is released under `CC0 1.0`. Verify individual publisher licenses before redistributing third-party full-text articles or abstracts.

---

## 4. Ethics Statement & Authors

All analyses used exclusively secondary, publicly available, fully de-identified datasets (`NHANES`, `ToxCast`, `ICE`, `CTD`, `GEO`, `httk`). No new human participants, biological specimens, or animal experiments were involved; separate institutional review board approval was not required beyond the original NCHS Ethics Review Board approvals governing NHANES data collection.

- **Authors:** Jorge Luis Estrada-Cendón¹\*, Aldo Cruz-Vázquez², Hiram Torres-Alva², Noelia Monserrat Méndez-García², Scarlett Castañeda-López²
- **Affiliations:** ¹ Academia de Histología, Faculty of Medicine, Benemérita Universidad Autónoma de Puebla (BUAP), Puebla, Mexico; ² Faculty of Medicine, Benemérita Universidad Autónoma de Puebla (BUAP), Puebla, Mexico
- **ORCIDs:** Jorge Luis Estrada-Cendón (https://orcid.org/0009-0005-2096-7475); Aldo Cruz-Vázquez (https://orcid.org/0009-0000-0058-4518); Hiram Torres-Alva (https://orcid.org/0009-0003-2481-1801); Noelia Monserrat Méndez-García (https://orcid.org/0009-0004-1200-3492); Scarlett Castañeda-López (https://orcid.org/0009-0004-0398-6941)
- **Corresponding Author:** Jorge Luis Estrada-Cendón (`nodobioo@gmail.com`).
