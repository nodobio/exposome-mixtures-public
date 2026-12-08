# Data Availability, Raw Manifests, and Attributions

All primary datasets analyzed in `exposome-mixtures-public` are publicly accessible, de-identified open scientific resources requiring no special API credentials or restricted access.

To keep the Git repository lightweight and strictly compliant with upstream distribution terms, **no raw downloaded archive or binary file (`*.xpt`, `*.xlsx`, `*.zip`, `*.gz`, `*.tar.gz`) is committed to Git**. Instead, raw inputs reside locally under gitignored `data/raw_*/` directories, and **every file's exact source URL, UTC download timestamp, byte length, and `SHA-256` digest** is permanently recorded in the five version-controlled manifests below.

---

## 1. Raw-Data Cryptographic Manifests (`data/curated/`)

Total raw inputs audited across the five manifests: **`117` files (`489,718,434` bytes / `467.0` MiB)**.

| Manifest File (versioned) | Scope / Cycle | Files | Total Raw Bytes | Generated / Sealed UTC | Catalog Merkle `SHA-256` |
|---|---|---:|---:|---|---|
| `data/curated/manifest_raw_exp2_sha256.json` | ToxCast `invitrodb` v4.3, ICE v4.2, CTD (`9606`), GEO (`GSE284321`/`GSE274318`/`GSE144775`) | `19` | `331,454,922` | `2026-12-08T21:37:48.733341Z` | `d51c9a8d654c44a55e6438e6317fe5df9bc4e1b3770e84ce62c0a168f9e60557` |
| `data/curated/manifest_raw_exp3_sha256.json` | CRAN `httk_3.0.0.tar.gz` (`Tables.RData`) | `1` | `4,264,792` | `2026-12-08T21:28:08.591379Z` | `664bb2232e13a84cf35d2e19dae6b9a43d5a97434446dbab801b76110ac4a32a` |
| `data/curated/manifest_nhanes_discovery_sha256.json` | CDC NHANES `2015–2016 [I]` (pre-lock discovery, `23` `.xpt`) | `23` | `37,168,720` | `2026-12-08T21:22:09.420364Z` | `3546038da2d7e72ecee1a719c869a3e07b01a96e7586944190ed4b5fce7606d0` |
| `data/curated/manifest_nhanes_ancillary_sha256.json` | CDC NHANES ancillary `[G]` `2011–12`, `[H]` `2013–14`, `[L]` `2021–23` (`51` `.xpt`) | `51` | `88,352,560` | `2026-12-08T21:22:13.767631Z` | `139c83fbaf50db648d80abbf5bd3761aa0d335fb4bd505b53230a3f485d00e39` |
| `data/curated/manifest_nhanes_validation_sha256.json` | CDC NHANES `2017–2018 [J]` (**post-lock blind validation**, `23` `.xpt`) | `23` | `28,477,440` | `2026-12-08T21:44:32.888303Z` | `aab2a43eb151d65df558a3033de58e1686f5d9750a196593fe22b91885a1a05c` |

*Note:* `manifest_nhanes_validation_sha256.json` was generated strictly **after** `preregistration_locked_utc` (`2026-12-08T21:44:12.221836Z`), when `data/raw_nhanes_validation/` contained `0` entries.

---

## 2. Derived Curated Datasets Included in This Repository

| File | Description |
|---|---|
| `data/curated/toxcast_v43_selective_ac50.csv` | `2,471` rows (`2,342` unique `(dtxsid, aeid)` pairs) mapped to `9` receptor/stress axes with both raw active (`hitc >= 0.90`) and Judson (2016) selective (`Z >= 3.0` & `AC50 < cytotox_lower_bound`) calls plus NTP ICE `invitroDB` v4.2 overlap metrics. |
| `data/curated/ctd_human_target_interactions.csv` | Filtered single-chemical *Homo sapiens* (`TaxID:9606`) CTD interactions for the `34` panel chemicals across `16` preregistered genes (`173` nonzero chemical–gene pairs; `308,725` ambiguous multi-chemical co-treatment rows excluded). |
| `data/curated/httk_v3_parameters.csv` | Human `Funbound.plasma`, `Clint`, molecular weight, `logP`, `pKa`, and sex-specific PFAS clearance extracted directly from CRAN `httk` v3.0.0 (`38/39` compounds matched). |
| `data/curated/regulatory_benchmarks_2026.csv` | Current (`2023–2025`) and legacy regulatory health-based guidance values (US EPA 2024 PFOA/PFOS, IRIS 2024–2025 PFDA/PFHxS, ATSDR 2021 PFNA, EFSA 2020 Σ4 PFAS TWI, EFSA 2023 BPA TDI, EFSA 2019 phthalate group TDI, and OPP/EFSA pesticide RfDs/ADIs). |
| `data/curated/literature_anchors_40.csv` | `40` curated primary literature anchor studies (English). |
| `data/curated/references_verified.bib` | `78` verified BibTeX entries (`73` peer-reviewed articles + `5` EPA/ATSDR technical reports). |
| `data/curated/references_audit.json` | Complete live verification audit (`73/73` DOIs, `71/71` PMIDs, `0` broken, `0` retracted; audited `2026-12-08T21:24:42Z`). |

---

## 3. Primary Sources, Licenses, and Mandatory Attributions

- **CDC / NCHS National Health and Nutrition Examination Survey (NHANES):** Public-use `.XPT` files (`2011–2012 [G]`, `2013–2014 [H]`, `2015–2016 [I]`, `2017–2018 [J]`, `2021–2023 [L]`). U.S. government public domain; ethics review conducted by the NCHS Ethics Review Board (all participants provided written informed consent). Data portal: <https://wwwn.cdc.gov/nchs/nhanes/>. Terms: <https://www.cdc.gov/nchs/data_access/restrictions.htm>.
- **US EPA ToxCast / Tox21 (`invitrodb` v4.3, August 2025 release; PubChem summary export `19 Aug 2026`):** Public Clowder exports (`cytotox`, `assay_annotations`, `assay_target_mappings`, `analytical_qc`, and streamed `pubchem_invitrodb_v4_3_19AUG2026.zip`). U.S. EPA open data (`CC0` / U.S. federal work). Portal: <https://www.epa.gov/comptox-tools/exploring-toxcast-data>.
- **NIEHS / NTP / NICEATM Integrated Chemical Environment (ICE, `invitroDB` v4.2):** Public REST query endpoint (`POST https://ice.ntp.niehs.nih.gov/api/v1/search`). U.S. federal open resource. Portal: <https://ice.ntp.niehs.nih.gov/>.
- **Comparative Toxicogenomics Database (CTD):** `CTD_chem_gene_ixns.tsv.gz` (`Homo sapiens`, `TaxID:9606`). MDI Biological Laboratory & North Carolina State University. Please cite Davis et al. (*Nucleic Acids Research*) and respect CTD terms of use: <https://ctdbase.org/about/legal.jsp>.
- **NCBI Gene Expression Omnibus (GEO):** Public human transcriptomic series `GSE284321` (HepaRG, PMID `40366647`), `GSE274318` (U-2 OS, PMID `39159848`), and `GSE144775` (primary human 3D liver spheroids, PMID `33772556`). Portal: <https://www.ncbi.nlm.nih.gov/geo/>; policies: <https://www.ncbi.nlm.nih.gov/home/about/policies/>.
- **CRAN `httk` v3.0.0 (`High-Throughput Toxicokinetics`):** U.S. EPA open-source R package (`GPL-3`), `https://cran.r-project.org/src/contrib/httk_3.0.0.tar.gz` (Pearce et al. 2017, *J. Stat. Softw.*, doi: `10.18637/jss.v079.i04`).
- **NCBI PubMed E-utilities & OpenAlex:** Used strictly for live bibliographic verification (`references_audit.json`). Disclaimers and terms: <https://pubmed.ncbi.nlm.nih.gov/disclaimer/>, <https://www.ncbi.nlm.nih.gov/home/about/policies/>, and <https://help.openalex.org/>. OpenAlex metadata is released under `CC0 1.0`. Verify individual publisher licenses before redistributing third-party full-text articles or abstracts.

---

## 4. Ethics Statement

All analyses used exclusively secondary, publicly available, fully de-identified datasets (`NHANES`, `ToxCast`, `ICE`, `CTD`, `GEO`, `httk`). No new human participants, biological specimens, or animal experiments were involved; thus, separate institutional review board approval was not required beyond the original NCHS Ethics Review Board approvals governing NHANES data collection.
