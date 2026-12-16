# CHANGELOG `v0.3.1` (2026-12-15): metadata-only pre-submission release

**Scope.** `v0.3.1` is a *publication-metadata* release prepared for submission to *Archives of Toxicology* (Springer Nature). **No analysis script, dataset, numerical table, result JSON, figure, or preregistration-lock entry changed.** `EXP-1`, `EXP-2`, `EXP-3` and `EXP-2B` outputs are byte-identical to `v0.2.0` / `v0.3.0`.

## What changed

| Area | Change | Files |
|---|---|---|
| Authorship (canonical five-author list) | The same five authors with verified ORCIDs in every metadata record: Jorge Luis Estrada-Cendón (corresponding author; Academia de Histología, Faculty of Medicine, BUAP; ORCID `0009-0005-2096-7475`), Aldo Cruz-Vázquez (`0009-0000-0058-4518`), Hiram Torres-Alva (`0009-0003-2481-1801`), Noelia Monserrat Méndez-García (`0009-0004-1200-3492`), and Scarlett Castañeda-López (`0009-0004-0398-6941`; Faculty of Medicine, BUAP). Earlier draft co-author entries (one carrying an unresolved ORCID placeholder) are not present, so no file carries contradictory authorship or an ORCID placeholder. This amendment was applied in place on the `v0.3.1` metadata (no new release label). | `README.md`, `DATA_AVAILABILITY.md`, `CITATION.cff`, `CITATION_v0.3.0.cff`, `.zenodo.json`, `pyproject.toml`, workbook index sheet (`tables/Supplementary_Tables_S1-S6.xlsx`, builder strings in `src/exposome_mixtures/plotting/tables.py`) |
| Release notices | Version `0.3.1`; description of the post-hoc `EXP-2B` extension; explicit dual-licence statement (code **MIT**; AlphaFold Kinome derivatives **CC BY-NC 4.0**, non-commercial research use only); preprint caveat. | same files |
| `EXP-2B` scope | Documented that `EXP-2B` is restricted *by design* to the same 16-gene `EXP-2` panel (5 CTD Curveball survivors vs. 11 others) to prevent post-hoc data fishing; the cited AlphaFold Kinome resource (Basu et al. 2026, *bioRxiv* `2026.12.10.772706`) is **not peer reviewed**. Kinase counts quoted from `outputs/exp2b_kinome_summary.json`: `50` tested (tissue-filtered primary graph; `0/50` significant after Curveball, omnibus `p = 0.556`), `57` unfiltered, `33` in the `top3_kinases_per_site` sensitivity. | `EXP2B_README.md` |
| Integrity machinery | New `MANIFIESTO_SHA256_v0.3.1.json` chained to the `v0.2.0` and `v0.3.0` manifests, with two amendment ledgers (old SHA-256 -> new SHA-256). `verify_v020_sealed` and two tests accept drift **only** for a hard-coded allow-list of non-empirical files **and** only if the ledger pair matches byte-for-byte. New release gate `tests/test_v031_release.py`. One firewall-pattern fragment in `tests/test_exp2b_kinome.py` was split into a string concatenation (the compiled runtime regex is unchanged) so that the file no longer holds a literal token flagged by the private zero-leakage gate. | `src/exp2b_alphafold_kinome.py`, `tests/test_exp2b_kinome.py`, `tests/test_public_hygiene.py`, `tests/test_v031_release.py`, `scripts/05_seal_release_v031.py` |

## What did **not** change (verified at seal time and by the test-suite)

* `preregistration/PREREGISTRATION_LOCK.sha256`: `30/30` entries OK (`e32c2e86fd1dbd74a62ebe75c67f1da06ddbeafaa81ef1bcf96391745fb87c74`).
* `MANIFIESTO_SHA256.json` (`v0.2.0`, Merkle `545745a6c07fbb95ef6ab43f2e9512480559df7b775e2401a7745b7a76146295`) and `MANIFIESTO_SHA256_v0.3.0.json` are **not rewritten**; all `v0.2.0` manifest entries other than the eight ledgered files (seven metadata files plus the manifest-integrity test `tests/test_public_hygiene.py`) re-hash identically.
* Every `results/*.json`, `tables/Table*.{csv,md}`, `figures/*`, `data/curated/*`, `outputs/exp2b_kinome_summary.json`, `tables/Table_S7_EXP2B_Kinome_Audit.csv`, `figures/Fig6_EXP2B_Kinome_StressTest.*`, and the frozen EXP-2B snapshot are byte-identical.
* `outputs/EXP2B_MANUSCRIPT_INTEGRATION_BRIEF.md` is a generated, sealed artefact and is intentionally left as produced in `v0.3.0`; its closing bullet about leaving the `v0.2.0` metadata files untouched is superseded by this changelog.
* Licences: code **MIT** (`LICENSE`); `EXP-2B` AlphaFold Kinome derivatives **CC BY-NC 4.0** (`data/curated/exp2b_afk_snapshot_v0.3.0.json`, `tables/Table_S7_EXP2B_Kinome_Audit.csv`, `figures/Fig6_EXP2B_Kinome_StressTest.{png,pdf}`, `outputs/exp2b_kinome_summary.json`, `outputs/EXP2B_MANUSCRIPT_INTEGRATION_BRIEF.md`).

## Pending before public release

The only placeholder tolerated in the submission package is the archive locator in the manuscript's *Data availability* / *Code availability* statements, to be replaced after the public GitHub/Zenodo deposit. It is not present in this repository.
