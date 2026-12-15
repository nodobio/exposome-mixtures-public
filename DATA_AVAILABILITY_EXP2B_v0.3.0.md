# Data and AI availability: EXP-2B (`v0.3.0`, post-hoc exploratory)

This file is a **draft addendum** to the sealed `DATA_AVAILABILITY.md` of `v0.2.0` (which is intentionally unmodified). It documents only what `EXP-2B` adds.

## Licence separation

| Material | Licence | Terms |
|---|---|---|
| Repository code, including `src/exp2b_alphafold_kinome.py` and `tests/test_exp2b_kinome.py` | **MIT** | `LICENSE` |
| AlphaFold Kinome-derived files: `data/curated/exp2b_afk_snapshot_v0.3.0.json`, `tables/Table_S7_EXP2B_Kinome_Audit.csv`, `figures/Fig6_EXP2B_Kinome_StressTest.png/.pdf`, `outputs/exp2b_kinome_summary.json`, `outputs/EXP2B_MANUSCRIPT_INTEGRATION_BRIEF.md` | **CC BY-NC 4.0** (non-commercial research use only) | <https://alphafold.ebi.ac.uk/terms> (EMBL-EBI AlphaFold Database / Google DeepMind); EPSD phosphosite catalogue <https://epsd.biocuckoo.cn/> |
| UniProtKB sequences and metadata embedded in the snapshot | CC BY 4.0 | <https://www.uniprot.org/help/license> |
| GTEx v10 median TPM embedded in the snapshot | GTEx Portal open-access summaries | <https://gtexportal.org/home/license> |

The MIT licence does not relicense AlphaFold Kinome derivatives. Commercial use of the CC BY-NC 4.0 files requires separate permission from the data providers.

## Draft manuscript text (Data availability)

> Code is available under the MIT licence in the public repository (release `v0.3.0`). Files containing AlphaFold Kinome predictions (EMBL-EBI AlphaFold Database / Google DeepMind) are derivatives distributed under CC BY-NC 4.0 and are restricted to non-commercial research use; UniProt data are CC BY 4.0 and GTEx v10 summaries are open access. AlphaFold Kinome covers human Ser/Thr kinases only; no tyrosine-kinase inference was made. A frozen input snapshot, SHA-256 hashes of the raw API responses and a chained manifest linked to the `v0.2.0` manifest allow exact regeneration (`python src/exp2b_alphafold_kinome.py --run`, seed 20261208).

## Draft manuscript text (AI availability)

> AlphaFold Kinome is an AI-based structural prediction resource. Retrieval and analysis of its predictions used the AlphaFold Kinome Science Skill command-line interface, orchestrated by an AI coding assistant; all outputs are deterministic, regenerated and verified by an automated test-suite, and all biological interpretation is the responsibility of the authors.

## Epistemic and scope statements

* `EXP-2B` is post-hoc and exploratory; it is outside `PREREGISTRATION_LOCK.sha256`.
* Ser/Thr only (372 human Ser/Thr kinases); tyrosine kinases and pTyr are not covered.
* `Site trust = Very Low` sites are quantified (possible localisation artefacts) and abstained from in all kinase maps.
* No NHANES, exposure or causal claim is made.

## Provenance

Retrieval timestamp, per-protein SHA-256 of raw AFK responses, tier cut-offs and the AFK CLI hash are stored in `data/curated/exp2b_afk_snapshot_v0.3.0.json` and `data/curated/manifest_raw_exp2b_sha256.json`. The AFK public API exposes no explicit release string; the timestamp and hashes pin the version.
