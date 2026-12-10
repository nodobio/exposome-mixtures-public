#!/usr/bin/env python3
"""Step UTC-2: Cryptographically lock EXP-1 preregistration BEFORE validation ingest.

Aborts if:
  1. data/raw_nhanes_validation/ contains ANY non-hidden file (blinding guard).
  2. Any required upstream discovery, EXP-2, curated, analytical library, or
     downstream evaluation script is missing.
  3. Monotonicity check fails (preregistration_locked_utc <= discovery_frozen_utc
     or preregistration_locked_utc <= exp2_completed_utc).

Mode disclosure:
  In release ``v0.2.0_post_audit_reproducible_rebuild``, this script creates a
  strict, self-verifying SHA-256 rebuild lock covering all analytical code,
  YAML configs, curated inputs, frozen discovery/EXP-2 JSONs, and evaluation
  scripts. It is NOT an external prospective registry (e.g., OSF / Zenodo
  pre-data timestamp); the original ``v0.1.0`` lock digest is preserved verbatim
  under ``historical_v0_1_0_lock``.

Writes:
  - preregistration/preregistration_protocol_v1.json
  - preregistration/PREREGISTRATION_LOCK.sha256
"""

from __future__ import annotations

import sys
import time
from pathlib import Path

sys.dont_write_bytecode = True

REPO_ROOT = Path(__file__).resolve().parents[1]

from exposome_mixtures import SEED  # noqa: E402
from exposome_mixtures.io_provenance import (  # noqa: E402
    compute_merkle_sha256,
    parse_utc_iso,
    read_json_strict,
    sha256_file,
    utc_now_iso,
    write_json_strict,
)
from exposome_mixtures.nhanes.ingest import HISTORICAL_V0_1_0_LOCK_SHA256  # noqa: E402

STATIC_LOCKED_FILES = [
    "results/exp1_discovery_2015_2016_frozen.json",
    "results/exp2_toxcast_ctd_convergence.json",
    "data/curated/toxcast_v43_selective_ac50.csv",
    "data/curated/regulatory_benchmarks_2026.csv",
    "data/curated/httk_v3_parameters.csv",
    "data/curated/manifest_nhanes_discovery_sha256.json",
    "data/curated/manifest_nhanes_ancillary_sha256.json",
    "data/curated/manifest_raw_exp2_sha256.json",
    "data/curated/manifest_raw_exp3_sha256.json",
    "scripts/01a_fit_discovery_2015_2016.py",
    "scripts/01c_ingest_and_eval_validation_2017_2018.py",
    "scripts/02_run_exp2_bioassays_ctd.py",
    "scripts/03_run_exp3_pbpk_ber_and_ablations.py",
]

EXCLUDED_PRESENTATION_FILES = {
    "src/exposome_mixtures/plotting/": (
        "Downstream figure/table rendering modules excluded from the analytical "
        "lock so manuscript formatting revisions cannot mutate numerical analyses "
        "or invalidate SHA-256 verification."
    ),
    "src/exposome_mixtures/__init__.py": (
        "Package release-version string and constant SEED only (SEED is hashed "
        "directly inside preregistration_protocol_v1.json)."
    ),
    "data/curated/references_verified.bib": (
        "Manuscript bibliography artifact; not read by EXP-1, EXP-2, or EXP-3 pipelines."
    ),
    "data/curated/references_audit.json": (
        "Manuscript bibliography verification log; not read by analytical pipelines."
    ),
}


def collect_locked_input_files(repo_root: Path = REPO_ROOT) -> list[str]:
    """Return sorted relative POSIX paths for every analytical input and module."""
    paths: set[str] = set(STATIC_LOCKED_FILES)
    for cfg_path in sorted((repo_root / "config").glob("*.yaml")):
        paths.add(cfg_path.relative_to(repo_root).as_posix())
    pkg_root = repo_root / "src" / "exposome_mixtures"
    io_mod = pkg_root / "io_provenance.py"
    if io_mod.is_file():
        paths.add(io_mod.relative_to(repo_root).as_posix())
    for subpkg in ("bioassays", "nhanes", "pbpk"):
        sub_dir = pkg_root / subpkg
        if sub_dir.is_dir():
            for py_file in sorted(sub_dir.rglob("*.py")):
                if "__pycache__" not in py_file.parts:
                    paths.add(py_file.relative_to(repo_root).as_posix())
    return sorted(paths)


LOCKED_INPUT_FILES = collect_locked_input_files(REPO_ROOT)


def main() -> int:
    val_dir = REPO_ROOT / "data" / "raw_nhanes_validation"
    val_dir.mkdir(parents=True, exist_ok=True)
    val_entries = sorted(p.name for p in val_dir.glob("*") if not p.name.startswith("."))
    if len(val_entries) != 0:
        raise RuntimeError(
            f"CRITICAL BLINDING ERROR: data/raw_nhanes_validation/ is NOT empty: {val_entries}"
        )

    locked_files = collect_locked_input_files(REPO_ROOT)
    missing = [rel for rel in locked_files if not (REPO_ROOT / rel).is_file()]
    if missing:
        raise FileNotFoundError(f"Missing required files before preregistration lock: {missing}")

    disc = read_json_strict(REPO_ROOT / "results" / "exp1_discovery_2015_2016_frozen.json")
    exp2 = read_json_strict(REPO_ROOT / "results" / "exp2_toxcast_ctd_convergence.json")
    disc_utc = disc["discovery_frozen_utc"]
    exp2_utc = exp2.get("exp2_completed_utc")

    # Guarantee strict microsecond monotonicity even on fast runs
    time.sleep(0.05)
    lock_utc = utc_now_iso()
    if parse_utc_iso(lock_utc) <= parse_utc_iso(disc_utc):
        raise RuntimeError(f"UTC monotonicity failed: {lock_utc} <= {disc_utc}")
    if exp2_utc is not None and parse_utc_iso(lock_utc) <= parse_utc_iso(exp2_utc):
        raise RuntimeError(f"UTC monotonicity failed: {lock_utc} <= {exp2_utc}")

    input_digests = {rel: sha256_file(REPO_ROOT / rel) for rel in locked_files}

    primary_hypotheses = []
    for oid, odata in disc["primary_outcomes"].items():
        q = odata["qgcomp"]
        primary_hypotheses.append(
            {
                "outcome_id": oid,
                "label": odata["label"],
                "fasting_subcohort": bool(odata["fasting_subcohort"]),
                "discovery_psi": q["psi"],
                "discovery_se_taylor": q["se_taylor"],
                "discovery_p_taylor": q["p_taylor"],
                "discovery_q_bh": q["q_bh_primary5"],
                "expected_direction_validation": "positive" if q["psi"] >= 0 else "negative",
                "fdr_significant_in_discovery": bool(odata["fdr_significant_discovery"]),
                "replication_criterion": "same_sign_and_p_lt_0.05_two_sided_with_BH_FDR_reported",
            }
        )

    protocol = {
        "schema_version": "2.0.0",
        "protocol_id": "exposome-mixtures-prereg-v1",
        "release_mode": "v0.2.0_post_audit_reproducible_rebuild",
        "external_prospective_registry": False,
        "historical_v0_1_0_lock": {
            "preregistration_locked_utc": "2026-12-08T21:44:12.221836Z",
            "lock_file_sha256": HISTORICAL_V0_1_0_LOCK_SHA256,
            "v0_1_1_erratum_note": (
                "PFHxS ATSDR 2021 legacy MRL corrected 2.0e-6 -> 2.0e-5 mg/kg/d on 2026-12-09 "
                "(see preregistration/CHANGELOG_AUDIT_TRAIL_v0.2.0.md)."
            ),
        },
        "excluded_presentation_files": EXCLUDED_PRESENTATION_FILES,
        "seed": SEED,
        "preregistration_locked_utc": lock_utc,
        "upstream_timestamps_utc": {
            "discovery_frozen_utc": disc_utc,
            "exp2_completed_utc": exp2_utc,
        },
        "validation_directory_status_at_lock": {
            "relative_path": "data/raw_nhanes_validation",
            "entry_count": 0,
            "verified_empty": True,
        },
        "discovery_cycle": "2015-2016 (I)",
        "validation_cycle": "2017-2018 (J)",
        "ancillary_cohorts": {
            "1B_edc_extended": "2013-2018 (H+I+J, PFAS+EPHPP+PHTHTE, WTSB6YR = WTSB2YR/3, no hs-CRP)",
            "1C_thyroid": "2011-2012 (G, Subsample A WTSA2YR, PFC_G+EPH_G+PHTHTE_G+THYROD_G)",
            "1D_contemporary_pfas": "2021-2023 (L, WTSPF2YR, single-class PFAS replication)",
        },
        "frozen_core_analytes": disc["frozen_core_analytes"],
        "frozen_urine_core_analytes": disc["frozen_urine_core_analytes"],
        "frozen_extension_analytes": disc["extension_7panel_1A_ext"]["selected_extension_analytes_ge_60pct"],
        "detection_threshold_continuous": 0.60,
        "detection_threshold_binary_sensitivity": 0.30,
        "urinary_dilution_primary": "O'Brien et al. (2016) covariate-adjusted standardization (frozen discovery coefficients)",
        "urinary_dilution_sensitivity": "Barr et al. (2005) log(URXUCR) covariate adjustment",
        "deming_bridging_note": "2015-2016 (DxC 660i) bridged forward to 2017-2018 (Cobas 6000) scale via CDC Deming equations",
        "primary_hypotheses_m5": primary_hypotheses,
        "negative_control_outcome": "height_cm (BMXHT)",
        "epistemic_boundary_h3k18la": {
            "tier": "[P]",
            "measured_in_nhanes": False,
            "statement": "NHANES does not measure H3K18la, intracellular lactate, or chromatin accessibility; no H3K18la inference is claimed from EXP-1.",
        },
        "exp3_structural_ablations": [
            "arnt_competition_ON_vs_OFF",
            "plasma_binding_fup_measured_vs_1.0",
            "toxcast_cytotoxicity_burst_Z_ge_3_vs_raw_active",
            "regulatory_hbgv_current_2023_2025_vs_legacy",
        ],
        "exp3_sensitivity_methods": {
            "sobol_N": 2048,
            "lhs_prcc_N": 2000,
        },
        "locked_input_sha256": input_digests,
        "locked_input_merkle_sha256": compute_merkle_sha256(input_digests),
        "immutability_rule": "No locked file may be altered after preregistration_locked_utc; validation 2017-2018 is evaluated strictly once (one-shot) and reported honestly without post-hoc tuning.",
    }

    proto_rel = "preregistration/preregistration_protocol_v1.json"
    proto_path = REPO_ROOT / proto_rel
    proto_sha = write_json_strict(proto_path, protocol)

    all_locked = dict(input_digests)
    all_locked[proto_rel] = proto_sha
    lock_lines = [f"{all_locked[k]}  {k}" for k in sorted(all_locked)]
    lock_path = REPO_ROOT / "preregistration" / "PREREGISTRATION_LOCK.sha256"
    lock_path.write_text("\n".join(lock_lines) + "\n", encoding="utf-8")
    lock_file_sha = sha256_file(lock_path)

    print(f"[PREREGISTRATION LOCKED] utc={lock_utc}")
    print(f"  discovery_frozen_utc={disc_utc} (< lock_utc VERIFIED)")
    print("  data/raw_nhanes_validation entries=0 (VERIFIED)")
    print(f"  protocol sha256={proto_sha}")
    print(f"  PREREGISTRATION_LOCK.sha256 ({len(all_locked)} files) sha256={lock_file_sha}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
