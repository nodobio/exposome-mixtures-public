#!/usr/bin/env python3
"""Step UTC-2: Cryptographically lock EXP-1 preregistration BEFORE validation ingest.

Aborts if:
  1. data/raw_nhanes_validation/ contains ANY non-hidden file (blinding guard).
  2. Any required upstream discovery, EXP-2, curated, or downstream evaluation
     script is missing.
  3. Monotonicity check fails (preregistration_locked_utc <= discovery_frozen_utc).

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

LOCKED_INPUT_FILES = [
    "config/nhanes_cycles.yaml",
    "results/exp1_discovery_2015_2016_frozen.json",
    "results/exp2_toxcast_ctd_convergence.json",
    "data/curated/toxcast_v43_selective_ac50.csv",
    "data/curated/regulatory_benchmarks_2026.csv",
    "data/curated/httk_v3_parameters.csv",
    "data/curated/manifest_nhanes_discovery_sha256.json",
    "data/curated/manifest_nhanes_ancillary_sha256.json",
    "data/curated/manifest_raw_exp2_sha256.json",
    "data/curated/manifest_raw_exp3_sha256.json",
    "scripts/01c_ingest_and_eval_validation_2017_2018.py",
    "scripts/03_run_exp3_pbpk_ber_and_ablations.py",
]


def main() -> int:
    val_dir = REPO_ROOT / "data" / "raw_nhanes_validation"
    val_dir.mkdir(parents=True, exist_ok=True)
    val_entries = sorted(p.name for p in val_dir.glob("*") if not p.name.startswith("."))
    if len(val_entries) != 0:
        raise RuntimeError(
            f"CRITICAL BLINDING ERROR: data/raw_nhanes_validation/ is NOT empty: {val_entries}"
        )

    missing = [rel for rel in LOCKED_INPUT_FILES if not (REPO_ROOT / rel).is_file()]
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

    input_digests = {rel: sha256_file(REPO_ROOT / rel) for rel in sorted(LOCKED_INPUT_FILES)}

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
        "schema_version": "1.0.0",
        "protocol_id": "exposome-mixtures-prereg-v1",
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
