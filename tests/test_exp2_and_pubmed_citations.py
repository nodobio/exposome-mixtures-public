"""Unit and artifact verification tests for EXP-2 bioassays, CTD convergence, and citations.

Purely offline/read-only tests verifying:
- YAML panel integrity (34 unique DTXSIDs / CASRNs, 9 receptor axes, 16 preregistered genes)
- Raw EXP-2 SHA-256 manifest schema and zero HEAD requests
- Judson et al. (2016) cytotoxicity-burst Z-score formula & boundary checks
- Strona Curveball degree-preserving permutation exact row/column degree invariance & determinism
- Benjamini-Hochberg monotonicity, bounds, and exact example check
- Curated CSV/JSON strict finiteness (0 NaN/Inf) and schema contracts
- Both selective (Z >= 3) and raw active sets exported for EXP-3 Ablation #3
- Strict H3K18la = [P] epistemic boundary contract (never measured/inferred from NHANES)
- 100% live-verified citations in literature_anchors_40.csv, references_verified.bib, and
  references_audit.json (0 retracted, 0 broken, 0 unverified legacy DOIs via SHA-256 check).
"""

from __future__ import annotations

import csv
import hashlib
import math
import re
from pathlib import Path

import numpy as np
import pytest
import yaml

from exposome_mixtures.bioassays.ctd import (
    benjamini_hochberg,
    run_degree_preserving_permutations,
)
from exposome_mixtures.bioassays.toxcast import compute_cytotoxicity_z_score
from exposome_mixtures.io_provenance import parse_utc_iso, read_json_strict, sha256_file

REPO_ROOT = Path(__file__).resolve().parents[1]
CONFIG_DIR = REPO_ROOT / "config"
CURATED_DIR = REPO_ROOT / "data" / "curated"
RESULTS_DIR = REPO_ROOT / "results"

# Opaque SHA-256 digests of excluded non-verifying DOIs (never embedded in plaintext)
EXCLUDED_DOI_SHA256 = frozenset(
    {
        "3d1df8fbdec0c1388094085f52dd4dbc1800de70c3e12df153f176e36f5bb6d8",
        "dc0e4669f516e439b24dd9c708e056fa027d9b1c8fe1ad09dd08d3852699b709",
        "bbc275d3dcb98c25a7e02b7ecc788f7ec1c3b6865059f76fcb66a8e0f78175b9",
        "d20a09e1b716000c99ec56c4e34c741ee78062cadfdef224011a84e56aea2547",
        "f6d6b469546a045b20ed3b17100d8506f20d03321eee40424eaf48b271a8a01b",
        "f897507f0f6baab4061a707e2b12084df3c1d9ddb1bc7594ff9c0957718e4736",
        "f21f9c2549f869e13663fc18a0d767ae437aa0ddbc38487d530d20b39198a1c9",
        "b91f4dcdac7d2e76dbdfb536574001407dca2071fc0408e02ee429895f9e210a",
    }
)


def _assert_csv_no_nan_inf(path: Path) -> list[dict[str, str]]:
    bad_tokens = {"nan", "inf", "-inf", "+inf", "infinity", "-infinity"}
    with path.open(encoding="utf-8", newline="") as fh:
        rows = list(csv.DictReader(fh))
    assert len(rows) > 0, f"CSV is empty: {path.name}"
    for ri, row in enumerate(rows, start=2):
        for col, val in row.items():
            if val is not None and val.strip().lower() in bad_tokens:
                raise AssertionError(f"Non-finite token {val!r} in {path.name}:{ri} col={col}")
    return rows


# --- 1) Mathematical & Algorithmic Unit Tests ---


def test_cytotoxicity_z_score_exact_formula() -> None:
    """Verify Judson et al. (2016) Z = (med_log - log10(AC50)) / global_mad."""
    # AC50 = 1 uM -> log10 = 0; med_log = 1.5; mad = 0.25 -> Z = 6.0
    assert math.isclose(compute_cytotoxicity_z_score(1.0, 1.5, 0.25), 6.0, rel_tol=1e-12)
    # AC50 = 100 uM -> log10 = 2.0; med_log = 1.5; mad = 0.25 -> Z = -2.0 (burst)
    assert math.isclose(compute_cytotoxicity_z_score(100.0, 1.5, 0.25), -2.0, rel_tol=1e-12)
    # Monotone decreasing in AC50
    assert compute_cytotoxicity_z_score(0.1, 2.0, 0.2) > compute_cytotoxicity_z_score(1.0, 2.0, 0.2)
    with pytest.raises(ValueError):
        compute_cytotoxicity_z_score(0.0, 1.5, 0.25)
    with pytest.raises(ValueError):
        compute_cytotoxicity_z_score(-1.0, 1.5, 0.25)
    with pytest.raises(ValueError):
        compute_cytotoxicity_z_score(1.0, 1.5, 0.0)


def test_benjamini_hochberg_properties() -> None:
    """Verify exact BH q-values, bounds, and monotonicity."""
    pvals = [0.001, 0.02, 0.04, 0.5]
    qvals = benjamini_hochberg(pvals)
    assert len(qvals) == 4
    assert all(0.0 <= q <= 1.0 for q in qvals)
    assert math.isclose(qvals[0], 0.004, rel_tol=1e-12)
    assert math.isclose(qvals[1], 0.04, rel_tol=1e-12)
    assert math.isclose(qvals[2], 0.04 * 4 / 3, rel_tol=1e-12)
    assert math.isclose(qvals[3], 0.5, rel_tol=1e-12)
    assert qvals[0] <= qvals[1] <= qvals[2] <= qvals[3]
    assert benjamini_hochberg([]) == []


def test_curveball_preserves_exact_degrees_and_is_deterministic() -> None:
    """Confirm Strona Curveball preserves every row/col degree and reproduces identically by seed."""
    rng = np.random.default_rng(42)
    n_chems, n_genes = 40, 25
    gene_cols = [set(rng.choice(n_chems, size=int(rng.integers(3, 18)), replace=False).tolist()) for _ in range(n_genes)]
    fams = {"fam_a": {0, 1, 2, 3, 4}, "fam_b": {5, 6, 7, 8, 9}, "all_panel": set(range(10))}

    res1, diag1 = run_degree_preserving_permutations(
        gene_cols, n_chems, [0, 1, 2], fams, n_permutations=150, seed=20261208, burn_in_sweeps=5, thin_sweeps=2, hub_pool_size=10
    )
    res2, diag2 = run_degree_preserving_permutations(
        gene_cols, n_chems, [0, 1, 2], fams, n_permutations=150, seed=20261208, burn_in_sweeps=5, thin_sweeps=2, hub_pool_size=10
    )
    assert diag1["max_row_degree_drift"] == 0
    assert diag1["max_col_degree_drift"] == 0
    assert diag1["accepted_trades_sampling"] > 0
    assert res1 == res2
    assert diag1 == diag2
    # Finite-sample Phipson-Smyth bounds: 1/(B+1) <= p <= 1.0
    for st in res1.values():
        assert 1.0 / 151.0 <= st["p_perm"] <= 1.0


# --- 2) Configuration Contract Tests ---


def test_yaml_configs_exact_panel_axes_and_genes() -> None:
    chems_cfg = yaml.safe_load((CONFIG_DIR / "chemicals_panel.yaml").read_text(encoding="utf-8"))
    path_cfg = yaml.safe_load((CONFIG_DIR / "pathways_targets.yaml").read_text(encoding="utf-8"))

    chems = chems_cfg["chemicals"]
    assert len(chems) == 34
    assert len({c["dtxsid"] for c in chems}) == 34
    assert len({c["casrn"] for c in chems}) == 34
    assert all(re.fullmatch(r"DTXSID\d+", c["dtxsid"]) for c in chems)

    axes = path_cfg["receptor_axes"]
    assert len(axes) == 9
    expected_axes = {"AHR", "ESR1", "ESR2", "AR", "PPARG", "PPARA", "THR", "PXR_CAR", "NFE2L2"}
    assert {a["axis_id"] for a in axes} == expected_axes

    genes_flat = [g for lst in path_cfg["ctd_analysis"]["preregistered_genes"].values() for g in lst]
    assert len(genes_flat) == 16
    assert set(genes_flat) == {
        "AHR", "ARNT", "HIF1A", "ESR1", "ESR2", "AR", "PPARG", "THRA", "THRB",
        "PFKFB3", "HK2", "LDHA", "SLC16A1", "EP300", "HDAC1", "HDAC3",
    }
    assert path_cfg["ctd_analysis"]["n_permutations"] == 10000
    assert path_cfg["ctd_analysis"]["organism_id"] == 9606


# --- 3) Curated EXP-2 Output Verification Tests ---


def test_raw_exp2_manifest_valid_and_no_head_requests() -> None:
    mpath = CURATED_DIR / "manifest_raw_exp2_sha256.json"
    assert mpath.is_file()
    manifest = read_json_strict(mpath)
    assert manifest["stage"] == "EXP-2"
    assert manifest["head_requests_used"] is False
    assert manifest["file_count"] >= 13
    parse_utc_iso(manifest["exp2_raw_manifest_utc"])
    for entry in manifest["files"]:
        assert not entry["relative_path"].startswith("/")
        assert re.fullmatch(r"[0-9a-f]{64}", entry["sha256"])
        assert entry["bytes"] > 0
        # Verify on disk when raw file is present (local check; raw_exp2 is gitignored in CI)
        disk_file = REPO_ROOT / entry["relative_path"]
        if disk_file.is_file():
            assert disk_file.stat().st_size == entry["bytes"]


def test_toxcast_selective_csv_contains_both_raw_and_z3_for_ablation3() -> None:
    rows = _assert_csv_no_nan_inf(CURATED_DIR / "toxcast_v43_selective_ac50.csv")
    req_cols = {
        "dtxsid", "casrn", "receptor_axis", "aeid", "aenm", "organism", "is_human",
        "signal_direction", "analytical_qc", "median_hitc", "max_hitc", "ac50_um",
        "cytotox_median_log", "cytotox_lower_bound_um", "cytotox_nhit", "global_mad",
        "is_empirical_cytotox", "z_score", "is_active_raw", "is_selective_z3", "is_burst_artifact",
    }
    assert req_cols.issubset(rows[0].keys())
    assert {r["is_human"] for r in rows}.issubset({"True", "False"})
    assert {r["signal_direction"] for r in rows}.issubset({"gain", "loss", "bidirectional"})
    raw_active = [r for r in rows if r["is_active_raw"] == "True"]
    sel_z3 = [r for r in rows if r["is_selective_z3"] == "True"]
    burst = [r for r in rows if r["is_burst_artifact"] == "True"]
    assert len(raw_active) > 0
    assert len(sel_z3) > 0
    assert len(sel_z3) <= len(raw_active)
    assert len(sel_z3) + len(burst) == len(raw_active)

    # Every selective hit must strictly satisfy Z >= 3.0, hitc >= 0.90, and AC50 < cytotox_lower_bound
    for r in sel_z3:
        assert float(r["max_hitc"]) >= 0.90
        assert float(r["z_score"]) >= 3.0
        assert float(r["ac50_um"]) < float(r["cytotox_lower_bound_um"])


def test_ctd_csv_and_exp2_results_json_and_h3k18la_boundary() -> None:
    ctd_rows = _assert_csv_no_nan_inf(CURATED_DIR / "ctd_human_target_interactions.csv")
    assert all(r["organism_id"] == "9606" for r in ctd_rows)
    assert len({r["gene_symbol"] for r in ctd_rows}) <= 16

    res_path = RESULTS_DIR / "exp2_toxcast_ctd_convergence.json"
    res = read_json_strict(res_path)
    assert res["seed"] == 20261208
    t_start = parse_utc_iso(res["exp2_started_utc"])
    t_man = parse_utc_iso(res["exp2_raw_manifest_utc"])
    t_end = parse_utc_iso(res["exp2_completed_utc"])
    assert t_man <= t_end and t_start <= t_end

    # Provenance checksums match curated CSVs on disk
    prov = res["provenance"]
    assert sha256_file(CURATED_DIR / "toxcast_v43_selective_ac50.csv") == prov["toxcast_selective_csv_sha256"]
    assert sha256_file(CURATED_DIR / "ctd_human_target_interactions.csv") == prov["ctd_interactions_csv_sha256"]

    # ToxCast selectivity quality audit (v0.2.0)
    sqa = res["toxcast_v43"]["selectivity_quality_audit"]
    for req_key in (
        "primary_rule_statement",
        "ice_v42_flag_audit",
        "cytotoxicity_default_1000_um_audit",
        "species_audit",
        "analytical_qc_selective_audit",
        "replicate_concordance_selective_audit",
        "signal_direction_audit",
    ):
        assert req_key in sqa
    cyto_a = sqa["cytotoxicity_default_1000_um_audit"]
    assert cyto_a["cytotox_nhit_lt_3"]["n_selective_hits"] == 109
    assert cyto_a["cytotox_lower_bound_eq_1000_um"]["n_selective_hits"] == 208
    assert cyto_a["empirical_cytotox_only_summary"]["n_selective_hits"] == 93
    assert sqa["species_audit"]["n_selective_human"] + sqa["species_audit"]["n_selective_non_human"] == 301
    assert len(sqa["species_audit"]["non_human_selective_pairs"]) == sqa["species_audit"]["n_selective_non_human"]

    # CTD permutation diagnostics (v0.2.0: burn-in >= 150k accepted trades, ESS >= 2,000)
    perm_d = res["ctd_human_9606"]["permutation_diagnostics"]
    assert perm_d["n_permutations"] == 10000
    assert perm_d["seed"] == 20261208
    assert perm_d["max_row_degree_drift"] == 0
    assert perm_d["max_col_degree_drift"] == 0
    assert perm_d["accepted_burn_in_trades"] >= 150000
    assert perm_d["ess"] >= 2000.0
    assert perm_d["trace_effective_sample_size"] == perm_d["ess"]
    assert "lag1_autocorr" in perm_d and "lag10_autocorr" in perm_d
    assert res["ctd_human_9606"]["hif1a_depletion_z_score"] is not None
    assert "C000611646" in res["ctd_human_9606"]["bpf_mesh_merge_note"]
    assert res["ctd_human_9606"]["universe_counts"]["panel_chemicals_matched"] == 34
    assert len(res["ctd_human_9606"]["all_panel_16_genes"]) == 16
    assert len(res["ctd_human_9606"]["family_x_gene_80_tests"]) == 80

    # GEO GSE144775 dose/design transparency & strictly positive unfloored p/q values
    g14 = res["geo_transcriptomics"]["gse144775_3d_liver_spheroids_empirical"]
    assert g14["top_concentrations_by_chemical_day"]["PFOA"]["D1"]["top_concentration_um"] == 100.0
    assert g14["top_concentrations_by_chemical_day"]["PFOA"]["D10"]["top_concentration_um"] == 50.0
    assert g14["top_concentrations_by_chemical_day"]["PFOA"]["D14"]["top_concentration_um"] == 20.0
    assert g14["top_concentrations_by_chemical_day"]["PFOS"]["D1"]["top_concentration_um"] == 20.0
    assert g14["n_welch_fdr_hits_with_spearman_fdr_lt_005"] == 0
    assert g14["min_p_welch_top"] > 0.0 and g14["min_q_bh_welch_top"] > 0.0
    for c in g14["all_contrasts"]:
        assert c["p_welch_top"] > 0.0 and c["q_bh_welch_top"] > 0.0
        assert c["p_spearman_dose"] > 0.0 and c["q_bh_spearman_dose"] > 0.0

    # Strict H3K18la epistemic boundary: [P], never measured or inferred from NHANES
    h3 = res["h3k18la_epistemic_boundary"]
    assert h3["status_code"] == "[P]"
    assert h3["measured_in_nhanes"] is False
    assert h3["inferred_from_nhanes"] is False
    assert h3["causal_claim_permitted"] is False
    assert "CUT&Tag" in h3["wet_lab_falsification_criterion"]


# --- 4) Public Citation Audit Verification Tests ---


def test_literature_anchors_40_and_verified_citations() -> None:
    anchors = _assert_csv_no_nan_inf(CURATED_DIR / "literature_anchors_40.csv")
    assert len(anchors) == 40
    assert len({r["study_id"] for r in anchors}) == 40
    assert len({r["doi"].lower() for r in anchors}) == 40
    assert len({r["pmid"] for r in anchors}) == 40
    assert all(r["human_autoimmune_causality_demonstrated"] == "False" for r in anchors)

    audit = read_json_strict(CURATED_DIR / "references_audit.json")
    s = audit["summary"]
    assert s["all_verified"] is True
    assert s["retracted_count"] == 0
    assert s["broken_doi_count"] == 0
    assert s["broken_pmid_count"] == 0
    assert s["excluded_unverified_dois_present"] == 0
    assert s["literature_anchors_40_count"] == 40
    assert audit["verification_protocol"]["direct_curl_or_urllib"] is False

    bib_text = (CURATED_DIR / "references_verified.bib").read_text(encoding="utf-8")
    bib_keys = re.findall(r"@(?:article|techreport)\{([^,]+),", bib_text)
    assert len(bib_keys) == len(set(bib_keys)) == s["total_bibtex_entries"]

    # Every anchor DOI/PMID appears in references_audit.json and references_verified.bib
    audit_dois = {r["doi"].lower() for r in audit["articles"]}
    audit_pmids = {r["pmid"] for r in audit["articles"] if r["pmid"]}
    for r in anchors:
        assert r["doi"].lower() in audit_dois
        assert r["pmid"] in audit_pmids
        assert r["doi"].lower() in bib_text.lower()

    # Every article in audit is verified and non-retracted, and none matches excluded DOI digests
    for rec in audit["articles"]:
        assert rec["status"] == "verified"
        assert rec["is_retracted_openalex"] is False
        assert rec["is_retracted_pubmed"] is False
        dh = hashlib.sha256(rec["doi"].lower().encode("utf-8")).hexdigest()
        assert dh not in EXCLUDED_DOI_SHA256

    # Also hash every DOI string inside references_verified.bib
    for m in re.findall(r"10\.\d{4,9}/[^\s\}\{,;\"']+", bib_text):
        dh = hashlib.sha256(m.strip().lower().encode("utf-8")).hexdigest()
        assert dh not in EXCLUDED_DOI_SHA256
