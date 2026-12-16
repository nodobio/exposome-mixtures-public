"""EXP-2B (v0.3.0) AlphaFold Kinome post-hoc extension: validation, abstention, determinism and firewall gates.

Additive test module. It never modifies a v0.2.0 artefact; it re-hashes them (read-only) to prove immutability.
"""

from __future__ import annotations

import copy
import csv
import json
import math
import re
import struct
import sys
from pathlib import Path

import numpy as np
import pytest

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

import exp2b_alphafold_kinome as m  # noqa: E402
from exposome_mixtures import SEED as PACKAGE_SEED  # noqa: E402
from exposome_mixtures import io_provenance  # noqa: E402

# Pins taken from the sealed v0.2.0 release before EXP-2B was written.
V020_LOCK_SHA256 = "e32c2e86fd1dbd74a62ebe75c67f1da06ddbeafaa81ef1bcf96391745fb87c74"
V020_MANIFEST_SHA256 = "43cd15ffe76787939a69bf4f731fd0d6d7437eba81572b86e359a8b222ca6462"
V020_MERKLE = "545745a6c07fbb95ef6ab43f2e9512480559df7b775e2401a7745b7a76146295"

TASK_PANEL = {
    "PPARG": "P37231", "ESR1": "P03372", "ESR2": "Q92731", "AR": "P10275", "THRA": "P10827",
    "THRB": "P10828", "AHR": "P35869", "ARNT": "P27540", "HIF1A": "Q16665",
    "PFKFB3": "Q16875", "HK2": "P52789", "LDHA": "P00338", "SLC16A1": "P53985",
    "EP300": "Q09472", "HDAC1": "Q13547", "HDAC3": "O15379",
}  # fmt: skip

# Firewall patterns are assembled from fragments so that this file never contains the terms itself.
_IP_FRAGMENTS = [
    ("NO" + "DO", r"[-_ ]?", "Derm"),
    ("Entero", r"[-_ ]?", "Trap"),
    ("Endo", r"[-_ ]?", "Shield"),
    ("Omni", r"[-_ ]?", "Shield"),
    ("IU", "", "TM"),
    ("artifacts", r"[-_ ]?", "disrup" + "tores"),
    ("disrup" + "tores", r"[-_ ]", "endo" + "crinos"),
    ("patent", r"\s+", "claim"),
    ("reivin" + "dicaci", "", "[oó]n"),
]
IP_REGEX = re.compile("|".join(a + b + c for a, b, c in _IP_FRAGMENTS), re.IGNORECASE)


@pytest.fixture(scope="module")
def snap() -> dict:
    return m.load_snapshot(REPO_ROOT)


@pytest.fixture(scope="module")
def fast_summary(snap: dict) -> dict:
    return m.compute_summary(snap, REPO_ROOT, n_perm=300)


@pytest.fixture(scope="module")
def full_summary() -> dict:
    return io_provenance.read_json_strict(REPO_ROOT / m.SUMMARY_REL)


def _walk_numbers(obj):
    if isinstance(obj, dict):
        for v in obj.values():
            yield from _walk_numbers(v)
    elif isinstance(obj, list):
        for v in obj:
            yield from _walk_numbers(v)
    elif isinstance(obj, float):
        yield obj


# ---------------------------------------------------------------- constants & panel
def test_seed_release_and_scope_constants() -> None:
    assert m.SEED == 20261208 == PACKAGE_SEED
    assert m.RELEASE == "v0.3.0"
    assert m.TRUSTED_TIERS == {"high", "very high"}
    assert m.ABSTAIN_TIER == "very low"
    assert "tyrosine kinases NOT covered" in m.SCOPE_BLOCK["kinase_coverage"]
    assert "372" in m.SCOPE_BLOCK["kinase_coverage"]


def test_panel_is_exactly_the_task_panel_in_three_groups() -> None:
    assert m.PANEL == TASK_PANEL
    assert (len(m.GROUP_A), len(m.GROUP_B), len(m.GROUP_C)) == (5, 4, 7)
    assert set(m.GROUP_A) == {"PPARG", "ESR1", "ESR2", "AR", "THRA"}
    assert set(m.GROUP_B) == {"THRB", "AHR", "ARNT", "HIF1A"}
    assert set(m.GROUP_C) == {"PFKFB3", "HK2", "LDHA", "SLC16A1", "EP300", "HDAC1", "HDAC3"}


def test_uniprot_16_of_16_valid(snap: dict) -> None:
    report = m.validate_snapshot(snap)
    assert report["uniprot_valid"] == report["uniprot_expected"] == 16
    for gene, acc in TASK_PANEL.items():
        meta = snap["proteins"][gene]["uniprot_meta"]
        assert meta["primary_accession"] == acc
        assert meta["gene_symbol"] == gene
        assert meta["organism_taxon_id"] == 9606
        assert "Swiss-Prot" in meta["entry_type"]


def test_group_a_equals_frozen_exp2_ctd_survivors() -> None:
    chk = m.ctd_group_crosscheck(REPO_ROOT)
    assert chk["matches_group_A"] is True
    assert chk["group_C_n_significant_in_ctd"] == 0
    assert chk["hif1a_perm_z"] < -3.0


def test_validation_rejects_corrupted_snapshots(snap: dict) -> None:
    bad = copy.deepcopy(snap)
    site = bad["proteins"]["ESR1"]["afk"]["sites"][0]
    site["site"] = "T" + site["site"][1:] if site["site"][0] == "S" else "S" + site["site"][1:]
    with pytest.raises(ValueError):
        m.validate_snapshot(bad)

    bad = copy.deepcopy(snap)
    bad["proteins"]["AR"]["uniprot_meta"]["gene_symbol"] = "XXXX"
    with pytest.raises(ValueError):
        m.validate_snapshot(bad)

    bad = copy.deepcopy(snap)
    vl = next(s for g in m.GENE_ORDER for s in bad["proteins"][g]["afk"]["sites"] if s["tier"] == "very low")
    vl["top_kinases"] = [{"rank": 1, "gene": "AKT1", "uniprot": "P31749", "family": "Akt", "group": "AGC", "prob": 0.9}]
    with pytest.raises(ValueError, match="abstention"):
        m.validate_snapshot(bad)


# ---------------------------------------------------------------- Ser/Thr only
def test_only_ser_thr_sites_and_residues_match_uniprot(snap: dict) -> None:
    n = 0
    for gene in m.GENE_ORDER:
        seq = snap["proteins"][gene]["uniprot_meta"]["sequence"]
        for s in snap["proteins"][gene]["afk"]["sites"]:
            assert seq[s["pos"] - 1] in {"S", "T"}
            assert s["site"][0] in {"S", "T"}
            assert s["site"] == f"{seq[s['pos'] - 1]}{s['pos']}"
            n += 1
    assert n > 0


def test_tyrosine_site_is_rejected(snap: dict) -> None:
    bad = copy.deepcopy(snap)
    rec = bad["proteins"]["AR"]
    seq = rec["uniprot_meta"]["sequence"]
    ypos = seq.index("Y") + 1
    rec["afk"]["sites"][0]["pos"] = ypos
    rec["afk"]["sites"][0]["site"] = f"Y{ypos}"
    with pytest.raises(ValueError, match="Ser/Thr"):
        m.validate_snapshot(bad)


# ---------------------------------------------------------------- Very Low abstention
def test_very_low_never_enters_edges_or_storage(snap: dict) -> None:
    with pytest.raises(ValueError, match="abstention"):
        m.build_edges(snap, tiers=frozenset({"very low", "high"}))
    n_vl = 0
    for gene in m.GENE_ORDER:
        for s in snap["proteins"][gene]["afk"]["sites"]:
            if s["tier"] == "very low":
                n_vl += 1
                assert s["abstained"] is True
                assert s["top_kinases"] == []
                assert "p_top1" not in s
    assert n_vl > 0, "audit needs real Very Low sites to be meaningful"
    for variant in ({}, {"top_k": 10}, {"tiers": frozenset({"medium", "high", "very high"})}):
        assert all(e["tier"] != "very low" for e in m.build_edges(snap, **variant))


def test_build_edges_ignores_a_corrupted_very_low_site_with_kinases(snap: dict) -> None:
    bad = copy.deepcopy(snap)
    site = next(s for g in m.GENE_ORDER for s in bad["proteins"][g]["afk"]["sites"] if s["tier"] == "very low")
    site["abstained"] = False  # even if a corrupted file claimed otherwise, the tier gate must hold
    site["top_kinases"] = [{"rank": 1, "gene": "ZZZ1", "uniprot": "X", "family": "f", "group": "g", "prob": 0.99}]
    assert all(e["kinase"] != "ZZZ1" for e in m.build_edges(bad))


def test_table_s7_contains_only_high_very_high_site_rows_and_no_abstained_kinases(snap: dict, full_summary: dict) -> None:
    rows = list(csv.DictReader((REPO_ROOT / m.TABLE_REL).open(encoding="utf-8")))
    assert {r["row_type"] for r in rows} == {"gene_summary", "site_high_very_high"}
    site_rows = [r for r in rows if r["row_type"] == "site_high_very_high"]
    assert site_rows and all(r["site_trust"] in {"high", "very high"} for r in site_rows)
    assert all(r["residue"] in {"S", "T"} for r in site_rows)
    assert len([r for r in rows if r["row_type"] == "gene_summary"]) == 16
    audit = full_summary["abstention_audit"]
    assert audit["very_low_sites_with_stored_kinases"] == 0
    assert audit["very_low_sites_in_any_kinase_edge"] == 0
    assert audit["very_low_sites_total"] == sum(r["n_very_low"] for r in full_summary["audit"]["per_gene"])


# ---------------------------------------------------------------- numerical hygiene
def test_zero_nan_inf_in_all_new_numeric_artifacts() -> None:
    for rel in (m.SUMMARY_REL, m.SNAPSHOT_REL, m.RAW_MANIFEST_REL, m.MANIFEST_REL):
        data = io_provenance.read_json_strict(REPO_ROOT / rel)  # rejects NaN/Infinity tokens
        assert all(math.isfinite(x) for x in _walk_numbers(data)), rel
    with (REPO_ROOT / m.TABLE_REL).open(encoding="utf-8", newline="") as fh:
        for row in csv.reader(fh):
            for cell in row:
                assert cell.strip().lower() not in {"nan", "inf", "-inf", "+inf", "infinity", "-infinity"}


def test_fast_summary_is_finite(fast_summary: dict) -> None:
    assert all(math.isfinite(x) for x in _walk_numbers(fast_summary))
    json.dumps(fast_summary, allow_nan=False)


# ---------------------------------------------------------------- determinism
def test_compute_summary_is_deterministic(snap: dict, fast_summary: dict) -> None:
    again = m.compute_summary(snap, REPO_ROOT, n_perm=300)
    assert json.dumps(fast_summary, sort_keys=True) == json.dumps(again, sort_keys=True)


def test_table_s7_bytes_are_deterministic(snap: dict, fast_summary: dict, tmp_path: Path) -> None:
    rows = m.build_table_s7(snap, fast_summary)
    h1 = m.write_table_s7(tmp_path / "a.csv", rows)
    h2 = m.write_table_s7(tmp_path / "b.csv", m.build_table_s7(snap, fast_summary))
    assert h1 == h2
    full_rows = m.build_table_s7(snap, io_provenance.read_json_strict(REPO_ROOT / m.SUMMARY_REL))
    assert m.write_table_s7(tmp_path / "c.csv", full_rows) == m._sha256_file(REPO_ROOT / m.TABLE_REL)


def test_committed_summary_matches_a_fresh_full_run_excluding_wall_clock(snap: dict, full_summary: dict) -> None:
    fresh = m.compute_summary(snap, REPO_ROOT, n_perm=m.N_PERMUTATIONS)
    committed = {k: v for k, v in full_summary.items() if k not in {"artifacts", "timestamps_utc"}}
    assert json.dumps(fresh, sort_keys=True) == json.dumps(committed, sort_keys=True)


def test_figure6_is_deterministic_and_600_dpi(snap: dict, full_summary: dict, tmp_path: Path) -> None:
    edges_f, _ = m.apply_tissue_filter(snap, m.build_edges(snap), m.TPM_EXPRESSED)
    rec = m.build_figure6(full_summary, edges_f, tmp_path)
    committed_png = REPO_ROOT / f"{m.FIGURE_STEM_REL}.png"
    committed_pdf = REPO_ROOT / f"{m.FIGURE_STEM_REL}.pdf"
    assert rec["png_sha256"] == m._sha256_file(committed_png)
    assert rec["pdf_sha256"] == m._sha256_file(committed_pdf)
    raw = committed_png.read_bytes()
    assert raw[:8] == b"\x89PNG\r\n\x1a\n"
    pos, dpi = 8, None
    while pos + 12 <= len(raw):
        length = struct.unpack(">I", raw[pos : pos + 4])[0]
        if raw[pos + 4 : pos + 8] == b"pHYs":
            ppu_x, _, unit = struct.unpack(">IIB", raw[pos + 8 : pos + 17])
            dpi = ppu_x * 0.0254 if unit == 1 else None
            break
        pos += 12 + length
    assert dpi is not None and 599.0 <= dpi <= 601.0
    assert committed_pdf.read_bytes().startswith(b"%PDF-")


# ---------------------------------------------------------------- statistics
def test_bh_adjustment_properties() -> None:
    p = [0.001, 0.04, 0.03, 0.8, 0.2, 0.0005]
    q = m._bh(p)
    assert all(qi >= pi - 1e-15 for qi, pi in zip(q, p, strict=True))
    order = np.argsort(p)
    assert all(q[order[i]] <= q[order[i + 1]] + 1e-15 for i in range(len(p) - 1))
    assert max(q) <= 1.0


def test_audit_counts_are_internally_consistent(fast_summary: dict, snap: dict) -> None:
    rows = fast_summary["audit"]["per_gene"]
    assert [r["gene"] for r in rows] == list(m.GENE_ORDER)
    for r in rows:
        n = r["afk_catalogue_sites"]
        assert n == len(snap["proteins"][r["gene"]]["afk"]["sites"])
        assert r["n_very_low"] + r["n_low"] + r["n_medium"] + r["n_high"] + r["n_very_high"] == n
        if n:
            assert math.isclose(r["frac_very_low"] + r["frac_low_medium"] + r["frac_high_very_high"], 1.0, abs_tol=2e-6)
    groups = fast_summary["audit"]["per_group"]
    assert groups["A"]["n_genes"] == 5 and groups["B+C"]["n_genes"] == 11
    assert groups["A"]["n_sites"] + groups["B+C"]["n_sites"] == groups["ALL"]["n_sites"]
    tests = fast_summary["audit"]["statistics"]["primary_tests"]
    assert len(tests) == 5
    for t in tests:
        assert 0.0 <= t["p"] <= 1.0 and t["p"] - 1e-9 <= t["q_bh"] <= 1.0


def test_fisher_and_mwu_blocks_handle_degenerate_inputs() -> None:
    blk = m._mwu_block([0.0] * 16, [True] * 5 + [False] * 11)
    assert blk["p_mwu_asymptotic_two_sided"] == 1.0 and blk["p_exact_label_permutation"] == 1.0
    f = m._fisher_block(0, 10, 0, 20)
    assert math.isfinite(f["odds_ratio_haldane"]) and all(math.isfinite(x) for x in f["or_ci95_woolf"])
    f2 = m._fisher_block(5, 5, 0, 20)  # perfect separation must stay finite
    assert math.isfinite(f2["odds_ratio_haldane"]) and f2["p_fisher_two_sided"] < 0.001


def test_curveball_null_preserves_degrees_and_is_reproducible() -> None:
    rng = np.random.default_rng(7)
    edges = []
    kinases = [f"K{i}" for i in range(12)]
    for g in m.GENE_ORDER:
        for k in rng.choice(kinases, size=int(rng.integers(2, 8)), replace=False):
            edges.append({"kinase": str(k), "gene": g, "group": m.GROUP_OF[g], "pos": 1, "prob": 0.3,
                          "tier": "high", "etd10": 2.5, "rank": 1, "kinase_uniprot": "X", "kinase_family": "f",
                          "kinase_group": "g", "site": "S1"})  # fmt: skip
    r1 = m.degree_controlled_null(edges, seed=11, n_perm=400)
    r2 = m.degree_controlled_null(edges, seed=11, n_perm=400)
    assert r1 == r2
    assert r1["diagnostics"]["degree_drift"] == 0  # the function itself raises on drift
    for row in r1["kinases"]:
        assert 0.0 < row["p_controlled_curveball"] <= 1.0 and 0.0 < row["p_naive_hypergeometric"] <= 1.0
        assert row["q_bh_controlled"] >= row["p_controlled_curveball"] - 1e-9


def test_degree_null_handles_empty_graph() -> None:
    res = m.degree_controlled_null([], seed=1, n_perm=50)
    assert res["kinases"] == [] and res["n_sig_naive_fdr05"] == 0


def test_hub_bias_control_is_reported_for_both_graphs(full_summary: dict) -> None:
    for key in ("primary_all_trusted_edges", "primary_tissue_filtered"):
        null = full_summary["convergence"][key]["degree_null"]
        assert null["n_permutations"] == 10_000
        assert null["diagnostics"]["degree_drift"] == 0
        assert null["n_sig_controlled_fdr05"] <= null["n_tested_kinases_degree_ge_2"]
    assert full_summary["parameters"]["fdr_alpha"] == 0.05


def test_canonical_sites_report_all_six_with_uniprot_residue_check(fast_summary: dict) -> None:
    rep = fast_summary["canonical_regulatory_sites"]
    assert [(r["gene"], r["position_uniprot_canonical_numbering"]) for r in rep] == list(m.CANONICAL_SITES)
    for r in rep:
        assert r["residue_in_uniprot_sequence"] in set("ACDEFGHIKLMNPQRSTVWY")
        if r["in_afk_catalogue"]:
            assert r["residue_in_uniprot_sequence"] in {"S", "T"}  # AFK catalogue is Ser/Thr only
        if r["in_afk_catalogue"] and r["status"] == "predicted":
            assert r["site_trust"] != "very low" and r["top_kinases_top10"]


# ---------------------------------------------------------------- tissue filter
def test_tissue_filter_requires_coexpression_and_drops_unresolved(snap: dict) -> None:
    fake = copy.deepcopy(snap)
    fake["gtex"] = {
        "ESR1": {"gencode_id": "E1", "median_tpm": {"Liver": 5.0, "Thyroid": 0.0}},
        "KA": {"gencode_id": "K1", "median_tpm": {"Liver": 5.0}},
        "KB": {"gencode_id": "K2", "median_tpm": {"Thyroid": 9.0}},
        "KC": {"gencode_id": None, "median_tpm": {}},
    }
    base = {"gene": "ESR1", "group": "A", "pos": 1, "prob": 0.3, "tier": "high", "site": "S1"}
    edges = [{**base, "kinase": k} for k in ("KA", "KB", "KC", "KD")]
    kept, info = m.apply_tissue_filter(fake, edges, 1.0)
    assert [e["kinase"] for e in kept] == ["KA"]
    assert kept[0]["tissues"] == ["Liver"]
    assert set(info["unresolved_symbols_treated_as_not_plausible"]) == {"KC", "KD"}


# ---------------------------------------------------------------- v0.2.0 immutability and chain
def test_v020_artifacts_are_unmodified() -> None:
    sealed = m.verify_v020_sealed(REPO_ROOT)
    assert sealed["lock_file_sha256"] == V020_LOCK_SHA256
    assert sealed["v020_manifest_sha256"] == V020_MANIFEST_SHA256
    assert sealed["v020_catalog_merkle_sha256"] == V020_MERKLE
    assert sealed["lock_entries_reverified"] >= 30
    assert sealed["v020_files_reverified"] >= 90


def test_exp2b_never_writes_into_v020_result_directories() -> None:
    src = (REPO_ROOT / "src" / "exp2b_alphafold_kinome.py").read_text(encoding="utf-8")
    assert not re.search(r"\.(write_text|write_bytes)\(\s*repo\s*/\s*['\"]results", src)
    assert "results/exp1" not in m.SUMMARY_REL and m.SUMMARY_REL.startswith("outputs/")
    assert m.TABLE_REL.startswith("tables/Table_S7") and m.FIGURE_STEM_REL.startswith("figures/Fig6")


def test_v030_manifest_is_chained_to_v020_and_matches_disk() -> None:
    man = io_provenance.read_json_strict(REPO_ROOT / m.MANIFEST_REL)
    prev = man["previous_manifest"]
    assert prev["file_sha256"] == V020_MANIFEST_SHA256
    assert prev["catalog_merkle_sha256"] == V020_MERKLE
    assert prev["preregistration_lock_sha256"] == V020_LOCK_SHA256
    assert man["file_count"] == len(man["files"]) >= 10
    merkle = {}
    for e in man["files"]:
        fp = REPO_ROOT / e["relative_path"]
        assert fp.is_file()
        actual = io_provenance.sha256_file(fp)
        if actual != e["sha256"]:
            # v0.3.1 metadata-only amendment: allowed only for allow-listed files recorded in the v0.3.1 ledger
            assert m.amendment_is_ledgered(
                REPO_ROOT,
                e["relative_path"],
                e["sha256"],
                actual,
                ledger_key="v030_amendments",
                allowed=m.V030_AMENDABLE,
            ), e["relative_path"]
        merkle[e["relative_path"]] = e["sha256"]
    assert io_provenance.compute_merkle_sha256(merkle) == man["catalog_merkle_sha256"]
    v020_paths = {e["relative_path"] for e in io_provenance.read_json_strict(REPO_ROOT / m.V020_MANIFEST_REL)["files"]}
    assert not (set(merkle) & v020_paths), "v0.3.0 manifest must list additive files only"


def test_timestamp_chain_exp2b_after_v020(full_summary: dict) -> None:
    ts = full_summary["timestamps_utc"]
    t_exp3 = io_provenance.parse_utc_iso(ts["exp3_eval_utc_v020"])
    t_start = io_provenance.parse_utc_iso(ts["exp2b_started_utc"])
    t_eval = io_provenance.parse_utc_iso(ts["exp2b_eval_utc"])
    assert t_exp3 < t_start <= t_eval
    snap_ts = io_provenance.parse_utc_iso(full_summary["provenance"]["snapshot_retrieved_utc"])
    assert t_exp3 < snap_ts <= t_start


# ---------------------------------------------------------------- licences
def test_licence_separation_is_documented_everywhere(full_summary: dict, snap: dict) -> None:
    for blob in (full_summary["licenses"], snap["licenses"]):
        assert "CC BY-NC 4.0" in blob["alphafold_kinome_derived_data"]
        assert blob["code"] == "MIT"
        assert "alphafold.ebi.ac.uk/terms" in blob["alphafold_kinome_terms_url"]
    for rel in ("EXP2B_README.md", "DATA_AVAILABILITY_EXP2B_v0.3.0.md", m.BRIEF_REL):
        text = (REPO_ROOT / rel).read_text(encoding="utf-8")
        assert "CC BY-NC 4.0" in text and "MIT" in text, rel
        assert re.search(r"Ser/Thr", text) and re.search(r"tyrosine", text, re.IGNORECASE), rel
    man = io_provenance.read_json_strict(REPO_ROOT / m.MANIFEST_REL)
    assert "CC BY-NC 4.0" in man["licenses"]["alphafold_kinome_derived_data"]


def test_epistemic_boundaries_are_stated(full_summary: dict) -> None:
    sc = full_summary["scope"]
    assert "post-hoc exploratory" in sc["preregistration"]
    assert "Very Low" in sc["abstention_rule"]
    assert "tyrosine" in sc["kinase_coverage"].lower()
    assert full_summary["experiment"].startswith("EXP-2B")


# ---------------------------------------------------------------- IP firewall
def _exp2b_text_files() -> list[Path]:
    paths = m._new_artifact_paths(REPO_ROOT) + [REPO_ROOT / m.MANIFEST_REL]
    return [p for p in paths if p.suffix.lower() in {".py", ".md", ".json", ".csv", ".txt"}]


def test_ip_firewall_zero_hits_in_all_new_files() -> None:
    files = _exp2b_text_files()
    assert len(files) >= 8
    hits = []
    for p in files:
        for lineno, line in enumerate(p.read_text(encoding="utf-8", errors="replace").splitlines(), 1):
            if IP_REGEX.search(line):
                hits.append(f"{p.relative_to(REPO_ROOT)}:{lineno}")
    assert hits == []


def test_ip_firewall_regex_actually_detects_the_terms() -> None:
    probes = [
        "Nodo" + "-Derm",
        "Entero" + "Trap",
        "Endo" + "Shield",
        "Omni" + " Shield",
        "IU" + "TM-EDC",
        "artifacts" + "-disrup" + "tores-" + "endo" + "crinos",
    ]
    assert all(IP_REGEX.search(p) for p in probes)
    assert IP_REGEX.search("AlphaFold Kinome Ser/Thr audit of PPARG") is None


def test_module_does_not_read_private_directories() -> None:
    src = (REPO_ROOT / "src" / "exp2b_alphafold_kinome.py").read_text(encoding="utf-8")
    assert "staging" + "_private" not in src  # fragments keep this guard file itself free of the literal
    assert IP_REGEX.search(src) is None
