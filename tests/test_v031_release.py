"""v0.3.1 release gate: metadata-only amendment, single-author alignment, dual licence, EXP-2B counts.

Additive test module. It re-hashes sealed artefacts (read-only) and never rewrites anything.
"""

from __future__ import annotations

import json
import sys
import tomllib
import zipfile
from pathlib import Path

import pytest
import yaml

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

import exp2b_alphafold_kinome as m  # noqa: E402
from exposome_mixtures import io_provenance  # noqa: E402

AUTHOR_FAMILY = "Estrada-Cendón"
AUTHOR_ORCID = "0009-0005-2096-7475"
AUTHOR_EMAIL = "nodobioo@gmail.com"
# Fragments so that this file never contains the removed names / placeholder token itself.
FORBIDDEN_AUTHORSHIP_TOKENS = (
    "INSERT_" + "SERGIO",
    "Ser" + "gio",
    "Esteban" + "-Mart",
    "Ma" + "rio Gonz",
    "Gonz\u00e1lez" + "-Jim",
    "0009-0004-0854" + "-8617",
)
METADATA_FILES = (
    "README.md",
    "DATA_AVAILABILITY.md",
    "CITATION.cff",
    "CITATION_v0.3.0.cff",
    ".zenodo.json",
    "pyproject.toml",
    "EXP2B_README.md",
    "DATA_AVAILABILITY_EXP2B_v0.3.0.md",
    "CHANGELOG_v0.3.1.md",
    "src/exposome_mixtures/plotting/tables.py",
)
EMPIRICAL_PREFIXES = ("results/", "data/", "figures/", "preregistration/", "config/", "scripts/0", "tables/Table")


@pytest.fixture(scope="module")
def man() -> dict:
    return io_provenance.read_json_strict(REPO_ROOT / m.V031_MANIFEST_REL)


def test_v031_manifest_lists_only_new_files_and_matches_disk(man: dict) -> None:
    assert man["release"] == "v0.3.1"
    assert man["seed"] == 20261208
    assert man["file_count"] == len(man["files"]) >= 4
    merkle = {}
    for e in man["files"]:
        fp = REPO_ROOT / e["relative_path"]
        assert fp.is_file(), e["relative_path"]
        assert io_provenance.sha256_file(fp) == e["sha256"], e["relative_path"]
        assert fp.stat().st_size == e["bytes"], e["relative_path"]
        merkle[e["relative_path"]] = e["sha256"]
    assert io_provenance.compute_merkle_sha256(merkle) == man["catalog_merkle_sha256"]
    v020 = {e["relative_path"] for e in io_provenance.read_json_strict(REPO_ROOT / m.V020_MANIFEST_REL)["files"]}
    v030 = {e["relative_path"] for e in io_provenance.read_json_strict(REPO_ROOT / m.MANIFEST_REL)["files"]}
    assert not (set(merkle) & (v020 | v030)), "v0.3.1 `files` must be additive"


def test_v031_manifest_is_chained_to_v020_and_v030(man: dict) -> None:
    p020, p030 = man["previous_manifests"]
    assert p020["file"] == m.V020_MANIFEST_REL
    assert p020["file_sha256"] == io_provenance.sha256_file(REPO_ROOT / m.V020_MANIFEST_REL)
    assert p020["file_sha256"] == "43cd15ffe76787939a69bf4f731fd0d6d7437eba81572b86e359a8b222ca6462"
    assert p020["catalog_merkle_sha256"] == "545745a6c07fbb95ef6ab43f2e9512480559df7b775e2401a7745b7a76146295"
    assert p020["preregistration_lock_sha256"] == (
        "e32c2e86fd1dbd74a62ebe75c67f1da06ddbeafaa81ef1bcf96391745fb87c74"
    )
    assert p020["preregistration_lock_entries_verified"] == 30
    assert p030["file"] == m.MANIFEST_REL
    assert p030["file_sha256"] == io_provenance.sha256_file(REPO_ROOT / m.MANIFEST_REL)


def test_amendment_ledgers_match_allow_lists_and_original_seals(man: dict) -> None:
    v020 = {e["relative_path"]: e for e in io_provenance.read_json_strict(REPO_ROOT / m.V020_MANIFEST_REL)["files"]}
    v030 = {e["relative_path"]: e for e in io_provenance.read_json_strict(REPO_ROOT / m.MANIFEST_REL)["files"]}
    l020 = {r["relative_path"]: r for r in man["v020_metadata_amendments"]}
    l030 = {r["relative_path"]: r for r in man["v030_amendments"]}
    assert set(l020) == set(m.V020_METADATA_AMENDABLE)
    assert set(l030) == set(m.V030_AMENDABLE)
    for ledger, sealed in ((l020, v020), (l030, v030)):
        for rel, rec in ledger.items():
            assert rec["origin_sha256"] == sealed[rel]["sha256"], rel
            assert rec["origin_bytes"] == sealed[rel]["bytes"], rel
            fp = REPO_ROOT / rel
            assert io_provenance.sha256_file(fp) == rec["v031_sha256"], rel
            assert fp.stat().st_size == rec["v031_bytes"], rel
            assert rec["v031_sha256"] != rec["origin_sha256"], f"{rel}: ledgered but unchanged"
    assert man["v020_entries_byte_identical"] == man["v020_entries_total"] - len(l020)


def test_no_empirical_artifact_is_amendable() -> None:
    for rel in m.V020_METADATA_AMENDABLE | m.V030_AMENDABLE:
        assert not rel.startswith(EMPIRICAL_PREFIXES), rel
        assert rel != "preregistration/PREREGISTRATION_LOCK.sha256"


def test_all_other_v020_entries_and_the_30_entry_lock_are_byte_identical() -> None:
    v020 = io_provenance.read_json_strict(REPO_ROOT / m.V020_MANIFEST_REL)
    checked = 0
    for e in v020["files"]:
        if e["relative_path"] in m.V020_METADATA_AMENDABLE:
            continue
        assert io_provenance.sha256_file(REPO_ROOT / e["relative_path"]) == e["sha256"], e["relative_path"]
        checked += 1
    assert checked == len(v020["files"]) - len(m.V020_METADATA_AMENDABLE) >= 85
    lock = [ln for ln in (REPO_ROOT / m.V020_LOCK_REL).read_text(encoding="utf-8").splitlines() if ln.strip()]
    assert len(lock) == 30
    for ln in lock:
        digest, rel = ln.split(None, 1)
        assert io_provenance.sha256_file(REPO_ROOT / rel.strip()) == digest, rel


def test_ledger_rejects_unledgered_or_non_allow_listed_drift(man: dict) -> None:
    rec = man["v020_metadata_amendments"][0]
    rel, origin, now = rec["relative_path"], rec["origin_sha256"], rec["v031_sha256"]
    kw = {"ledger_key": "v020_metadata_amendments", "allowed": m.V020_METADATA_AMENDABLE}
    assert m.amendment_is_ledgered(REPO_ROOT, rel, origin, now, **kw)
    assert not m.amendment_is_ledgered(REPO_ROOT, rel, origin, "0" * 64, **kw)
    assert not m.amendment_is_ledgered(REPO_ROOT, rel, "0" * 64, now, **kw)
    assert not m.amendment_is_ledgered(REPO_ROOT, "results/exp3_pbpk_ber_ablations.json", origin, now, **kw)
    assert not m.amendment_is_ledgered(REPO_ROOT, rel, origin, now, ledger_key="v030_amendments", allowed=m.V020_METADATA_AMENDABLE)


def test_single_author_everywhere_and_no_orcid_placeholders() -> None:
    for rel in METADATA_FILES:
        text = (REPO_ROOT / rel).read_text(encoding="utf-8")
        for tok in FORBIDDEN_AUTHORSHIP_TOKENS:
            assert tok not in text, f"{rel}: forbidden authorship token {tok!r}"
        assert "[INSERT_" not in text, f"{rel}: placeholder present in repository"
    for rel in ("CITATION.cff", "CITATION_v0.3.0.cff"):
        cff = yaml.safe_load((REPO_ROOT / rel).read_text(encoding="utf-8"))
        assert len(cff["authors"]) == 1
        a = cff["authors"][0]
        assert a["family-names"] == AUTHOR_FAMILY and a["orcid"].endswith(AUTHOR_ORCID) and a["email"] == AUTHOR_EMAIL
    cff = yaml.safe_load((REPO_ROOT / "CITATION.cff").read_text(encoding="utf-8"))
    assert cff["version"] == "0.3.1" and cff["license"] == "MIT"
    zen = json.loads((REPO_ROOT / ".zenodo.json").read_text(encoding="utf-8"))
    assert [c["orcid"] for c in zen["creators"]] == [AUTHOR_ORCID] and zen["version"] == "0.3.1"
    proj = tomllib.loads((REPO_ROOT / "pyproject.toml").read_text(encoding="utf-8"))["project"]
    assert len(proj["authors"]) == 1 and proj["authors"][0]["email"] == AUTHOR_EMAIL and proj["version"] == "0.3.1"


def test_workbook_index_sheet_has_the_single_author() -> None:
    with zipfile.ZipFile(REPO_ROOT / "tables" / "Supplementary_Tables_S1-S6.xlsx") as zf:
        xml = "\n".join(zf.read(n).decode("utf-8") for n in zf.namelist() if n.endswith(".xml"))
    for tok in FORBIDDEN_AUTHORSHIP_TOKENS:
        assert tok not in xml
    assert "Jorge Luis Estrada-Cendón*" in xml and AUTHOR_ORCID in xml


def test_dual_licence_is_stated_in_public_metadata() -> None:
    assert "MIT License" in (REPO_ROOT / "LICENSE").read_text(encoding="utf-8")[:200]
    for rel in ("README.md", "DATA_AVAILABILITY.md", "CITATION.cff", ".zenodo.json", "EXP2B_README.md"):
        text = (REPO_ROOT / rel).read_text(encoding="utf-8")
        assert "CC BY-NC 4.0" in text and "MIT" in text, rel
    man030 = io_provenance.read_json_strict(REPO_ROOT / m.MANIFEST_REL)
    listed = {e["relative_path"] for e in man030["files"]}
    readme = (REPO_ROOT / "EXP2B_README.md").read_text(encoding="utf-8")
    for rel in (m.SNAPSHOT_REL, m.TABLE_REL, m.FIGURE_STEM_REL, m.SUMMARY_REL, m.BRIEF_REL):
        assert rel in readme, rel
    for rel in (m.SNAPSHOT_REL, m.TABLE_REL, f"{m.FIGURE_STEM_REL}.png", f"{m.FIGURE_STEM_REL}.pdf", m.SUMMARY_REL, m.BRIEF_REL):
        assert rel in listed


def test_exp2b_kinase_counts_quoted_in_documents_match_the_frozen_summary() -> None:
    s = io_provenance.read_json_strict(REPO_ROOT / m.SUMMARY_REL)["convergence"]
    tf = s["primary_tissue_filtered"]["degree_null"]
    un = s["primary_all_trusted_edges"]["degree_null"]
    top3 = next(v for v in s["sensitivity"] if v["variant"] == "top3_kinases_per_site")
    assert (tf["n_tested_kinases_degree_ge_2"], un["n_tested_kinases_degree_ge_2"], top3["n_tested_kinases"]) == (50, 57, 33)
    assert tf["n_sig_controlled_fdr05"] == 0 and tf["n_sig_naive_fdr05"] == 0
    readme = (REPO_ROOT / "EXP2B_README.md").read_text(encoding="utf-8")
    assert "`50` kinases tested" in readme and "`57` without" in readme and "`33` in the" in readme
